#pragma once
// Ball arithmetic on binary64 expansions, using binary64 operations only.
//
// A Ball<N> is a midpoint M = c[0] + ... + c[N-1] (an exact sum of doubles,
// sorted by decreasing magnitude) and a radius r >= 0, and stands for every
// real number v with |v - M| <= r.  Every operation returns a ball that
// contains the exact result of the operation applied to any members of the
// argument balls.  The proof obligations are local:
//   * two_sum is exact (Knuth); two_prod (hardware FMA, or Dekker's
//     algorithm) is exact whenever |a|,|b| < 2^995 and |a*b| >= 2^-960;
//     smaller products are not split and their magnitude goes into the
//     radius;
//   * renorm() only applies two_sum (or, as a fallback, exact integer-valued
//     limb arithmetic), so it preserves the exact sum, and its output is
//     always ulp-nonoverlapping (|v[i+1]| <= ulp(v[i])) with at most
//     kNormMax components;
//   * truncation keeps the N largest components and adds an upper bound of
//     the sum of the dropped magnitudes to the radius;
//   * radius arithmetic uses round-to-nearest followed by up(), which is an
//     upper bound of the exact nonnegative result (relative margin 2^-48 plus
//     an absolute 2^-1070 for the subnormal range).
// Requires IEEE binary64, round-to-nearest ties-to-even, no FMA contraction or
// reassociation (-ffp-contract=off -fno-fast-math), and no overflow: callers
// keep magnitudes below 2^600.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>

namespace mw {

struct TwoTerm {
  double s, e;
};
inline TwoTerm two_sum(double a, double b) {
  const double s = a + b, bb = s - a, aa = s - bb;
  return {s, (a - aa) + (b - bb)};
}
// Exact product a*b = s + e.  With a hardware FMA (the compiler defines
// __FMA__, e.g. -mfma) the residual is one fused operation.  Otherwise
// Dekker's algorithm with Veltkamp splitting uses only +, -, * (exact when
// |a|,|b| < 2^995 and |a*b| >= 2^-960).  A library fma is never used: the
// MinGW-w64 software fma returns wrong residuals for some inputs.
#if defined(__FMA__) || defined(__FP_FAST_FMA)
inline TwoTerm two_prod(double a, double b) {
  const double p = a * b;
  return {p, std::fma(a, b, -p)};
}
#else
inline TwoTerm split(double a) {
  const double c = 134217729.0 * a;  // 2^27 + 1
  const double hi = c - (c - a);
  return {hi, a - hi};
}
inline TwoTerm two_prod(double a, double b) {
  const double p = a * b;
  const TwoTerm x = split(a), y = split(b);
  const double e = ((x.s * y.s - p) + x.s * y.e + x.e * y.s) + x.e * y.e;
  return {p, e};
}
#endif

// Upper / lower bounds of a nonnegative exact quantity whose round-to-nearest
// value is v (one rounding, or v already an upper/lower bound).
inline double up(double v) { return v + v * 0x1p-48 + 0x1p-1070; }
inline double down(double v) {
  const double d = v - v * 0x1p-48 - 0x1p-1070;
  return d > 0 ? d : 0.0;
}

inline double ulp_of(double v) {
  if (v == 0) return 0x1p-1074;
  int e;
  std::frexp(v, &e);  // |v| = m 2^e, m in [1/2, 1)
  return e - 53 >= -1074 ? std::ldexp(1.0, e - 53) : 0x1p-1074;
}

// Longest output of renorm (and of exact_renorm for at most 2^20 finite
// inputs): successive leading bits drop by at least 53 positions inside
// [2^-1074, 2^1044).  Every array passed to renorm holds at least this many.
constexpr int kNormMax = 40;

// Number of exact_renorm calls in this thread (diagnostics only).
inline long& exact_renorm_count() {
  static thread_local long count = 0;
  return count;
}

// Exact renormalisation with integer-valued binary64 limbs.  Every limb value
// below is an integer of magnitude < 2^53, so +, -, scaling by 2^k and floor
// are exact.  The exact sum S of v[0..n) (finite doubles, n <= 2^20) is
// accumulated as S * 2^1074 = sum_j L[j] 2^(26 j); the output is obtained by
// repeatedly truncating the remaining magnitude to the 53 bits that start at
// its leading bit.  Afterwards v[0..len) has the sign of S in every
// component, decreases strictly in magnitude, has no zeros, satisfies
// |v[i+1]| < ulp(v[i]), and sums exactly to S.  Returns len (0 iff S = 0);
// throws if more than cap components would be needed (never for
// cap >= kNormMax).
inline int exact_renorm(double* v, int n, int cap) {
  constexpr int kBits = 26;
  constexpr int kLimbs = 90;  // 26 * 90 = 2340 bits > 1074 + 1024 + 2 * 20 + 3 * 26
  ++exact_renorm_count();
  double L[kLimbs] = {0};
  for (int i = 0; i < n; ++i) {
    const double x = v[i];
    if (x == 0) continue;
    int e;
    const double f = std::frexp(std::fabs(x), &e);  // |x| = f 2^e, f in [1/2, 1)
    double m = std::ldexp(f, 53);                    // integer: |x| = m 2^(e-53)
    int p = e - 53 + 1074;                           // |x| = m 2^(p-1074)
    if (p < 0) {                                     // subnormal x: m = x 2^1074 2^-p
      m = std::ldexp(m, p);                          // exact: m has >= -p trailing zeros
      p = 0;
    }
    const int q = p / kBits, s = p % kBits;
    const double w = std::ldexp(m, s);               // integer < 2^78 (53 bits shifted)
    const double h = std::floor(std::ldexp(w, -kBits));
    const double w0 = w - std::ldexp(h, kBits);      // bits 0..25 of w
    const double h1 = std::floor(std::ldexp(h, -kBits));
    const double w1 = h - std::ldexp(h1, kBits);     // bits 26..51; h1 = bits 52..77
    const double sg = x > 0 ? 1.0 : -1.0;
    L[q] += sg * w0;
    L[q + 1] += sg * w1;
    L[q + 2] += sg * h1;
  }
  auto carry = [&]() {  // afterwards L[j] in [0, 2^26) for j < kLimbs - 1
    for (int j = 0; j + 1 < kLimbs; ++j) {
      const double c = std::floor(std::ldexp(L[j], -kBits));
      L[j] -= std::ldexp(c, kBits);
      L[j + 1] += c;
    }
  };
  carry();
  int top = kLimbs - 1;
  while (top >= 0 && L[top] == 0) --top;
  if (top < 0) return 0;
  double sign = 1.0;
  if (L[top] < 0) {  // S < 0 (the lower limbs are nonnegative): use |S|
    for (int j = 0; j < kLimbs; ++j) L[j] = -L[j];
    carry();
    sign = -1.0;
    top = kLimbs - 1;
    while (L[top] == 0) --top;
  }
  if (top >= kLimbs - 2) throw std::runtime_error("mw: exact_renorm out of range");
  int len = 0;
  for (;;) {
    while (top >= 0 && L[top] == 0) --top;
    if (top < 0) break;
    if (len == cap) throw std::runtime_error("mw: exact_renorm capacity");
    int bl;
    std::frexp(L[top], &bl);                    // L[top] in [2^(bl-1), 2^bl)
    const int lead = kBits * top + bl - 1;      // position of the leading bit of |S|
    const int lo = lead > 52 ? lead - 52 : 0;   // window [lo, lead], at most 53 bits
    const int jl = lo / kBits, sl = lo % kBits;
    double W = 0;  // the window as an integer < 2^53
    for (int j = top; j > jl; --j) {
      W += std::ldexp(L[j], kBits * j - lo);
      L[j] = 0;
    }
    const double hi = std::floor(std::ldexp(L[jl], -sl));  // bits of L[jl] at or above lo
    W += hi;
    L[jl] -= std::ldexp(hi, sl);
    v[len++] = sign * std::ldexp(W, lo - 1074);
  }
  return len;
}

// In-place exact renormalisation: afterwards v[0..n) is sorted by decreasing
// magnitude, has no zeros, satisfies |v[i+1]| <= ulp(v[i]) and n <= kNormMax.
// The exact sum never changes.  Returns the new length.  Up to 16 passes of
// TwoSum sweeps (the fast path, always sufficient in practice); if they do
// not reach that form, exact_renorm does (cap >= kNormMax is the capacity of
// v).  *used_exact reports the fallback.
inline int renorm(double* v, int n, int cap, bool* used_exact = nullptr) {
  // Larger magnitude first, + before - at equal magnitude: a strict weak
  // order whose ties are equal values, so the sorted array (and every result
  // of this header) does not depend on the library's sort algorithm.
  auto by_magnitude = [](double a, double b) {
    const double fa = std::fabs(a), fb = std::fabs(b);
    return fa > fb || (fa == fb && a > b);
  };
  bool ok = false;
  for (int pass = 0; pass < 16 && !ok; ++pass) {
    int m = 0;
    for (int i = 0; i < n; ++i)
      if (v[i] != 0) v[m++] = v[i];
    n = m;
    std::sort(v, v + n, by_magnitude);
    for (int i = n - 1; i >= 1; --i) {  // carry the sum towards v[0]
      const TwoTerm t = two_sum(v[i - 1], v[i]);
      v[i - 1] = t.s;
      v[i] = t.e;
    }
    m = 0;
    for (int i = 0; i < n; ++i)
      if (v[i] != 0) v[m++] = v[i];
    n = m;
    std::sort(v, v + n, by_magnitude);
    ok = true;
    for (int i = 0; i + 1 < n; ++i)
      if (std::fabs(v[i + 1]) > ulp_of(v[i])) {
        ok = false;
        break;
      }
  }
#ifdef MW_FORCE_EXACT_RENORM
  ok = false;  // testing: always take the exact path
#endif
  const bool exact = !ok || n > kNormMax;
  if (exact) n = exact_renorm(v, n, cap);
  if (used_exact) *used_exact = exact;
  return n;
}

// Sign of the exact sum of v[0..n) (the array is modified; cap >= kNormMax
// is its capacity).  Returns 0 exactly when the sum is zero: if the leading
// term of the renormalised list does not dominate the rest, exact_renorm
// gives a list whose components all have the sign of the sum.
inline int sign_of_sum(double* v, int n, int cap) {
  n = renorm(v, n, cap);
  if (n == 0) return 0;
  double rest = 0;
  for (int i = 1; i < n; ++i) rest = up(rest + std::fabs(v[i]));
  if (!(rest < std::fabs(v[0]))) {
    n = exact_renorm(v, n, cap);
    if (n == 0) return 0;
  }
  return v[0] > 0 ? 1 : -1;
}

template <int N>
struct Ball {
  double c[N];
  double r;
};

template <int N>
Ball<N> ball(double v, double r = 0) {
  Ball<N> b{};
  b.c[0] = v;
  b.r = r;
  return b;
}

// Upper bound of |v| over the ball and lower bound of |v| over the ball.
template <int N>
double abs_upper(const Ball<N>& a) {
  double s = 0;
  for (int i = 0; i < N; ++i) s = up(s + std::fabs(a.c[i]));
  return up(s + a.r);
}
template <int N>
double abs_lower(const Ball<N>& a) {
  double s = 0;
  for (int i = 1; i < N; ++i) s = up(s + std::fabs(a.c[i]));
  s = up(s + a.r);
  const double lead = down(std::fabs(a.c[0]));
  return lead > s ? down(lead - s) : 0.0;
}

// Exact accumulator of doubles with an error pile; finish() truncates to N.
template <int N>
struct Acc {
  static constexpr int kCap = 2 * N * N + 8 * N + 16 + kNormMax;
  double v[kCap];
  int n = 0;
  double err = 0;  // upper bound of absolute error not represented in v
  void add(double x) {
    if (x == 0) return;
    if (n == kCap) n = renorm(v, n, kCap);  // at most kNormMax < kCap afterwards
    if (n == kCap) throw std::runtime_error("mw: accumulator overflow");
    v[n++] = x;
  }
  void add_prod(double a, double b) {
    const double p = a * b;
    if (p == 0 && (a == 0 || b == 0)) return;
    if (std::fabs(p) < 0x1p-960) {  // not split: bound |a b| instead
      err = up(err + up(std::fabs(p)));
      return;
    }
    const TwoTerm t = two_prod(a, b);
    add(t.s);
    add(t.e);
  }
  Ball<N> finish(double extra_radius) {
    n = renorm(v, n, kCap);
    Ball<N> out{};
    for (int i = 0; i < N && i < n; ++i) out.c[i] = v[i];
    double dropped = 0;
    for (int i = N; i < n; ++i) dropped = up(dropped + std::fabs(v[i]));
    out.r = up(up(extra_radius + err) + dropped);
    return out;
  }
};

template <int N>
Ball<N> add(const Ball<N>& a, const Ball<N>& b) {
  Acc<N> acc;
  for (int i = 0; i < N; ++i) {
    acc.add(a.c[i]);
    acc.add(b.c[i]);
  }
  return acc.finish(up(a.r + b.r));
}
template <int N>
Ball<N> neg(Ball<N> a) {
  for (int i = 0; i < N; ++i) a.c[i] = -a.c[i];
  return a;
}
template <int N>
Ball<N> sub(const Ball<N>& a, const Ball<N>& b) {
  return add(a, neg(b));
}
template <int N>
Ball<N> mul(const Ball<N>& a, const Ball<N>& b) {
  Acc<N> acc;
  for (int i = 0; i < N; ++i)
    for (int j = 0; j < N; ++j) acc.add_prod(a.c[i], b.c[j]);
  // |ab - AB| <= |A| rb + |B| ra + ra rb.
  double mid_a = 0, mid_b = 0;
  for (int i = 0; i < N; ++i) {
    mid_a = up(mid_a + std::fabs(a.c[i]));
    mid_b = up(mid_b + std::fabs(b.c[i]));
  }
  const double rad = up(up(up(mid_a * b.r) + up(mid_b * a.r)) + up(a.r * b.r));
  return acc.finish(rad);
}
// Multiplication by an exact double.
template <int N>
Ball<N> mul_d(const Ball<N>& a, double d) {
  Acc<N> acc;
  for (int i = 0; i < N; ++i) acc.add_prod(a.c[i], d);
  return acc.finish(up(a.r * std::fabs(d)));
}
// Multiplication by 2^k (exact unless a component leaves the normal range).
template <int N>
Ball<N> scale2(const Ball<N>& a, int k) {
  Ball<N> out{};
  double extra = 0;
  for (int i = 0; i < N; ++i) {
    out.c[i] = std::ldexp(a.c[i], k);
    if (a.c[i] != 0 && std::ldexp(out.c[i], -k) != a.c[i]) extra = up(extra + 0x1p-1074);
  }
  out.r = up(up(std::ldexp(a.r, k)) + extra);
  return out;
}
// a*s + b*t for exact doubles s and t, in one accumulation.
template <int N>
Ball<N> lin2(const Ball<N>& a, double s, const Ball<N>& b, double t) {
  Acc<N> acc;
  for (int i = 0; i < N; ++i) {
    acc.add_prod(a.c[i], s);
    acc.add_prod(b.c[i], t);
  }
  return acc.finish(up(up(a.r * std::fabs(s)) + up(b.r * std::fabs(t))));
}
// Division by an exact positive double d (in practice a small integer).
// Long division: each quotient digit q_i = fl(rem_0 / d) and the remainder is
// updated exactly with two_prod, so a - d*(q_0+...+q_{N-1}) = rem exactly and
// a/d lies within |rem|/d (+ r_a/d) of the quotient.
template <int N>
Ball<N> div_d(const Ball<N>& a, double d) {
  if (!(d > 0)) throw std::runtime_error("mw: div_d needs a positive divisor");
  constexpr int kRem = 3 * N + 4 + kNormMax;
  double rem[kRem];
  int m = 0;
  for (int i = 0; i < N; ++i)
    if (a.c[i] != 0) rem[m++] = a.c[i];
  Acc<N> acc;
  for (int i = 0; i < N; ++i) {
    m = renorm(rem, m, kRem);
    if (m == 0) break;
    const double q = rem[0] / d;
    if (!(std::fabs(q) >= 0x1p-900)) break;  // q*d would not split exactly
    acc.add(q);
    const TwoTerm t = two_prod(q, d);
    rem[m++] = -t.s;
    rem[m++] = -t.e;
  }
  m = renorm(rem, m, kRem);
  double rest = 0;
  for (int i = 0; i < m; ++i) rest = up(rest + std::fabs(rem[i]));
  return acc.finish(up(up(rest / d) + up(a.r / d)));
}
// Smallest ball (up to rounding) containing two balls: centre (A+B)/2,
// radius |A-B|/2 + max(ra, rb).
template <int N>
Ball<N> hull(const Ball<N>& a, const Ball<N>& b) {
  Ball<N> a0 = a, b0 = b;
  a0.r = 0;
  b0.r = 0;
  Ball<N> mid = scale2(add(a0, b0), -1);  // mid.r bounds the rounding of (A+B)/2
  const double half_gap = up(abs_upper(sub(a0, b0)) * 0.5);
  mid.r = up(up(mid.r + half_gap) + std::max(a.r, b.r));
  return mid;
}
// 1/b, Newton iteration on the midpoint and a rigorous residual bound.
template <int N>
Ball<N> inv(const Ball<N>& b) {
  const double lb = abs_lower(b);
  if (!(lb > 0)) throw std::runtime_error("mw: inverse of a ball containing 0");
  Ball<N> mid = b;
  mid.r = 0;
  const Ball<N> one = ball<N>(1.0);
  Ball<N> y = ball<N>(1.0 / b.c[0]);
  for (int bits = 50; bits < 53 * N + 8; bits *= 2) {
    const Ball<N> e = sub(one, mul(mid, y));
    y = add(y, mul(y, e));
    y.r = 0;
  }
  const Ball<N> e = sub(one, mul(mid, y));
  const double eps = abs_upper(e);
  if (!(eps < 0.5)) throw std::runtime_error("mw: Newton inverse did not converge");
  // 1/B - Y = Y E / (1 - E);  |1/b - 1/B| <= rb / (|B| (|B| - rb)).
  const double r1 = up(up(abs_upper(y) * eps) / down(1.0 - eps));
  const double r2 = b.r == 0 ? 0.0 : up(b.r / down(abs_lower(mid) * lb));
  y.r = up(r1 + r2);
  return y;
}
template <int N>
Ball<N> div(const Ball<N>& a, const Ball<N>& b) {
  return mul(a, inv(b));
}
// 1/sqrt(v) for a ball of positive numbers.  With Z the Newton midpoint and
// e_w = 1 - w Z^2 for w in v, 1/sqrt(w) = Z (1-e_w)^(-1/2) and
// |(1-e)^(-1/2) - 1| <= |e|/(1-|e|) for |e| < 1.
template <int N>
Ball<N> inv_sqrt(const Ball<N>& v) {
  if (!(abs_lower(v) > 0) || !(v.c[0] > 0))
    throw std::runtime_error("mw: inv_sqrt needs a positive ball");
  Ball<N> mid = v;
  mid.r = 0;
  const Ball<N> one = ball<N>(1.0);
  Ball<N> z = ball<N>(1.0 / std::sqrt(v.c[0]));
  for (int bits = 50; bits < 53 * N + 8; bits *= 2) {
    const Ball<N> e = sub(one, mul(mid, mul(z, z)));
    z = add(z, scale2(mul(z, e), -1));
    z.r = 0;
  }
  const double eps = abs_upper(sub(one, mul(v, mul(z, z))));
  if (!(eps < 0.5)) throw std::runtime_error("mw: inv_sqrt did not converge");
  z.r = up(up(abs_upper(z) * eps) / down(1.0 - eps));
  return z;
}
// Relative radius r / |M|, as an upper bound (infinity if the ball meets 0).
template <int N>
double rel_radius(const Ball<N>& a) {
  const double lb = abs_lower(a);
  return lb > 0 ? up(a.r / lb) : INFINITY;
}

}  // namespace mw
