#pragma once
// Ball arithmetic of unbounded precision built from binary64 operations only.
//
// A term XD is m * 2^e with a binary64 significand m (0, or 1/2 <= |m| < 1)
// and a 64-bit integer exponent e.  The terms emulate a binary floating-point
// system with 53-bit significands, round-to-nearest-even and an unbounded
// exponent range: two_sum and two_prod scale their arguments into the normal
// binary64 range, apply the error-free transformations of multiword_ball.hpp
// (Knuth's TwoSum; FMA or Dekker's TwoProd) and scale back, so they are exact
// and never underflow or overflow.  Terms whose exponents differ by more than
// 900 do not interact: their sum is already the exact pair.
//
// A Ball is an exact sum of terms (the centre M) and a radius r >= 0 (one
// term, always an upper bound), and stands for every real v with |v - M| <= r.
// Every operation returns a ball containing the exact result for all members
// of the argument balls.  Precision is a run-time word count N: results keep
// the N largest terms of the renormalised exact result and add the dropped
// magnitudes to the radius.  Nothing bounds N, so the precision of an
// enclosure can grow without limit (docs/CR_FAMILIES.md).
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "multiword_ball.hpp"

namespace xb {

constexpr int64_t kMaxExp = int64_t(1) << 60;
constexpr int64_t kFar = 900;

struct XD {
  double m = 0;  // 0 or 1/2 <= |m| < 1
  int64_t e = 0;
};

// 2^k as a double for -1022 <= k <= 1023 (exact; built from the exponent bits).
inline double pow2d(int k) {
  const uint64_t bits = static_cast<uint64_t>(k + 1023) << 52;
  double d;
  std::memcpy(&d, &bits, sizeof d);
  return d;
}
// m * 2^e for a finite double m, normalised.  For normal m the significand is
// read from the bit pattern (m = f 2^k with f in [1/2, 1)); subnormal m goes
// through frexp.
inline XD mk(double m, int64_t e) {
  if (m == 0) return {};
  uint64_t b;
  std::memcpy(&b, &m, sizeof b);
  const int ex = static_cast<int>((b >> 52) & 0x7ff);
  double f;
  int64_t ee;
  if (ex == 0) {
    int k;
    f = std::frexp(m, &k);
    ee = e + k;
  } else {
    b = (b & ~(uint64_t(0x7ff) << 52)) | (uint64_t(1022) << 52);
    std::memcpy(&f, &b, sizeof f);
    ee = e + (ex - 1022);
  }
  if (ee > kMaxExp || ee < -kMaxExp) throw std::overflow_error("xb: exponent out of range");
  return {f, ee};
}
inline XD xd(double v) {
  if (!std::isfinite(v)) throw std::invalid_argument("xb: non-finite double");
  return mk(v, 0);
}
inline XD xneg(XD a) {
  a.m = -a.m;
  return a;
}
inline XD xabs(XD a) {
  a.m = std::fabs(a.m);
  return a;
}
inline XD xscale(XD a, int64_t k) {
  if (a.m == 0) return a;
  a.e += k;
  if (a.e > kMaxExp || a.e < -kMaxExp) throw std::overflow_error("xb: exponent out of range");
  return a;
}
inline XD pow2(int64_t k) { return {0.5, k + 1}; }
inline bool is_zero(const XD& a) { return a.m == 0; }
// |a| > |b|
inline bool mag_gt(const XD& a, const XD& b) {
  if (b.m == 0) return a.m != 0;
  if (a.m == 0) return false;
  if (a.e != b.e) return a.e > b.e;
  return std::fabs(a.m) > std::fabs(b.m);
}
// Comparison of nonnegative terms: a <= b.
inline bool le(const XD& a, const XD& b) { return !mag_gt(a, b); }
// Nearest double (overflow to infinity, underflow to zero); for guesses only.
inline double approx(const XD& a) {
  if (a.m == 0) return 0.0;
  if (a.e > 1100) return a.m > 0 ? INFINITY : -INFINITY;
  if (a.e < -1100) return a.m > 0 ? 0.0 : -0.0;
  return std::ldexp(a.m, static_cast<int>(a.e));
}
// floor(log2 |a|) for a != 0.
inline int64_t ilog2(const XD& a) { return a.e - 1; }

struct XPair {
  XD s, t;
};
// Exact: s + t = a + b, s = RN(a + b) in the unbounded-exponent system.
inline XPair two_sum(const XD& a, const XD& b) {
  if (a.m == 0) return {b, {}};
  if (b.m == 0) return {a, {}};
  const int64_t E = std::max(a.e, b.e);
  const int64_t da = a.e - E, db = b.e - E;
  if (da < -kFar) return {b, a};
  if (db < -kFar) return {a, b};
  // |m| in [1/2, 1) and -900 <= d <= 0: the scaled values are normal and exact.
  const mw::TwoTerm r = mw::two_sum(a.m * pow2d(static_cast<int>(da)), b.m * pow2d(static_cast<int>(db)));
  return {mk(r.s, E), mk(r.e, E)};
}
// Exact: s + t = a * b.  Significands in [1/2, 1) keep two_prod exact.
inline XPair two_prod(const XD& a, const XD& b) {
  if (a.m == 0 || b.m == 0) return {};
  const mw::TwoTerm r = mw::two_prod(a.m, b.m);
  return {mk(r.s, a.e + b.e), mk(r.e, a.e + b.e)};
}

// ---------------------------------------------------------------- bounds
// Upper bounds of operations on nonnegative terms (mw::up after one binary64
// rounding of numbers in [2^-901, 4), where the standard model holds).
inline double aligned_up(const XD& v, int64_t E) {
  const int64_t d = v.e - E;
  return d < -kFar ? 0x1p-900 : v.m * pow2d(static_cast<int>(d));
}
inline XD up_add(const XD& a, const XD& b) {
  if (a.m == 0) return b;
  if (b.m == 0) return a;
  const int64_t E = std::max(a.e, b.e);
  return mk(mw::up(aligned_up(a, E) + aligned_up(b, E)), E);
}
inline XD up_mul(const XD& a, const XD& b) {
  if (a.m == 0 || b.m == 0) return {};
  return mk(mw::up(a.m * b.m), a.e + b.e);
}
// Upper bound of a / b for b > 0 (b a lower bound of the divisor).
inline XD up_div(const XD& a, const XD& b) {
  if (b.m <= 0) throw std::domain_error("xb: up_div by a non-positive bound");
  if (a.m == 0) return {};
  return mk(mw::up(a.m / b.m), a.e - b.e);
}
inline XD dn_mul(const XD& a, const XD& b) {
  if (a.m == 0 || b.m == 0) return {};
  return mk(mw::down(a.m * b.m), a.e + b.e);
}
// Lower bound of a / b (b an upper bound of the divisor).
inline XD dn_div(const XD& a, const XD& b) {
  if (b.m <= 0) throw std::domain_error("xb: dn_div by a non-positive bound");
  if (a.m == 0) return {};
  return mk(mw::down(a.m / b.m), a.e - b.e);
}
// Lower bound of max(a - b, 0) for nonnegative a (exact) and b (upper bound).
inline XD dn_sub(const XD& a, const XD& b) {
  if (b.m == 0) return a;
  if (a.m == 0 || b.e > a.e) return {};
  const double d = a.m - aligned_up(b, a.e);
  if (!(d > 0)) return {};
  return mk(mw::down(d), a.e);
}
inline XD xmax(const XD& a, const XD& b) { return le(a, b) ? b : a; }

// ---------------------------------------------------------------- expansions
using Terms = std::vector<XD>;

inline void drop_zeros(Terms& v) {
  v.erase(std::remove_if(v.begin(), v.end(), [](const XD& a) { return a.m == 0; }), v.end());
}
inline void sort_by_magnitude(Terms& v) {
  std::sort(v.begin(), v.end(), [](const XD& a, const XD& b) { return mag_gt(a, b); });
}
// |v[i+1]| <= ulp(v[i]) = 2^(v[i].e - 53) for every i.
inline bool ulp_nonoverlapping(const Terms& v) {
  for (size_t i = 0; i + 1 < v.size(); ++i) {
    const XD &a = v[i], &b = v[i + 1];
    if (b.e > a.e - 52) return false;
    if (b.e == a.e - 52 && std::fabs(b.m) != 0.5) return false;
  }
  return true;
}
// Shewchuk's GROW-EXPANSION applied term by term: the result is a
// nonoverlapping expansion (sorted here by decreasing magnitude) with the
// same exact sum.
inline void grow_expansion(Terms& v) {
  Terms h;  // increasing magnitude
  h.reserve(v.size() + 1);
  for (const XD& x : v) {
    XD q = x;
    Terms nh;
    nh.reserve(h.size() + 1);
    for (const XD& hi : h) {
      const XPair p = two_sum(q, hi);
      q = p.s;
      if (p.t.m != 0) nh.push_back(p.t);
    }
    if (q.m != 0) nh.push_back(q);
    h.swap(nh);
  }
  std::reverse(h.begin(), h.end());
  v.swap(h);
}
// Exact renormalisation.  Afterwards v is sorted by decreasing magnitude, has
// no zeros, keeps its exact sum, and is nonoverlapping: ulp-nonoverlapping
// after the fast sweeps, or nonoverlapping in Shewchuk's sense after the
// fallback.  Either way |v[0]| > |v[1] + v[2] + ...|.
inline void renorm(Terms& v) {
  drop_zeros(v);
  sort_by_magnitude(v);
  if (ulp_nonoverlapping(v)) return;
  for (int pass = 0; pass < 6; ++pass) {
    for (size_t i = v.size(); i-- > 1;) {
      const XPair p = two_sum(v[i - 1], v[i]);
      v[i - 1] = p.s;
      v[i] = p.t;
    }
    drop_zeros(v);
    sort_by_magnitude(v);
    if (ulp_nonoverlapping(v)) return;
  }
  grow_expansion(v);
}
// Exact sign of the sum (0 only if the sum is zero).
inline int sign_of(Terms v) {
  renorm(v);
  if (v.empty()) return 0;
  return v[0].m > 0 ? 1 : -1;
}
inline XD sum_abs_up(const Terms& v, size_t from = 0) {
  XD s;
  for (size_t i = from; i < v.size(); ++i) s = up_add(s, xabs(v[i]));
  return s;
}

// ---------------------------------------------------------------- balls
struct Ball {
  Terms c;  // exact centre, renormalised
  XD r;     // radius, nonnegative
};

inline Ball exact(double v) {
  Ball b;
  if (v != 0) b.c.push_back(xd(v));
  return b;
}
inline Ball exact_xd(const XD& v) {
  Ball b;
  if (v.m != 0) b.c.push_back(v);
  return b;
}
inline Ball exact_terms(Terms t) {
  Ball b;
  b.c = std::move(t);
  renorm(b.c);
  return b;
}
inline Ball centre(const Ball& a) {
  Ball b = a;
  b.r = {};
  return b;
}

struct Acc {
  Terms v;
  XD err;
  void add(const XD& x) {
    if (x.m != 0) v.push_back(x);
  }
  void add_prod(const XD& a, const XD& b) {
    const XPair p = two_prod(a, b);
    add(p.s);
    add(p.t);
  }
  Ball finish(int N, const XD& extra) {
    renorm(v);
    Ball out;
    const size_t keep = std::min(v.size(), static_cast<size_t>(N));
    out.c.assign(v.begin(), v.begin() + static_cast<std::ptrdiff_t>(keep));
    out.r = up_add(up_add(extra, err), sum_abs_up(v, keep));
    return out;
  }
};

inline XD abs_upper(const Ball& a) { return up_add(sum_abs_up(a.c), a.r); }
inline XD abs_lower(const Ball& a) {
  if (a.c.empty()) return {};
  return dn_sub(xabs(a.c[0]), up_add(sum_abs_up(a.c, 1), a.r));
}
inline Ball neg(Ball a) {
  for (XD& t : a.c) t.m = -t.m;
  return a;
}
inline Ball add(const Ball& a, const Ball& b, int N) {
  Acc acc;
  acc.v.reserve(a.c.size() + b.c.size());
  for (const XD& t : a.c) acc.add(t);
  for (const XD& t : b.c) acc.add(t);
  return acc.finish(N, up_add(a.r, b.r));
}
inline Ball sub(const Ball& a, const Ball& b, int N) { return add(a, neg(b), N); }
inline Ball add_d(const Ball& a, double d, int N) { return add(a, exact(d), N); }
// Truncated product: the pairs a_i b_j with i + j < N enter the centre
// exactly (two_prod); the others, of relative size about 2^(-53 N), are only
// bounded: sum_{i+j>=N} |a_i||b_j| <= sum_i |a_i| T_b(N-i), T_b(k) an upper
// bound of sum_{j>=k} |b_j|, goes into the radius with the propagated radii.
inline Ball mul(const Ball& a, const Ball& b, int N) {
  const size_t na = a.c.size(), nb = b.c.size();
  std::vector<XD> tail_b(nb + 1);  // tail_b[k] >= sum_{j>=k} |b_j|
  for (size_t k = nb; k-- > 0;) tail_b[k] = up_add(tail_b[k + 1], xabs(b.c[k]));
  Acc acc;
  acc.v.reserve(2 * static_cast<size_t>(N) * static_cast<size_t>(N) + 4);
  XD dropped;
  for (size_t i = 0; i < na; ++i) {
    const size_t keep = i < static_cast<size_t>(N) ? std::min(nb, static_cast<size_t>(N) - i) : 0;
    for (size_t j = 0; j < keep; ++j) acc.add_prod(a.c[i], b.c[j]);
    if (keep < nb) dropped = up_add(dropped, up_mul(xabs(a.c[i]), tail_b[keep]));
  }
  // |ab - AB| <= |A| rb + |B| ra + ra rb.
  const XD sa = sum_abs_up(a.c), sb = tail_b[0];
  const XD rad = up_add(up_add(up_mul(sa, b.r), up_mul(sb, a.r)), up_mul(a.r, b.r));
  return acc.finish(N, up_add(rad, dropped));
}
inline Ball mul_xd(const Ball& a, const XD& d, int N) {
  Acc acc;
  for (const XD& x : a.c) acc.add_prod(x, d);
  return acc.finish(N, up_mul(a.r, xabs(d)));
}
inline Ball mul_d(const Ball& a, double d, int N) { return mul_xd(a, xd(d), N); }
inline Ball scale2(Ball a, int64_t k) {
  for (XD& t : a.c) t = xscale(t, k);
  a.r = xscale(a.r, k);
  return a;
}
// Division by an exact positive ball d (radius 0), by long division: each
// quotient digit q is a term, and q*d is subtracted exactly with two_prod, so
// a = d (q_0 + q_1 + ...) + rem holds exactly and |a/d - sum q| <= |rem|/d.
inline Ball div_exact(const Ball& a, const Ball& d, int N) {
  if (!is_zero(d.r) || d.c.empty() || !(d.c[0].m > 0))
    throw std::domain_error("xb: div_exact needs an exact positive divisor");
  const XD dlow = abs_lower(d);
  if (dlow.m == 0) throw std::domain_error("xb: div_exact divisor bound");
  Terms rem = a.c;
  Acc acc;
  for (int i = 0; i < N + 1; ++i) {
    renorm(rem);
    if (rem.empty()) break;
    const XD q = mk(rem[0].m / d.c[0].m, rem[0].e - d.c[0].e);
    acc.add(q);
    for (const XD& dj : d.c) {
      const XPair p = two_prod(q, dj);
      if (p.s.m != 0) rem.push_back(xneg(p.s));
      if (p.t.m != 0) rem.push_back(xneg(p.t));
    }
  }
  renorm(rem);
  const XD rest = sum_abs_up(rem);
  return acc.finish(N, up_div(up_add(rest, a.r), dlow));
}
inline Ball div_d(const Ball& a, double d, int N) {
  if (!(d > 0)) throw std::domain_error("xb: div_d needs a positive divisor");
  return div_exact(a, exact(d), N);
}
inline Ball one() { return exact(1.0); }
// Smallest ball (up to rounding) containing two balls.
inline Ball hull(const Ball& a, const Ball& b, int N) {
  Ball mid = scale2(add(centre(a), centre(b), N), -1);
  const XD half_gap = xscale(abs_upper(sub(centre(a), centre(b), N)), -1);
  mid.r = up_add(up_add(mid.r, half_gap), xmax(a.r, b.r));
  return mid;
}
// 1/b: Newton iteration on the centre and a rigorous residual bound
// (1/B - Y = Y E / (1 - E), |1/b - 1/B| <= rb / (|B| |b|)).
inline Ball inv(const Ball& b, int N) {
  const XD lb = abs_lower(b);
  if (lb.m == 0) throw std::domain_error("xb: inverse of a ball containing 0");
  const Ball mid = centre(b);
  const Ball u = one();
  Ball y = exact_xd(mk(1.0 / b.c[0].m, -b.c[0].e));
  for (int bits = 50; bits < 53 * N + 8; bits *= 2) {
    const int n = std::min(N, bits / 26 + 2);
    const Ball e = sub(u, mul(mid, y, n + 1), n + 1);
    y = add(y, mul(y, e, n), n);
    y.r = {};
  }
  const Ball e = sub(u, mul(mid, y, N + 2), N + 2);
  const XD eps = abs_upper(e);
  if (!le(eps, pow2(-1))) throw std::runtime_error("xb: Newton inverse did not converge");
  const XD one_minus = dn_sub(xd(1.0), eps);
  const XD r1 = up_div(up_mul(abs_upper(y), eps), one_minus);
  const XD r2 = is_zero(b.r) ? XD{} : up_div(b.r, dn_mul(abs_lower(mid), lb));
  y.r = up_add(r1, r2);
  return y;
}
inline Ball div(const Ball& a, const Ball& b, int N) { return mul(a, inv(b, N + 1), N); }
// 1/sqrt(v) for a ball of positive numbers: with Z the Newton centre and
// e = 1 - w Z^2, 1/sqrt(w) = Z (1-e)^(-1/2) and |(1-e)^(-1/2) - 1| <= |e|/(1-|e|).
inline Ball inv_sqrt(const Ball& v, int N) {
  if (abs_lower(v).m == 0 || !(v.c[0].m > 0))
    throw std::domain_error("xb: inv_sqrt needs a positive ball");
  const Ball mid = centre(v);
  const Ball u = one();
  int64_t e = v.c[0].e;
  double m = v.c[0].m;
  if (e % 2 != 0) {
    m *= 2;
    e -= 1;
  }
  Ball z = exact_xd(mk(1.0 / std::sqrt(m), -e / 2));
  for (int bits = 50; bits < 53 * N + 8; bits *= 2) {
    const int n = std::min(N, bits / 26 + 2);
    const Ball err = sub(u, mul(mid, mul(z, z, n + 1), n + 1), n + 1);
    z = add(z, scale2(mul(z, err, n), -1), n);
    z.r = {};
  }
  const XD eps = abs_upper(sub(u, mul(v, mul(z, z, N + 2), N + 2), N + 2));
  if (!le(eps, pow2(-1))) throw std::runtime_error("xb: inv_sqrt did not converge");
  z.r = up_div(up_mul(abs_upper(z), eps), dn_sub(xd(1.0), eps));
  return z;
}
inline Ball sqrt(const Ball& v, int N) { return mul(v, inv_sqrt(v, N + 1), N); }

// ---------------------------------------------------------------- comparisons
// Exact comparison of every member of the ball with an exact number t:
// +1 if all members are > t, -1 if all are < t, 0 otherwise.
inline int compare(const Ball& a, const Terms& t) {
  Terms lo = a.c, hi = a.c;
  lo.push_back(xneg(a.r));
  hi.push_back(a.r);
  for (const XD& x : t) {
    lo.push_back(xneg(x));
    hi.push_back(xneg(x));
  }
  if (sign_of(lo) > 0) return 1;
  if (sign_of(hi) < 0) return -1;
  return 0;
}
inline int compare_d(const Ball& a, double t) { return compare(a, t == 0 ? Terms{} : Terms{xd(t)}); }
inline bool all_positive(const Ball& a) { return compare(a, {}) > 0; }
inline double approx(const Ball& a) { return a.c.empty() ? 0.0 : approx(a.c[0]); }
// log2 of the relative radius (for diagnostics).
inline double log2_rel_radius(const Ball& a) {
  if (is_zero(a.r)) return -INFINITY;
  const XD lb = abs_lower(a);
  if (lb.m == 0) return INFINITY;
  return std::log2(a.r.m / lb.m) + static_cast<double>(a.r.e - lb.e);
}

// ---------------------------------------------------------------- decision
// If the closed enclosure lies strictly between the two rounding midpoints
// around a binary64 y, every member rounds to y (ties-to-even irrelevant).
// The comparisons with the midpoints (y + y^-)/2, (y + y^+)/2 are exact.
inline bool decide(const Ball& f, double& answer) {
  double y = approx(f);
  if (!(y >= 0)) y = 0.0;
  if (y > 1) y = 1.0;
  auto mid = [](double a, double b) {
    Terms t;
    if (a != 0) t.push_back(xscale(xd(a), -1));
    if (b != 0) t.push_back(xscale(xd(b), -1));
    return t;
  };
  for (int iter = 0; iter < 8; ++iter) {
    const double lo = std::nextafter(y, -INFINITY), hi = std::nextafter(y, INFINITY);
    const Terms mlo = mid(y, lo), mhi = mid(y, hi);
    const int c_lo = compare(f, mlo), c_hi = compare(f, mhi);
    if (c_lo > 0 && c_hi < 0) {
      answer = y == 0 ? 0.0 : y;
      return true;
    }
    if (c_lo < 0) {  // whole enclosure below (y + y^-)/2
      y = lo;
      continue;
    }
    if (c_hi > 0) {  // whole enclosure above (y + y^+)/2
      y = hi;
      continue;
    }
    return false;  // the enclosure meets a midpoint
  }
  return false;
}

}  // namespace xb
