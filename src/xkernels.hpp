#pragma once
// Elementary and special-function kernels on xb::Ball (xball.hpp), using
// binary64 operations only.  Every kernel returns a ball that contains the
// exact function value for every member of its argument balls; the number of
// words N sets the working precision (about 53 N bits).  Series are cut with
// rigorous tail bounds and continued fractions are bracketed by consecutive
// convergents, so truncation never affects soundness, only the radius.  As N
// grows (for an argument ball whose radius shrinks accordingly) the radius of
// every kernel tends to 0.  The statements and proofs are in
// docs/CR_FAMILIES.md, section "Kernels".
#include <cmath>
#include <map>
#include <stdexcept>

#include "xball.hpp"
#include "xstirling.hpp"

namespace xb {

// Thrown when an argument ball is too wide for a kernel to give a useful
// enclosure.  The Ziv driver catches it and retries with more words.
struct Imprecise : std::runtime_error {
  using std::runtime_error::runtime_error;
};

constexpr long kSeriesCap = 20000000;

inline Ball zero() { return Ball{}; }
inline bool is_exact_zero(const Ball& a) { return a.c.empty() && is_zero(a.r); }
// An int64 as an exact ball (two terms, each exactly representable).
inline Ball int_ball(int64_t v) {
  const int64_t hi = v / (int64_t(1) << 32), lo = v - hi * (int64_t(1) << 32);
  Terms t;
  if (hi != 0) t.push_back(xscale(xd(static_cast<double>(hi)), 32));
  if (lo != 0) t.push_back(xd(static_cast<double>(lo)));
  return exact_terms(t);
}
inline Ball sum_exact(std::initializer_list<double> v) {
  Terms t;
  for (double d : v)
    if (d != 0) t.push_back(xd(d));
  return exact_terms(t);
}
// tail <= |sum| 2^-bits, using a lower bound of |sum| (false if it is 0).
inline bool rel_small(const XD& tail, const Ball& sum, int bits) {
  if (is_zero(tail)) return true;
  const XD lo = abs_lower(sum);
  if (is_zero(lo)) return false;
  return le(tail, xscale(lo, -bits));
}
inline double log2_approx(const XD& a) {
  return a.m == 0 ? -INFINITY : static_cast<double>(a.e) + std::log2(std::fabs(a.m));
}
inline double log2_approx(const Ball& a) { return a.c.empty() ? -INFINITY : log2_approx(a.c[0]); }
// Ball of a decimal integer string (optional leading '-'), exact.
inline Ball decimal_ball(const char* s) {
  bool negative = false;
  if (*s == '-') {
    negative = true;
    ++s;
  }
  Terms v;
  while (*s) {
    double chunk = 0, scale = 1;
    for (int i = 0; i < 15 && *s; ++i, ++s) {
      chunk = chunk * 10 + (*s - '0');
      scale *= 10;
    }
    Terms nv;
    for (const XD& t : v) {
      const XPair p = two_prod(t, xd(scale));
      if (p.s.m != 0) nv.push_back(p.s);
      if (p.t.m != 0) nv.push_back(p.t);
    }
    if (chunk != 0) nv.push_back(xd(chunk));
    renorm(nv);
    v.swap(nv);
  }
  Ball b = exact_terms(v);
  return negative ? neg(b) : b;
}

// ---------------------------------------------------------------- constants
// ln 2 = 2 atanh(1/3) = sum_j 2 / ((2j+1) 3^(2j+1)); the tail after the term
// with 3^-(2J+1) is at most (9/8) 2 / ((2J+3) 3^(2J+3)).
inline Ball compute_ln2(int N) {
  const int W = N + 1;
  Ball p = div_d(one(), 3.0, W), sum = p;
  for (int j = 1;; ++j) {
    p = div_d(p, 9.0, W);
    sum = add(sum, div_d(p, 2.0 * j + 1, W), W);
    const XD tail = up_mul(abs_upper(p), xd(1.0 / 8));  // >= (9/8) p / 9 / (2j+3)
    if (le(tail, pow2(-(53 * W + 8)))) {
      sum.r = up_add(sum.r, tail);
      break;
    }
  }
  return scale2(sum, 1);
}
// atan(1/k) = sum_j (-1)^j / ((2j+1) k^(2j+1)), alternating with decreasing
// terms: the tail is bounded by the first omitted term.
inline Ball atan_inv_int(double k, int W) {
  Ball p = div_d(one(), k, W), sum = p;
  const double k2 = k * k;
  for (int j = 1;; ++j) {
    p = div_d(p, k2, W);
    const Ball t = div_d(p, 2.0 * j + 1, W);
    sum = (j % 2) ? sub(sum, t, W) : add(sum, t, W);
    const XD next = abs_upper(div_d(p, k2, W));
    if (le(next, pow2(-(53 * W + 8)))) {
      sum.r = up_add(sum.r, next);
      break;
    }
  }
  return sum;
}
// Machin: pi = 16 atan(1/5) - 4 atan(1/239).
inline Ball compute_pi(int N) {
  const int W = N + 1;
  return sub(scale2(atan_inv_int(5.0, W), 4), scale2(atan_inv_int(239.0, W), 2), W);
}
inline const Ball& cached(std::map<int, Ball>& cache, int N, Ball (*f)(int)) {
  auto it = cache.find(N);
  if (it == cache.end()) it = cache.emplace(N, f(N)).first;
  return it->second;
}
inline const Ball& ln2(int N) {
  static std::map<int, Ball> cache;
  return cached(cache, N, compute_ln2);
}
inline const Ball& pi(int N) {
  static std::map<int, Ball> cache;
  return cached(cache, N, compute_pi);
}
inline Ball compute_inv_sqrt_2pi(int N) { return inv_sqrt(scale2(pi(N + 1), 1), N); }
inline const Ball& inv_sqrt_2pi(int N) {
  static std::map<int, Ball> cache;
  return cached(cache, N, compute_inv_sqrt_2pi);
}

// ---------------------------------------------------------------- exp
// exp(x) = 2^k exp(r)^(2^J) with r = (x - k ln 2) / 2^J, |r| <= 1/2, and
// exp(r) = sum_{n<=M} r^n/n! + R_M, |R_M| <= 2 |r|^(M+1)/(M+1)!.  For
// x < -2^52, exp(x) <= 2^x gives the ball [0 +- 2^(-2^52)].
// (In every series loop below a binary64 estimate of log2|term| only decides
// when to evaluate the rigorous tail bound; it never replaces it.)
inline Ball exp(const Ball& x, int N) {
  if (is_exact_zero(x)) return one();
  if (compare_d(x, -0x1p52) < 0) {
    Ball b;
    b.r = pow2(-(int64_t(1) << 52));
    return b;
  }
  if (compare_d(x, 0x1p52) != -1) throw std::overflow_error("xb::exp: argument not below 2^52");
  const double xa = approx(x);
  const double kd = std::nearbyint(xa / 0.69314718055994531);
  const int W = N + 1;
  Ball r = x;
  if (kd != 0) {
    const int extra = 1 + static_cast<int>(std::log2(std::fabs(kd)) + 1) / 53;
    r = sub(x, mul_d(ln2(W + extra), kd, W + extra), W + extra);
  }
  int64_t J64 = std::max(4, static_cast<int>(std::sqrt(53.0 * W) / 2));
  const XD ra = abs_upper(r);
  // ilog2 is a 64-bit exponent (about -2^32 for r = -exp(-3e9)): no int cast.
  if (!is_zero(ra)) J64 = std::max<int64_t>(J64, ilog2(ra) + 2);
  if (J64 > 4000) throw Imprecise("xb::exp: argument ball too wide");
  const int J = static_cast<int>(J64);
  const Ball v = scale2(r, -J);
  const XD va = abs_upper(v);
  const double lva = log2_approx(va), target = -(53.0 * W + 8);
  Ball sum = one(), term = one();
  for (long n = 1;; ++n) {
    if (n > kSeriesCap) throw std::runtime_error("xb::exp: series cap");
    term = div_d(mul(term, v, W), static_cast<double>(n), W);
    sum = add(sum, term, W);
    if (log2_approx(term) + lva - std::log2(n + 1.0) + 1 > target + 2 && !is_exact_zero(term)) continue;
    const XD tail = up_mul(up_mul(abs_upper(term), va), up_div(xd(2.0), xd(static_cast<double>(n + 1))));
    if (le(tail, pow2(-(53 * W + 8)))) {
      sum.r = up_add(sum.r, tail);
      break;
    }
  }
  for (int j = 0; j < J; ++j) sum = mul(sum, sum, W);
  return scale2(sum, static_cast<int64_t>(kd));
}

// expm1(x): for |x| < 1/2 the Taylor series of expm1(x/2^J) followed by J
// doublings expm1(2v) = expm1(v) (expm1(v) + 2), which keep the relative
// accuracy; otherwise exp(x) - 1 (no cancellation since |e^x - 1| > 0.39).
inline Ball expm1(const Ball& x, int N) {
  if (is_exact_zero(x)) return zero();
  const double xa = approx(x);
  if (!(std::fabs(xa) < 0.5)) return sub(exp(x, N), one(), N + 1);
  const int W = N + 1;
  const XD xu = abs_upper(x);
  if (!le(xu, xd(0.75))) throw Imprecise("xb::expm1: argument ball too wide");
  const int J0 = std::max(2, static_cast<int>(std::sqrt(53.0 * W) / 2));
  const int J = is_zero(xu) ? 0 : static_cast<int>(std::max<int64_t>(0, J0 + ilog2(xu) + 1));
  const Ball v = scale2(x, -J);
  const XD va = abs_upper(v);
  const double lva = log2_approx(va), target = lva - (53.0 * W + 8);
  Ball sum = v, term = v;
  for (long n = 2;; ++n) {
    if (n > kSeriesCap) throw std::runtime_error("xb::expm1: series cap");
    if (is_exact_zero(term)) break;
    term = div_d(mul(term, v, W), static_cast<double>(n), W);
    sum = add(sum, term, W);
    if (log2_approx(term) + lva - std::log2(n + 1.0) + 1 > target + 2 && !is_exact_zero(term)) continue;
    const XD tail = up_mul(up_mul(abs_upper(term), va), up_div(xd(2.0), xd(static_cast<double>(n + 1))));
    if (rel_small(tail, sum, 53 * W + 8) || le(tail, xscale(va, -(53 * W + 8)))) {
      sum.r = up_add(sum.r, tail);
      break;
    }
  }
  for (int j = 0; j < J; ++j) sum = mul(sum, add_d(sum, 2.0, W), W);
  return sum;
}

// ---------------------------------------------------------------- log
// 2 atanh(s) = 2 sum_k s^(2k+1)/(2k+1) for |s| <= 1/2, with the tail after
// the term s^(2k+1) at most 2 |s|^(2k+3) / ((2k+3)(1 - s^2)).
inline Ball two_atanh(const Ball& s, int W) {
  const Ball s2 = mul(s, s, W);
  const XD s2u = abs_upper(s2);
  if (!le(s2u, xd(0.25))) throw Imprecise("xb::log: argument ball too wide");
  const double ls2 = log2_approx(s2u), target = -(53.0 * W + 8);
  Ball sum = s, term = s;
  for (long k = 1;; ++k) {
    if (k > kSeriesCap) throw std::runtime_error("xb::log: series cap");
    if (is_exact_zero(term)) break;
    term = mul(term, s2, W);
    sum = add(sum, div_d(term, 2.0 * k + 1, W), W);
    if (log2_approx(term) + ls2 - log2_approx(sum) > target + 2 && !is_exact_zero(term)) continue;
    // tail <= |term| s^2 / (2k+3) / (1 - s^2) <= |term| s^2 (4/3) / (2k+3)
    const XD tail = up_mul(up_mul(abs_upper(term), s2u), up_div(xd(4.0 / 3 * 1.0000001), xd(2.0 * k + 3)));
    if (rel_small(tail, sum, 53 * W + 8)) {
      sum.r = up_add(sum.r, tail);
      break;
    }
    if (k > 64 && is_zero(abs_lower(sum)) && le(tail, pow2(-(53 * W + 8)))) {
      sum.r = up_add(sum.r, tail);
      break;
    }
  }
  return scale2(sum, 1);
}
inline void check_log_domain(const Ball& x) {
  if (!all_positive(x)) {
    if (compare(x, {}) < 0 || is_exact_zero(x)) throw std::domain_error("xb::log: non-positive argument");
    throw Imprecise("xb::log: argument ball contains 0");
  }
}
// Plain reduction: y = x 2^-E in [0.7, 1.42), log x = E ln 2 + 2 atanh((y-1)/(y+1)).
inline Ball log_plain(const Ball& x, int N) {
  check_log_domain(x);
  int64_t E = x.c[0].e;
  if (x.c[0].m < 0.70710678118654752) E -= 1;
  const int W = N + 1;
  const Ball y = scale2(x, -E);
  Ball out = two_atanh(div(sub(y, one(), W + 1), add(y, one(), W + 1), W), W);
  if (E != 0) out = add(out, mul(ln2(W + 1), int_ball(E), W + 1), W);
  return out;
}
// log(j/128) for 90 <= j <= 182, cached per precision.
inline const Ball& log_grid(int j, int N) {
  static std::map<std::pair<int, int>, Ball> cache;
  const auto key = std::make_pair(j, N);
  auto it = cache.find(key);
  if (it == cache.end()) it = cache.emplace(key, log_plain(exact(j / 128.0), N + 1)).first;
  return it->second;
}
// log(x) = E ln 2 + log(c) + 2 atanh(s), y = x 2^-E in [0.7, 1.42), c = j/128
// the grid point nearest to y, z = y/c, s = (z-1)/(z+1), |s| < 1/500.  For
// |y - 1| < 1/256 (j = 128) no division happens and y - 1 is formed from the
// exact centre, so log keeps relative accuracy near 1 (log1p(u) = log(1 + u)
// with 1 + u formed exactly).
inline Ball log(const Ball& x, int N) {
  check_log_domain(x);
  int64_t E = x.c[0].e;
  if (x.c[0].m < 0.70710678118654752) E -= 1;
  const int W = N + 1;
  const Ball y = scale2(x, -E);
  const int j = std::min(182, std::max(90, static_cast<int>(std::nearbyint(approx(y) * 128))));
  Ball out;
  if (j == 128) {
    out = two_atanh(div(sub(y, one(), W + 1), add(y, one(), W + 1), W), W);
  } else {
    const Ball z = div_d(y, j / 128.0, W + 1);
    out = add(two_atanh(div(sub(z, one(), W + 1), add(z, one(), W + 1), W + 1), W + 1), log_grid(j, W + 1), W);
  }
  if (E != 0) {
    const int extra = 1 + static_cast<int>(std::log2(std::fabs(static_cast<double>(E))) + 1) / 53;
    out = add(out, mul(ln2(W + extra), int_ball(E), W + extra), W);
  }
  return out;
}
inline Ball log1p(const Ball& u, int N) { return log(add(one(), u, N + 2 + static_cast<int>(u.c.size())), N); }
// x^a = exp(a log x) for a ball of positive numbers.
inline Ball pow(const Ball& x, double a, int N) {
  if (a == 0) return one();
  if (a == 1) return x;
  return exp(mul_d(log(x, N + 1), a, N + 1), N);
}

// ---------------------------------------------------------------- atan
// Series: the alternating sum (-1)^j x^(2j+1)/(2j+1), |x| <= 1, whose tail is
// bounded by the first omitted term.
inline Ball atan_series(const Ball& x, int W) {
  const Ball x2 = mul(x, x, W);
  const XD x2u = abs_upper(x2), xr = abs_upper(x);
  const double lx2 = log2_approx(x2u), target = -(53.0 * W + 8);
  Ball sum = x, term = x;
  for (long k = 1;; ++k) {
    if (k > kSeriesCap) throw std::runtime_error("xb::atan: series cap");
    if (is_exact_zero(term)) break;
    term = neg(mul(term, x2, W));
    sum = add(sum, div_d(term, 2.0 * k + 1, W), W);
    if (log2_approx(term) + lx2 - log2_approx(sum) > target + 2 && !is_exact_zero(term)) continue;
    const XD next = up_div(up_mul(abs_upper(term), x2u), xd(2.0 * k + 3));
    if (rel_small(next, sum, 53 * W + 8) || le(next, xscale(xr, -(53 * W + 8)))) {
      sum.r = up_add(sum.r, next);
      break;
    }
  }
  return sum;
}
// Reference reduction (used for the grid constants): J halvings
// x <- x / (1 + sqrt(1 + x^2)) (atan x = 2 atan of the new x).
inline Ball atan_halving(Ball x, int W) {
  const XD xu = abs_upper(x);
  if (!le(xu, xd(1.5))) throw Imprecise("xb::atan: argument ball too wide");
  const int J0 = std::max(3, static_cast<int>(std::sqrt(53.0 * W) / 2));
  const int J = is_zero(xu) ? 0 : static_cast<int>(std::max<int64_t>(0, J0 + ilog2(xu) + 1));
  for (int j = 0; j < J; ++j) x = div(x, add(one(), sqrt(add(one(), mul(x, x, W), W), W), W), W);
  return scale2(atan_series(x, W), J);
}
// atan(j/64), 1 <= j <= 64, cached per precision.
inline const Ball& atan_grid(int j, int W) {
  static std::map<std::pair<int, int>, Ball> cache;
  const auto key = std::make_pair(j, W);
  auto it = cache.find(key);
  if (it == cache.end()) it = cache.emplace(key, atan_halving(exact(j / 64.0), W + 1)).first;
  return it->second;
}
// |x| <= 1: atan(x) = atan(c) + atan((x - c)/(1 + x c)) with c = j/64 the
// grid point nearest to x (x - c formed from the exact centre); for
// |x| < 1/128 (j = 0) the series is applied to x itself.
inline Ball atan_core(const Ball& x, int W) {
  const XD xu = abs_upper(x);
  if (!le(xu, xd(1.5))) throw Imprecise("xb::atan: argument ball too wide");
  const double xa = approx(x);
  const int j = std::min(64, static_cast<int>(std::nearbyint(std::fabs(xa) * 64)));
  if (j == 0) return atan_series(x, W);
  const double c = (xa < 0 ? -j : j) / 64.0;
  const Ball t = div(sub(x, exact(c), W + 1), add(one(), mul_d(x, c, W + 1), W + 1), W + 1);
  const Ball base = xa < 0 ? neg(atan_grid(j, W + 1)) : atan_grid(j, W + 1);
  return add(base, atan_series(t, W + 1), W);
}
inline Ball atan(const Ball& x, int N) {
  const int W = N + 1;
  const double xa = approx(x);
  if (std::fabs(xa) <= 1) return atan_core(x, W);
  const Ball r = atan_core(inv(x, W), W);
  const Ball half_pi = scale2(pi(W), -1);
  return xa > 0 ? sub(half_pi, r, W) : sub(neg(half_pi), r, W);
}

// ---------------------------------------------------------------- normal
// phi(z) = exp(-z^2/2) / sqrt(2 pi).
inline Ball phi_pdf(const Ball& z, int N) {
  return mul(exp(neg(scale2(mul(z, z, N + 1), -1)), N + 1), inv_sqrt_2pi(N + 1), N);
}
// S(z) = sum_{n>=from} z^(2n+1)/(1*3*...*(2n+1)), so that
// Phi(z) = 1/2 + phi(z) S(z) (from = 0).  The ratio of consecutive terms is
// q_n = z^2/(2n+3), decreasing in n, so the tail after term n is at most
// |term_n| q_n/(1 - q_n).
inline Ball series_S(const Ball& z, int N, int from = 0) {
  const int W = N + 1;
  const Ball z2 = mul(z, z, W);
  const XD z2u = abs_upper(z2);
  Ball term = z, sum;
  XD first;
  bool any = false;
  if (from == 0) {
    sum = z;
    first = abs_upper(z);
    any = true;
  }
  for (long n = 1;; ++n) {
    if (n > kSeriesCap) throw std::runtime_error("xb::series_S: series cap");
    term = div_d(mul(term, z2, W), 2.0 * n + 1, W);
    if (n >= from) {
      if (!any) first = abs_upper(term);
      sum = any ? add(sum, term, W) : term;
      any = true;
    }
    if (is_exact_zero(term)) break;
    const XD q = up_div(z2u, xd(2.0 * n + 3));
    if (!any || !le(q, xd(0.5))) continue;
    const XD tail = up_mul(abs_upper(term), up_mul(q, xd(2.0)));
    if (rel_small(tail, sum, 53 * W + 8) || le(tail, xscale(first, -(53 * W + 8)))) {
      sum.r = up_add(sum.r, tail);
      break;
    }
  }
  return sum;
}
// Threshold between the series and the continued fraction.
inline double normal_t0(int N) { return std::min(30.0, std::max(3.0, std::sqrt(53.0 * N) / 2)); }
// Mills ratio R(t) = (1 - Phi(t))/phi(t) for t > 0.  Large t: Laplace's
// continued fraction 1/(t+ 1/(t+ 2/(t+ ...))), whose consecutive convergents
// bracket R(t) (positive partial numerators and denominators); the hull of
// two convergents is returned.  Small t: R = 1/(2 phi(t)) - S(t).
inline Ball mills(const Ball& t, int N) {
  if (!all_positive(t)) throw Imprecise("xb::mills: argument ball not positive");
  const double ta = approx(t);
  if (ta < normal_t0(N)) {
    const int W = N + 1 + static_cast<int>(ta * ta * 0.73 / 53);
    const Ball e = exp(scale2(mul(t, t, W), -1), W);  // exp(t^2/2)
    const Ball half_inv_phi = scale2(mul(e, inv(inv_sqrt_2pi(W), W), W), -1);
    return sub(half_inv_phi, series_S(t, W), N + 1);
  }
  const int W = N + 1;
  Ball p_old = one(), p = zero(), q_old = zero(), q = one();
  double log2_num = 0;
  const double goal = -(53.0 * W + 10) - std::log2(ta + 1);
  for (long i = 1;; ++i) {
    if (i > kSeriesCap) throw std::runtime_error("xb::mills: continued fraction cap");
    const double a = i == 1 ? 1.0 : static_cast<double>(i - 1);
    const Ball p_new = add(mul(p, t, W), mul_d(p_old, a, W), W);
    const Ball q_new = add(mul(q, t, W), mul_d(q_old, a, W), W);
    p_old = p;
    p = p_new;
    q_old = q;
    q = q_new;
    log2_num += std::log2(a);
    if (i >= 2 && log2_num - log2_approx(q) - log2_approx(q_old) < goal) break;
  }
  return hull(div(p, q, W), div(p_old, q_old, W), N + 1);
}
// Phi(z) for a ball z.
inline Ball Phi(const Ball& z, int N) {
  const double za = approx(z), t0 = normal_t0(N);
  if (za >= t0) return sub(one(), mul(phi_pdf(z, N + 1), mills(z, N + 1), N + 1), N + 1);
  if (za <= -t0) return mul(phi_pdf(z, N + 1), mills(neg(z), N + 1), N + 1);
  const int W = N + 1 + (za < 0 ? static_cast<int>(za * za * 0.73 / 53) + 1 : 0);
  const Ball half = exact(0.5);
  return add(half, mul(phi_pdf(z, W), series_S(z, W), W), N + 1);
}
// Q(t) = 1 - Phi(t) = Phi(-t).
inline Ball Phi_upper(const Ball& t, int N) { return Phi(neg(t), N); }

// ---------------------------------------------------------------- log Gamma
inline const Ball& stirling_coef(int k, int N) {  // c_k, k = 1..kStirlingTerms
  static std::map<std::pair<int, int>, Ball> cache;
  const auto key = std::make_pair(k, N);
  auto it = cache.find(key);
  if (it == cache.end()) {
    const StirlingCoef& c = kStirling[k - 1];
    Ball num = decimal_ball(c.num), den = decimal_ball(c.den);
    it = cache.emplace(key, div_exact(num, den, N)).first;
  }
  return it->second;
}
inline const Ball& half_log_2pi(int N) {
  static std::map<int, Ball> cache;
  auto it = cache.find(N);
  if (it == cache.end()) {
    const Ball v = scale2(log(scale2(pi(N + 1), 1), N + 1), -1);
    it = cache.emplace(N, v).first;
  }
  return it->second;
}
// ln Gamma(z) for a ball of positive numbers: shift to w = z + m large enough
// that the Stirling remainder bound |c_{K+1}| w^(-2K-1) is below the target,
// then ln Gamma(z) = ln Gamma(w) - ln(z (z+1) ... (z+m-1)).
inline Ball lngamma(const Ball& z, int N) {
  if (!all_positive(z)) throw Imprecise("xb::lngamma: argument ball not positive");
  const int W = N + 2;
  const double target = 53.0 * W + 8;
  const double za = approx(z);
  // Aim at K terms (cheap shift multiplications versus series terms); the
  // shift makes |c_{K+1}| w^(-2K-1) <= 2^-target.
  const int K = std::min(kStirlingTerms - 1, std::max(8, static_cast<int>(target / 11)));
  const double lc = log2_approx(abs_upper(stirling_coef(K + 1, W)));
  const double wmin = std::max(8.0, std::exp2((lc + target + 2) / (2.0 * K + 1)));
  long m = 0;
  if (za < wmin) m = static_cast<long>(std::ceil(wmin - za));
  Ball w = z, logprod;
  if (m > 0) {
    Ball prod = z;
    for (long i = 1; i < m; ++i) prod = mul(prod, add(z, exact(static_cast<double>(i)), W), W);
    logprod = log(prod, W);
    w = add(z, exact(static_cast<double>(m)), W);
  }
  const Ball lw = log(w, W);
  Ball s = sub(sub(mul(sub(w, exact(0.5), W), lw, W), w, W), neg(half_log_2pi(W)), W);
  const Ball wi = inv(w, W);
  const Ball wi2 = mul(wi, wi, W);
  const XD wiu = abs_upper(wi), wiu2 = up_mul(wiu, wiu);
  Ball pw = wi;           // w^(1-2k)
  XD bpow = up_mul(wiu2, wiu);  // upper bound of w^(-2k-1)
  bool done = false;
  for (int k = 1; k < kStirlingTerms; ++k) {
    s = add(s, mul(stirling_coef(k, W), pw, W), W);
    pw = mul(pw, wi2, W);
    // remainder after k terms: |c_{k+1}| w^(-2k-1) (DLMF 5.11(ii))
    if (log2_approx(stirling_coef(k + 1, W)) + log2_approx(bpow) < -target - 2 || k + 1 == kStirlingTerms) {
      const XD bound = up_mul(abs_upper(stirling_coef(k + 1, W)), bpow);
      if (le(bound, pow2(-static_cast<int64_t>(target))) || rel_small(bound, s, static_cast<int>(target))) {
        s.r = up_add(s.r, bound);
        done = true;
        break;
      }
    }
    bpow = up_mul(bpow, wiu2);
  }
  if (!done) throw Imprecise("xb::lngamma: Stirling series did not reach the target");
  return m > 0 ? sub(s, logprod, N + 1) : s;
}

// ---------------------------------------------------------------- incomplete gamma
// Regularised lower incomplete gamma P(a, y), a > 0 (a double), y >= 0 ball:
// P(a,y) = y^a e^-y / Gamma(a+1) sum_n y^n / ((a+1)...(a+n)).  Positive
// terms; once q = y/(a+n+1) <= 1/2 the tail after term n is <= 2 q |term_n|.
// Upper-tail shortcut: for y > a - 1, Gamma(a,y) <= y^(a-1) e^-y max(1,
// y/(y-a+1)); if that bound over Gamma(a) is below 2^-(53N+64) the ball
// [1 +- bound] is returned.
inline Ball gamma_p(double a, const Ball& y, int N) {
  if (is_exact_zero(y)) return zero();
  if (!all_positive(y)) throw Imprecise("xb::gamma_p: argument ball not positive");
  const int W = N + 2;
  const double ya = approx(y);
  const Ball ly = log(y, W);
  if (ya > a + 1) {
    // log of the upper-tail bound: (a-1) log y - y - lnGamma(a) + log(max(1, y/(y-a+1)))
    Ball lb = sub(sub(mul_d(ly, a - 1, W), y, W), lngamma(exact(a), W), W);
    bool valid = true;
    if (a > 1) {
      const Ball gap = sub(y, sum_exact({a, -1.0}), W);
      valid = all_positive(gap);
      if (valid) lb = add(lb, log(div(y, gap, W), W), W);
    }
    if (valid && approx(lb) < -(53.0 * N + 64) * 0.6931471805599453) {
      const XD bound = abs_upper(exp(lb, W));
      Ball out = one();
      out.r = bound;
      return out;
    }
  }
  const Ball lp = sub(sub(mul_d(ly, a, W), y, W), lngamma(sum_exact({a, 1.0}), W), W);
  const Ball pref = exp(lp, W);
  const XD yu = abs_upper(y);
  Ball term = one(), sum = one();
  for (long n = 1;; ++n) {
    if (n > kSeriesCap) throw std::runtime_error("xb::gamma_p: series cap");
    term = div_exact(mul(term, y, W), sum_exact({a, static_cast<double>(n)}), W);
    sum = add(sum, term, W);
    const XD q = up_div(yu, xd(mw::down(a + static_cast<double>(n + 1))));
    if (!le(q, xd(0.5))) continue;
    const XD tail = up_mul(abs_upper(term), up_mul(q, xd(2.0)));
    if (rel_small(tail, sum, 53 * W + 8)) {
      sum.r = up_add(sum.r, tail);
      break;
    }
  }
  return mul(pref, sum, N + 1);
}

// ---------------------------------------------------------------- incomplete beta
// I_x(a,b) = x^a (1-x)^b / (a B(a,b)) sum_n (a+b)_n/(a+1)_n x^n (DLMF 8.17.8),
// positive terms with ratio rho_n = x (a+b+n)/(a+n+1) -> x monotonically, so
// the tail after term n is <= |term_n| rho/(1-rho), rho = max(x, rho_n) < 1.
// x and 1-x are passed separately so that both can be formed exactly.
inline Ball beta_direct(double a, double b, const Ball& x, const Ball& omx, int N) {
  const int W = N + 2;
  const Ball lbeta = sub(add(lngamma(exact(a), W), lngamma(exact(b), W), W), lngamma(sum_exact({a, b}), W), W);
  Ball lp = add(mul_d(log(x, W), a, W), mul_d(log(omx, W), b, W), W);
  lp = sub(sub(lp, log(exact(a), W), W), lbeta, W);
  const Ball pref = exp(lp, W);
  const XD xu = abs_upper(x);
  if (!le(xu, xd(0.999))) throw Imprecise("xb::beta_direct: x too close to 1");
  Ball term = one(), sum = one();
  for (long n = 1;; ++n) {
    if (n > kSeriesCap) throw std::runtime_error("xb::beta_direct: series cap");
    const double nd = static_cast<double>(n);
    term = div_exact(mul(mul(term, x, W), sum_exact({a, b, nd - 1}), W), sum_exact({a, nd}), W);
    sum = add(sum, term, W);
    // rho_n = x (a+b+n)/(a+n+1)
    const XD rho_n = up_div(up_mul(xu, xd(mw::up(mw::up(a + b) + nd))), xd(mw::down(mw::down(a + nd) + 1)));
    const XD rho = xmax(rho_n, xu);
    const XD gap = dn_sub(xd(1.0), rho);  // lower bound of 1 - rho
    if (is_zero(gap)) continue;
    const XD tail = up_div(up_mul(abs_upper(term), rho), gap);
    if (rel_small(tail, sum, 53 * W + 8)) {
      sum.r = up_add(sum.r, tail);
      break;
    }
  }
  return mul(pref, sum, N + 1);
}
inline Ball beta_i(double a, double b, const Ball& x, const Ball& omx, int N) {
  if (is_exact_zero(x)) return zero();
  if (is_exact_zero(omx)) return one();
  const double xa = approx(x);
  const bool direct = xa <= 0.5 || (xa <= 0.97 && xa <= a / (a + b));
  if (direct) return beta_direct(a, b, x, omx, N);
  return sub(one(), beta_direct(b, a, omx, x, N + 1), N + 1);
}

}  // namespace xb
