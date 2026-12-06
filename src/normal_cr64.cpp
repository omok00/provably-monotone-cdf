// Correctly rounded standard normal CDF with binary64 arithmetic only.
// Algorithm and proof: docs/NORMAL_CR64.md.
#include "normal_cr64.hpp"

#include <cfenv>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "multiword_ball.hpp"
#include "normal_tail_table.hpp"

namespace monotone_cdf {
namespace {
using namespace mw;

static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53,
              "IEEE binary64 required");

// ---------------------------------------------------------------- constants
// sum_{k>=0} sgn^k / ((2k+1) m^(2k+1)): atan(1/m) for sgn = -1, atanh(1/m)
// for sgn = +1.  The term ratio is at most 1/m^2 <= 1/4 in absolute value,
// so the tail after term k is at most 2 T_{k+1} in both cases.
template <int N>
Ball<N> arctan_inverse(double m, int sgn) {
  const double m2 = m * m;  // exact for the integers used here
  Ball<N> power = div_d(ball<N>(1.0), m);
  Ball<N> sum = power;
  const double tiny = std::ldexp(1.0, -(53 * N + 24));
  int k = 0;
  for (;;) {
    ++k;
    power = div_d(power, m2);
    const Ball<N> term = div_d(power, 2.0 * k + 1);
    sum = (sgn < 0 && (k & 1)) ? sub(sum, term) : add(sum, term);
    if (abs_upper(term) < tiny * sum.c[0]) break;
  }
  const double next = up(up(abs_upper(power) / m2) / (2.0 * k + 3));
  sum.r = up(sum.r + 2 * next);
  return sum;
}

template <int N>
struct Constants {
  Ball<N> ln2, inv_sqrt_2pi;
};

template <int N>
Constants<N> make_constants() {
  Constants<N> c;
  c.ln2 = scale2(arctan_inverse<N>(3, +1), 1);  // ln 2 = 2 atanh(1/3)
  const Ball<N> pi = sub(scale2(arctan_inverse<N>(5, -1), 4),  // Machin
                         scale2(arctan_inverse<N>(239, -1), 2));
  c.inv_sqrt_2pi = inv_sqrt(scale2(pi, 1));
  return c;
}

template <int N>
const Constants<N>& constants() {
  static const Constants<N> c = make_constants<N>();
  return c;
}

// ---------------------------------------------------------------- exp(-y)
constexpr int kExpHalvings = 8;

// For an exact ball y >= 0, returns E and sets k with e^{-y} in 2^{-k} E.
// y - k ln2 = r with |r| <= ln2/2 (+ tiny); e^{-r} = (e^{u})^(2^8) with
// u = -r/2^8, and e^u = sum_{n<=M} u^n/n! + tail, |tail| <= 2 |u|^(M+1)/(M+1)!.
template <int N>
Ball<N> exp_neg(const Ball<N>& y, int& k) {
  const Constants<N>& K = constants<N>();
  const double kd = std::nearbyint(y.c[0] * 1.4426950408889634);
  k = static_cast<int>(kd);
  const Ball<N> r = sub(y, mul_d(K.ln2, kd));
  const Ball<N> u = scale2(neg(r), -kExpHalvings);
  const double ub = abs_upper(u);
  if (!(ub <= 0.25)) throw std::runtime_error("normal_cr64: exp argument reduction failed");
  const double target = std::ldexp(1.0, -(53 * N + 16));
  double term = 1.0, next;  // term = ub^M / M!, next = ub^(M+1)/(M+1)!
  int M = 0;
  for (;;) {
    next = up(up(term * ub) / (M + 1));
    if (next < target) break;
    term = next;
    ++M;
  }
  const Ball<N> one = ball<N>(1.0);
  Ball<N> e = one;
  for (int n = M; n >= 1; --n) e = add(one, div_d(mul(u, e), n));
  e.r = up(e.r + 2 * next);
  for (int i = 0; i < kExpHalvings; ++i) e = mul(e, e);
  return e;
}

// Phi(x) lies in 2^{-k} m.
template <int N>
struct Scaled {
  Ball<N> m;
  int k;
};

// y = x^2/2 exactly (two words), for 2^-55 < |x| <= 40.
template <int N>
Ball<N> half_square(double a) {
  static_assert(N >= 2, "two words needed for an exact square");
  const TwoTerm sq = two_prod(a, a);
  Ball<N> y{};
  y.c[0] = sq.s * 0.5;
  y.c[1] = sq.e * 0.5;
  y.r = 0;
  return y;
}

// ---------------------------------------------------------------- series
// Phi(x) = 1/2 + sign(x) phi(a) S(a),  S(a) = sum_{n>=0} a^(2n+1)/(2n+1)!!.
// Terms are positive; t_{n+1}/t_n = a^2/(2n+3) decreases, so once
// a^2/(2n+5) <= 1/2 the tail after t_n is at most 2 t_{n+1}.
template <int N>
Scaled<N> phi_series(double x, int& terms) {
  const double a = std::fabs(x);
  const TwoTerm sq = two_prod(a, a);
  Ball<N> a2{};
  a2.c[0] = sq.s;
  a2.c[1] = sq.e;
  a2.r = 0;
  const double a2u = up(sq.s + std::fabs(sq.e));
  const double target = std::ldexp(1.0, -(53 * N + 16));
  Ball<N> term = ball<N>(a), sum = term;
  int n = 0;
  for (;;) {
    ++n;
    term = div_d(mul(term, a2), 2.0 * n + 1);
    sum = add(sum, term);
    if (2.0 * n + 5 >= 2 * a2u && abs_upper(term) < target * sum.c[0]) break;
    if (n > 100000) throw std::runtime_error("normal_cr64: series did not converge");
  }
  const double next = up(up(abs_upper(term) * a2u) / (2.0 * n + 3));
  sum.r = up(sum.r + 2 * next);
  terms = n;
  int k;
  const Ball<N> e = exp_neg(half_square<N>(a), k);
  const Ball<N> p = scale2(mul(mul(constants<N>().inv_sqrt_2pi, e), sum), -k);
  const Ball<N> half = ball<N>(0.5);
  return {x > 0 ? add(half, p) : sub(half, p), 0};
}

// ---------------------------------------------------------------- continued fraction
// Mills ratio R(t) = (1 - Phi(t))/phi(t) = 1/(t+ 1/(t+ 2/(t+ 3/(t+ ...)))),
// t > 0 (Laplace).  Partial numerators a_1 = 1, a_i = i-1 and denominators t
// are positive, so consecutive convergents P_i/Q_i bracket R(t).  The loop
// stops once a rigorous upper bound of |f_i - f_{i-1}| = a_1...a_i/(Q_i Q_{i-1})
// is at most 2^goal <= 2^-(53N+12)/t.  The bound uses only frexp exponents,
// up/down rounding and abs_lower, no library logarithm.  The rule affects
// only the width, never the soundness, of the bracket.
template <int N>
Ball<N> mills_cf(double t, int& steps) {
  Ball<N> p_old = ball<N>(1.0), p = ball<N>(0.0), q_old = ball<N>(0.0), q = ball<N>(1.0);
  double num_m = 1.0;  // a_1 ... a_i <= num_m 2^num_e
  long num_e = 0;
  long scale = 0;      // the true P_i, Q_i are 2^scale times the stored balls
  int et;
  std::frexp(t, &et);  // t < 2^et
  const long goal = -(53L * N + 12) - et;
  for (int i = 1;; ++i) {
    if (i > 200000) throw std::runtime_error("normal_cr64: continued fraction did not converge");
    const double a_i = i == 1 ? 1.0 : i - 1.0;
    const Ball<N> p_new = lin2(p, t, p_old, a_i);
    const Ball<N> q_new = lin2(q, t, q_old, a_i);
    p_old = p;
    p = p_new;
    q_old = q;
    q = q_new;
    {
      int ex;
      num_m = std::frexp(up(num_m * a_i), &ex);
      num_e += ex;
    }
    if (q.c[0] > 0x1p200) {
      p = scale2(p, -200);
      p_old = scale2(p_old, -200);
      q = scale2(q, -200);
      q_old = scale2(q_old, -200);
      scale += 200;
    }
    if (i >= 2) {
      const double ql = abs_lower(q), qol = abs_lower(q_old);  // <= Q_i, Q_{i-1} times 2^-scale
      if (ql > 0 && qol > 0) {
        int e1, e2, eb;
        const double m1 = std::frexp(ql, &e1), m2 = std::frexp(qol, &e2);
        const double b = up(num_m / down(m1 * m2));  // >= num_m / (m1 m2)
        std::frexp(b, &eb);                          // b < 2^eb
        // |f_i - f_{i-1}| <= b 2^(num_e - e1 - e2 - 2 scale) < 2^(eb + num_e - e1 - e2 - 2 scale)
        if (eb + num_e - e1 - e2 - 2 * scale <= goal) {
          steps = i;
          break;
        }
      }
    }
  }
  return hull(div(p, q), div(p_old, q_old));
}

// Phi(-t) = phi(t) R(t);  Phi(t) = 1 - phi(t) R(t).
template <int N>
Scaled<N> phi_cf(double x, int& terms) {
  const double t = std::fabs(x);
  int k;
  const Ball<N> e = exp_neg(half_square<N>(t), k);
  const Ball<N> m = mul(mul(constants<N>().inv_sqrt_2pi, e), mills_cf<N>(t, terms));
  if (x < 0) return {m, k};
  return {sub(ball<N>(1.0), scale2(m, -k)), 0};
}

// |x| below which the series is used (above: continued fraction).  Only the
// cost depends on these choices; both methods give sound enclosures.
#ifndef NORMAL_CR64_SERIES_LIMIT_2
#define NORMAL_CR64_SERIES_LIMIT_2 5.0
#endif
#ifndef NORMAL_CR64_SERIES_LIMIT_3
#define NORMAL_CR64_SERIES_LIMIT_3 6.0
#endif
#ifndef NORMAL_CR64_SERIES_LIMIT_6
#define NORMAL_CR64_SERIES_LIMIT_6 6.0
#endif
template <int N>
double series_limit() {
  return N <= 2 ? NORMAL_CR64_SERIES_LIMIT_2 : N == 3 ? NORMAL_CR64_SERIES_LIMIT_3 : NORMAL_CR64_SERIES_LIMIT_6;
}

// ---------------------------------------------------------------- decision
struct Mid {
  double a, b;  // 2^K (y + z)/2 = a + b exactly
};

Mid scaled_mid(double y, double z, int K) {
  const double ys = std::ldexp(y, K), zs = std::ldexp(z, K);
  const Mid mid{ys * 0.5, zs * 0.5};
  if (std::ldexp(ys, -K) != y || std::ldexp(zs, -K) != z || mid.a * 2 != ys || mid.b * 2 != zs)
    throw std::runtime_error("normal_cr64: inexact midpoint scaling");
  return mid;
}

// Sign of M + s r - (mid.a + mid.b), computed exactly (0: zero or unknown).
template <int N>
int compare_edge(const Ball<N>& m, double s, const Mid& mid) {
  constexpr int kCap = N + 3 + kNormMax;
  double v[kCap];
  int n = 0;
  for (int i = 0; i < N; ++i) v[n++] = m.c[i];
  v[n++] = s * m.r;
  v[n++] = -mid.a;
  v[n++] = -mid.b;
  return sign_of_sum(v, n, kCap);
}

// If the enclosure 2^{-K} [M - r, M + r] lies strictly between the two
// rounding midpoints around a binary64 y, then RN(Phi(x)) = y.
template <int N>
bool decide(const Scaled<N>& f, double& answer) {
  const Ball<N>& m = f.m;
  const int K = f.k;
  if (!(m.c[0] > 0) || !(abs_lower(m) > 0)) return false;
  double y = std::ldexp(m.c[0], -K);
  if (y == 0) y = std::numeric_limits<double>::denorm_min();
  for (int iter = 0; iter < 8; ++iter) {
    if (!(y > 0) || !(y < 1)) return false;
    const double below = std::nextafter(y, 0.0), above = std::nextafter(y, 2.0);
    const Mid lo = scaled_mid(y, below, K), hi = scaled_mid(y, above, K);
    const int above_lo = compare_edge(m, -1.0, lo);   // sign(M - r - mu_lo)
    const int below_hi = -compare_edge(m, 1.0, hi);   // sign(mu_hi - M - r)
    if (above_lo > 0 && below_hi > 0) {
      answer = y;
      return true;
    }
    if (above_lo <= 0) {
      if (compare_edge(m, 1.0, lo) < 0) {  // whole enclosure below mu_lo
        y = below;
        continue;
      }
      return false;  // the enclosure meets mu_lo
    }
    if (compare_edge(m, -1.0, hi) > 0) {  // whole enclosure above mu_hi
      y = above;
      continue;
    }
    return false;  // the enclosure meets mu_hi
  }
  return false;
}

// log2 of the largest radius r for which 2^{-K} 2r <= 2^-180 g(Phi(x)) holds
// for every value of the enclosure, g(F) = max(2^-1074, 2^(floor(log2 F)-52)).
template <int N>
double log2_allowed_radius(const Ball<N>& m, int K) {
  const double lb = abs_lower(m);
  if (!(lb > 0)) return -INFINITY;
  int e;
  std::frexp(lb, &e);  // F >= 2^{-K} lb >= 2^(e-1-K)
  return std::max(static_cast<double>(K) - 1255.0, static_cast<double>(e) - 234.0);
}

template <int N>
bool run_phase(double x, double& answer, NormalCr64Info* info, bool last) {
  const bool series = std::fabs(x) < series_limit<N>();
  int terms = 0;
  const Scaled<N> f = series ? phi_series<N>(x, terms) : phi_cf<N>(x, terms);
  const bool ok = decide(f, answer);
  const double rel = rel_radius(f.m);
  const double slack = f.m.r > 0 ? log2_allowed_radius(f.m, f.k) - std::log2(f.m.r) : INFINITY;
  if (info) {
    info->words = N;
    info->method = series ? 1 : 2;
    info->terms = terms;
    info->log2_rel_radius = std::log2(rel);
    info->slack_bits = slack;
  }
  if (!ok && last) {
    if (slack >= 0)
      throw std::runtime_error("normal_cr64: undecided although the enclosure is within the "
                               "certified 2^-180 ulp bound (certificate contradiction)");
    throw std::runtime_error("normal_cr64: final enclosure wider than the certified bound");
  }
  return ok;
}

bool in_phase_domain(double x) {
  return std::isfinite(x) && std::fabs(x) > 0x1p-55 && x > -40 && x < 9;
}

}  // namespace

void normal_cr64_check_environment() {
  if (std::fegetround() != FE_TONEAREST) throw std::runtime_error("round-to-nearest required");
  volatile double minimum = std::numeric_limits<double>::min(), half = 0.5;
  volatile double tiny = std::numeric_limits<double>::denorm_min(), two = 2.0;
  if (!(minimum * half > 0.0) || !(tiny * two > tiny))
    throw std::runtime_error("gradual underflow required (disable FTZ/DAZ)");
  // two_prod on vectors with known exact residuals (the third one exposes the
  // faulty MinGW-w64 software fma).
  struct Vec {
    double a, b, s, e;
  };
  static const Vec vecs[] = {
      {1 + 0x1p-30, 1 - 0x1p-30, 1.0, -0x1p-60},
      {0x1.fffffffffffffp-1, 0x1.0000000000001p0, 1.0, 0x1.ffffffffffffep-54},
      {0x1.123456789abcdp+0, 0x1.fedcba9876543p+0, 0x1.1198588df4473p+1, 0x1.476595fab5e9cp-54},
  };
  for (const Vec& v : vecs) {
    volatile double a = v.a, b = v.b;
    const mw::TwoTerm t = mw::two_prod(a, b);
    if (t.s != v.s || t.e != v.e) throw std::runtime_error("exact two_prod failed (bad fma?)");
  }
}

bool normal_cr64_phase(double x, int words, double& answer, NormalCr64Info* info) {
  if (!in_phase_domain(x)) return false;
  switch (words) {
    case 2: return run_phase<2>(x, answer, info, false);
    case 3: return run_phase<3>(x, answer, info, false);
    case 4: return run_phase<4>(x, answer, info, false);
    case 5: return run_phase<5>(x, answer, info, false);
    case 6: return run_phase<6>(x, answer, info, false);
    default: throw std::invalid_argument("normal_cr64_phase: words must be 2..6");
  }
}

double normal_cdf_cr64(double x, NormalCr64Info* info) {
  static const bool environment_checked = (normal_cr64_check_environment(), true);
  (void)environment_checked;
  if (std::fegetround() != FE_TONEAREST) throw std::runtime_error("round-to-nearest required");
  if (info) *info = NormalCr64Info{};
  double value;
  if (normal_tail_certified(x, value)) {  // x >= 7.5 or x <= -38.25 (pure table)
    if (info) info->path = 1;
    return value;
  }
  // The same proved shortcuts as normal_round_checked.
  if (std::isnan(x)) return std::numeric_limits<double>::quiet_NaN();
  if (x <= -40) return 0.0;
  if (x >= 9) return 1.0;
  if (std::fabs(x) <= 0x1p-55) return 0.5;
  if (info) info->path = 2;
  // An exception in an early phase only means that phase did not decide; the
  // 6-word phase is the one whose success is proved for every input
  // (docs/NORMAL_CR64_TERMINATION_KO.pdf).
  try {
    if (run_phase<2>(x, value, info, false)) return value;
  } catch (const std::runtime_error&) {
  }
  try {
    if (run_phase<3>(x, value, info, false)) return value;
  } catch (const std::runtime_error&) {
  }
  run_phase<6>(x, value, info, true);  // throws unless decided
  return value;
}

long normal_cr64_exact_renorm_count() { return mw::exact_renorm_count(); }

void normal_cr64_constant(int which, int words, double* centre, double* radius) {
  auto copy = [&](const auto& b, int n) {
    for (int i = 0; i < n; ++i) centre[i] = b.c[i];
    *radius = b.r;
  };
  auto pick = [&](const auto& c, int n) { copy(which == 0 ? c.ln2 : c.inv_sqrt_2pi, n); };
  switch (words) {
    case 2: pick(constants<2>(), 2); break;
    case 3: pick(constants<3>(), 3); break;
    case 4: pick(constants<4>(), 4); break;
    case 5: pick(constants<5>(), 5); break;
    case 6: pick(constants<6>(), 6); break;
    default: throw std::invalid_argument("normal_cr64_constant: words must be 2..6");
  }
}

}  // namespace monotone_cdf
