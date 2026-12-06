#include "cr_ziv.hpp"

#include <mpfr.h>

#include <cmath>
#include <limits>
#include <stdexcept>

namespace monocdf_cr {
namespace {
struct Mp {
  mpfr_t v;
  explicit Mp(mpfr_prec_t p) { mpfr_init2(v, p); }
  ~Mp() { mpfr_clear(v); }
  Mp(const Mp&) = delete;
  Mp& operator=(const Mp&) = delete;
};
// An enclosure lo <= value <= hi; every operation below rounds outward.
struct Interval {
  Mp lo, hi;
  explicit Interval(mpfr_prec_t p) : lo(p), hi(p) {}
};
void require(bool ok, const char* message) {
  if (!ok) throw std::invalid_argument(message);
}
bool positive_finite(double v) { return v > 0 && v < std::numeric_limits<double>::infinity(); }
double nan() { return std::numeric_limits<double>::quiet_NaN(); }

// z = (x - loc) / scale, scale > 0.  The subtraction of two doubles is exact
// only at ~2100 bits, so both steps are rounded outward.
void standardize(Interval& z, double x, double loc, double scale) {
  const mpfr_prec_t p = mpfr_get_prec(z.lo.v);
  Mp a(p);
  mpfr_set_d(a.v, x, MPFR_RNDN);  // exact: p >= 53
  mpfr_sub_d(z.lo.v, a.v, loc, MPFR_RNDD);
  mpfr_sub_d(z.hi.v, a.v, loc, MPFR_RNDU);
  mpfr_div_d(z.lo.v, z.lo.v, scale, MPFR_RNDD);
  mpfr_div_d(z.hi.v, z.hi.v, scale, MPFR_RNDU);
}
// out = 1 - exp(-t) for an enclosure 0 <= t.lo <= t.hi.
void one_minus_exp_neg(Interval& out, Interval& t) {
  mpfr_neg(out.lo.v, t.lo.v, MPFR_RNDN);        // exact
  mpfr_expm1(out.lo.v, out.lo.v, MPFR_RNDU);    // >= expm1(-t.lo), the largest
  mpfr_neg(out.lo.v, out.lo.v, MPFR_RNDN);      // lower bound of 1-exp(-t)
  mpfr_neg(out.hi.v, t.hi.v, MPFR_RNDN);
  mpfr_expm1(out.hi.v, out.hi.v, MPFR_RNDD);
  mpfr_neg(out.hi.v, out.hi.v, MPFR_RNDN);
}
bool decided(const Interval& f, double& answer) {
  const double a = mpfr_get_d(f.lo.v, MPFR_RNDN);
  const double b = mpfr_get_d(f.hi.v, MPFR_RNDN);
  if (a != b) return false;
  answer = a;
  return true;
}
template <class Enclose>
ZivResult ziv(ZivOptions options, Enclose enclose) {
  require(options.initial_precision >= 64 && options.initial_precision <= options.maximum_precision,
          "invalid precision budget");
  unsigned precision = options.initial_precision, attempts = 0;
  for (;;) {
    ++attempts;
    Interval f(precision);
    enclose(f, precision);
    double answer;
    if (decided(f, answer)) return {answer, precision, attempts};
    if (precision >= options.maximum_precision)
      throw std::runtime_error("rounding undecided at the precision budget; no value returned");
    precision = precision > options.maximum_precision / 2 ? options.maximum_precision : precision * 2;
  }
}
// Enclosures of the regularized incomplete gamma functions for integer k >= 1
// and exact t > 0:  P = e^-t sum_{n>=k} t^n/n!,  Q = e^-t sum_{j<k} t^j/j!.
// The smaller of the two is summed from positive terms (no cancellation) and
// the other is obtained as one minus it.
void gamma_pq(Interval& P, Interval& Q, unsigned k, const Mp& t, mpfr_prec_t p) {
  Interval e(p), term(p), sum(p);
  Mp minus_t(mpfr_get_prec(t.v));
  mpfr_neg(minus_t.v, t.v, MPFR_RNDN);  // exact
  mpfr_exp(e.lo.v, minus_t.v, MPFR_RNDD);
  mpfr_exp(e.hi.v, minus_t.v, MPFR_RNDU);
  mpfr_set_ui(term.lo.v, 1, MPFR_RNDN);
  mpfr_set_ui(term.hi.v, 1, MPFR_RNDN);
  auto advance = [&](unsigned long n) {  // term_n = term_{n-1} * t / n, all positive
    mpfr_mul(term.lo.v, term.lo.v, t.v, MPFR_RNDD);
    mpfr_div_ui(term.lo.v, term.lo.v, n, MPFR_RNDD);
    mpfr_mul(term.hi.v, term.hi.v, t.v, MPFR_RNDU);
    mpfr_div_ui(term.hi.v, term.hi.v, n, MPFR_RNDU);
  };
  if (mpfr_cmp_ui(t.v, k) < 0) {
    for (unsigned long n = 1; n <= k; ++n) advance(n);  // term = t^k/k!
    mpfr_set(sum.lo.v, term.lo.v, MPFR_RNDD);
    mpfr_set(sum.hi.v, term.hi.v, MPFR_RNDU);
    Mp bound(p);
    for (unsigned long n = k + 1;; ++n) {
      advance(n);
      mpfr_add(sum.lo.v, sum.lo.v, term.lo.v, MPFR_RNDD);
      mpfr_add(sum.hi.v, sum.hi.v, term.hi.v, MPFR_RNDU);
      // Later ratios are t/(m+1) <= 1/2 once n+1 >= 2t, so the tail after
      // term_n is at most term_n.  Stop when that is negligible.
      mpfr_mul_2ui(bound.v, t.v, 1, MPFR_RNDU);
      if (mpfr_cmp_ui(bound.v, n + 1) <= 0) {
        mpfr_mul_2si(bound.v, sum.lo.v, -static_cast<long>(p) - 4, MPFR_RNDD);
        if (mpfr_cmp(term.hi.v, bound.v) <= 0) break;
      }
    }
    mpfr_add(sum.hi.v, sum.hi.v, term.hi.v, MPFR_RNDU);  // tail bound
    mpfr_mul(P.lo.v, e.lo.v, sum.lo.v, MPFR_RNDD);
    mpfr_mul(P.hi.v, e.hi.v, sum.hi.v, MPFR_RNDU);
    mpfr_ui_sub(Q.lo.v, 1, P.hi.v, MPFR_RNDD);
    mpfr_ui_sub(Q.hi.v, 1, P.lo.v, MPFR_RNDU);
  } else {
    mpfr_set_ui(sum.lo.v, 1, MPFR_RNDN);
    mpfr_set_ui(sum.hi.v, 1, MPFR_RNDN);
    for (unsigned long j = 1; j < k; ++j) {
      advance(j);
      mpfr_add(sum.lo.v, sum.lo.v, term.lo.v, MPFR_RNDD);
      mpfr_add(sum.hi.v, sum.hi.v, term.hi.v, MPFR_RNDU);
    }
    mpfr_mul(Q.lo.v, e.lo.v, sum.lo.v, MPFR_RNDD);
    mpfr_mul(Q.hi.v, e.hi.v, sum.hi.v, MPFR_RNDU);
    mpfr_ui_sub(P.lo.v, 1, Q.hi.v, MPFR_RNDD);
    mpfr_ui_sub(P.hi.v, 1, Q.lo.v, MPFR_RNDU);
  }
}
}  // namespace

ZivResult erlang_cdf_rn(double x, unsigned shape, double rate, ZivOptions options) {
  require(shape >= 1 && shape <= (1u << 20), "shape must be an integer in [1, 2^20]");
  require(positive_finite(rate), "rate must be positive and finite");
  if (std::isnan(x)) return {nan(), 0, 0};
  if (x <= 0) return {0.0, 0, 0};
  if (std::isinf(x)) return {1.0, 0, 0};
  Mp t(106);
  mpfr_set_d(t.v, rate, MPFR_RNDN);
  mpfr_mul_d(t.v, t.v, x, MPFR_RNDN);  // exact
  return ziv(options, [&](Interval& f, unsigned p) {
    Interval q(p);
    gamma_pq(f, q, shape, t, p);
  });
}

ZivResult poisson_cdf_rn(double x, double mean, ZivOptions options) {
  require(mean > 0 && mean <= 65536.0, "mean must be in (0, 2^16]");
  if (std::isnan(x)) return {nan(), 0, 0};
  if (x < 0) return {0.0, 0, 0};
  // P[N > m] = P(m+1, mean) <= mean^(m+1)/(m+1)! < (e*2^16/2^20)^(2^20) < 2^-54
  // when m+1 >= 2^20, so the CDF rounds to 1 there.
  if (x >= 1048575.0) return {1.0, 0, 0};
  const unsigned k = static_cast<unsigned>(std::floor(x)) + 1;  // CDF = Q(k, mean)
  Mp t(53);
  mpfr_set_d(t.v, mean, MPFR_RNDN);
  return ziv(options, [&](Interval& f, unsigned p) {
    Interval big_p(p);
    gamma_pq(big_p, f, k, t, p);
  });
}

ZivResult exponential_cdf_rn(double x, double rate, ZivOptions options) {
  require(positive_finite(rate), "rate must be positive and finite");
  if (std::isnan(x)) return {nan(), 0, 0};
  if (x <= 0) return {0.0, 0, 0};
  if (std::isinf(x)) return {1.0, 0, 0};
  return ziv(options, [&](Interval& f, unsigned p) {
    Interval t(p < 106 ? 106 : p);
    mpfr_set_d(t.lo.v, rate, MPFR_RNDN);
    mpfr_mul_d(t.lo.v, t.lo.v, x, MPFR_RNDN);  // exact: 53 + 53 bits fit
    mpfr_set(t.hi.v, t.lo.v, MPFR_RNDN);
    one_minus_exp_neg(f, t);
  });
}

ZivResult logistic_cdf_rn(double x, double loc, double scale, ZivOptions options) {
  require(std::isfinite(loc) && positive_finite(scale), "loc must be finite and scale positive, finite");
  if (std::isnan(x)) return {nan(), 0, 0};
  if (x == loc) return {0.5, 0, 0};
  if (std::isinf(x)) return {x > 0 ? 1.0 : 0.0, 0, 0};
  return ziv(options, [&](Interval& f, unsigned p) {
    Interval z(p);
    standardize(z, x, loc, scale);
    Mp e(p);
    // 1/(1+exp(-z)) increases with z: the lower bound uses z.lo.
    mpfr_neg(e.v, z.lo.v, MPFR_RNDN);
    mpfr_exp(e.v, e.v, MPFR_RNDU);
    mpfr_add_ui(e.v, e.v, 1, MPFR_RNDU);
    mpfr_ui_div(f.lo.v, 1, e.v, MPFR_RNDD);
    mpfr_neg(e.v, z.hi.v, MPFR_RNDN);
    mpfr_exp(e.v, e.v, MPFR_RNDD);
    mpfr_add_ui(e.v, e.v, 1, MPFR_RNDD);
    mpfr_ui_div(f.hi.v, 1, e.v, MPFR_RNDU);
  });
}

ZivResult laplace_cdf_rn(double x, double loc, double scale, ZivOptions options) {
  require(std::isfinite(loc) && positive_finite(scale), "loc must be finite and scale positive, finite");
  if (std::isnan(x)) return {nan(), 0, 0};
  if (x == loc) return {0.5, 0, 0};
  if (std::isinf(x)) return {x > 0 ? 1.0 : 0.0, 0, 0};
  return ziv(options, [&](Interval& f, unsigned p) {
    Interval z(p);
    standardize(z, x, loc, scale);  // sign of z is the sign of x - loc on both ends
    if (x < loc) {                  // exp(z)/2
      mpfr_exp(f.lo.v, z.lo.v, MPFR_RNDD);
      mpfr_exp(f.hi.v, z.hi.v, MPFR_RNDU);
      mpfr_div_2ui(f.lo.v, f.lo.v, 1, MPFR_RNDD);
      mpfr_div_2ui(f.hi.v, f.hi.v, 1, MPFR_RNDU);
    } else {                        // 1 - exp(-z)/2
      Mp e(p);
      mpfr_neg(e.v, z.lo.v, MPFR_RNDN);
      mpfr_exp(e.v, e.v, MPFR_RNDU);
      mpfr_div_2ui(e.v, e.v, 1, MPFR_RNDU);
      mpfr_ui_sub(f.lo.v, 1, e.v, MPFR_RNDD);
      mpfr_neg(e.v, z.hi.v, MPFR_RNDN);
      mpfr_exp(e.v, e.v, MPFR_RNDD);
      mpfr_div_2ui(e.v, e.v, 1, MPFR_RNDD);
      mpfr_ui_sub(f.hi.v, 1, e.v, MPFR_RNDU);
    }
  });
}

ZivResult weibull_cdf_rn(double x, double shape, double scale, ZivOptions options) {
  require(positive_finite(shape) && positive_finite(scale), "shape and scale must be positive, finite");
  if (std::isnan(x)) return {nan(), 0, 0};
  if (x <= 0) return {0.0, 0, 0};
  if (std::isinf(x)) return {1.0, 0, 0};
  return ziv(options, [&](Interval& f, unsigned p) {
    Interval t(p);
    Mp k(53);
    mpfr_set_d(k.v, shape, MPFR_RNDN);
    mpfr_set_d(t.lo.v, x, MPFR_RNDN);
    mpfr_set_d(t.hi.v, x, MPFR_RNDN);
    mpfr_div_d(t.lo.v, t.lo.v, scale, MPFR_RNDD);
    mpfr_div_d(t.hi.v, t.hi.v, scale, MPFR_RNDU);
    mpfr_pow(t.lo.v, t.lo.v, k.v, MPFR_RNDD);  // r^k increases with r > 0 for k > 0
    mpfr_pow(t.hi.v, t.hi.v, k.v, MPFR_RNDU);
    one_minus_exp_neg(f, t);
  });
}

ZivResult cauchy_cdf_rn(double x, double loc, double scale, ZivOptions options) {
  require(std::isfinite(loc) && positive_finite(scale), "loc must be finite and scale positive, finite");
  if (std::isnan(x)) return {nan(), 0, 0};
  if (x == loc) return {0.5, 0, 0};
  if (std::isinf(x)) return {x > 0 ? 1.0 : 0.0, 0, 0};
  // z = +-1 gives exactly 3/4 and 1/4; detect it with exact arithmetic.
  {
    Mp d(2200);
    mpfr_set_d(d.v, x, MPFR_RNDN);
    if (mpfr_sub_d(d.v, d.v, loc, MPFR_RNDN) == 0) {
      if (mpfr_cmp_d(d.v, scale) == 0) return {0.75, 0, 0};
      if (mpfr_cmp_d(d.v, -scale) == 0) return {0.25, 0, 0};
    }
  }
  return ziv(options, [&](Interval& f, unsigned p) {
    Interval z(p), w(p);
    standardize(z, x, loc, scale);
    Mp pi_lo(p), pi_hi(p);
    mpfr_const_pi(pi_lo.v, MPFR_RNDD);
    mpfr_const_pi(pi_hi.v, MPFR_RNDU);
    if (x < loc) {  // atan(1/(-z))/pi, increasing in z
      mpfr_neg(w.lo.v, z.lo.v, MPFR_RNDN);
      mpfr_ui_div(w.lo.v, 1, w.lo.v, MPFR_RNDD);
      mpfr_neg(w.hi.v, z.hi.v, MPFR_RNDN);
      mpfr_ui_div(w.hi.v, 1, w.hi.v, MPFR_RNDU);
      mpfr_atan(w.lo.v, w.lo.v, MPFR_RNDD);
      mpfr_atan(w.hi.v, w.hi.v, MPFR_RNDU);
      mpfr_div(f.lo.v, w.lo.v, pi_hi.v, MPFR_RNDD);
      mpfr_div(f.hi.v, w.hi.v, pi_lo.v, MPFR_RNDU);
    } else {        // 1 - atan(1/z)/pi
      mpfr_ui_div(w.lo.v, 1, z.hi.v, MPFR_RNDD);  // smallest 1/z
      mpfr_ui_div(w.hi.v, 1, z.lo.v, MPFR_RNDU);
      mpfr_atan(w.lo.v, w.lo.v, MPFR_RNDD);
      mpfr_atan(w.hi.v, w.hi.v, MPFR_RNDU);
      mpfr_div(w.lo.v, w.lo.v, pi_hi.v, MPFR_RNDD);
      mpfr_div(w.hi.v, w.hi.v, pi_lo.v, MPFR_RNDU);
      mpfr_ui_sub(f.lo.v, 1, w.hi.v, MPFR_RNDD);
      mpfr_ui_sub(f.hi.v, 1, w.lo.v, MPFR_RNDU);
    }
  });
}

}  // namespace monocdf_cr
