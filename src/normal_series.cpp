#include "normal_series.hpp"
#include "table.hpp"
#include <mpfr.h>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace monotone_cdf {
namespace {
struct Mp {
  mpfr_t v;
  explicit Mp(mpfr_prec_t p) { mpfr_init2(v, p); }
  ~Mp() { mpfr_clear(v); }
};
void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

// For t=|x| and s=t^2:
// Phi(t)-1/2 = t*exp(-s/2)/sqrt(2*pi) * sum_{n>=0} s^n/(2n+1)!!.
bool enclose_once(double x, unsigned p, double& answer, unsigned& terms) {
  require(mpfr_get_emin() <= -4096 && mpfr_get_emax() >= 4096,
          "normal-series MPFR exponent range too narrow");
  Mp input(p), s(p), exponent(p), exp_l(p), exp_u(p);
  Mp pi_l(p), pi_u(p), norm_l(p), norm_u(p);
  Mp term_l(p), term_u(p), sum_l(p), sum_u(p);
  Mp ratio_u(p), denominator_l(p), remainder_u(p);
  Mp g_l(p), g_u(p), lower(p), upper(p);

  mpfr_set_d(input.v, std::abs(x), MPFR_RNDN);  // exact
  require(mpfr_mul(s.v, input.v, input.v, MPFR_RNDN) == 0,
          "normal-series squared input must be exact");
  const unsigned n = static_cast<unsigned>(mpfr_get_ui(s.v, MPFR_RNDU)) + p + 16;
  require(n < 131072, "normal-series term count out of proved range");
  // For 2^-55<|x|<40, exact term n is at least 2^(-128*n).
  // The extra margin covers directed evaluation and all tail operations.
  const mpfr_exp_t needed_emin = -static_cast<mpfr_exp_t>(130)*n - 4096;
  require(mpfr_get_emin() <= needed_emin && mpfr_get_emax() >= 4096,
          "normal-series MPFR exponent range too narrow");

  mpfr_div_2ui(exponent.v, s.v, 1, MPFR_RNDN);  // exact
  mpfr_neg(exponent.v, exponent.v, MPFR_RNDN);
  mpfr_exp(exp_l.v, exponent.v, MPFR_RNDD);
  mpfr_exp(exp_u.v, exponent.v, MPFR_RNDU);
  mpfr_const_pi(pi_l.v, MPFR_RNDD);
  mpfr_const_pi(pi_u.v, MPFR_RNDU);
  mpfr_mul_2ui(pi_l.v, pi_l.v, 1, MPFR_RNDD);
  mpfr_mul_2ui(pi_u.v, pi_u.v, 1, MPFR_RNDU);
  // Reciprocal square root is decreasing: reverse the pi endpoints.
  mpfr_rec_sqrt(norm_l.v, pi_u.v, MPFR_RNDD);
  mpfr_rec_sqrt(norm_u.v, pi_l.v, MPFR_RNDU);

  mpfr_set_ui(term_l.v, 1, MPFR_RNDN);
  mpfr_set_ui(term_u.v, 1, MPFR_RNDN);
  mpfr_set_ui(sum_l.v, 1, MPFR_RNDN);
  mpfr_set_ui(sum_u.v, 1, MPFR_RNDN);
  for (unsigned j = 0; j < n; ++j) {
    const unsigned denominator = 2*j + 3;
    mpfr_mul(term_l.v, term_l.v, s.v, MPFR_RNDD);
    mpfr_div_ui(term_l.v, term_l.v, denominator, MPFR_RNDD);
    mpfr_mul(term_u.v, term_u.v, s.v, MPFR_RNDU);
    mpfr_div_ui(term_u.v, term_u.v, denominator, MPFR_RNDU);
    mpfr_add(sum_l.v, sum_l.v, term_l.v, MPFR_RNDD);
    mpfr_add(sum_u.v, sum_u.v, term_u.v, MPFR_RNDU);
  }
  // Ratios after term n decrease, hence remainder <= term_n*q/(1-q).
  mpfr_div_ui(ratio_u.v, s.v, 2*n + 3, MPFR_RNDU);
  require(mpfr_cmp_d(ratio_u.v, 0.5) <= 0, "normal-series geometric tail ratio failed");
  mpfr_ui_sub(denominator_l.v, 1, ratio_u.v, MPFR_RNDD);
  mpfr_mul(remainder_u.v, term_u.v, ratio_u.v, MPFR_RNDU);
  mpfr_div(remainder_u.v, remainder_u.v, denominator_l.v, MPFR_RNDU);
  mpfr_add(sum_u.v, sum_u.v, remainder_u.v, MPFR_RNDU);

  mpfr_mul(g_l.v, input.v, exp_l.v, MPFR_RNDD);
  mpfr_mul(g_l.v, g_l.v, norm_l.v, MPFR_RNDD);
  mpfr_mul(g_l.v, g_l.v, sum_l.v, MPFR_RNDD);
  mpfr_mul(g_u.v, input.v, exp_u.v, MPFR_RNDU);
  mpfr_mul(g_u.v, g_u.v, norm_u.v, MPFR_RNDU);
  mpfr_mul(g_u.v, g_u.v, sum_u.v, MPFR_RNDU);
  if (x < 0) {
    mpfr_d_sub(lower.v, 0.5, g_u.v, MPFR_RNDD);
    mpfr_d_sub(upper.v, 0.5, g_l.v, MPFR_RNDU);
  } else {
    mpfr_add_d(lower.v, g_l.v, 0.5, MPFR_RNDD);
    mpfr_add_d(upper.v, g_u.v, 0.5, MPFR_RNDU);
  }
  // Intersect the enclosing interval with the known range [0,1].
  if (mpfr_sgn(lower.v) < 0) mpfr_set_zero(lower.v, 1);
  if (mpfr_cmp_ui(upper.v, 1) > 0) mpfr_set_ui(upper.v, 1, MPFR_RNDN);
  require(mpfr_number_p(lower.v) && mpfr_number_p(upper.v)
          && mpfr_cmp(lower.v, upper.v) <= 0, "normal-series invalid enclosure");
  const double a = mpfr_get_d(lower.v, MPFR_RNDN);
  const double b = mpfr_get_d(upper.v, MPFR_RNDN);
  terms = n + 1;  // number of included terms, n=0 through n=N
  if (a != b) return false;
  // Phi is nonnegative; its underflow result is +0, even if cancellation
  // produced a directed -0 at the lower endpoint (a == b ignores zero signs).
  answer = a == 0.0 ? 0.0 : a;
  return true;
}
}

NormalSeriesResult normal_series_checked(double x, NormalSeriesOptions options) {
  check_fp_environment();
  require(options.initial_precision >= 128
          && options.initial_precision <= options.maximum_precision
          && options.maximum_precision <= 65536, "invalid normal-series precision budget");
  if (std::isnan(x)) return {std::numeric_limits<double>::quiet_NaN(), 0, 0, 0};
  if (x <= -40) return {0, 0, 0, 0};
  if (x >= 9) return {1, 0, 0, 0};
  if (std::abs(x) <= 0x1p-55) return {0.5, 0, 0, 0};
  unsigned p = options.initial_precision, attempts = 0, terms = 0;
  double answer;
  for (;;) {
    ++attempts;
    if (enclose_once(x, p, answer, terms)) return {answer, p, terms, attempts};
    if (p == options.maximum_precision)
      throw std::runtime_error("normal-series rounding unresolved at precision budget; no value returned");
    p = p > options.maximum_precision/2 ? options.maximum_precision : 2*p;
  }
}
}  // namespace monotone_cdf
