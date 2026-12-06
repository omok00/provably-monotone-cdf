#include "normal_rn_fast.hpp"

#include "normal_total_certificate.hpp"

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
  Mp(const Mp&) = delete;
  Mp& operator=(const Mp&) = delete;
};

// Enclosure of M(z) = sqrt(pi) e^{z^2} erfc(z) for an exact MPFR z > 0.
// With alpha_1 = 1, alpha_{k+1} = k/2 and beta_k = z the convergents are
// C_n = A_n/B_n,  A_n = z A_{n-1} + alpha_n A_{n-2},  B_n likewise,
// A_{-1} = 1, A_0 = 0, B_{-1} = 0, B_0 = 1.  Every quantity is positive, so
// rounding each step down (up) gives lower (upper) bounds of A_n and B_n.
bool mills_enclosure(mpfr_t lower, mpfr_t upper, const mpfr_t z, mpfr_prec_t p) {
  const mpfr_prec_t w = p + 16;
  Mp a_lo2(w), a_hi2(w), b_lo2(w), b_hi2(w);  // index n-2
  Mp a_lo1(w), a_hi1(w), b_lo1(w), b_hi1(w);  // index n-1
  Mp t(w), u(w), c_lo(w), c_hi(w), prev_lo(w), prev_hi(w), gap(w), tol(w);
  mpfr_set_ui(a_lo2.v, 1, MPFR_RNDN);
  mpfr_set_ui(a_hi2.v, 1, MPFR_RNDN);
  mpfr_set_ui(b_lo2.v, 0, MPFR_RNDN);
  mpfr_set_ui(b_hi2.v, 0, MPFR_RNDN);
  mpfr_set_ui(a_lo1.v, 0, MPFR_RNDN);
  mpfr_set_ui(a_hi1.v, 0, MPFR_RNDN);
  mpfr_set_ui(b_lo1.v, 1, MPFR_RNDN);
  mpfr_set_ui(b_hi1.v, 1, MPFR_RNDN);
  for (unsigned long n = 1; n <= 20000; ++n) {
    // x_n = z*x_{n-1} + alpha_n*x_{n-2}; alpha_1 = 1, alpha_n = (n-1)/2.
    auto step = [&](mpfr_t older, mpfr_t newer, mpfr_rnd_t rnd) {
      mpfr_mul(t.v, z, newer, rnd);
      if (n == 1) {
        mpfr_set(u.v, older, rnd);
      } else {
        mpfr_mul_ui(u.v, older, n - 1, rnd);
        mpfr_div_2ui(u.v, u.v, 1, rnd);
      }
      mpfr_add(t.v, t.v, u.v, rnd);
      mpfr_set(older, newer, MPFR_RNDN);  // exact: same precision
      mpfr_set(newer, t.v, MPFR_RNDN);
    };
    step(a_lo2.v, a_lo1.v, MPFR_RNDD);
    step(a_hi2.v, a_hi1.v, MPFR_RNDU);
    step(b_lo2.v, b_lo1.v, MPFR_RNDD);
    step(b_hi2.v, b_hi1.v, MPFR_RNDU);
    if (n < 8 || (n & 3) != 0) continue;  // test convergence every fourth step
    // After the step the "1" variables hold index n and the "2" variables n-1.
    mpfr_div(c_lo.v, a_lo1.v, b_hi1.v, MPFR_RNDD);     // C_n
    mpfr_div(c_hi.v, a_hi1.v, b_lo1.v, MPFR_RNDU);
    mpfr_div(prev_lo.v, a_lo2.v, b_hi2.v, MPFR_RNDD);  // C_{n-1}
    mpfr_div(prev_hi.v, a_hi2.v, b_lo2.v, MPFR_RNDU);
    // Consecutive convergents lie on opposite sides of the limit.
    mpfr_min(lower, prev_lo.v, c_lo.v, MPFR_RNDD);
    mpfr_max(upper, prev_hi.v, c_hi.v, MPFR_RNDU);
    mpfr_sub(gap.v, upper, lower, MPFR_RNDU);
    mpfr_mul_2si(tol.v, lower, -static_cast<long>(p) + 6, MPFR_RNDD);
    if (mpfr_cmp(gap.v, tol.v) <= 0) return true;
  }
  return false;
}

// Enclosure of erfc(z) for an exact MPFR z >= 2.5.
bool erfc_cf(mpfr_t lower, mpfr_t upper, const mpfr_t z, mpfr_prec_t p) {
  Mp m_lo(p + 16), m_hi(p + 16), e(p + 16), s(p + 16);
  if (!mills_enclosure(m_lo.v, m_hi.v, z, p)) return false;
  // lower = exp(-z^2)_down * M_down / sqrt(pi)_up
  mpfr_sqr(e.v, z, MPFR_RNDU);
  mpfr_neg(e.v, e.v, MPFR_RNDN);
  mpfr_exp(e.v, e.v, MPFR_RNDD);
  mpfr_const_pi(s.v, MPFR_RNDU);
  mpfr_sqrt(s.v, s.v, MPFR_RNDU);
  mpfr_mul(e.v, e.v, m_lo.v, MPFR_RNDD);
  mpfr_div(lower, e.v, s.v, MPFR_RNDD);
  // upper = exp(-z^2)_up * M_up / sqrt(pi)_down
  mpfr_sqr(e.v, z, MPFR_RNDD);
  mpfr_neg(e.v, e.v, MPFR_RNDN);
  mpfr_exp(e.v, e.v, MPFR_RNDU);
  mpfr_const_pi(s.v, MPFR_RNDD);
  mpfr_sqrt(s.v, s.v, MPFR_RNDD);
  mpfr_mul(e.v, e.v, m_hi.v, MPFR_RNDU);
  mpfr_div(upper, e.v, s.v, MPFR_RNDU);
  return true;
}

// 96-bit rung for |x| >= 3.6.  z = |x|/sqrt(2) is enclosed by [z_lo, z_hi];
// erfc decreases, so erfc(z) lies in [erfc_lower(z_hi), erfc_upper(z_lo)].
bool continued_fraction_rung(double x, double& answer) {
  const mpfr_prec_t p = 96;
  Mp two(p), r_lo(p), r_hi(p), ax(p), z_lo(p), z_hi(p);
  Mp f_lo(p), f_hi(p), scratch(p);
  mpfr_set_ui(two.v, 2, MPFR_RNDN);
  mpfr_rec_sqrt(r_lo.v, two.v, MPFR_RNDD);
  mpfr_rec_sqrt(r_hi.v, two.v, MPFR_RNDU);
  mpfr_set_d(ax.v, std::fabs(x), MPFR_RNDN);  // exact
  mpfr_mul(z_lo.v, ax.v, r_lo.v, MPFR_RNDD);
  mpfr_mul(z_hi.v, ax.v, r_hi.v, MPFR_RNDU);
  if (mpfr_cmp_d(z_lo.v, 2.5) < 0) return false;
  if (!erfc_cf(f_lo.v, scratch.v, z_hi.v, p)) return false;  // lower bound of erfc(z)
  if (!erfc_cf(scratch.v, f_hi.v, z_lo.v, p)) return false;  // upper bound of erfc(z)
  mpfr_div_2ui(f_lo.v, f_lo.v, 1, MPFR_RNDD);                 // erfc(z)/2, exact shifts
  mpfr_div_2ui(f_hi.v, f_hi.v, 1, MPFR_RNDU);
  if (x > 0) {  // Phi(x) = 1 - erfc(z)/2
    mpfr_ui_sub(scratch.v, 1, f_hi.v, MPFR_RNDD);
    mpfr_ui_sub(f_hi.v, 1, f_lo.v, MPFR_RNDU);
    mpfr_set(f_lo.v, scratch.v, MPFR_RNDN);
  }
  const double a = mpfr_get_d(f_lo.v, MPFR_RNDN);
  const double b = mpfr_get_d(f_hi.v, MPFR_RNDN);
  if (a != b) return false;
  answer = a;
  return true;
}
}  // namespace

bool erfc_continued_fraction_enclosure(void* lower_mpfr, void* upper_mpfr, double z, unsigned precision) {
  if (!(z >= 2.5) || precision < 64) return false;
  Mp exact(64);
  mpfr_set_d(exact.v, z, MPFR_RNDN);
  return erfc_cf(static_cast<mpfr_ptr>(lower_mpfr), static_cast<mpfr_ptr>(upper_mpfr), exact.v, precision);
}

double normal_cdf_rn_fast(double x, NormalFastStats* stats) {
  if (stats) ++stats->calls;
  if (std::isnan(x)) return std::numeric_limits<double>::quiet_NaN();
  double value;
  if (normal_tail_certified(x, value)) return value;
  if (x <= -40 || x >= 9 || std::fabs(x) <= 0x1p-55) return normal_cdf_rn(x);  // proved shortcuts
  if (std::fabs(x) >= 3.6) {
    if (continued_fraction_rung(x, value)) {
      if (stats) ++stats->continued_fraction;
      return value;
    }
  } else {
    NormalRoundOptions options;
    options.use_core = false;
    options.initial_precision = options.maximum_precision = 96;
    try {
      value = normal_round_checked(x, options).value;
      if (stats) ++stats->mpfr_erfc;
      return value;
    } catch (const std::runtime_error&) {
      // undecided at 96 bits: fall through to the certified evaluator
    }
  }
  if (stats) ++stats->fallback;
  return normal_cdf_rn(x);
}

}  // namespace monotone_cdf
