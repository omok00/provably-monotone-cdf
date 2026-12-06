#include "cdf.hpp"

#include <mpfr.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <ostream>
#include <stdexcept>

namespace monotone_cdf {
namespace {

constexpr mpfr_prec_t kPrecision = 256;
constexpr int kPoissonSaturation = 40;

static_assert(std::numeric_limits<double>::is_iec559,
              "This implementation requires IEEE 754 binary64");
static_assert(std::numeric_limits<double>::digits == 53,
              "This implementation requires a 53-bit binary64 significand");

class Mp {
 public:
  Mp() { mpfr_init2(value_, kPrecision); }
  ~Mp() { mpfr_clear(value_); }
  Mp(const Mp&) = delete;
  Mp& operator=(const Mp&) = delete;
  mpfr_ptr get() { return value_; }
  mpfr_srcptr get() const { return value_; }

 private:
  mpfr_t value_;
};

void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

// Enclose Q(t) = erfc(t/sqrt(2))/2 for an exact binary64 t > 0.
void gaussian_upper_tail_bounds(double t, Mp& lower, Mp& upper) {
  require(std::isfinite(t) && t > 0, "positive Gaussian tail input required");
  Mp two, root_lower, root_upper, input, z_lower, z_upper;
  mpfr_set_ui(two.get(), 2, MPFR_RNDN);
  mpfr_sqrt(root_lower.get(), two.get(), MPFR_RNDD);
  mpfr_sqrt(root_upper.get(), two.get(), MPFR_RNDU);
  mpfr_set_d(input.get(), t, MPFR_RNDN);  // exact at 256 bits
  mpfr_div(z_lower.get(), input.get(), root_upper.get(), MPFR_RNDD);
  mpfr_div(z_upper.get(), input.get(), root_lower.get(), MPFR_RNDU);
  // erfc is decreasing, so the interval endpoints reverse.
  mpfr_erfc(lower.get(), z_upper.get(), MPFR_RNDD);
  mpfr_erfc(upper.get(), z_lower.get(), MPFR_RNDU);
  mpfr_div_2ui(lower.get(), lower.get(), 1, MPFR_RNDD);
  mpfr_div_2ui(upper.get(), upper.get(), 1, MPFR_RNDU);
}

// Enclose Q(x) = Gamma(2,x) for exact binary64 x >= 0.
void gamma_shape2_tail_bounds(double x, Mp& lower, Mp& upper) {
  require(std::isfinite(x) && x >= 0, "nonnegative Gamma tail input required");
  Mp shape, input;
  mpfr_set_ui(shape.get(), 2, MPFR_RNDN);
  mpfr_set_d(input.get(), x, MPFR_RNDN);
  mpfr_gamma_inc(lower.get(), shape.get(), input.get(), MPFR_RNDD);
  mpfr_gamma_inc(upper.get(), shape.get(), input.get(), MPFR_RNDU);
}

void set_decimal(Mp& value, const char* decimal, mpfr_rnd_t rounding) {
  require(mpfr_set_str(value.get(), decimal, 10, rounding) == 0,
          "invalid decimal bound");
}

struct PoissonTable {
  std::array<double, kPoissonSaturation> cdf{};
  double tail_upper = 0.0;

  PoissonTable() {
    Mp minus_four, exp_lower, exp_upper, term_lower, term_upper;
    Mp sum_lower, sum_upper, value_lower, value_upper;
    mpfr_set_si(minus_four.get(), -4, MPFR_RNDN);
    mpfr_exp(exp_lower.get(), minus_four.get(), MPFR_RNDD);
    mpfr_exp(exp_upper.get(), minus_four.get(), MPFR_RNDU);
    mpfr_set_ui(term_lower.get(), 1, MPFR_RNDN);
    mpfr_set_ui(term_upper.get(), 1, MPFR_RNDN);
    mpfr_set_ui(sum_lower.get(), 1, MPFR_RNDN);
    mpfr_set_ui(sum_upper.get(), 1, MPFR_RNDN);

    for (int k = 0; k < kPoissonSaturation; ++k) {
      if (k != 0) {
        mpfr_mul_ui(term_lower.get(), term_lower.get(), 4, MPFR_RNDD);
        mpfr_div_ui(term_lower.get(), term_lower.get(), k, MPFR_RNDD);
        mpfr_mul_ui(term_upper.get(), term_upper.get(), 4, MPFR_RNDU);
        mpfr_div_ui(term_upper.get(), term_upper.get(), k, MPFR_RNDU);
        mpfr_add(sum_lower.get(), sum_lower.get(), term_lower.get(),
                 MPFR_RNDD);
        mpfr_add(sum_upper.get(), sum_upper.get(), term_upper.get(),
                 MPFR_RNDU);
      }
      mpfr_mul(value_lower.get(), exp_lower.get(), sum_lower.get(),
               MPFR_RNDD);
      mpfr_mul(value_upper.get(), exp_upper.get(), sum_upper.get(),
               MPFR_RNDU);
      const double left = mpfr_get_d(value_lower.get(), MPFR_RNDN);
      const double right = mpfr_get_d(value_upper.get(), MPFR_RNDN);
      require(left == right, "Poisson CDF rounding interval did not close");
      require(left > 0.0 && left <= 1.0, "Poisson CDF outside (0,1]");
      require(k == 0 || cdf[k - 1] <= left, "Poisson table is not sorted");
      cdf[k] = left;
    }

    // For j >= 41, term_(j+1)/term_j = 4/(j+1) <= 4/42.
    // Q(40) <= exp(-4) * (4^41/41!) / (1-4/42).
    for (int k = kPoissonSaturation; k <= kPoissonSaturation + 1; ++k) {
      mpfr_mul_ui(term_upper.get(), term_upper.get(), 4, MPFR_RNDU);
      mpfr_div_ui(term_upper.get(), term_upper.get(), k, MPFR_RNDU);
    }
    mpfr_mul(value_upper.get(), exp_upper.get(), term_upper.get(),
             MPFR_RNDU);
    mpfr_mul_ui(value_upper.get(), value_upper.get(), 21, MPFR_RNDU);
    mpfr_div_ui(value_upper.get(), value_upper.get(), 19, MPFR_RNDU);
    Mp threshold;
    set_decimal(threshold, "1e-12", MPFR_RNDD);
    require(mpfr_cmp(value_upper.get(), threshold.get()) < 0,
            "Poisson saturation tail is too large");
    tail_upper = mpfr_get_d(value_upper.get(), MPFR_RNDU);
  }
};

const PoissonTable& poisson_table() {
  static const PoissonTable table;
  return table;
}

}  // namespace

double normal(double x) {
  if (std::isnan(x)) return std::numeric_limits<double>::quiet_NaN();
  if (x <= -40.0) return 0.0;
  if (x >= 8.0) return 1.0;

  Mp input, root_two, z, result;
  mpfr_set_d(input.get(), x, MPFR_RNDN);
  mpfr_set_ui(root_two.get(), 2, MPFR_RNDN);
  mpfr_sqrt(root_two.get(), root_two.get(), MPFR_RNDN);
  mpfr_div(z.get(), input.get(), root_two.get(), MPFR_RNDN);
  mpfr_neg(z.get(), z.get(), MPFR_RNDN);
  mpfr_erfc(result.get(), z.get(), MPFR_RNDN);
  mpfr_div_2ui(result.get(), result.get(), 1, MPFR_RNDN);
  return mpfr_get_d(result.get(), MPFR_RNDN);
}

double gamma_shape2_scale1(double x) {
  if (std::isnan(x)) return std::numeric_limits<double>::quiet_NaN();
  if (x <= 0.0) return 0.0;
  if (x >= 30.0) return 1.0;

  Mp shape, input, upper_tail, result;
  mpfr_set_ui(shape.get(), 2, MPFR_RNDN);
  mpfr_set_d(input.get(), x, MPFR_RNDN);
  mpfr_gamma_inc(upper_tail.get(), shape.get(), input.get(), MPFR_RNDN);
  mpfr_ui_sub(result.get(), 1, upper_tail.get(), MPFR_RNDN);
  return mpfr_get_d(result.get(), MPFR_RNDN);
}

double poisson_lambda4(double x) {
  if (std::isnan(x)) return std::numeric_limits<double>::quiet_NaN();
  if (x < 0.0) return 0.0;
  if (x >= static_cast<double>(kPoissonSaturation)) return 1.0;
  const int k = static_cast<int>(std::floor(x));  // 0 <= k < 40
  return poisson_table().cdf[static_cast<std::size_t>(k)];
}

void certify(std::ostream& out) {
  out << std::setprecision(17);
  out << "MPFR runtime: " << mpfr_get_version() << '\n';
  Mp lower, upper, threshold, one, cdf_lower;
  mpfr_set_ui(one.get(), 1, MPFR_RNDN);

  gaussian_upper_tail_bounds(10.0, lower, upper);  // Phi(-10)
  set_decimal(threshold, "1e-24", MPFR_RNDU);
  require(mpfr_cmp(lower.get(), threshold.get()) > 0,
          "Phi(-10) <= 1e-24");
  out << "Phi(-10) lower > 1e-24: " << mpfr_get_d(lower.get(), MPFR_RNDD)
      << '\n';

  gaussian_upper_tail_bounds(8.0, lower, upper);  // 1-Phi(8)
  set_decimal(threshold, "1e-14", MPFR_RNDD);
  require(mpfr_cmp(upper.get(), threshold.get()) < 0,
          "normal upper tail at 8 >= 1e-14");
  out << "Q_normal(8) upper < 1e-14: "
      << mpfr_get_d(upper.get(), MPFR_RNDU) << '\n';

  gamma_shape2_tail_bounds(0.01, lower, upper);
  mpfr_sub(cdf_lower.get(), one.get(), upper.get(), MPFR_RNDD);
  set_decimal(threshold, "1e-5", MPFR_RNDU);
  require(mpfr_cmp(cdf_lower.get(), threshold.get()) > 0,
          "Gamma(2,1) CDF(0.01) <= 1e-5");
  out << "Gamma(2,1) CDF(0.01) lower > 1e-5: "
      << mpfr_get_d(cdf_lower.get(), MPFR_RNDD) << '\n';

  gamma_shape2_tail_bounds(30.0, lower, upper);
  set_decimal(threshold, "1e-11", MPFR_RNDD);
  require(mpfr_cmp(upper.get(), threshold.get()) < 0,
          "Gamma(2,1) upper tail at 30 >= 1e-11");
  out << "Q_gamma(30) upper < 1e-11: "
      << mpfr_get_d(upper.get(), MPFR_RNDU) << '\n';

  const PoissonTable& table = poisson_table();
  out << "Poisson(4) values k=0..39: 40 correctly rounded, sorted\n";
  out << "Q_poisson(40) upper < 1e-12: " << table.tail_upper << '\n';
  out << "CERTIFIED endpoint/tail checks passed at MPFR precision "
      << kPrecision << " bits\n";
}

}  // namespace monotone_cdf
