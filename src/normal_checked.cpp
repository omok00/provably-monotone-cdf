#include "normal_checked.hpp"
#include "sqrt2_rounding.hpp"
#include <mpfr.h>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>

extern "C" double cr_erfc(double);

namespace monotone_cdf {
namespace {
struct Mp {
  mpfr_t v;
  explicit Mp(mpfr_prec_t p) { mpfr_init2(v, p); }
  ~Mp() { mpfr_clear(v); }
  Mp(const Mp&) = delete;
  Mp& operator=(const Mp&) = delete;
};
void require(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}
void require_mpfr_range() {
  require(mpfr_get_emin() <= -4096 && mpfr_get_emax() >= 4096,
          "MPFR exponent range must include [-4096,4096]");
}
void check_core_cpu() {
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
  require(__builtin_cpu_supports("sse4.1") && __builtin_cpu_supports("avx")
          && __builtin_cpu_supports("fma"), "CORE-MATH build requires SSE4.1, AVX and FMA");
#endif
}
bool half_rounds_without_double_rounding(double q) {
  if (q >= 2*std::numeric_limits<double>::min()) return true;
  std::uint64_t raw;
  std::memcpy(&raw, &q, sizeof raw);
  // Subnormal q or q in the lowest normal binade: q is an even multiple of
  // 2^-1074, so exact halving lies safely in one target rounding cell.
  return (raw & 1) == 0;
}
bool core_bracket(double x, double& answer) {
  check_core_cpu();
  const Sqrt2Division division = divide_sqrt2_exact(x);
  // z=-x/sqrt(2) is between -upper and -lower. erfc reverses order.
  const double a = cr_erfc(-division.lower);
  const double b = cr_erfc(-division.upper);
  if (a == b && half_rounds_without_double_rounding(a)) {
    answer = 0.5*a;
    return true;
  }
  return false;
}
bool interval_once(double x, unsigned precision, double& answer) {
  Mp two(precision), input(precision), rl(precision), ru(precision);
  Mp zl(precision), zu(precision), lower(precision), upper(precision);
  mpfr_set_ui(two.v, 2, MPFR_RNDN);
  mpfr_rec_sqrt(rl.v, two.v, MPFR_RNDD);
  mpfr_rec_sqrt(ru.v, two.v, MPFR_RNDU);
  mpfr_set_d(input.v, -x, MPFR_RNDN);  // exact for precision >= 53
  mpfr_mul(zl.v, input.v, x <= 0 ? rl.v : ru.v, MPFR_RNDD);
  mpfr_mul(zu.v, input.v, x <= 0 ? ru.v : rl.v, MPFR_RNDU);
  mpfr_erfc(lower.v, zu.v, MPFR_RNDD);
  mpfr_erfc(upper.v, zl.v, MPFR_RNDU);
  mpfr_div_2ui(lower.v, lower.v, 1, MPFR_RNDD);
  mpfr_div_2ui(upper.v, upper.v, 1, MPFR_RNDU);
  const double a = mpfr_get_d(lower.v, MPFR_RNDN);
  const double b = mpfr_get_d(upper.v, MPFR_RNDN);
  if (a != b) return false;
  answer = a;
  return true;
}
}

const char* normal_round_path_name(NormalRoundPath path) {
  return path == NormalRoundPath::special ? "proved-shortcut"
       : path == NormalRoundPath::core_bracket ? "CORE-MATH-bracket"
       : "MPFR-interval";
}

NormalRoundResult normal_round_checked(double x, NormalRoundOptions options) {
  require(options.initial_precision >= 53
          && options.initial_precision <= options.maximum_precision
          && options.maximum_precision <= 65536, "invalid precision budget");
  if (std::isnan(x)) return {std::numeric_limits<double>::quiet_NaN(), NormalRoundPath::special, 0, 0};
  if (x <= -40) return {0, NormalRoundPath::special, 0, 0};
  if (x >= 9) return {1, NormalRoundPath::special, 0, 0};
  if (std::abs(x) <= 0x1p-55) return {0.5, NormalRoundPath::special, 0, 0};
  double answer;
  if (options.use_core && core_bracket(x, answer))
    return {answer, NormalRoundPath::core_bracket, 0, 0};
  require_mpfr_range();
  unsigned precision = options.initial_precision, attempts = 0;
  for (;;) {
    ++attempts;
    if (interval_once(x, precision, answer))
      return {answer, NormalRoundPath::mpfr_interval, precision, attempts};
    if (precision == options.maximum_precision)
      throw std::runtime_error("normal CDF rounding unresolved at precision budget; no value returned");
    precision = precision > options.maximum_precision/2
              ? options.maximum_precision : precision*2;
  }
}

void certify_normal_round_shortcuts() {
  require_mpfr_range();
  const unsigned precision = 256;
  Mp two(precision), input(precision), argument(precision);
  Mp upper(precision), threshold(precision), pi_lower(precision);
  mpfr_set_ui(two.v, 2, MPFR_RNDN);
  for (int edge : {9, 40}) {
    mpfr_set_ui(input.v, edge, MPFR_RNDN);
    mpfr_rec_sqrt(argument.v, two.v, MPFR_RNDD);
    mpfr_mul(argument.v, argument.v, input.v, MPFR_RNDD);
    mpfr_erfc(upper.v, argument.v, MPFR_RNDU);
    mpfr_div_2ui(upper.v, upper.v, 1, MPFR_RNDU);
    mpfr_set_ui_2exp(threshold.v, 1, edge == 9 ? -54 : -1075, MPFR_RNDN);
    require(mpfr_cmp(upper.v, threshold.v) < 0, "normal tail shortcut certificate failed");
  }
  mpfr_const_pi(pi_lower.v, MPFR_RNDD);
  require(mpfr_cmp_ui(pi_lower.v, 2) > 0, "central density bound failed");
}
}  // namespace monotone_cdf
