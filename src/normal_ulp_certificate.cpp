// Directed numerical certificates for the analytic normal_core ULP proof.
// This is a certificate/checking program, not a replacement CDF evaluator.
#include "table.hpp"
#include <mpfr.h>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr mpfr_prec_t precision = 256;
struct Mp {
  mpfr_t v;
  Mp() { mpfr_init2(v, precision); }
  ~Mp() { mpfr_clear(v); }
};
void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}
std::uint64_t bits(double x) {
  std::uint64_t u;
  std::memcpy(&u, &x, sizeof u);
  return u;
}
double from_bits(std::uint64_t u) {
  double x;
  std::memcpy(&x, &u, sizeof x);
  return x;
}
std::string hex(double x) {
  std::ostringstream out;
  out << std::hexfloat << x;
  return out.str();
}
std::string hex_mp(mpfr_srcptr x) {
  char buffer[512];
  mpfr_snprintf(buffer, sizeof buffer, "%Ra", x);
  return buffer;
}
// Enclose n/d without importing a rounded decimal literal.
void rational(mpfr_ptr lower, mpfr_ptr upper, long n, unsigned long d) {
  mpfr_set_si(lower, n, MPFR_RNDN);
  mpfr_div_ui(lower, lower, d, MPFR_RNDD);
  mpfr_set_si(upper, n, MPFR_RNDN);
  mpfr_div_ui(upper, upper, d, MPFR_RNDU);
}
void density(mpfr_ptr lower, mpfr_ptr upper, mpfr_srcptr tl, mpfr_srcptr tu) {
  Mp pi_l, pi_u, denominator_l, denominator_u, tmp;
  mpfr_const_pi(pi_l.v, MPFR_RNDD);
  mpfr_const_pi(pi_u.v, MPFR_RNDU);
  mpfr_mul_2ui(denominator_l.v, pi_l.v, 1, MPFR_RNDD);
  mpfr_sqrt(denominator_l.v, denominator_l.v, MPFR_RNDD);
  mpfr_mul_2ui(denominator_u.v, pi_u.v, 1, MPFR_RNDU);
  mpfr_sqrt(denominator_u.v, denominator_u.v, MPFR_RNDU);
  mpfr_sqr(tmp.v, tu, MPFR_RNDU);
  mpfr_div_2ui(tmp.v, tmp.v, 1, MPFR_RNDU);
  mpfr_neg(tmp.v, tmp.v, MPFR_RNDN);
  mpfr_exp(lower, tmp.v, MPFR_RNDD);
  mpfr_div(lower, lower, denominator_u.v, MPFR_RNDD);
  mpfr_sqr(tmp.v, tl, MPFR_RNDD);
  mpfr_div_2ui(tmp.v, tmp.v, 1, MPFR_RNDD);
  mpfr_neg(tmp.v, tmp.v, MPFR_RNDN);
  mpfr_exp(upper, tmp.v, MPFR_RNDU);
  mpfr_div(upper, upper, denominator_l.v, MPFR_RNDU);
}
struct Oracle {
  Mp two, rl, ru, input, zl, zu, lower, upper;
  Oracle() {
    mpfr_set_ui(two.v, 2, MPFR_RNDN);
    mpfr_rec_sqrt(rl.v, two.v, MPFR_RNDD);
    mpfr_rec_sqrt(ru.v, two.v, MPFR_RNDU);
  }
  double normal(double x) {
    mpfr_set_d(input.v, -x, MPFR_RNDN);
    mpfr_mul(zl.v, input.v, x <= 0 ? rl.v : ru.v, MPFR_RNDD);
    mpfr_mul(zu.v, input.v, x <= 0 ? ru.v : rl.v, MPFR_RNDU);
    mpfr_erfc(lower.v, zu.v, MPFR_RNDD);
    mpfr_erfc(upper.v, zl.v, MPFR_RNDU);
    mpfr_div_2ui(lower.v, lower.v, 1, MPFR_RNDD);
    mpfr_div_2ui(upper.v, upper.v, 1, MPFR_RNDU);
    const double a = mpfr_get_d(lower.v, MPFR_RNDN);
    const double b = mpfr_get_d(upper.v, MPFR_RNDN);
    require(bits(a) == bits(b), "Witness reference rounding unresolved at 256 bits");
    return a;
  }
};
void verify_witness_with_centered_erf(double x, double expected) {
  // Independent formula and argument construction at this negative witness:
  // Phi(x)=(1+erf(x/sqrt(2)))/2. Extra precision survives tail cancellation.
  require(x < 0, "centered-erf witness check expects negative input");
  mpfr_t two, input, root_l, root_u, arg_l, arg_u, lower, upper;
  mpfr_inits2(2048, two, input, root_l, root_u, arg_l, arg_u, lower, upper, (mpfr_ptr) 0);
  mpfr_set_ui(two, 2, MPFR_RNDN);
  mpfr_set_d(input, x, MPFR_RNDN);
  mpfr_sqrt(root_l, two, MPFR_RNDD);
  mpfr_sqrt(root_u, two, MPFR_RNDU);
  mpfr_div(arg_l, input, root_l, MPFR_RNDD);
  mpfr_div(arg_u, input, root_u, MPFR_RNDU);
  mpfr_erf(lower, arg_l, MPFR_RNDD);
  mpfr_erf(upper, arg_u, MPFR_RNDU);
  mpfr_add_ui(lower, lower, 1, MPFR_RNDD);
  mpfr_add_ui(upper, upper, 1, MPFR_RNDU);
  mpfr_div_2ui(lower, lower, 1, MPFR_RNDD);
  mpfr_div_2ui(upper, upper, 1, MPFR_RNDU);
  const bool valid = bits(mpfr_get_d(lower, MPFR_RNDN)) == bits(expected)
                  && bits(mpfr_get_d(upper, MPFR_RNDN)) == bits(expected);
  mpfr_clears(two, input, root_l, root_u, arg_l, arg_u, lower, upper, (mpfr_ptr) 0);
  require(valid, "2048-bit centered-erf witness certificate failed");
}
}

int main(int argc, char** argv) {
  try {
    require(argc == 2, "usage: normal-ulp-certificate <report.json>");
    monotone_cdf::check_fp_environment();
    require(mpfr_get_emin() <= -4096 && mpfr_get_emax() >= 4096,
            "MPFR exponent range too narrow");
    Mp u, delta, eta_half, sqrt_l, sqrt_u, c, alpha_l, alpha_u, beta_u;
    Mp tmp, tmp2, bound, Xl, Xu, Yl, Yu, d, H, T, density_l, density_u;
    std::vector<std::pair<std::string, std::string>> constant_bounds;
    const auto record = [&](const char* label, mpfr_srcptr value) {
      constant_bounds.emplace_back(label, hex_mp(value));
    };
    mpfr_set_ui_2exp(u.v, 1, -53, MPFR_RNDN);
    mpfr_set_ui_2exp(delta.v, 1, -1022, MPFR_RNDN);
    mpfr_set_ui_2exp(eta_half.v, 1, -1075, MPFR_RNDN);
    mpfr_set_ui(sqrt_l.v, 2, MPFR_RNDN);
    mpfr_sqrt(sqrt_u.v, sqrt_l.v, MPFR_RNDU);
    mpfr_sqrt(sqrt_l.v, sqrt_l.v, MPFR_RNDD);
    mpfr_set_d(c.v, monotone_cdf::normal_inverse_root_two, MPFR_RNDN);
    mpfr_mul(alpha_l.v, c.v, sqrt_l.v, MPFR_RNDD);
    mpfr_sub_ui(alpha_l.v, alpha_l.v, 1, MPFR_RNDD);
    mpfr_mul(alpha_u.v, c.v, sqrt_u.v, MPFR_RNDU);
    mpfr_sub_ui(alpha_u.v, alpha_u.v, 1, MPFR_RNDU);
    require(mpfr_sgn(alpha_l.v) > 0, "coefficient bias is not positive");
    mpfr_div(tmp.v, alpha_u.v, u.v, MPFR_RNDU);
    rational(tmp2.v, bound.v, 616, 1000);
    require(mpfr_cmp(tmp.v, tmp2.v) < 0, "alpha/u not below 0.616");
    record("alpha_over_u_upper", tmp.v);
    mpfr_div_2ui(beta_u.v, sqrt_u.v, 49, MPFR_RNDU);

    // X=37.501, Y=37.52, d=45.72*u, H=37.53. All are exact rationals.
    rational(Xl.v, Xu.v, 37501, 1000);
    rational(Yl.v, Yu.v, 3752, 100);
    rational(tmp.v, tmp2.v, 1143, 25);
    mpfr_mul(d.v, tmp2.v, u.v, MPFR_RNDU);
    rational(tmp.v, H.v, 3753, 100);
    mpfr_mul(tmp.v, Xu.v, alpha_u.v, MPFR_RNDU);
    mpfr_add(tmp.v, tmp.v, beta_u.v, MPFR_RNDU);
    require(mpfr_cmp(tmp.v, d.v) < 0, "interior argument bound failed");
    record("interior_argument_error_upper", tmp.v);
    mpfr_mul_ui(tmp.v, alpha_u.v, 40, MPFR_RNDU);
    mpfr_add(tmp.v, tmp.v, beta_u.v, MPFR_RNDU);
    mpfr_mul_ui(tmp2.v, u.v, 48, MPFR_RNDN);
    require(mpfr_cmp(tmp.v, tmp2.v) < 0, "global argument bound failed");
    record("global_argument_error_upper", tmp.v);
    mpfr_set_ui_2exp(bound.v, 1, -10, MPFR_RNDN);
    require(mpfr_cmp(tmp2.v, bound.v) < 0, "48u not small enough");

    mpfr_add(T.v, Xu.v, d.v, MPFR_RNDU);
    mpfr_ui_div(tmp.v, 1, T.v, MPFR_RNDU);
    mpfr_add(tmp.v, T.v, tmp.v, MPFR_RNDU);
    require(mpfr_cmp(tmp.v, H.v) < 0, "interior logarithmic derivative bound failed");
    record("interior_log_derivative_upper", tmp.v);
    mpfr_set_ui(tmp.v, 2, MPFR_RNDN);
    mpfr_exp(tmp.v, tmp.v, MPFR_RNDU);
    require(mpfr_cmp_ui(tmp.v, 8) < 0, "e^2 < 8 failed");

    // Phi(-X-48u)>delta: interior halving is exact.
    mpfr_add(T.v, Xu.v, tmp2.v, MPFR_RNDU);
    density(density_l.v, density_u.v, T.v, T.v);
    mpfr_sqr(tmp.v, T.v, MPFR_RNDU);
    mpfr_add_ui(tmp.v, tmp.v, 1, MPFR_RNDU);
    mpfr_mul(bound.v, density_l.v, T.v, MPFR_RNDD);
    mpfr_div(bound.v, bound.v, tmp.v, MPFR_RNDD);
    require(mpfr_cmp(bound.v, delta.v) > 0, "interior normal output bound failed");
    record("interior_cdf_lower", bound.v);

    // Phi(-X+48u)<2delta: upper Mills bound phi(t)/t.
    mpfr_sub(T.v, Xl.v, tmp2.v, MPFR_RNDD);
    density(density_l.v, density_u.v, T.v, T.v);
    mpfr_div(tmp.v, density_u.v, T.v, MPFR_RNDU);
    mpfr_mul_2ui(bound.v, delta.v, 1, MPFR_RNDN);
    require(mpfr_cmp(tmp.v, bound.v) < 0, "middle-region rank slope bound failed");
    record("middle_cdf_upper", tmp.v);

    // On [X,Y], use D_Y=Y*alpha+beta and phi(X-48u).
    // This intentionally avoids assuming independence of native rounding errors.
    mpfr_mul(tmp.v, Yu.v, alpha_u.v, MPFR_RNDU);
    mpfr_add(tmp.v, tmp.v, beta_u.v, MPFR_RNDU);
    mpfr_mul(tmp.v, tmp.v, density_u.v, MPFR_RNDU);
    mpfr_mul_2si(tmp.v, tmp.v, 1074, MPFR_RNDU);
    require(mpfr_cmp_ui(tmp.v, 1711) < 0, "middle-region real rank error bound failed");
    record("middle_real_rank_error_upper", tmp.v);

    // Left tail x<-Y: a global density bound is sufficient here.
    mpfr_sub(T.v, Yl.v, tmp2.v, MPFR_RNDD);
    density(density_l.v, density_u.v, T.v, T.v);
    mpfr_div(tmp.v, density_u.v, T.v, MPFR_RNDU);
    require(mpfr_cmp(tmp.v, delta.v) < 0, "left-tail subnormal bound failed");
    record("left_tail_cdf_upper", tmp.v);
    mpfr_mul_ui(bound.v, delta.v, 40, MPFR_RNDN);
    require(mpfr_cmp(density_u.v, bound.v) < 0, "left-tail density bound failed");
    record("left_tail_density_upper", density_u.v);

    mpfr_set_ui(T.v, 40, MPFR_RNDN);
    density(density_l.v, density_u.v, T.v, T.v);
    mpfr_div(tmp.v, density_u.v, T.v, MPFR_RNDU);
    require(mpfr_cmp(tmp.v, eta_half.v) < 0, "left saturation is not correctly rounded");
    record("left_saturation_cdf_upper", tmp.v);

    Oracle oracle;
    const double at_eight = oracle.normal(8);
    require(bits(1.0) - bits(at_eight) == 6, "right saturation rank distance not 6");

    // Search only for a lower-bound witness. The all-input upper bound is
    // analytic and its directed constant checks above do not use this search.
    const std::uint64_t start = bits(0x1.2c01def39ed59p+5);
    std::uint64_t checked = 0, scanned = 0, best = 0;
    double best_x = 0, best_a = 0, best_b = 0;
    const double half_gap = 0x1p-49;
    for (std::uint64_t i = 0; i < 10000000; ++i) {
      scanned = i + 1;
      const double x = -from_bits(start + i);
      const double t = monotone_cdf::normal_inverse_root_two * x;
      const double residual = std::fma(monotone_cdf::normal_inverse_root_two, x, -t);
      if (residual < half_gap * 0.999) continue;
      const double a = monotone_cdf::normal_core(x);
      const double b = oracle.normal(x);
      ++checked;
      const auto distance = bits(a) > bits(b) ? bits(a)-bits(b) : bits(b)-bits(a);
      require(distance <= 1716, "observed distance contradicts proved upper bound");
      if (distance > best) { best = distance; best_x = x; best_a = a; best_b = b; }
      if (best == 1716) break;
    }
    require(best == 1716, "Upper bound checked, but tightness witness not found");
    verify_witness_with_centered_erf(best_x, best_b);
    std::ofstream out(argv[1]);
    require(static_cast<bool>(out), "could not write report");
    out << "{\n  \"mpfr_version\": \"" << mpfr_get_version() << "\",\n"
        << "  \"precision_bits\": " << precision << ",\n"
        << "  \"metric\": \"positive binary64 rank distance to RN64(Phi(x))\",\n"
        << "  \"domain\": \"all non-NaN binary64 inputs, including infinities\",\n"
        << "  \"analytic_upper_bound\": 1716,\n"
        << "  \"directed_constant_checks_passed\": true,\n"
        << "  \"witness_distance\": " << best << ",\n"
        << "  \"witness_x\": \"" << hex(best_x) << "\",\n"
        << "  \"witness_normal_core\": \"" << hex(best_a) << "\",\n"
        << "  \"witness_correct_rounding\": \"" << hex(best_b) << "\",\n"
        << "  \"witness_cdf_lower_256\": \"" << hex_mp(oracle.lower.v) << "\",\n"
        << "  \"witness_cdf_upper_256\": \"" << hex_mp(oracle.upper.v) << "\",\n"
        << "  \"independent_centered_erf_interval_2048_passed\": true,\n"
        << "  \"witness_native_input_candidates_scanned\": " << scanned << ",\n"
        << "  \"witness_mpfr_references_checked\": " << checked << ",\n"
        << "  \"search_is_not_the_upper_bound_proof\": true,\n"
        << "  \"conditional_on_core_math_mpfr_and_ieee_contracts\": true,\n"
        << "  \"end_to_end_lean_verification\": false,\n"
        << "  \"directed_constant_bounds\": {\n";
    for (std::size_t i = 0; i < constant_bounds.size(); ++i) {
      out << "    \"" << constant_bounds[i].first << "\": \"" << constant_bounds[i].second
          << "\"" << (i + 1 < constant_bounds.size() ? "," : "") << '\n';
    }
    out << "  }\n}\n";
    std::cout << "All directed constant checks passed.\n"
              << "Tightness witness x=" << hex(best_x) << ", distance=" << best << '\n'
              << "normal_core=" << hex(best_a) << ", RN64(Phi(x))=" << hex(best_b) << '\n'
              << "Scanned " << scanned << " candidates; " << checked << " MPFR references.\n";
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << '\n';
    return 1;
  }
}
