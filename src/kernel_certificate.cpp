#include "table.hpp"
#include <mpfr.h>
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {
struct Mp {
  mpfr_t v;
  Mp() { mpfr_init2(v, 256); }
  ~Mp() { mpfr_clear(v); }
};
void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}
}

int main(int argc, char** argv) {
  try {
    require(argc == 2, "usage: kernel-certificate <report.json>");
    Mp u, c, two, rl, ru, product_l, product_u, error_l, error_u;
    mpfr_set_ui_2exp(u.v, 1, -53, MPFR_RNDN);
    mpfr_set_d(c.v, monotone_cdf::normal_inverse_root_two, MPFR_RNDN);
    mpfr_set_ui(two.v, 2, MPFR_RNDN);
    mpfr_sqrt(rl.v, two.v, MPFR_RNDD);
    mpfr_sqrt(ru.v, two.v, MPFR_RNDU);
    mpfr_mul(product_l.v, c.v, rl.v, MPFR_RNDD);
    mpfr_mul(product_u.v, c.v, ru.v, MPFR_RNDU);
    mpfr_sub_ui(error_l.v, product_l.v, 1, MPFR_RNDA);
    mpfr_abs(error_l.v, error_l.v, MPFR_RNDU);
    mpfr_sub_ui(error_u.v, product_u.v, 1, MPFR_RNDA);
    mpfr_abs(error_u.v, error_u.v, MPFR_RNDU);
    require(mpfr_cmp(error_l.v, u.v) <= 0 && mpfr_cmp(error_u.v, u.v) <= 0,
            "inverse sqrt(2) coefficient error exceeds u");
    Mp cdf_lower, minimum_normal;
    // Effective x remains above -37.5001 when x >= -37.5.
    mpfr_set_d(cdf_lower.v, 37.5001, MPFR_RNDN);
    mpfr_div(cdf_lower.v, cdf_lower.v, rl.v, MPFR_RNDU);
    mpfr_erfc(cdf_lower.v, cdf_lower.v, MPFR_RNDD);
    mpfr_div_2ui(cdf_lower.v, cdf_lower.v, 1, MPFR_RNDD);
    mpfr_set_ui_2exp(minimum_normal.v, 1, -1021, MPFR_RNDN);
    require(mpfr_cmp(cdf_lower.v, minimum_normal.v) > 0,
            "normal output range may contain subnormal values");

    // Q(t) >= phi(t)*exp(-3/2)/(t+1), so phi(t)/Q(t)<5*(t+1).
    // For effective normal inputs in [-38,9], log(CDF)' < 195.
    Mp exponential, argument, normal_bound, term, threshold;
    mpfr_set_d(argument.v, 1.5, MPFR_RNDN);
    mpfr_exp(exponential.v, argument.v, MPFR_RNDU);
    require(mpfr_cmp_ui(exponential.v, 5) < 0, "Mills ratio bound failed");
    mpfr_mul_ui(argument.v, u.v, 100*195, MPFR_RNDU);
    mpfr_exp(exponential.v, argument.v, MPFR_RNDU);
    mpfr_sub_ui(normal_bound.v, exponential.v, 1, MPFR_RNDU);
    mpfr_mul(term.v, u.v, exponential.v, MPFR_RNDU);
    mpfr_add(normal_bound.v, normal_bound.v, term.v, MPFR_RNDU);
    mpfr_set_str(threshold.v, "1e-9", 10, MPFR_RNDD);
    require(mpfr_cmp(normal_bound.v, threshold.v) < 0, "normal core relative error failed");

    Mp minus_four, exp_lower, exp_upper, sum_bound, one_plus_u, term_floor, min_normal;
    mpfr_set_si(minus_four.v, -4, MPFR_RNDN);
    mpfr_exp(exp_lower.v, minus_four.v, MPFR_RNDD);
    mpfr_exp(exp_upper.v, minus_four.v, MPFR_RNDU);
    require(mpfr_get_d(exp_lower.v, MPFR_RNDN) == monotone_cdf::poisson4_initial_mass
            && mpfr_get_d(exp_upper.v, MPFR_RNDN) == monotone_cdf::poisson4_initial_mass,
            "Poisson initial mass is not correctly rounded");
    mpfr_set_ui(term_floor.v, 20, MPFR_RNDN);
    mpfr_pow_ui(term_floor.v, term_floor.v, 39, MPFR_RNDU);
    mpfr_set_str(term.v, "0.01", 10, MPFR_RNDD);
    mpfr_div(term_floor.v, term.v, term_floor.v, MPFR_RNDD);
    mpfr_set_ui_2exp(min_normal.v, 1, -1022, MPFR_RNDN);
    require(mpfr_cmp(term_floor.v, min_normal.v) > 0, "positive sum terms may underflow");
    mpfr_add_ui(one_plus_u.v, u.v, 1, MPFR_RNDU);
    mpfr_pow_ui(sum_bound.v, one_plus_u.v, 80, MPFR_RNDU);
    mpfr_sub_ui(sum_bound.v, sum_bound.v, 1, MPFR_RNDU);
    require(mpfr_cmp(sum_bound.v, threshold.v) < 0, "positive sum relative error failed");

    std::ofstream out(argv[1]);
    require(static_cast<bool>(out), "could not create certificate");
    out << std::setprecision(17)
        << "{\n  \"mpfr_version\": \"" << mpfr_get_version() << "\",\n"
        << "  \"normal_core_accuracy_lower\": -37.5,\n"
        << "  \"normal_core_interior_relative_error_upper\": " << mpfr_get_d(normal_bound.v, MPFR_RNDU) << ",\n"
        << "  \"normal_core_kernel_assumption\": \"CORE-MATH erfc correctly-rounded contract\",\n"
        << "  \"poisson_positive_sum_interior_relative_error_upper\": " << mpfr_get_d(sum_bound.v, MPFR_RNDU) << "\n}\n";
    std::cout << std::setprecision(17) << "normal CORE-MATH composition bound: " << mpfr_get_d(normal_bound.v, MPFR_RNDU)
              << " (conditional on upstream erfc contract)\n"
              << "Poisson positive-prefix sum bound: " << mpfr_get_d(sum_bound.v, MPFR_RNDU) << '\n';
    return 0;
  } catch (const std::exception& error) { std::cerr << "error: " << error.what() << '\n'; return 1; }
}
