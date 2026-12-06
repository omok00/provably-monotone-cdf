#pragma once
// Correctly rounded binary64 CDFs by directed MPFR enclosures and Ziv's
// strategy.  Every returned value is RN64 of the exact CDF for the given
// binary64 arguments: the enclosure [L, U] contains the exact value and the
// result is returned only when RN64(L) == RN64(U).
//
// Termination.  The loop stops as soon as the enclosure no longer contains a
// rounding midpoint.  Midpoints are dyadic rationals, so the loop terminates
// for every input whose exact CDF value is not a dyadic rational:
//   * exponential, Laplace, logistic, Weibull: the value is a nonconstant
//     rational function of e^a with a != 0 algebraic, hence transcendental
//     (Hermite-Lindemann).  The algebraic exceptions (x == loc, x <= 0) are
//     returned exactly before the loop.
//   * Cauchy: atan(z)/pi with rational z is rational only for z in {0, +-1}
//     and otherwise transcendental (Gelfond-Schneider); the three exceptional
//     values 1/4, 1/2, 3/4 are returned exactly.
//   * Erlang (gamma with integer shape k) and Poisson: the value is
//     1 - e^(-t) S(t) or e^(-t) S(t) with S a polynomial with positive rational
//     coefficients and t > 0 rational, again transcendental.  The closed form
//     1 - e^(-t) S(t) is NOT typable as a monotone composition (and its direct
//     binary64 evaluation does reverse); correct rounding gives monotonicity.
// No a-priori bound on the needed precision follows from these theorems; the
// budget below is therefore a resource limit, and exceeding it throws.
// (The standard normal CDF has no such theorem; there totality was obtained
// from an exhaustive search instead, see docs/NORMAL_TOTALITY_COMPLETE.tex.)
//
// Requirements: default MPFR exponent range, parameters finite and positive
// where a rate/scale/shape is expected.  Not thread-hostile; allocates.

namespace monocdf_cr {

struct ZivOptions {
  unsigned initial_precision = 128;
  unsigned maximum_precision = 1u << 20;
};
struct ZivResult {
  double value;
  unsigned precision;  // 0 when the value was returned without an enclosure
  unsigned attempts;
};

ZivResult exponential_cdf_rn(double x, double rate, ZivOptions options = {});
ZivResult logistic_cdf_rn(double x, double loc, double scale, ZivOptions options = {});
ZivResult laplace_cdf_rn(double x, double loc, double scale, ZivOptions options = {});
ZivResult weibull_cdf_rn(double x, double shape, double scale, ZivOptions options = {});
ZivResult cauchy_cdf_rn(double x, double loc, double scale, ZivOptions options = {});
// Gamma CDF with integer shape 1 <= shape <= 2^20 (Erlang); chi-square with an
// even number 2k of degrees of freedom is erlang_cdf_rn(x, k, 0.5).
ZivResult erlang_cdf_rn(double x, unsigned shape, double rate, ZivOptions options = {});
// P[N <= x] for N ~ Poisson(mean), 0 < mean <= 2^16.
ZivResult poisson_cdf_rn(double x, double mean, ZivOptions options = {});

}  // namespace monocdf_cr
