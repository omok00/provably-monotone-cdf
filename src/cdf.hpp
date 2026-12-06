#pragma once

#include <iosfwd>

namespace monotone_cdf {

// Binary64 input and output. These three fixed-parameter functions are
// stateless; NaN returns NaN. See docs/CERTIFICATION.md for the guarantees.
double normal(double x);
double gamma_shape2_scale1(double x);
double poisson_lambda4(double x);

// Recomputes the directed-rounding endpoint and Poisson-table certificates.
// Throws std::runtime_error if any assertion fails.
void certify(std::ostream& out);

}  // namespace monotone_cdf
