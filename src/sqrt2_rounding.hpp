#pragma once

namespace monotone_cdf {

struct Sqrt2Division {
  double rounded;
  double lower;
  double upper;
  unsigned corrections;
  bool used_binary_search;
};

// Nearest/ties-to-even x/sqrt(2), decided by exact integer square comparisons.
// lower/upper enclose the exact quotient, not the rounded quotient.
// Finite inputs always terminate; no MPFR or transcendental oracle is needed.
Sqrt2Division divide_sqrt2_exact(double x);

}  // namespace monotone_cdf
