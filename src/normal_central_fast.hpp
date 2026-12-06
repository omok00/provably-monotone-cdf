#pragma once
#include "normal_checked.hpp"

namespace monotone_cdf {
// Binary64/FMA-only certificate on |x|<=2. On true, answer is RN64(Phi(x)).
// On false, no numerical claim is made and the caller must use a checked
// fallback. Requires nearest/ties-even, gradual underflow, no fast-math or
// reassociation; call check_fp_environment() before using the routine.
bool normal_central_fast(double x, double& answer);

// A complete call interface with the original checked fallback. This preserves
// its precision-budget exception policy; global successful totality is not
// asserted. The fast branch performs no MPFR calls.
inline double normal_central_hybrid_checked(double x) {
  double answer;
  if (normal_central_fast(x, answer)) return answer;
  return normal_round_checked(x).value;
}
}
