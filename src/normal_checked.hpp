#pragma once
#include <cstdint>

namespace monotone_cdf {

enum class NormalRoundPath { special, core_bracket, mpfr_interval };
struct NormalRoundOptions {
  bool use_core = true;
  unsigned initial_precision = 96;
  unsigned maximum_precision = 4096;
};
struct NormalRoundResult {
  double value;
  NormalRoundPath path;
  unsigned precision;
  unsigned interval_attempts;
};

// Every returned finite value is certified RN64(Phi(x)); never guesses when
// the rounding is undecided. Throws at the precision budget if unresolved.
// A totality/precision-bound proof for every binary64 x is NOT supplied.
// Requires check_fp_environment() first and an unchanged FP environment.
NormalRoundResult normal_round_checked(double x, NormalRoundOptions options = {});
const char* normal_round_path_name(NormalRoundPath path);

// Directed MPFR checks of the analytic 0/1/0.5 shortcut constants.
void certify_normal_round_shortcuts();

}  // namespace monotone_cdf
