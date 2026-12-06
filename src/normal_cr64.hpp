#pragma once
// Correctly rounded standard normal CDF using binary64 arithmetic only.
//
// normal_cdf_cr64(x) returns RN(Phi(x)), the binary64 number nearest to the
// standard normal CDF (ties to even), for every binary64 x.  It performs no
// MPFR/GMP calls and no long double or 128-bit arithmetic: every value is a
// binary64 number or an exact unevaluated sum of binary64 numbers, and every
// rounding error is bounded by a binary64 radius (see multiword_ball.hpp and
// docs/NORMAL_CR64.md).
//
// Soundness (a returned value is RN(Phi(x))) does not depend on any search
// result: the value is returned only after an exact comparison shows that a
// rigorous enclosure of Phi(x) lies strictly between two rounding midpoints.
// Termination uses the completed hard-case certificate
// (docs/NORMAL_TOTALITY_COMPLETE.tex): outside the certified tail table,
// every active input has Phi(x) farther than 2^-180 ulp from every midpoint,
// and the last phase checks that its enclosure is narrower than that.
// docs/NORMAL_CR64_TERMINATION_KO.tex proves a priori that the check always
// passes: the last (6-word) enclosure has relative radius at most 2^-271.58
// for every such input, against the 2^-235 needed.  So, under the
// assumptions listed there (IEEE binary64, C Annex F library behaviour, the
// certificate, the C++ code matching the model), normal_cdf_cr64 returns
// RN(Phi(x)) without throwing for every non-NaN x.  It is a paper proof, not
// a Lean one; the run-time check stays as a guard.
//
// Requirements: IEEE binary64, round-to-nearest ties-to-even, gradual
// underflow, compiled with -ffp-contract=off and without fast-math.
// normal_cdf_cr64 checks the environment on its first call (and the rounding
// mode on every call) and throws std::runtime_error if it is not met.
#include <cstdint>

namespace monotone_cdf {

struct NormalCr64Info {
  int path = 0;              // 0 special/shortcut, 1 tail table, 2 enclosure
  int words = 0;             // words per expansion in the deciding phase
  int method = 0;            // 1 series, 2 continued fraction
  int terms = 0;             // series terms or continued-fraction steps
  double log2_rel_radius = 0;  // log2(radius / |centre|) of the deciding phase
  double slack_bits = 0;     // log2(allowed width / actual width), last phase
};

double normal_cdf_cr64(double x, NormalCr64Info* info = nullptr);

// One phase with a fixed expansion length (2 to 6 words; the evaluator uses
// 2, 3, 6).  Returns true and sets answer = RN(Phi(x)) when the enclosure
// decides the rounding, false otherwise (never a wrong value).  Meant for
// |x| > 2^-55 and -38.25 < x < 7.5; returns false outside -40 < x < 9.
bool normal_cr64_phase(double x, int words, double& answer, NormalCr64Info* info = nullptr);

// Environment check (rounding mode, gradual underflow); throws on failure.
void normal_cr64_check_environment();

// Number of exact (fallback) renormalisations performed so far in this
// thread; diagnostics only.
long normal_cr64_exact_renorm_count();

// Constants computed at run time with binary64 arithmetic, for testing:
// writes the centre words (largest first) and the radius.
void normal_cr64_constant(int which, int words, double* centre, double* radius);

}  // namespace monotone_cdf
