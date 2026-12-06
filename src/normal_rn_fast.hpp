#pragma once
// Faster front end for the certified correctly rounded standard normal CDF.
//
// normal_cdf_rn_fast(x) == normal_cdf_rn(x) for every binary64 x:
//   1. A 96-bit directed enclosure [L, U] of Phi(x) is computed.  If
//      RN64(L) == RN64(U) that value is RN64(Phi(x)) and is returned.
//   2. Otherwise the certified evaluator normal_cdf_rn (fixed 256-bit
//      enclosure plus the completed hard-case certificate) is called.
// Step 1 never returns an uncertified value, and step 2 is total under the
// contracts of docs/NORMAL_TOTALITY_COMPLETE.tex, so the totality claim is
// unchanged; only the average cost changes.
//
// Soundness of step 1 adds one mathematical ingredient to the existing
// contracts.  For |x| >= 3.6 the enclosure of erfc(z), z = |x|/sqrt(2) >= 2.5,
// comes from the classical continued fraction (DLMF 7.9.2)
//     sqrt(pi) e^{z^2} erfc(z) = 1/(z + (1/2)/(z + 1/(z + (3/2)/(z + ...)))),  z > 0.
// All partial numerators and denominators are positive, so consecutive
// convergents lie on opposite sides of the limit; the code encloses two
// consecutive convergents with directed rounding and takes their hull.
// For |x| < 3.6 the enclosure is the MPFR erfc interval already used by
// normal_round_checked, at 96 bits.
//
// Requires check_fp_environment() and the MPFR conditions of normal_cdf_rn.

namespace monotone_cdf {

struct NormalFastStats {
  unsigned long long calls = 0, continued_fraction = 0, mpfr_erfc = 0, fallback = 0;
};

double normal_cdf_rn_fast(double x, NormalFastStats* stats = nullptr);

// Test hook: directed enclosure of erfc(z) for a binary64 z >= 2.5 at the
// given precision, written to the two MPFR numbers (as void* to keep this
// header free of <mpfr.h>).  Returns false if the fraction did not converge
// within the iteration cap.
bool erfc_continued_fraction_enclosure(void* lower_mpfr, void* upper_mpfr, double z, unsigned precision);

}  // namespace monotone_cdf
