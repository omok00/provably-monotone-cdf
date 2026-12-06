#pragma once

namespace monotone_cdf {

struct NormalSeriesOptions {
  unsigned initial_precision = 128;
  unsigned maximum_precision = 4096;
};
struct NormalSeriesResult {
  double value;
  unsigned precision;
  unsigned terms;
  unsigned attempts;
};

// Independent normal-CDF certificate: no erf/erfc calls and no CORE-MATH
// correctness assumption. Uses directed MPFR arithmetic, pi and exp.
// Every successful return is RN64(Phi(x)) under the documented contracts.
// Throws rather than returning a guess when the precision budget is exhausted.
// Successful numerical totality over all binary64 inputs is NOT proved.
NormalSeriesResult normal_series_checked(double x, NormalSeriesOptions options = {});

}  // namespace monotone_cdf
