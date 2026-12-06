#include "table.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

extern "C" double cr_erfc(double);

namespace monotone_cdf {
double normal_core(double x) {
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
  if (!__builtin_cpu_supports("avx") || !__builtin_cpu_supports("fma"))
    throw std::runtime_error("this CORE-MATH build requires AVX and FMA");
#endif
  if (std::isnan(x)) return std::numeric_limits<double>::quiet_NaN();
  if (x <= -40.0) return 0.0;
  if (x >= 8.0) return 1.0;
  const double t = normal_inverse_root_two * x;
  const double q = cr_erfc(-t);
  return 0.5 * q;
}

double poisson4_positive_sum(double x) {
  if (std::isnan(x)) return std::numeric_limits<double>::quiet_NaN();
  if (x < 0.0) return 0.0;
  if (x >= 40.0) return 1.0;
  const int k = static_cast<int>(x);  // floor(x), since 0 <= x < 40
  // Correctly rounded exp(-4), checked by the MPFR certificate tool.
  double term = poisson4_initial_mass;
  double sum = term;
  for (int j = 1; j <= k; ++j) {
    const double scaled = term * 4.0;
    term = scaled / static_cast<double>(j);
    sum = sum + term;
  }
  return std::min(1.0, sum);
}
}
