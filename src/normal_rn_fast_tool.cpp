// Diagnostics for normal_cdf_rn_fast.
//   normal-rn-fast contain <count>          continued-fraction enclosure vs 400-bit MPFR erfc
//   normal-rn-fast compare <count> <seed>   bitwise comparison with the certified normal_cdf_rn
//   normal-rn-fast time <count>             cost of the fast front end alone
//   normal-rn-fast eval <x>
// Agreement on these inputs is a diagnostic; equality for all inputs follows
// from the enclosure argument stated in normal_rn_fast.hpp.
#include "normal_rn_fast.hpp"
#include "normal_total_certificate.hpp"
#include "table.hpp"

#include <mpfr.h>

#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>

using namespace monotone_cdf;

namespace {
double uniform01(std::mt19937_64& gen) { return static_cast<double>(gen() >> 11) * 0x1p-53; }
double draw_x(std::mt19937_64& gen) {
  switch (gen() % 4) {
    case 0: return -38.25 + 45.75 * uniform01(gen);            // whole active range
    case 1: return -8.0 + 16.0 * uniform01(gen);                // centre
    case 2: return (gen() & 1 ? 1 : -1) * std::ldexp(1.0 + uniform01(gen), static_cast<int>(gen() % 60) - 55);
    default: {                                                  // around the path switch at 3.6
      const double base = (gen() & 1) ? 3.6 : -3.6;
      return base + (uniform01(gen) - 0.5) * 1e-3;
    }
  }
}
std::uint64_t bits(double v) {
  std::uint64_t r;
  std::memcpy(&r, &v, 8);
  return r;
}
}  // namespace

int main(int argc, char** argv) {
  const std::string mode = argc > 1 ? argv[1] : "";
  check_fp_environment();
  if (mode == "eval" && argc == 3) {
    const double x = std::strtod(argv[2], nullptr);
    std::printf("%a %a\n", normal_cdf_rn_fast(x), normal_cdf_rn(x));
    return 0;
  }
  if (mode == "contain" && argc == 3) {
    const std::uint64_t count = std::strtoull(argv[2], nullptr, 10);
    std::mt19937_64 gen(7);
    mpfr_t lo, hi, z, ref_lo, ref_hi, width;
    mpfr_inits2(96, lo, hi, static_cast<mpfr_ptr>(nullptr));
    mpfr_inits2(400, z, ref_lo, ref_hi, width, static_cast<mpfr_ptr>(nullptr));
    std::uint64_t failures = 0, not_converged = 0;
    double worst_log2_width = -1e9;
    for (std::uint64_t i = 0; i < count; ++i) {
      const double v = i < 4 ? std::vector<double>{2.5, 2.5000000000000004, 27.05, 28.3}[i]
                             : 2.5 + 26.0 * std::pow(uniform01(gen), (i & 1) ? 1.0 : 3.0);
      if (!erfc_continued_fraction_enclosure(lo, hi, v, 96)) {
        ++not_converged;
        continue;
      }
      mpfr_set_d(z, v, MPFR_RNDN);
      mpfr_erfc(ref_lo, z, MPFR_RNDD);
      mpfr_erfc(ref_hi, z, MPFR_RNDU);
      if (mpfr_cmp(lo, ref_lo) > 0 || mpfr_cmp(hi, ref_hi) < 0) {
        if (!failures++) std::printf("containment failure at z=%a\n", v);
      }
      mpfr_sub(width, hi, lo, MPFR_RNDU);
      mpfr_div(width, width, ref_lo, MPFR_RNDU);
      const double l2 = std::log2(mpfr_get_d(width, MPFR_RNDU));
      if (l2 > worst_log2_width) worst_log2_width = l2;
    }
    std::printf("{\"mode\":\"contain\",\"tested\":%llu,\"containment_failures\":%llu,\"not_converged\":%llu,"
                "\"max_log2_relative_width\":%.2f}\n",
                static_cast<unsigned long long>(count), static_cast<unsigned long long>(failures),
                static_cast<unsigned long long>(not_converged), worst_log2_width);
    return failures ? 1 : 0;
  }
  if ((mode == "compare" && argc == 4) || (mode == "time" && argc == 3)) {
    const std::uint64_t count = std::strtoull(argv[2], nullptr, 10);
    std::mt19937_64 gen(mode == "compare" ? std::strtoull(argv[3], nullptr, 10) : 99);
    std::vector<double> xs(count);
    for (double& x : xs) x = mode == "time" ? -38.25 + 45.75 * uniform01(gen) : draw_x(gen);
    NormalFastStats stats;
    std::vector<double> fast(count);
    const auto t0 = std::chrono::steady_clock::now();
    for (std::uint64_t i = 0; i < count; ++i) fast[i] = normal_cdf_rn_fast(xs[i], &stats);
    const double fast_ns = 1e9 * std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()
                           / static_cast<double>(count);
    std::uint64_t mismatches = 0;
    double slow_ns = 0;
    if (mode == "compare") {
      const auto t1 = std::chrono::steady_clock::now();
      for (std::uint64_t i = 0; i < count; ++i) {
        const double want = normal_cdf_rn(xs[i]);
        if (bits(want) != bits(fast[i])) {
          if (!mismatches++) std::printf("mismatch at x=%a fast=%a certified=%a\n", xs[i], fast[i], want);
        }
      }
      slow_ns = 1e9 * std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count()
                / static_cast<double>(count);
    }
    std::printf("{\"mode\":\"%s\",\"inputs\":%llu,\"mismatches\":%llu,\"fast_ns_per_call\":%.0f,"
                "\"certified_ns_per_call\":%.0f,\"continued_fraction\":%llu,\"mpfr_erfc_96\":%llu,"
                "\"fallback_to_certified\":%llu}\n",
                mode.c_str(), static_cast<unsigned long long>(count),
                static_cast<unsigned long long>(mismatches), fast_ns, slow_ns, stats.continued_fraction,
                stats.mpfr_erfc, stats.fallback);
    return mismatches ? 1 : 0;
  }
  std::fprintf(stderr, "usage: normal-rn-fast contain|compare|time|eval ...\n");
  return 2;
}
