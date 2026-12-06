// Generator and verifier of certified monotone beta CDF tables.
//
//   beta-table-tool <a> <b> <table.bin> <samples.txt> [samples]
//
// Prints one JSON object and writes sampled (x, F_hat) pairs for the
// independent mpmath comparison in scripts/run_beta_tables.py.
//
// Certificate: relative error of F <= bound for every binary64 x with
// F(x) >= 2^-1000, combining
//   * left table (direct, key x):      bound from logquad_generator.hpp;
//   * right table (complement, key RN(1-x), input_extra 1.001):
//       |F_hat - F| / F <= ratio (e^E - 1)(1+u) + u,  ratio = (1 - F(x_mid)) / F(x_mid);
//     pieces with log(1-F) < -700 return 1 = RN(F) up to relative 2^-1000;
//   * the clamp to v_mid: relative error of v_mid against F(x_mid).
#include "beta_oracle.hpp"
#include "beta_table.hpp"
#include "logquad_generator.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <random>
#include <string>
#include <vector>

using beta_oracle::BetaOracle;
using gamma_oracle::Mp;
using gamma_oracle::require;
using monotone_cdf::BetaLogQuadTable;

namespace {
std::uint64_t bits(double v) {
  std::uint64_t r;
  std::memcpy(&r, &v, 8);
  return r;
}
double from_bits(std::uint64_t r) {
  double v;
  std::memcpy(&v, &r, 8);
  return v;
}
}  // namespace

int main(int argc, char** argv) {
  try {
    if (argc < 5) {
      std::fprintf(stderr, "usage: beta-table-tool <a> <b> <table.bin> <samples.txt> [samples]\n");
      return 2;
    }
    const double a = std::strtod(argv[1], nullptr), b = std::strtod(argv[2], nullptr);
    const std::string path = argv[3], sample_path = argv[4];
    const std::uint64_t samples = argc > 5 ? std::strtoull(argv[5], nullptr, 10) : 20000;
    const BetaOracle left_oracle(a, b), right_oracle(b, a);
    const auto t0 = std::chrono::steady_clock::now();

    // x_mid: smallest binary64 x in [2^-6, 1 - 2^-6] whose certified lower
    // bound of F reaches 1/2 (or an end of that range).  Staying away from 0
    // and 1 keeps both series fast; the complement bound below absorbs
    // F(x_mid) != 1/2.
    double x_mid;
    {
      Mp flo, fhi;
      left_oracle.cdf(0x1p-6, flo, fhi);
      const bool low = mpfr_cmp_d(flo.v, 0.5) >= 0;
      left_oracle.cdf(1.0 - 0x1p-6, flo, fhi);
      const bool high = mpfr_cmp_d(flo.v, 0.5) < 0;
      if (low) {
        x_mid = 0x1p-6;
      } else if (high) {
        x_mid = 1.0 - 0x1p-6;
      } else {
        std::uint64_t lo = bits(0x1p-6), hi = bits(1.0 - 0x1p-6);  // F(lo) < 1/2 <= F(hi)
        while (hi - lo > 1) {
          const std::uint64_t m = lo + (hi - lo) / 2;
          left_oracle.cdf(from_bits(m), flo, fhi);
          if (mpfr_cmp_d(flo.v, 0.5) >= 0) hi = m; else lo = m;
        }
        x_mid = from_bits(hi);
      }
    }
    double ratio;
    {
      Mp flo, fhi, r;
      left_oracle.cdf(x_mid, flo, fhi);
      mpfr_ui_sub(r.v, 1, flo.v, MPFR_RNDU);
      mpfr_div(r.v, r.v, flo.v, MPFR_RNDU);
      ratio = mpfr_get_d(r.v, MPFR_RNDU);  // sup over x >= x_mid of (1-F)/F
    }
    const double u_last = std::nextafter(1.0 - x_mid, 1.0);

    logquad::Spec left_spec, right_spec;
    right_spec.complement = true;
    right_spec.ratio = ratio;
    right_spec.options.input_extra = 1.001;
    std::uint64_t points = 0;
    auto left_nodes = logquad::generate(left_oracle, 0x1p-1074, x_mid, left_spec, 8e-10, points);
    auto right_nodes = logquad::generate(right_oracle, 0x1p-54, u_last, right_spec, 8e-10, points);
    BetaLogQuadTable(a, b, left_nodes, right_nodes).save(path);
    const double generation_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    // Verification from the stored file.
    const auto t1 = std::chrono::steady_clock::now();
    const BetaLogQuadTable table = BetaLogQuadTable::load(path);
    require(table.x_mid() == x_mid, "stored x_mid differs");
    const auto lv = logquad::verify(left_oracle, table.left().nodes(), left_spec, 1e-9);
    const auto rv = logquad::verify(right_oracle, table.right().nodes(), right_spec, 1e-9);
    // v_mid against F(x_mid): |lambda_last - phi(L_last)| plus the cr_log of x_mid.
    double mid_bound;
    {
      Mp E, s, l, rel, u, t;
      mpfr_set_ui_2exp(u.v, 1, -53, MPFR_RNDN);
      mpfr_set(E.v, lv.last_error.v, MPFR_RNDU);
      const double L = table.left().nodes().back().log_x;
      mpfr_set_d(l.v, L, MPFR_RNDN);
      Mp l1, l2;
      mpfr_mul_d(t.v, u.v, 2 * std::fabs(L), MPFR_RNDU);
      mpfr_sub(l1.v, l.v, t.v, MPFR_RNDD);
      mpfr_add(l2.v, l.v, t.v, MPFR_RNDU);
      left_oracle.slope_sup(l1, l2, s);
      mpfr_mul_d(t.v, u.v, std::fabs(L) * (1 + 0x1p-50), MPFR_RNDU);
      mpfr_mul(t.v, t.v, s.v, MPFR_RNDU);
      mpfr_add(E.v, E.v, t.v, MPFR_RNDU);
      logquad::relative_from_log_error(E, false, 1.0, rel);
      mid_bound = mpfr_get_d(rel.v, MPFR_RNDU);
      require(mid_bound <= 1e-9, "junction value certificate failed");
    }
    const double verification_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count();
    const double certified = std::max({lv.worst, rv.worst, mid_bound});

    // Diagnostics: samples for the external check, order, timing.
    std::mt19937_64 gen(bits(a) ^ (bits(b) << 1));
    auto uniform01 = [&] { return static_cast<double>(gen() >> 11) * 0x1p-53; };
    {
      std::ofstream out(sample_path, std::ios::trunc);
      for (std::uint64_t i = 0; i < samples; ++i) {
        double x;
        switch (i % 4) {
          case 0: x = uniform01(); break;
          case 1: x = std::exp2(-1074 * uniform01() * uniform01()); break;          // toward 0
          case 2: x = 1.0 - std::exp2(-53 * uniform01()); break;                     // toward 1
          default: x = x_mid * std::exp2((uniform01() - 0.5) * 0x1p-20); break;      // around x_mid
        }
        if (!(x > 0 && x < 1)) continue;
        char line[80];
        std::snprintf(line, sizeof line, "%a %a\n", x, table(x));
        out << line;
      }
    }
    std::uint64_t pairs = 0, reversals = 0;
    const double inf = std::numeric_limits<double>::infinity();
    auto check_pair = [&](double x) {
      const double y = std::nextafter(x, inf);
      ++pairs;
      if (table(y) < table(x)) ++reversals;
    };
    for (std::uint64_t i = 0; i < 3000000; ++i) {
      double x;
      const std::uint64_t r = gen();
      if (i % 3 == 0) std::memcpy(&x, &r, 8);
      else if (i % 3 == 1) x = uniform01();
      else x = 1.0 - std::exp2(-53 * uniform01());
      if (x == x) check_pair(x);
    }
    for (double start : {x_mid, std::nextafter(x_mid, 0.0), 0.5, 1.0, 0.0}) {
      double x = start;
      for (int k = 0; k < 20000; ++k) x = std::nextafter(x, -inf);
      for (int k = 0; k < 40000; ++k, x = std::nextafter(x, inf)) check_pair(x);
    }
    for (const auto& n : table.left().nodes())
      for (double x = std::nextafter(n.x, 0.0), k = 0; k < 3; ++k, x = std::nextafter(x, inf)) check_pair(x);
    for (const auto& n : table.right().nodes()) {
      const double x = 1.0 - n.x;  // node boundaries of the right table in x
      for (double y = std::nextafter(x, 0.0), k = 0; k < 3; ++k, y = std::nextafter(y, inf))
        if (y > 0 && y < 1) check_pair(y);
    }
    std::vector<double> xs(4096);
    for (double& x : xs) x = uniform01();
    volatile double sink = 0;
    std::uint64_t calls = 0;
    const auto t2 = std::chrono::steady_clock::now();
    double elapsed = 0;
    do {
      double s = 0;
      for (double x : xs) s += table(x);
      sink = sink + s;
      calls += xs.size();
      elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t2).count();
    } while (elapsed < 0.1);

    std::printf("{\"family\":\"beta\",\"method\":\"logquad-two-sided\",\"a\":\"%a\",\"b\":\"%a\",\"a_decimal\":%.17g,"
                "\"b_decimal\":%.17g,\"x_mid\":\"%a\",\"left_pieces\":%zu,\"right_pieces\":%zu,"
                "\"left_monotone_only\":%llu,\"right_monotone_only\":%llu,\"bytes\":%zu,\"oracle_points\":%llu,"
                "\"generation_seconds\":%.2f,\"verification_seconds\":%.2f,\"x_accuracy_from\":\"%a\","
                "\"left_bound\":%.4g,\"right_bound\":%.4g,\"junction_bound\":%.4g,\"certified_relative_error\":%.6g,"
                "\"adjacent_pairs\":%llu,\"reversals\":%llu,\"ns_per_call\":%.2f}\n",
                a, b, a, b, x_mid, table.left().nodes().size() - 1, table.right().nodes().size() - 1,
                static_cast<unsigned long long>(lv.monotone_only), static_cast<unsigned long long>(rv.monotone_only),
                table.bytes(), static_cast<unsigned long long>(points), generation_s, verification_s,
                lv.first_certified_key, lv.worst, rv.worst, mid_bound, certified,
                static_cast<unsigned long long>(pairs), static_cast<unsigned long long>(reversals),
                1e9 * elapsed / static_cast<double>(calls));
    return (certified <= 1e-9 && reversals == 0) ? 0 : 1;
  } catch (const std::exception& error) {
    std::fprintf(stderr, "error: %s\n", error.what());
    return 1;
  }
}
