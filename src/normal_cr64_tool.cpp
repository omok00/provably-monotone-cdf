// Test and measurement driver for normal_cdf_cr64 (binary64-only CR Phi).
// MPFR is used here only as an independent reference; the evaluator under
// test (normal_cr64.cpp) never calls it.
//
//   normal-cr64 constants
//   normal-cr64 eval <x>...
//   normal-cr64 random <count> <seed> [words]   compare with normal_cdf_rn
//   normal-cr64 grid <count> [words]            evenly spaced in (-38.25, 7.5)
//   normal-cr64 file <inputs.bin> [words]       9-byte records (group, bits)
//   normal-cr64 time <count> <seed>             timing, both evaluators
//
// With [words] given, only that phase runs (normal_cr64_phase) and an
// undecided phase counts as a failure; otherwise the full evaluator runs.
#include <mpfr.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <random>
#include <string>
#include <vector>

#include "normal_cr64.hpp"
#include "normal_total_certificate.hpp"
#include "table.hpp"

namespace {
using monotone_cdf::NormalCr64Info;

std::uint64_t bits(double x) {
  std::uint64_t b;
  std::memcpy(&b, &x, 8);
  return b;
}
double from_bits(std::uint64_t b) {
  double x;
  std::memcpy(&x, &b, 8);
  return x;
}

// Active inputs (-38.25, 7.5), |x| > 2^-55: log-uniform magnitude half of
// the time, uniform value otherwise.
double random_input(std::mt19937_64& rng) {
  for (;;) {
    double x;
    if (rng() & 1) {
      std::uniform_real_distribution<double> u(-38.25, 7.5);
      x = u(rng);
    } else {
      std::uniform_real_distribution<double> e(-55.0, std::log2(38.25));
      x = std::exp2(e(rng));
      if (rng() & 1) x = -x;
    }
    if (x > -38.25 && x < 7.5 && std::fabs(x) > 0x1p-55) return x;
  }
}

struct Summary {
  std::uint64_t inputs = 0, agree = 0, disagree = 0, undecided = 0, errors = 0;
  std::map<int, std::uint64_t> words;  // deciding phase -> count
  std::map<int, double> worst_rel;     // phase -> max log2 relative radius
  double min_slack = INFINITY;         // final phase only
  std::string examples;
  void note(double x, const char* what, double got, double want) {
    if (examples.size() > 1200) return;
    char buf[200];
    std::snprintf(buf, sizeof buf, "%s{\"x\":\"%a\",\"what\":\"%s\",\"got\":\"%a\",\"want\":\"%a\"}",
                  examples.empty() ? "" : ",", x, what, got, want);
    examples += buf;
  }
};

void check_one(double x, int words, Summary& s) {
  ++s.inputs;
  const double want = monotone_cdf::normal_cdf_rn(x);
  NormalCr64Info info;
  double got = NAN;
  try {
    if (words) {
      if (!monotone_cdf::normal_cr64_phase(x, words, got, &info)) {
        ++s.undecided;
        s.note(x, "undecided", got, want);
        return;
      }
    } else {
      got = monotone_cdf::normal_cdf_cr64(x, &info);
    }
  } catch (const std::exception& e) {
    ++s.errors;
    s.note(x, e.what(), got, want);
    return;
  }
  if (bits(got) == bits(want)) {
    ++s.agree;
  } else {
    ++s.disagree;
    s.note(x, "mismatch", got, want);
  }
  if (info.path == 2 || words) {
    ++s.words[info.words];
    auto it = s.worst_rel.find(info.words);
    if (it == s.worst_rel.end() || info.log2_rel_radius > it->second)
      s.worst_rel[info.words] = info.log2_rel_radius;
    if (info.words == 6 && info.slack_bits < s.min_slack) s.min_slack = info.slack_bits;
  } else {
    ++s.words[0];
  }
}

void print(const char* mode, const Summary& s, int words, double secs) {
  std::printf("{\"mode\":\"%s\",\"forced_words\":%d,\"inputs\":%llu,\"agree\":%llu,\"disagree\":%llu,"
              "\"undecided\":%llu,\"errors\":%llu,\"seconds\":%.2f,\"deciding_words\":{",
              mode, words, (unsigned long long)s.inputs, (unsigned long long)s.agree,
              (unsigned long long)s.disagree, (unsigned long long)s.undecided,
              (unsigned long long)s.errors, secs);
  bool first = true;
  for (const auto& kv : s.words) {
    std::printf("%s\"%d\":%llu", first ? "" : ",", kv.first, (unsigned long long)kv.second);
    first = false;
  }
  std::printf("},\"max_log2_rel_radius\":{");
  first = true;
  for (const auto& kv : s.worst_rel) {
    std::printf("%s\"%d\":%.2f", first ? "" : ",", kv.first, kv.second);
    first = false;
  }
  std::printf("},\"min_final_slack_bits\":%.2f,\"exact_renorms\":%ld,\"examples\":[%s]}\n",
              std::isfinite(s.min_slack) ? s.min_slack : -1.0, monotone_cdf::normal_cr64_exact_renorm_count(),
              s.examples.c_str());
}

double seconds_since(std::chrono::steady_clock::time_point t0) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

// |sum of centre words - exact| <= radius, checked with 2000-bit MPFR.
int run_constants() {
  int bad = 0;
  mpfr_t exact, sum, diff;
  mpfr_inits2(2000, exact, sum, diff, (mpfr_ptr)0);
  for (int which = 0; which < 2; ++which) {
    if (which == 0) {
      mpfr_const_log2(exact, MPFR_RNDN);
    } else {
      mpfr_const_pi(exact, MPFR_RNDN);
      mpfr_mul_2ui(exact, exact, 1, MPFR_RNDN);
      mpfr_rec_sqrt(exact, exact, MPFR_RNDN);
    }
    for (int words = 2; words <= 6; ++words) {
      double c[6] = {0}, r = 0;
      monotone_cdf::normal_cr64_constant(which, words, c, &r);
      mpfr_set_d(sum, 0, MPFR_RNDN);
      for (int i = 0; i < words; ++i) mpfr_add_d(sum, sum, c[i], MPFR_RNDN);  // exact at 2000 bits
      mpfr_sub(diff, sum, exact, MPFR_RNDN);
      mpfr_abs(diff, diff, MPFR_RNDN);
      const bool ok = mpfr_cmp_d(diff, r) <= 0;
      bad += !ok;
      const double err = mpfr_get_d(diff, MPFR_RNDU);
      std::printf("{\"constant\":\"%s\",\"words\":%d,\"log2_radius\":%.2f,\"log2_error\":%.2f,\"ok\":%s,"
                  "\"radius_hex\":\"%a\",\"centre_hex\":[",
                  which == 0 ? "ln2" : "1/sqrt(2pi)", words, std::log2(r),
                  err > 0 ? std::log2(err) : -9999.0, ok ? "true" : "false", r);
      for (int i = 0; i < words; ++i) std::printf("%s\"%a\"", i ? "," : "", c[i]);
      std::printf("]}\n");
    }
  }
  mpfr_clears(exact, sum, diff, (mpfr_ptr)0);
  return bad ? 1 : 0;
}

}  // namespace

int main(int argc, char** argv) {
  try {
    monotone_cdf::check_fp_environment();
    monotone_cdf::normal_cr64_check_environment();
    const std::string mode = argc > 1 ? argv[1] : "";
    if (mode == "constants") return run_constants();
    if (mode == "eval") {
      for (int i = 2; i < argc; ++i) {
        const double x = std::strtod(argv[i], nullptr);
        NormalCr64Info info;
        const double v = monotone_cdf::normal_cdf_cr64(x, &info);
        const double w = monotone_cdf::normal_cdf_rn(x);
        std::printf("{\"x\":\"%a\",\"cr64\":\"%a\",\"rn256\":\"%a\",\"same\":%s,\"path\":%d,\"words\":%d,"
                    "\"method\":%d,\"log2_rel_radius\":%.2f}\n",
                    x, v, w, bits(v) == bits(w) ? "true" : "false", info.path, info.words, info.method,
                    info.log2_rel_radius);
      }
      return 0;
    }
    if ((mode == "random" && argc >= 4) || (mode == "grid" && argc >= 3) || (mode == "file" && argc >= 3)) {
      Summary s;
      const auto t0 = std::chrono::steady_clock::now();
      int words = 0;
      if (mode == "random") {
        const long long count = std::atoll(argv[2]);
        std::mt19937_64 rng(std::strtoull(argv[3], nullptr, 10));
        words = argc > 4 ? std::atoi(argv[4]) : 0;
        for (long long i = 0; i < count; ++i) check_one(random_input(rng), words, s);
      } else if (mode == "grid") {
        const long long count = std::atoll(argv[2]);
        words = argc > 3 ? std::atoi(argv[3]) : 0;
        for (long long i = 0; i < count; ++i) {
          const double x = -38.25 + (7.5 + 38.25) * (static_cast<double>(i) + 0.5) / static_cast<double>(count);
          if (std::fabs(x) > 0x1p-55) check_one(x, words, s);
        }
      } else {
        std::ifstream f(argv[2], std::ios::binary);
        if (!f) throw std::runtime_error("cannot open inputs file");
        words = argc > 3 ? std::atoi(argv[3]) : 0;
        unsigned char rec[9];
        while (f.read(reinterpret_cast<char*>(rec), 9)) {
          std::uint64_t b;
          std::memcpy(&b, rec + 1, 8);
          const double x = from_bits(b);
          // The phase routine is only defined on the enclosure domain.
          if (words && !(x > -38.25 && x < 7.5 && std::fabs(x) > 0x1p-55)) continue;
          check_one(x, words, s);
        }
      }
      print(mode.c_str(), s, words, seconds_since(t0));
      return (s.disagree || s.errors || (words && s.undecided)) ? 1 : 0;
    }
    if (mode == "profile" && argc >= 4) {
      // One phase on an even grid of (-38.25, 7.5) plus a log grid of small
      // |x|; per unit interval of x: max terms, max relative radius, min
      // slack, mean time.  No reference evaluation.
      const long long count = std::atoll(argv[2]);
      const int words = std::atoi(argv[3]);
      struct Bucket {
        long long n = 0, undecided = 0;
        int max_terms = 0;
        double worst_rel = -INFINITY, min_slack = INFINITY, secs = 0;
      };
      std::map<int, Bucket> buckets;
      auto run = [&](double x, int key) {
        NormalCr64Info info;
        double v;
        const auto t0 = std::chrono::steady_clock::now();
        const bool ok = monotone_cdf::normal_cr64_phase(x, words, v, &info);
        Bucket& b = buckets[key];
        b.secs += seconds_since(t0);
        ++b.n;
        b.undecided += !ok;
        b.max_terms = std::max(b.max_terms, info.terms);
        b.worst_rel = std::max(b.worst_rel, info.log2_rel_radius);
        b.min_slack = std::min(b.min_slack, info.slack_bits);
      };
      for (long long i = 0; i < count; ++i) {
        const double x = -38.25 + (7.5 + 38.25) * (static_cast<double>(i) + 0.5) / static_cast<double>(count);
        if (std::fabs(x) > 0x1p-55) run(x, static_cast<int>(std::floor(x)));
      }
      for (long long i = 0; i < count / 10; ++i) {  // |x| in (2^-55, 1), key 100
        const double x = std::exp2(-55.0 + 55.0 * (static_cast<double>(i) + 0.5) / static_cast<double>(count / 10));
        run(i & 1 ? x : -x, 100);
      }
      std::printf("{\"mode\":\"profile\",\"words\":%d,\"buckets\":[", words);
      bool first = true;
      for (const auto& kv : buckets) {
        const Bucket& b = kv.second;
        std::printf("%s\n{\"from\":%d,\"n\":%lld,\"undecided\":%lld,\"max_terms\":%d,\"max_log2_rel_radius\":%.2f,"
                    "\"min_slack_bits\":%.2f,\"mean_us\":%.2f}",
                    first ? "" : ",", kv.first, b.n, b.undecided, b.max_terms, b.worst_rel,
                    std::isfinite(b.min_slack) ? b.min_slack : 9999.0, 1e6 * b.secs / static_cast<double>(b.n));
        first = false;
      }
      std::printf("]}\n");
      return 0;
    }
    if (mode == "time" && argc >= 4) {
      const long long count = std::atoll(argv[2]);
      std::mt19937_64 rng(std::strtoull(argv[3], nullptr, 10));
      std::vector<double> xs(static_cast<std::size_t>(count));
      for (auto& x : xs) x = random_input(rng);
      double sink = 0;
      auto t0 = std::chrono::steady_clock::now();
      for (double x : xs) sink += monotone_cdf::normal_cdf_cr64(x);
      const double a = seconds_since(t0);
      t0 = std::chrono::steady_clock::now();
      for (double x : xs) sink += monotone_cdf::normal_cdf_rn(x);
      const double b = seconds_since(t0);
      std::printf("{\"mode\":\"time\",\"inputs\":%lld,\"cr64_us_per_call\":%.3f,\"rn256_us_per_call\":%.3f,"
                  "\"sink\":%.3g}\n",
                  count, 1e6 * a / count, 1e6 * b / count, sink);
      return 0;
    }
    std::fprintf(stderr, "usage: normal-cr64 constants|eval|random|grid|file|time ...\n");
    return 2;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
  }
}
