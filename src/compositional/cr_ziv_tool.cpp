// Diagnostics for the Ziv evaluators in cr_ziv.cpp.
//
//   cr-ziv-tool eval <family> <x> [params...]      one value, hex
//   cr-ziv-tool batch <file>                        "family x p1 p2" per line -> hex
//   cr-ziv-tool study <samples>                     JSON lines: fast-vs-CR, order, cost
//
// "study" compares the certified monotone compositions (generated header) with
// the correctly rounded values on random inputs, checks that the correctly
// rounded values are ordered on adjacent inputs, and records the precision the
// loop needed.  These are measurements, not the termination argument.
#include "cr_ziv.hpp"
#include "monocdf_generated.hpp"

#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace {
using monocdf_cr::ZivResult;
const double kInf = std::numeric_limits<double>::infinity();

std::int64_t ordinal(double v) {
  std::uint64_t raw;
  std::memcpy(&raw, &v, 8);
  const std::int64_t mag = static_cast<std::int64_t>(raw & ~(1ULL << 63));
  return (raw >> 63) ? -mag : mag;
}
ZivResult call(const std::string& family, double x, const std::vector<double>& p) {
  if (family == "exponential") return monocdf_cr::exponential_cdf_rn(x, p.at(0));
  if (family == "logistic") return monocdf_cr::logistic_cdf_rn(x, p.at(0), p.at(1));
  if (family == "laplace") return monocdf_cr::laplace_cdf_rn(x, p.at(0), p.at(1));
  if (family == "weibull") return monocdf_cr::weibull_cdf_rn(x, p.at(0), p.at(1));
  if (family == "cauchy") return monocdf_cr::cauchy_cdf_rn(x, p.at(0), p.at(1));
  if (family == "erlang") return monocdf_cr::erlang_cdf_rn(x, static_cast<unsigned>(p.at(0)), p.at(1));
  if (family == "poisson") return monocdf_cr::poisson_cdf_rn(x, p.at(0));
  throw std::invalid_argument("unknown family " + family);
}
struct Case {
  const char* family;
  std::vector<double> params;
  const char* generated;  // function name in the generated header
  double lo, hi;          // sampling range
};
double (*find(const char* function))(double) {
  for (const auto& e : monocdf::entries)
    if (std::strcmp(e.function, function) == 0) return e.f;
  throw std::runtime_error(std::string("no generated function ") + function);
}
void study(std::uint64_t samples) {
  const std::vector<Case> cases = {
      {"exponential", {1.0}, "exponential_0", 0.0, 40.0},
      {"exponential", {0.1}, "exponential_2", 0.0, 400.0},
      {"exponential", {3.7}, "exponential_3", 0.0, 40.0 / 3.7},
      {"logistic", {0.0, 1.0}, "logistic_0", -745.0, 40.0},
      {"logistic", {1.5, 0.3}, "logistic_1", 1.5 - 0.3 * 745.0, 1.5 + 12.0},
      {"laplace", {0.0, 1.0}, "laplace_0", -745.0, 40.0},
      {"laplace", {2.0, 0.7}, "laplace_1", 2.0 - 0.7 * 745.0, 2.0 + 28.0},
      {"weibull", {1.5, 1.0}, "weibull_1", 0.0, 12.0},
      {"weibull", {0.8, 0.1}, "weibull_3", 0.0, 10.0},
      {"cauchy", {0.0, 1.0}, "cauchy_0", -1e6, 1e6},
      {"cauchy", {-2.0, 0.5}, "cauchy_1", -1e3, 1e3},
      // No typable composition exists for these; the "composition" columns
      // refer to the rejected closed forms 1-(1+x)e^-x and 1-e^-x(1+x+x^2/2).
      {"erlang", {2.0, 1.0}, "rejected_0", 0.0, 40.0},
      {"erlang", {3.0, 1.0}, "rejected_1", 0.0, 45.0},
  };
  for (const Case& c : cases) {
    double (*fast)(double) = find(c.generated);
    std::mt19937_64 gen(std::hash<std::string>{}(std::string(c.family) + c.generated));
    std::uint64_t differ = 0, reversals = 0, pairs = 0, attempts_total = 0;
    std::int64_t worst = 0;
    double worst_x = 0;
    std::map<unsigned, std::uint64_t> precision_histogram;
    std::vector<double> xs(samples);
    for (double& x : xs) {
      const double u = static_cast<double>(gen() >> 11) * 0x1p-53;
      // half uniform, half concentrated near the lower end (tails / small x)
      x = (gen() & 1) ? c.lo + (c.hi - c.lo) * u : c.lo + (c.hi - c.lo) * std::pow(u, 8.0);
    }
    const auto t0 = std::chrono::steady_clock::now();
    std::vector<double> exact(samples);
    for (std::uint64_t i = 0; i < samples; ++i) {
      const ZivResult r = call(c.family, xs[i], c.params);
      exact[i] = r.value;
      ++precision_histogram[r.precision];
      attempts_total += r.attempts;
    }
    const double ziv_ns = 1e9 * std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()
                          / static_cast<double>(samples);
    const auto t1 = std::chrono::steady_clock::now();
    volatile double sink = 0;
    for (int rep = 0; rep < 20; ++rep)
      for (std::uint64_t i = 0; i < samples; ++i) sink = sink + fast(xs[i]);
    const double fast_ns = 1e9 * std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count()
                           / static_cast<double>(20 * samples);
    for (std::uint64_t i = 0; i < samples; ++i) {
      const double approx = fast(xs[i]);
      const std::int64_t d = std::llabs(ordinal(approx) - ordinal(exact[i]));
      if (d) ++differ;
      if (d > worst) worst = d, worst_x = xs[i];
      const double y = std::nextafter(xs[i], kInf);
      ++pairs;
      if (call(c.family, y, c.params).value < exact[i]) ++reversals;
    }
    std::printf("{\"family\":\"%s\",\"params\":[", c.family);
    for (std::size_t k = 0; k < c.params.size(); ++k) std::printf("%s\"%a\"", k ? "," : "", c.params[k]);
    std::printf("],\"samples\":%llu,\"range\":[\"%a\",\"%a\"],\"composition_differs_from_cr\":%llu,"
                "\"composition_max_distance_steps\":%lld,\"composition_max_distance_at\":\"%a\","
                "\"cr_adjacent_pairs\":%llu,\"cr_reversals\":%llu,\"mean_attempts\":%.4f,"
                "\"cr_ns_per_call\":%.0f,\"composition_ns_per_call\":%.1f,\"precision_histogram\":{",
                static_cast<unsigned long long>(samples), c.lo, c.hi,
                static_cast<unsigned long long>(differ), static_cast<long long>(worst), worst_x,
                static_cast<unsigned long long>(pairs), static_cast<unsigned long long>(reversals),
                static_cast<double>(attempts_total) / static_cast<double>(samples), ziv_ns, fast_ns);
    bool first = true;
    for (const auto& kv : precision_histogram) {
      std::printf("%s\"%u\":%llu", first ? "" : ",", kv.first, static_cast<unsigned long long>(kv.second));
      first = false;
    }
    std::printf("}}\n");
    std::fflush(stdout);
  }
}
}  // namespace

int main(int argc, char** argv) {
  try {
    const std::string mode = argc > 1 ? argv[1] : "";
    if (mode == "eval" && argc >= 4) {
      std::vector<double> p;
      for (int i = 4; i < argc; ++i) p.push_back(std::strtod(argv[i], nullptr));
      const ZivResult r = call(argv[2], std::strtod(argv[3], nullptr), p);
      std::printf("%a precision=%u attempts=%u\n", r.value, r.precision, r.attempts);
      return 0;
    }
    if (mode == "batch" && argc == 3) {
      std::ifstream in(argv[2]);
      std::string line;
      while (std::getline(in, line)) {
        std::istringstream row(line);
        std::string family, token;
        if (!(row >> family)) continue;
        std::vector<double> v;
        while (row >> token) v.push_back(std::strtod(token.c_str(), nullptr));
        const double x = v.at(0);
        v.erase(v.begin());
        const ZivResult r = call(family, x, v);
        std::printf("%a %u\n", r.value, r.precision);
      }
      return 0;
    }
    if (mode == "study") {
      study(argc > 2 ? std::strtoull(argv[2], nullptr, 10) : 200000);
      return 0;
    }
  } catch (const std::exception& error) {
    std::cerr << "error: " << error.what() << "\n";
    return 1;
  }
  std::cerr << "usage: cr-ziv-tool eval|batch|study ...\n";
  return 2;
}
