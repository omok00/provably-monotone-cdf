#include "cdf.hpp"
#include "table.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using monotone_cdf::CdfTable;
using Clock = std::chrono::steady_clock;
volatile double sink = 0;
void require(bool ok, const char* text) { if (!ok) throw std::runtime_error(text); }

template<class F> void pair(F&& f, double x, std::size_t& count) {
  const double next = std::nextafter(x, std::numeric_limits<double>::infinity());
  const double a = f(x), b = f(next);
  if (!(a >= 0 && b <= 1 && a <= b)) {
    std::cerr << std::hexfloat << "failure: " << x << " " << next << " -> " << a << " " << b << '\n';
    throw std::runtime_error("adjacent input order reversed");
  }
  ++count;
}

template<class F> void special(F&& f) {
  const double inf = std::numeric_limits<double>::infinity();
  require(f(-inf) == 0 && f(inf) == 1 && f(-0.) == f(0.)
          && std::isnan(f(std::numeric_limits<double>::quiet_NaN())),
          "special value contract failed");
}

template<class F> double time_ns(F&& f, const std::vector<double>& inputs, std::size_t rounds) {
  double result = 0;
  for (std::size_t i = 0; i < std::min<std::size_t>(100, inputs.size()); ++i) result += f(inputs[i]);
  const auto start = Clock::now();
  for (std::size_t j = 0; j < rounds; ++j)
    for (double x : inputs) result += f(x);
  const auto stop = Clock::now();
  sink = result;
  return std::chrono::duration<double, std::nano>(stop-start).count() / (rounds*inputs.size());
}

double naive_normal(double x) { return 0.5*std::erfc(-x/std::sqrt(2.0)); }
double naive_gamma2(double x) { return x <= 0 ? 0 : 1-(1+x)*std::exp(-x); }

void experiments(const std::filesystem::path& directory, const std::string& mode,
                 const std::string& report_path) {
  std::ofstream report(report_path);
  require(static_cast<bool>(report), "cannot write research report");
  report << std::setprecision(17) << "{\n  \"mode\": \"" << mode << "\",\n  \"results\": [\n";
  std::mt19937_64 rng(20261005);
  bool first_record = true;
  for (const std::string& name : {std::string("normal"), std::string("gamma2"), std::string("poisson4")}) {
    CdfTable table = CdfTable::load((directory/(name+".mcdf")).string());
    const double low = table.nodes().front().x, high = table.nodes().back().x;
    auto baseline = name == "normal" ? monotone_cdf::normal : name == "gamma2"
                    ? monotone_cdf::gamma_shape2_scale1 : monotone_cdf::poisson_lambda4;
    std::uniform_real_distribution<double> domain(low, high);
    std::vector<double> inputs(2000);
    for (double& x : inputs) x = domain(rng);
    std::size_t pairs = 0;
    double max_relative = 0;
    double alternative_relative = 0;
    special(table);
    if (name == "normal") special(monotone_cdf::normal_core);
    if (name == "poisson4") special(monotone_cdf::poisson4_positive_sum);
    if (mode == "selftest") {
      const double inf = std::numeric_limits<double>::infinity();
      for (const auto& node : table.nodes()) {
        pair(table, node.x, pairs);
        pair(table, std::nextafter(node.x, -inf), pairs);
      }
      for (int i = 0; i < 100000; ++i) {
        const std::uint64_t bits = rng();
        double x;
        std::memcpy(&x, &bits, sizeof x);
        if (std::isfinite(x)) {
          pair(table, x, pairs);
          if (name == "normal") pair(monotone_cdf::normal_core, x, pairs);
          if (name == "poisson4") pair(monotone_cdf::poisson4_positive_sum, x, pairs);
        }
      }
      for (double x : inputs) {
        pair(table, x, pairs);
        const double reference = baseline(x);
        max_relative = std::max(max_relative, std::abs(table(x)-reference)/reference);
        if (name == "normal") {
          pair(monotone_cdf::normal_core, x, pairs);
          alternative_relative = std::max(alternative_relative, std::abs(monotone_cdf::normal_core(x)-reference)/reference);
        }
        if (name == "poisson4") {
          pair(monotone_cdf::poisson4_positive_sum, x, pairs);
          alternative_relative = std::max(alternative_relative, std::abs(monotone_cdf::poisson4_positive_sum(x)-reference)/reference);
        }
      }
      require(max_relative < 1e-9, "observed table error exceeds target");
      require(alternative_relative < 1e-9, "observed alternative error exceeds target");
      if (name == "normal") {
        const double x = -0x1.0db6c2454e090p+0;
        pair(table, x, pairs);
        pair(monotone_cdf::normal_core, x, pairs);
        for (double edge : {-40.0, -37.5, -10.0, 0.0, 8.0}) {
          pair(monotone_cdf::normal_core, edge, pairs);
          pair(monotone_cdf::normal_core, std::nextafter(edge, -inf), pairs);
        }
        std::uniform_real_distribution<double> wide(-37.5, 8.0);
        for (int i = 0; i < 2000; ++i) {
          const double input = wide(rng);
          pair(monotone_cdf::normal_core, input, pairs);
          const double reference = baseline(input);
          alternative_relative = std::max(alternative_relative,
              std::abs(monotone_cdf::normal_core(input)-reference)/reference);
        }
        require(alternative_relative < 1e-9, "extended normal core accuracy failed");
      }
      if (name == "poisson4") for (int k = 0; k <= 40; ++k) {
        pair(monotone_cdf::poisson4_positive_sum, k, pairs);
        pair(monotone_cdf::poisson4_positive_sum, std::nextafter(static_cast<double>(k), -inf), pairs);
      }
    }
    if (!first_record) report << ",\n";
    first_record = false;
    report << "    {\"distribution\": \"" << name << "\", \"table_bytes\": "
           << std::filesystem::file_size(directory/(name+".mcdf"));
    if (mode == "selftest") {
      report << ", \"checked_pairs\": " << pairs
             << ", \"sampled_relative_error_vs_mpfr\": " << max_relative
             << ", \"alternative_kind\": "
             << (name == "normal" ? "\"CORE-MATH composition\"" : name == "poisson4" ? "\"positive-prefix sum\"" : "null")
             << ", \"alternative_sampled_relative_error_vs_mpfr\": ";
      if (name == "gamma2") report << "null";
      else report << alternative_relative;
      std::cout << name << ": " << pairs << " pairs passed; observed relative error "
                << max_relative << '\n' << std::flush;
    } else {
      const double baseline_ns = time_ns(baseline, inputs, 1);
      const double table_ns = time_ns(table, inputs, 100);
      report << ", \"baseline_kind\": "
             << (name == "poisson4" ? "\"correctly-rounded static table\"" : "\"MPFR256\"")
             << ", \"baseline_ns_per_call\": " << baseline_ns << ", \"table_ns_per_call\": " << table_ns;
      std::cout << name << ": baseline " << baseline_ns << " ns, table " << table_ns << " ns";
      if (name != "poisson4") {
        const double naive_ns = time_ns(name == "normal" ? naive_normal : naive_gamma2, inputs, 100);
        report << ", \"unverified_libm_ns_per_call\": " << naive_ns;
        std::cout << ", unverified libm " << naive_ns << " ns";
      }
      if (name == "normal") {
        const double core_ns = time_ns(monotone_cdf::normal_core, inputs, 100);
        report << ", \"core_math_ns_per_call\": " << core_ns;
        std::cout << ", CORE-MATH " << core_ns << " ns";
      }
      if (name == "poisson4") {
        const double sum_ns = time_ns(monotone_cdf::poisson4_positive_sum, inputs, 100);
        report << ", \"positive_sum_ns_per_call\": " << sum_ns;
        std::cout << ", positive sum " << sum_ns << " ns";
      }
      std::cout << '\n' << std::flush;
    }
    report << "}";
  }
  report << "\n  ]\n}\n";
}

void naive_scan() {
  std::mt19937_64 rng(20261005);
  for (const std::string& name : {std::string("normal-libm"), std::string("gamma2-product")}) {
    auto f = name == "normal-libm" ? naive_normal : naive_gamma2;
    std::uniform_real_distribution<double> sample(name == "normal-libm" ? -10.0 : 0.01,
                                                 name == "normal-libm" ? 8.0 : 30.0);
    std::size_t violations = 0;
    double first_x = 0, first_y = 0, first_a = 0, first_b = 0;
    for (int i = 0; i < 1000000; ++i) {
      const double x = sample(rng);
      const double y = std::nextafter(x, std::numeric_limits<double>::infinity());
      const double a = f(x), b = f(y);
      if (a > b) {
        if (violations == 0) { first_x=x; first_y=y; first_a=a; first_b=b; }
        ++violations;
      }
    }
    std::cout << name << ": " << violations << " reversals in 1000000 pairs";
    if (violations) std::cout << std::hexfloat << "; example " << first_x << " " << first_y
                             << " -> " << first_a << " " << first_b << std::defaultfloat;
    std::cout << '\n';
  }
}
}

int main(int argc, char** argv) {
  try {
    monotone_cdf::check_fp_environment();
    std::cout << std::setprecision(17);
    if (argc == 2 && std::string(argv[1]) == "naive-scan") { naive_scan(); return 0; }
    if (argc == 4 && (std::string(argv[1]) == "selftest" || std::string(argv[1]) == "benchmark")) {
      experiments(argv[2], argv[1], argv[3]); return 0;
    }
    if (argc == 4 && std::string(argv[1]) == "eval") {
      const std::string name = argv[2];
      const double x = std::stod(argv[3]);
      if (name == "normal-core") std::cout << monotone_cdf::normal_core(x) << '\n';
      else if (name == "poisson4-sum") std::cout << monotone_cdf::poisson4_positive_sum(x) << '\n';
      else std::cout << CdfTable::load("build/tables/"+name+".mcdf")(x) << '\n';
      return 0;
    }
    throw std::runtime_error("usage: cdf-research naive-scan | selftest|benchmark <tables> <report.json> | eval <method> <x>");
  } catch (const std::exception& e) { std::cerr << "error: " << e.what() << '\n'; return 1; }
}
