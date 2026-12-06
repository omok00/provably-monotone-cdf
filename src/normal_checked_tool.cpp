#include "normal_checked.hpp"
#include "sqrt2_rounding.hpp"
#include "table.hpp"
#include <mpfr.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

extern "C" double cr_erfc(double);
namespace {
using monotone_cdf::NormalRoundOptions;
using monotone_cdf::NormalRoundPath;
using monotone_cdf::normal_round_checked;
using monotone_cdf::divide_sqrt2_exact;
constexpr std::uint64_t sign_bit = UINT64_C(0x8000000000000000);
struct Mp {
  mpfr_t v;
  explicit Mp(mpfr_prec_t p) { mpfr_init2(v, p); }
  ~Mp() { mpfr_clear(v); }
};
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
std::uint64_t bits(double x) { std::uint64_t v; std::memcpy(&v, &x, sizeof v); return v; }
double from_bits(std::uint64_t v) { double x; std::memcpy(&x, &v, sizeof x); return x; }
std::uint64_t ordered(double x) { const auto v = bits(x); return v & sign_bit ? ~v : v | sign_bit; }
double from_ordered(std::uint64_t v) { return from_bits(v & sign_bit ? v & ~sign_bit : ~v); }
std::string hex(double x) { std::ostringstream out; out << std::hexfloat << x; return out.str(); }

// Independent normal oracle: directed sqrt/division, then centered erf rather
// than reciprocal-sqrt multiplication and erfc. 2048 bits survive tail subtraction.
class Reference {
 public:
  Reference() : two(2048), rl(2048), ru(2048), input(2048), zl(2048), zu(2048),
                lower(2048), upper(2048), drl(256), dru(256), dlo(256), dhi(256) {
    mpfr_set_ui(two.v, 2, MPFR_RNDN);
    mpfr_sqrt(rl.v, two.v, MPFR_RNDD);
    mpfr_sqrt(ru.v, two.v, MPFR_RNDU);
    mpfr_rec_sqrt(drl.v, two.v, MPFR_RNDD);
    mpfr_rec_sqrt(dru.v, two.v, MPFR_RNDU);
  }
  double division(double x) {
    mpfr_set_d(input.v, x, MPFR_RNDN);
    mpfr_mul(dlo.v, input.v, x >= 0 ? drl.v : dru.v, MPFR_RNDD);
    mpfr_mul(dhi.v, input.v, x >= 0 ? dru.v : drl.v, MPFR_RNDU);
    const double a = mpfr_get_d(dlo.v, MPFR_RNDN), b = mpfr_get_d(dhi.v, MPFR_RNDN);
    require(a == b, "division reference failed to decide rounding");
    return a;
  }
  void normal_bounds(double x) {
    mpfr_set_d(input.v, x, MPFR_RNDN);
    mpfr_div(zl.v, input.v, x >= 0 ? ru.v : rl.v, MPFR_RNDD);
    mpfr_div(zu.v, input.v, x >= 0 ? rl.v : ru.v, MPFR_RNDU);
    mpfr_erf(lower.v, zl.v, MPFR_RNDD);
    mpfr_erf(upper.v, zu.v, MPFR_RNDU);
    mpfr_add_ui(lower.v, lower.v, 1, MPFR_RNDD);
    mpfr_add_ui(upper.v, upper.v, 1, MPFR_RNDU);
    mpfr_div_2ui(lower.v, lower.v, 1, MPFR_RNDD);
    mpfr_div_2ui(upper.v, upper.v, 1, MPFR_RNDU);
  }
  double normal(double x) {
    if (x <= -40) return 0;
    if (x >= 9) return 1;
    normal_bounds(x);
    const double a = mpfr_get_d(lower.v, MPFR_RNDN), b = mpfr_get_d(upper.v, MPFR_RNDN);
    require(a == b, "2048-bit independent reference failed to decide rounding");
    return a;
  }
  // Locate two adjacent x values surrounding one exact output midpoint.
  std::pair<double,double> midpoint_inputs(double y) {
    Mp midpoint(2048), next(2048);
    mpfr_set_d(midpoint.v, y, MPFR_RNDN);
    mpfr_set_d(next.v, std::nextafter(y, 1.0), MPFR_RNDN);
    require(mpfr_add(midpoint.v, midpoint.v, next.v, MPFR_RNDN) == 0, "midpoint sum not exact");
    mpfr_div_2ui(midpoint.v, midpoint.v, 1, MPFR_RNDN);
    auto lo = ordered(-40.0), hi = ordered(9.0);
    while (hi-lo > 1) {
      const auto middle = lo + (hi-lo)/2;
      normal_bounds(from_ordered(middle));
      if (mpfr_cmp(upper.v, midpoint.v) < 0) lo = middle;
      else if (mpfr_cmp(lower.v, midpoint.v) > 0) hi = middle;
      else throw std::runtime_error("reference cannot separate CDF from selected midpoint");
    }
    return {from_ordered(lo), from_ordered(hi)};
  }
  Mp two, rl, ru, input, zl, zu, lower, upper, drl, dru, dlo, dhi;
};

double argument_only(double x) {
  if (x <= -40) return 0;
  if (x >= 9) return 1;
  return 0.5*cr_erfc(-divide_sqrt2_exact(x).rounded);
}

struct Counts {
  std::size_t division = 0, naive_div_wrong = 0, naive_mul_wrong = 0;
  unsigned max_corrections = 0;
  std::size_t division_searches = 0, normal = 0, adjacent_pairs = 0;
  std::size_t special = 0, core = 0, mpfr = 0, argument_only_wrong = 0;
  unsigned max_precision = 0, max_attempts = 0;
  double example_x = 0, example_argument = 0, example_result = 0, example_reference = 0;
  bool has_example = false;
  double escalation_x = 0;
  bool has_escalation = false;
};

void selftest(const std::string& report_path) {
  monotone_cdf::certify_normal_round_shortcuts();
  Reference reference;
  Counts counts;
  std::mt19937_64 rng(20261014);
  auto test_division = [&](double x) {
    if (!std::isfinite(x) || x == 0) return;
    const auto got = divide_sqrt2_exact(x);
    const double expected = reference.division(x);
    require(bits(got.rounded) == bits(expected), "integer quotient disagrees with directed MPFR reference");
    require(got.lower <= got.rounded && got.rounded <= got.upper
            && std::nextafter(got.lower, std::numeric_limits<double>::infinity()) == got.upper,
            "invalid quotient enclosure");
    // Check exact quotient enclosure using the independent MPFR interval.
    require(mpfr_cmp_d(reference.dlo.v, got.lower) >= 0
            && mpfr_cmp_d(reference.dhi.v, got.upper) <= 0, "quotient enclosure failed");
    ++counts.division;
    counts.max_corrections = std::max(counts.max_corrections, got.corrections);
    counts.division_searches += got.used_binary_search;
    counts.naive_div_wrong += bits(x / 0x1.6a09e667f3bcdp+0) != bits(expected);
    counts.naive_mul_wrong += bits(x * 0x1.6a09e667f3bcdp-1) != bits(expected);
  };
  for (int i = 0; i < 100000; ++i) test_division(from_bits(rng()));
  for (std::uint64_t e = 1; e <= 2046; ++e)
    for (std::uint64_t m : {UINT64_C(0), UINT64_C(1), UINT64_C(0x8000000000000), UINT64_C(0xfffffffffffff)}) {
      test_division(from_bits((e << 52) | m));
      test_division(from_bits(sign_bit | (e << 52) | m));
    }
  for (std::uint64_t m = 1; m <= 10000; ++m) {
    test_division(from_bits(m));
    test_division(from_bits(sign_bit | m));
  }
  for (double x : {0.0, -0.0, std::numeric_limits<double>::infinity(),
                    -std::numeric_limits<double>::infinity()})
    require(bits(divide_sqrt2_exact(x).rounded) == bits(x), "division special value changed");
  require(std::isnan(divide_sqrt2_exact(std::numeric_limits<double>::quiet_NaN()).rounded), "division NaN contract failed");
  std::cout << "Exact sqrt(2) quotient: " << counts.division << " checks passed\n" << std::flush;

  auto test_normal = [&](double x) {
    const auto got = normal_round_checked(x);
    const double expected = reference.normal(x);
    if (bits(got.value) != bits(expected)) {
      std::cerr << "x=" << hex(x) << " got=" << hex(got.value) << " expected=" << hex(expected) << '\n';
      throw std::runtime_error("normal result disagrees with independently rounded erf interval");
    }
    ++counts.normal;
    if (got.path == NormalRoundPath::special) ++counts.special;
    else if (got.path == NormalRoundPath::core_bracket) ++counts.core;
    else ++counts.mpfr;
    counts.max_precision = std::max(counts.max_precision, got.precision);
    counts.max_attempts = std::max(counts.max_attempts, got.interval_attempts);
    if (got.interval_attempts > 1 && !counts.has_escalation) {
      counts.escalation_x = x; counts.has_escalation = true;
    }
    const double naive = argument_only(x);
    if (bits(naive) != bits(expected)) {
      ++counts.argument_only_wrong;
      if (!counts.has_example) {
        counts.has_example = true; counts.example_x = x;
        counts.example_argument = divide_sqrt2_exact(x).rounded;
        counts.example_result = naive; counts.example_reference = expected;
      }
    }
    const double next = std::nextafter(x, std::numeric_limits<double>::infinity());
    require(got.value <= normal_round_checked(next).value, "certified normal adjacent order reversed");
    ++counts.adjacent_pairs;
  };
  std::uniform_real_distribution<double> wide(-40, 9), central(-10, 8);
  for (int i = 0; i < 3000; ++i) {
    test_normal(wide(rng));
    test_normal(central(rng));
    if (i % 500 == 499) std::cout << "normal checks: " << counts.normal << '\n' << std::flush;
  }
  for (int i = 0; i < 1000; ++i) {
    const double x = from_bits(rng());
    if (std::isfinite(x)) test_normal(x);
  }
  const double inf = std::numeric_limits<double>::infinity();
  for (double edge : {-40.0, -38.5, -37.5, -10.0, -1.0, -0x1p-55, -0.0, 0.0, 0x1p-55, 1.0, 8.0, 9.0}) {
    double low = edge, high = edge;
    for (int i = 0; i < 8; ++i) {
      test_normal(low); test_normal(high);
      low = std::nextafter(low, -inf); high = std::nextafter(high, inf);
    }
  }
  std::vector<double> midpoint_values = {0.125, 0.25, 0.5, 0.75, 0.875,
    std::nextafter(1.0, 0.0), std::numeric_limits<double>::min(),
    std::numeric_limits<double>::denorm_min()};
  for (int i = 0; i < 24; ++i) midpoint_values.push_back(std::uniform_real_distribution<double>(0.01,0.99)(rng));
  for (double y : midpoint_values) {
    const auto pair = reference.midpoint_inputs(y);
    test_normal(pair.first); test_normal(pair.second);
  }
  std::cout << "Output-midpoint probes: " << midpoint_values.size() << " adjacent pairs passed\n" << std::flush;
  require(normal_round_checked(-inf).value == 0 && normal_round_checked(inf).value == 1
          && normal_round_checked(-0.).value == 0.5 && normal_round_checked(0.).value == 0.5
          && std::isnan(normal_round_checked(std::numeric_limits<double>::quiet_NaN()).value),
          "normal special value contract failed");
  bool rejected = false;
  try { (void) normal_round_checked(-10.0, {false,53,53}); }
  catch (const std::runtime_error& e) {
    rejected = std::string(e.what()).find("rounding unresolved") != std::string::npos;
  }
  require(rejected, "insufficient precision did not fail closed as expected");
  require(counts.argument_only_wrong > 0, "failed to find argument-only composition counterexample");
  require(bits(reference.division(counts.example_x)) == bits(counts.example_argument),
          "counterexample argument was not correctly rounded");
  Mp argument(2048), erfc_lower(2048), erfc_upper(2048);
  mpfr_set_d(argument.v, -counts.example_argument, MPFR_RNDN);
  mpfr_erfc(erfc_lower.v, argument.v, MPFR_RNDD);
  mpfr_erfc(erfc_upper.v, argument.v, MPFR_RNDU);
  require(mpfr_get_d(erfc_lower.v, MPFR_RNDN) == 2*counts.example_result
          && mpfr_get_d(erfc_upper.v, MPFR_RNDN) == 2*counts.example_result,
          "counterexample erfc was not correctly rounded at its binary64 argument");
  const auto ulp_distance = bits(counts.example_result) > bits(counts.example_reference)
      ? bits(counts.example_result)-bits(counts.example_reference)
      : bits(counts.example_reference)-bits(counts.example_result);

  std::ofstream out(report_path);
  require(static_cast<bool>(out), "could not create selftest report");
  out << std::setprecision(17)
      << "{\n  \"mpfr_version\": \"" << mpfr_get_version() << "\",\n"
      << "  \"seed\": 20261014,\n  \"division_checks\": " << counts.division
      << ",\n  \"naive_sqrt_constant_division_wrong\": " << counts.naive_div_wrong
      << ",\n  \"naive_inverse_constant_multiplication_wrong\": " << counts.naive_mul_wrong
      << ",\n  \"exact_division_max_corrections\": " << counts.max_corrections
      << ",\n  \"exact_division_binary_searches\": " << counts.division_searches
      << ",\n  \"normal_checks\": " << counts.normal
      << ",\n  \"normal_adjacent_pairs\": " << counts.adjacent_pairs
      << ",\n  \"normal_reference\": \"2048-bit directed sqrt/div/centered-erf interval\""
      << ",\n  \"special_path\": " << counts.special << ",\n  \"core_bracket_path\": " << counts.core
      << ",\n  \"mpfr_interval_path\": " << counts.mpfr
      << ",\n  \"observed_max_mpfr_precision\": " << counts.max_precision
      << ",\n  \"observed_max_interval_attempts\": " << counts.max_attempts
      << ",\n  \"precision_escalation_example_x\": \"" << hex(counts.escalation_x) << "\""
      << ",\n  \"output_midpoint_probe_pairs\": " << midpoint_values.size()
      << ",\n  \"exact_argument_only_normal_wrong\": " << counts.argument_only_wrong
      << ",\n  \"insufficient_precision_rejected\": true"
      << ",\n  \"normal_all_input_totality_proved\": false"
      << ",\n  \"counterexample\": {\"x\": \"" << hex(counts.example_x)
      << "\", \"correctly_rounded_x_over_sqrt2\": \"" << hex(counts.example_argument)
      << "\", \"argument_only_output\": \"" << hex(counts.example_result)
      << "\", \"correct_normal_output\": \"" << hex(counts.example_reference)
      << "\", \"erfc_at_rounded_argument_verified_correct\": true, \"output_ulp_distance\": "
      << ulp_distance << "}\n}\n";
  std::cout << "Normal returned results: " << counts.normal << " certified/reference matches; CORE bracket "
            << counts.core << ", MPFR " << counts.mpfr << ", observed maximum precision " << counts.max_precision << '\n'
            << "Correct argument alone still fails: " << counts.argument_only_wrong << " cases; first x="
            << hex(counts.example_x) << '\n' << std::flush;
}

volatile double sink = 0;
template<class F> double time_ns(F&& f, const std::vector<double>& inputs) {
  double sum = 0;
  for (double x : inputs) sum += f(x);
  const auto start = std::chrono::steady_clock::now();
  for (int round = 0; round < 3; ++round) for (double x : inputs) sum += f(x);
  const auto end = std::chrono::steady_clock::now();
  sink = sum;
  return std::chrono::duration<double,std::nano>(end-start).count()/(3*inputs.size());
}
void benchmark(const std::string& path) {
  std::mt19937_64 rng(20261014);
  std::uniform_real_distribution<double> sample(-10,8);
  std::vector<double> inputs(2000);
  for (double& x : inputs) x = sample(rng);
  const double division = time_ns([](double x){ return divide_sqrt2_exact(x).rounded; },inputs);
  const double argument = time_ns(argument_only,inputs);
  const double hybrid = time_ns([](double x){ return normal_round_checked(x).value; },inputs);
  const double mpfr = time_ns([](double x){ return normal_round_checked(x,{false,96,4096}).value; },inputs);
  std::size_t accepted = 0;
  for (double x : inputs) accepted += normal_round_checked(x).path != NormalRoundPath::mpfr_interval;
  std::ofstream out(path);
  require(static_cast<bool>(out), "could not create benchmark report");
  out << std::setprecision(17) << "{\n  \"seed\": 20261014,\n  \"inputs\": 2000,\n"
      << "  \"input_domain\": \"uniform [-10,8)\",\n  \"rounds\": 3,\n"
      << "  \"exact_sqrt2_division_ns\": " << division
      << ",\n  \"uncertified_exact_argument_composition_ns\": " << argument
      << ",\n  \"checked_hybrid_ns\": " << hybrid
      << ",\n  \"checked_mpfr_only_ns\": " << mpfr
      << ",\n  \"core_or_shortcut_accepted_inputs\": " << accepted << "\n}\n";
  std::cout << "Exact sqrt2 division " << division << " ns; hybrid " << hybrid
            << " ns; MPFR-only checked " << mpfr << " ns; CORE/shortcut accepted " << accepted << "/2000\n";
}
}

int main(int argc, char** argv) {
  try {
    monotone_cdf::check_fp_environment();
    if (argc == 2 && std::string(argv[1]) == "certify") {
      monotone_cdf::certify_normal_round_shortcuts();
      std::cout << "CERTIFIED: Q(9)<2^-54, Q(40)<2^-1075, density<1/2; central |x|<=2^-55 -> 0.5\n";
      return 0;
    }
    if (argc == 3 && std::string(argv[1]) == "selftest") { selftest(argv[2]); return 0; }
    if (argc == 3 && std::string(argv[1]) == "benchmark") { benchmark(argv[2]); return 0; }
    if (argc >= 3 && (std::string(argv[1]) == "eval" || std::string(argv[1]) == "divide")) {
      char* end = nullptr;
      const double x = std::strtod(argv[2], &end);
      require(end != argv[2] && *end == '\0', "invalid binary64 input");
      std::cout << std::setprecision(17);
      if (std::string(argv[1]) == "divide") {
        const auto r = divide_sqrt2_exact(x);
        std::cout << r.rounded << " (" << hex(r.rounded) << "), enclosure=[" << hex(r.lower)
                  << ',' << hex(r.upper) << "], corrections=" << r.corrections << '\n';
      } else {
        NormalRoundOptions options;
        for (int i = 3; i < argc; ++i) {
          const std::string option = argv[i];
          if (option == "--no-core") options.use_core = false;
          else if (option == "--precision" || option == "--max-precision") {
            require(i+1 < argc, "missing precision argument");
            const unsigned n = static_cast<unsigned>(std::stoul(argv[++i]));
            if (option == "--precision") options.initial_precision = n;
            else options.maximum_precision = n;
          } else throw std::runtime_error("unknown option");
        }
        const auto r = normal_round_checked(x,options);
        std::cout << r.value << " (" << hex(r.value) << "), path="
                  << monotone_cdf::normal_round_path_name(r.path) << ", precision=" << r.precision
                  << ", attempts=" << r.interval_attempts << '\n';
      }
      return 0;
    }
    throw std::runtime_error("usage: normal-checked certify | selftest|benchmark <report.json> | divide <x> | eval <x> [--no-core] [--precision n] [--max-precision n]");
  } catch (const std::exception& e) { std::cerr << "error: " << e.what() << '\n'; return 1; }
}
