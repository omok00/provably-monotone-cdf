// Experiments for canonical-threshold (consistent) rounding.
//
//   cr-tool eval   <spec> <R> <x>
//   cr-tool random <spec> <R> <count> <seed>          accuracy against a reference
//   cr-tool scan   <spec> <R> <x0> <before> <after> <out.bin|-> [naive_cap]
//   cr-tool tscan  <spec> <R> <guess> <before> <after> <out.bin|-> [naive_cap]
//                  window centred on the threshold of the midpoint above A(guess)
//   cr-tool file   <R> <inputs.bin>                   normal only: certified CR comparison
//   cr-tool time   <spec> <R> <count>
//
// <spec> is  normal | gamma:<shape>:<scale> | beta:<a>:<b>  (numbers may be hex floats).
// Every mode prints one JSON object on stdout.  Results are measurements on the
// listed inputs; the guarantees themselves are proved in docs/CONSISTENT_ROUNDING.md.
#include "consistent_rounding.hpp"
#include "cr_oracles.hpp"
#include "normal_total_certificate.hpp"
#include "table.hpp"

#include <mpfr.h>

#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <memory>
#include <random>
#include <string>
#include <vector>

using consistent_rounding::ConsistentRounding;
using consistent_rounding::from_key;
using consistent_rounding::order_key;
using consistent_rounding::Stats;
using cr_oracles::M;

namespace {

// Initial oracle precision (env CR_P0, default 96).
mpfr_prec_t g_p0 = 96;

struct Spec {
  std::string family;
  double p1 = 0, p2 = 0;
};

[[noreturn]] void fail(const char* msg) {
  std::fprintf(stderr, "cr-tool: %s\n", msg);
  std::exit(2);
}

Spec parse_spec(const std::string& s) {
  Spec r;
  const auto c1 = s.find(':');
  r.family = s.substr(0, c1);
  if (r.family == "normal") return r;
  if (c1 == std::string::npos) fail("spec needs parameters");
  const auto c2 = s.find(':', c1 + 1);
  if (c2 == std::string::npos) fail("spec needs two parameters");
  r.p1 = std::strtod(s.substr(c1 + 1, c2 - c1 - 1).c_str(), nullptr);
  r.p2 = std::strtod(s.substr(c2 + 1).c_str(), nullptr);
  if (r.family != "gamma" && r.family != "beta") fail("unknown family");
  return r;
}

// Restricts any oracle to precision <= cap: a coarse but still rigorous oracle.
template <class O>
struct Capped {
  const O& inner;
  mpfr_prec_t cap;
  void enclose(double x, mpfr_prec_t p, mpfr_t lo, mpfr_t hi) const {
    inner.enclose(x, p < cap ? p : cap, lo, hi);
  }
};

std::uint64_t bits(double v) {
  std::uint64_t r;
  std::memcpy(&r, &v, 8);
  return r;
}
double uniform01(std::mt19937_64& g) { return static_cast<double>(g() >> 11) * 0x1p-53; }
double log_uniform(std::mt19937_64& g, int lo_exp, int hi_exp) {
  return std::ldexp(1.0 + uniform01(g), lo_exp + static_cast<int>(g() % static_cast<unsigned>(hi_exp - lo_exp)));
}

double draw(const Spec& s, std::mt19937_64& g) {
  const unsigned k = g() % 4;
  if (s.family == "normal") {
    switch (k) {
      case 0: return -38.5 + 47.0 * uniform01(g);
      case 1: return -8.0 + 16.0 * uniform01(g);
      case 2: return (g() & 1 ? 1 : -1) * log_uniform(g, -60, 3);
      default: return -38.5 + 30.0 * uniform01(g);
    }
  }
  if (s.family == "gamma") {
    const double a = s.p1, top = a + 12.0 * std::sqrt(a) + 40.0;
    switch (k) {
      case 0:
      case 1: return s.p2 * top * uniform01(g);
      case 2: return s.p2 * log_uniform(g, -40, 0);
      default: return s.p2 * (top + 60.0 * uniform01(g));
    }
  }
  switch (k) {  // beta
    case 0:
    case 1: return uniform01(g);
    case 2: return log_uniform(g, -40, -1);
    default: return 1.0 - log_uniform(g, -40, -1);
  }
}

// Reference rounding data from a high-precision enclosure [lo, hi] of F(x).
struct Ref {
  bool cr_known;
  double rn, rd, ru;
};
template <class O>
Ref reference(const O& o, double x, mpfr_prec_t p) {
  M lo(p), hi(p);
  o.enclose(x, p, lo.v, hi.v);
  Ref r;
  r.rn = mpfr_get_d(lo.v, MPFR_RNDN);
  r.cr_known = bits(r.rn) == bits(mpfr_get_d(hi.v, MPFR_RNDN));
  r.rd = mpfr_get_d(lo.v, MPFR_RNDD);
  r.ru = mpfr_get_d(hi.v, MPFR_RNDU);
  return r;
}
// |F(x) - (y1 + y2)/2| / |y2 - y1| * 2^R for adjacent y1 != y2.
template <class O>
double scaled_midpoint_distance(const O& o, double x, double y1, double y2, int R, mpfr_prec_t p) {
  M lo(p), hi(p), c(p + 8), mu(400), h(400);
  o.enclose(x, p, lo.v, hi.v);
  mpfr_add(c.v, lo.v, hi.v, MPFR_RNDN);
  mpfr_div_2ui(c.v, c.v, 1, MPFR_RNDN);
  mpfr_set_d(mu.v, y1, MPFR_RNDN);
  mpfr_add_d(mu.v, mu.v, y2, MPFR_RNDN);
  mpfr_div_2ui(mu.v, mu.v, 1, MPFR_RNDN);
  mpfr_set_d(h.v, y2, MPFR_RNDN);
  mpfr_sub_d(h.v, h.v, y1, MPFR_RNDN);
  mpfr_abs(h.v, h.v, MPFR_RNDN);
  mpfr_sub(c.v, c.v, mu.v, MPFR_RNDN);
  mpfr_abs(c.v, c.v, MPFR_RNDN);
  mpfr_div(c.v, c.v, h.v, MPFR_RNDN);
  mpfr_mul_2si(c.v, c.v, R, MPFR_RNDN);
  return mpfr_get_d(c.v, MPFR_RNDN);
}

void print_stats(const Stats& s) {
  std::printf("\"stats\":{\"calls\":%llu,\"refinements\":%llu,\"ambiguous\":%llu,\"threshold_computed\":%llu,"
              "\"threshold_cache_hits\":%llu,\"predicate_calls\":%llu,\"predicate_refinements\":%llu}",
              s.calls, s.refinements, s.ambiguous, s.threshold_computed, s.threshold_cache_hits, s.predicate_calls,
              s.predicate_refinements);
}

template <class O>
int run_eval(const O& o, int R, double x) {
  ConsistentRounding<O> cr(o, R, g_p0);
  Stats st;
  const double a = cr(x, &st);
  const Ref ref = reference(o, x, 1024);
  std::printf("{\"mode\":\"eval\",\"x\":\"%a\",\"R\":%d,\"value\":\"%a\",\"value_dec\":%.17g,\"reference_rn\":\"%a\","
              "\"reference_known\":%s,",
              x, R, a, a, ref.rn, ref.cr_known ? "true" : "false");
  print_stats(st);
  std::printf("}\n");
  return 0;
}

template <class O>
int run_random(const Spec& spec, const O& o, int R, std::uint64_t count, std::uint64_t seed) {
  ConsistentRounding<O> cr(o, R, g_p0);
  std::mt19937_64 g(seed);
  Stats st;
  std::uint64_t cr_known = 0, agree = 0, disagree = 0, unfaithful = 0, compared_certified = 0;
  double worst_scaled = 0;
  std::string examples;
  double secs = 0;
  for (std::uint64_t i = 0; i < count; ++i) {
    const double x = draw(spec, g);
    const auto t0 = std::chrono::steady_clock::now();
    const double a = cr(x, &st);
    secs += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    const Ref ref = reference(o, x, spec.family == "beta" ? 256 : 1024);
    if (a < ref.rd || a > ref.ru) ++unfaithful;
    double rn = ref.rn;
    bool known = ref.cr_known;
    if (spec.family == "normal") {  // the certified all-input CR implementation
      rn = monotone_cdf::normal_cdf_rn(x);
      known = true;
      ++compared_certified;
    }
    if (!known) continue;
    ++cr_known;
    if (bits(a) == bits(rn)) {
      ++agree;
      continue;
    }
    ++disagree;
    const double d = scaled_midpoint_distance(o, x, a, rn, R, spec.family == "beta" ? 256 : 1024);
    if (d > worst_scaled) worst_scaled = d;
    if (disagree <= 5) {
      char buf[160];
      std::snprintf(buf, sizeof buf, "%s{\"x\":\"%a\",\"value\":\"%a\",\"rn\":\"%a\",\"scaled_distance\":%.4g}",
                    examples.empty() ? "" : ",", x, a, rn, d);
      examples += buf;
    }
  }
  std::printf("{\"mode\":\"random\",\"p0\":%ld,\"family\":\"%s\",\"p1\":%.17g,\"p2\":%.17g,\"R\":%d,\"inputs\":%llu,\"seed\":%llu,"
              "\"rn_known\":%llu,\"rn_from_certified_normal_cdf_rn\":%llu,\"agree_rn\":%llu,\"disagree_rn\":%llu,"
              "\"max_scaled_midpoint_distance_of_disagreements\":%.6g,\"unfaithful\":%llu,"
              "\"mean_us_per_call\":%.3f,\"disagreement_examples\":[%s],",
              static_cast<long>(g_p0), spec.family.c_str(), spec.p1, spec.p2, R, static_cast<unsigned long long>(count),
              static_cast<unsigned long long>(seed), static_cast<unsigned long long>(cr_known),
              static_cast<unsigned long long>(compared_certified), static_cast<unsigned long long>(agree),
              static_cast<unsigned long long>(disagree), worst_scaled, static_cast<unsigned long long>(unfaithful),
              1e6 * secs / static_cast<double>(count), examples.c_str());
  print_stats(st);
  std::printf("}\n");
  return unfaithful || worst_scaled > 1.0 ? 1 : 0;
}

template <class O>
int run_scan(const O& o, int R, double x0, std::int64_t before, std::int64_t after, const char* out_path,
             mpfr_prec_t naive_cap, bool around_threshold) {
  ConsistentRounding<O> cr(o, R, g_p0);
  Stats st;
  const double guess = x0;
  double crossed = -1.0;
  if (around_threshold) {  // centre the window on the threshold of the midpoint above A(guess)
    crossed = cr(guess, &st);
    if (crossed >= 1.0) fail("tscan: A(guess) = 1 has no midpoint above");
    x0 = cr.threshold(crossed, &st);
  }
  const std::int64_t k0 = order_key(x0);
  const std::int64_t n = before + after + 1;
  std::vector<double> xs(static_cast<std::size_t>(n)), ys(xs.size()), naive;
  for (std::int64_t i = 0; i < n; ++i) xs[static_cast<std::size_t>(i)] = from_key(k0 - before + i);
  const auto t0 = std::chrono::steady_clock::now();
  for (std::size_t i = 0; i < xs.size(); ++i) ys[i] = cr(xs[i], &st);
  const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  if (naive_cap) {  // RN of the centre of a capped enclosure: accurate but not canonical
    naive.resize(xs.size());
    for (std::size_t i = 0; i < xs.size(); ++i) {
      M lo(naive_cap), hi(naive_cap), c(naive_cap + 8);
      o.enclose(xs[i], naive_cap, lo.v, hi.v);
      mpfr_add(c.v, lo.v, hi.v, MPFR_RNDN);
      mpfr_div_2ui(c.v, c.v, 1, MPFR_RNDN);
      naive[i] = mpfr_get_d(c.v, MPFR_RNDN);
    }
  }
  auto count_inversions = [](const std::vector<double>& v, std::uint64_t* changes) {
    std::uint64_t inv = 0, ch = 0;
    for (std::size_t i = 1; i < v.size(); ++i) {
      if (v[i] < v[i - 1]) ++inv;
      if (bits(v[i]) != bits(v[i - 1])) ++ch;
    }
    *changes = ch;
    return inv;
  };
  std::uint64_t changes = 0, naive_changes = 0;
  const std::uint64_t inversions = count_inversions(ys, &changes);
  const std::uint64_t naive_inversions = naive_cap ? count_inversions(naive, &naive_changes) : 0;
  if (out_path && std::strcmp(out_path, "-") != 0) {
    std::ofstream f(out_path, std::ios::binary);
    for (std::size_t i = 0; i < xs.size(); ++i) {
      const std::uint64_t r[2] = {bits(xs[i]), bits(ys[i])};
      f.write(reinterpret_cast<const char*>(r), sizeof r);
    }
  }
  if (around_threshold)
    std::printf("{\"mode\":\"tscan\",\"guess\":\"%a\",\"midpoint_above\":\"%a\",\"threshold\":\"%a\",", guess,
                crossed, x0);
  else
    std::printf("{\"mode\":\"scan\",");
  std::printf("\"p0\":%ld,\"R\":%d,\"x0\":\"%a\",\"first\":\"%a\",\"last\":\"%a\",\"inputs\":%lld,"
              "\"inversions\":%llu,\"value_changes\":%llu,\"first_value\":\"%a\",\"last_value\":\"%a\","
              "\"mean_us_per_call\":%.3f,\"naive_cap\":%ld,\"naive_inversions\":%llu,\"naive_value_changes\":%llu,",
              static_cast<long>(g_p0), R, x0, xs.front(), xs.back(), static_cast<long long>(n),
              static_cast<unsigned long long>(inversions),
              static_cast<unsigned long long>(changes), ys.front(), ys.back(), 1e6 * secs / static_cast<double>(n),
              static_cast<long>(naive_cap), static_cast<unsigned long long>(naive_inversions),
              static_cast<unsigned long long>(naive_changes));
  print_stats(st);
  std::printf("}\n");
  return inversions ? 1 : 0;
}

int run_file(int R, const char* path) {
  std::ifstream f(path, std::ios::binary);
  if (!f) fail("cannot open inputs file");
  std::vector<double> xs;
  unsigned char rec[9];
  while (f.read(reinterpret_cast<char*>(rec), 9)) {
    std::uint64_t b;
    std::memcpy(&b, rec + 1, 8);
    double x;
    std::memcpy(&x, &b, 8);
    xs.push_back(x);
  }
  cr_oracles::NormalEnclosure o;
  ConsistentRounding<cr_oracles::NormalEnclosure> cr(o, R, g_p0);
  Stats st;
  std::uint64_t agree = 0, disagree = 0, unfaithful = 0;
  double worst = 0, nearest_agreeing_ambiguous = 0;
  std::string examples;
  for (double x : xs) {
    const double a = cr(x, &st);
    const double rn = monotone_cdf::normal_cdf_rn(x);
    const Ref ref = reference(o, x, 1024);
    if (a < ref.rd || a > ref.ru) ++unfaithful;
    if (bits(a) == bits(rn)) {
      ++agree;
      continue;
    }
    ++disagree;
    const double d = scaled_midpoint_distance(o, x, a, rn, R, 1024);
    if (d > worst) worst = d;
    if (disagree <= 8) {
      char buf[160];
      std::snprintf(buf, sizeof buf, "%s{\"x\":\"%a\",\"value\":\"%a\",\"rn\":\"%a\",\"scaled_distance\":%.4g}",
                    examples.empty() ? "" : ",", x, a, rn, d);
      examples += buf;
    }
  }
  (void)nearest_agreeing_ambiguous;
  std::printf("{\"mode\":\"file\",\"p0\":%ld,\"R\":%d,\"inputs\":%zu,\"agree_certified_rn\":%llu,\"disagree\":%llu,"
              "\"max_scaled_midpoint_distance_of_disagreements\":%.6g,\"unfaithful\":%llu,\"disagreement_examples\":[%s],",
              static_cast<long>(g_p0), R, xs.size(), static_cast<unsigned long long>(agree), static_cast<unsigned long long>(disagree), worst,
              static_cast<unsigned long long>(unfaithful), examples.c_str());
  print_stats(st);
  std::printf("}\n");
  return unfaithful || worst > 1.0 ? 1 : 0;
}

template <class O>
int run_time(const Spec& spec, const O& o, int R, std::uint64_t count) {
  ConsistentRounding<O> cr(o, R, g_p0);
  std::mt19937_64 g(12345);
  std::vector<double> xs(count);
  for (double& x : xs) x = draw(spec, g);
  Stats st;
  volatile double sink = 0;
  const auto t0 = std::chrono::steady_clock::now();
  for (double x : xs) sink = sink + cr(x, &st);
  const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  double ref_secs = 0;
  if (spec.family == "normal") {
    const auto t1 = std::chrono::steady_clock::now();
    for (double x : xs) sink = sink + monotone_cdf::normal_cdf_rn(x);
    ref_secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count();
  }
  std::printf("{\"mode\":\"time\",\"family\":\"%s\",\"p1\":%.17g,\"p2\":%.17g,\"R\":%d,\"inputs\":%llu,"
              "\"consistent_us_per_call\":%.3f,\"normal_cdf_rn_us_per_call\":%.3f,",
              spec.family.c_str(), spec.p1, spec.p2, R, static_cast<unsigned long long>(count),
              1e6 * secs / static_cast<double>(count), 1e6 * ref_secs / static_cast<double>(count));
  print_stats(st);
  std::printf("}\n");
  return 0;
}

template <class Fn>
int with_oracle(const Spec& s, Fn&& fn) {
  if (s.family == "normal") {
    cr_oracles::NormalEnclosure o;
    return fn(o);
  }
  if (s.family == "gamma") {
    cr_oracles::GammaEnclosure o(s.p1, s.p2);
    return fn(o);
  }
  cr_oracles::BetaEnclosure o(s.p1, s.p2);
  return fn(o);
}

}  // namespace

int main(int argc, char** argv) {
  monotone_cdf::check_fp_environment();
  if (const char* e = std::getenv("CR_P0")) g_p0 = std::atol(e);
  const std::string mode = argc > 1 ? argv[1] : "";
  try {
    if (mode == "file" && argc == 4) return run_file(std::atoi(argv[2]), argv[3]);
    if (argc < 4) fail("usage: cr-tool eval|random|scan|file|time ...");
    const Spec spec = parse_spec(argv[2]);
    const int R = std::atoi(argv[3]);
    if (mode == "eval" && argc == 5) {
      const double x = std::strtod(argv[4], nullptr);
      return with_oracle(spec, [&](const auto& o) { return run_eval(o, R, x); });
    }
    if (mode == "random" && argc == 6) {
      const auto count = std::strtoull(argv[4], nullptr, 10), seed = std::strtoull(argv[5], nullptr, 10);
      return with_oracle(spec, [&](const auto& o) { return run_random(spec, o, R, count, seed); });
    }
    if ((mode == "scan" || mode == "tscan") && (argc == 8 || argc == 9)) {
      const double x0 = std::strtod(argv[4], nullptr);
      const auto before = std::strtoll(argv[5], nullptr, 10), after = std::strtoll(argv[6], nullptr, 10);
      const mpfr_prec_t cap = argc == 9 ? std::atol(argv[8]) : 0;
      return with_oracle(spec, [&](const auto& o) { return run_scan(o, R, x0, before, after, argv[7], cap, mode == "tscan"); });
    }
    if (mode == "time" && argc == 5) {
      const auto count = std::strtoull(argv[4], nullptr, 10);
      return with_oracle(spec, [&](const auto& o) { return run_time(spec, o, R, count); });
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "cr-tool: %s\n", e.what());
    return 3;
  }
  fail("usage: cr-tool eval|random|scan|file|time ...");
}
