// Stress harness for the generated compositional CDFs.
//
// The monotonicity guarantee of a certified entry is the checker's derivation;
// this program is a diagnostic that (a) replays the checker's concrete
// evaluations bit-for-bit in the compiled code, (b) looks for order reversals
// on adjacent and random input pairs, and (c) measures call time.  For entries
// the checker rejected, (b) is a search for genuine counterexamples.
#include "monocdf_generated.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <mutex>
#include <random>
#include <string>
#include <thread>
#include <vector>

namespace {
using monocdf::Entry;
const double kInf = std::numeric_limits<double>::infinity();

std::uint64_t bits(double v) {
  std::uint64_t r;
  std::memcpy(&r, &v, 8);
  return r;
}
std::int64_t ordinal(double v) {
  const std::uint64_t raw = bits(v);
  const std::int64_t mag = static_cast<std::int64_t>(raw & ~(1ULL << 63));
  return (raw >> 63) ? -mag : mag;
}
struct Example {
  double x, y, fx, fy;
};
struct Result {
  std::uint64_t adjacent = 0, ordered = 0, reversals = 0, nans = 0, out_of_range = 0;
  std::uint64_t probe_mismatches = 0;
  std::int64_t worst_drop = 0;  // in representable steps of the output
  std::vector<Example> examples;
  double ns_per_call = 0;
};

void compare(const Entry& e, double x, double y, Result& r, bool adjacent) {
  const double a = e.f(x), b = e.f(y);
  adjacent ? ++r.adjacent : ++r.ordered;
  if (a != a || b != b) {
    ++r.nans;
    if (r.examples.size() < 3) r.examples.push_back({x, y, a, b});
    return;
  }
  if (a < 0 || a > 1 || b < 0 || b > 1) ++r.out_of_range;
  if (b < a) {
    ++r.reversals;
    const std::int64_t drop = ordinal(a) - ordinal(b);
    if (drop > r.worst_drop) {
      r.worst_drop = drop;
      r.examples.insert(r.examples.begin(), {x, y, a, b});
      if (r.examples.size() > 3) r.examples.pop_back();
    } else if (r.examples.size() < 3) {
      r.examples.push_back({x, y, a, b});
    }
  }
}
void walk(const Entry& e, double start, int steps, Result& r) {
  double x = start;
  for (int i = 0; i < steps && x < kInf; ++i) {
    const double y = std::nextafter(x, kInf);
    compare(e, x, y, r, true);
    x = y;
  }
  x = start;
  for (int i = 0; i < steps && x > -kInf; ++i) {
    const double y = std::nextafter(x, -kInf);
    compare(e, y, x, r, true);
    x = y;
  }
}
Result run(const Entry& e, std::uint64_t scale) {
  Result r;
  std::uint64_t seed = 1469598103934665603ULL;
  for (const char* p = e.name; *p; ++p) seed = (seed ^ static_cast<unsigned char>(*p)) * 1099511628211ULL;
  std::mt19937_64 gen(seed);
  const double lo = e.bulk_lo, hi = e.bulk_hi, width = hi - lo;
  auto bulk = [&] { return lo + width * (static_cast<double>(gen() >> 11) * 0x1p-53); };

  for (int i = 0; i < e.nprobes; ++i) {
    const double got = e.f(e.probes[i].x);
    if (bits(got) != bits(e.probes[i].expected) && !(got == 0 && e.probes[i].expected == 0))
      ++r.probe_mismatches;
  }
  // (A) every representable magnitude: random bit patterns.
  for (std::uint64_t i = 0; i < 2000000 * scale; ++i) {
    double x;
    const std::uint64_t raw = gen();
    std::memcpy(&x, &raw, 8);
    if (x != x || std::fabs(x) == kInf) continue;
    compare(e, x, std::nextafter(x, kInf), r, true);
  }
  // (B) adjacent pairs across the range where the CDF actually moves.
  for (std::uint64_t i = 0; i < 12000000 * scale; ++i) {
    const double x = bulk();
    compare(e, x, std::nextafter(x, kInf), r, true);
  }
  // (C) long runs of consecutive doubles: random starts, cuts and specials.
  for (std::uint64_t i = 0; i < 300 * scale; ++i) walk(e, bulk(), 2048, r);
  std::vector<double> specials = {0.0, 1.0, -1.0, 0x1p-1022, -0x1p-1022, 0x1p-1074, lo, hi,
                                  std::numeric_limits<double>::max(),
                                  -std::numeric_limits<double>::max(), 0.5, 2.0, -700.0, 709.0, -745.0};
  for (int i = 0; i < e.ncuts; ++i) specials.push_back(e.cuts[i]);
  for (double s : specials) walk(e, s, 8192, r);
  compare(e, -kInf, -std::numeric_limits<double>::max(), r, true);
  compare(e, std::numeric_limits<double>::max(), kInf, r, true);
  // (D) random ordered pairs.
  for (std::uint64_t i = 0; i < 2000000 * scale; ++i) {
    double x = bulk(), y = bulk();
    if (y < x) std::swap(x, y);
    compare(e, x, y, r, false);
  }
  // (E) lattice points, for discrete distributions.
  if (e.discrete)
    for (double k = std::floor(lo); k < std::min(hi, lo + 4e6); k += 1.0) compare(e, k, k + 1.0, r, true);
  // Timing on bulk inputs.
  std::vector<double> xs(4096);
  for (double& x : xs) x = bulk();
  volatile double sink = 0;
  std::uint64_t calls = 0;
  const auto t0 = std::chrono::steady_clock::now();
  double elapsed = 0;
  do {
    double s = 0;
    for (double x : xs) s += e.f(x);
    sink = sink + s;
    calls += xs.size();
    elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  } while (elapsed < 0.05);
  r.ns_per_call = 1e9 * elapsed / static_cast<double>(calls);
  return r;
}
}  // namespace

int main(int argc, char** argv) {
  const std::uint64_t scale = argc > 1 ? std::strtoull(argv[1], nullptr, 10) : 1;
  const std::uint64_t rejected_scale = argc > 2 ? std::strtoull(argv[2], nullptr, 10) : 8 * scale;
  const int n = static_cast<int>(sizeof(monocdf::entries) / sizeof(monocdf::entries[0]));
  std::vector<Result> results(n);
  std::atomic<int> next{0};
  std::vector<std::thread> pool;
  const unsigned workers = std::max(1u, std::min(10u, std::thread::hardware_concurrency()));
  for (unsigned w = 0; w < workers; ++w)
    pool.emplace_back([&] {
      for (int i; (i = next++) < n;)
        results[i] = run(monocdf::entries[i], monocdf::entries[i].certified ? scale : rejected_scale);
    });
  for (auto& t : pool) t.join();
  bool certified_clean = true;
  for (int i = 0; i < n; ++i) {
    const Entry& e = monocdf::entries[i];
    const Result& r = results[i];
    if (e.certified && (r.reversals || r.nans || r.probe_mismatches || r.out_of_range)) certified_clean = false;
    std::printf("{\"name\":\"%s\",\"function\":\"%s\",\"certified\":%s,\"adjacent_pairs\":%llu,"
                "\"ordered_pairs\":%llu,\"reversals\":%llu,\"nan_outputs\":%llu,\"outside_unit_interval\":%llu,"
                "\"probe_mismatches\":%llu,\"probes\":%d,\"worst_drop_steps\":%lld,\"ns_per_call\":%.2f,"
                "\"examples\":[",
                e.name, e.function, e.certified ? "true" : "false",
                static_cast<unsigned long long>(r.adjacent), static_cast<unsigned long long>(r.ordered),
                static_cast<unsigned long long>(r.reversals), static_cast<unsigned long long>(r.nans),
                static_cast<unsigned long long>(r.out_of_range),
                static_cast<unsigned long long>(r.probe_mismatches), e.nprobes,
                static_cast<long long>(r.worst_drop), r.ns_per_call);
    for (std::size_t k = 0; k < r.examples.size(); ++k) {
      const Example& x = r.examples[k];
      std::printf("%s{\"x\":\"%a\",\"y\":\"%a\",\"fx\":\"%a\",\"fy\":\"%a\"}", k ? "," : "", x.x, x.y, x.fx, x.fy);
    }
    std::printf("]}\n");
  }
  std::printf("{\"certified_entries_clean\":%s}\n", certified_clean ? "true" : "false");
  return certified_clean ? 0 : 1;
}
