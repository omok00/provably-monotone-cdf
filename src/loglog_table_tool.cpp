// Generator and verifier of certified log-log monotone gamma CDF tables.
//
//   loglog-table-tool gamma <shape> <scale> <table.bin> [samples]
//
// Prints one JSON object.  Exit code 0 only if every certificate passed and
// the diagnostics found nothing.
//
// Accuracy certificate (relative error <= 1e-9 wherever F(x) >= 2^-1000).
// Write L = log x, phi(L) = log F(e^L), L_hat = cr_log(x) (|L_hat - L| <= u|L|),
// and p for the stored-node chord evaluated in binary64.  On a piece
// [L_a, L_b] (L_hat lies in it because cr_log is monotone):
//   |r - phi(L)| <= E_eval + E_node + E_chord + E_input, where
//   E_chord <= (L_b - L_a)(phi'(L_a) - phi'(L_b)) / 4      (phi concave),
//   phi'(L) = a / S(e^L/s)                                  (gamma_oracle.hpp),
//   E_input <= sup phi' * u * max|L| * (1+2u), sup over [L_a - delta, L_b],
//   E_node  = largest distance of a stored lambda to the enclosure of phi,
//   E_eval  <= difference*((1+u)^4/(1-u) - 1) + u*max|lambda|*(1+u) + 4*eta*(1+difference)
//             (offset, width, t, difference, increment, sum: six roundings; the
//              clamp is a projection onto an interval containing the exact chord).
// The result cr_exp(r) then satisfies |F_hat/F - 1| <= (1+u) e^E - 1.
// The chord bound for a concave function: phi - chord <= min((s_a - m)(L - L_a),
// (m - s_b)(L_b - L)) <= (L_b - L_a)(s_a - s_b)/4, with s = phi' and m the chord slope,
// and phi >= chord.
#include "gamma_oracle.hpp"
#include "loglog_table.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <random>
#include <string>
#include <vector>

using gamma_oracle::GammaOracle;
using gamma_oracle::Mp;
using gamma_oracle::require;
using monotone_cdf::LogLogNode;
using monotone_cdf::LogLogTable;

namespace {
double up(const Mp& m) { return mpfr_get_d(m.v, MPFR_RNDU); }

struct Node {
  LogLogNode n;
  Mp phi_lo, phi_hi, error;  // enclosure of phi(L) and |lambda - phi| bound
};
Node make_node(const GammaOracle& oracle, double x, const double* stored_log_value = nullptr) {
  Node node;
  node.n.x = x;
  node.n.log_x = cr_log(x);
  oracle.log_cdf_at_log(node.n.log_x, node.phi_lo, node.phi_hi);
  if (stored_log_value) {
    node.n.log_value = *stored_log_value;
  } else {
    Mp mid;
    mpfr_add(mid.v, node.phi_lo.v, node.phi_hi.v, MPFR_RNDN);
    mpfr_div_2ui(mid.v, mid.v, 1, MPFR_RNDN);
    node.n.log_value = std::min(0.0, mpfr_get_d(mid.v, MPFR_RNDN));
  }
  Mp v, other;
  mpfr_set_d(v.v, node.n.log_value, MPFR_RNDN);
  mpfr_sub(node.error.v, v.v, node.phi_lo.v, MPFR_RNDA);
  mpfr_abs(node.error.v, node.error.v, MPFR_RNDU);
  mpfr_sub(other.v, v.v, node.phi_hi.v, MPFR_RNDA);
  mpfr_abs(other.v, other.v, MPFR_RNDU);
  mpfr_max(node.error.v, node.error.v, other.v, MPFR_RNDU);
  return node;
}

enum class Verdict { certified, monotone_only, refine };
constexpr double kTinyLog = -700.0;  // e^-700 < 2^-1000

Verdict interval_bound(const GammaOracle& oracle, const Node& a, const Node& b, Mp& bound) {
  if (!(a.n.log_x < b.n.log_x && a.n.log_value <= b.n.log_value)) return Verdict::refine;
  if (mpfr_cmp_d(b.phi_hi.v, kTinyLog) < 0) return Verdict::monotone_only;  // F < 2^-1000 here
  Mp w, d, u, eta, e, t, sa, sb, lmax, delta, y_lo, y_hi, s_in;
  mpfr_set_ui_2exp(u.v, 1, -53, MPFR_RNDN);
  mpfr_set_ui_2exp(eta.v, 1, -1075, MPFR_RNDN);
  mpfr_set_d(w.v, b.n.log_x, MPFR_RNDN);
  mpfr_sub_d(w.v, w.v, a.n.log_x, MPFR_RNDU);  // exact at 256 bits
  mpfr_set_d(d.v, b.n.log_value, MPFR_RNDN);
  mpfr_sub_d(d.v, d.v, a.n.log_value, MPFR_RNDU);
  // E_node
  mpfr_max(bound.v, a.error.v, b.error.v, MPFR_RNDU);
  // E_chord
  oracle.y_of_log(a.n.log_x, y_lo, y_hi);
  oracle.slope_upper(y_lo, sa);
  oracle.y_of_log(b.n.log_x, y_lo, y_hi);
  oracle.slope_lower(y_hi, sb);
  mpfr_sub(t.v, sa.v, sb.v, MPFR_RNDU);
  if (mpfr_sgn(t.v) < 0) mpfr_set_ui(t.v, 0, MPFR_RNDN);
  mpfr_mul(t.v, t.v, w.v, MPFR_RNDU);
  mpfr_div_2ui(t.v, t.v, 2, MPFR_RNDU);
  mpfr_add(bound.v, bound.v, t.v, MPFR_RNDU);
  // E_input: sup phi' on [L_a - delta, L_b] is phi'(L_a - delta)
  mpfr_set_d(lmax.v, std::max(std::fabs(a.n.log_x), std::fabs(b.n.log_x)), MPFR_RNDN);
  mpfr_mul(delta.v, lmax.v, u.v, MPFR_RNDU);
  mpfr_mul_2ui(delta.v, delta.v, 1, MPFR_RNDU);
  mpfr_set_d(t.v, a.n.log_x, MPFR_RNDN);
  mpfr_sub(t.v, t.v, delta.v, MPFR_RNDD);
  mpfr_exp(y_lo.v, t.v, MPFR_RNDD);
  mpfr_div_d(y_lo.v, y_lo.v, oracle.scale(), MPFR_RNDD);
  oracle.slope_upper(y_lo, s_in);
  mpfr_mul(t.v, s_in.v, u.v, MPFR_RNDU);
  mpfr_mul(t.v, t.v, lmax.v, MPFR_RNDU);
  mpfr_set_ui(e.v, 1, MPFR_RNDN);
  mpfr_add(e.v, e.v, u.v, MPFR_RNDU);
  mpfr_add(e.v, e.v, u.v, MPFR_RNDU);  // 1 + 2u
  mpfr_mul(t.v, t.v, e.v, MPFR_RNDU);
  mpfr_add(bound.v, bound.v, t.v, MPFR_RNDU);
  // E_eval
  mpfr_add_ui(e.v, u.v, 1, MPFR_RNDU);
  mpfr_pow_ui(e.v, e.v, 4, MPFR_RNDU);
  mpfr_ui_sub(t.v, 1, u.v, MPFR_RNDD);
  mpfr_div(e.v, e.v, t.v, MPFR_RNDU);
  mpfr_sub_ui(e.v, e.v, 1, MPFR_RNDU);
  mpfr_mul(e.v, e.v, d.v, MPFR_RNDU);
  mpfr_add(bound.v, bound.v, e.v, MPFR_RNDU);
  mpfr_set_d(t.v, std::max(std::fabs(a.n.log_value), std::fabs(b.n.log_value)), MPFR_RNDN);
  mpfr_mul(t.v, t.v, u.v, MPFR_RNDU);
  mpfr_add_ui(e.v, u.v, 1, MPFR_RNDU);
  mpfr_mul(t.v, t.v, e.v, MPFR_RNDU);
  mpfr_add(bound.v, bound.v, t.v, MPFR_RNDU);
  mpfr_add_ui(t.v, d.v, 1, MPFR_RNDU);
  mpfr_mul(t.v, t.v, eta.v, MPFR_RNDU);
  mpfr_mul_2ui(t.v, t.v, 2, MPFR_RNDU);
  mpfr_add(bound.v, bound.v, t.v, MPFR_RNDU);
  // relative error after cr_exp: (1+u) e^E - 1
  mpfr_exp(bound.v, bound.v, MPFR_RNDU);
  mpfr_add_ui(e.v, u.v, 1, MPFR_RNDU);
  mpfr_mul(bound.v, bound.v, e.v, MPFR_RNDU);
  mpfr_sub_ui(bound.v, bound.v, 1, MPFR_RNDU);
  return Verdict::certified;
}

double midpoint_input(const Node& a, const Node& b) {
  const double lm = a.n.log_x + (b.n.log_x - a.n.log_x) * 0.5;
  double x = cr_exp(lm);
  if (!(a.n.x < x && x < b.n.x)) x = a.n.x + (b.n.x - a.n.x) * 0.5;  // fall back to the x midpoint
  return x;
}

struct Stats {
  std::uint64_t points = 0, monotone_only = 0;
};
void split(const GammaOracle& oracle, const Node& a, const Node& b, std::vector<LogLogNode>& out,
           const Mp& target, Stats& stats, int depth = 0) {
  Mp bound;
  const Verdict v = interval_bound(oracle, a, b, bound);
  if (v == Verdict::monotone_only || (v == Verdict::certified && mpfr_cmp(bound.v, target.v) <= 0)) {
    if (v == Verdict::monotone_only) ++stats.monotone_only;
    out.push_back(a.n);
    require(out.size() <= 20000000, "table memory budget exceeded");
    return;
  }
  const double xm = midpoint_input(a, b);
  require(depth < 200 && a.n.x < xm && xm < b.n.x, "cannot subdivide interval further");
  const Node m = make_node(oracle, xm);
  ++stats.points;
  require(a.n.log_x < m.n.log_x && m.n.log_x < b.n.log_x, "log of the midpoint is not strictly inside");
  split(oracle, a, m, out, target, stats, depth + 1);
  split(oracle, m, b, out, target, stats, depth + 1);
}

std::uint64_t bits(double v) {
  std::uint64_t r;
  std::memcpy(&r, &v, 8);
  return r;
}
}  // namespace

int main(int argc, char** argv) {
  try {
    if (argc < 5 || std::string(argv[1]) != "gamma") {
      std::fprintf(stderr, "usage: loglog-table-tool gamma <shape> <scale> <table.bin> [samples]\n");
      return 2;
    }
    const double shape = std::strtod(argv[2], nullptr), scale = std::strtod(argv[3], nullptr);
    const std::string path = argv[4];
    const std::uint64_t samples = argc > 5 ? std::strtoull(argv[5], nullptr, 10) : 20000;
    const GammaOracle oracle(shape, scale);
    const auto t0 = std::chrono::steady_clock::now();

    // Right end: (1 - F)/F <= 2e-10 at x_end; the evaluator returns 1 beyond.
    double x_end = scale * (shape + 1);
    {
      Mp lo, hi, q, target;
      mpfr_set_str(target.v, "2e-10", 10, MPFR_RNDD);
      for (;;) {
        oracle.cdf(x_end, lo, hi);
        mpfr_ui_sub(q.v, 1, lo.v, MPFR_RNDU);
        mpfr_div(q.v, q.v, lo.v, MPFR_RNDU);
        if (mpfr_cmp(q.v, target.v) <= 0) break;
        x_end *= 1.25;
        require(std::isfinite(x_end), "right end not found");
      }
    }
    Mp target;
    mpfr_set_str(target.v, "8e-10", 10, MPFR_RNDD);
    std::vector<LogLogNode> nodes;
    Stats stats;
    const Node first = make_node(oracle, 0x1p-1074), last = make_node(oracle, x_end);
    stats.points = 2;
    split(oracle, first, last, nodes, target, stats);
    nodes.push_back(last.n);
    LogLogTable(nodes).save(path);
    const double generation_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    // Verification: reload, rebuild every node enclosure, recompute every bound.
    const auto t1 = std::chrono::steady_clock::now();
    const LogLogTable table = LogLogTable::load(path);
    Mp threshold, bound, worst, sat;
    mpfr_set_str(threshold.v, "1e-9", 10, MPFR_RNDD);
    mpfr_set_ui(worst.v, 0, MPFR_RNDN);
    std::uint64_t certified_pieces = 0, monotone_pieces = 0;
    Node prev = make_node(oracle, table.nodes()[0].x, &table.nodes()[0].log_value);
    double x_acc = std::numeric_limits<double>::infinity();
    for (std::size_t i = 1; i < table.nodes().size(); ++i) {
      Node next = make_node(oracle, table.nodes()[i].x, &table.nodes()[i].log_value);
      const Verdict v = interval_bound(oracle, prev, next, bound);
      require(v != Verdict::refine, "structural premise failed in verification");
      if (v == Verdict::certified) {
        require(mpfr_cmp(bound.v, threshold.v) <= 0, "relative error certificate failed");
        mpfr_max(worst.v, worst.v, bound.v, MPFR_RNDU);
        ++certified_pieces;
        if (!(x_acc < std::numeric_limits<double>::infinity())) x_acc = prev.n.x;
      } else {
        require(certified_pieces == 0, "a monotone-only piece follows a certified piece");
        ++monotone_pieces;
      }
      prev = next;
    }
    {
      Mp lo, hi;
      oracle.cdf(table.nodes().back().x, lo, hi);
      mpfr_ui_sub(sat.v, 1, lo.v, MPFR_RNDU);
      mpfr_div(sat.v, sat.v, lo.v, MPFR_RNDU);
      require(mpfr_cmp(sat.v, threshold.v) <= 0, "right saturation certificate failed");
    }
    const double verification_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count();
    const double certified = std::max(up(worst), up(sat));

    // Diagnostics.
    std::mt19937_64 gen(bits(shape) ^ (bits(scale) << 1));
    auto uniform01 = [&] { return static_cast<double>(gen() >> 11) * 0x1p-53; };
    const double hi_x = x_end * 1.5;
    double max_rel = 0, max_rel_at = 0;
    std::uint64_t compared = 0;
    for (std::uint64_t i = 0; i < samples; ++i) {
      double x;
      if (i % 3 == 0) x = hi_x * uniform01();
      else if (i % 3 == 1) x = std::exp2(-1074 + (std::log2(hi_x) + 1074) * uniform01());
      else x = x_end * std::exp2(-12 * uniform01());
      const double want = oracle.reference(x, 4096);
      if (!(want >= 0x1p-1000)) continue;
      const double got = table(x);
      const double rel = std::fabs(got - want) / want;
      ++compared;
      if (rel > max_rel) max_rel = rel, max_rel_at = x;
    }
    std::uint64_t pairs = 0, reversals = 0;
    const double inf = std::numeric_limits<double>::infinity();
    for (std::uint64_t i = 0; i < 4000000; ++i) {
      double x;
      const std::uint64_t r = gen();
      if (i & 1) x = hi_x * uniform01();
      else std::memcpy(&x, &r, 8);
      if (x != x) continue;
      ++pairs;
      if (table(std::nextafter(x, inf)) < table(x)) ++reversals;
    }
    for (const auto& n : table.nodes()) {
      double x = std::nextafter(std::nextafter(n.x, 0.0), 0.0);
      for (int k = 0; k < 4; ++k, x = std::nextafter(x, inf)) {
        ++pairs;
        if (table(std::nextafter(x, inf)) < table(x)) ++reversals;
      }
    }
    std::vector<double> xs(4096);
    for (double& x : xs) x = x_end * uniform01();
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

    std::printf("{\"family\":\"gamma\",\"method\":\"loglog\",\"shape\":\"%a\",\"scale\":\"%a\","
                "\"shape_decimal\":%.17g,\"scale_decimal\":%.17g,\"intervals\":%zu,"
                "\"certified_pieces\":%llu,\"monotone_only_pieces\":%llu,\"bytes\":%zu,\"oracle_points\":%llu,"
                "\"generation_seconds\":%.2f,\"verification_seconds\":%.2f,\"x_accuracy_from\":\"%a\","
                "\"x_end\":\"%a\",\"certified_relative_error\":%.6g,\"saturation_bound\":%.4g,"
                "\"independent_compared\":%llu,\"independent_max_relative_error\":%.4g,"
                "\"independent_max_at\":\"%a\",\"adjacent_pairs\":%llu,\"reversals\":%llu,\"ns_per_call\":%.2f}\n",
                shape, scale, shape, scale, table.nodes().size() - 1,
                static_cast<unsigned long long>(certified_pieces), static_cast<unsigned long long>(monotone_pieces),
                table.bytes(), static_cast<unsigned long long>(stats.points), generation_s, verification_s,
                x_acc, x_end, certified, up(sat), static_cast<unsigned long long>(compared), max_rel, max_rel_at,
                static_cast<unsigned long long>(pairs), static_cast<unsigned long long>(reversals),
                1e9 * elapsed / static_cast<double>(calls));
    return (certified <= 1e-9 && reversals == 0 && max_rel <= 1e-9) ? 0 : 1;
  } catch (const std::exception& error) {
    std::fprintf(stderr, "error: %s\n", error.what());
    return 1;
  }
}
