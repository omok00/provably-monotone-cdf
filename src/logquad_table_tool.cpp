// Generator and verifier of certified log-quadratic monotone gamma CDF tables.
//
//   logquad-table-tool gamma <shape> <scale> <table.bin> [samples]
//
// Prints one JSON object; exit code 0 only if every certificate passed and
// the diagnostics found nothing.  Runtime: LogQuadTable in loglog_table.hpp.
//
// Accuracy certificate (relative error <= 1e-9 wherever F(x) >= 2^-1000).
// With L = log x, phi(L) = log F(e^L), L_hat = cr_log(x) in [L_a, L_b] and
// v = (L_b - L_hat)/(L_b - L_a), let P(v) = lambda_b - v (c1 + c2 v) with the
// stored binary64 values, and Q the quadratic interpolating phi at L_a, the
// exact midpoint L_m and L_b.  Then
//   |clamp(r) - phi(ell)| <= E_eval + |P - Q| + |Q - phi| + E_node + E_input,
//   |P - Q| <= |lambda_b - phi_b| + |c1 - C1| + |c2 - C2|           (0 <= v <= 1)
//   |Q - phi| <= sup|phi'''| / 6 * (sqrt(3)/36) * (L_b - L_a)^3
//   E_eval <= ((1+u)^3 (1+rho)^2 - 1) (c1 + c2) + u (max|lambda| + c1 + c2)(1+u)
//             + 4 eta (1 + c1 + c2),   rho = (1+u)^2/(1-u) - 1 (error of v)
//   E_node = max |lambda - phi| at the two ends (the clamp target)
//   E_input = sup phi' * u * max|L| * (1+2u)                     (|L_hat - ell| <= u|ell|)
// and the returned cr_exp(.) has relative error <= (1+u) e^E - 1.  C1, C2 are
// the exact coefficients of Q: C2 = 2(phi_b - phi_a) - 4(phi_b - phi_m),
// C1 = 4(phi_b - phi_m) - (phi_b - phi_a), enclosed by interval arithmetic.
// phi is concave (phi' = a/S decreasing), so C2 >= 0; c1, c2 are clamped at 0
// and the clamping is part of |c - C|.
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
using monotone_cdf::LogQuadNode;
using monotone_cdf::LogQuadTable;

namespace {
double up(const Mp& m) { return mpfr_get_d(m.v, MPFR_RNDU); }

struct Node {
  double x = 0, L = 0, lambda = 0;
  Mp phi_lo, phi_hi, error;
};
void set_error(Node& node) {
  Mp v, other;
  mpfr_set_d(v.v, node.lambda, MPFR_RNDN);
  mpfr_sub(node.error.v, v.v, node.phi_lo.v, MPFR_RNDA);
  mpfr_abs(node.error.v, node.error.v, MPFR_RNDU);
  mpfr_sub(other.v, v.v, node.phi_hi.v, MPFR_RNDA);
  mpfr_abs(other.v, other.v, MPFR_RNDU);
  mpfr_max(node.error.v, node.error.v, other.v, MPFR_RNDU);
}
Node make_node(const GammaOracle& oracle, double x, const double* stored = nullptr) {
  Node node;
  node.x = x;
  node.L = cr_log(x);
  oracle.log_cdf_at_log(node.L, node.phi_lo, node.phi_hi);
  if (stored) {
    node.lambda = *stored;
  } else {
    Mp mid;
    mpfr_add(mid.v, node.phi_lo.v, node.phi_hi.v, MPFR_RNDN);
    mpfr_div_2ui(mid.v, mid.v, 1, MPFR_RNDN);
    node.lambda = std::min(0.0, mpfr_get_d(mid.v, MPFR_RNDN));
  }
  set_error(node);
  return node;
}

enum class Verdict { certified, monotone_only, refine };
constexpr double kTinyLog = -700.0;  // e^-700 < 2^-1000

struct Coefficients {
  double c1 = 0, c2 = 0;
};
// Enclosures of the exact coefficients C1, C2 of Q.
void exact_coefficients(const GammaOracle& oracle, const Node& a, const Node& b, Mp& c1_lo, Mp& c1_hi,
                        Mp& c2_lo, Mp& c2_hi) {
  Mp lm, m_lo, m_hi, d_lo, d_hi, dm_lo, dm_hi, t;
  mpfr_set_d(lm.v, a.L, MPFR_RNDN);
  mpfr_add_d(lm.v, lm.v, b.L, MPFR_RNDN);  // exact at 256 bits
  mpfr_div_2ui(lm.v, lm.v, 1, MPFR_RNDN);
  oracle.log_cdf_at_mp(lm, m_lo, m_hi);
  mpfr_sub(d_lo.v, b.phi_lo.v, a.phi_hi.v, MPFR_RNDD);
  mpfr_sub(d_hi.v, b.phi_hi.v, a.phi_lo.v, MPFR_RNDU);
  mpfr_sub(dm_lo.v, b.phi_lo.v, m_hi.v, MPFR_RNDD);
  mpfr_sub(dm_hi.v, b.phi_hi.v, m_lo.v, MPFR_RNDU);
  // C2 = 2 d - 4 dm
  mpfr_mul_2ui(c2_lo.v, d_lo.v, 1, MPFR_RNDD);
  mpfr_mul_2ui(t.v, dm_hi.v, 2, MPFR_RNDU);
  mpfr_sub(c2_lo.v, c2_lo.v, t.v, MPFR_RNDD);
  mpfr_mul_2ui(c2_hi.v, d_hi.v, 1, MPFR_RNDU);
  mpfr_mul_2ui(t.v, dm_lo.v, 2, MPFR_RNDD);
  mpfr_sub(c2_hi.v, c2_hi.v, t.v, MPFR_RNDU);
  // C1 = 4 dm - d
  mpfr_mul_2ui(c1_lo.v, dm_lo.v, 2, MPFR_RNDD);
  mpfr_sub(c1_lo.v, c1_lo.v, d_hi.v, MPFR_RNDD);
  mpfr_mul_2ui(c1_hi.v, dm_hi.v, 2, MPFR_RNDU);
  mpfr_sub(c1_hi.v, c1_hi.v, d_lo.v, MPFR_RNDU);
}
double nonneg_mid(const Mp& lo, const Mp& hi) {
  Mp mid;
  mpfr_add(mid.v, lo.v, hi.v, MPFR_RNDN);
  mpfr_div_2ui(mid.v, mid.v, 1, MPFR_RNDN);
  return std::max(0.0, mpfr_get_d(mid.v, MPFR_RNDN));
}
void distance_to(double c, const Mp& lo, const Mp& hi, Mp& out) {
  Mp v, t;
  mpfr_set_d(v.v, c, MPFR_RNDN);
  mpfr_sub(out.v, v.v, lo.v, MPFR_RNDA);
  mpfr_abs(out.v, out.v, MPFR_RNDU);
  mpfr_sub(t.v, v.v, hi.v, MPFR_RNDA);
  mpfr_abs(t.v, t.v, MPFR_RNDU);
  mpfr_max(out.v, out.v, t.v, MPFR_RNDU);
}

// If fit is true, chooses c; otherwise certifies the given c.
Verdict piece_bound(const GammaOracle& oracle, const Node& a, const Node& b, Coefficients& c, bool fit,
                    Mp& bound) {
  if (!(a.L < b.L && a.lambda <= b.lambda)) return Verdict::refine;
  if (mpfr_cmp_d(b.phi_hi.v, kTinyLog) < 0) {
    if (fit) c = {0.0, 0.0};
    return Verdict::monotone_only;  // F < 2^-1000 on the whole piece
  }
  Mp c1_lo, c1_hi, c2_lo, c2_hi;
  exact_coefficients(oracle, a, b, c1_lo, c1_hi, c2_lo, c2_hi);
  if (fit) c = {nonneg_mid(c1_lo, c1_hi), nonneg_mid(c2_lo, c2_hi)};
  if (!(c.c1 >= 0 && c.c2 >= 0)) return Verdict::refine;
  Mp u, eta, w, t, e, k, rho, y_lo, y_hi, y2_lo, y2_hi, m3, lmax, delta, s_in;
  mpfr_set_ui_2exp(u.v, 1, -53, MPFR_RNDN);
  mpfr_set_ui_2exp(eta.v, 1, -1075, MPFR_RNDN);
  // |P - Q|
  distance_to(c.c1, c1_lo, c1_hi, bound);
  distance_to(c.c2, c2_lo, c2_hi, t);
  mpfr_add(bound.v, bound.v, t.v, MPFR_RNDU);
  mpfr_add(bound.v, bound.v, b.error.v, MPFR_RNDU);
  // |Q - phi|
  oracle.y_of_log(a.L, y_lo, y_hi);
  oracle.y_of_log(b.L, y2_lo, y2_hi);
  oracle.third_derivative_bound(y_lo, y2_hi, m3);
  mpfr_set_d(w.v, b.L, MPFR_RNDN);
  mpfr_sub_d(w.v, w.v, a.L, MPFR_RNDU);
  mpfr_pow_ui(t.v, w.v, 3, MPFR_RNDU);
  mpfr_mul(t.v, t.v, m3.v, MPFR_RNDU);
  mpfr_set_str(e.v, "0.0481126", 10, MPFR_RNDU);  // >= sqrt(3)/36
  mpfr_mul(t.v, t.v, e.v, MPFR_RNDU);
  mpfr_div_ui(t.v, t.v, 6, MPFR_RNDU);
  mpfr_add(bound.v, bound.v, t.v, MPFR_RNDU);
  // E_node (clamp)
  mpfr_max(t.v, a.error.v, b.error.v, MPFR_RNDU);
  mpfr_add(bound.v, bound.v, t.v, MPFR_RNDU);
  // E_input
  mpfr_set_d(lmax.v, std::max(std::fabs(a.L), std::fabs(b.L)), MPFR_RNDN);
  mpfr_mul(delta.v, lmax.v, u.v, MPFR_RNDU);
  mpfr_mul_2ui(delta.v, delta.v, 1, MPFR_RNDU);
  mpfr_set_d(t.v, a.L, MPFR_RNDN);
  mpfr_sub(t.v, t.v, delta.v, MPFR_RNDD);
  mpfr_exp(y_lo.v, t.v, MPFR_RNDD);
  mpfr_div_d(y_lo.v, y_lo.v, oracle.scale(), MPFR_RNDD);
  oracle.slope_upper(y_lo, s_in);
  mpfr_mul(t.v, s_in.v, u.v, MPFR_RNDU);
  mpfr_mul(t.v, t.v, lmax.v, MPFR_RNDU);
  mpfr_set_ui(e.v, 1, MPFR_RNDN);
  mpfr_add(e.v, e.v, u.v, MPFR_RNDU);
  mpfr_add(e.v, e.v, u.v, MPFR_RNDU);
  mpfr_mul(t.v, t.v, e.v, MPFR_RNDU);
  mpfr_add(bound.v, bound.v, t.v, MPFR_RNDU);
  // E_eval
  mpfr_set_d(k.v, c.c1, MPFR_RNDN);
  mpfr_add_d(k.v, k.v, c.c2, MPFR_RNDU);
  mpfr_add_ui(rho.v, u.v, 1, MPFR_RNDU);
  mpfr_sqr(rho.v, rho.v, MPFR_RNDU);
  mpfr_ui_sub(t.v, 1, u.v, MPFR_RNDD);
  mpfr_div(rho.v, rho.v, t.v, MPFR_RNDU);  // 1 + rho
  mpfr_sqr(e.v, rho.v, MPFR_RNDU);
  mpfr_add_ui(t.v, u.v, 1, MPFR_RNDU);
  mpfr_pow_ui(t.v, t.v, 3, MPFR_RNDU);
  mpfr_mul(e.v, e.v, t.v, MPFR_RNDU);
  mpfr_sub_ui(e.v, e.v, 1, MPFR_RNDU);
  mpfr_mul(e.v, e.v, k.v, MPFR_RNDU);
  mpfr_add(bound.v, bound.v, e.v, MPFR_RNDU);
  mpfr_set_d(t.v, std::max(std::fabs(a.lambda), std::fabs(b.lambda)), MPFR_RNDN);
  mpfr_add(t.v, t.v, k.v, MPFR_RNDU);
  mpfr_mul(t.v, t.v, u.v, MPFR_RNDU);
  mpfr_add_ui(e.v, u.v, 1, MPFR_RNDU);
  mpfr_mul(t.v, t.v, e.v, MPFR_RNDU);
  mpfr_add(bound.v, bound.v, t.v, MPFR_RNDU);
  mpfr_add_ui(t.v, k.v, 1, MPFR_RNDU);
  mpfr_mul(t.v, t.v, eta.v, MPFR_RNDU);
  mpfr_mul_2ui(t.v, t.v, 2, MPFR_RNDU);
  mpfr_add(bound.v, bound.v, t.v, MPFR_RNDU);
  // relative error after cr_exp
  mpfr_exp(bound.v, bound.v, MPFR_RNDU);
  mpfr_add_ui(e.v, u.v, 1, MPFR_RNDU);
  mpfr_mul(bound.v, bound.v, e.v, MPFR_RNDU);
  mpfr_sub_ui(bound.v, bound.v, 1, MPFR_RNDU);
  return Verdict::certified;
}

struct Stats {
  std::uint64_t points = 0, monotone_only = 0;
};
void split(const GammaOracle& oracle, const Node& a, const Node& b, std::vector<LogQuadNode>& out,
           const Mp& target, Stats& stats, int depth = 0) {
  Mp bound;
  Coefficients c;
  const Verdict v = piece_bound(oracle, a, b, c, true, bound);
  if (v == Verdict::monotone_only || (v == Verdict::certified && mpfr_cmp(bound.v, target.v) <= 0)) {
    if (v == Verdict::monotone_only) ++stats.monotone_only;
    out.push_back({a.x, a.L, a.lambda, c.c1, c.c2});
    require(out.size() <= 20000000, "table memory budget exceeded");
    return;
  }
  double xm = cr_exp(a.L + (b.L - a.L) * 0.5);
  if (!(a.x < xm && xm < b.x)) xm = a.x + (b.x - a.x) * 0.5;
  require(depth < 200 && a.x < xm && xm < b.x, "cannot subdivide interval further");
  const Node m = make_node(oracle, xm);
  ++stats.points;
  require(a.L < m.L && m.L < b.L, "log of the midpoint is not strictly inside");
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
      std::fprintf(stderr, "usage: logquad-table-tool gamma <shape> <scale> <table.bin> [samples]\n");
      return 2;
    }
    const double shape = std::strtod(argv[2], nullptr), scale = std::strtod(argv[3], nullptr);
    const std::string path = argv[4];
    const std::uint64_t samples = argc > 5 ? std::strtoull(argv[5], nullptr, 10) : 20000;
    const GammaOracle oracle(shape, scale);
    const auto t0 = std::chrono::steady_clock::now();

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
    std::vector<LogQuadNode> nodes;
    Stats stats;
    const Node first = make_node(oracle, 0x1p-1074), last = make_node(oracle, x_end);
    stats.points = 2;
    split(oracle, first, last, nodes, target, stats);
    nodes.push_back({last.x, last.L, last.lambda, 0.0, 0.0});
    LogQuadTable(nodes).save(path);
    const double generation_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    // Verification: reload, rebuild every enclosure, certify the stored coefficients.
    const auto t1 = std::chrono::steady_clock::now();
    const LogQuadTable table = LogQuadTable::load(path);
    const auto& tn = table.nodes();
    Mp threshold, bound, worst, sat;
    mpfr_set_str(threshold.v, "1e-9", 10, MPFR_RNDD);
    mpfr_set_ui(worst.v, 0, MPFR_RNDN);
    std::uint64_t certified_pieces = 0, monotone_pieces = 0;
    Node prev = make_node(oracle, tn[0].x, &tn[0].log_value);
    double x_acc = std::numeric_limits<double>::infinity();
    for (std::size_t i = 1; i < tn.size(); ++i) {
      Node next = make_node(oracle, tn[i].x, &tn[i].log_value);
      Coefficients c{tn[i - 1].c1, tn[i - 1].c2};
      const Verdict v = piece_bound(oracle, prev, next, c, false, bound);
      require(v != Verdict::refine, "structural premise failed in verification");
      if (v == Verdict::certified) {
        require(mpfr_cmp(bound.v, threshold.v) <= 0, "relative error certificate failed");
        mpfr_max(worst.v, worst.v, bound.v, MPFR_RNDU);
        ++certified_pieces;
        if (!(x_acc < std::numeric_limits<double>::infinity())) x_acc = prev.x;
      } else {
        require(certified_pieces == 0, "a monotone-only piece follows a certified piece");
        ++monotone_pieces;
      }
      prev = next;
    }
    {
      Mp lo, hi;
      oracle.cdf(tn.back().x, lo, hi);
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
    for (const auto& n : tn) {
      double x = std::nextafter(std::nextafter(n.x, 0.0), 0.0);
      for (int k = 0; k < 4; ++k, x = std::nextafter(x, inf)) {
        ++pairs;
        if (table(std::nextafter(x, inf)) < table(x)) ++reversals;
      }
      // a long run of consecutive inputs at the start of each piece
      x = n.x;
      for (int k = 0; k < 256 && x < inf; ++k) {
        const double y = std::nextafter(x, inf);
        ++pairs;
        if (table(y) < table(x)) ++reversals;
        x = y;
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

    std::printf("{\"family\":\"gamma\",\"method\":\"logquad\",\"shape\":\"%a\",\"scale\":\"%a\","
                "\"shape_decimal\":%.17g,\"scale_decimal\":%.17g,\"intervals\":%zu,"
                "\"certified_pieces\":%llu,\"monotone_only_pieces\":%llu,\"bytes\":%zu,\"oracle_points\":%llu,"
                "\"generation_seconds\":%.2f,\"verification_seconds\":%.2f,\"x_accuracy_from\":\"%a\","
                "\"x_end\":\"%a\",\"certified_relative_error\":%.6g,\"saturation_bound\":%.4g,"
                "\"independent_compared\":%llu,\"independent_max_relative_error\":%.4g,"
                "\"independent_max_at\":\"%a\",\"adjacent_pairs\":%llu,\"reversals\":%llu,\"ns_per_call\":%.2f}\n",
                shape, scale, shape, scale, tn.size() - 1, static_cast<unsigned long long>(certified_pieces),
                static_cast<unsigned long long>(monotone_pieces), table.bytes(),
                static_cast<unsigned long long>(stats.points), generation_s, verification_s, x_acc, x_end,
                certified, up(sat), static_cast<unsigned long long>(compared), max_rel, max_rel_at,
                static_cast<unsigned long long>(pairs), static_cast<unsigned long long>(reversals),
                1e9 * elapsed / static_cast<double>(calls));
    return (certified <= 1e-9 && reversals == 0 && max_rel <= 1e-9) ? 0 : 1;
  } catch (const std::exception& error) {
    std::fprintf(stderr, "error: %s\n", error.what());
    return 1;
  }
}
