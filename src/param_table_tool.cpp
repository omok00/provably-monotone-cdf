// Generator and verifier of certified monotone gamma CDF tables (any shape).
//
//   param-table-tool gamma <shape> <scale> <table.bin> [samples]
//
// prints one JSON object: generation statistics, the certified relative-error
// bounds and their region, and diagnostics (independent MPFR gamma_inc check,
// adjacent-input order check, timing).  Exit code 0 only if every certificate
// passed.
//
// Certificate.  F(x) = P(a, x/s), the regularized lower incomplete gamma
// function.  For every binary64 x >= x_acc the evaluator in param_table.hpp
// returns a value with |F_hat - F| <= 1e-9 F:
//   * body intervals: endpoint enclosure error + M h^2/8 + binary64 rounding of
//     the interpolation (formula of docs/TABLE_PROOF.md), divided by a lower
//     bound of F, must be <= 8e-10 (generation) and <= 1e-9 (verification);
//     M bounds |F''| = |f'| on the interval (see curvature()).
//   * head: P(a,y) = y^a K(y) / Gamma(a+1) with K(y) = a int_0^1 t^(a-1) e^(-yt) dt,
//     so 1 - a y/(a+1) <= K(y) <= 1 (because 1 - yt <= e^(-yt) <= 1).
//   * right saturation: (1 - F(x_end)) / F(x_end).
// Enclosures of P(a,y) use the positive series
//   P(a,y) = y^a e^(-y) / Gamma(a+1) * sum_{n>=0} y^n / ((a+1)...(a+n)),
// directed rounding throughout, and a geometric tail bound.
#include "gamma_oracle.hpp"
#include "param_table.hpp"

#include <mpfr.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using monotone_cdf::PowerHeadTable;
using monotone_cdf::TableNode;

namespace {
using gamma_oracle::GammaOracle;
using gamma_oracle::Mp;
using gamma_oracle::require;
double up(const Mp& m) { return mpfr_get_d(m.v, MPFR_RNDU); }

struct Point {
  TableNode node;
  Mp lower, upper;
};
Point make_point(const GammaOracle& oracle, double x) {
  Point p;
  p.node.x = x;
  oracle.cdf(x, p.lower, p.upper);
  p.node.value = mpfr_get_d(p.lower.v, MPFR_RNDN);  // need not be correctly rounded
  return p;
}
void endpoint_error(const Point& p, Mp& error) {
  Mp value, other;
  mpfr_set_d(value.v, p.node.value, MPFR_RNDN);
  mpfr_sub(error.v, value.v, p.lower.v, MPFR_RNDA);
  mpfr_abs(error.v, error.v, MPFR_RNDU);
  mpfr_sub(other.v, value.v, p.upper.v, MPFR_RNDA);
  mpfr_abs(other.v, other.v, MPFR_RNDU);
  mpfr_max(error.v, error.v, other.v, MPFR_RNDU);
}
// Relative error bound of the interpolation on [a, b]; same formula and
// exactness preconditions as src/table_tool.cpp (docs/TABLE_PROOF.md).
bool interval_bound(const GammaOracle& oracle, const Point& a, const Point& b, Mp& bound) {
  if (!(a.node.value <= b.node.value && b.node.value <= 2 * a.node.value)) return false;
  Mp ax, bx, av, bv, h, d;
  mpfr_set_d(ax.v, a.node.x, MPFR_RNDN);
  mpfr_set_d(bx.v, b.node.x, MPFR_RNDN);
  mpfr_set_d(av.v, a.node.value, MPFR_RNDN);
  mpfr_set_d(bv.v, b.node.value, MPFR_RNDN);
  if (mpfr_sub(h.v, bx.v, ax.v, MPFR_RNDN) != 0 || mpfr_cmp_d(h.v, b.node.x - a.node.x) != 0 ||
      mpfr_sub(d.v, bv.v, av.v, MPFR_RNDN) != 0 || mpfr_cmp_d(d.v, b.node.value - a.node.value) != 0)
    return false;
  if (mpfr_sgn(h.v) <= 0 || mpfr_sgn(a.lower.v) <= 0 || a.node.value < 0x1p-1000) return false;
  Mp ea, eb, curvature, interpolation, u, eta, rounding, term;
  endpoint_error(a, ea);
  endpoint_error(b, eb);
  mpfr_max(bound.v, ea.v, eb.v, MPFR_RNDU);
  oracle.curvature(a.node.x, b.node.x, curvature);
  mpfr_sqr(interpolation.v, h.v, MPFR_RNDU);
  mpfr_mul(interpolation.v, interpolation.v, curvature.v, MPFR_RNDU);
  mpfr_div_2ui(interpolation.v, interpolation.v, 3, MPFR_RNDU);
  mpfr_add(bound.v, bound.v, interpolation.v, MPFR_RNDU);
  mpfr_set_ui_2exp(u.v, 1, -53, MPFR_RNDN);
  mpfr_set_ui_2exp(eta.v, 1, -1075, MPFR_RNDN);
  // R = 3*u*d + u*v1 + eta*d/h + eta*d + 2*eta.
  mpfr_mul(rounding.v, u.v, d.v, MPFR_RNDU);
  mpfr_mul_ui(rounding.v, rounding.v, 3, MPFR_RNDU);
  mpfr_mul(term.v, u.v, bv.v, MPFR_RNDU);
  mpfr_add(rounding.v, rounding.v, term.v, MPFR_RNDU);
  mpfr_mul(term.v, eta.v, d.v, MPFR_RNDU);
  mpfr_add(rounding.v, rounding.v, term.v, MPFR_RNDU);
  mpfr_div(term.v, term.v, h.v, MPFR_RNDU);
  mpfr_add(rounding.v, rounding.v, term.v, MPFR_RNDU);
  mpfr_mul_ui(term.v, eta.v, 2, MPFR_RNDU);
  mpfr_add(rounding.v, rounding.v, term.v, MPFR_RNDU);
  mpfr_add(bound.v, bound.v, rounding.v, MPFR_RNDU);
  mpfr_div(bound.v, bound.v, a.lower.v, MPFR_RNDU);
  return true;
}
void split(const GammaOracle& oracle, const Point& a, const Point& b, std::vector<TableNode>& nodes,
           const Mp& target, std::uint64_t& points, int depth = 0) {
  Mp bound;
  if (interval_bound(oracle, a, b, bound) && mpfr_cmp(bound.v, target.v) <= 0) {
    nodes.push_back(a.node);
    require(nodes.size() <= 40000000, "table memory budget exceeded");
    return;
  }
  const double midpoint = a.node.x + (b.node.x - a.node.x) * 0.5;
  require(depth < 80 && a.node.x < midpoint && midpoint < b.node.x, "cannot subdivide interval further");
  const Point middle = make_point(oracle, midpoint);
  ++points;
  split(oracle, a, middle, nodes, target, points, depth + 1);
  split(oracle, middle, b, nodes, target, points, depth + 1);
}

struct Certificate {
  double x_start = 0, x_end = 0, x_acc = 0, coefficient = 0;
  double body_bound = 0, saturation_bound = 0, head_bound = 0, first_node_error = 0;
  bool head_in_accuracy_region = false;
  std::size_t intervals = 0;
};

// Recomputes every bound from the stored table.
Certificate verify(const GammaOracle& oracle, const PowerHeadTable& table, double x_start) {
  Certificate cert;
  const auto& nodes = table.nodes();
  require(nodes.front().x == x_start, "table start mismatch");
  Mp threshold, bound, worst;
  mpfr_set_str(threshold.v, "1e-9", 10, MPFR_RNDD);
  mpfr_set_ui(worst.v, 0, MPFR_RNDN);
  Point previous = make_point(oracle, nodes.front().x);
  require(previous.node.value == nodes.front().value, "stored first value differs from the oracle");
  Mp e0;
  endpoint_error(previous, e0);
  mpfr_div(e0.v, e0.v, previous.lower.v, MPFR_RNDU);
  for (std::size_t i = 1; i < nodes.size(); ++i) {
    Point next = make_point(oracle, nodes[i].x);
    require(next.node.value == nodes[i].value, "stored value differs from the oracle");
    require(interval_bound(oracle, previous, next, bound), "interval structural certificate failed");
    require(mpfr_cmp(bound.v, threshold.v) <= 0, "relative error certificate failed");
    mpfr_max(worst.v, worst.v, bound.v, MPFR_RNDU);
    previous = next;
  }
  // right saturation: return 1 for x >= x_end
  mpfr_ui_sub(bound.v, 1, previous.lower.v, MPFR_RNDU);
  mpfr_div(bound.v, bound.v, previous.lower.v, MPFR_RNDU);
  require(mpfr_cmp(bound.v, threshold.v) <= 0, "right saturation certificate failed");
  cert.saturation_bound = up(bound);
  cert.body_bound = up(worst);
  cert.first_node_error = up(e0);
  cert.intervals = nodes.size() - 1;
  cert.x_start = nodes.front().x;
  cert.x_end = nodes.back().x;
  cert.coefficient = table.coefficient();

  // Head: relative error of min(c_hat * RN(x^a) rounded, v0) for 0 < x < x_start
  // where the head value and x^a are >= 2^-1000 (both normal, so each of the
  // two roundings has relative error <= u).
  Mp chat, ec, tmp, y_lo, y_hi, k0, u1, eh;
  mpfr_set_d(chat.v, table.coefficient(), MPFR_RNDN);
  mpfr_sub(ec.v, chat.v, oracle.c_lo().v, MPFR_RNDA);
  mpfr_abs(ec.v, ec.v, MPFR_RNDU);
  mpfr_sub(tmp.v, chat.v, oracle.c_hi().v, MPFR_RNDA);
  mpfr_abs(tmp.v, tmp.v, MPFR_RNDU);
  mpfr_max(ec.v, ec.v, tmp.v, MPFR_RNDU);
  mpfr_div(ec.v, ec.v, oracle.c_lo().v, MPFR_RNDU);  // |c_hat - c| / c
  oracle.y_of(x_start, y_lo, y_hi);
  mpfr_add_ui(tmp.v, oracle.a_mp().v, 1, MPFR_RNDD);
  mpfr_mul(k0.v, oracle.a_mp().v, y_hi.v, MPFR_RNDU);
  mpfr_div(k0.v, k0.v, tmp.v, MPFR_RNDU);
  mpfr_ui_sub(k0.v, 1, k0.v, MPFR_RNDD);  // K >= k0 on the head
  if (mpfr_sgn(k0.v) > 0) {
    // computed/true in [(1-ec)(1-u)^2 / 1, (1+ec)(1+u)^2 / k0]
    mpfr_set_ui_2exp(u1.v, 1, -53, MPFR_RNDN);
    mpfr_add_ui(u1.v, u1.v, 1, MPFR_RNDU);
    mpfr_sqr(u1.v, u1.v, MPFR_RNDU);
    mpfr_add_ui(tmp.v, ec.v, 1, MPFR_RNDU);
    mpfr_mul(eh.v, u1.v, tmp.v, MPFR_RNDU);
    mpfr_div(eh.v, eh.v, k0.v, MPFR_RNDU);
    mpfr_sub_ui(eh.v, eh.v, 1, MPFR_RNDU);
    mpfr_max(eh.v, eh.v, e0.v, MPFR_RNDU);  // clamp to v0 (see docs)
    cert.head_bound = up(eh);
  } else {
    cert.head_bound = std::numeric_limits<double>::infinity();
  }
  cert.head_in_accuracy_region = cert.head_bound <= 1e-9;
  if (cert.head_in_accuracy_region) {
    // smallest binary64 x with x^a >= 2^-1000 and c_lo x^a >= 2^-1000 (pow rounded down)
    Mp lim, xa, xm;
    mpfr_set_ui_2exp(lim.v, 1, -1000, MPFR_RNDN);
    auto ok = [&](double x) {
      mpfr_set_d(xm.v, x, MPFR_RNDN);
      mpfr_pow(xa.v, xm.v, oracle.a_mp().v, MPFR_RNDD);
      if (mpfr_cmp(xa.v, lim.v) < 0) return false;
      mpfr_mul(xa.v, xa.v, oracle.c_lo().v, MPFR_RNDD);
      return mpfr_cmp(xa.v, lim.v) >= 0;
    };
    double lo = 0x1p-1074, hi = x_start;
    if (ok(lo)) {
      cert.x_acc = lo;
    } else {
      std::uint64_t a, b;
      std::memcpy(&a, &lo, 8);
      std::memcpy(&b, &hi, 8);
      while (b - a > 1) {  // positive doubles are ordered like their bit patterns
        const std::uint64_t m = a + (b - a) / 2;
        double xm_d;
        std::memcpy(&xm_d, &m, 8);
        if (ok(xm_d)) b = m; else a = m;
      }
      std::memcpy(&cert.x_acc, &b, 8);
    }
  } else {
    cert.x_acc = x_start;
  }
  return cert;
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
      std::fprintf(stderr, "usage: param-table-tool gamma <shape> <scale> <table.bin> [samples]\n");
      return 2;
    }
    const double shape = std::strtod(argv[2], nullptr), scale = std::strtod(argv[3], nullptr);
    const std::string path = argv[4];
    const std::uint64_t samples = argc > 5 ? std::strtoull(argv[5], nullptr, 10) : 20000;
    const GammaOracle oracle(shape, scale);
    const auto t0 = std::chrono::steady_clock::now();

    // Start of the body: the head's model error a*y/(a+1) is <= 4e-10 there,
    // unless F would still be below 2^-1000 (large shapes); then start where
    // the lower bound of F first reaches 2^-1000.
    Mp tmp, lim;
    mpfr_set_ui_2exp(lim.v, 1, -1000, MPFR_RNDN);
    double x_start = scale * (4e-10 * (shape + 1) / shape);
    {
      Mp lo, hi;
      oracle.cdf(x_start, lo, hi);
      if (mpfr_cmp(lo.v, lim.v) < 0) {
        double a = x_start, b = x_start;
        for (;;) {
          b *= 2;
          oracle.cdf(b, lo, hi);
          if (mpfr_cmp(lo.v, lim.v) >= 0) break;
          a = b;
        }
        for (int i = 0; i < 200 && a < b; ++i) {
          const double m = a + (b - a) * 0.5;
          if (!(a < m && m < b)) break;
          oracle.cdf(m, lo, hi);
          if (mpfr_cmp(lo.v, lim.v) >= 0) b = m; else a = m;
        }
        x_start = b;
      }
    }
    // End: (1 - F)/F <= 2e-10.
    double x_end = std::max(2 * x_start, scale * (shape + 1));
    {
      Mp lo, hi, q;
      Mp target;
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
    // Geometric initial grid, then certified bisection.
    std::vector<double> grid{x_start};
    while (grid.back() * 2 < x_end) grid.push_back(grid.back() * 2);
    grid.push_back(x_end);
    Mp target;
    mpfr_set_str(target.v, "8e-10", 10, MPFR_RNDD);
    std::vector<TableNode> nodes;
    std::uint64_t points = grid.size();
    Point left = make_point(oracle, grid[0]);
    for (std::size_t i = 1; i < grid.size(); ++i) {
      Point right = make_point(oracle, grid[i]);
      split(oracle, left, right, nodes, target, points);
      left = right;
    }
    nodes.push_back(left.node);
    Mp cmid;
    mpfr_add(cmid.v, oracle.c_lo().v, oracle.c_hi().v, MPFR_RNDN);
    mpfr_div_2ui(cmid.v, cmid.v, 1, MPFR_RNDN);
    const double coefficient = mpfr_get_d(cmid.v, MPFR_RNDN);
    require(coefficient > 0x1p-1000 && std::isfinite(coefficient), "head coefficient out of range");
    PowerHeadTable built(coefficient, shape, nodes);
    built.save(path);
    const double generation_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    // Reload and verify independently of the generation pass.
    const auto t1 = std::chrono::steady_clock::now();
    const PowerHeadTable table = PowerHeadTable::load(path);
    const Certificate cert = verify(oracle, table, x_start);
    const double verification_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count();
    const double certified_bound = std::max({cert.body_bound, cert.saturation_bound,
                                             cert.head_in_accuracy_region ? cert.head_bound : 0.0});

    // Diagnostics: independent reference, adjacent order, timing.
    std::mt19937_64 gen(bits(shape) ^ (bits(scale) << 1));
    auto uniform01 = [&] { return static_cast<double>(gen() >> 11) * 0x1p-53; };
    const double lo_x = cert.x_acc, hi_x = cert.x_end * 1.5;
    double max_rel = 0, max_rel_at = 0;
    std::uint64_t compared = 0;
    for (std::uint64_t i = 0; i < samples; ++i) {
      double x;
      switch (i % 3) {
        case 0: x = lo_x + (hi_x - lo_x) * uniform01(); break;
        case 1: x = std::exp(std::log(lo_x) + (std::log(hi_x) - std::log(lo_x)) * uniform01()); break;
        default: x = cert.x_start * std::exp2(-60 * uniform01()); break;  // head region
      }
      if (!(x >= lo_x)) continue;
      const double want = oracle.reference(x, 4096);
      if (!(want >= 0x1p-1000)) continue;
      const double got = table(x);
      const double rel = std::fabs(got - want) / want;
      ++compared;
      if (rel > max_rel) max_rel = rel, max_rel_at = x;
    }
    std::uint64_t pairs = 0, reversals = 0;
    for (std::uint64_t i = 0; i < 4000000; ++i) {
      double x;
      const std::uint64_t r = gen();
      if (i & 1) x = hi_x * uniform01();
      else std::memcpy(&x, &r, 8);
      if (x != x) continue;
      const double y = std::nextafter(x, std::numeric_limits<double>::infinity());
      ++pairs;
      if (table(y) < table(x)) ++reversals;
    }
    for (const auto& n : table.nodes()) {  // around every node
      double x = std::nextafter(n.x, 0.0);
      for (int k = 0; k < 3; ++k, x = std::nextafter(x, std::numeric_limits<double>::infinity())) {
        ++pairs;
        if (table(std::nextafter(x, std::numeric_limits<double>::infinity())) < table(x)) ++reversals;
      }
    }
    std::vector<double> xs(4096);
    for (double& x : xs) x = cert.x_end * uniform01();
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

    std::printf("{\"family\":\"gamma\",\"shape\":\"%a\",\"scale\":\"%a\",\"shape_decimal\":%.17g,"
                "\"scale_decimal\":%.17g,\"intervals\":%zu,\"bytes\":%zu,\"oracle_points\":%llu,"
                "\"generation_seconds\":%.2f,\"verification_seconds\":%.2f,"
                "\"x_accuracy_from\":\"%a\",\"x_body_start\":\"%a\",\"x_end\":\"%a\","
                "\"head_coefficient\":\"%a\",\"head_in_accuracy_region\":%s,\"head_bound\":%.6g,"
                "\"body_bound\":%.6g,\"saturation_bound\":%.6g,\"certified_relative_error\":%.6g,"
                "\"independent_compared\":%llu,\"independent_max_relative_error\":%.4g,"
                "\"independent_max_at\":\"%a\",\"adjacent_pairs\":%llu,\"reversals\":%llu,"
                "\"ns_per_call\":%.2f}\n",
                shape, scale, shape, scale, cert.intervals, 32 + 16 * table.nodes().size(),
                static_cast<unsigned long long>(points), generation_s, verification_s, cert.x_acc,
                cert.x_start, cert.x_end, cert.coefficient, cert.head_in_accuracy_region ? "true" : "false",
                cert.head_bound, cert.body_bound, cert.saturation_bound, certified_bound,
                static_cast<unsigned long long>(compared), max_rel, max_rel_at,
                static_cast<unsigned long long>(pairs), static_cast<unsigned long long>(reversals),
                1e9 * elapsed / static_cast<double>(calls));
    return (certified_bound <= 1e-9 && reversals == 0 && max_rel <= 1e-9) ? 0 : 1;
  } catch (const std::exception& error) {
    std::fprintf(stderr, "error: %s\n", error.what());
    return 1;
  }
}
