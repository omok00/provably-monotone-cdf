#pragma once
// Generic generator and verifier for LogQuadTable pieces (see loglog_table.hpp
// and the certificate in logquad_table_tool.cpp, which this generalizes).
//
// An oracle O supplies, for phi(L) = log G(e^L) with G the function tabulated:
//   void phi(const Mp& L, Mp& lo, Mp& hi) const;             enclosure of phi(L)
//   void slope_sup(const Mp& L1, const Mp& L2, Mp& out) const; sup |phi'| on [L1, L2]
//   void third_sup(const Mp& L1, const Mp& L2, Mp& out) const; sup |phi'''| on [L1, L2]
//
// piece_bound returns E with |clamp(r) - phi(ell)| <= E, where ell is the
// exact log of the exact argument and the table key k satisfies
// |cr_log(k) - ell| <= u (|ell| + input_extra).  input_extra = 0 when the key
// is the argument itself, ~1 when the key is RN(1 - x) for an exact 1 - x.
#include "gamma_oracle.hpp"
#include "loglog_table.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace logquad {

using gamma_oracle::Mp;
using gamma_oracle::require;
using monotone_cdf::LogQuadNode;

struct Node {
  double key = 0, L = 0, lambda = 0;
  Mp phi_lo, phi_hi, error;
};

template <class O>
Node make_node(const O& o, double key, const double* stored = nullptr) {
  Node node;
  node.key = key;
  node.L = cr_log(key);
  Mp l;
  mpfr_set_d(l.v, node.L, MPFR_RNDN);
  o.phi(l, node.phi_lo, node.phi_hi);
  if (stored) {
    node.lambda = *stored;
  } else {
    Mp mid;
    mpfr_add(mid.v, node.phi_lo.v, node.phi_hi.v, MPFR_RNDN);
    mpfr_div_2ui(mid.v, mid.v, 1, MPFR_RNDN);
    node.lambda = std::min(0.0, mpfr_get_d(mid.v, MPFR_RNDN));
  }
  Mp v, other;
  mpfr_set_d(v.v, node.lambda, MPFR_RNDN);
  mpfr_sub(node.error.v, v.v, node.phi_lo.v, MPFR_RNDA);
  mpfr_abs(node.error.v, node.error.v, MPFR_RNDU);
  mpfr_sub(other.v, v.v, node.phi_hi.v, MPFR_RNDA);
  mpfr_abs(other.v, other.v, MPFR_RNDU);
  mpfr_max(node.error.v, node.error.v, other.v, MPFR_RNDU);
  return node;
}

enum class Verdict { certified, monotone_only, refine };
struct Coefficients {
  double c1 = 0, c2 = 0;
};
struct Options {
  double input_extra = 0;
  double tiny_log = -700.0;  // pieces with phi < tiny_log everywhere need no accuracy
};

inline void distance_to(double c, const Mp& lo, const Mp& hi, Mp& out) {
  Mp v, t;
  mpfr_set_d(v.v, c, MPFR_RNDN);
  mpfr_sub(out.v, v.v, lo.v, MPFR_RNDA);
  mpfr_abs(out.v, out.v, MPFR_RNDU);
  mpfr_sub(t.v, v.v, hi.v, MPFR_RNDA);
  mpfr_abs(t.v, t.v, MPFR_RNDU);
  mpfr_max(out.v, out.v, t.v, MPFR_RNDU);
}
inline double nonneg_mid(const Mp& lo, const Mp& hi) {
  Mp mid;
  mpfr_add(mid.v, lo.v, hi.v, MPFR_RNDN);
  mpfr_div_2ui(mid.v, mid.v, 1, MPFR_RNDN);
  return std::max(0.0, mpfr_get_d(mid.v, MPFR_RNDN));
}

// E (absolute error of the log value) for the piece [a, b].
template <class O>
Verdict piece_bound(const O& o, const Node& a, const Node& b, Coefficients& c, bool fit, Mp& E,
                    const Options& opt) {
  if (!(a.L < b.L && a.lambda <= b.lambda)) return Verdict::refine;
  if (mpfr_cmp_d(b.phi_hi.v, opt.tiny_log) < 0) {
    if (fit) c = {0.0, 0.0};
    return Verdict::monotone_only;
  }
  // Exact coefficients of the quadratic Q interpolating phi at L_a, L_m, L_b.
  Mp la, lb, lm, m_lo, m_hi, d_lo, d_hi, dm_lo, dm_hi, t, c1_lo, c1_hi, c2_lo, c2_hi;
  mpfr_set_d(la.v, a.L, MPFR_RNDN);
  mpfr_set_d(lb.v, b.L, MPFR_RNDN);
  mpfr_add(lm.v, la.v, lb.v, MPFR_RNDN);  // exact at 256 bits
  mpfr_div_2ui(lm.v, lm.v, 1, MPFR_RNDN);
  o.phi(lm, m_lo, m_hi);
  mpfr_sub(d_lo.v, b.phi_lo.v, a.phi_hi.v, MPFR_RNDD);
  mpfr_sub(d_hi.v, b.phi_hi.v, a.phi_lo.v, MPFR_RNDU);
  mpfr_sub(dm_lo.v, b.phi_lo.v, m_hi.v, MPFR_RNDD);
  mpfr_sub(dm_hi.v, b.phi_hi.v, m_lo.v, MPFR_RNDU);
  mpfr_mul_2ui(c2_lo.v, d_lo.v, 1, MPFR_RNDD);
  mpfr_mul_2ui(t.v, dm_hi.v, 2, MPFR_RNDU);
  mpfr_sub(c2_lo.v, c2_lo.v, t.v, MPFR_RNDD);
  mpfr_mul_2ui(c2_hi.v, d_hi.v, 1, MPFR_RNDU);
  mpfr_mul_2ui(t.v, dm_lo.v, 2, MPFR_RNDD);
  mpfr_sub(c2_hi.v, c2_hi.v, t.v, MPFR_RNDU);
  mpfr_mul_2ui(c1_lo.v, dm_lo.v, 2, MPFR_RNDD);
  mpfr_sub(c1_lo.v, c1_lo.v, d_hi.v, MPFR_RNDD);
  mpfr_mul_2ui(c1_hi.v, dm_hi.v, 2, MPFR_RNDU);
  mpfr_sub(c1_hi.v, c1_hi.v, d_lo.v, MPFR_RNDU);
  // Convex form Q = phi_a + D1 t + D2 t^2:  D1 = 4(phi_m - phi_a) - (phi_b - phi_a),
  // D2 = 2(phi_b - phi_a) - 4(phi_m - phi_a) = -C2.
  Mp ea_lo, ea_hi, d1_lo, d1_hi, d2_lo, d2_hi;
  mpfr_sub(ea_lo.v, m_lo.v, a.phi_hi.v, MPFR_RNDD);
  mpfr_sub(ea_hi.v, m_hi.v, a.phi_lo.v, MPFR_RNDU);
  mpfr_mul_2ui(d1_lo.v, ea_lo.v, 2, MPFR_RNDD);
  mpfr_sub(d1_lo.v, d1_lo.v, d_hi.v, MPFR_RNDD);
  mpfr_mul_2ui(d1_hi.v, ea_hi.v, 2, MPFR_RNDU);
  mpfr_sub(d1_hi.v, d1_hi.v, d_lo.v, MPFR_RNDU);
  mpfr_mul_2ui(d2_lo.v, d_lo.v, 1, MPFR_RNDD);
  mpfr_mul_2ui(t.v, ea_hi.v, 2, MPFR_RNDU);
  mpfr_sub(d2_lo.v, d2_lo.v, t.v, MPFR_RNDD);
  mpfr_mul_2ui(d2_hi.v, d_hi.v, 1, MPFR_RNDU);
  mpfr_mul_2ui(t.v, ea_lo.v, 2, MPFR_RNDD);
  mpfr_sub(d2_hi.v, d2_hi.v, t.v, MPFR_RNDU);
  if (fit) {
    // Concave pieces use the first form, convex pieces the mirrored one, so
    // the quadratic coefficient keeps its sign constraint without clipping.
    const double d2 = nonneg_mid(d2_lo, d2_hi);
    if (d2 > 0) c = {nonneg_mid(d1_lo, d1_hi), -d2};
    else c = {nonneg_mid(c1_lo, c1_hi), nonneg_mid(c2_lo, c2_hi)};
  }
  if (!(c.c1 >= 0 && std::isfinite(c.c1) && std::isfinite(c.c2))) return Verdict::refine;
  const bool convex = c.c2 < 0;

  Mp u, eta, w, e, k, rho, m3, lmax, delta, l1, l2, s_in;
  mpfr_set_ui_2exp(u.v, 1, -53, MPFR_RNDN);
  mpfr_set_ui_2exp(eta.v, 1, -1075, MPFR_RNDN);
  // |P - Q| <= |lambda_anchor - phi_anchor| + |coefficient differences|
  if (convex) {
    distance_to(c.c1, d1_lo, d1_hi, E);
    distance_to(-c.c2, d2_lo, d2_hi, t);
    mpfr_add(E.v, E.v, t.v, MPFR_RNDU);
    mpfr_add(E.v, E.v, a.error.v, MPFR_RNDU);
  } else {
    distance_to(c.c1, c1_lo, c1_hi, E);
    distance_to(c.c2, c2_lo, c2_hi, t);
    mpfr_add(E.v, E.v, t.v, MPFR_RNDU);
    mpfr_add(E.v, E.v, b.error.v, MPFR_RNDU);
  }
  // |Q - phi| <= sup|phi'''|/6 * sqrt(3)/36 * w^3
  o.third_sup(la, lb, m3);
  mpfr_sub(w.v, lb.v, la.v, MPFR_RNDU);
  mpfr_pow_ui(t.v, w.v, 3, MPFR_RNDU);
  mpfr_mul(t.v, t.v, m3.v, MPFR_RNDU);
  mpfr_set_str(e.v, "0.0481126", 10, MPFR_RNDU);
  mpfr_mul(t.v, t.v, e.v, MPFR_RNDU);
  mpfr_div_ui(t.v, t.v, 6, MPFR_RNDU);
  mpfr_add(E.v, E.v, t.v, MPFR_RNDU);
  // clamp onto the stored node values
  mpfr_max(t.v, a.error.v, b.error.v, MPFR_RNDU);
  mpfr_add(E.v, E.v, t.v, MPFR_RNDU);
  // input: |L_hat - ell| <= u (max|L| + extra)(1 + 2u); sup |phi'| on the widened piece
  mpfr_set_d(lmax.v, std::max(std::fabs(a.L), std::fabs(b.L)), MPFR_RNDN);
  mpfr_add_d(lmax.v, lmax.v, opt.input_extra, MPFR_RNDU);
  mpfr_mul(delta.v, lmax.v, u.v, MPFR_RNDU);
  mpfr_mul_2ui(delta.v, delta.v, 1, MPFR_RNDU);
  mpfr_sub(l1.v, la.v, delta.v, MPFR_RNDD);
  mpfr_add(l2.v, lb.v, delta.v, MPFR_RNDU);
  if (mpfr_sgn(l2.v) >= 0) mpfr_set_d(l2.v, -0x1p-60, MPFR_RNDN);  // keys stay below 1
  if (mpfr_cmp(l2.v, lb.v) < 0) mpfr_set(l2.v, lb.v, MPFR_RNDN);
  o.slope_sup(l1, l2, s_in);
  mpfr_mul(t.v, s_in.v, u.v, MPFR_RNDU);
  mpfr_mul(t.v, t.v, lmax.v, MPFR_RNDU);
  mpfr_set_ui(e.v, 1, MPFR_RNDN);
  mpfr_add(e.v, e.v, u.v, MPFR_RNDU);
  mpfr_add(e.v, e.v, u.v, MPFR_RNDU);
  mpfr_mul(t.v, t.v, e.v, MPFR_RNDU);
  mpfr_add(E.v, E.v, t.v, MPFR_RNDU);
  // evaluation of the stored quadratic (either form: six roundings, K = c1 + |c2|)
  mpfr_set_d(k.v, c.c1, MPFR_RNDN);
  mpfr_add_d(k.v, k.v, std::fabs(c.c2), MPFR_RNDU);
  mpfr_add_ui(rho.v, u.v, 1, MPFR_RNDU);
  mpfr_sqr(rho.v, rho.v, MPFR_RNDU);
  mpfr_ui_sub(t.v, 1, u.v, MPFR_RNDD);
  mpfr_div(rho.v, rho.v, t.v, MPFR_RNDU);
  mpfr_sqr(e.v, rho.v, MPFR_RNDU);
  mpfr_add_ui(t.v, u.v, 1, MPFR_RNDU);
  mpfr_pow_ui(t.v, t.v, 3, MPFR_RNDU);
  mpfr_mul(e.v, e.v, t.v, MPFR_RNDU);
  mpfr_sub_ui(e.v, e.v, 1, MPFR_RNDU);
  mpfr_mul(e.v, e.v, k.v, MPFR_RNDU);
  mpfr_add(E.v, E.v, e.v, MPFR_RNDU);
  mpfr_set_d(t.v, std::max(std::fabs(a.lambda), std::fabs(b.lambda)), MPFR_RNDN);
  mpfr_add(t.v, t.v, k.v, MPFR_RNDU);
  mpfr_mul(t.v, t.v, u.v, MPFR_RNDU);
  mpfr_add_ui(e.v, u.v, 1, MPFR_RNDU);
  mpfr_mul(t.v, t.v, e.v, MPFR_RNDU);
  mpfr_add(E.v, E.v, t.v, MPFR_RNDU);
  mpfr_add_ui(t.v, k.v, 1, MPFR_RNDU);
  mpfr_mul(t.v, t.v, eta.v, MPFR_RNDU);
  mpfr_mul_2ui(t.v, t.v, 2, MPFR_RNDU);
  mpfr_add(E.v, E.v, t.v, MPFR_RNDU);
  return Verdict::certified;
}

// Relative error of the returned CDF value from the log error E.
//   direct:     F = cr_exp(r)                    -> (1+u) e^E - 1
//   complement: F = -cr_expm1(r), r ~ log(1-F)   -> ratio (e^E - 1)(1+u) + u,
//               ratio >= sup (1-F)/F on the region.
inline void relative_from_log_error(const Mp& E, bool complement, double ratio, Mp& out) {
  Mp u, t;
  mpfr_set_ui_2exp(u.v, 1, -53, MPFR_RNDN);
  mpfr_exp(out.v, E.v, MPFR_RNDU);
  if (!complement) {
    mpfr_add_ui(t.v, u.v, 1, MPFR_RNDU);
    mpfr_mul(out.v, out.v, t.v, MPFR_RNDU);
    mpfr_sub_ui(out.v, out.v, 1, MPFR_RNDU);
    return;
  }
  mpfr_sub_ui(out.v, out.v, 1, MPFR_RNDU);
  mpfr_mul_d(out.v, out.v, ratio, MPFR_RNDU);
  mpfr_add_ui(t.v, u.v, 1, MPFR_RNDU);
  mpfr_mul(out.v, out.v, t.v, MPFR_RNDU);
  mpfr_add(out.v, out.v, u.v, MPFR_RNDU);
}

struct Spec {
  Options options;
  bool complement = false;
  double ratio = 1.0;
};

template <class O>
void split(const O& o, const Node& a, const Node& b, std::vector<LogQuadNode>& out, const Mp& target,
           const Spec& spec, std::uint64_t& points, int depth = 0) {
  Mp E, rel;
  Coefficients c;
  const Verdict v = piece_bound(o, a, b, c, true, E, spec.options);
  bool accept = v == Verdict::monotone_only;
  if (v == Verdict::certified) {
    relative_from_log_error(E, spec.complement, spec.ratio, rel);
    accept = mpfr_cmp(rel.v, target.v) <= 0;
  }
  if (accept) {
    out.push_back({a.key, a.L, a.lambda, c.c1, c.c2});
    require(out.size() <= 20000000, "table memory budget exceeded");
    return;
  }
  double km = cr_exp(a.L + (b.L - a.L) * 0.5);
  if (!(a.key < km && km < b.key)) km = a.key + (b.key - a.key) * 0.5;
  require(depth < 200 && a.key < km && km < b.key, "cannot subdivide interval further");
  const Node m = make_node(o, km);
  ++points;
  require(a.L < m.L && m.L < b.L, "log of the midpoint is not strictly inside");
  split(o, a, m, out, target, spec, points, depth + 1);
  split(o, m, b, out, target, spec, points, depth + 1);
}

template <class O>
std::vector<LogQuadNode> generate(const O& o, double first, double last, const Spec& spec, double target_value,
                                  std::uint64_t& points) {
  Mp target;
  mpfr_set_d(target.v, target_value, MPFR_RNDD);
  std::vector<LogQuadNode> nodes;
  const Node a = make_node(o, first), b = make_node(o, last);
  points += 2;
  split(o, a, b, nodes, target, spec, points);
  nodes.push_back({b.key, b.L, b.lambda, 0.0, 0.0});
  return nodes;
}

struct Verification {
  double worst = 0;  // largest certified relative error
  std::uint64_t certified = 0, monotone_only = 0;
  double first_certified_key = 0;
  Mp last_error;  // |lambda - phi| at the last node
};

// Recomputes every enclosure and bound for stored nodes; throws on failure.
template <class O>
Verification verify(const O& o, const std::vector<LogQuadNode>& nodes, const Spec& spec, double threshold) {
  Verification result;
  Mp worst, E, rel;
  mpfr_set_ui(worst.v, 0, MPFR_RNDN);
  Node prev = make_node(o, nodes[0].x, &nodes[0].log_value);
  require(prev.L == nodes[0].log_x, "stored log key mismatch");
  bool seen_certified = false;
  for (std::size_t i = 1; i < nodes.size(); ++i) {
    Node next = make_node(o, nodes[i].x, &nodes[i].log_value);
    require(next.L == nodes[i].log_x, "stored log key mismatch");
    Coefficients c{nodes[i - 1].c1, nodes[i - 1].c2};
    const Verdict v = piece_bound(o, prev, next, c, false, E, spec.options);
    require(v != Verdict::refine, "structural premise failed in verification");
    if (v == Verdict::certified) {
      relative_from_log_error(E, spec.complement, spec.ratio, rel);
      require(mpfr_get_d(rel.v, MPFR_RNDU) <= threshold, "relative error certificate failed");
      mpfr_max(worst.v, worst.v, rel.v, MPFR_RNDU);
      if (!seen_certified) result.first_certified_key = prev.key;
      seen_certified = true;
      ++result.certified;
    } else {
      require(!seen_certified, "a monotone-only piece follows a certified piece");
      ++result.monotone_only;
    }
    prev = next;
  }
  result.worst = mpfr_get_d(worst.v, MPFR_RNDU);
  result.last_error = prev.error;
  return result;
}

}  // namespace logquad
