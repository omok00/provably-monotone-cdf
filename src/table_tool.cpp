#include "cdf.hpp"
#include "table.hpp"
#include <mpfr.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using monotone_cdf::CdfTable;
using monotone_cdf::Distribution;
using monotone_cdf::Node;
constexpr mpfr_prec_t precision = 256;
struct Mp {
  mpfr_t v;
  Mp() { mpfr_init2(v, precision); }
  ~Mp() { mpfr_clear(v); }
  Mp(const Mp& other) { mpfr_init2(v, precision); mpfr_set(v, other.v, MPFR_RNDN); }
  Mp& operator=(const Mp&) = delete;
};
void require(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}
struct Point {
  Node node;
  Mp lower, upper;
};

class Oracle {
 public:
  explicit Oracle(Distribution kind) : kind_(kind) {
    Mp two, pi;
    mpfr_set_ui(two.v, 2, MPFR_RNDN);
    mpfr_sqrt(root_lower_.v, two.v, MPFR_RNDD);
    mpfr_sqrt(root_upper_.v, two.v, MPFR_RNDU);
    mpfr_const_pi(pi.v, MPFR_RNDD);
    mpfr_mul_ui(pi.v, pi.v, 2, MPFR_RNDD);
    mpfr_sqrt(pi.v, pi.v, MPFR_RNDD);
    mpfr_ui_div(density_upper_.v, 1, pi.v, MPFR_RNDU);
  }

  Point point(double x) const {
    Point result;
    result.node.x = x;
    Mp input, zl, zu, el, eu, factor;
    mpfr_set_d(input.v, -x, MPFR_RNDN);
    if (kind_ == Distribution::normal) {
      mpfr_div(zl.v, input.v, x <= 0 ? root_upper_.v : root_lower_.v, MPFR_RNDD);
      mpfr_div(zu.v, input.v, x <= 0 ? root_lower_.v : root_upper_.v, MPFR_RNDU);
      mpfr_erfc(result.lower.v, zu.v, MPFR_RNDD);
      mpfr_erfc(result.upper.v, zl.v, MPFR_RNDU);
      mpfr_div_2ui(result.lower.v, result.lower.v, 1, MPFR_RNDD);
      mpfr_div_2ui(result.upper.v, result.upper.v, 1, MPFR_RNDU);
    } else if (kind_ == Distribution::gamma2) {
      mpfr_exp(el.v, input.v, MPFR_RNDD);
      mpfr_exp(eu.v, input.v, MPFR_RNDU);
      mpfr_set_d(factor.v, x, MPFR_RNDN);
      require(mpfr_add_ui(factor.v, factor.v, 1, MPFR_RNDN) == 0,
              "Gamma factor not exact at certificate precision");
      mpfr_mul(el.v, el.v, factor.v, MPFR_RNDD);
      mpfr_mul(eu.v, eu.v, factor.v, MPFR_RNDU);
      mpfr_ui_sub(result.lower.v, 1, eu.v, MPFR_RNDD);
      mpfr_ui_sub(result.upper.v, 1, el.v, MPFR_RNDU);
    } else {
      Mp term_lower, term_upper, sum_lower, sum_upper;
      mpfr_set_si(input.v, -4, MPFR_RNDN);
      mpfr_exp(el.v, input.v, MPFR_RNDD);
      mpfr_exp(eu.v, input.v, MPFR_RNDU);
      mpfr_set_ui(term_lower.v, 1, MPFR_RNDN);
      mpfr_set_ui(term_upper.v, 1, MPFR_RNDN);
      mpfr_set_ui(sum_lower.v, 1, MPFR_RNDN);
      mpfr_set_ui(sum_upper.v, 1, MPFR_RNDN);
      for (int k = 1; k <= static_cast<int>(x); ++k) {
        mpfr_mul_ui(term_lower.v, term_lower.v, 4, MPFR_RNDD);
        mpfr_div_ui(term_lower.v, term_lower.v, k, MPFR_RNDD);
        mpfr_mul_ui(term_upper.v, term_upper.v, 4, MPFR_RNDU);
        mpfr_div_ui(term_upper.v, term_upper.v, k, MPFR_RNDU);
        mpfr_add(sum_lower.v, sum_lower.v, term_lower.v, MPFR_RNDD);
        mpfr_add(sum_upper.v, sum_upper.v, term_upper.v, MPFR_RNDU);
      }
      mpfr_mul(result.lower.v, el.v, sum_lower.v, MPFR_RNDD);
      mpfr_mul(result.upper.v, eu.v, sum_upper.v, MPFR_RNDU);
    }
    const double left = mpfr_get_d(result.lower.v, MPFR_RNDN);
    const double right = mpfr_get_d(result.upper.v, MPFR_RNDN);
    require(left == right, "endpoint rounding interval did not close");
    require(left > 0 && left <= 1, "endpoint CDF outside (0,1]");
    result.node.value = left;
    return result;
  }

  void curvature(double a, double b, Mp& upper) const {
    Mp left, right, radius, exponent;
    if (kind_ == Distribution::normal) {
      const double nearest = a <= 0 && b >= 0 ? 0 : std::min(std::abs(a), std::abs(b));
      mpfr_set_d(radius.v, std::max(std::abs(a), std::abs(b)), MPFR_RNDN);
      mpfr_set_d(exponent.v, nearest, MPFR_RNDN);
      mpfr_sqr(exponent.v, exponent.v, MPFR_RNDD);
      mpfr_div_2ui(exponent.v, exponent.v, 1, MPFR_RNDD);
      mpfr_neg(exponent.v, exponent.v, MPFR_RNDN);
      mpfr_exp(upper.v, exponent.v, MPFR_RNDU);
      mpfr_mul(upper.v, upper.v, density_upper_.v, MPFR_RNDU);
      mpfr_mul(upper.v, upper.v, radius.v, MPFR_RNDU);
    } else {
      mpfr_set_d(left.v, a, MPFR_RNDN);
      mpfr_set_d(right.v, b, MPFR_RNDN);
      mpfr_ui_sub(left.v, 1, left.v, MPFR_RNDA);
      mpfr_ui_sub(right.v, 1, right.v, MPFR_RNDA);
      mpfr_abs(left.v, left.v, MPFR_RNDU);
      mpfr_abs(right.v, right.v, MPFR_RNDU);
      mpfr_max(radius.v, left.v, right.v, MPFR_RNDU);
      mpfr_set_d(exponent.v, -a, MPFR_RNDN);
      mpfr_exp(upper.v, exponent.v, MPFR_RNDU);
      mpfr_mul(upper.v, upper.v, radius.v, MPFR_RNDU);
    }
  }
 private:
  Distribution kind_;
  Mp root_lower_, root_upper_, density_upper_;
};

void endpoint_error(const Point& p, Mp& error) {
  Mp value, other;
  mpfr_set_d(value.v, p.node.value, MPFR_RNDN);
  mpfr_sub(error.v, value.v, p.lower.v, MPFR_RNDA);
  mpfr_abs(error.v, error.v, MPFR_RNDU);
  mpfr_sub(other.v, value.v, p.upper.v, MPFR_RNDA);
  mpfr_abs(other.v, other.v, MPFR_RNDU);
  mpfr_max(error.v, error.v, other.v, MPFR_RNDU);
}

bool interval_bound(const Oracle& oracle, const Point& a, const Point& b, Mp& bound) {
  if (!(a.node.value <= b.node.value && b.node.value <= 2*a.node.value)) return false;
  Mp ax, bx, av, bv, h, d;
  mpfr_set_d(ax.v, a.node.x, MPFR_RNDN);
  mpfr_set_d(bx.v, b.node.x, MPFR_RNDN);
  mpfr_set_d(av.v, a.node.value, MPFR_RNDN);
  mpfr_set_d(bv.v, b.node.value, MPFR_RNDN);
  if (mpfr_sub(h.v, bx.v, ax.v, MPFR_RNDN) != 0
      || mpfr_cmp_d(h.v, b.node.x - a.node.x) != 0
      || mpfr_sub(d.v, bv.v, av.v, MPFR_RNDN) != 0
      || mpfr_cmp_d(d.v, b.node.value - a.node.value) != 0) return false;
  if (mpfr_sgn(h.v) <= 0 || mpfr_sgn(a.lower.v) <= 0) return false;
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

void split(const Oracle& oracle, const Point& a, const Point& b,
           std::vector<Node>& nodes, const Mp& target, int depth = 0) {
  Mp bound;
  if (interval_bound(oracle, a, b, bound) && mpfr_cmp(bound.v, target.v) <= 0) {
    nodes.push_back(a.node);
    if (nodes.size() % 100000 == 0) std::cout << "generated " << nodes.size() << " intervals\n" << std::flush;
    require(nodes.size() <= 3999999, "table memory budget exceeded");
    return;
  }
  const double midpoint = a.node.x + (b.node.x - a.node.x)*0.5;
  require(depth < 60 && a.node.x < midpoint && midpoint < b.node.x,
          "cannot subdivide interval further");
  const Point middle = oracle.point(midpoint);
  split(oracle, a, middle, nodes, target, depth+1);
  split(oracle, middle, b, nodes, target, depth+1);
}

struct Certificate {
  std::size_t intervals = 0;
  double bound = 0, tail_bound = 0;
};

Certificate verify(const CdfTable& table) {
  Oracle oracle(table.distribution());
  const auto& nodes = table.nodes();
  const bool discrete = table.distribution() == Distribution::poisson4;
  require(nodes.front().x == (table.distribution() == Distribution::normal ? -10.0 : discrete ? 0.0 : 0.01)
          && nodes.back().x == (table.distribution() == Distribution::normal ? 8.0 : discrete ? 40.0 : 30.0),
          "unexpected accuracy domain");
  Mp threshold, bound, worst;
  require(mpfr_set_str(threshold.v, "1e-9", 10, MPFR_RNDD) == 0, "threshold parse failed");
  mpfr_set_zero(worst.v, 1);
  Point previous = oracle.point(nodes.front().x);
  require(previous.node.value == nodes.front().value, "incorrect first endpoint");
  for (std::size_t i = 1; i < nodes.size(); ++i) {
    Point next = oracle.point(nodes[i].x);
    require(next.node.value == nodes[i].value, "incorrect endpoint value");
    if (!discrete) {
      require(interval_bound(oracle, previous, next, bound), "interval structural certificate failed");
      require(mpfr_cmp(bound.v, threshold.v) <= 0, "relative error certificate failed");
      mpfr_max(worst.v, worst.v, bound.v, MPFR_RNDU);
    }
    mpfr_set(previous.lower.v, next.lower.v, MPFR_RNDN);
    mpfr_set(previous.upper.v, next.upper.v, MPFR_RNDN);
    previous.node = next.node;
    if (i % 100000 == 0) std::cout << "verified " << i << " intervals\n" << std::flush;
  }
  if (discrete) mpfr_set_ui_2exp(worst.v, 1, -53, MPFR_RNDN);
  // Relative error of right saturation is Q(b)/F(b).
  mpfr_ui_sub(bound.v, 1, previous.lower.v, MPFR_RNDU);
  mpfr_div(bound.v, bound.v, previous.lower.v, MPFR_RNDU);
  require(mpfr_cmp(bound.v, threshold.v) <= 0, "right saturation certificate failed");
  return {nodes.size()-1, mpfr_get_d(worst.v, MPFR_RNDU), mpfr_get_d(bound.v, MPFR_RNDU)};
}

const char* name(Distribution kind) {
  return kind == Distribution::normal ? "normal" : kind == Distribution::gamma2 ? "gamma2" : "poisson4";
}

void write_certificate(const std::filesystem::path& dir, Distribution kind, const Certificate& cert) {
  std::ofstream out(dir / (std::string(name(kind)) + ".certificate.json"));
  out << std::setprecision(17)
      << "{\n  \"distribution\": \"" << name(kind) << "\",\n"
      << "  \"mpfr_version\": \"" << mpfr_get_version() << "\",\n"
      << "  \"precision_bits\": " << precision << ",\n"
      << "  \"intervals\": " << cert.intervals << ",\n"
      << "  \"interior_relative_error_upper\": " << cert.bound << ",\n"
      << "  \"right_saturation_relative_error_upper\": " << cert.tail_bound << "\n}\n";
  require(static_cast<bool>(out), "certificate write failed");
}
}

int main(int argc, char** argv) {
  try {
    require(argc == 3, "usage: table-tool generate|verify <directory>");
    const std::string mode = argv[1];
    require(mode == "generate" || mode == "verify", "unknown mode");
    const std::filesystem::path directory = argv[2];
    if (mode == "generate") std::filesystem::create_directories(directory);
    for (Distribution kind : {Distribution::normal, Distribution::gamma2, Distribution::poisson4}) {
      const auto path = directory / (std::string(name(kind)) + ".mcdf");
      if (mode == "generate") {
        std::vector<Node> nodes;
        if (kind == Distribution::poisson4) {
          Oracle oracle(kind);
          for (int k = 0; k <= 40; ++k) nodes.push_back(oracle.point(k).node);
        } else {
          Oracle oracle(kind);
          Point a = oracle.point(kind == Distribution::normal ? -10.0 : 0.01);
          Point b = oracle.point(kind == Distribution::normal ? 8.0 : 30.0);
          Mp target;
          mpfr_set_str(target.v, "8e-10", 10, MPFR_RNDD);
          split(oracle, a, b, nodes, target);
          nodes.push_back(b.node);
        }
        CdfTable(kind, std::move(nodes)).save(path.string());
      }
      // Read the serialized artifact again; do not trust generator statistics.
      const CdfTable table = CdfTable::load(path.string());
      const Certificate cert = verify(table);
      write_certificate(directory, kind, cert);
      std::cout << std::setprecision(17) << name(kind) << ": CERTIFIED "
                << cert.intervals << " intervals, relative error <= " << cert.bound
                << ", saturation <= " << cert.tail_bound << '\n' << std::flush;
    }
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "error: " << error.what() << '\n';
    return 1;
  }
}
