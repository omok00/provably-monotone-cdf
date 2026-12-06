#pragma once
// Monotone CDF evaluator with a power-law head and a linear-interpolation body.
//
//   F(x) = 0                                  x <= 0 (and -inf)
//          min(c * cr_pow(x, a), v_0)          0 < x < x_0
//          linear interpolation of the nodes   x_0 <= x < x_end
//          1                                   x >= x_end (and +inf)
//
// Monotonicity on all non-NaN binary64 inputs (round-to-nearest, no FP
// contraction, correctly rounded cr_pow):
//   * head: cr_pow(x, a) with a > 0 is nondecreasing in x >= 0, multiplying by
//     c > 0 and min with the constant v_0 preserve order, and every head value
//     is <= v_0;
//   * body: the interpolation below is exactly the evaluation order proved
//     monotone in docs/TABLE_PROOF.md, clamped to [v_i, v_{i+1}], with
//     v_0 <= v_1 <= ... <= v_n <= 1 (checked on load);
//   * the four pieces meet in order: 0 <= head <= v_0 <= body <= v_n <= 1.
// Accuracy is a separate certificate produced by param-table-tool.
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

extern "C" double cr_pow(double, double);

namespace monotone_cdf {

struct TableNode {
  double x, value;
};

class PowerHeadTable {
 public:
  PowerHeadTable(double coefficient, double exponent, std::vector<TableNode> nodes)
      : coefficient_(coefficient), exponent_(exponent), nodes_(std::move(nodes)) {
    auto require = [](bool ok, const char* m) { if (!ok) throw std::runtime_error(m); };
    require(coefficient_ > 0 && coefficient_ <= 1.7976931348623157e308, "invalid head coefficient");
    require(exponent_ > 0 && exponent_ <= 1.7976931348623157e308, "invalid head exponent");
    require(nodes_.size() >= 2 && nodes_.front().x > 0, "invalid node count or start");
    for (std::size_t i = 0; i < nodes_.size(); ++i) {
      require(nodes_[i].value >= 0 && nodes_[i].value <= 1, "node value outside [0,1]");
      if (i) {
        const double width = nodes_[i].x - nodes_[i - 1].x;
        require(nodes_[i - 1].x < nodes_[i].x && width > 0 && width <= 1.7976931348623157e308,
                "nodes must be strictly increasing with finite widths");
        require(nodes_[i - 1].value <= nodes_[i].value, "node values must be nondecreasing");
      }
    }
  }

  double operator()(double x) const {
    if (x != x) return x;
    if (x <= 0) return 0.0;
    const TableNode& first = nodes_.front();
    if (x < first.x) {
      const double head = coefficient_ * cr_pow(x, exponent_);
      return head < first.value ? head : first.value;
    }
    if (x >= nodes_.back().x) return 1.0;
    const auto right = std::upper_bound(nodes_.begin(), nodes_.end(), x,
                                        [](double input, const TableNode& node) { return input < node.x; });
    const TableNode& a = *(right - 1);
    const TableNode& b = *right;
    const double width = b.x - a.x;
    const double difference = b.value - a.value;
    const double offset = x - a.x;
    const double t = offset / width;
    const double increment = difference * t;
    const double result = a.value + increment;
    return std::min(b.value, std::max(a.value, result));
  }

  double coefficient() const { return coefficient_; }
  double exponent() const { return exponent_; }
  const std::vector<TableNode>& nodes() const { return nodes_; }

  // File: "PHTABLE1", coefficient, exponent, count, then count (x, value) pairs.
  void save(const std::string& path) const {
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    const std::uint64_t count = nodes_.size();
    out.write("PHTABLE1", 8);
    out.write(reinterpret_cast<const char*>(&coefficient_), 8);
    out.write(reinterpret_cast<const char*>(&exponent_), 8);
    out.write(reinterpret_cast<const char*>(&count), 8);
    out.write(reinterpret_cast<const char*>(nodes_.data()), static_cast<std::streamsize>(count * 16));
    if (!out) throw std::runtime_error("table write failed");
  }
  static PowerHeadTable load(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    char magic[8];
    double c = 0, a = 0;
    std::uint64_t count = 0;
    in.read(magic, 8);
    in.read(reinterpret_cast<char*>(&c), 8);
    in.read(reinterpret_cast<char*>(&a), 8);
    in.read(reinterpret_cast<char*>(&count), 8);
    if (!in || std::memcmp(magic, "PHTABLE1", 8) != 0 || count < 2 || count > 50000000)
      throw std::runtime_error("invalid table header");
    std::vector<TableNode> nodes(static_cast<std::size_t>(count));
    in.read(reinterpret_cast<char*>(nodes.data()), static_cast<std::streamsize>(count * 16));
    if (!in || in.peek() != std::char_traits<char>::eof()) throw std::runtime_error("truncated table");
    return PowerHeadTable(c, a, std::move(nodes));
  }

 private:
  double coefficient_, exponent_;
  std::vector<TableNode> nodes_;
};

}  // namespace monotone_cdf
