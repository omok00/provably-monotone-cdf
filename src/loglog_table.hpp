#pragma once
// Monotone CDF evaluator interpolating log F linearly in log x.
//
//   F(x) = 0                               x < x_0 (including x <= 0, -inf)
//          cr_exp(clamp(interp(cr_log x)))  x_0 <= x < x_n
//          1                               x >= x_n (and +inf)
//
// Node i stores x_i, L_i = cr_log(x_i) and lambda_i <= 0 (approximately
// log F(e^{L_i})).  Monotonicity on all non-NaN binary64 inputs follows from
// the variance rules: cr_log is nondecreasing; offset = L - L_i, t =
// offset/width (width > 0), increment = difference*t (difference >= 0),
// lambda_i + increment and the clamp to [lambda_i, lambda_{i+1}] are each
// nondecreasing; cr_exp is nondecreasing.  At x = x_{i+1} the next piece
// starts from t = 0, i.e. exactly cr_exp(lambda_{i+1}), which bounds every
// value of piece i from above.  0 <= cr_exp(.) <= cr_exp(0) = 1 joins the two
// constant ends.  The constructor checks every structural premise, including
// L_i == cr_log(x_i).  Accuracy is a separate certificate (loglog-table-tool).
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

extern "C" double cr_log(double);
extern "C" double cr_exp(double);

namespace monotone_cdf {

struct LogLogNode {
  double x, log_x, log_value;
};

class LogLogTable {
 public:
  explicit LogLogTable(std::vector<LogLogNode> nodes) : nodes_(std::move(nodes)) {
    auto require = [](bool ok, const char* m) { if (!ok) throw std::runtime_error(m); };
    require(nodes_.size() >= 2, "need at least two nodes");
    for (std::size_t i = 0; i < nodes_.size(); ++i) {
      const LogLogNode& n = nodes_[i];
      require(n.x > 0 && std::isfinite(n.x), "node inputs must be positive and finite");
      require(n.log_x == cr_log(n.x), "stored log_x differs from cr_log(x)");
      require(n.log_value <= 0 && std::isfinite(n.log_value), "log values must be finite and <= 0");
      if (i) {
        const LogLogNode& p = nodes_[i - 1];
        require(p.x < n.x && p.log_x < n.log_x, "nodes must be strictly increasing in x and log x");
        require(p.log_value <= n.log_value, "log values must be nondecreasing");
      }
    }
  }

  double operator()(double x) const {
    if (x != x) return x;
    if (x < nodes_.front().x) return 0.0;
    if (x >= nodes_.back().x) return 1.0;
    const auto right = std::upper_bound(nodes_.begin(), nodes_.end(), x,
                                        [](double input, const LogLogNode& node) { return input < node.x; });
    const LogLogNode& a = *(right - 1);
    const LogLogNode& b = *right;
    const double L = cr_log(x);
    const double width = b.log_x - a.log_x;
    const double difference = b.log_value - a.log_value;
    const double offset = L - a.log_x;
    const double t = offset / width;
    const double increment = difference * t;
    const double r = a.log_value + increment;
    const double clamped = std::min(b.log_value, std::max(a.log_value, r));
    return cr_exp(clamped);
  }

  const std::vector<LogLogNode>& nodes() const { return nodes_; }
  std::size_t bytes() const { return 16 + 24 * nodes_.size(); }

  void save(const std::string& path) const {
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    const std::uint64_t count = nodes_.size();
    out.write("LLTABLE1", 8);
    out.write(reinterpret_cast<const char*>(&count), 8);
    out.write(reinterpret_cast<const char*>(nodes_.data()), static_cast<std::streamsize>(count * 24));
    if (!out) throw std::runtime_error("table write failed");
  }
  static LogLogTable load(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    char magic[8];
    std::uint64_t count = 0;
    in.read(magic, 8);
    in.read(reinterpret_cast<char*>(&count), 8);
    if (!in || std::memcmp(magic, "LLTABLE1", 8) != 0 || count < 2 || count > 50000000)
      throw std::runtime_error("invalid table header");
    std::vector<LogLogNode> nodes(static_cast<std::size_t>(count));
    in.read(reinterpret_cast<char*>(nodes.data()), static_cast<std::streamsize>(count * 24));
    if (!in || in.peek() != std::char_traits<char>::eof()) throw std::runtime_error("truncated table");
    return LogLogTable(std::move(nodes));
  }

 private:
  std::vector<LogLogNode> nodes_;
};

// Same layout with a quadratic on each piece, written so that every operation
// has a fixed direction (the variance rules of docs/COMPOSITIONAL_MONOTONE_CDF.md):
//
//   v = (L_{i+1} - cr_log x) / width          nonincreasing in x, v >= 0
//   q = c1 + c2 * v                           nonincreasing, q >= 0 (c1, c2 >= 0)
//   r = lambda_{i+1} - v * q                  v, q >= 0 both nonincreasing => product
//                                             nonincreasing => r nondecreasing
//   F = cr_exp(clamp(r, lambda_i, lambda_{i+1}))
//
// The clamp to the stored node values joins consecutive pieces in order.
// A piece with c2 < 0 uses the mirrored (convex) form with d1 = c1, d2 = -c2:
//
//   t = (cr_log x - L_i) / width              nondecreasing, t >= 0
//   r = lambda_i + t * (d1 + d2 * t)          t, d1 + d2 t >= 0 both nondecreasing
//
// so every piece is nondecreasing whichever form it uses (c2 = -0.0 counts
// as the first form).
struct LogQuadNode {
  double x, log_x, log_value, c1, c2;  // c1, c2: piece from this node to the next
};

class LogQuadTable {
 public:
  explicit LogQuadTable(std::vector<LogQuadNode> nodes) : nodes_(std::move(nodes)) {
    auto require = [](bool ok, const char* m) { if (!ok) throw std::runtime_error(m); };
    require(nodes_.size() >= 2, "need at least two nodes");
    for (std::size_t i = 0; i < nodes_.size(); ++i) {
      const LogQuadNode& n = nodes_[i];
      require(n.x > 0 && std::isfinite(n.x), "node inputs must be positive and finite");
      require(n.log_x == cr_log(n.x), "stored log_x differs from cr_log(x)");
      require(n.log_value <= 0 && std::isfinite(n.log_value), "log values must be finite and <= 0");
      require(n.c1 >= 0 && std::isfinite(n.c1) && std::isfinite(n.c2),
              "coefficients must be finite with c1 >= 0");
      if (i) {
        const LogQuadNode& p = nodes_[i - 1];
        require(p.x < n.x && p.log_x < n.log_x, "nodes must be strictly increasing in x and log x");
        require(p.log_value <= n.log_value, "log values must be nondecreasing");
      }
    }
  }

  double operator()(double x) const {
    if (x != x) return x;
    if (x < nodes_.front().x) return 0.0;
    if (x >= nodes_.back().x) return 1.0;
    return cr_exp(log_value(x));
  }
  // The clamped piecewise quadratic itself; requires first.x <= x < last.x.
  // Nondecreasing in x, with values in [lambda_0, lambda_n].
  double log_value(double x) const {
    const auto right = std::upper_bound(nodes_.begin(), nodes_.end(), x,
                                        [](double input, const LogQuadNode& node) { return input < node.x; });
    const LogQuadNode& a = *(right - 1);
    const LogQuadNode& b = *right;
    const double L = cr_log(x);
    const double width = b.log_x - a.log_x;
    double r;
    if (a.c2 >= 0) {  // concave form, anchored at the right node
      const double distance = b.log_x - L;
      const double v = distance / width;
      const double inner = a.c2 * v;
      const double q = a.c1 + inner;
      const double product = v * q;
      r = b.log_value - product;
    } else {          // convex form, anchored at the left node
      const double offset = L - a.log_x;
      const double t = offset / width;
      const double inner = (-a.c2) * t;
      const double q = a.c1 + inner;
      const double product = t * q;
      r = a.log_value + product;
    }
    return std::min(b.log_value, std::max(a.log_value, r));
  }

  const std::vector<LogQuadNode>& nodes() const { return nodes_; }
  std::size_t bytes() const { return 16 + 40 * nodes_.size(); }

  void save(const std::string& path) const {
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    const std::uint64_t count = nodes_.size();
    out.write("LQTABLE1", 8);
    out.write(reinterpret_cast<const char*>(&count), 8);
    out.write(reinterpret_cast<const char*>(nodes_.data()), static_cast<std::streamsize>(count * 40));
    if (!out) throw std::runtime_error("table write failed");
  }
  static LogQuadTable load(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    char magic[8];
    std::uint64_t count = 0;
    in.read(magic, 8);
    in.read(reinterpret_cast<char*>(&count), 8);
    if (!in || std::memcmp(magic, "LQTABLE1", 8) != 0 || count < 2 || count > 50000000)
      throw std::runtime_error("invalid table header");
    std::vector<LogQuadNode> nodes(static_cast<std::size_t>(count));
    in.read(reinterpret_cast<char*>(nodes.data()), static_cast<std::streamsize>(count * 40));
    if (!in || in.peek() != std::char_traits<char>::eof()) throw std::runtime_error("truncated table");
    return LogQuadTable(std::move(nodes));
  }

 private:
  std::vector<LogQuadNode> nodes_;
};

}  // namespace monotone_cdf
