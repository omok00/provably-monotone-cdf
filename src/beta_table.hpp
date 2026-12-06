#pragma once
// Monotone beta CDF from two log-quadratic tables.
//
//   F(x) = 0                                   x <= 0
//          cr_exp(left.log_value(x))           0 < x < x_mid        (log I_x(a,b) in log x)
//          max(-cr_expm1(right.log_value(1-x)), v_mid)   x_mid <= x < 1
//                                                (log I_u(b,a) in log u, u = 1 - x, since
//                                                 I_x(a,b) = 1 - I_{1-x}(b,a))
//          1                                   x >= 1
//
// with v_mid = cr_exp(lambda of the left table's last node, at x_mid).
// Monotonicity on all non-NaN binary64 inputs: the left branch is the
// LogQuadTable argument and is <= v_mid; on the right, u = RN(1-x) is
// nonincreasing in x, right.log_value is nondecreasing in u, -cr_expm1 is
// nonincreasing in its argument, so the composition is nondecreasing in x,
// and max(., v_mid) >= v_mid joins the branches; -cr_expm1(r) <= 1 for r <= 0.
#include "loglog_table.hpp"

#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

extern "C" double cr_expm1(double);

namespace monotone_cdf {

class BetaLogQuadTable {
 public:
  BetaLogQuadTable(double a, double b, std::vector<LogQuadNode> left, std::vector<LogQuadNode> right)
      : a_(a), b_(b), left_(std::move(left)), right_(std::move(right)) {
    auto require = [](bool ok, const char* m) { if (!ok) throw std::runtime_error(m); };
    const auto& l = left_.nodes();
    const auto& r = right_.nodes();
    x_mid_ = l.back().x;
    require(l.front().x == 0x1p-1074 && x_mid_ < 1.0, "left table must cover (0, x_mid)");
    require(r.front().x <= 0x1p-53, "right table must start at or below 2^-53");
    require(r.back().x > 1.0 - x_mid_, "right table must extend beyond 1 - x_mid");
    v_mid_ = cr_exp(l.back().log_value);
  }
  double operator()(double x) const {
    if (x != x) return x;
    if (x <= 0) return 0.0;
    if (x >= 1) return 1.0;
    if (x < x_mid_) return cr_exp(left_.log_value(x));
    const double u = 1.0 - x;
    const double f = -cr_expm1(right_.log_value(u));
    return f < v_mid_ ? v_mid_ : f;
  }
  double a() const { return a_; }
  double b() const { return b_; }
  double x_mid() const { return x_mid_; }
  const LogQuadTable& left() const { return left_; }
  const LogQuadTable& right() const { return right_; }
  std::size_t bytes() const { return 32 + 40 * (left_.nodes().size() + right_.nodes().size()); }

  void save(const std::string& path) const {
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    const std::uint64_t nl = left_.nodes().size(), nr = right_.nodes().size();
    out.write("BQTABLE1", 8);
    out.write(reinterpret_cast<const char*>(&a_), 8);
    out.write(reinterpret_cast<const char*>(&b_), 8);
    out.write(reinterpret_cast<const char*>(&nl), 8);
    out.write(reinterpret_cast<const char*>(&nr), 8);
    out.write(reinterpret_cast<const char*>(left_.nodes().data()), static_cast<std::streamsize>(nl * 40));
    out.write(reinterpret_cast<const char*>(right_.nodes().data()), static_cast<std::streamsize>(nr * 40));
    if (!out) throw std::runtime_error("table write failed");
  }
  static BetaLogQuadTable load(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    char magic[8];
    double a = 0, b = 0;
    std::uint64_t nl = 0, nr = 0;
    in.read(magic, 8);
    in.read(reinterpret_cast<char*>(&a), 8);
    in.read(reinterpret_cast<char*>(&b), 8);
    in.read(reinterpret_cast<char*>(&nl), 8);
    in.read(reinterpret_cast<char*>(&nr), 8);
    if (!in || std::memcmp(magic, "BQTABLE1", 8) != 0 || nl < 2 || nr < 2 || nl > 50000000 || nr > 50000000)
      throw std::runtime_error("invalid table header");
    std::vector<LogQuadNode> l(static_cast<std::size_t>(nl)), r(static_cast<std::size_t>(nr));
    in.read(reinterpret_cast<char*>(l.data()), static_cast<std::streamsize>(nl * 40));
    in.read(reinterpret_cast<char*>(r.data()), static_cast<std::streamsize>(nr * 40));
    if (!in || in.peek() != std::char_traits<char>::eof()) throw std::runtime_error("truncated table");
    return BetaLogQuadTable(a, b, std::move(l), std::move(r));
  }

 private:
  double a_, b_, x_mid_ = 0, v_mid_ = 0;
  LogQuadTable left_, right_;
};

}  // namespace monotone_cdf
