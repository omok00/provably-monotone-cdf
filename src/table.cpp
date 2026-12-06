#include "table.hpp"

#include <algorithm>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <cstring>
#include <fstream>
#include <limits>
#include <stdexcept>

#ifdef __FAST_MATH__
#error "Monotonicity and error certificates require fast-math to be disabled"
#endif

namespace monotone_cdf {
namespace {
constexpr char magic[8] = {'M','C','D','F','0','0','0','1'};
static_assert(sizeof(double) == 8 && std::numeric_limits<double>::digits == 53
              && std::numeric_limits<double>::is_iec559, "binary64 required");
static_assert(sizeof(Node) == 16, "unexpected Node layout");
static_assert(FLT_EVAL_METHOD == 0, "binary64 expressions must not use excess precision");
void require(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}
}

void check_fp_environment() {
  require(std::fegetround() == FE_TONEAREST, "round-to-nearest required");
  volatile double minimum = std::numeric_limits<double>::min();
  volatile double half = 0.5;
  volatile double subnormal = std::numeric_limits<double>::denorm_min();
  volatile double two = 2.0;
  require(minimum * half > 0.0 && subnormal * two > subnormal,
          "gradual underflow required (disable FTZ/DAZ)");
  const std::uint64_t one = 1;
  require(*reinterpret_cast<const unsigned char*>(&one) == 1,
          "table file format requires a little-endian host");
}

CdfTable::CdfTable(Distribution distribution, std::vector<Node> nodes)
    : distribution_(distribution), nodes_(std::move(nodes)) {
  check_fp_environment();
  require(nodes_.size() >= 2, "table must have at least two nodes");
  for (std::size_t i = 0; i < nodes_.size(); ++i) {
    require(std::isfinite(nodes_[i].x) && std::isfinite(nodes_[i].value)
            && nodes_[i].value >= 0.0 && nodes_[i].value <= 1.0,
            "invalid table node");
    if (i) {
      const double width = nodes_[i].x - nodes_[i-1].x;
      require(nodes_[i-1].x < nodes_[i].x && std::isfinite(width) && width > 0
              && nodes_[i-1].value <= nodes_[i].value,
              "table nodes must be ordered with finite positive widths");
    }
  }
  if (distribution_ == Distribution::poisson4) {
    require(nodes_.size() == 41, "Poisson(4) requires 41 nodes");
    for (std::size_t i = 0; i < nodes_.size(); ++i)
      require(nodes_[i].x == static_cast<double>(i), "invalid Poisson support");
  } else {
    require(distribution_ == Distribution::normal || distribution_ == Distribution::gamma2,
            "unknown distribution identifier");
  }
}

CdfTable CdfTable::load(const std::string& path) {
  std::ifstream input(path, std::ios::binary);
  require(static_cast<bool>(input), "could not open table");
  char signature[8];
  std::uint64_t kind = 0, count = 0;
  input.read(signature, 8);
  input.read(reinterpret_cast<char*>(&kind), 8);
  input.read(reinterpret_cast<char*>(&count), 8);
  require(input && std::memcmp(signature, magic, 8) == 0 && count >= 2
          && count <= 4000000, "invalid table header");
  std::vector<Node> nodes(static_cast<std::size_t>(count));
  input.read(reinterpret_cast<char*>(nodes.data()),
             static_cast<std::streamsize>(nodes.size() * sizeof(Node)));
  require(input && input.peek() == std::char_traits<char>::eof(),
          "truncated table or trailing bytes");
  return CdfTable(static_cast<Distribution>(kind), std::move(nodes));
}

void CdfTable::save(const std::string& path) const {
  std::ofstream output(path, std::ios::binary | std::ios::trunc);
  require(static_cast<bool>(output), "could not create table");
  const auto kind = static_cast<std::uint64_t>(distribution_);
  const auto count = static_cast<std::uint64_t>(nodes_.size());
  output.write(magic, 8);
  output.write(reinterpret_cast<const char*>(&kind), 8);
  output.write(reinterpret_cast<const char*>(&count), 8);
  output.write(reinterpret_cast<const char*>(nodes_.data()),
               static_cast<std::streamsize>(nodes_.size() * sizeof(Node)));
  require(static_cast<bool>(output), "table write failed");
}

double CdfTable::operator()(double x) const {
  if (std::isnan(x)) return std::numeric_limits<double>::quiet_NaN();
  if (x < nodes_.front().x) return 0.0;
  if (x >= nodes_.back().x) return 1.0;
  if (distribution_ == Distribution::poisson4)
    return nodes_[static_cast<std::size_t>(x)].value;  // floor(x) for 0 <= x < 40
  const auto right = std::upper_bound(nodes_.begin(), nodes_.end(), x,
    [](double input, const Node& node) { return input < node.x; });
  const Node& a = *(right - 1);
  const Node& b = *right;
  const double width = b.x - a.x;
  const double difference = b.value - a.value;
  const double offset = x - a.x;
  const double t = offset / width;
  const double increment = difference * t;
  const double result = a.value + increment;
  return std::min(b.value, std::max(a.value, result));
}

}  // namespace monotone_cdf
