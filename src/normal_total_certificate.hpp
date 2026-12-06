// Generated after certificate checks; template tests do not assert global totality.
// Complete coverage: True; coverage SHA-256: 3d1ede301ef5cc3928ae6799e6c3d1fc723c97834195debe6b83540f9d79c130
// Requires the documented binary64/MPFR execution environment and unchanged exponent range.
#pragma once
#include <array>
#include "normal_checked_with_tails.hpp"
namespace monotone_cdf {
namespace normal_complete_detail {
struct Point {std::uint64_t input,value;};
inline constexpr std::array<Point,0> hard_points{{
}};
}
inline double normal_cdf_rn(double x) {
  double value;if(normal_tail_certified(x,value))return value;
  std::uint64_t raw;std::memcpy(&raw,&x,8);
  const auto& points=normal_complete_detail::hard_points;
  std::size_t lo=0,hi=points.size();
  while(lo<hi){const auto mid=lo+(hi-lo)/2;if(points[mid].input<raw)lo=mid+1;else hi=mid;}
  if(lo<points.size()&&points[lo].input==raw){std::memcpy(&value,&points[lo].value,8);return value;}
  NormalRoundOptions options;options.use_core=false;
  options.initial_precision=options.maximum_precision=256;
  return normal_round_checked(x,options).value;
}
} // namespace monotone_cdf
