#pragma once
#include "normal_checked.hpp"
#include "normal_tail_table.hpp"

namespace monotone_cdf {
// Certified on the entire two tails. Central inputs retain the checked
// evaluator's precision-budget exception; successful totality is not claimed.
inline NormalRoundResult normal_round_checked_with_tails(
    double x,NormalRoundOptions options={}) {
  double value;
  const bool valid=options.initial_precision>=53
      && options.initial_precision<=options.maximum_precision
      && options.maximum_precision<=65536;
  if(valid&&normal_tail_certified(x,value))
    return {value,NormalRoundPath::special,0,0};
  return normal_round_checked(x,options);
}
} // namespace monotone_cdf
