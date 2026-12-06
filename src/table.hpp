#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace monotone_cdf {

enum class Distribution : std::uint64_t { normal = 1, gamma2 = 2, poisson4 = 3 };
struct Node { double x; double value; };
inline constexpr double normal_inverse_root_two = 0x1.6a09e667f3bcdp-1;
inline constexpr double poisson4_initial_mass = 0x1.2c155b8213cf4p-6;

// Immutable, stateless binary64 evaluation. No MPFR is used by this class.
// Accuracy applies to a table that passed the certificate verifier.
class CdfTable {
 public:
  CdfTable(Distribution distribution, std::vector<Node> nodes);
  static CdfTable load(const std::string& path);
  void save(const std::string& path) const;
  double operator()(double x) const;
  const std::vector<Node>& nodes() const { return nodes_; }
  Distribution distribution() const { return distribution_; }
 private:
  Distribution distribution_;
  std::vector<Node> nodes_;
};

// Call before using the fast implementations; retain this FP environment.
void check_fp_environment();
double normal_core(double x);
double poisson4_positive_sum(double x);

}  // namespace monotone_cdf
