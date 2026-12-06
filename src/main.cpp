#include "cdf.hpp"

#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using Cdf = double (*)(double);

double parse_number(const char* text) {
  char* end = nullptr;
  errno = 0;
  const double value = std::strtod(text, &end);
  if (text == end || *end != '\0' || errno == ERANGE) {
    throw std::runtime_error("invalid binary64 input");
  }
  return value;
}

Cdf choose_function(const std::string& name) {
  if (name == "normal") return monotone_cdf::normal;
  if (name == "gamma2") return monotone_cdf::gamma_shape2_scale1;
  if (name == "poisson4") return monotone_cdf::poisson_lambda4;
  throw std::runtime_error("distribution must be normal, gamma2, or poisson4");
}

std::size_t check_pair(Cdf cdf, double x) {
  const double y = std::nextafter(x, std::numeric_limits<double>::infinity());
  if (!std::isfinite(y)) return 0;
  const double first = cdf(x);
  const double second = cdf(y);
  if (!(first >= 0.0 && first <= 1.0 && second >= 0.0 && second <= 1.0 &&
        first <= second)) {
    std::cerr << std::hexfloat << "monotonicity failure at " << x << " / "
              << y << ": " << first << " / " << second << '\n';
    throw std::runtime_error("adjacent-input check failed");
  }
  return 1;
}

void selftest(std::ostream& out) {
  monotone_cdf::certify(out);
  const struct {
    const char* name;
    Cdf function;
    double low;
    double high;
  } cases[] = {
      {"normal", monotone_cdf::normal, -40.0, 8.0},
      {"gamma2", monotone_cdf::gamma_shape2_scale1, 0.0, 30.0},
      {"poisson4", monotone_cdf::poisson_lambda4, -1.0, 41.0},
  };
  std::mt19937_64 random(0xCDF2026ULL);
  std::size_t pairs = 0;
  for (const auto& item : cases) {
    const double infinity = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    if (item.function(-infinity) != 0.0 || item.function(infinity) != 1.0 ||
        item.function(-0.0) != item.function(0.0) ||
        !std::isnan(item.function(nan))) {
      throw std::runtime_error("special-value contract failed");
    }
    const std::vector<double> boundaries =
        item.function == monotone_cdf::normal
            ? std::vector<double>{-40.0, -10.0, -0.0, 0.0, 8.0}
            : item.function == monotone_cdf::gamma_shape2_scale1
                  ? std::vector<double>{-1.0, -0.0, 0.0, 0.01, 30.0}
                  : std::vector<double>{-1.0, -0.0, 0.0, 1.0, 39.0, 40.0};
    for (double x : boundaries) {
      pairs += check_pair(item.function, x);
      pairs += check_pair(item.function,
                          std::nextafter(x, -std::numeric_limits<double>::infinity()));
    }
    std::uniform_real_distribution<double> distribution(item.low, item.high);
    for (int i = 0; i < 200; ++i) {
      pairs += check_pair(item.function, distribution(random));
    }
    if (item.function == monotone_cdf::poisson_lambda4) {
      for (int k = 0; k <= 40; ++k) {
        pairs += check_pair(item.function, static_cast<double>(k));
        pairs += check_pair(
            item.function,
            std::nextafter(static_cast<double>(k),
                           -std::numeric_limits<double>::infinity()));
      }
    }
  }
  out << "SELFTEST passed: " << pairs
      << " adjacent pairs (diagnostic only; proof is structural)\n";
}

}  // namespace

int main(int argc, char* argv[]) {
  try {
    if (argc == 2 && std::string(argv[1]) == "--certify") {
      monotone_cdf::certify(std::cout);
      return 0;
    }
    if (argc == 2 && std::string(argv[1]) == "--selftest") {
      selftest(std::cout);
      return 0;
    }
    if (argc == 3) {
      const double result = choose_function(argv[1])(parse_number(argv[2]));
      std::cout << std::setprecision(17) << result << " (" << std::hexfloat
                << result << ")\n";
      return 0;
    }
    std::cerr << "usage: cdf --certify | --selftest | "
                 "normal|gamma2|poisson4 <binary64-x>\n";
    return 2;
  } catch (const std::exception& error) {
    std::cerr << "error: " << error.what() << '\n';
    return 1;
  }
}
