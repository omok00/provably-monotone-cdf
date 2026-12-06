#include "table.hpp"
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc, char** argv) {
  try {
    if (argc != 3 && argc != 4) throw std::runtime_error("usage: cdf-fast normal-core|poisson4-sum|normal-table|gamma2-table|poisson4-table <x> [table-directory]");
    monotone_cdf::check_fp_environment();
    char* end = nullptr;
    const double x = std::strtod(argv[2], &end);
    if (end == argv[2] || *end != '\0') throw std::runtime_error("invalid binary64 input");
    const std::string method = argv[1];
    double value;
    if (method == "normal-core") value = monotone_cdf::normal_core(x);
    else if (method == "poisson4-sum") value = monotone_cdf::poisson4_positive_sum(x);
    else {
      if (method != "normal-table" && method != "gamma2-table" && method != "poisson4-table") throw std::runtime_error("unknown method");
      const std::string directory = argc == 4 ? argv[3] : "build/tables";
      value = monotone_cdf::CdfTable::load(directory + "/" + method.substr(0, method.size()-6) + ".mcdf")(x);
    }
    std::cout << std::setprecision(17) << value << " (" << std::hexfloat << value << ")\n";
    return 0;
  } catch (const std::exception& e) { std::cerr << "error: " << e.what() << '\n'; return 1; }
}
