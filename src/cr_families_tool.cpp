// Command-line driver for crf::cdf (docs/CR_FAMILIES.md).
//
//   cr_families_tool --list
//       one line per family: name, parameter names, termination class
//   cr_families_tool < queries
//       each query line: family x p1 p2 ...  (decimal or C99 hex floats)
//       each answer line: bits-of-result-in-hex rounds words hook path microseconds
//       or "ERR message"
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "cr_families.hpp"

int main(int argc, char** argv) {
  if (argc > 1 && std::strcmp(argv[1], "--list") == 0) {
    for (const crf::FamilyInfo& f : crf::families()) {
      std::cout << f.name << '\t';
      for (size_t i = 0; i < f.params.size(); ++i) std::cout << (i ? "," : "") << f.params[i];
      std::cout << '\t' << crf::termination_name(f.termination) << '\t' << f.note << '\n';
    }
    return 0;
  }
  std::string line;
  while (std::getline(std::cin, line)) {
    std::istringstream in(line);
    std::string name, tok;
    if (!(in >> name)) continue;
    std::vector<double> v;
    while (in >> tok) v.push_back(std::strtod(tok.c_str(), nullptr));
    if (v.empty()) {
      std::cout << "ERR missing x\n";
      continue;
    }
    const double x = v[0];
    v.erase(v.begin());
    try {
      crf::EvalInfo info;
      const auto t0 = std::chrono::steady_clock::now();
      const double y = crf::cdf(name, v, x, &info);
      const auto t1 = std::chrono::steady_clock::now();
      uint64_t bits;
      std::memcpy(&bits, &y, sizeof bits);
      char buf[32];
      std::snprintf(buf, sizeof buf, "%016llx", static_cast<unsigned long long>(bits));
      std::cout << buf << ' ' << info.rounds << ' ' << info.words << ' ' << info.hook << ' ' << info.path << ' '
                << std::chrono::duration<double, std::micro>(t1 - t0).count() << '\n';
    } catch (const std::exception& e) {
      std::cout << "ERR " << e.what() << '\n';
    }
    std::cout.flush();
  }
  return 0;
}
