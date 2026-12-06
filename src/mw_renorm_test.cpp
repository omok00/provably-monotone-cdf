// Test driver for the renormalisation of multiword_ball.hpp.
// Reads lines "n x_1 ... x_n" (C99 hex floats) and prints, per line, the
// outputs of renorm (fast path with fallback), exact_renorm and the sign of
// the sum:  "R k y_1..y_k | E k z_1..z_k | S s | X used_exact".
// scripts/check_cr64_termination.py checks them with exact rationals.
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "multiword_ball.hpp"

int main() {
  char buf[64];
  int n;
  while (std::scanf("%d", &n) == 1) {
    std::vector<double> x(n);
    for (int i = 0; i < n; ++i) {
      if (std::scanf("%63s", buf) != 1) return 2;
      x[i] = std::strtod(buf, nullptr);
    }
    const int cap = n + mw::kNormMax;
    std::vector<double> a(cap), b(cap), c(cap);
    for (int i = 0; i < n; ++i) a[i] = b[i] = c[i] = x[i];
    bool used = false;
    const int ka = mw::renorm(a.data(), n, cap, &used);
    const int kb = mw::exact_renorm(b.data(), n, cap);
    const int sg = mw::sign_of_sum(c.data(), n, cap);
    std::printf("R %d", ka);
    for (int i = 0; i < ka; ++i) std::printf(" %a", a[i]);
    std::printf(" | E %d", kb);
    for (int i = 0; i < kb; ++i) std::printf(" %a", b[i]);
    std::printf(" | S %d | X %d\n", sg, used ? 1 : 0);
  }
  return 0;
}
