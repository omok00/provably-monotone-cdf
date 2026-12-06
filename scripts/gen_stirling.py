"""Generate src/xstirling.hpp: exact Stirling-series coefficients.

c_k = B_{2k} / (2k (2k-1)), k = 1..90, from sympy's exact Bernoulli numbers,
written as reduced decimal numerator/denominator strings.  The C++ side turns
each pair into a ball by exact long division (xkernels.hpp, stirling_coef).

    python scripts/gen_stirling.py            # rewrite src/xstirling.hpp
    python scripts/gen_stirling.py --check    # compare with the file on disk
"""

import argparse
import sys
from pathlib import Path

from sympy import Rational, bernoulli

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "src" / "xstirling.hpp"
TERMS = 90

HEADER = """#pragma once
// Stirling-series coefficients c_k = B_{2k} / (2k (2k-1)), k = 1..90, as exact
// decimal numerator/denominator pairs (generated with sympy's exact Bernoulli
// numbers by the command recorded in docs/CR_FAMILIES.md).  ln Gamma(w) =
// (w-1/2) ln w - w + ln(2 pi)/2 + sum_k c_k w^(1-2k) + R_K, and for real w > 0
// |R_K| <= |c_{K+1}| w^(-2K-1) (DLMF 5.11(ii)).
namespace xb {
struct StirlingCoef { const char* num; const char* den; };
constexpr int kStirlingTerms = 90;
inline const StirlingCoef kStirling[kStirlingTerms] = {
"""
FOOTER = """};
}  // namespace xb
"""


def render() -> str:
    lines = []
    for k in range(1, TERMS + 1):
        c = Rational(bernoulli(2 * k), 2 * k * (2 * k - 1))
        lines.append(f'    {{"{c.p}", "{c.q}"}},\n')
    return HEADER + "".join(lines) + FOOTER


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    text = render()
    if args.check:
        same = OUT.read_text(encoding="utf-8") == text
        print("src/xstirling.hpp matches" if same else "src/xstirling.hpp DIFFERS")
        return 0 if same else 1
    OUT.write_text(text, encoding="utf-8", newline="\n")
    print(f"wrote {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
