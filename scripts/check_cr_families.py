"""Check the binary64-only correctly rounded CDF evaluators (src/cr_families.cpp).

For every family it draws parameters and inputs, runs build/cr_families_tool,
and compares each returned double with an independent reference: mpmath at
increasing precision (accepted once two precisions give the same rounding and
the value is not within the working error of a midpoint), or exact rational
arithmetic where F(x) is rational.  The reference is diagnostic; the C++
evaluator's own guarantee is its exact midpoint test (docs/CR_FAMILIES.md).

It also runs a list of genuine ties (inputs where F(x) is exactly a rounding
midpoint), whose correct results follow from exact rational arithmetic.

Usage: python scripts/check_cr_families.py [--per-family 120] [--results-dir results/2026-12-04]
"""
from __future__ import annotations

import argparse
import json
import math
import os
import random
import statistics
import struct
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

import mpmath
from mpmath import mp, mpf

ROOT = Path(__file__).resolve().parents[1]
TOOL = ROOT / "build" / ("cr_families_tool.exe" if os.name == "nt" else "cr_families_tool")
SOURCES = ["src/cr_families_tool.cpp", "src/cr_families.cpp", "src/normal_cr64.cpp"]
FLAGS = ["-std=c++17", "-O2", "-fno-fast-math", "-ffp-contract=off", "-Wall", "-Wextra"]


def build() -> list[str]:
    TOOL.parent.mkdir(exist_ok=True)
    cmd = ["g++", *FLAGS, "-o", str(TOOL), *SOURCES]
    subprocess.run(cmd, cwd=ROOT, check=True)
    return cmd


# ---------------------------------------------------------------- exact rounding
def round_rn(q: Fraction) -> float:
    """Binary64 nearest to q, ties to even, gradual underflow."""
    if q == 0:
        return 0.0
    sign = -1.0 if q < 0 else 1.0
    q = abs(q)
    n, d = q.numerator, q.denominator
    e = n.bit_length() - d.bit_length()
    if (n << max(-e, 0)) < (d << max(e, 0)):
        e -= 1
    ue = max(e - 52, -1074)
    if ue < 0:
        n <<= -ue
    else:
        d <<= ue
    i, r = divmod(n, d)
    c = 2 * r - d
    if c > 0 or (c == 0 and i & 1):
        i += 1
    return sign * math.ldexp(i, ue)


def mpf_to_fraction(v) -> Fraction:
    v = mpf(v)
    if v == 0:
        return Fraction(0)
    man, exp = int(v.man), int(v.exp)
    return Fraction(man) * Fraction(2) ** exp


def neighbours_mid(y: float) -> tuple[Fraction, Fraction]:
    lo, hi = math.nextafter(y, -math.inf), math.nextafter(y, math.inf)
    return (Fraction(y) + Fraction(lo)) / 2, (Fraction(y) + Fraction(hi)) / 2


# ---------------------------------------------------------------- references
def R(v: float):
    return mpf(v)


def ref_value(fam: str, x: float, p: tuple):
    """F(x) at the current mpmath precision (mpf), or an exact Fraction."""
    X = R(x)
    if fam == "uniform":
        a, b = p
        return Fraction(0) if x <= a else Fraction(1) if x >= b else (Fraction(x) - Fraction(a)) / (Fraction(b) - Fraction(a))
    if fam == "triangular":
        a, c, b = p
        if x <= a:
            return Fraction(0)
        if x >= b:
            return Fraction(1)
        fa, fb, fc, fx = map(Fraction, (a, b, c, x))
        if x <= c and c > a:
            return (fx - fa) ** 2 / ((fb - fa) * (fc - fa))
        return 1 - (fb - fx) ** 2 / ((fb - fa) * (fb - fc))
    if fam == "geometric":
        (q,) = p
        if x < 1:
            return Fraction(0)
        k = math.floor(x)
        if k <= 4000:
            return 1 - (1 - Fraction(q)) ** k
        return -mpmath.expm1(mpf(k) * mpmath.log1p(-R(q)))
    if fam == "exponential":
        return Fraction(0) if x <= 0 else -mpmath.expm1(-R(p[0]) * X)
    if fam == "logistic":
        z = (X - R(p[0])) / R(p[1])
        return 1 / (1 + mpmath.exp(-z))
    if fam == "laplace":
        z = (X - R(p[0])) / R(p[1])
        return mpmath.exp(z) / 2 if z < 0 else 1 - mpmath.exp(-z) / 2
    if fam in ("gumbel", "gumbel_min"):
        u = (X - R(p[0])) / R(p[1])
        u = -u if fam == "gumbel" else u
        # u > 100: exp(-e^u) < 2^-2000, beyond mpmath's exponent range for
        # u ~ 1e9.  The stand-ins below have the same rounding as F(x).
        if u > 100:
            return mpf(2) ** -2000 if fam == "gumbel" else 1 - mpf(2) ** -2000
        return mpmath.exp(-mpmath.exp(u)) if fam == "gumbel" else -mpmath.expm1(-mpmath.exp(u))
    if fam == "cauchy":
        return mpf(1) / 2 + mpmath.atan((X - R(p[0])) / R(p[1])) / mp.pi
    if fam == "half_cauchy":
        return Fraction(0) if x <= 0 else 2 * mpmath.atan(X / R(p[0])) / mp.pi
    if fam == "hyperbolic_secant":
        return 2 * mpmath.atan(mpmath.exp(mp.pi * X / 2)) / mp.pi
    if fam == "normal":
        return mpmath.ncdf((X - R(p[0])) / R(p[1]))
    if fam == "lognormal":
        return Fraction(0) if x <= 0 else mpmath.ncdf((mpmath.log(X) - R(p[0])) / R(p[1]))
    if fam == "half_normal":
        return Fraction(0) if x <= 0 else mpmath.erf(X / R(p[0]) / mpmath.sqrt(2))
    if fam == "rayleigh":
        return Fraction(0) if x <= 0 else -mpmath.expm1(-(X / R(p[0])) ** 2 / 2)
    if fam == "weibull":
        return Fraction(0) if x <= 0 else -mpmath.expm1(-(X / R(p[1])) ** R(p[0]))
    if fam == "frechet":
        return Fraction(0) if x <= 0 else mpmath.exp(-(R(p[1]) / X) ** R(p[0]))
    if fam == "pareto":
        return Fraction(0) if x <= p[0] else -mpmath.expm1(R(p[1]) * mpmath.log(R(p[0]) / X))
    if fam == "lomax":
        return Fraction(0) if x <= 0 else -mpmath.expm1(-R(p[0]) * mpmath.log1p(X / R(p[1])))
    if fam == "log_logistic":
        return Fraction(0) if x <= 0 else 1 / (1 + (R(p[0]) / X) ** R(p[1]))
    if fam == "dagum":
        return Fraction(0) if x <= 0 else (1 + (R(p[2]) / X) ** R(p[1])) ** (-R(p[0]))
    if fam == "burr12":
        return Fraction(0) if x <= 0 else -mpmath.expm1(-R(p[1]) * mpmath.log1p(X ** R(p[0])))
    if fam == "gompertz":
        return Fraction(0) if x <= 0 else -mpmath.expm1(-R(p[0]) * mpmath.expm1(R(p[1]) * X))
    if fam == "kumaraswamy":
        return Fraction(0) if x <= 0 else Fraction(1) if x >= 1 else -mpmath.expm1(R(p[1]) * mpmath.log1p(-X ** R(p[0])))
    if fam == "power_function":
        return Fraction(0) if x <= 0 else Fraction(1) if x >= 1 else X ** R(p[0])
    if fam == "arcsine":
        return Fraction(0) if x <= 0 else Fraction(1) if x >= 1 else 2 * mpmath.asin(mpmath.sqrt(X)) / mp.pi
    if fam == "levy":
        return Fraction(0) if x <= 0 else mpmath.erfc(mpmath.sqrt(R(p[0]) / (2 * X)))
    if fam == "student_t2":
        return mpf(1) / 2 + X / (2 * mpmath.sqrt(2 + X * X))
    if fam == "generalized_logistic":
        return (1 + mpmath.exp(-X)) ** (-R(p[0]))
    if fam in ("gamma", "erlang"):
        return Fraction(0) if x <= 0 else mpmath.gammainc(R(p[0]), 0, X / R(p[1]), regularized=True)
    if fam == "chi_square":
        return Fraction(0) if x <= 0 else mpmath.gammainc(R(p[0]) / 2, 0, X / 2, regularized=True)
    if fam == "poisson":
        if x < 0:
            return Fraction(0)
        k = math.floor(x)
        return mpmath.gammainc(k + 1, R(p[0]), mpmath.inf, regularized=True)
    if fam == "beta":
        return Fraction(0) if x <= 0 else Fraction(1) if x >= 1 else mpmath.betainc(R(p[0]), R(p[1]), 0, X, regularized=True)
    if fam == "maxwell":
        return Fraction(0) if x <= 0 else mpmath.gammainc(mpf(3) / 2, 0, X ** 2 / (2 * R(p[0]) ** 2), regularized=True)
    if fam == "semicircle":
        r = R(p[0])
        if x <= -p[0]:
            return Fraction(0)
        if x >= p[0]:
            return Fraction(1)
        return mpf(1) / 2 + X * mpmath.sqrt(r * r - X * X) / (mp.pi * r * r) + mpmath.asin(X / r) / mp.pi
    if fam == "student_t":
        nu = R(p[0])
        if x == 0:
            return Fraction(1, 2)
        j = mpmath.betainc(nu / 2, mpf(1) / 2, 0, nu / (nu + X * X), regularized=True) / 2
        return j if x < 0 else 1 - j
    if fam == "f":
        d1, d2 = R(p[0]), R(p[1])
        return Fraction(0) if x <= 0 else mpmath.betainc(d1 / 2, d2 / 2, 0, d1 * X / (d1 * X + d2), regularized=True)
    if fam == "inverse_gaussian":
        m, lam = R(p[0]), R(p[1])
        if x <= 0:
            return Fraction(0)
        r = mpmath.sqrt(lam / X)
        return mpmath.ncdf(r * (X / m - 1)) + mpmath.exp(2 * lam / m) * mpmath.ncdf(-r * (X / m + 1))
    raise KeyError(fam)


def reference(job) -> dict:
    """Correctly rounded reference by a precision ladder."""
    fam, x, p = job
    prev = None
    for prec in (160, 320, 960, 3200, 12000):
        with mp.workprec(prec):
            try:
                v = ref_value(fam, x, p)
            except Exception as e:  # noqa: BLE001
                return {"status": "error", "message": repr(e)}
            if isinstance(v, Fraction):
                return {"status": "exact", "value": round_rn(v)}
            if v <= 0:
                # F(x) > 0 inside the support (exact zeros are Fractions above):
                # a computed value <= 0 is cancellation; never accept it.
                prev = None
                continue
            if v > 1:
                v = mpf(1)
            if v < mpf(2) ** -1080:
                # RN(v) = +0 below 2^-1075; the margin covers the working error.
                # (Converting such v to a Fraction can need gigabytes.)
                if prev is not None and prev == 0.0:
                    return {"status": "ok", "value": 0.0, "prec": prec}
                prev = 0.0
                continue
            q = mpf_to_fraction(v)
            y = round_rn(q)
            lo, hi = neighbours_mid(y)
            gap = min(abs(q - lo), abs(hi - q))
            # accept if two precisions agree and the value is clear of the midpoints
            # by far more than the working error of this precision
            scale = max(abs(q), Fraction(1, 2 ** 1074))
            if prev is not None and prev == y and gap > scale / (Fraction(2) ** (prec - 40)):
                return {"status": "ok", "value": y, "prec": prec}
            prev = y
    return {"status": "unresolved", "value": prev}


# ---------------------------------------------------------------- sampling
def pos(g, lo=1e-3, hi=1e3):
    return math.exp(g.uniform(math.log(lo), math.log(hi)))


def loc(g):
    return g.choice([0.0, g.uniform(-10, 10), g.uniform(-1e3, 1e3)])


FAMILIES = {
    # name: (instances, draw, bulk(params) -> (lo, hi), support lower end or None)
    "uniform": ([(0.0, 1.0), (-2.5, 7.3), (0.1, 0.30000000000000004)], lambda g: (lambda a, w: (a, a + w))(loc(g), pos(g)),
                lambda a, b: (a - (b - a) / 8, b + (b - a) / 8), lambda a, b: a),
    "exponential": ([(1.0,), (0.5,), (3.7,), (1e-3,)], lambda g: (pos(g, 1e-6, 1e6),), lambda lam: (0.0, 40 / lam), lambda lam: 0.0),
    "logistic": ([(0.0, 1.0), (1.5, 0.3), (-4.0, 2.75)], lambda g: (loc(g), pos(g)), lambda m, s: (m - 40 * s, m + 40 * s), None),
    "laplace": ([(0.0, 1.0), (2.0, 0.7)], lambda g: (loc(g), pos(g)), lambda m, b: (m - 40 * b, m + 40 * b), None),
    "gumbel": ([(0.0, 1.0), (0.5, 2.0)], lambda g: (loc(g), pos(g)), lambda m, b: (m - 7 * b, m + 40 * b), None),
    "gumbel_min": ([(0.0, 1.0), (1.0, 0.6)], lambda g: (loc(g), pos(g)), lambda m, b: (m - 40 * b, m + 7 * b), None),
    "cauchy": ([(0.0, 1.0), (-2.0, 0.5)], lambda g: (loc(g), pos(g)), lambda x0, s: (x0 - 1e3 * s, x0 + 1e3 * s), None),
    "half_cauchy": ([(1.0,), (0.3,)], lambda g: (pos(g),), lambda s: (0.0, 1e3 * s), lambda s: 0.0),
    "hyperbolic_secant": ([()], lambda g: (), lambda: (-40.0, 40.0), None),
    "normal": ([(0.0, 1.0), (1.0, 2.0), (-3.5, 0.25)], lambda g: (loc(g), pos(g)), lambda m, s: (m - 38 * s, m + 9 * s), None),
    "lognormal": ([(0.0, 1.0), (0.5, 0.25)], lambda g: (g.uniform(-5, 5), pos(g, 1e-2, 1e1)),
                  lambda m, s: (math.exp(m - 30 * s), math.exp(m + 9 * s)), lambda m, s: 0.0),
    "half_normal": ([(1.0,), (2.5,)], lambda g: (pos(g),), lambda s: (0.0, 9 * s), lambda s: 0.0),
    "rayleigh": ([(1.0,), (0.37,)], lambda g: (pos(g),), lambda s: (0.0, 9 * s), lambda s: 0.0),
    "weibull": ([(0.5, 1.0), (1.5, 1.0), (3.0, 2.0)], lambda g: (pos(g, 0.2, 20), pos(g)), lambda k, l: (0.0, l * 40 ** (1 / k)), lambda k, l: 0.0),
    "frechet": ([(1.0, 1.0), (2.5, 1.0)], lambda g: (pos(g, 0.2, 20), pos(g)), lambda a, s: (s * 700 ** (-1 / a), s * 1e3), lambda a, s: 0.0),
    "pareto": ([(1.0, 2.5), (0.3, 1.0)], lambda g: (pos(g), pos(g, 0.2, 20)), lambda xm, a: (xm, xm * 1e3), lambda xm, a: xm),
    "lomax": ([(2.5, 1.0), (0.9, 3.0)], lambda g: (pos(g, 0.2, 20), pos(g)), lambda a, l: (0.0, l * 1e3), lambda a, l: 0.0),
    "log_logistic": ([(1.0, 3.0), (2.0, 0.8)], lambda g: (pos(g), pos(g, 0.2, 20)), lambda a, b: (a * 1e-3, a * 1e3), lambda a, b: 0.0),
    "dagum": ([(2.0, 3.0, 1.0), (0.5, 1.5, 2.0)], lambda g: (pos(g, 0.2, 5), pos(g, 0.2, 20), pos(g)), lambda p, a, b: (b * 1e-3, b * 1e3), lambda p, a, b: 0.0),
    "burr12": ([(2.0, 3.0), (0.7, 1.5)], lambda g: (pos(g, 0.2, 20), pos(g, 0.2, 20)), lambda c, k: (0.0, 1e3), lambda c, k: 0.0),
    "gompertz": ([(1.0, 1.0), (0.1, 2.5)], lambda g: (pos(g, 1e-2, 1e2), pos(g, 1e-2, 1e2)), lambda e, b: (0.0, 8 / b), lambda e, b: 0.0),
    "kumaraswamy": ([(2.0, 3.0), (0.5, 0.5), (5.0, 1.3)], lambda g: (pos(g, 0.2, 20), pos(g, 0.2, 20)), lambda a, b: (0.0, 1.0), lambda a, b: 0.0),
    "power_function": ([(2.5,), (0.3,)], lambda g: (pos(g, 0.05, 50),), lambda a: (0.0, 1.0), lambda a: 0.0),
    "arcsine": ([()], lambda g: (), lambda: (0.0, 1.0), lambda: 0.0),
    "levy": ([(1.0,), (0.4,)], lambda g: (pos(g),), lambda c: (c / 1400, c * 1e6), lambda c: 0.0),
    "student_t2": ([()], lambda g: (), lambda: (-1e3, 1e3), None),
    "triangular": ([(0.0, 0.3, 1.0), (-1.0, 2.0, 4.5)], lambda g: (lambda a, w, t: (a, a + w * t, a + w))(loc(g), pos(g), g.uniform(0.05, 0.95)),
                   lambda a, c, b: (a, b), lambda a, c, b: a),
    "generalized_logistic": ([(2.5,), (0.4,)], lambda g: (pos(g, 0.05, 50),), lambda c: (-40 / min(c, 1.0), 40.0), None),
    "geometric": ([(0.2,), (0.03,), (0.9,)], lambda g: (g.uniform(1e-4, 0.999),), lambda p: (0.0, 40 / p), None),
    "gamma": ([(0.5, 1.0), (2.5, 1.0), (7.3, 0.5), (30.0, 2.0)], lambda g: (pos(g, 0.2, 60), pos(g)),
              lambda k, t: (0.0, t * (k + 10 * math.sqrt(k) + 30)), lambda k, t: 0.0),
    "erlang": ([(1.0, 1.0), (3.0, 2.0), (10.0, 0.5)], lambda g: (float(g.randint(1, 40)), pos(g)),
               lambda k, t: (0.0, t * (k + 10 * math.sqrt(k) + 30)), lambda k, t: 0.0),
    "chi_square": ([(1.0,), (2.0,), (5.0,), (30.0,)], lambda g: (float(g.randint(1, 60)) / g.choice([1, 2]),),
                   lambda k: (0.0, k + 20 * math.sqrt(k) + 60), lambda k: 0.0),
    "poisson": ([(0.5,), (4.0,), (37.5,), (1000.0,)], lambda g: (pos(g, 1e-2, 2e3),),
                lambda lam: (0.0, lam + 15 * math.sqrt(lam) + 30), None),
    "beta": ([(2.5, 3.5), (0.5, 0.5), (2.0, 3.0), (1.0, 4.0), (10.0, 0.7)], lambda g: (pos(g, 0.1, 50), pos(g, 0.1, 50)),
             lambda a, b: (0.0, 1.0), lambda a, b: 0.0),
    "maxwell": ([(1.0,), (2.5,)], lambda g: (pos(g),), lambda a: (0.0, 9 * a), lambda a: 0.0),
    "semicircle": ([(1.0,), (3.5,)], lambda g: (pos(g),), lambda r: (-r, r), lambda r: -r),
    "student_t": ([(1.0,), (3.0,), (4.0,), (5.0,), (10.5,), (30.0,)], lambda g: (g.choice([float(g.randint(1, 30)), pos(g, 0.3, 100)]),),
                  lambda nu: (-60.0, 60.0), None),
    "f": ([(2.0, 3.0), (5.0, 10.0), (1.5, 7.0)], lambda g: (pos(g, 0.3, 60), pos(g, 0.3, 60)), lambda a, b: (0.0, 30.0), lambda a, b: 0.0),
    "inverse_gaussian": ([(1.0, 1.0), (2.0, 0.5), (0.3, 5.0)], lambda g: (pos(g, 0.05, 20), pos(g, 0.05, 20)),
                         lambda m, l: (0.0, m * 30), lambda m, l: 0.0),
}


def inputs_for(g: random.Random, bulk, support, params, n: int) -> list[float]:
    lo, hi = bulk(*params)
    xs = [g.uniform(lo, hi) for _ in range(n)]
    s = support(*params) if support else None
    if s is not None:  # near the lower end of the support, on a log scale
        width = max(hi - s, 1e-300)
        xs += [s + width * 2.0 ** -g.uniform(5, 60) for _ in range(max(2, n // 6))]
        xs += [s + 2.0 ** -g.uniform(800, 1074)]
    else:  # far tails
        mid = (lo + hi) / 2
        xs += [mid - (hi - lo) * 2.0 ** g.uniform(1, 30) for _ in range(max(1, n // 12))]
        xs += [mid + (hi - lo) * 2.0 ** g.uniform(1, 30) for _ in range(max(1, n // 12))]
    return xs


# Genuine ties: F(x) is exactly a rounding midpoint.  The expected value is the
# exact rational rounding of the exact value.
def tie_cases() -> list[tuple[str, float, tuple, Fraction, str]]:
    t = 2.0 ** -27
    cases = [
        ("power_function", 0.5, (1075.0,), Fraction(1, 2 ** 1075), "x^a = 2^-1075, halfway between 0 and 2^-1074"),
        ("power_function", 1 - t, (2.0,), (1 - Fraction(t)) ** 2, "(1-2^-27)^2 = 1 - 2^-26 + 2^-54"),
        ("beta", 1 - t, (2.0, 1.0), (1 - Fraction(t)) ** 2, "Beta(2,1) = x^2"),
        ("geometric", 54.0, (0.5,), 1 - Fraction(1, 2 ** 54), "1 - 2^-54"),
        ("kumaraswamy", 1 - t, (1.0, 2.0), 1 - Fraction(t) ** 2, "1 - (1-x)^2 with 1-x = 2^-27"),
        ("burr12", 2.0 ** 27 - 1, (1.0, 2.0), 1 - Fraction(1, 2 ** 54), "1 - (1+x)^-2, 1+x = 2^27"),
        ("lomax", 2.0 ** 27 - 1, (2.0, 1.0), 1 - Fraction(1, 2 ** 54), "1 - (1+x)^-2"),
        ("pareto", 2.0 ** 27, (1.0, 2.0), 1 - Fraction(1, 2 ** 54), "1 - (1/x)^2"),
        ("dagum", 2.0 ** 27 - 1, (2.0, 1.0, 1.0), (Fraction(2 ** 27 - 1, 2 ** 27)) ** 2, "(x/(1+x))^2"),
        ("uniform", 2.0 ** -54, (-1.0, 1.0), Fraction(1, 2) + Fraction(1, 2 ** 55), "1/2 + 2^-55"),
        ("triangular", 0.5 - 2.0 ** -28, (0.0, 0.5, 1.0), 2 * (Fraction(1, 2) - Fraction(1, 2 ** 28)) ** 2, "2x^2"),
        ("generalized_logistic", 0.0, (1075.0,), Fraction(1, 2 ** 1075), "2^-c at x = 0"),
        ("generalized_logistic", 0.0, (3.0,), Fraction(1, 8), "exact 1/8 (not a tie)"),
        ("student_t", 1.5, (4.0,), Fraction(1, 2) + Fraction(3, 10) * (1 + Fraction(1, 2) * Fraction(16, 25)), "rational value (not a tie)"),
    ]
    return cases


def run_tool(lines: list[str]) -> list[str]:
    p = subprocess.run([str(TOOL)], input="\n".join(lines) + "\n", capture_output=True, text=True, cwd=ROOT)
    if p.returncode != 0:
        raise RuntimeError(p.stderr)
    return p.stdout.splitlines()


def run_tool_parallel(lines: list[str], workers: int) -> list[str]:
    chunks = [lines[i::workers] for i in range(workers)]
    with ProcessPoolExecutor(workers) as ex:
        outs = list(ex.map(run_tool, chunks))
    merged = [None] * len(lines)
    for w, out in enumerate(outs):
        for j, line in enumerate(out):
            merged[w + j * workers] = line
    return merged


def bits_to_float(h: str) -> float:
    return struct.unpack("<d", int(h, 16).to_bytes(8, "little"))[0]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-family", type=int, default=120)
    ap.add_argument("--seed", type=int, default=20261204)
    ap.add_argument("--results-dir", default="results/2026-12-04")
    ap.add_argument("--families", default="")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--no-build", action="store_true")
    args = ap.parse_args()
    build_cmd = None if args.no_build else build()

    listing = subprocess.run([str(TOOL), "--list"], capture_output=True, text=True, check=True).stdout.splitlines()
    classes = {l.split("\t")[0]: l.split("\t")[2] for l in listing}
    selected = [f for f in FAMILIES if not args.families or f in args.families.split(",")]

    g = random.Random(args.seed)
    jobs = []  # (family, x, params)
    for fam in selected:
        inst, draw, bulk, support = FAMILIES[fam]
        params = list(inst) + [draw(g) for _ in range(2)]
        per = max(4, args.per_family // len(params))
        for p in params:
            for x in inputs_for(g, bulk, support, p, per):
                jobs.append((fam, x, tuple(p)))
    lines = [f"{f} {x.hex()} {' '.join(v.hex() for v in p)}" for f, x, p in jobs]
    t0 = time.time()
    outs = run_tool_parallel(lines, args.workers)
    tool_seconds = time.time() - t0
    t0 = time.time()
    with ProcessPoolExecutor(args.workers) as ex:
        refs = list(ex.map(reference, jobs, chunksize=8))
    ref_seconds = time.time() - t0

    per_family = {}
    mismatches = []
    for (fam, x, p), out, ref in zip(jobs, outs, refs):
        d = per_family.setdefault(fam, {"class": classes.get(fam), "n": 0, "ok": 0, "mismatch": 0, "tool_error": 0,
                                        "ref_unresolved": 0, "ref_error": 0, "words": {}, "hook": {}, "path": {},
                                        "micros": []})
        d["n"] += 1
        if out.startswith("ERR"):
            d["tool_error"] += 1
            mismatches.append({"family": fam, "x": x.hex(), "params": [v.hex() for v in p], "tool": out})
            continue
        h, rounds, words, hook, path, us = out.split()
        y = bits_to_float(h)
        d["words"][words] = d["words"].get(words, 0) + 1
        d["hook"][hook] = d["hook"].get(hook, 0) + 1
        d["path"][path] = d["path"].get(path, 0) + 1
        d["micros"].append(float(us))
        if ref["status"] in ("ok", "exact"):
            if y == ref["value"] and math.copysign(1, y) == math.copysign(1, ref["value"]) or (y == 0 and ref["value"] == 0):
                d["ok"] += 1
            else:
                d["mismatch"] += 1
                mismatches.append({"family": fam, "x": x.hex(), "params": [v.hex() for v in p], "tool": y.hex(),
                                   "reference": ref["value"].hex()})
        elif ref["status"] == "unresolved":
            d["ref_unresolved"] += 1
        else:
            d["ref_error"] += 1
    for d in per_family.values():
        m = d.pop("micros")
        d["micros_median"] = statistics.median(m) if m else None
        d["micros_mean"] = statistics.fmean(m) if m else None
        d["micros_max"] = max(m) if m else None

    ties = []
    tie_jobs = tie_cases()
    tie_out = run_tool([f"{f} {x.hex()} {' '.join(v.hex() for v in p)}" for f, x, p, _, _ in tie_jobs])
    for (f, x, p, exact, note), out in zip(tie_jobs, tie_out):
        expected = round_rn(exact)
        lo, hi = neighbours_mid(expected)
        is_tie = exact in (lo, hi)
        got = None if out.startswith("ERR") else bits_to_float(out.split()[0])
        ties.append({"family": f, "x": x.hex(), "params": [v.hex() for v in p], "note": note, "is_midpoint": is_tie,
                     "expected": expected.hex(), "got": out if got is None else got.hex(),
                     "hook": None if got is None else out.split()[3], "pass": got == expected})

    # Neighbours of the tie inputs: F(x) is within about 2^-100 .. 2^-1064
    # (relative) of a midpoint, so these exercise the precision escalation.
    near_jobs = []
    for f, x, p, _, _ in tie_jobs:
        for d in (-math.inf, math.inf):
            near_jobs.append((f, math.nextafter(x, d), p))
    near_out = run_tool([f"{f} {x.hex()} {' '.join(v.hex() for v in p)}" for f, x, p in near_jobs])
    with ProcessPoolExecutor(args.workers) as ex:
        near_ref = list(ex.map(reference, near_jobs))
    near = []
    for (f, x, p), out, ref in zip(near_jobs, near_out, near_ref):
        got = None if out.startswith("ERR") else bits_to_float(out.split()[0])
        ok = ref["status"] in ("ok", "exact") and got == ref["value"]
        near.append({"family": f, "x": x.hex(), "params": [v.hex() for v in p], "got": out if got is None else got.hex(),
                     "reference": ref.get("value").hex() if ref.get("value") is not None else None,
                     "reference_status": ref["status"], "rounds": None if got is None else int(out.split()[1]),
                     "words": None if got is None else int(out.split()[2]), "pass": ok})

    summary = {
        "date": "2026-12-04",
        "tool": "build/cr_families_tool (src/cr_families.cpp, xball.hpp, xkernels.hpp, xbig.hpp)",
        "build": build_cmd,
        "seed": args.seed,
        "inputs": len(jobs),
        "tool_seconds": tool_seconds,
        "reference_seconds": ref_seconds,
        "totals": {k: sum(d[k] for d in per_family.values()) for k in
                   ("n", "ok", "mismatch", "tool_error", "ref_unresolved", "ref_error")},
        "ties_passed": sum(t["pass"] for t in ties),
        "ties": ties,
        "near_ties_passed": sum(t["pass"] for t in near),
        "near_ties": near,
        "families": per_family,
        "mismatches": mismatches[:200],
    }
    out = ROOT / args.results_dir / "cr-families.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary["totals"]), "ties", summary["ties_passed"], "/", len(ties),
          "near-ties", summary["near_ties_passed"], "/", len(near))
    for t in near:
        print(f"  near {t['family']:20s} x={t['x']:24s} words={t['words']} rounds={t['rounds']} pass={t['pass']}")
    for fam, d in per_family.items():
        print(f"{fam:22s} {d['class']:20s} n={d['n']:4d} ok={d['ok']:4d} mis={d['mismatch']} err={d['tool_error']} "
              f"unres={d['ref_unresolved']} med={d['micros_median']:.0f}us max={d['micros_max']:.0f}us words={d['words']} hook={d['hook']}")
    good = (summary["totals"]["mismatch"] == 0 and summary["totals"]["tool_error"] == 0
            and summary["ties_passed"] == len(ties) and summary["near_ties_passed"] == len(near))
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
