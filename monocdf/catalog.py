"""Catalog of CDF programs written in the expression language.

Each family gives (i) the floating-point program, (ii) an independent
high-precision reference for the true CDF with the *exact* binary64
parameters, used only to measure accuracy, and (iii) parameter instances.
``REJECTED`` lists textbook formulas the calculus cannot type; they are kept so
that the stress harness can look for actual order reversals in them.
"""
from __future__ import annotations

import math
import random
from dataclasses import dataclass, field
from typing import Callable

import gmpy2
from gmpy2 import mpfr

from .expr import (MIN_SUBNORMAL, X, Checker, Const, Expr, Piecewise, Pow, asinpi, atanpi, erf, erfc, exp,
                   expm1, floor, fmax, fmin, log, log1p, pred, sqrt)

INV_SQRT2 = float.fromhex('0x1.6a09e667f3bcdp-1')   # RN(1/sqrt(2))
HALF_PI = float.fromhex('0x1.921fb54442d18p+0')     # RN(pi/2)
SQRT_2_OVER_PI = float.fromhex('0x1.9884533d43651p-1')  # RN(sqrt(2/pi))
INV_PI = float.fromhex('0x1.45f306dc9c883p-2')      # RN(1/pi)
TAIL = -700.0                      # below this, exp(-z) would soon overflow


def standardized(loc: float, scale: float) -> Expr:
    if loc == 0.0 and scale == 1.0:
        return X
    if loc == 0.0:
        return X / scale
    if scale == 1.0:
        return X - loc
    return (X - loc) / scale


def clamp_join(key: Expr, breakpoint: float, left: Expr, right: Expr, lo: float, hi: float) -> Expr:
    """Switch from ``left`` to ``right`` where ``key`` reaches ``breakpoint``.

    The right branch is clamped from below by the last value of the left
    branch, so the junction inequality holds by construction (the checker
    still re-verifies it).  ``key`` must be nondecreasing on [lo, hi]."""
    cut = Checker().first_at_least(key, lo, hi, breakpoint)
    if cut is None or cut == lo:
        raise ValueError("breakpoint is not crossed inside the interval")
    return Piecewise([(breakpoint, left)], fmax(right, Const(left.eval(pred(cut)))), key=key)


def R(v: float):
    return mpfr(v)


def ref_z(x, loc, scale):
    return (x - R(loc)) / R(scale)


def phi(z):
    return gmpy2.erfc(-z / gmpy2.sqrt(mpfr(2))) / 2


@dataclass
class Family:
    name: str
    params: tuple
    build: Callable[..., Expr]
    reference: Callable
    instances: list
    bulk: Callable[..., tuple]            # params -> (lo, hi) range of interest
    draw: Callable[[random.Random], tuple]  # random parameters for robustness runs
    note: str = ""
    discrete: bool = False


def pos(rng, lo=1e-3, hi=1e3):
    return math.exp(rng.uniform(math.log(lo), math.log(hi)))


def loc(rng):
    return rng.choice([0.0, rng.uniform(-10, 10), rng.uniform(-1e3, 1e3)])


FAMILIES: list[Family] = []


def family(**kw):
    FAMILIES.append(Family(**kw))


family(name="uniform", params=("a", "b"),
       build=lambda a, b: Piecewise([(a, 0.0), (b, (X - a) / Const(b - a))], 1.0),
       reference=lambda x, a, b: mpfr(0) if x < a else mpfr(1) if x >= b else (x - R(a)) / (R(b) - R(a)),
       instances=[(0.0, 1.0), (-2.5, 7.3), (0.1, 0.30000000000000004)],
       bulk=lambda a, b: (a, b),
       draw=lambda g: (lambda a, w: (a, a + w))(loc(g), pos(g)))

family(name="exponential", params=("rate",),
       build=lambda lam: Piecewise([(0.0, 0.0)], -expm1(-(lam * X))),
       reference=lambda x, lam: mpfr(0) if x < 0 else -gmpy2.expm1(-R(lam) * x),
       instances=[(1.0,), (0.5,), (0.1,), (3.7,), (1e-3,), (1e3,)],
       bulk=lambda lam: (0.0, 40.0 / lam),
       draw=lambda g: (pos(g, 1e-6, 1e6),),
       note="rate=1 is a single correctly rounded call, hence itself correctly rounded")

family(name="logistic", params=("loc", "scale"),
       build=lambda mu, s: (lambda z: Piecewise([(TAIL, exp(z))], 1.0 / (1.0 + exp(-z)), key=z))(
           standardized(mu, s)),
       reference=lambda x, mu, s: 1 / (1 + gmpy2.exp(-ref_z(x, mu, s))),
       instances=[(0.0, 1.0), (1.5, 0.3), (-4.0, 2.75), (100.0, 1e-2)],
       bulk=lambda mu, s: (mu - 40 * s, mu + 40 * s),
       draw=lambda g: (loc(g), pos(g)))

family(name="laplace", params=("loc", "scale"),
       build=lambda mu, b: (lambda z: Piecewise([(0.0, 0.5 * exp(z))], 0.5 + 0.5 * (-expm1(-z)), key=z))(
           standardized(mu, b)),
       reference=lambda x, mu, b: (lambda z: gmpy2.exp(z) / 2 if z < 0 else 1 - gmpy2.exp(-z) / 2)(
           ref_z(x, mu, b)),
       instances=[(0.0, 1.0), (2.0, 0.7), (-1.25, 3.3)],
       bulk=lambda mu, b: (mu - 40 * b, mu + 40 * b),
       draw=lambda g: (loc(g), pos(g)))

family(name="gumbel", params=("loc", "scale"),
       build=lambda mu, b: exp(-exp(-standardized(mu, b))),
       reference=lambda x, mu, b: gmpy2.exp(-gmpy2.exp(-ref_z(x, mu, b))),
       instances=[(0.0, 1.0), (0.5, 2.0), (-3.0, 0.4)],
       bulk=lambda mu, b: (mu - 7 * b, mu + 40 * b),
       draw=lambda g: (loc(g), pos(g)))

family(name="gumbel_min", params=("loc", "scale"),
       build=lambda mu, b: -expm1(-exp(standardized(mu, b))),
       reference=lambda x, mu, b: -gmpy2.expm1(-gmpy2.exp(ref_z(x, mu, b))),
       instances=[(0.0, 1.0), (1.0, 0.6)],
       bulk=lambda mu, b: (mu - 40 * b, mu + 7 * b),
       draw=lambda g: (loc(g), pos(g)))

family(name="cauchy", params=("loc", "scale"),
       build=lambda x0, gam: (lambda z: Piecewise([(0.0, atanpi(1.0 / (-z)))], 0.5 + atanpi(z), key=z))(
           standardized(x0, gam)),
       reference=lambda x, x0, gam: (lambda z: gmpy2.atan(-1 / z) / gmpy2.const_pi() if z < 0
                                     else mpfr(1) / 2 + gmpy2.atan(z) / gmpy2.const_pi())(ref_z(x, x0, gam)),
       instances=[(0.0, 1.0), (-2.0, 0.5), (3.25, 4.0)],
       bulk=lambda x0, gam: (x0 - 1e3 * gam, x0 + 1e3 * gam),
       draw=lambda g: (loc(g), pos(g)))

family(name="half_cauchy", params=("scale",),
       build=lambda gam: Piecewise([(0.0, 0.0)], 2.0 * atanpi(X / gam)),
       reference=lambda x, gam: mpfr(0) if x < 0 else 2 * gmpy2.atan(x / R(gam)) / gmpy2.const_pi(),
       instances=[(1.0,), (0.3,)],
       bulk=lambda gam: (0.0, 1e3 * gam),
       draw=lambda g: (pos(g),))

family(name="hyperbolic_secant", params=(),
       build=lambda: 2.0 * atanpi(exp(HALF_PI * X)),
       reference=lambda x: 2 * gmpy2.atan(gmpy2.exp(gmpy2.const_pi() * x / 2)) / gmpy2.const_pi(),
       instances=[()],
       bulk=lambda: (-40.0, 40.0),
       draw=lambda g: ())

family(name="normal", params=("mean", "sd"),
       build=lambda mu, sd: 0.5 * erfc(-(standardized(mu, sd) * INV_SQRT2)),
       reference=lambda x, mu, sd: phi(ref_z(x, mu, sd)),
       instances=[(0.0, 1.0), (1.0, 2.0), (-3.5, 0.25), (100.0, 15.0)],
       bulk=lambda mu, sd: (mu - 38 * sd, mu + 9 * sd),
       draw=lambda g: (loc(g), pos(g)),
       note="monotone composition; the separate certified evaluator gives correct rounding for (0,1)")

family(name="lognormal", params=("mu", "sigma"),
       build=lambda mu, s: Piecewise([(MIN_SUBNORMAL, 0.0)],
                                     0.5 * erfc(-(((log(X) - mu) / s) * INV_SQRT2))),
       reference=lambda x, mu, s: mpfr(0) if x <= 0 else phi((gmpy2.log(x) - R(mu)) / R(s)),
       instances=[(0.0, 1.0), (0.5, 0.25), (-1.0, 2.0)],
       bulk=lambda mu, s: (math.exp(mu - 30 * s), math.exp(mu + 9 * s)),
       draw=lambda g: (g.uniform(-5, 5), pos(g, 1e-2, 1e1)))

family(name="half_normal", params=("sd",),
       build=lambda sd: Piecewise([(0.0, 0.0)], erf((X / sd) * INV_SQRT2)),
       reference=lambda x, sd: mpfr(0) if x < 0 else gmpy2.erf(x / R(sd) / gmpy2.sqrt(mpfr(2))),
       instances=[(1.0,), (2.5,)],
       bulk=lambda sd: (0.0, 9 * sd),
       draw=lambda g: (pos(g),))

family(name="rayleigh", params=("scale",),
       build=lambda s: (lambda t: Piecewise([(0.0, 0.0)], -expm1(-(0.5 * (t * t)))))(X / s),
       reference=lambda x, s: mpfr(0) if x < 0 else -gmpy2.expm1(-(x / R(s)) ** 2 / 2),
       instances=[(1.0,), (0.37,), (12.5,)],
       bulk=lambda s: (0.0, 9 * s),
       draw=lambda g: (pos(g),))

family(name="weibull", params=("shape", "scale"),
       build=lambda k, lam: Piecewise([(0.0, 0.0)], -expm1(-Pow(X / lam, k))),
       reference=lambda x, k, lam: mpfr(0) if x <= 0 else -gmpy2.expm1(-(x / R(lam)) ** R(k)),
       instances=[(0.5, 1.0), (1.5, 1.0), (3.0, 2.0), (0.8, 0.1)],
       bulk=lambda k, lam: (0.0, lam * 40 ** (1 / k)),
       draw=lambda g: (pos(g, 0.2, 20), pos(g)))

family(name="frechet", params=("shape", "scale"),
       build=lambda a, s: Piecewise([(MIN_SUBNORMAL, 0.0)], exp(-Pow(s / X, a))),
       reference=lambda x, a, s: mpfr(0) if x <= 0 else gmpy2.exp(-(R(s) / x) ** R(a)),
       instances=[(1.0, 1.0), (2.5, 1.0), (0.7, 3.0)],
       bulk=lambda a, s: (s * 700 ** (-1 / a), s * 1e3),
       draw=lambda g: (pos(g, 0.2, 20), pos(g)))

family(name="pareto", params=("xm", "shape"),
       build=lambda xm, a: Piecewise([(xm, 0.0)], -expm1(-(a * log1p((X - xm) / xm)))),
       reference=lambda x, xm, a: mpfr(0) if x < xm else -gmpy2.expm1(-R(a) * gmpy2.log1p((x - R(xm)) / R(xm))),
       instances=[(1.0, 2.5), (0.3, 1.0), (10.0, 4.2)],
       bulk=lambda xm, a: (xm, xm * 1e3),
       draw=lambda g: (pos(g), pos(g, 0.2, 20)))

family(name="lomax", params=("shape", "scale"),
       build=lambda a, lam: Piecewise([(0.0, 0.0)], -expm1(-(a * log1p(X / lam)))),
       reference=lambda x, a, lam: mpfr(0) if x < 0 else -gmpy2.expm1(-R(a) * gmpy2.log1p(x / R(lam))),
       instances=[(2.5, 1.0), (0.9, 3.0)],
       bulk=lambda a, lam: (0.0, lam * 1e3),
       draw=lambda g: (pos(g, 0.2, 20), pos(g)))

family(name="log_logistic", params=("scale", "shape"),
       build=lambda a, b: Piecewise([(MIN_SUBNORMAL, 0.0)], 1.0 / (1.0 + Pow(a / X, b))),
       reference=lambda x, a, b: mpfr(0) if x <= 0 else 1 / (1 + (R(a) / x) ** R(b)),
       instances=[(1.0, 3.0), (2.0, 0.8), (0.5, 8.0)],
       bulk=lambda a, b: (a * 1e-3, a * 1e3),
       draw=lambda g: (pos(g), pos(g, 0.2, 20)))

family(name="dagum", params=("p", "a", "b"),
       build=lambda p, a, b: Piecewise([(MIN_SUBNORMAL, 0.0)], Pow(1.0 / (1.0 + Pow(b / X, a)), p)),
       reference=lambda x, p, a, b: mpfr(0) if x <= 0 else (1 + (R(b) / x) ** R(a)) ** (-R(p)),
       instances=[(2.0, 3.0, 1.0), (0.5, 1.5, 2.0)],
       bulk=lambda p, a, b: (b * 1e-3, b * 1e3),
       draw=lambda g: (pos(g, 0.2, 5), pos(g, 0.2, 20), pos(g)))

family(name="burr12", params=("c", "k"),
       build=lambda c, k: Piecewise([(0.0, 0.0)], -expm1(-(k * log1p(Pow(X, c))))),
       reference=lambda x, c, k: mpfr(0) if x <= 0 else -gmpy2.expm1(-R(k) * gmpy2.log1p(x ** R(c))),
       instances=[(2.0, 3.0), (0.7, 1.5)],
       bulk=lambda c, k: (0.0, 1e3),
       draw=lambda g: (pos(g, 0.2, 20), pos(g, 0.2, 20)))

family(name="gompertz", params=("eta", "b"),
       build=lambda eta, b: Piecewise([(0.0, 0.0)], -expm1(-(eta * expm1(b * X)))),
       reference=lambda x, eta, b: mpfr(0) if x < 0 else -gmpy2.expm1(-R(eta) * gmpy2.expm1(R(b) * x)),
       instances=[(1.0, 1.0), (0.1, 2.5)],
       bulk=lambda eta, b: (0.0, 8.0 / b),
       draw=lambda g: (pos(g, 1e-2, 1e2), pos(g, 1e-2, 1e2)))

def _kumaraswamy(a, b):
    """1-(1-x^a)^b.  Near 0 the form log1p(-x^a) is accurate; near 1 it is not
    (x^a rounds towards 1), and 1-x^a = -expm1(a log x) is used instead."""
    t = Pow(X, a)
    near0 = -expm1(b * log1p(-t))
    near1 = -expm1(b * log(-expm1(a * log(X))))
    inner = clamp_join(t, 0.5, near0, near1, MIN_SUBNORMAL, pred(1.0))
    return Piecewise([(0.0, 0.0), (1.0, inner)], 1.0)


family(name="kumaraswamy", params=("a", "b"),
       build=_kumaraswamy,
       reference=lambda x, a, b: mpfr(0) if x <= 0 else mpfr(1) if x >= 1
       else -gmpy2.expm1(R(b) * gmpy2.log1p(-(x ** R(a)))),
       instances=[(2.0, 3.0), (0.5, 0.5), (5.0, 1.3)],
       bulk=lambda a, b: (0.0, 1.0),
       draw=lambda g: (pos(g, 0.2, 20), pos(g, 0.2, 20)))

family(name="power_function", params=("a",),
       build=lambda a: Piecewise([(0.0, 0.0), (1.0, Pow(X, a))], 1.0),
       reference=lambda x, a: mpfr(0) if x <= 0 else mpfr(1) if x >= 1 else x ** R(a),
       instances=[(2.5,), (0.3,)],
       bulk=lambda a: (0.0, 1.0),
       draw=lambda g: (pos(g, 0.05, 50),),
       note="Beta(a, 1); one correctly rounded pow call, hence itself correctly rounded")

family(name="arcsine", params=(),
       # asin is ill-conditioned at 1, so the upper half uses the reflection
       # F(x) = 1 - F(1-x) (1-x is exact there); both halves are clamped at F(1/2) = 1/2.
       build=lambda: Piecewise([(0.0, 0.0), (0.5, fmin(2.0 * asinpi(sqrt(X)), 0.5)),
                                (1.0, fmax(1.0 - 2.0 * asinpi(sqrt(1.0 - X)), 0.5))], 1.0),
       reference=lambda x: mpfr(0) if x <= 0 else mpfr(1) if x >= 1
       else 2 * gmpy2.asin(gmpy2.sqrt(x)) / gmpy2.const_pi(),
       instances=[()],
       bulk=lambda: (0.0, 1.0),
       draw=lambda g: ())

family(name="levy", params=("scale",),
       build=lambda c: Piecewise([(MIN_SUBNORMAL, 0.0)], erfc(sqrt(Const(c) / (2.0 * X)))),
       reference=lambda x, c: mpfr(0) if x <= 0 else gmpy2.erfc(gmpy2.sqrt(R(c) / (2 * x))),
       instances=[(1.0,), (0.4,)],
       bulk=lambda c: (c / 1400.0, c * 1e6),
       draw=lambda g: (pos(g),))


def _student_t2():
    u = -X
    wl = sqrt(u * u + 2.0)
    wr = sqrt(X * X + 2.0)
    far = (0.5 / u) / u  # x < -2^500, where u*u would overflow: F = 1/(2x^2)(1 + O(x^-2))
    return Piecewise([(-(2.0 ** 500), far), (0.0, 1.0 / (wl * (wl + u)))], 1.0 - 1.0 / (wr * (wr + X)))


def _student_t2_reference(x):
    # The textbook form cancels for x << 0; 2400 bits cover every binary64 x.
    with gmpy2.context(gmpy2.get_context(), precision=2400):
        return (1 + x / gmpy2.sqrt(x * x + 2)) / 2


family(name="student_t2", params=(),
       build=_student_t2,
       reference=_student_t2_reference,
       instances=[()],
       bulk=lambda: (-1e3, 1e3),
       draw=lambda g: (),
       note="textbook form 1/2 + x/(2 sqrt(x^2+2)) is not typable; this algebraic rewrite is")


def _triangular_textbook(a, c, b):
    left, right = X - a, Const(b) - X
    k1, k2 = (b - a) * (c - a), (b - a) * (b - c)
    return Piecewise([(a, 0.0), (c, (left * left) / Const(k1)),
                      (b, 1.0 - (right * right) / Const(k2))], 1.0)


def _triangular(a, c, b):
    """Textbook branches, each clamped at the shared value v = F(mode).

    Without the clamps the two quadratic branches can disagree by one unit in
    the last place at the mode, in the wrong order (see REJECTED)."""
    left, right = X - a, Const(b) - X
    k1, k2 = (b - a) * (c - a), (b - a) * (b - c)
    v = Const((c - a) / (b - a))
    return Piecewise([(a, 0.0), (c, fmin((left * left) / Const(k1), v)),
                      (b, fmax(1.0 - (right * right) / Const(k2), v))], 1.0)


family(name="triangular", params=("a", "mode", "b"),
       build=_triangular,
       reference=lambda x, a, c, b: mpfr(0) if x <= a else mpfr(1) if x >= b
       else (x - R(a)) ** 2 / ((R(b) - R(a)) * (R(c) - R(a))) if x < c
       else 1 - (R(b) - x) ** 2 / ((R(b) - R(a)) * (R(b) - R(c))),
       instances=[(0.0, 0.3, 1.0), (-1.0, 2.0, 4.5)],
       bulk=lambda a, c, b: (a, b),
       draw=lambda g: (lambda a, w, t: (a, a + w * t, a + w))(loc(g), pos(g), g.uniform(0.05, 0.95)))

family(name="generalized_logistic", params=("c",),
       build=lambda c: Piecewise([(TAIL, exp(c * X))], Pow(1.0 / (1.0 + exp(-X)), c)),
       reference=lambda x, c: (1 + gmpy2.exp(-x)) ** (-R(c)),
       instances=[(2.5,), (0.4,)],
       bulk=lambda c: (-40.0 / min(c, 1.0), 40.0),
       draw=lambda g: (pos(g, 0.05, 50),))

family(name="geometric", params=("p",),
       build=lambda p: Piecewise([(1.0, 0.0)], -expm1(floor(X) * log1p(Const(-p)))),
       reference=lambda x, p: mpfr(0) if x < 1 else -gmpy2.expm1(gmpy2.floor(x) * gmpy2.log1p(-R(p))),
       instances=[(0.2,), (0.03,), (0.9,)],
       bulk=lambda p: (0.0, 40.0 / p),
       draw=lambda g: (g.uniform(1e-4, 0.999),),
       discrete=True,
       note="discrete; support {1, 2, ...}")


@dataclass
class Rejected:
    name: str
    expression: Expr
    bulk: tuple
    comment: str
    typable_alternative: str = ""


def _gamma_int(k):
    series, power, fact = Const(1.0), X, 1.0
    for j in range(1, k):
        fact *= j
        series = series + power / Const(fact)
        power = power * X
    return Piecewise([(0.0, 0.0)], 1.0 - exp(-X) * series)


REJECTED = [
    Rejected("gamma_shape2_closed_form", Piecewise([(0.0, 0.0)], 1.0 - (1.0 + X) * exp(-X)), (0.0, 40.0),
             "1-(1+x)e^-x: increasing factor times decreasing factor"),
    Rejected("gamma_shape3_closed_form", _gamma_int(3), (0.0, 45.0),
             "1-e^-x(1+x+x^2/2): increasing polynomial times decreasing exponential"),
    Rejected("logistic_ratio_form", exp(X) / (1.0 + exp(X)), (-40.0, 40.0),
             "e^x/(1+e^x): numerator and denominator both increase", "logistic"),
    Rejected("student_t2_textbook_form", 0.5 + X / (2.0 * sqrt(2.0 + X * X)), (-1e3, 1e3),
             "1/2 + x/(2 sqrt(2+x^2)): x*x is not monotone across 0, and x/sqrt(.) is up/up", "student_t2"),
    Rejected("maxwell_closed_form",
             Piecewise([(0.0, 0.0)], erf(X * INV_SQRT2) - (SQRT_2_OVER_PI * X) * exp(-(0.5 * (X * X)))),
             (0.0, 9.0), "erf(x/sqrt2) - sqrt(2/pi) x e^(-x^2/2): difference with a non-monotone product"),
    Rejected("semicircle_closed_form",
             Piecewise([(-1.0, 0.0), (1.0, 0.5 + (INV_PI * (X * sqrt(1.0 - X * X)) + asinpi(X)))], 1.0),
             (-1.0, 1.0), "1/2 + x sqrt(1-x^2)/pi + asin(x)/pi: x*x across 0 and a non-monotone product"),
    Rejected("triangular_textbook_branches",
             _triangular_textbook(-4.626938459535975, 80.9304239374365, 601.8889698753903),
             (-4.626938459535975, 601.8889698753903),
             "both quadratic branches are typable; the junction at the mode fails for these parameters",
             "triangular"),
]


def normal_switch(b: float) -> Expr:
    """Two typable branches (erfc on the left, erf on the right) switched at b."""
    return Piecewise([(b, 0.5 * erfc(-(X * INV_SQRT2)))], 0.5 + 0.5 * erf(X * INV_SQRT2))
