"""Expression language, variance checker and C++ generator.

An expression denotes a *floating-point program* over one binary64 input x:
every arithmetic node is one IEEE round-to-nearest operation and every kernel
call is one correctly rounded library call.  The checker certifies that the
computed function is nondecreasing on all non-NaN binary64 inputs.

Soundness idea (proved in docs/COMPOSITIONAL_MONOTONE_CDF.md and, over the
reals with an abstract monotone rounding, in formal/Variance.lean): RN is
nondecreasing, so RN(g(a, b)) inherits the monotonicity of the exact operation
g in each argument.  Which direction that is depends only on the *signs* of the
computed operands, and a subexpression already certified monotone on an
interval attains its extreme values at the interval's endpoints.  Every side
condition is therefore decided by evaluating the program itself at finitely
many inputs.
"""
from __future__ import annotations

import math
import struct
from dataclasses import dataclass, field

from . import kernels

UP, DOWN, CONST = "up", "down", "const"
INF = math.inf
DBL_MAX = 1.7976931348623157e308
MIN_SUBNORMAL = 5e-324


class NotCertified(Exception):
    """The calculus cannot derive monotonicity (this is not a counterexample)."""


def flip(v: str) -> str:
    return DOWN if v == UP else UP if v == DOWN else CONST


def join(a: str, b: str, where: str) -> str:
    if a == CONST:
        return b
    if b == CONST or a == b:
        return a
    raise NotCertified(f"{where}: operands vary in opposite directions ({a} vs {b})")


def hexf(v: float) -> str:
    return "nan" if v != v else v.hex()


def bits(v: float) -> int:
    return struct.unpack("<Q", struct.pack("<d", v))[0]


def to_ordinal(v: float) -> int:
    """Order-preserving integer index of a non-NaN double (-0 and +0 share 0)."""
    raw = bits(v)
    return -(raw & ~(1 << 63)) if raw >> 63 else raw


def from_ordinal(n: int) -> float:
    raw = n if n >= 0 else ((-n) | (1 << 63))
    return struct.unpack("<d", struct.pack("<Q", raw))[0]


def pred(v: float) -> float:
    return math.nextafter(v, -INF)


def cxx_literal(v: float) -> str:
    if v == INF:
        return "__builtin_inf()"
    if v == -INF:
        return "(-__builtin_inf())"
    text = v.hex()
    return f"({text})" if text.startswith("-") else text


@dataclass
class Info:
    variance: str
    lo: float  # exact minimum of the computed values on the interval
    hi: float  # exact maximum

    def has_pos_inf(self) -> bool:
        return self.hi == INF

    def has_neg_inf(self) -> bool:
        return self.lo == -INF

    def has_inf(self) -> bool:
        return self.has_pos_inf() or self.has_neg_inf()

    def contains_zero(self) -> bool:
        return self.lo <= 0.0 <= self.hi


class Expr:
    arity_names: tuple = ()

    def children(self) -> tuple:
        return ()

    # --- operator sugar -------------------------------------------------
    def __neg__(self):
        return Neg(self)

    def __add__(self, other):
        return Add(self, lift(other))

    def __radd__(self, other):
        return Add(lift(other), self)

    def __sub__(self, other):
        return Add(self, Neg(lift(other)), display="sub")

    def __rsub__(self, other):
        return Add(lift(other), Neg(self), display="sub")

    def __mul__(self, other):
        return Mul(self, lift(other))

    def __rmul__(self, other):
        return Mul(lift(other), self)

    def __truediv__(self, other):
        return Div(self, lift(other))

    def __rtruediv__(self, other):
        return Div(lift(other), self)

    # --- concrete semantics ---------------------------------------------
    def eval(self, x: float, memo: dict | None = None) -> float:
        memo = {} if memo is None else memo
        key = id(self)
        if key not in memo:
            memo[key] = self._eval(x, memo)
        return memo[key]

    def _eval(self, x, memo):
        raise NotImplementedError

    def text(self) -> str:
        raise NotImplementedError

    def __repr__(self):
        return self.text()


def lift(value) -> Expr:
    if isinstance(value, Expr):
        return value
    if isinstance(value, (int, float)):
        return Const(float(value))
    raise TypeError(value)


class Var(Expr):
    def _eval(self, x, memo):
        return x

    def text(self):
        return "x"


X = Var()


class Const(Expr):
    def __init__(self, value: float):
        if value != value:
            raise ValueError("NaN constant")
        self.value = float(value)

    def _eval(self, x, memo):
        return self.value

    def text(self):
        return hexf(self.value)


class Neg(Expr):
    def __init__(self, a):
        self.a = a

    def children(self):
        return (self.a,)

    def _eval(self, x, memo):
        return -self.a.eval(x, memo)

    def text(self):
        return f"-({self.a.text()})"


class Add(Expr):
    def __init__(self, a, b, display="add"):
        self.a, self.b, self.display = a, b, display

    def children(self):
        return (self.a, self.b)

    def _eval(self, x, memo):
        return self.a.eval(x, memo) + self.b.eval(x, memo)

    def text(self):
        if self.display == "sub" and isinstance(self.b, Neg):
            return f"({self.a.text()} - {self.b.a.text()})"
        return f"({self.a.text()} + {self.b.text()})"


class Mul(Expr):
    def __init__(self, a, b):
        self.a, self.b = a, b

    def children(self):
        return (self.a, self.b)

    def _eval(self, x, memo):
        return self.a.eval(x, memo) * self.b.eval(x, memo)

    def text(self):
        return f"({self.a.text()} * {self.b.text()})"


class Div(Expr):
    def __init__(self, a, b):
        self.a, self.b = a, b

    def children(self):
        return (self.a, self.b)

    def _eval(self, x, memo):
        return kernels.lib().fl_div(self.a.eval(x, memo), self.b.eval(x, memo))

    def text(self):
        return f"({self.a.text()} / {self.b.text()})"


class Fma(Expr):
    """RN(a*b + c) with a single rounding."""

    def __init__(self, a, b, c):
        self.a, self.b, self.c = lift(a), lift(b), lift(c)

    def children(self):
        return (self.a, self.b, self.c)

    def _eval(self, x, memo):
        return kernels.lib().fl_fma(self.a.eval(x, memo), self.b.eval(x, memo), self.c.eval(x, memo))

    def text(self):
        return f"fma({self.a.text()}, {self.b.text()}, {self.c.text()})"


# name -> (direction, domain predicate on the argument range, description)
KERNELS = {
    "exp": (UP, lambda r: True, "all reals"),
    "expm1": (UP, lambda r: True, "all reals"),
    "log": (UP, lambda r: r.lo >= 0.0, "argument >= 0"),
    "log1p": (UP, lambda r: r.lo >= -1.0, "argument >= -1"),
    "erf": (UP, lambda r: True, "all reals"),
    "erfc": (DOWN, lambda r: True, "all reals"),
    "atanpi": (UP, lambda r: True, "all reals"),
    "asinpi": (UP, lambda r: r.lo >= -1.0 and r.hi <= 1.0, "argument in [-1, 1]"),
    "sqrt": (UP, lambda r: r.lo >= 0.0, "argument >= 0"),
    "floor": (UP, lambda r: True, "all reals"),
}


class Call(Expr):
    def __init__(self, name: str, a):
        if name not in KERNELS:
            raise ValueError(name)
        self.name, self.a = name, lift(a)

    def children(self):
        return (self.a,)

    def _eval(self, x, memo):
        v = self.a.eval(x, memo)
        handle = kernels.lib()
        if self.name == "sqrt":
            return handle.fl_sqrt(v)
        if self.name == "floor":
            return handle.fl_floor(v)
        return getattr(handle, "cr_" + self.name)(v)

    def text(self):
        return f"{self.name}({self.a.text()})"


class Pow(Expr):
    """Correctly rounded pow(base, k) with a fixed exponent k > 0, base >= 0."""

    def __init__(self, base, exponent: float):
        if not (exponent > 0.0 and exponent < INF):
            raise ValueError("Pow needs a finite positive constant exponent")
        self.a, self.k = lift(base), float(exponent)

    def children(self):
        return (self.a,)

    def _eval(self, x, memo):
        return kernels.lib().cr_pow(self.a.eval(x, memo), self.k)

    def text(self):
        return f"pow({self.a.text()}, {hexf(self.k)})"


class MinMax(Expr):
    def __init__(self, kind: str, a, b):
        self.kind, self.a, self.b = kind, lift(a), lift(b)

    def children(self):
        return (self.a, self.b)

    def _eval(self, x, memo):
        a, b = self.a.eval(x, memo), self.b.eval(x, memo)
        if self.kind == "min":
            return b if b < a else a
        return b if a < b else a

    def text(self):
        return f"{self.kind}({self.a.text()}, {self.b.text()})"


class Piecewise(Expr):
    """key < b1 ? e1 : key < b2 ? e2 : ... : last.

    ``key`` must itself be certified nondecreasing, so every case is an
    interval of inputs.  Breakpoints are strictly increasing finite doubles.
    """

    def __init__(self, cases, last, key=None):
        self.key = X if key is None else lift(key)
        self.cases = [(float(b), lift(e)) for b, e in cases]
        self.last = lift(last)
        bs = [b for b, _ in self.cases]
        if any(not (-INF < b < INF) for b in bs) or any(b2 <= b1 for b1, b2 in zip(bs, bs[1:])):
            raise ValueError("breakpoints must be finite and strictly increasing")

    def children(self):
        return (self.key, *[e for _, e in self.cases], self.last)

    def branches(self):
        return [e for _, e in self.cases] + [self.last]

    def select(self, key_value: float) -> int:
        for index, (b, _) in enumerate(self.cases):
            if key_value < b:
                return index
        return len(self.cases)

    def _eval(self, x, memo):
        index = self.select(self.key.eval(x, memo))
        return self.branches()[index].eval(x, memo)

    def text(self):
        parts = [f"{self.key.text()} < {hexf(b)} ? {e.text()}" for b, e in self.cases]
        return "[" + " : ".join(parts + [self.last.text()]) + "]"


# helper constructors ------------------------------------------------------
def exp(a):
    return Call("exp", a)


def expm1(a):
    return Call("expm1", a)


def log(a):
    return Call("log", a)


def log1p(a):
    return Call("log1p", a)


def erf(a):
    return Call("erf", a)


def erfc(a):
    return Call("erfc", a)


def atanpi(a):
    return Call("atanpi", a)


def asinpi(a):
    return Call("asinpi", a)


def sqrt(a):
    return Call("sqrt", a)


def floor(a):
    return Call("floor", a)


def fmin(a, b):
    return MinMax("min", a, b)


def fmax(a, b):
    return MinMax("max", a, b)


# --- the checker ----------------------------------------------------------
@dataclass
class Step:
    expr: str
    lo: str
    hi: str
    variance: str
    range_lo: str
    range_hi: str
    rule: str


@dataclass
class Certificate:
    expression: str
    variance: str
    steps: list = field(default_factory=list)
    junctions: list = field(default_factory=list)
    endpoints: dict = field(default_factory=dict)
    evaluations: int = 0

    def to_json(self, with_steps: bool = True) -> dict:
        out = {
            "expression": self.expression,
            "variance": self.variance,
            "junctions": self.junctions,
            "endpoints": self.endpoints,
            "rule_applications": len(self.steps),
            "concrete_evaluations": self.evaluations,
        }
        if with_steps:
            out["steps"] = [s.__dict__ for s in self.steps]
        return out


class Checker:
    def __init__(self):
        self.memo: dict = {}
        self.cert_steps: list[Step] = []
        self.junctions: list[dict] = []
        self.evaluations = 0

    def value(self, e: Expr, x: float) -> float:
        self.evaluations += 1
        v = e.eval(x)
        if v != v:
            raise NotCertified(f"NaN at x={hexf(x)} in {e.text()}")
        return v

    def analyze(self, e: Expr, lo: float, hi: float) -> Info:
        """Certify e on the closed interval of doubles [lo, hi] (finite ends)."""
        key = (id(e), bits(lo), bits(hi))
        if key in self.memo:
            return self.memo[key]
        variance, rule = self.rule(e, lo, hi)
        a, b = self.value(e, lo), self.value(e, hi)
        # By soundness the node is monotone here, so its range is [a, b].
        if variance == UP and not a <= b or variance == DOWN and not a >= b \
                or variance == CONST and not a == b:
            raise AssertionError(f"internal: endpoint values contradict {variance} for {e.text()}")
        info = Info(variance, min(a, b), max(a, b))
        self.cert_steps.append(Step(e.text(), hexf(lo), hexf(hi), variance,
                                    hexf(info.lo), hexf(info.hi), rule))
        self.memo[key] = info
        return info

    def rule(self, e: Expr, lo: float, hi: float):
        if isinstance(e, Var):
            return (UP if lo != hi else CONST), "input"
        if isinstance(e, Const):
            return CONST, "constant"
        if isinstance(e, Neg):
            a = self.analyze(e.a, lo, hi)
            return flip(a.variance), "exact negation flips"
        if isinstance(e, Add):
            a, b = self.analyze(e.a, lo, hi), self.analyze(e.b, lo, hi)
            if a.has_pos_inf() and b.has_neg_inf() or a.has_neg_inf() and b.has_pos_inf():
                raise NotCertified(f"possible inf-inf in {e.text()}")
            return join(a.variance, b.variance, e.text()), "RN(a+b) is nondecreasing in a and in b"
        if isinstance(e, Mul) and e.a is e.b:
            # Square of one computed value t: no 0*inf can occur, and RN(t*t)
            # follows t where t >= 0 and reverses it where t <= 0.
            a = self.analyze(e.a, lo, hi)
            return self.through_sign(a.variance, a, e, "squared value"),                 "RN(t*t) of a sign-fixed value t"
        if isinstance(e, Mul):
            a, b = self.analyze(e.a, lo, hi), self.analyze(e.b, lo, hi)
            if a.contains_zero() and b.has_inf() or b.contains_zero() and a.has_inf():
                raise NotCertified(f"possible 0*inf in {e.text()}")
            va = self.through_sign(a.variance, b, e, "left factor")
            vb = self.through_sign(b.variance, a, e, "right factor")
            return join(va, vb, e.text()), "RN(a*b): direction in each factor fixed by the other's sign"
        if isinstance(e, Div):
            a, b = self.analyze(e.a, lo, hi), self.analyze(e.b, lo, hi)
            if not (b.lo > 0.0 or b.hi < 0.0):
                raise NotCertified(f"denominator range touches zero in {e.text()}")
            if a.has_inf() and b.has_inf():
                raise NotCertified(f"possible inf/inf in {e.text()}")
            va = a.variance if b.lo > 0.0 else flip(a.variance)
            if b.variance == CONST:
                vb = CONST
            elif a.lo >= 0.0:
                vb = flip(b.variance)
            elif a.hi <= 0.0:
                vb = b.variance
            else:
                raise NotCertified(f"numerator changes sign while denominator varies in {e.text()}")
            return join(va, vb, e.text()), "RN(a/b): sign-fixed denominator, sign-fixed numerator"
        if isinstance(e, Fma):
            a, b, c = (self.analyze(t, lo, hi) for t in (e.a, e.b, e.c))
            if a.contains_zero() and b.has_inf() or b.contains_zero() and a.has_inf():
                raise NotCertified(f"possible 0*inf in {e.text()}")
            if (a.has_inf() or b.has_inf()) and c.has_inf():
                raise NotCertified(f"possible inf-inf in {e.text()}")
            va = self.through_sign(a.variance, b, e, "left factor")
            vb = self.through_sign(b.variance, a, e, "right factor")
            v = join(join(va, vb, e.text()), c.variance, e.text())
            return v, "RN(a*b+c): as product (signs) and sum, one rounding"
        if isinstance(e, Call):
            direction, domain, description = KERNELS[e.name]
            a = self.analyze(e.a, lo, hi)
            if not domain(a):
                raise NotCertified(f"{e.name} needs {description}; range is "
                                   f"[{hexf(a.lo)}, {hexf(a.hi)}] in {e.text()}")
            v = a.variance if direction == UP else flip(a.variance)
            kind = "nondecreasing" if direction == UP else "nonincreasing"
            return v, f"correctly rounded {e.name} is {kind}"
        if isinstance(e, Pow):
            a = self.analyze(e.a, lo, hi)
            if not a.lo >= 0.0:
                raise NotCertified(f"pow base may be negative in {e.text()}")
            return a.variance, "correctly rounded pow(t, k), k>0, is nondecreasing on t>=0"
        if isinstance(e, MinMax):
            a, b = self.analyze(e.a, lo, hi), self.analyze(e.b, lo, hi)
            return join(a.variance, b.variance, e.text()), "min/max are nondecreasing in both arguments"
        if isinstance(e, Piecewise):
            return self.piecewise(e, lo, hi)
        raise NotCertified(f"unsupported node {type(e).__name__}")

    @staticmethod
    def through_sign(variance: str, other: Info, e: Expr, which: str) -> str:
        if variance == CONST:
            return CONST
        if other.lo >= 0.0:
            return variance
        if other.hi <= 0.0:
            return flip(variance)
        raise NotCertified(f"{which} varies while the other factor changes sign in {e.text()}")

    def first_at_least(self, key: Expr, lo: float, hi: float, b: float):
        """Least double x in [lo, hi] with key(x) >= b, or None (key is nondecreasing)."""
        if not self.value(key, hi) >= b:
            return None
        if self.value(key, lo) >= b:
            return lo
        a, c = to_ordinal(lo), to_ordinal(hi)  # key(a) < b <= key(c)
        while c - a > 1:
            m = (a + c) // 2
            if self.value(key, from_ordinal(m)) >= b:
                c = m
            else:
                a = m
        return from_ordinal(c)

    def piecewise(self, e: Piecewise, lo: float, hi: float):
        key = self.analyze(e.key, lo, hi)
        if key.variance == DOWN:
            raise NotCertified(f"piecewise key must be nondecreasing in {e.text()}")
        # Cut the interval where the key crosses each breakpoint.
        # Work on the ordinal line, where -0.0 and +0.0 are one point: every
        # permitted operation returns ==-equal results for the two zeros.
        fixed = []
        start = lo
        for (b, _), branch in zip(e.cases, e.branches()):
            if start is None:
                break
            cut = self.first_at_least(e.key, start, hi, b)
            if cut is None:  # the key stays below b on the rest of the interval
                fixed.append((start, hi, branch))
                start = None
            else:
                if to_ordinal(cut) > to_ordinal(start):
                    fixed.append((start, from_ordinal(to_ordinal(cut) - 1), branch))
                start = cut
        if start is not None:
            fixed.append((start, hi, e.last))
        variance = CONST
        infos = []
        for a, c, branch in fixed:
            info = self.analyze(branch, a, c)
            variance = join(variance, info.variance, f"piece [{hexf(a)}, {hexf(c)}] of {e.text()}")
            infos.append(info)
        for (a1, c1, br1), (a2, c2, br2) in zip(fixed, fixed[1:]):
            left, right = self.value(br1, c1), self.value(br2, a2)
            ok = left <= right if variance != DOWN else left >= right
            self.junctions.append({"left_x": hexf(c1), "right_x": hexf(a2),
                                   "left_value": hexf(left), "right_value": hexf(right), "ok": ok})
            if not ok:
                raise NotCertified(f"junction fails between x={hexf(c1)} ({hexf(left)}) and "
                                   f"x={hexf(a2)} ({hexf(right)})")
        return variance, f"{len(fixed)} monotone piece(s) with checked junction(s)"


def certify_interval(e: Expr, lo: float, hi: float) -> Info:
    """Certify e on the doubles in [lo, hi] only (used for diagnostics)."""
    return Checker().analyze(e, lo, hi)


def certify(e: Expr) -> Certificate:
    """Certify e nondecreasing on every non-NaN binary64 input, or raise."""
    checker = Checker()
    info = checker.analyze(e, -DBL_MAX, DBL_MAX)
    if info.variance == DOWN:
        raise NotCertified("expression is nonincreasing")
    at_neg_inf, at_pos_inf = checker.value(e, -INF), checker.value(e, INF)
    first, last = checker.value(e, -DBL_MAX), checker.value(e, DBL_MAX)
    if not (at_neg_inf <= first and last <= at_pos_inf):
        raise NotCertified("value at an infinite input breaks the order")
    cert = Certificate(e.text(), UP, checker.cert_steps, checker.junctions,
                       {"-inf": hexf(at_neg_inf), "-max": hexf(first),
                        "+max": hexf(last), "+inf": hexf(at_pos_inf)},
                       checker.evaluations)
    return cert


# --- C++ generation -------------------------------------------------------
class CxxWriter:
    def __init__(self):
        self.counter = 0

    def function(self, name: str, e: Expr) -> str:
        self.counter = 0
        lines = [f"inline double {name}(double x) {{", "  if (x != x) return x;"]
        result = self.emit(e, lines, {}, 1)
        lines.append(f"  return {result};")
        lines.append("}")
        return "\n".join(lines)

    def fresh(self) -> str:
        self.counter += 1
        return f"t{self.counter}"

    def emit(self, e: Expr, lines: list, names: dict, depth: int) -> str:
        if id(e) in names:
            return names[id(e)]
        pad = "  " * depth
        if isinstance(e, Var):
            return "x"
        if isinstance(e, Const):
            return cxx_literal(e.value)
        if isinstance(e, Piecewise):
            key = self.emit(e.key, lines, names, depth)
            out = self.fresh()
            lines.append(f"{pad}double {out};")
            for index, (b, branch) in enumerate(e.cases):
                head = "if" if index == 0 else "} else if"
                lines.append(f"{pad}{head} ({key} < {cxx_literal(b)}) {{")
                inner = dict(names)
                value = self.emit(branch, lines, inner, depth + 1)
                lines.append(f"{pad}  {out} = {value};")
            lines.append(f"{pad}}} else {{")
            inner = dict(names)
            value = self.emit(e.last, lines, inner, depth + 1)
            lines.append(f"{pad}  {out} = {value};")
            lines.append(f"{pad}}}")
            names[id(e)] = out
            return out
        args = [self.emit(c, lines, names, depth) for c in e.children()]
        if isinstance(e, Neg):
            rhs = f"-{args[0]}"
        elif isinstance(e, Add):
            rhs = f"{args[0]} + {args[1]}"
        elif isinstance(e, Mul):
            rhs = f"{args[0]} * {args[1]}"
        elif isinstance(e, Div):
            rhs = f"{args[0]} / {args[1]}"
        elif isinstance(e, Fma):
            rhs = f"__builtin_fma({args[0]}, {args[1]}, {args[2]})"
        elif isinstance(e, Call):
            if e.name == "sqrt":
                rhs = f"__builtin_sqrt({args[0]})"
            elif e.name == "floor":
                rhs = f"__builtin_floor({args[0]})"
            else:
                rhs = f"cr_{e.name}({args[0]})"
        elif isinstance(e, Pow):
            rhs = f"cr_pow({args[0]}, {cxx_literal(e.k)})"
        elif isinstance(e, MinMax):
            a, b = args
            rhs = f"({b} < {a} ? {b} : {a})" if e.kind == "min" else f"({a} < {b} ? {b} : {a})"
        else:
            raise TypeError(type(e).__name__)
        out = self.fresh()
        lines.append(f"{pad}const double {out} = {rhs};")
        names[id(e)] = out
        return out
