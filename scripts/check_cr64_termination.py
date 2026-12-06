"""Computational part of the totality proof of normal_cdf_cr64.

    python scripts/check_cr64_termination.py [--vectors 20000]

docs/NORMAL_CR64_TERMINATION_KO.tex proves that the 6-word phase of
normal_cdf_cr64 decides every active input outside the tail table.  The proof
is on paper except for four finite computations, which this script performs
with exact rational arithmetic (fractions.Fraction, Python integers):

  1. renorm / exact_renorm / sign_of_sum on random and adversarial vectors
     (src/mw_renorm_test.cpp): exact sum kept, sorted, zero-free,
     ulp-nonoverlapping, at most kNormMax = 40 components, exact sign
     (Lemma 3.2 of the proof is the general statement; this is a test).
  2. Loop bounds of the 6-word phase (Lemma 5.2, 5.4, 5.6): Taylor degree M*,
     series terms n*, continued-fraction steps i*(e) for each binade of t.
  3. The radii of the run-time constants ln 2 and 1/sqrt(2 pi) at 6 words,
     read bit-exactly from the evaluator (they do not depend on x, and the
     computation is deterministic); the larger radius of the normal build and
     of the test build with the exact renormalisation forced is used.
  4. The final relative-radius bounds of Theorem 6.2, evaluated from the
     lemma formulas, and their margin against the required 2^-235.

It also runs the evaluator's own profile of the 6-word phase and checks that
the observed term counts stay below the proved bounds (a consistency check,
not part of the proof).  Results: results/2026-12-05/cr64-termination.json.
"""
from __future__ import annotations

import argparse
import json
import math
import random
import subprocess
import sys
from fractions import Fraction as Fr
from pathlib import Path

import mpmath

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "build" / "cr64-termination"
OUT = ROOT / "results" / "2026-12-05" / "cr64-termination.json"
FLAGS = ["-std=c++17", "-O2", "-fno-fast-math", "-ffp-contract=off", "-Wall", "-Wextra", "-Isrc", "-Ibuild"]
N = 6
K_NORM_MAX = 40


def F(x: float) -> Fr:
    return Fr(x)


def ulp(x: float) -> Fr:
    if x == 0:
        return Fr(1, 2 ** 1074)
    m, e = math.frexp(abs(x))
    return Fr(2) ** (e - 53) if e - 53 >= -1074 else Fr(1, 2 ** 1074)


def log2(q: Fr) -> float:
    if q == 0:
        return -math.inf
    return math.log2(q.numerator) - math.log2(q.denominator)


# ---------------------------------------------------------------- 1. renorm tests
def build(exe: Path, sources: list[str], libs: list[str] = (), extra: list[str] = ()) -> None:
    exe.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(["g++", *FLAGS, *extra, *sources, *libs, "-o", str(exe)], cwd=ROOT, check=True)


def random_double(rng: random.Random, lo: int, hi: int) -> float:
    x = math.ldexp(rng.random() + 0.5, rng.randint(lo, hi))
    return -x if rng.random() < 0.5 else x


def vectors(rng: random.Random, count: int) -> list[list[float]]:
    out: list[list[float]] = []
    tiny = math.ldexp(1.0, -1074)
    for k in range(count):
        kind = k % 8
        n = rng.randint(1, 60)
        if kind == 0:    # random magnitudes near 1
            v = [random_double(rng, -60, 4) for _ in range(n)]
        elif kind == 1:  # wide spans: 2^600 down to subnormals
            v = [random_double(rng, -1074, 600) for _ in range(n)]
        elif kind == 2:  # cancellation: pairs x, -x(1+tiny)
            v = []
            for _ in range(max(1, n // 2)):
                x = random_double(rng, -30, 30)
                v += [x, -math.nextafter(x, math.inf if rng.random() < 0.5 else -math.inf)]
        elif kind == 3:  # subnormal multiples, including equal values
            v = [rng.choice([1, -1, 3, 7]) * tiny * rng.randint(1, 5) for _ in range(n)]
        elif kind == 4:  # 2^100 - 2^-100 style: one bit strings
            v = [math.ldexp(1.0, 100), -math.ldexp(1.0, -100)] + [math.ldexp(1.0, -rng.randint(0, 300)) for _ in range(n)]
        elif kind == 5:  # an expansion plus its negation shifted by one ulp
            x = [random_double(rng, -5, 5)]
            for _ in range(5):
                x.append(math.ldexp(rng.random(), math.frexp(x[-1])[1] - 54))
            v = x + [-y for y in x[:-1]] + [random_double(rng, -400, -300)]
        elif kind == 6:  # many equal values (carries)
            x = random_double(rng, -20, 20)
            v = [x] * n
        else:            # zeros and exact cancellation to zero
            x = [random_double(rng, -100, 100) for _ in range(n // 2 + 1)]
            v = x + [-y for y in x] + [0.0] * rng.randint(0, 3)
        rng.shuffle(v)
        out.append(v)
    return out


def check_list(ys: list[float], total: Fr, strict: bool, same_sign: bool) -> list[str]:
    bad: list[str] = []
    if sum((F(y) for y in ys), Fr(0)) != total:
        bad.append("sum changed")
    if any(y == 0 for y in ys):
        bad.append("zero component")
    if len(ys) > K_NORM_MAX:
        bad.append(f"length {len(ys)}")
    for a, b in zip(ys, ys[1:]):
        if abs(b) > abs(a):
            bad.append("not sorted")
            break
        lim = ulp(a)
        if (abs(F(b)) >= lim) if strict else (abs(F(b)) > lim):
            bad.append("overlap")
            break
    if same_sign and ys and any((y > 0) != (ys[0] > 0) for y in ys):
        bad.append("mixed signs")
    return bad


def renorm_tests(count: int) -> dict:
    exe = BUILD / "mw-renorm-test.exe"
    build(exe, ["src/mw_renorm_test.cpp"])
    vecs = vectors(random.Random(20261205), count)
    text = "".join(f"{len(v)} " + " ".join(x.hex() for x in v) + "\n" for v in vecs)
    p = subprocess.run([str(exe)], input=text, capture_output=True, text=True, cwd=ROOT, check=True)
    lines = p.stdout.splitlines()
    assert len(lines) == len(vecs)
    failures, fallbacks, max_len = [], 0, 0
    for v, line in zip(vecs, lines):
        r_part, e_part, s_part, x_part = [s.split() for s in line.split("|")]
        rs = [float.fromhex(t) for t in r_part[2:]]
        es = [float.fromhex(t) for t in e_part[2:]]
        sg = int(s_part[1])
        fallbacks += int(x_part[1])
        max_len = max(max_len, len(rs), len(es))
        total = sum((F(x) for x in v), Fr(0))
        bad = ["renorm: " + b for b in check_list(rs, total, strict=False, same_sign=False)]
        bad += ["exact_renorm: " + b for b in check_list(es, total, strict=True, same_sign=True)]
        want = (total > 0) - (total < 0)
        if sg != want:
            bad.append(f"sign {sg} != {want}")
        if bad and len(failures) < 10:
            failures.append({"input": [x.hex() for x in v][:8], "problems": bad})
    return {"vectors": len(vecs), "failures": len(failures), "examples": failures,
            "renorm_fast_path_failed_and_fallback_used": fallbacks, "max_output_length": max_len}


# ---------------------------------------------------------------- 2. loop bounds
def double_factorial_odd(n: int) -> int:
    r = 1
    for k in range(1, n + 1, 2):
        r *= k
    return r


def series_bound() -> int:
    """Smallest n >= 34 with 6^(2n)/(2n+1)!! (1+2^-38) < 2^-334 (Lemma 5.4)."""
    n = 34
    while True:
        lhs = Fr(6 ** (2 * n), double_factorial_odd(2 * n + 1)) * (1 + Fr(1, 2 ** 38))
        if lhs < Fr(1, 2 ** 334):
            return n
        n += 1


def taylor_bound(ub: Fr) -> int:
    """Largest M reached by the Taylor loop when abs_upper(u) <= ub (Lemma 5.2)."""
    term, M = Fr(1), 0
    while True:
        nxt = term * ub / (M + 1) * (1 + Fr(1, 2 ** 40))
        if nxt < Fr(1, 2 ** (53 * N + 16)):
            return M
        term, M = nxt, M + 1


def cf_bound(t0: int, e: int) -> int:
    """Smallest i >= 2 with (i-1)!/(Q_i Q_{i-1}) <= 2^(-331-e) (1-2^-30) at t = t0 (Lemma 5.6)."""
    q_old, q = 1, t0          # Q_0, Q_1
    fact = 1                  # (i-1)! with i = 1
    i = 1
    goal = Fr(1, 2 ** (331 + e)) * (1 - Fr(1, 2 ** 30))
    while True:
        i += 1
        a = i - 1
        q_old, q = q, t0 * q + a * q_old
        fact *= i - 1
        if Fr(fact, q * q_old) <= goal:
            return i


# ---------------------------------------------------------------- 3. constants
def read_constants(tool: Path) -> dict:
    p = subprocess.run([str(tool), "constants"], capture_output=True, text=True, cwd=ROOT)
    out = {}
    for line in p.stdout.splitlines():
        d = json.loads(line)
        if d["words"] != N:
            continue
        centre = sum((F(float.fromhex(c)) for c in d["centre_hex"]), Fr(0))
        out[d["constant"]] = {"radius": F(float.fromhex(d["radius_hex"])), "centre": centre, "ok": d["ok"]}
    return out


# ---------------------------------------------------------------- 4. bounds
def bounds(r_l: Fr, rho_c: Fr, n_star: int, i_star: int, ub: Fr) -> dict:
    u, nu = Fr(1, 2 ** 53), Fr(1, 2 ** 52)
    lam = Fr(1, 2 ** 40)                                     # multiplicative slack per operation
    theta_a = Fr(1, 2 ** 312) * (1 + Fr(1, 2 ** 39)) * (1 + lam)   # truncation, relative to |S|
    eta_a = Fr(1, 2 ** 890)                                  # absolute terms per operation
    theta = theta_a + Fr(1, 2 ** 370)                        # relative, magnitudes >= 2^-520
    theta_d = (3 * u) ** 6 * (1 + 3 * nu) ** 6 * (1 + lam) + Fr(1, 2 ** 370)

    def mul(ra: Fr, rb: Fr) -> Fr:
        return (1 + lam) * (ra + rb + ra * rb) + theta

    def inv(rb: Fr) -> Fr:
        return (1 + lam) ** 2 * rb * (1 + 2 * rb) + (1 + lam) * (4 * theta * (1 + Fr(1, 2 ** 38)) + Fr(1, 2 ** 400))

    ln2_up = Fr(69315, 100000)
    r_max = Fr(346574, 10 ** 6)     # >= ln2 (1/2 + 2^-40)
    h_max, h_min = 1 + Fr(14, 10000), 1 - Fr(14, 10000)  # Horner values, Lemma 5.1

    def exp_rho(kd: int) -> tuple[Fr, dict]:
        r_r = (1 + lam) ** 2 * kd * r_l + theta_a * (1 + lam) * (kd * ln2_up + r_max) + 3 * eta_a
        r_u = (1 + lam) * r_r / 256 + Fr(1, 2 ** 1060)
        q = (1 + lam) ** 3 * (ub + r_u)
        c = (1 + lam) ** 3 * (h_max * r_u + ub * h_max * (theta_d + 2 * theta_a)) + theta_a * h_max * (1 + lam) + 4 * eta_a
        eps_t = (1 + lam) * (c / (1 - q) + 2 * Fr(1, 2 ** 334))
        rho = eps_t / h_min
        for _ in range(8):
            rho = (1 + lam) * (2 * rho + rho * rho) + theta
        return rho, {"r_r": r_r, "contraction": q}

    # series path (|x| < 6): kd <= 27
    rho_e_s, _ = exp_rho(27)
    rt = rs = Fr(1, 2 ** 1000)
    for _ in range(n_star):
        rt = (1 + lam) * ((1 + lam) * rt + theta) + theta_d + theta
        rs = (1 + lam) * max(rs, rt) + theta
    rho_sum = (1 + lam) * (rs + Fr(14, 10) * (1 + lam) * (1 + 3 * nu) * Fr(1, 2 ** 334))
    rho_p = (1 + lam) * mul(mul(rho_c, rho_e_s), rho_sum)
    phi6 = mpmath.ncdf(-6)
    kappa = Fr(int(mpmath.floor(mpmath.mpf(0.5) / phi6 * 10 ** 6)) + 1, 10 ** 6) * (1 + Fr(1, 2 ** 200))
    rho_series_neg = (1 + lam) * kappa * rho_p + theta
    rho_series_pos = (1 + lam) * rho_p + theta

    # continued fraction (6 <= |x| < 38.25): kd <= 1056
    rho_e_c, _ = exp_rho(1056)
    rr = Fr(1, 2 ** 1000)
    for _ in range(i_star):
        rr = (1 + lam) ** 2 * rr + theta
    rho_f = mul(rr, inv(rr))
    gap = Fr(1, 2 ** 331) * Fr(37, 36) * (1 + Fr(1, 2 ** 200))
    rho_r = (1 + lam) * (theta + gap + 2 * rho_f * (1 + Fr(1, 2 ** 250)))
    rho_m = mul(mul(rho_c, rho_e_c), rho_r)
    rho_cf_neg = rho_m
    rho_cf_pos = (1 + lam) * rho_m * Fr(1, 2 ** 29) + theta

    need = Fr(1, 2 ** 235)
    finals = {"series_x_negative": rho_series_neg, "series_x_positive": rho_series_pos,
              "cf_x_negative": rho_cf_neg, "cf_x_positive": rho_cf_pos}
    return {
        "theta_log2": log2(theta), "theta_div_log2": log2(theta_d),
        "rho_const_inv_sqrt_2pi_log2": log2(rho_c), "radius_ln2_log2": log2(r_l),
        "rho_exp_series_log2": log2(rho_e_s), "rho_exp_cf_log2": log2(rho_e_c),
        "rho_series_sum_log2": log2(rho_sum), "rho_series_p_log2": log2(rho_p),
        "cancellation_kappa": float(kappa), "rho_cf_ratio_log2": log2(rho_f), "rho_mills_log2": log2(rho_r),
        "final_log2": {k: log2(v) for k, v in finals.items()},
        "required_log2": -235,
        "margin_bits": {k: log2(need / v) for k, v in finals.items()},
        "all_below_required": all(v <= need for v in finals.values()),
    }


def profile(tool: Path) -> dict:
    p = subprocess.run([str(tool), "profile", "4000", str(N)], capture_output=True, text=True, cwd=ROOT)
    d = json.loads(p.stdout)
    # buckets: floor(x) on an even grid, 100 = log grid of small |x| (series)
    is_series = [(-6 <= b["from"] <= 5) or b["from"] == 100 for b in d["buckets"]]
    series = [b["max_terms"] for b, s in zip(d["buckets"], is_series) if s]
    cf = [b["max_terms"] for b, s in zip(d["buckets"], is_series) if not s]
    return {"max_series_terms_observed": max(series), "max_cf_steps_observed": max(cf),
            "undecided": sum(b["undecided"] for b in d["buckets"])}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--vectors", type=int, default=20000)
    args = ap.parse_args()
    mpmath.mp.prec = 300

    tool = BUILD / "normal-cr64.exe"
    build(tool, ["src/normal_cr64_tool.cpp", "src/normal_cr64.cpp", "src/normal_checked.cpp", "src/table.cpp",
                 "src/sqrt2_rounding.cpp", "build/core-erfc-for-tails.o"], ["-lmpfr", "-lgmp"])

    import hashlib
    res: dict = {"date": "2026-12-05", "words": N,
                 "source_sha256": {f: hashlib.sha256((ROOT / f).read_bytes()).hexdigest()
                                   for f in ["src/multiword_ball.hpp", "src/normal_cr64.cpp", "src/mw_renorm_test.cpp",
                                             "scripts/check_cr64_termination.py"]}}
    res["renorm_tests"] = renorm_tests(args.vectors)

    ub = Fr(13811, 10 ** 7)  # >= 2^-9.5 >= abs_upper(u), Lemma 5.1
    m_star = taylor_bound(ub)
    n_star = series_bound()
    cf = {}
    for e, t0 in [(3, 6), (4, 8), (5, 16), (6, 32)]:
        cf[str(e)] = {"t_lo": t0, "i_star": cf_bound(t0, e)}
    i_star = max(v["i_star"] for v in cf.values())
    res["loop_bounds"] = {"taylor_M_star": m_star, "series_n_star": n_star, "cf_by_binade": cf, "cf_i_star": i_star}

    # The constants do not depend on x and are computed deterministically
    # (renorm sorts by a total order, every operation is exact or correctly
    # rounded), so one evaluation gives their radii exactly.  The test build
    # with the exact renormalisation forced gives other bits; the bound below
    # uses the larger radius of the two builds, so it covers both.
    tool_exact = BUILD / "normal-cr64-exact.exe"
    build(tool_exact, ["src/normal_cr64_tool.cpp", "src/normal_cr64.cpp", "src/normal_checked.cpp", "src/table.cpp",
                       "src/sqrt2_rounding.cpp", "build/core-erfc-for-tails.o"], ["-lmpfr", "-lgmp"],
          ["-DMW_FORCE_EXACT_RENORM"])
    builds = {"fast_path_build": read_constants(tool), "forced_exact_build": read_constants(tool_exact)}

    def rel(v: dict) -> Fr:
        return v["radius"] / (v["centre"] - v["radius"])

    r_l = max(b["ln2"]["radius"] for b in builds.values())
    rho_c = max(rel(b["1/sqrt(2pi)"]) for b in builds.values())
    res["constants"] = {name: {k: {"radius_log2": log2(v["radius"]), "mpfr_check_ok": v["ok"]} for k, v in b.items()}
                        for name, b in builds.items()}
    res["constants"]["used_in_bounds"] = {"radius_ln2_log2": log2(r_l), "rho_inv_sqrt_2pi_log2": log2(rho_c)}
    res["bounds"] = bounds(r_l, rho_c, n_star, i_star, ub)
    res["profile_check"] = profile(tool)
    pc = res["profile_check"]
    res["profile_check"]["within_bounds"] = (pc["max_series_terms_observed"] <= n_star
                                              and pc["max_cf_steps_observed"] <= i_star and pc["undecided"] == 0)

    ok = (res["renorm_tests"]["failures"] == 0
          and all(v["ok"] for b in builds.values() for v in b.values())
          and res["bounds"]["all_below_required"] and res["profile_check"]["within_bounds"])
    res["ok"] = ok
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(json.dumps(res, indent=2))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
