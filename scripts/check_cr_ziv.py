"""Build and check the Ziv correctly-rounded CDF evaluators.

    python scripts/check_cr_ziv.py [--samples N] [--study N]

(1) Independent comparison: random arguments and parameters are evaluated by
    the C++ tool and by gmpy2 at two much higher precisions; all three binary64
    results must be bit-identical.  This is a diagnostic of the implementation;
    the correctness argument is the directed enclosure in src/compositional/cr_ziv.cpp.
(2) Study: certified monotone composition versus the correctly rounded value.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import random
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import gmpy2  # noqa: E402
from gmpy2 import mpfr  # noqa: E402

from monocdf import kernels  # noqa: E402

CXXFLAGS = ["-std=c++17", "-O2", "-msse4.1", "-mavx", "-mfma", "-fno-fast-math", "-ffp-contract=off"]


def reference(family: str, x: float, p: list[float]):
    X = mpfr(x)
    if family == "exponential":
        return mpfr(0) if x <= 0 else -gmpy2.expm1(-mpfr(p[0]) * X)
    if family in ("erlang", "poisson"):
        if x < 0 or (family == "erlang" and x <= 0):
            return mpfr(0)
        if math.isinf(x):
            return mpfr(1)
        k = int(p[0]) if family == "erlang" else int(math.floor(x)) + 1
        t = mpfr(p[1]) * X if family == "erlang" else mpfr(p[0])
        total, term = mpfr(0), mpfr(1)
        for j in range(k):  # textbook form: e^-t * sum_{j<k} t^j/j!
            total += term
            term = term * t / (j + 1)
        upper = gmpy2.exp(-t) * total
        return 1 - upper if family == "erlang" else upper
    z = None if family == "weibull" else (X - mpfr(p[0])) / mpfr(p[1])
    if family == "logistic":
        return 1 / (1 + gmpy2.exp(-z))
    if family == "laplace":
        return gmpy2.exp(z) / 2 if z < 0 else 1 - gmpy2.exp(-z) / 2
    if family == "weibull":
        return mpfr(0) if x <= 0 else -gmpy2.expm1(-((X / mpfr(p[1])) ** mpfr(p[0])))
    if family == "cauchy":
        return mpfr(1) / 2 + gmpy2.atan(z) / gmpy2.const_pi()
    raise ValueError(family)


def reference_double(family: str, x: float, p: list[float]):
    values = []
    for precision in (2600, 5200):  # enough for the cancellation in 1/2 + atan(z)/pi at any binary64 z
        with gmpy2.context(gmpy2.get_context(), precision=precision):
            values.append(float(reference(family, x, p)))
    return values


def draw(family: str, rng: random.Random):
    def positive(lo=1e-3, hi=1e3):
        return math.exp(rng.uniform(math.log(lo), math.log(hi)))

    def magnitude():
        return rng.choice((-1.0, 1.0)) * 2.0 ** rng.uniform(-1074, 1023)

    kind = rng.randrange(6)
    if family == "exponential":
        rate = rng.choice([1.0, positive(1e-6, 1e6), 2.0 ** rng.uniform(-1000, 1000)])
        x = [rng.uniform(0, 50) / rate, abs(magnitude()), 760 * rng.random() / rate, 0.0, math.inf,
             -abs(magnitude())][kind]
        return x, [rate]
    if family == "weibull":
        shape, scale = positive(0.1, 30), positive()
        x = [scale * rng.uniform(0, 5), abs(magnitude()), scale * 2.0 ** rng.uniform(-60, 4), 0.0, math.inf,
             -1.0][kind]
        return x, [shape, scale]
    if family == "erlang":
        k, rate = rng.choice([1, 2, 2, 3, 5, 8, 40]), rng.choice([1.0, 0.5, positive()])
        x = [rng.uniform(0, 3 * k + 40) / rate, 2.0 ** rng.uniform(-1074 / k - 3, 3) / rate,
             rng.uniform(0, 800) / rate, 0.0, math.inf, -1.0][kind]
        return x, [float(k), rate]
    if family == "poisson":
        mean = rng.choice([4.0, 30.5, positive(1e-3, 2e3), 2.0 ** rng.uniform(-300, 0)])
        x = [float(rng.randrange(0, int(3 * mean) + 60)), rng.uniform(0, 2 * mean + 50), -0.5, 0.0, math.inf,
             float(rng.randrange(0, 3000))][kind]
        return x, [mean]
    loc = rng.choice([0.0, rng.uniform(-10, 10), rng.uniform(-1e6, 1e6)])
    scale = rng.choice([1.0, positive(), positive(1e-9, 1e9)])
    x = [loc + scale * rng.uniform(-750, 45), loc + scale * rng.uniform(-8, 8), magnitude(), loc,
         loc + scale * rng.choice((-1.0, 1.0)), loc + scale * magnitude()][kind]
    if not math.isfinite(x):
        x = loc
    return x, [loc, scale]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--date", default="2026-12-02")
    parser.add_argument("--samples", type=int, default=20000)
    parser.add_argument("--study", type=int, default=200000)
    args = parser.parse_args()
    out = ROOT / "results" / args.date
    out.mkdir(parents=True, exist_ok=True)
    objects = [str(o) for o in kernels.build_objects() if o.name != "fl_helpers.o"]
    exe = kernels.BUILD / "cr-ziv-tool.exe"
    subprocess.run(["g++", *CXXFLAGS, "-Isrc/compositional", "src/compositional/cr_ziv.cpp",
                    "src/compositional/cr_ziv_tool.cpp", *objects, "-lmpfr", "-lgmp", "-o", str(exe)],
                   cwd=ROOT, check=True)

    rng = random.Random(20261202)
    families = ["exponential", "logistic", "laplace", "weibull", "cauchy", "erlang", "poisson"]
    rows = []
    for family in families:
        for _ in range(args.samples):
            x, p = draw(family, rng)
            rows.append((family, x, p))
    batch = kernels.BUILD / "cr-ziv-batch.txt"
    batch.write_text("".join(f"{f} {x.hex()} {' '.join(v.hex() for v in p)}\n" for f, x, p in rows),
                     encoding="ascii")
    run = subprocess.run([str(exe), "batch", str(batch)], cwd=ROOT, capture_output=True, text=True, check=True)
    lines = run.stdout.split("\n")
    report = {f: {"compared": 0, "mismatches": 0, "reference_precisions_disagree": 0, "max_precision": 0,
                  "examples": []} for f in families}
    for (family, x, p), line in zip(rows, lines):
        got_text, precision = line.split()
        got = float.fromhex(got_text) if got_text not in ("inf", "-inf") else float(got_text)
        a, b = reference_double(family, x, p)
        entry = report[family]
        entry["compared"] += 1
        entry["max_precision"] = max(entry["max_precision"], int(precision))
        if a != b:
            entry["reference_precisions_disagree"] += 1
        elif got.hex() != a.hex() and not (got == 0.0 and a == 0.0):
            entry["mismatches"] += 1
            if len(entry["examples"]) < 5:
                entry["examples"].append({"x": x.hex(), "params": [v.hex() for v in p],
                                          "tool": got.hex(), "reference": a.hex()})
    ok = all(v["mismatches"] == 0 and v["reference_precisions_disagree"] == 0 for v in report.values())

    study = subprocess.run([str(exe), "study", str(args.study)], cwd=ROOT, capture_output=True, text=True,
                           check=True)
    study_rows = [json.loads(line) for line in study.stdout.splitlines() if line.strip()]
    sources = ["src/compositional/cr_ziv.hpp", "src/compositional/cr_ziv.cpp",
               "src/compositional/cr_ziv_tool.cpp", "scripts/check_cr_ziv.py"]
    result = {
        "date": args.date,
        "kind": "diagnostic comparison of Ziv evaluators; not the correctness or termination argument",
        "independent_comparison": report,
        "independent_comparison_passed": ok,
        "study": study_rows,
        "source_sha256": {s: hashlib.sha256((ROOT / s).read_bytes()).hexdigest() for s in sources},
    }
    (out / "cr-ziv-check.json").write_text(json.dumps(result, indent=1), encoding="utf-8", newline="\n")
    for family, entry in report.items():
        print(f"{family:12s} compared {entry['compared']}  mismatches {entry['mismatches']}  "
              f"max precision {entry['max_precision']}")
    for row in study_rows:
        rate = row["composition_differs_from_cr"] / row["samples"]
        print(f"{row['family']:12s} {row['params']}  composition != CR on {100 * rate:.2f}% "
              f"(max {row['composition_max_distance_steps']} steps); CR reversals {row['cr_reversals']}; "
              f"{row['composition_ns_per_call']:.0f} ns vs {row['cr_ns_per_call']:.0f} ns; "
              f"precisions {row['precision_histogram']}")
    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
