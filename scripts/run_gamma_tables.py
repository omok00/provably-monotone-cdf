"""Generate, certify and measure monotone gamma CDF tables for many parameters.

    python scripts/run_gamma_tables.py [--samples N]

Three evaluators share one oracle (src/gamma_oracle.hpp):
  linear   : power head + linear interpolation in x       (src/param_table.hpp)
  loglog   : linear interpolation of log F in log x        (src/loglog_table.hpp)
  logquad  : sign-constrained quadratic of log F in log x  (src/loglog_table.hpp)
Each tool proves its own accuracy certificate and exits non-zero otherwise.
Monotonicity is structural (see the headers).  Outputs go to
results/<date>/gamma-tables.{json,md}.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from monocdf import kernels  # noqa: E402

OUT = ROOT / "build" / "param-table"
FLAGS = ["-std=c++17", "-O2", "-msse4.1", "-mavx", "-mfma", "-fno-fast-math", "-ffp-contract=off", "-Isrc"]
TOOLS = {
    "linear": ("src/param_table_tool.cpp", ["cr_pow"]),
    "loglog": ("src/loglog_table_tool.cpp", ["cr_log", "cr_exp"]),
    "logquad": ("src/logquad_table_tool.cpp", ["cr_log", "cr_exp"]),
}
# (label, shape, scale); chi-square with k degrees of freedom is gamma(k/2, 2).
LOGQUAD = [
    ("gamma a=0.1", 0.1, 1.0), ("gamma a=0.5", 0.5, 1.0), ("gamma a=2", 2.0, 1.0),
    ("gamma a=3.7", 3.7, 1.0), ("gamma a=50", 50.0, 1.0),
    ("chi2 df=1", 0.5, 2.0), ("chi2 df=3", 1.5, 2.0), ("chi2 df=10", 5.0, 2.0),
    ("exponential (a=1)", 1.0, 1.0), ("gamma a=2^-10", 2.0 ** -10, 1.0), ("gamma a=4096", 4096.0, 1.0),
    ("gamma a=2.5 s=3", 2.5, 3.0), ("gamma a=0.3 s=1000", 0.3, 1000.0), ("gamma a=7.25 s=0.01", 7.25, 0.01),
]
COMPARE = [("gamma a=0.5", 0.5, 1.0), ("gamma a=2", 2.0, 1.0), ("gamma a=50", 50.0, 1.0)]


def build() -> dict:
    objects = {o.stem: str(o) for o in kernels.build_objects()}
    OUT.mkdir(parents=True, exist_ok=True)
    exes = {}
    for method, (source, needed) in TOOLS.items():
        exe = OUT / f"{method}-table-tool.exe"
        subprocess.run(["g++", *FLAGS, source, *[objects[n] for n in needed], "-lmpfr", "-lgmp", "-o", str(exe)],
                       cwd=ROOT, check=True)
        exes[method] = exe
    return exes


def run(exes, method, label, shape, scale, samples):
    table = OUT / f"{method}-{shape.hex()}-{scale.hex()}.bin"
    started = time.time()
    proc = subprocess.run([str(exes[method]), "gamma", repr(shape), repr(scale), str(table), str(samples)],
                          cwd=ROOT, capture_output=True, text=True)
    row = {"label": label, "method": method, "exit_code": proc.returncode,
           "wall_seconds": round(time.time() - started, 1)}
    if proc.stdout.strip():
        row.update(json.loads(proc.stdout.strip().splitlines()[-1]))
    if proc.returncode:
        row["stderr"] = proc.stderr.strip()[-500:]
    return row


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--date", default="2026-12-02")
    parser.add_argument("--samples", type=int, default=6000)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--skip-compare", action="store_true")
    args = parser.parse_args()
    exes = build()
    jobs = [("logquad", *p) for p in LOGQUAD]
    if not args.skip_compare:
        jobs += [(m, *p) for m in ("loglog", "linear") for p in COMPARE]
    with ThreadPoolExecutor(args.workers) as pool:
        rows = list(pool.map(lambda j: run(exes, *j, args.samples), jobs))
    ok = all(r["exit_code"] == 0 for r in rows)
    sources = ["src/gamma_oracle.hpp", "src/param_table.hpp", "src/loglog_table.hpp",
               *[s for s, _ in TOOLS.values()], "scripts/run_gamma_tables.py",
               "vendor/core-math/binary64/log/log.c", "vendor/core-math/binary64/exp/exp.c",
               "vendor/core-math/binary64/pow/pow.c"]
    out = ROOT / "results" / args.date
    out.mkdir(parents=True, exist_ok=True)
    record = {"date": args.date, "all_certified_and_clean": ok, "rows": rows,
              "source_sha256": {s: hashlib.sha256((ROOT / s).read_bytes()).hexdigest() for s in sources}}
    (out / "gamma-tables.json").write_text(json.dumps(record, indent=1), encoding="utf-8", newline="\n")

    def fmt_bytes(n):
        return f"{n / 2**20:.2f} MiB" if n >= 2**20 else f"{n / 2**10:.1f} KiB"

    md = ["# Certified monotone gamma CDF tables", "",
          f"Run {args.date}. Every row passed its own accuracy certificate (relative error <= the stated bound "
          "for every binary64 x with F(x) >= 2^-1000, i.e. from `accuracy from`), unless marked otherwise. "
          "Monotonicity on all binary64 inputs is structural. `independent max` is the largest relative error "
          "observed against MPFR `gamma_inc` at 4096 bits on sampled inputs (a measurement); `reversals` counts "
          "order reversals among sampled adjacent pairs (a diagnostic).", "",
          "| parameters | method | pieces | size | certified rel. error | accuracy from | independent max | "
          "adjacent pairs | reversals | ns/call | generate+verify s |",
          "| --- | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        if r["exit_code"] or "intervals" not in r:
            md.append(f"| {r['label']} | {r['method']} | FAILED | | | | | | | | |")
            continue
        acc = r.get("x_accuracy_from", "")
        md.append(f"| {r['label']} | {r['method']} | {r['intervals']:,} | {fmt_bytes(r['bytes'])} | "
                  f"{r['certified_relative_error']:.3g} | `{acc}` | {r['independent_max_relative_error']:.3g} | "
                  f"{r['adjacent_pairs']:,} | {r['reversals']} | {r['ns_per_call']:.1f} | "
                  f"{r['generation_seconds'] + r['verification_seconds']:.1f} |")
    (out / "gamma-tables.md").write_text("\n".join(md) + "\n", encoding="utf-8", newline="\n")
    for line in md[6:]:
        print(line)
    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
