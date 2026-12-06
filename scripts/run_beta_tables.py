"""Generate, certify and check monotone beta CDF tables.

    python scripts/run_beta_tables.py [--samples N]

The C++ tool proves the accuracy certificate (relative error <= 1e-9 wherever
F(x) >= 2^-1000) and checks adjacent-input order.  This script adds an
independent comparison with mpmath's regularized incomplete beta function at
60 significant digits on the sampled inputs (a measurement, not the proof).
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

import mpmath

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from monocdf import kernels  # noqa: E402

OUT = ROOT / "build" / "param-table"
FLAGS = ["-std=c++17", "-O2", "-msse4.1", "-mavx", "-mfma", "-fno-fast-math", "-ffp-contract=off", "-Isrc"]
PARAMS = [(0.5, 2.5), (2.0, 3.0), (5.0, 1.5), (1.0, 1.0), (0.5, 0.5), (0.1, 0.1), (50.0, 1.0), (1.0, 50.0),
          (200.0, 300.0), (0.015625, 1024.0), (7.3, 0.04)]


def compare(a: float, b: float, sample_file: Path) -> dict:
    mpmath.mp.dps = 60
    worst, worst_at, n = 0.0, None, 0
    tiny = mpmath.mpf(2) ** -1000
    for line in sample_file.read_text().split("\n"):
        if not line.strip():
            continue
        xs, fs = line.split()
        x, got = float.fromhex(xs), float.fromhex(fs)
        want = mpmath.betainc(a, b, 0, mpmath.mpf(x), regularized=True)
        if want < tiny:
            continue
        rel = float(abs(mpmath.mpf(got) - want) / want)
        n += 1
        if rel > worst:
            worst, worst_at = rel, xs
    return {"mpmath_compared": n, "mpmath_max_relative_error": worst, "mpmath_max_at": worst_at}


def run(exe: Path, a: float, b: float, samples: int) -> dict:
    stem = OUT / f"beta-{a.hex()}-{b.hex()}"
    started = time.time()
    proc = subprocess.run([str(exe), repr(a), repr(b), str(stem) + ".bin", str(stem) + ".txt", str(samples)],
                          cwd=ROOT, capture_output=True, text=True)
    row = {"a": a, "b": b, "exit_code": proc.returncode}
    if proc.stdout.strip():
        row.update(json.loads(proc.stdout.strip().splitlines()[-1]))
    if proc.returncode == 0:
        row.update(compare(a, b, Path(str(stem) + ".txt")))
    else:
        row["stderr"] = proc.stderr.strip()[-500:]
    row["wall_seconds"] = round(time.time() - started, 1)
    return row


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--date", default="2026-12-02")
    parser.add_argument("--samples", type=int, default=4000)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    objects = {o.stem: str(o) for o in kernels.build_objects()}
    OUT.mkdir(parents=True, exist_ok=True)
    exe = OUT / "beta-table-tool.exe"
    subprocess.run(["g++", *FLAGS, "src/beta_table_tool.cpp", objects["cr_log"], objects["cr_exp"],
                    objects["cr_expm1"], "-lmpfr", "-lgmp", "-o", str(exe)], cwd=ROOT, check=True)
    with ThreadPoolExecutor(args.workers) as pool:
        rows = list(pool.map(lambda p: run(exe, *p, args.samples), PARAMS))
    ok = all(r["exit_code"] == 0 and r["mpmath_max_relative_error"] <= 1e-9 for r in rows if "mpmath_compared" in r) \
        and all(r["exit_code"] == 0 for r in rows)
    sources = ["src/beta_oracle.hpp", "src/beta_table.hpp", "src/logquad_generator.hpp", "src/loglog_table.hpp",
               "src/gamma_oracle.hpp", "src/beta_table_tool.cpp", "scripts/run_beta_tables.py"]
    out = ROOT / "results" / args.date
    record = {"date": args.date, "all_certified_and_clean": ok, "rows": rows,
              "source_sha256": {s: hashlib.sha256((ROOT / s).read_bytes()).hexdigest() for s in sources}}
    (out / "beta-tables.json").write_text(json.dumps(record, indent=1), encoding="utf-8", newline="\n")
    md = ["# Certified monotone beta CDF tables", "",
          f"Run {args.date}. Each row passed the accuracy certificate of `beta-table-tool` (relative error <= the "
          "stated bound for every binary64 x with F(x) >= 2^-1000); monotonicity on all binary64 inputs is "
          "structural (`src/beta_table.hpp`). `mpmath max` is the largest relative error observed against "
          "mpmath `betainc` at 60 digits on the sampled inputs, and `reversals` counts order reversals among "
          "sampled adjacent pairs; both are measurements.", "",
          "| a | b | median split | pieces (left+right) | size | certified rel. error | mpmath max | "
          "adjacent pairs | reversals | ns/call | generate+verify s |",
          "| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for r in rows:
        if r["exit_code"]:
            md.append(f"| {r['a']} | {r['b']} | FAILED: {r.get('stderr', '')[:60]} | | | | | | | | |")
            continue
        md.append(f"| {r['a']} | {r['b']} | `{r['x_mid']}` | {r['left_pieces']:,}+{r['right_pieces']:,} | "
                  f"{r['bytes'] / 1024:.1f} KiB | {r['certified_relative_error']:.3g} | "
                  f"{r['mpmath_max_relative_error']:.3g} | {r['adjacent_pairs']:,} | {r['reversals']} | "
                  f"{r['ns_per_call']:.1f} | {r['generation_seconds'] + r['verification_seconds']:.1f} |")
    (out / "beta-tables.md").write_text("\n".join(md) + "\n", encoding="utf-8", newline="\n")
    for line in md[6:]:
        print(line)
    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
