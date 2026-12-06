"""Build and check the binary64-only correctly rounded normal CDF.

    python scripts/check_normal_cr64.py [--jobs 10] [--random-per-worker 25000]

normal_cdf_cr64 (src/normal_cr64.cpp) uses binary64 arithmetic only.  This
driver compares it bit-for-bit with the certified 256-bit MPFR evaluator
normal_cdf_rn, with every phase forced on its own as well, on
  * random inputs of the active range (log-uniform and uniform halves),
  * an even grid of (-38.25, 7.5),
  * the 25,765 near-midpoint inputs of results/raw/normal-midpoints,
  * the 128 nearest-midpoint inputs of the 2026-11-02 deep search plus the
    nearest stored case 0x1.910f7e7f3b0c7p-51,
  * boundary inputs (method switches, table edges, 2^-55, subnormal outputs);
checks the run-time constants against MPFR; profiles terms, radii and slack;
and times both evaluators.  It also runs a build with hardware FMA (-mfma)
and a build that always takes the exact fallback renormalisation
(-DMW_FORCE_EXACT_RENORM), and counts fallbacks in the normal build.
These are diagnostics: a returned value is correct by the exact midpoint
comparison, and termination for every input is proved in
docs/NORMAL_CR64_TERMINATION_KO.tex (with docs/NORMAL_TOTALITY_COMPLETE.tex).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import random
import struct
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "build" / "normal-cr64"
RAW = Path("results/raw/normal-cr64")
SOURCES = ["src/multiword_ball.hpp", "src/normal_cr64.hpp", "src/normal_cr64.cpp", "src/normal_cr64_tool.cpp",
           "src/normal_tail_table.hpp", "src/normal_total_certificate.hpp", "src/normal_checked.cpp",
           "scripts/check_normal_cr64.py"]
NEAREST_STORED = "0x1.910f7e7f3b0c7p-51"


def build(exe: Path, extra: list[str]) -> None:
    subprocess.run(["g++", "-std=c++17", "-O2", "-fno-fast-math", "-ffp-contract=off", "-Wall", "-Wextra",
                    *extra, "-Isrc", "-Ibuild", "src/normal_cr64_tool.cpp", "src/normal_cr64.cpp",
                    "src/normal_checked.cpp", "src/table.cpp", "src/sqrt2_rounding.cpp",
                    "build/core-erfc-for-tails.o", "-lmpfr", "-lgmp", "-o", str(exe)], cwd=ROOT, check=True)


def write_inputs(path: Path, xs: list[float]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(b"".join(struct.pack("<Bd", 0, x) for x in xs))


def hard_inputs() -> list[float]:
    deep = json.loads((ROOT / "results/2026-11-02/bruteforce-midpoints/deep.json").read_text(encoding="utf-8"))
    xs = [float.fromhex(e["x"]) if isinstance(e["x"], str) else float(e["x"]) for e in deep["hardest_inputs"]]
    return xs + [float.fromhex(NEAREST_STORED)]


def boundary_inputs() -> list[float]:
    centres = [2.0, -2.0, 3.0, -3.0, 5.0, -5.0, 6.0, -6.0, 7.5, -38.25, 2.0 ** -55, -2.0 ** -55,
               -37.5, -37.0, 1.0, -1.0, 0.5, -0.5, 7.0, -7.0]
    xs: list[float] = []
    for c in centres:
        lo = hi = c
        xs.append(c)
        for _ in range(4):
            lo, hi = math.nextafter(lo, -math.inf), math.nextafter(hi, math.inf)
            xs += [lo, hi]
    rng = random.Random(20261204)
    xs += [rng.uniform(-38.25, -37.4) for _ in range(400)]  # subnormal outputs
    return [x for x in xs if -38.25 < x < 7.5 and abs(x) > 2.0 ** -55]


def run(cmd: list[str]) -> dict:
    p = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    if p.returncode not in (0, 1) or not p.stdout.strip():
        raise RuntimeError(f"{cmd}: exit {p.returncode}: {p.stderr.strip()}")
    out = json.loads(p.stdout) if p.stdout.lstrip().startswith("{\"mode\":\"profile\"") else \
        [json.loads(line) for line in p.stdout.splitlines() if line.strip()]
    return {"command": [Path(cmd[0]).name, *cmd[1:]], "exit": p.returncode, "result": out}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--date", default="2026-12-05")
    parser.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    parser.add_argument("--random-per-worker", type=int, default=25000)
    parser.add_argument("--random-workers", type=int, default=8)
    parser.add_argument("--forced", type=int, default=20000)
    args = parser.parse_args()
    BUILD.mkdir(parents=True, exist_ok=True)
    exe, exe_fma = BUILD / "normal-cr64.exe", BUILD / "normal-cr64-fma.exe"
    exe_exact = BUILD / "normal-cr64-exact.exe"
    build(exe, [])
    build(exe_fma, ["-mfma"])
    build(exe_exact, ["-DMW_FORCE_EXACT_RENORM"])
    write_inputs(ROOT / RAW / "hard.bin", hard_inputs())
    write_inputs(ROOT / RAW / "boundary.bin", boundary_inputs())
    midpoints = "results/raw/normal-midpoints/inputs.bin"
    hard, boundary = (RAW / "hard.bin").as_posix(), (RAW / "boundary.bin").as_posix()
    e, f = str(exe), str(exe_fma)
    jobs = {"constants": [e, "constants"]}
    for w in range(args.random_workers):
        jobs[f"random-full-{w}"] = [e, "random", str(args.random_per_worker), str(1000 + w)]
    for words in (2, 3, 6):
        jobs[f"random-forced-{words}"] = [e, "random", str(args.forced), str(2000 + words), str(words)]
    jobs["grid-forced-6"] = [e, "grid", str(args.forced), "6"]
    jobs["grid-full"] = [e, "grid", str(args.forced)]
    for words in ("", "2", "3", "6"):
        jobs[f"midpoints-{words or 'full'}"] = [e, "file", midpoints] + ([words] if words else [])
        jobs[f"boundary-{words or 'full'}"] = [e, "file", boundary] + ([words] if words else [])
    for words in ("", "2", "3", "4", "5", "6"):
        jobs[f"hard-{words or 'full'}"] = [e, "file", hard] + ([words] if words else [])
    jobs["fma-random-full"] = [f, "random", str(args.random_per_worker), "3000"]
    jobs["fma-midpoints-6"] = [f, "file", midpoints, "6"]
    x = str(exe_exact)
    jobs["exact-random-full"] = [x, "random", str(args.forced), "4000"]
    jobs["exact-random-forced-6"] = [x, "random", str(args.forced // 4), "4006", "6"]
    jobs["exact-midpoints-6"] = [x, "file", midpoints, "6"]
    jobs["exact-hard-6"] = [x, "file", hard, "6"]
    jobs["exact-boundary-6"] = [x, "file", boundary, "6"]
    for words in (2, 3, 6):
        jobs[f"profile-{words}"] = [e, "profile", "4600", str(words)]
    started = time.time()
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = {name: pool.submit(run, cmd) for name, cmd in jobs.items()}
        results = {name: fut.result() for name, fut in futures.items()}
    timing = run([e, "time", "20000", "77"])  # alone, after the parallel jobs
    timing_fma = run([f, "time", "20000", "77"])

    comparisons = {k: v["result"][0] for k, v in results.items()
                   if k not in ("constants",) and not k.startswith("profile")}
    # A forced 2- to 5-word phase may legitimately leave an input undecided;
    # the 6-word phase (the last one) must decide every input.
    totals = {"inputs": 0, "agree": 0, "disagree": 0, "errors": 0, "undecided_forced_6": 0,
              "undecided_forced_lower": 0}
    for r in comparisons.values():
        totals["inputs"] += r["inputs"]
        totals["agree"] += r["agree"]
        totals["disagree"] += r["disagree"]
        totals["errors"] += r["errors"]
        key = "undecided_forced_6" if r["forced_words"] == 6 else "undecided_forced_lower"
        totals[key] += r["undecided"]
    full_phase: dict[str, int] = {}
    for k, r in comparisons.items():
        if r["forced_words"] == 0 and k.startswith(("random-full", "grid-full")):
            for words, n in r["deciding_words"].items():
                full_phase[words] = full_phase.get(words, 0) + n
    normal6 = [r for k, r in comparisons.items() if r["forced_words"] == 6 and not k.startswith("exact")]
    exact6 = [r for k, r in comparisons.items() if r["forced_words"] == 6 and k.startswith("exact")]
    slack6 = min(r["min_final_slack_bits"] for r in normal6)
    worst6 = max(r["max_log2_rel_radius"]["6"] for r in normal6)
    fallbacks = sum(r.get("exact_renorms", 0) for k, r in comparisons.items() if not k.startswith("exact"))
    constants_ok = all(c["ok"] for c in results["constants"]["result"])
    record = {
        "date": args.date,
        "kind": "diagnostic; correctness of returned values is the exact midpoint comparison, termination "
                "for every input is proved in docs/NORMAL_CR64_TERMINATION_KO.pdf",
        "summary": {**totals, "constants_ok": constants_ok,
                    "random_and_grid_full_deciding_words": full_phase,
                    "forced_6_max_log2_rel_radius": worst6, "forced_6_min_slack_bits": slack6,
                    "exact_fallbacks_in_normal_build": fallbacks,
                    "forced_exact_6_max_log2_rel_radius": max(r["max_log2_rel_radius"]["6"] for r in exact6),
                    "forced_exact_6_min_slack_bits": min(r["min_final_slack_bits"] for r in exact6),
                    "time_us_per_call": {"cr64": timing["result"][0]["cr64_us_per_call"],
                                         "cr64_mfma": timing_fma["result"][0]["cr64_us_per_call"],
                                         "rn256_mpfr": timing["result"][0]["rn256_us_per_call"]}},
        "jobs": results,
        "timing": [timing, timing_fma],
        "elapsed_seconds": round(time.time() - started, 1),
        "source_sha256": {s: hashlib.sha256((ROOT / s).read_bytes()).hexdigest() for s in SOURCES},
    }
    out = ROOT / "results" / args.date / "normal-cr64.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(record, indent=1), encoding="utf-8", newline="\n")
    print(json.dumps(record["summary"], indent=1))
    if totals["disagree"] or totals["errors"] or totals["undecided_forced_6"] or not constants_ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
