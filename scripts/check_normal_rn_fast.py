"""Build and check the fast front end of the certified normal CDF.

    python scripts/check_normal_rn_fast.py [--workers 10] [--per-worker 50000]

(1) contain: the continued-fraction enclosure of erfc(z), z >= 2.5, must
    contain MPFR's 400-bit directed erfc values.
(2) compare: normal_cdf_rn_fast and the certified normal_cdf_rn must agree
    bit-for-bit (parallel processes with distinct seeds).
(3) time: cost of the fast front end on uniform inputs of the active range.
These are diagnostics; the equality for every input is the enclosure argument
in src/normal_rn_fast.hpp together with docs/NORMAL_TOTALITY_COMPLETE.tex.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXE = ROOT / "build" / "normal-rn-fast" / "normal-rn-fast.exe"
SOURCES = ["src/normal_rn_fast.hpp", "src/normal_rn_fast.cpp", "src/normal_rn_fast_tool.cpp",
           "src/normal_total_certificate.hpp", "src/normal_checked.cpp", "src/normal_tail_table.hpp",
           "scripts/check_normal_rn_fast.py"]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--date", default="2026-12-02")
    parser.add_argument("--workers", type=int, default=10)
    parser.add_argument("--per-worker", type=int, default=50000)
    parser.add_argument("--contain", type=int, default=200000)
    args = parser.parse_args()
    EXE.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(["g++", "-std=c++17", "-O2", "-fno-fast-math", "-ffp-contract=off", "-Isrc", "-Ibuild",
                    "src/normal_rn_fast.cpp", "src/normal_rn_fast_tool.cpp", "src/table.cpp",
                    "src/sqrt2_rounding.cpp", "src/normal_checked.cpp", "build/core-erfc-for-tails.o",
                    "-lmpfr", "-lgmp", "-o", str(EXE)], cwd=ROOT, check=True)
    started = time.time()
    contain = json.loads(subprocess.run([str(EXE), "contain", str(args.contain)], cwd=ROOT, check=True,
                                        capture_output=True, text=True).stdout.splitlines()[-1])
    procs = [subprocess.Popen([str(EXE), "compare", str(args.per_worker), str(1000 + w)], cwd=ROOT,
                              stdout=subprocess.PIPE, text=True) for w in range(args.workers)]
    compare = [json.loads(p.communicate()[0].splitlines()[-1]) for p in procs]
    timing = json.loads(subprocess.run([str(EXE), "time", "50000"], cwd=ROOT, check=True,
                                       capture_output=True, text=True).stdout.splitlines()[-1])
    total = sum(c["inputs"] for c in compare)
    mismatches = sum(c["mismatches"] for c in compare)
    record = {
        "date": args.date,
        "kind": "diagnostic; equality for all inputs follows from the enclosure argument",
        "contain": contain,
        "compare": {"inputs": total, "mismatches": mismatches,
                    "continued_fraction": sum(c["continued_fraction"] for c in compare),
                    "mpfr_erfc_96": sum(c["mpfr_erfc_96"] for c in compare),
                    "fallback_to_certified": sum(c["fallback_to_certified"] for c in compare),
                    "certified_ns_per_call_median_worker": sorted(c["certified_ns_per_call"] for c in compare)[
                        len(compare) // 2],
                    "workers": compare},
        "timing_uniform_active_range": timing,
        "elapsed_seconds": round(time.time() - started, 1),
        "source_sha256": {s: hashlib.sha256((ROOT / s).read_bytes()).hexdigest() for s in SOURCES},
    }
    out = ROOT / "results" / args.date / "normal-rn-fast.json"
    out.write_text(json.dumps(record, indent=1), encoding="utf-8", newline="\n")
    print(json.dumps({k: record[k] for k in ("contain", "timing_uniform_active_range")}, indent=1))
    print({k: v for k, v in record["compare"].items() if k != "workers"})
    if contain["containment_failures"] or mismatches:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
