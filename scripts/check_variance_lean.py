"""Kernel-check formal/Variance.lean and record the axiom audit.

    python scripts/check_variance_lean.py

The file proves soundness of the variance calculus over the reals with an
abstract monotone rounding.  It is not a verification of binary64 arithmetic,
of monocdf/expr.py, or of generated C++.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
MAIN = ["soundness", "HasVar.sem", "endpoint_range_of_monotoneOn", "endpoint_range_of_antitoneOn",
        "piecewise_monotoneOn", "junction_of_single_comparison", "piecewise_monotoneOn_of_single_comparison",
        "exponential_cdf_monotone", "logistic_cdf_monotone", "gumbel_cdf_monotone",
        "rayleigh_cdf_monotoneOn", "studentT2_cdf_monotoneOn_Ici_one"]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    source = ROOT / "formal" / "Variance.lean"
    raw = source.read_text(encoding="utf-8")
    code = re.sub(r"/-.*?-/", "", raw, flags=re.S)
    code = re.sub(r"--[^\n]*", "", code)
    assert not re.search(r"\b(sorry|admit|axiom|native_decide|unsafe)\b", code)
    assert "debug.skipKernelTC" not in code
    declared = re.findall(r"(?m)^theorem\s+([\w.]+)", code)
    lake = ROOT / "build/tools/lean/lean-4.19.0-windows/bin/lake.exe"
    env = os.environ.copy()
    env["PATH"] = str(lake.parent) + os.pathsep + env["PATH"]
    run = subprocess.run([str(lake), "env", "lean", "Variance.lean"], cwd=ROOT / "formal", env=env,
                         capture_output=True, text=True, encoding="utf-8", errors="replace")
    out = ROOT / "results" / "2026-12-02"
    out.mkdir(parents=True, exist_ok=True)
    log = out / "variance-lean.log"
    log.write_text(run.stdout + run.stderr, encoding="utf-8", newline="\n")
    if run.returncode:
        raise RuntimeError(run.stdout + run.stderr)
    assert "error" not in run.stdout.lower() and "warning" not in run.stdout.lower()
    axioms = {}
    for match in re.finditer(r"'([\w.]+)' depends on axioms:\s*\[([^\]]*)\]", run.stdout):
        axioms[match[1]] = sorted(v.strip() for v in match[2].split(",") if v.strip())
    for match in re.finditer(r"'([\w.]+)' does not depend on any axioms", run.stdout):
        axioms[match[1]] = []
    assert all(set(v) <= ALLOWED for v in axioms.values())
    # Declarations inside nested namespaces are audited under their full names.
    missing = [name for name in declared if not any(full.endswith("." + name) for full in axioms)]
    assert not missing, missing
    assert len(axioms) == len(declared), (len(axioms), len(declared))
    assert all("CdfVariance." + name in axioms for name in MAIN)
    record = {
        "kernel_check_passed": True,
        "theorem_count": len(declared),
        "main_theorems": MAIN,
        "theorem_axioms": axioms,
        "no_admitted_proofs": True,
        "no_new_global_axioms": True,
        "model": "real numbers with an abstract monotone rounding; kernels modelled as rnd(f(t))",
        "outside_model": ["binary64 format", "infinities, NaN, signed zeros", "overflow and underflow",
                          "the Python checker and the generated C++"],
        "source_sha256": {p.relative_to(ROOT).as_posix(): sha(p)
                          for p in (source, Path(__file__).resolve(), ROOT / "formal/lean-toolchain",
                                    ROOT / "formal/lake-manifest.json")},
        "log_sha256": sha(log),
    }
    (out / "variance-lean.json").write_text(json.dumps(record, indent=1), encoding="utf-8", newline="\n")
    print(f"Kernel-checked {len(declared)} theorems in formal/Variance.lean; standard axioms only.")


if __name__ == "__main__":
    main()
