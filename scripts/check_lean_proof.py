"""Compile the Lean proof project and audit every project's theorem axioms.

Usage: python scripts/check_lean_proof.py [--lake PATH]
Bootstrap on a fresh machine: install the pinned Lean toolchain, then run
`lake update` inside formal/ to obtain mathlib and its compiled cache.
"""
from __future__ import annotations

import argparse
from datetime import datetime
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT / "formal"
BUILD = ROOT / "build" / "lean-audit"
RESULTS = ROOT / "results" / "2026-10-15"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def qualified_theorems(text: str) -> list[str]:
    """Theorem names relative to `CdfProof`, following namespace/section nesting
    (e.g. `Cr64.InBall.mono` for `theorem InBall.mono` inside `namespace Cr64`)."""
    stack: list[tuple[str, str]] = []
    names = []
    for line in text.splitlines():
        stripped = line.strip()
        m = re.match(r"namespace\s+([\w.]+)", stripped)
        if m:
            stack.append(("namespace", m.group(1)))
            continue
        if re.match(r"(noncomputable\s+)?section\b", stripped):
            stack.append(("section", ""))
            continue
        if re.match(r"end\b", stripped) and stack:
            stack.pop()
            continue
        m = re.match(r"theorem\s+([\w.']+)", line)
        if m:
            parts = [n for kind, n in stack if kind == "namespace"]
            full = ".".join(parts + [m.group(1)])
            if not full.startswith("CdfProof."):
                raise SystemExit(f"Theorem outside namespace CdfProof: {full}")
            names.append(full[len("CdfProof."):])
    return names


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lake", type=Path)
    parser.add_argument("--results-dir", type=Path, default=RESULTS,
                        help="Keep a new audit separate from historical reports.")
    args = parser.parse_args()
    local = ROOT / "build/tools/lean/lean-4.19.0-windows/bin/lake.exe"
    compiler = str(args.lake) if args.lake else (
        str(local) if local.is_file() else shutil.which("lake")
    )
    if not compiler:
        raise SystemExit("Lake not found. Install Lean or pass --lake PATH.")
    env = os.environ.copy()
    env["PATH"] = str(Path(compiler).resolve().parent) + os.pathsep + env["PATH"]
    BUILD.mkdir(parents=True, exist_ok=True)
    results = args.results_dir.resolve()
    results.mkdir(parents=True, exist_ok=True)
    source_files = sorted((PROJECT / "CdfProof").glob("*.lean")) + [PROJECT / "CdfProof.lean"]
    theorem_names = []
    initial_hashes = {p: sha256(p) for p in source_files}
    for path in source_files:
        text = path.read_text(encoding="utf-8")
        uncommented = re.sub(r"/\-.*?\-/", "", text, flags=re.S)
        uncommented = re.sub(r"--[^\n]*", "", uncommented)
        if re.search(r"\b(sorry|admit|axiom|native_decide|unsafe)\b", uncommented):
            raise SystemExit(f"Unproved/unsafe proof escape in {path}")
        if "debug.skipKernelTC" in uncommented:
            raise SystemExit(f"Kernel-checking escape in {path}")
        theorem_names.extend(qualified_theorems(uncommented))

    def run(arguments: list[str], log: Path | None = None) -> str:
        result = subprocess.run([compiler, *arguments], cwd=PROJECT, env=env,
                                capture_output=True, text=True, encoding="utf-8",
                                errors="replace")
        output = result.stdout + result.stderr
        if log:
            log.write_text(output, encoding="utf-8")
        if result.returncode:
            print(output, flush=True)
            raise SystemExit(result.returncode)
        return output

    version = run(["env", "lean", "--version"]).strip()
    if "version 4.19.0," not in version:
        raise SystemExit(f"Unexpected Lean version: {version}")
    build_log = results / "lean-proof-build.log"
    print("Building the pinned Lean project...", flush=True)
    run(["build"], build_log)
    audit_source = BUILD / "Audit.lean"
    audit_source.write_text(
        "import CdfProof\n\n" + "".join(
            f"#print axioms CdfProof.{name}\n" for name in theorem_names
        ), encoding="utf-8"
    )
    axiom_log = results / "lean-proof-axioms.log"
    output = run(["env", "lean", str(audit_source)], axiom_log)
    if any(sha256(p) != digest for p, digest in initial_hashes.items()):
        raise SystemExit("Proof sources changed during checking; rerun the audit.")
    axioms = {}
    for name in theorem_names:
        full_name = f"CdfProof.{name}"
        match = re.search(
            re.escape("'" + full_name + "'") +
            r" depends on axioms:\s*\[([^\]]*)\]", output
        )
        if match:
            deps = {x.strip() for x in match.group(1).split(",") if x.strip()}
        elif f"'{full_name}' does not depend on any axioms" in output:
            deps = set()
        else:
            raise SystemExit(f"Missing kernel axiom report for {full_name}")
        if deps - ALLOWED_AXIOMS:
            raise SystemExit(f"Unexpected axiom dependency for {full_name}: {deps}")
        axioms[full_name] = sorted(deps)
    mathlib = PROJECT / ".lake/packages/mathlib"
    rev = subprocess.run(["git", "rev-parse", "HEAD"], cwd=mathlib,
                         capture_output=True, text=True, check=True).stdout.strip()
    report = {
        "recorded_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        "lean_version": version,
        "mathlib_revision": rev,
        "project_build_passed": True,
        "kernel_axiom_audit_passed": True,
        "theorem_count": len(theorem_names),
        "sorry_or_admit_in_project": False,
        "new_global_axioms": False,
        "native_decide_used": False,
        "allowed_foundational_axioms": sorted(ALLOWED_AXIOMS),
        "theorem_axioms": axioms,
        "remaining_assumptions_and_work": [
            "The abstract nearest-value selector is not linked to all binary64 bit patterns.",
            "erfc antitonicity is a theorem parameter, not an analytic erfc construction here.",
            "MPFR directed-rounding contracts are explicit DirectedOps fields.",
            "The local interval theorem needs only the inequalities for concrete finite calls.",
            "Binary64 neighbor spacing and tie parity remain hypotheses of halving lemmas.",
            "The C++/BitVec/assembly refinement and library binaries are not verified.",
            "Normal CDF successful numerical totality and the 4096-bit bound are not proved.",
            "Cr64 (binary64-only evaluator): exactness of two_sum/two_prod, the standard rounding "
            "model, Phi = 1/2 + phi*S, Laplace's positive Mills-ratio tails, the 2^-180 certificate "
            "and the C++-to-model correspondence are theorem parameters.",
            "CrFamilies (39-family evaluator): ball arithmetic and the C++ kernels are modelled by "
            "the Enclosures structure (a parameter); the transcendence theorems (Lindemann-Weierstrass, "
            "Gelfond-Schneider, Niven) and Schanuel's conjecture are cited, not formalized; the "
            "Open families (erf/incomplete gamma/beta) have no termination proof.",
        ],
        "cpp_end_to_end_verified": False,
        "normal_successful_totality_proved": False,
        "source_sha256": {str(p.relative_to(ROOT)): sha256(p) for p in source_files},
        "lake_manifest_sha256": sha256(PROJECT / "lake-manifest.json"),
        "build_log_sha256": sha256(build_log),
        "axiom_log_sha256": sha256(axiom_log),
    }
    destination = results / "lean-proof-audit.json"
    destination.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n",
                           encoding="utf-8")
    print(f"Verified {len(theorem_names)} theorems; no sorry/admit or new global axioms.")
    print(f"Report: {destination}")


if __name__ == "__main__":
    main()
