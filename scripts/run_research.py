"""Reproduce certificates, diagnostics, and local timings; keep a hashed manifest."""
import argparse
from datetime import datetime
import hashlib
import json
import math
from pathlib import Path
import platform
import shutil
import struct
import subprocess

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--skip-build", action="store_true")
parser.add_argument("--regenerate", action="store_true", help="replace generated tables")
parser.add_argument("--report-dir", default="results/2026-10-05")
args = parser.parse_args()
reports = ROOT / args.report_dir
reports.mkdir(parents=True, exist_ok=True)
tables = ROOT / "build/tables"


def run(command, log=None, expected=0):
    if log is None:
        subprocess.run(command, cwd=ROOT, check=True)
        return ""
    completed = subprocess.run(command, cwd=ROOT, text=True, encoding="utf-8",
                               errors="replace", stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    (reports / log).write_text(completed.stdout, encoding="utf-8")
    print(completed.stdout, end="", flush=True)
    if completed.returncode != expected:
        raise RuntimeError(f"{command[0]} returned {completed.returncode}, expected {expected}")
    return completed.stdout


def executable(name):
    return str(ROOT / "build" / (name + ".exe"))


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


if not args.skip_build:
    run(["python", "scripts/build.py"])
mode = "generate" if args.regenerate or not all(
    (tables / f"{name}.mcdf").exists() for name in ("normal", "gamma2", "poisson4")) else "verify"
run([executable("table-tool"), mode, str(tables)])
run([executable("kernel-certificate"), str(reports / "kernel-certificate.json")])
run([executable("cdf-research"), "selftest", str(tables), str(reports / "selftest.json")])
run([executable("cdf-research"), "benchmark", str(tables), str(reports / "benchmark.json")])
run([executable("cdf-research"), "naive-scan"], "naive-scan.txt")

# An ordered table with a wrong endpoint must not pass the accuracy verifier.
negative = ROOT / "build/certificate-negative-case"
negative.mkdir(exist_ok=True)
data = bytearray((tables / "normal.mcdf").read_bytes())
original = struct.unpack_from("<d", data, 32)[0]
struct.pack_into("<d", data, 32, math.nextafter(original, math.inf))
(negative / "normal.mcdf").write_bytes(data)
rejection = run([executable("table-tool"), "verify", str(negative)], "negative-certificate.txt", expected=1)
if "incorrect first endpoint" not in rejection:
    raise RuntimeError("tampered endpoint was not rejected for the expected reason")

# Exercise the standalone binary, including the newly extended normal domain.
smoke = []
for method, x, expected in [
    ("normal-core", "-37.5", "positive"),
    ("normal-core", "-inf", 0.0), ("normal-core", "inf", 1.0),
    ("normal-core", "nan", "nan"), ("normal-core", "0x0.0000000000001p-1022", 0.5),
    ("normal-table", "-11", 0.0), ("normal-table", "8", 1.0),
    ("gamma2-table", "-1", 0.0), ("gamma2-table", "30", 1.0),
    ("poisson4-table", "40", 1.0), ("poisson4-sum", "-1", 0.0),
    ("poisson4-sum", "40", 1.0),
]:
    completed = subprocess.run([executable("cdf-fast"), method, x, str(tables)],
                               cwd=ROOT, check=True, capture_output=True, text=True)
    value = float(completed.stdout.split()[0])
    if expected == "positive":
        assert 0 < value < 1
    elif expected == "nan":
        assert math.isnan(value)
    else:
        assert value == expected
    smoke.append({"method": method, "input": x, "output": completed.stdout.strip()})
write_json(reports / "runtime-smoke.json", smoke)

objdump = subprocess.run(["objdump", "-p", executable("cdf-fast")],
                         check=True, text=True, capture_output=True).stdout
dlls = [line.split("DLL Name:", 1)[1].strip() for line in objdump.splitlines() if "DLL Name:" in line]
assert not any("mpfr" in name.lower() or "gmp" in name.lower() for name in dlls)

artifacts = {}
for name in ("normal", "gamma2", "poisson4"):
    shutil.copyfile(tables / f"{name}.certificate.json", reports / f"{name}.certificate.json")
    table_path = tables / f"{name}.mcdf"
    artifacts[table_path.relative_to(ROOT).as_posix()] = {
        "bytes": table_path.stat().st_size, "sha256": sha256(table_path)}
for folder in ("src", "vendor/core-math"):
    for path in sorted((ROOT / folder).rglob("*")):
        if path.is_file():
            artifacts[path.relative_to(ROOT).as_posix()] = {"sha256": sha256(path)}
for path in [ROOT / "scripts/build.py", Path(__file__).resolve()]:
    artifacts[path.relative_to(ROOT).as_posix()] = {"sha256": sha256(path)}
for path in sorted(reports.glob("*.json")):
    if path.name != "manifest.json":
        artifacts[path.relative_to(ROOT).as_posix()] = {"sha256": sha256(path)}
compiler = subprocess.run(["g++", "--version"], check=True, capture_output=True, text=True).stdout.splitlines()[0]
cpu = subprocess.run(["powershell", "-NoProfile", "-Command",
                      "(Get-CimInstance Win32_Processor).Name"],
                     check=True, capture_output=True, text=True).stdout.strip()
cert = json.loads((reports / "kernel-certificate.json").read_text(encoding="utf-8"))
manifest = {
    "recorded_at": datetime.now().astimezone().isoformat(),
    "cpu": cpu, "os": platform.platform(), "compiler": compiler,
    "mpfr_runtime_version": cert["mpfr_version"], "offline_precision_bits": 256,
    "cpp_flags": ["-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror", "-pedantic",
                  "-fno-fast-math", "-ffp-contract=off"],
    "vendor_c_flags": ["-std=c11", "-O2", "-msse4.1", "-mavx", "-mfma",
                       "-fno-fast-math", "-ffp-contract=off"],
    "fp_assumptions": ["IEEE binary64", "nearest ties-to-even", "gradual underflow",
                       "no excess precision", "unchanged FP environment during evaluation"],
    "runtime_dll_dependencies": dlls,
    "certificate_kind": "mathematical structural proof plus MPFR directed interval checker; no proof assistant",
    "kernel_dependency": "pinned CORE-MATH correctly-rounded erfc contract",
    "accuracy_domains": {"normal_table": "x >= -10", "gamma_shape2_scale1_table": "x >= binary64(0.01)",
                         "poisson_lambda4_table_and_sum": "x >= 0", "normal_core": "x >= -37.5"},
    "rng": "std::mt19937_64", "seed": 20261005,
    "benchmark": {"inputs_per_distribution": 2000, "distribution": "uniform over table interior domain",
                  "warmup_inputs": 100, "baseline_rounds": 1, "native_rounds": 100,
                  "scope": "one local warm repeated-input timing; excludes table load/generation"},
    "table_pass": mode,
    "negative_case": "first normal endpoint increased by one binary64 step; ordered but rejected",
    "artifacts": artifacts,
}
write_json(reports / "manifest.json", manifest)
print(f"Reports and SHA-256 manifest written to {reports.relative_to(ROOT)}")
