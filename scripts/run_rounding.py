"""Reproduce exact sqrt(2) division and checked normal-CDF rounding experiments."""
import argparse
from datetime import datetime
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys

root = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--skip-build", action="store_true")
parser.add_argument("--report-dir", default="results/2026-10-14")
args = parser.parse_args()
reports = root / args.report_dir
reports.mkdir(parents=True, exist_ok=True)
exe = root / "build/normal-checked.exe"


def run(command, name):
    with (reports / name).open("w", encoding="utf-8") as log:
        process = subprocess.Popen(command, cwd=root, stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, text=True, encoding="utf-8", errors="replace")
        for line in process.stdout:
            log.write(line)
            print(line, end="", flush=True)
        if process.wait() != 0:
            raise RuntimeError(f"command failed; see {name}")


if not args.skip_build:
    subprocess.run([sys.executable, "scripts/build.py"], cwd=root, check=True)
run([str(exe), "certify"], "shortcut-certificate.txt")
run([str(exe), "selftest", str(reports / "selftest.json")], "selftest.txt")
run([str(exe), "benchmark", str(reports / "benchmark.json")], "benchmark.txt")
checks = []
for x in ("-inf", "-40", "-38.5", "-37.5", "-10", "0", "8", "9", "inf", "nan"):
    result = subprocess.run([str(exe), "eval", x], cwd=root, check=True,
                            capture_output=True, text=True)
    checks.append({"x": x, "output": result.stdout.strip()})
test = json.loads((reports / "selftest.json").read_text(encoding="utf-8"))
for mode in ("divide", "eval"):
    result = subprocess.run([str(exe), mode, test["counterexample"]["x"]],
                            cwd=root, check=True, capture_output=True, text=True)
    checks.append({"x": test["counterexample"]["x"], "mode": mode, "output": result.stdout.strip()})
(reports / "cli-examples.json").write_text(json.dumps(checks,indent=2)+"\n",encoding="utf-8")
compiler = subprocess.run(["g++","--version"],capture_output=True,text=True,check=True).stdout.splitlines()[0]
cpu = subprocess.run(["powershell","-NoProfile","-Command","(Get-CimInstance Win32_Processor).Name"],
                     capture_output=True,text=True,check=True).stdout.strip()
paths = [root / "src" / name for name in (
    "sqrt2_rounding.hpp", "sqrt2_rounding.cpp", "normal_checked.hpp", "normal_checked.cpp",
    "normal_checked_tool.cpp", "table.cpp", "table.hpp")]
paths += [root / "vendor/core-math/erfc.c", root / "vendor/core-math/PROVENANCE.md",
          root / "scripts/build.py", Path(__file__).resolve()]
paths += [p for p in reports.glob("*") if p.is_file() and p.name != "manifest.json"]
manifest = {
    "recorded_at": datetime.now().astimezone().isoformat(),
    "cpu":cpu, "os":platform.platform(), "compiler":compiler,
    "mpfr_runtime":test["mpfr_version"],
    "proof_scope": {
        "sqrt2_division": "all finite binary64 inputs: exact integer comparisons and finite search",
        "normal_returned_values": "RN64(Phi(x)) conditional on CORE-MATH/MPFR contracts and specified FP environment",
        "normal_global_totality": "not established; unresolved inputs at budget throw without returning a number",
    },
    "default_precision_bits":96, "maximum_precision_bits":4096,
    "rounding":"nearest ties-to-even", "subnormal_mode":"gradual underflow",
    "flags":["-O2","-fno-fast-math","-ffp-contract=off"],
    "vendor_flags":["-msse4.1","-mavx","-mfma"],
    "files": {p.relative_to(root).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
}
(reports / "manifest.json").write_text(json.dumps(manifest,indent=2)+"\n",encoding="utf-8")
print(f"Reports recorded under {reports.relative_to(root)}")
