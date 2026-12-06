"""Check constants and a tightness witness for the normal_core rank-ULP proof."""
from pathlib import Path
import hashlib
import json
import shutil
import subprocess

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "build/normal-ulp"
REPORT = ROOT / "results/2026-10-16/normal-ulp-certificate.json"
SOURCES = ["src/normal_ulp_certificate.cpp", "src/core_cdf.cpp", "src/table.cpp",
           "src/table.hpp", "vendor/core-math/erfc.c"]


def main():
    BUILD.mkdir(parents=True, exist_ok=True)
    REPORT.parent.mkdir(parents=True, exist_ok=True)
    before = {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}
    assert before["vendor/core-math/erfc.c"] == "53b96001983317d267b3d9867995a74fe21fffe44931d53cc51d0fd688fe9964"
    common = ["-O2", "-msse4.1", "-mavx", "-mfma", "-fno-fast-math", "-ffp-contract=off"]
    commands = [
        [shutil.which("gcc") or "gcc", "-std=c11", *common, "-c", "vendor/core-math/erfc.c",
         "-o", "build/normal-ulp/core-erfc.o"],
        [shutil.which("g++") or "g++", "-std=c++17", *common, "-Wall", "-Wextra", "-Werror", "-pedantic",
         "src/normal_ulp_certificate.cpp", "src/core_cdf.cpp", "src/table.cpp",
         "build/normal-ulp/core-erfc.o", "-lmpfr", "-lgmp", "-o", "build/normal-ulp/certificate.exe"],
    ]
    for command in commands:
        subprocess.run(command, cwd=ROOT, check=True)
    completed = subprocess.run(["build/normal-ulp/certificate.exe", REPORT.relative_to(ROOT).as_posix()],
                               cwd=ROOT, check=True, capture_output=True, text=True)
    print(completed.stdout, end="")
    (BUILD/"certificate.log").write_text(completed.stdout + completed.stderr, encoding="utf-8")
    for name, digest in before.items():
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest() != digest:
            raise RuntimeError("Source changed during certification: " + name)
    report = json.loads(REPORT.read_text())
    report["source_sha256"] = before
    report["build_commands"] = commands
    report["executable_sha256"] = hashlib.sha256((BUILD/"certificate.exe").read_bytes()).hexdigest()
    REPORT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print("Certificate:", REPORT)


if __name__ == "__main__":
    main()
