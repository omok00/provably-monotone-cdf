"""Build native implementations without changing PowerShell execution policy."""
from pathlib import Path
import subprocess

root = Path(__file__).resolve().parents[1]
build = root / "build"
build.mkdir(exist_ok=True)
flags = ["-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror", "-pedantic",
         "-fno-fast-math", "-ffp-contract=off"]


def run(args):
    subprocess.run(args, cwd=root, check=True)


run(["gcc", "-std=c11", "-O2", "-msse4.1", "-mavx", "-mfma", "-fno-fast-math", "-ffp-contract=off", "-c",
     "vendor/core-math/erfc.c", "-o", "build/core-erfc.o"])
run(["g++", *flags, "src/cdf.cpp", "src/main.cpp", "-lmpfr", "-lgmp", "-o", "build/cdf.exe"])
run(["g++", *flags, "src/table.cpp", "src/table_tool.cpp", "-lmpfr", "-lgmp",
     "-o", "build/table-tool.exe"])
run(["g++", *flags, "src/cdf.cpp", "src/table.cpp", "src/core_cdf.cpp", "src/research.cpp",
     "build/core-erfc.o", "-lmpfr", "-lgmp", "-o", "build/cdf-research.exe"])
run(["g++", *flags, "src/kernel_certificate.cpp", "-lmpfr", "-lgmp", "-o", "build/kernel-certificate.exe"])
run(["g++", *flags, "src/table.cpp", "src/core_cdf.cpp", "src/fast_main.cpp",
     "build/core-erfc.o", "-o", "build/cdf-fast.exe"])
run(["g++", *flags, "src/table.cpp", "src/sqrt2_rounding.cpp", "src/normal_checked.cpp",
     "src/normal_checked_tool.cpp", "build/core-erfc.o", "-lmpfr", "-lgmp", "-o", "build/normal-checked.exe"])
print("Built cdf.exe, table-tool.exe, cdf-research.exe, kernel-certificate.exe, cdf-fast.exe, normal-checked.exe")
