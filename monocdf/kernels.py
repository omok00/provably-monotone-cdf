"""Build and load the correctly rounded kernels used by the checker.

The shared library contains the vendored CORE-MATH binary64 functions and four
IEEE primitives.  Python's own ``+ - *`` on floats are IEEE binary64
round-to-nearest operations and are used directly.
"""
from __future__ import annotations

import ctypes
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "build" / "monocdf"
CFLAGS = ["-O2", "-msse4.1", "-mavx", "-mfma", "-fno-fast-math", "-ffp-contract=off"]
KERNEL_SOURCES = {
    "exp": "vendor/core-math/binary64/exp/exp.c",
    "expm1": "vendor/core-math/binary64/expm1/expm1.c",
    "log": "vendor/core-math/binary64/log/log.c",
    "log1p": "vendor/core-math/binary64/log1p/log1p.c",
    "erf": "vendor/core-math/binary64/erf/erf.c",
    "erfc": "vendor/core-math/erfc.c",
    "atanpi": "vendor/core-math/binary64/atanpi/atanpi.c",
    "asinpi": "vendor/core-math/binary64/asinpi/asinpi.c",
    "pow": "vendor/core-math/binary64/pow/pow.c",
}


def object_path(name: str) -> Path:
    return BUILD / f"cr_{name}.o"


def build_objects(force: bool = False) -> list[Path]:
    BUILD.mkdir(parents=True, exist_ok=True)
    objects = []
    for name, source in KERNEL_SOURCES.items():
        out = object_path(name)
        src = ROOT / source
        if force or not out.exists() or out.stat().st_mtime < src.stat().st_mtime:
            subprocess.run(["gcc", "-std=gnu11", *CFLAGS, "-w", "-c", str(src), "-o", str(out)],
                           cwd=ROOT, check=True)
        objects.append(out)
    helper = BUILD / "fl_helpers.o"
    src = ROOT / "monocdf" / "fl_helpers.c"
    if force or not helper.exists() or helper.stat().st_mtime < src.stat().st_mtime:
        subprocess.run(["gcc", "-std=gnu11", *CFLAGS, "-c", str(src), "-o", str(helper)],
                       cwd=ROOT, check=True)
    objects.append(helper)
    return objects


def build_library(force: bool = False) -> Path:
    objects = build_objects(force)
    dll = BUILD / "monocdf_kernels.dll"
    if force or not dll.exists() or any(dll.stat().st_mtime < o.stat().st_mtime for o in objects):
        subprocess.run(["gcc", "-shared", "-static", "-o", str(dll), *map(str, objects)],
                       cwd=ROOT, check=True)
    return dll


_lib = None


def lib():
    global _lib
    if _lib is None:
        handle = ctypes.CDLL(str(build_library()))
        d = ctypes.c_double
        for name in ("exp", "expm1", "log", "log1p", "erf", "erfc", "atanpi", "asinpi"):
            f = getattr(handle, "cr_" + name)
            f.restype, f.argtypes = d, [d]
        handle.cr_pow.restype, handle.cr_pow.argtypes = d, [d, d]
        handle.fl_div.restype, handle.fl_div.argtypes = d, [d, d]
        handle.fl_fma.restype, handle.fl_fma.argtypes = d, [d, d, d]
        handle.fl_sqrt.restype, handle.fl_sqrt.argtypes = d, [d]
        handle.fl_floor.restype, handle.fl_floor.argtypes = d, [d]
        _lib = handle
    return _lib
