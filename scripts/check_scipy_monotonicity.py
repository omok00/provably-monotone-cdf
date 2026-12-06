"""Reproduce three binary64 CDF order reversals in a pinned SciPy environment.

Run from the repository root:
    uv run --no-project --python 3.12 --with scipy==1.18.1 \
        --with numpy==2.4.2 python scripts/check_scipy_monotonicity.py

Results can depend on the platform and library versions. A passing pair is not
a proof that a CDF is monotone over its entire input domain.
"""

import json
import platform
import sys

import numpy as np
import scipy
from scipy import stats


def main():
    cases = [
        ("stats.norm.cdf", {}, "-0x1.0db6c2454e090p+0", stats.norm.cdf),
        ("stats.Normal.cdf", {"mu": 0.0, "sigma": 1.0},
         "-0x1.0db6c2454e090p+0", stats.Normal(mu=0.0, sigma=1.0).cdf),
        ("stats.gamma.cdf", {"a": 0.1}, "0x1.5602f6b297665p-1",
         lambda x: stats.gamma.cdf(x, a=0.1)),
        ("stats.beta.cdf", {"a": 0.5, "b": 2.5}, "0x1.6490ef1063e18p-3",
         lambda x: stats.beta.cdf(x, a=0.5, b=2.5)),
    ]
    report = {
        "python": sys.version,
        "platform": platform.platform(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "cases": [],
    }
    for name, parameters, x_hex, cdf in cases:
        x = np.float64(float.fromhex(x_hex))
        next_x = np.nextafter(x, np.float64(np.inf))
        f0, f1 = float(cdf(x)), float(cdf(next_x))
        if not x < next_x:
            raise RuntimeError("Inputs must be strictly ordered.")
        if not (np.isfinite(f0) and np.isfinite(f1)):
            raise RuntimeError("This check requires finite CDF outputs.")
        pair = cdf(np.array([x, next_x], dtype=np.float64))
        report["cases"].append({
            "api": name, "parameters": parameters,
            "x": float(x), "next_x": float(next_x),
            "x_hex": float(x).hex(), "next_x_hex": float(next_x).hex(),
            "cdf_x": f0, "cdf_next_x": f1,
            "cdf_x_hex": f0.hex(), "cdf_next_x_hex": f1.hex(),
            "scalar_violation": f0 > f1,
            "vector_violation": bool(pair[0] > pair[1]),
            "decrease_in_ulps_at_cdf_x": (f0 - f1) / float(np.spacing(f0)),
        })
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
