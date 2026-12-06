"""Scan SciPy CDFs for adjacent-input order reversals in a pinned environment.

Run from the repository root:
    uv run --no-project --python 3.12 --with scipy==1.18.1 \
        --with numpy==2.4.2 python scripts/scan_scipy_monotonicity.py

For every distribution with fixed parameters the script evaluates the CDF on a
deterministic sample of binary64 inputs x and on nextafter(x, +inf), and counts
the pairs whose two outputs are finite and strictly decreasing. Discrete
distributions are tested on consecutive integers k, k + 1 instead. The largest
decreases are kept as counterexamples and re-evaluated with scalar calls.

Outputs: results/2026-12-02/scipy-scan.json and results/2026-12-02/scipy-scan.md.

Results can depend on the platform and library versions. This is a diagnostic
of one sample: zero observed violations is not a proof that a CDF is monotone
over its entire input domain.
"""

import argparse
import collections
import concurrent.futures
import datetime
import functools
import json
import math
import os
import pathlib
import platform
import sys
import time
import traceback
import warnings
import zlib

import numpy as np
import scipy
from scipy import stats

BASE_SEED = 20261202
DEFAULT_INPUTS = 2_000_000
DEFAULT_OUT_DIR = "results/2026-12-02"
CHUNK = 1 << 18
TOP = 5
LOG10_2 = math.log10(2.0)
MIN_SUBNORMAL = 5e-324
MAX_FLOAT = sys.float_info.max

COMMAND = ("uv run --no-project --python 3.12 --with scipy==1.18.1 "
           "--with numpy==2.4.2 python scripts/scan_scipy_monotonicity.py")

# SciPy's standard parameterization with loc=0 and scale=1 throughout.
CONTINUOUS_CASES = [
    ("norm", {}), ("expon", {}), ("logistic", {}), ("cauchy", {}),
    ("laplace", {}), ("gumbel_r", {}), ("gumbel_l", {}),
    ("weibull_min", {"c": 0.5}), ("weibull_min", {"c": 1.5}),
    ("weibull_min", {"c": 3}),
    ("rayleigh", {}), ("lognorm", {"s": 0.5}), ("lognorm", {"s": 1}),
    ("halfnorm", {}), ("pareto", {"b": 2.5}), ("lomax", {"c": 2.5}),
    ("fisk", {"c": 3}), ("gompertz", {"c": 1}), ("arcsine", {}),
    ("powerlaw", {"a": 2.5}), ("levy", {}), ("uniform", {}),
    ("triang", {"c": 0.3}), ("genlogistic", {"c": 2.5}),
    ("burr12", {"c": 2, "d": 3}),
    ("t", {"df": 1}), ("t", {"df": 2}), ("t", {"df": 3}), ("t", {"df": 10}),
    ("gamma", {"a": 0.1}), ("gamma", {"a": 0.5}), ("gamma", {"a": 2}),
    ("gamma", {"a": 3.7}), ("gamma", {"a": 50}),
    ("beta", {"a": 0.5, "b": 2.5}), ("beta", {"a": 2, "b": 3}),
    ("beta", {"a": 5, "b": 1.5}),
    ("chi2", {"df": 1}), ("chi2", {"df": 3}), ("chi2", {"df": 10}),
    ("maxwell", {}), ("invgauss", {"mu": 1}), ("f", {"dfn": 5, "dfd": 7}),
]
DISCRETE_CASES = [
    ("poisson", {"mu": 4}), ("poisson", {"mu": 30.5}),
    ("binom", {"n": 50, "p": 0.3}), ("geom", {"p": 0.2}),
    ("nbinom", {"n": 5, "p": 0.4}),
]

# Requested number of inputs for cases that are too slow at DEFAULT_INPUTS.
# Keyed by case label; the reason is copied into the outputs.
REDUCED_INPUTS = {}

# Continuous sample, part (i): quantile inputs, as (component, fraction of the
# requested inputs drawn). Part (ii), the two log-magnitude components, then
# supplies in equal shares the inputs still missing after duplicates,
# non-finite values and values outside the support have been dropped.
QUANTILE_MIX = (
    ("ppf_uniform_u", 0.25),            # x = ppf(u), u uniform on [0, 1)
    ("ppf_log_lower_tail", 0.20),       # x = ppf(q), q log-uniform [1e-308, .5]
    ("isf_log_upper_tail_near", 0.10),  # x = isf(q), q log-uniform [1e-17, .5]
    ("isf_log_upper_tail_far", 0.05),   # x = isf(q), q log-uniform [1e-308, .5]
)
MAGNITUDE_COMPONENTS = ("log_magnitude_focused", "log_magnitude_wide")
MAX_FILL_ROUNDS = 50
COMPONENT_NOTES = {
    "ppf_uniform_u": "x = ppf(u) with u uniform on [0, 1)",
    "ppf_log_lower_tail":
        "x = ppf(q) with q log-uniform on [1e-308, 0.5]",
    "isf_log_upper_tail_near":
        "x = isf(q) with q log-uniform on [1e-17, 0.5]; isf(q) stands for "
        "ppf(1 - q) so that 1 - q does not have to be formed in binary64",
    "isf_log_upper_tail_far":
        "x = isf(q) with q log-uniform on [1e-308, 0.5]",
    "log_magnitude_focused":
        "distance from each finite support endpoint (|x| with a random sign "
        "when the support is the whole line) log-uniform between the "
        "smallest and largest nonzero distance seen in the quantile inputs",
    "log_magnitude_wide":
        "same construction with the distance log-uniform across the whole "
        "binary64 range, from half the spacing at the endpoint (2**-1074 at "
        "0) up to the support width or the largest finite binary64 number",
    "contiguous_integers":
        "discrete: every integer k from (support minimum - 10) to (support "
        "maximum + 10); for an unbounded support, to (support minimum + 2K "
        "+ 100) where K is the first power of two with "
        "sf(support minimum + K) <= 1e-300",
    "far_upper_log_integers":
        "discrete: integers k log-uniform between the end of the contiguous "
        "range and 2**52",
}
DISCRETE_FAR_INPUTS = 10_000
HISTOGRAM_EDGES = (1.0, 2.0, 4.0, 16.0, 1024.0)
HISTOGRAM_LABELS = ("(0,1]", "(1,2]", "(2,4]", "(4,16]", "(16,1024]", ">1024")


def case_label(name, parameters):
    if not parameters:
        return name
    inner = ", ".join(f"{key}={value!r}" for key, value in parameters.items())
    return f"{name}({inner})"


def number(value):
    """Return a JSON-safe number: non-finite values become their repr."""
    value = float(value)
    return value if math.isfinite(value) else repr(value)


class FlagLog:
    """Counts numpy floating-point flag reports instead of printing them."""

    def __init__(self):
        self.counts = collections.Counter()

    def write(self, message):
        self.counts[message.strip()] += 1


def tail_probabilities(rng, size, decades):
    """q = 10**-t, t uniform: log-uniform on [10**-decades, 0.5]."""
    return 10.0 ** -rng.uniform(LOG10_2, decades, size)


def log_uniform(rng, size, low, high):
    """Positive numbers, log-uniform between low and high."""
    return np.exp2(rng.uniform(np.log2(low), np.log2(high), size))


def magnitude_inputs(rng, size, a, b, quantile_x, focused):
    """Inputs placed at log-uniform distances from the support endpoints."""
    if np.isfinite(a) and np.isfinite(b):
        sides = [("plus", a, size - size // 2), ("minus", b, size // 2)]
    elif np.isfinite(a):
        sides = [("plus", a, size)]
    elif np.isfinite(b):
        sides = [("minus", b, size)]
    else:
        sides = [("signed", 0.0, size)]
    width = b - a if np.isfinite(b - a) else MAX_FLOAT
    parts = []
    for kind, anchor, count in sides:
        low = MIN_SUBNORMAL if anchor == 0.0 else np.spacing(abs(anchor)) / 2
        high = width
        if focused:
            if kind == "plus":
                distance = quantile_x - anchor
            elif kind == "minus":
                distance = anchor - quantile_x
            else:
                distance = np.abs(quantile_x)
            distance = distance[np.isfinite(distance) & (distance > 0.0)]
            if distance.size:
                low, high = float(distance.min()), float(distance.max())
        magnitude = log_uniform(rng, count, low, high)
        if kind == "plus":
            parts.append(anchor + magnitude)
        elif kind == "minus":
            parts.append(anchor - magnitude)
        else:
            sign = rng.integers(0, 2, count) * 2.0 - 1.0
            parts.append(sign * magnitude)
    return np.concatenate(parts)


def distinct_in_support(x, component, a, b):
    """Finite inputs inside [a, b] without repeats, kept in draw order."""
    keep = np.isfinite(x) & (x >= a) & (x <= b)
    x, component = x[keep], component[keep]
    first = np.sort(np.unique(x, return_index=True)[1])
    return x[first], component[first]


def build_continuous_sample(dist, parameters, requested, rng):
    a, b = (float(v) for v in dist.support(**parameters))
    names = [name for name, _ in QUANTILE_MIX] + list(MAGNITUDE_COMPONENTS)
    counts = [int(requested * fraction) for _, fraction in QUANTILE_MIX]
    drawn = np.concatenate([
        dist.ppf(rng.random(counts[0]), **parameters),
        dist.ppf(tail_probabilities(rng, counts[1], 308.0), **parameters),
        dist.isf(tail_probabilities(rng, counts[2], 17.0), **parameters),
        dist.isf(tail_probabilities(rng, counts[3], 308.0), **parameters),
    ]).astype(np.float64)
    finite = np.isfinite(drawn)
    outside = finite & ~((drawn >= a) & (drawn <= b))
    x, component = distinct_in_support(
        drawn, np.repeat(np.arange(4, dtype=np.int8), counts), a, b)
    quantile_x = x

    # Fill up to `requested` distinct inputs with log-magnitude inputs.
    magnitude_drawn = rounds = 0
    while x.size < requested and rounds < MAX_FILL_ROUNDS:
        need = requested - x.size
        draw = need + need // 4 + 1024
        sizes = [draw - draw // 2, draw // 2]
        new = np.concatenate([
            magnitude_inputs(rng, sizes[0], a, b, quantile_x, True),
            magnitude_inputs(rng, sizes[1], a, b, quantile_x, False)])
        new_component = np.repeat(np.array([4, 5], dtype=np.int8), sizes)
        order = rng.permutation(draw)
        new, new_component = distinct_in_support(
            new[order], new_component[order], a, b)
        fresh = ~np.isin(new, x)
        x = np.concatenate([x, new[fresh][:need]])
        component = np.concatenate([component, new_component[fresh][:need]])
        magnitude_drawn += draw
        rounds += 1

    order = np.argsort(x, kind="stable")
    x0 = x[order]
    return {
        "x0": x0,
        "x1": np.nextafter(x0, np.inf),
        "component": component[order],
        "component_names": names,
        "support": [repr(a), repr(b)],
        "inputs_requested": int(requested),
        "quantile_inputs_drawn": int(drawn.size),
        "quantile_inputs_nonfinite_dropped": int(np.count_nonzero(~finite)),
        "quantile_inputs_outside_support_dropped":
            int(np.count_nonzero(outside)),
        "quantile_inputs_distinct": int(quantile_x.size),
        "magnitude_inputs_drawn": int(magnitude_drawn),
        "magnitude_fill_rounds": int(rounds),
    }


def build_discrete_sample(dist, parameters, rng):
    a, b = (float(v) for v in dist.support(**parameters))
    low = int(a) - 10
    if np.isfinite(b):
        high = int(b) + 10
    else:
        offset = 1
        while (offset < 2**40
               and float(dist.sf(a + offset, **parameters)) > 1e-300):
            offset *= 2
        high = int(a) + 2 * offset + 100
    contiguous = np.arange(low, high + 1, dtype=np.float64)
    far = np.floor(log_uniform(rng, DISCRETE_FAR_INPUTS, high + 1.0, 2.0**52))
    x = np.concatenate([contiguous, far])
    component = np.repeat(np.arange(2, dtype=np.int8),
                          [contiguous.size, far.size])
    x0, first = np.unique(x, return_index=True)
    return {
        "x0": x0,
        "x1": x0 + 1.0,
        "component": component[first],
        "component_names": ["contiguous_integers", "far_upper_log_integers"],
        "support": [repr(a), repr(b)],
        "contiguous_range": [low, high],
        "inputs_requested": int(x.size),
        "inputs_duplicate_dropped": int(x.size - x0.size),
    }


def evaluate(cdf, x):
    out = np.empty(x.shape, dtype=np.float64)
    for start in range(0, x.size, CHUNK):
        out[start:start + CHUNK] = cdf(x[start:start + CHUNK])
    return out


def verify_counterexample(cdf, x, next_x, f0, f1):
    """Repeat one pair with scalar calls and with a length-2 array call."""
    x, next_x = np.float64(x), np.float64(next_x)
    s0, s1 = float(cdf(x)), float(cdf(next_x))
    pair = np.asarray(cdf(np.array([x, next_x], dtype=np.float64)))
    scalar_violation = bool(np.isfinite(s0) and np.isfinite(s1) and s0 > s1)
    return {
        "x": float(x), "next_x": float(next_x),
        "x_hex": float(x).hex(), "next_x_hex": float(next_x).hex(),
        "cdf_x": float(f0), "cdf_next_x": float(f1),
        "cdf_x_hex": float(f0).hex(), "cdf_next_x_hex": float(f1).hex(),
        "decrease_in_ulps_at_cdf_x":
            float((f0 - f1) / np.spacing(abs(f0))),
        "decrease_absolute": float(f0 - f1),
        "scalar_cdf_x": number(s0), "scalar_cdf_next_x": number(s1),
        "scalar_cdf_x_hex": s0.hex(), "scalar_cdf_next_x_hex": s1.hex(),
        "scalar_matches_vectorized": bool(s0 == f0 and s1 == f1),
        "scalar_violation": scalar_violation,
        "vector_violation": bool(pair[0] > pair[1]),
        "reproduced": scalar_violation,
    }


def analyse(cdf, sample, f0, f1):
    x0, x1 = sample["x0"], sample["x1"]
    names = sample["component_names"]
    both_finite = np.isfinite(f0) & np.isfinite(f1)
    index = np.flatnonzero(both_finite & (f1 < f0))
    decrease = (f0[index] - f1[index]) / np.spacing(np.abs(f0[index]))
    # Largest decrease first; ties are broken by the smaller input.
    top = index[np.lexsort((x0[index], -decrease))[:TOP]]
    counterexamples = [
        verify_counterexample(cdf, x0[i], x1[i], f0[i], f1[i]) for i in top]

    pairs = np.bincount(sample["component"], minlength=len(names))
    hits = np.bincount(sample["component"][index], minlength=len(names))
    bins = np.bincount(np.searchsorted(HISTOGRAM_EDGES, decrease),
                       minlength=len(HISTOGRAM_LABELS))
    finite_f0 = f0[np.isfinite(f0)]
    nonfinite = np.flatnonzero(~both_finite)
    result = {
        "pairs_tested": int(x0.size),
        "pairs_with_nonfinite_cdf": int(nonfinite.size),
        "nonfinite_cdf_x_range_hex":
            [float(x0[nonfinite[0]]).hex(), float(x0[nonfinite[-1]]).hex()]
            if nonfinite.size else None,
        "nonfinite_cdf_example": {
            "x_hex": float(x0[nonfinite[0]]).hex(),
            "next_x_hex": float(x1[nonfinite[0]]).hex(),
            "cdf_x": repr(float(f0[nonfinite[0]])),
            "cdf_next_x": repr(float(f1[nonfinite[0]])),
        } if nonfinite.size else None,
        "cdf_values_outside_unit_interval":
            int(np.count_nonzero((finite_f0 < 0.0) | (finite_f0 > 1.0))),
        "input_range": [float(x0[0]), float(x0[-1])],
        "input_range_hex": [float(x0[0]).hex(), float(x0[-1]).hex()],
        "violations": int(index.size),
        "violation_rate": index.size / x0.size,
        "max_decrease_ulps":
            float(decrease.max()) if index.size else None,
        "decrease_ulps_histogram":
            {label: int(n) for label, n in zip(HISTOGRAM_LABELS, bins)},
        "violation_x_range":
            [float(x0[index[0]]), float(x0[index[-1]])]
            if index.size else None,
        "violation_x_range_hex":
            [float(x0[index[0]]).hex(), float(x0[index[-1]]).hex()]
            if index.size else None,
        "components": {
            name: {"pairs": int(pairs[i]), "violations": int(hits[i])}
            for i, name in enumerate(names)},
        "counterexamples": counterexamples,
        "counterexamples_reproduced":
            sum(item["reproduced"] for item in counterexamples),
    }
    return result


def run_case(task):
    name, parameters = task["distribution"], task["parameters"]
    label = case_label(name, parameters)
    entropy = [task["seed"], zlib.crc32(label.encode("utf-8"))]
    result = {
        "label": label, "distribution": name, "parameters": parameters,
        "kind": task["kind"],
        "pair": ("x, nextafter(x, +inf)" if task["kind"] == "continuous"
                 else "k, k + 1"),
        "seed_entropy": entropy,
    }
    flags = FlagLog()
    previous = np.seterrcall(flags)
    started = time.perf_counter()
    try:
        dist = getattr(stats, name)
        cdf = functools.partial(dist.cdf, **parameters)
        rng = np.random.default_rng(entropy)
        with np.errstate(all="log"), \
                warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            if task["kind"] == "continuous":
                sample = build_continuous_sample(
                    dist, parameters, task["inputs"], rng)
            else:
                sample = build_discrete_sample(dist, parameters, rng)
            sampled = time.perf_counter()
            f0 = evaluate(cdf, sample["x0"])
            f1 = evaluate(cdf, sample["x1"])
            evaluated = time.perf_counter()
            analysis = analyse(cdf, sample, f0, f1)
            finished = time.perf_counter()
        for key, value in sample.items():
            if key not in ("x0", "x1", "component", "component_names"):
                result[key] = value
        result.update(analysis)
        result["python_warnings"] = dict(collections.Counter(
            f"{w.category.__name__}: {str(w.message)[:160]}" for w in caught))
        result["seconds"] = {
            "sample": round(sampled - started, 3),
            "cdf": round(evaluated - sampled, 3),
            "analysis_and_scalar_checks": round(finished - evaluated, 3),
        }
    except Exception:  # keep the scan going; the failure is reported
        result["error"] = traceback.format_exc()
    finally:
        np.seterrcall(previous)
    result["numpy_fp_flag_reports"] = dict(flags.counts)
    result["wall_seconds"] = round(time.perf_counter() - started, 3)
    return result


def format_rate(case):
    if case["violations"] == 0:
        return "0"
    return f"{case['violation_rate']:.3e}"


def render_markdown(report):
    lines = [
        "# SciPy CDF adjacent-input monotonicity scan",
        "",
        "This is a diagnostic for this pinned environment and sample, not a "
        "statement about all inputs, versions or platforms. Zero observed "
        "violations is not a proof of monotonicity.",
        "",
        f"- Environment: {report['platform']} ({report['machine']}), CPython "
        f"{report['python'].split()[0]}, SciPy {report['scipy']}, "
        f"NumPy {report['numpy']}; binary64 inputs and outputs.",
        f"- Run: {report['run_date']}, base seed {report['base_seed']}, "
        f"{report['workers']} worker processes, total wall time "
        f"{report['total_wall_seconds']:.1f} s.",
        "- Continuous cases test the pair x, nextafter(x, +inf); discrete "
        "cases test consecutive integers k, k + 1. A violation is "
        "CDF(second) < CDF(first) with both outputs finite; the decrease is "
        "measured in units of `np.spacing(CDF(first))`.",
        f"- Command: `{report['command']}`",
        "- Full data, including the five largest decreases per case and "
        "their scalar re-checks: [scipy-scan.json](scipy-scan.json).",
        "",
        "| distribution | parameters | pairs tested | violations | "
        "violation rate | largest decrease (ULP) | one example x (hex) |",
        "| --- | --- | ---: | ---: | ---: | ---: | --- |",
    ]
    for case in report["cases"]:
        parameters = ", ".join(
            f"{k}={v!r}" for k, v in case["parameters"].items()) or "-"
        if "error" in case:
            lines.append(f"| {case['distribution']} | {parameters} | "
                         "error | - | - | - | - |")
            continue
        largest, example = "-", "-"
        if case["violations"]:
            largest = f"{case['max_decrease_ulps']:.6g}"
            example = f"`{case['counterexamples'][0]['x_hex']}`"
        lines.append(
            f"| {case['distribution']} | {parameters} | "
            f"{case['pairs_tested']:,} | {case['violations']:,} | "
            f"{format_rate(case)} | {largest} | {example} |")

    done = [case for case in report["cases"] if "error" not in case]
    recorded = sum(len(case["counterexamples"]) for case in done)
    reproduced = sum(case["counterexamples_reproduced"] for case in done)
    lines += [
        "",
        f"- Cases with at least one violation: "
        f"{sum(1 for case in done if case['violations'])} of {len(done)}.",
        f"- Recorded counterexamples reproduced by scalar calls: "
        f"{reproduced} of {recorded}.",
        "- The example x is the pair with the largest decrease (ties: the "
        "smallest x).",
    ]
    if report["skipped"]:
        lines.append("- Skipped: " + "; ".join(
            f"{item['label']} ({item['reason']})"
            for item in report["skipped"]) + ".")
    else:
        lines.append("- Skipped distributions: none.")
    if report["reduced"]:
        lines.append("- Reduced sample size: " + "; ".join(
            f"{item['label']} requested {item['inputs_requested']:,} inputs "
            f"({item['reason']})" for item in report["reduced"]) + ".")
    else:
        lines.append("- Reduced sample sizes: none (every continuous case "
                     f"requests {report['inputs']:,} distinct "
                     "inputs).")
    nonfinite = [case for case in done if case["pairs_with_nonfinite_cdf"]]
    if nonfinite:
        lines.append(
            "- Pairs with a non-finite CDF output (included in pairs tested, "
            "never counted as violations): " + "; ".join(
                f"{case['label']} {case['pairs_with_nonfinite_cdf']:,} "
                f"(x from `{case['nonfinite_cdf_x_range_hex'][0]}` to "
                f"`{case['nonfinite_cdf_x_range_hex'][1]}`)"
                for case in nonfinite) + ".")
    errors = [case["label"] for case in report["cases"] if "error" in case]
    if errors:
        lines.append("- Failed with an exception (see JSON): "
                     + ", ".join(errors) + ".")
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--inputs", type=int, default=DEFAULT_INPUTS,
                        help="distinct inputs per continuous case")
    parser.add_argument("--workers", type=int,
                        default=min(os.cpu_count() or 1, 12))
    parser.add_argument("--seed", type=int, default=BASE_SEED)
    parser.add_argument("--out-dir", default=DEFAULT_OUT_DIR)
    args = parser.parse_args()

    started = time.perf_counter()
    tasks, skipped, reduced = [], [], []
    for kind, cases in (("continuous", CONTINUOUS_CASES),
                        ("discrete", DISCRETE_CASES)):
        for name, parameters in cases:
            label = case_label(name, parameters)
            if not hasattr(stats, name):
                skipped.append({
                    "label": label,
                    "reason": f"scipy.stats has no attribute {name!r}"})
                continue
            inputs = args.inputs
            if kind == "continuous" and label in REDUCED_INPUTS:
                limit, reason = REDUCED_INPUTS[label]
                if limit < inputs:
                    inputs = limit
                    reduced.append({"label": label, "reason": reason,
                                    "inputs_requested": inputs})
            tasks.append({"distribution": name, "parameters": parameters,
                          "kind": kind, "inputs": inputs, "seed": args.seed})

    results = [None] * len(tasks)
    with concurrent.futures.ProcessPoolExecutor(args.workers) as pool:
        futures = {pool.submit(run_case, task): i
                   for i, task in enumerate(tasks)}
        for count, future in enumerate(
                concurrent.futures.as_completed(futures), 1):
            case = future.result()
            results[futures[future]] = case
            status = ("ERROR" if "error" in case else
                      f"pairs={case['pairs_tested']:,} "
                      f"violations={case['violations']:,}")
            print(f"[{count:2d}/{len(tasks)}] {case['label']}: {status} "
                  f"({case['wall_seconds']:.1f} s)", flush=True)

    report = {
        "description": "Adjacent-input CDF monotonicity scan of scipy.stats",
        "scope": "Diagnostic for this pinned environment and sample, not a "
                 "statement about all inputs, versions or platforms. Zero "
                 "observed violations is not a proof of monotonicity.",
        "command": COMMAND,
        "run_date": datetime.date.today().isoformat(),
        "python": sys.version,
        "platform": platform.platform(),
        "machine": platform.machine(),
        "cpu_count": os.cpu_count(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "base_seed": args.seed,
        "seed_rule": "numpy.random.default_rng([base_seed, "
                     "zlib.crc32(label.encode('utf-8'))]) per case",
        "inputs": args.inputs,
        "workers": args.workers,
        "violation_definition":
            "cdf(second) < cdf(first) with both outputs finite; "
            "decrease in ULPs = (cdf(first) - cdf(second)) / "
            "np.spacing(cdf(first))",
        "sample_rule":
            "Continuous: quantile inputs are drawn in the fractions of "
            "`inputs` given by quantile_mix; non-finite inputs, inputs "
            "outside the closed support and repeats are dropped; the two "
            "log-magnitude components then supply, in equal shares of the "
            "draws, the inputs still missing, so that `inputs` distinct "
            "inputs are tested. Discrete: see the component notes.",
        "quantile_mix": {name: fraction for name, fraction in QUANTILE_MIX},
        "sample_component_notes": COMPONENT_NOTES,
        "wall_time_note": "Per-case wall_seconds were measured while up to "
                          "`workers` cases ran concurrently.",
        "skipped": skipped,
        "reduced": reduced,
        "cases": results,
    }
    report["total_wall_seconds"] = round(time.perf_counter() - started, 3)

    out_dir = pathlib.Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "scipy-scan.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n",
        encoding="utf-8")
    markdown = render_markdown(report)
    (out_dir / "scipy-scan.md").write_text(markdown, encoding="utf-8")
    print()
    print(markdown)


if __name__ == "__main__":
    main()
