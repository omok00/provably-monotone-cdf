"""Certify, generate, stress and measure the compositional monotone CDFs.

    python scripts/run_monocdf.py [--stress-scale N] [--accuracy-samples N]

Outputs go to results/<date>/monocdf-*.json|md and the generated C++ header
src/compositional/monocdf_generated.hpp.  Certification is the checker's
derivation; the stress and accuracy numbers are measurements.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import random
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import gmpy2  # noqa: E402
from gmpy2 import mpfr  # noqa: E402

from monocdf import catalog, expr, kernels  # noqa: E402

CXXFLAGS = ["-std=c++17", "-O2", "-msse4.1", "-mavx", "-mfma", "-fno-fast-math", "-ffp-contract=off"]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def label(name: str, params: tuple) -> str:
    return f"{name}({', '.join(repr(p) for p in params)})"


def top_cuts(e) -> list[float]:
    return [b for b, _ in e.cases] if isinstance(e, expr.Piecewise) and e.key is expr.X else []


def ulp_of(value: mpfr) -> mpfr:
    exponent, _ = gmpy2.frexp(abs(value))  # gmpy2 returns (exponent, mantissa)
    return mpfr(2) ** (max(int(exponent) - 1, -1022) - 52)


def measure_accuracy(program, reference, params, bulk, samples: int, rng: random.Random) -> dict:
    lo, hi = bulk
    worst = {"bulk": (0.0, None), "wide": (0.0, None)}
    counted = {"bulk": 0, "wide": 0}
    errors = []
    for index in range(samples):
        if index % 5 < 3:
            region, x = "bulk", rng.uniform(lo, hi)
        elif index % 5 == 3:  # close to the ends of the bulk range (supports' edges)
            t = 10.0 ** -rng.uniform(0, 17)
            region, x = "bulk", (lo + (hi - lo) * t if rng.random() < 0.5 else hi - (hi - lo) * t)
        else:  # any magnitude around the middle of the bulk range
            centre = 0.0 if lo <= 0.0 <= hi else lo
            region = "wide"
            x = centre + rng.choice((-1.0, 1.0)) * 2.0 ** rng.uniform(-1074, 1023)
        if not math.isfinite(x):
            continue
        truth = reference(mpfr(x), *params)
        got = program.eval(x)
        if truth == 0:
            err = 0.0 if got == 0.0 else float(abs(mpfr(got)) / mpfr(2) ** -1074)
        else:
            err = float(abs(mpfr(got) - truth) / ulp_of(truth))
        counted[region] += 1
        if region == "bulk":
            errors.append(err)
        if err > worst[region][0]:
            worst[region] = (err, x)
    errors.sort()
    return {
        "samples_bulk": counted["bulk"], "samples_wide": counted["wide"],
        "max_ulp_error_bulk": worst["bulk"][0],
        "max_ulp_error_bulk_at": None if worst["bulk"][1] is None else worst["bulk"][1].hex(),
        "median_ulp_error_bulk": errors[len(errors) // 2] if errors else None,
        "p999_ulp_error_bulk": errors[int(len(errors) * 0.999)] if errors else None,
        "max_ulp_error_wide": worst["wide"][0],
        "max_ulp_error_wide_at": None if worst["wide"][1] is None else worst["wide"][1].hex(),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--date", default="2026-12-02")
    parser.add_argument("--stress-scale", type=int, default=1)
    parser.add_argument("--accuracy-samples", type=int, default=20000)
    parser.add_argument("--random-parameters", type=int, default=1000)
    parser.add_argument("--skip-stress", action="store_true")
    args = parser.parse_args()
    out = ROOT / "results" / args.date
    out.mkdir(parents=True, exist_ok=True)
    gmpy2.get_context().precision = 320
    started = time.time()
    objects = kernels.build_objects()
    kernels.build_library()

    # 1. certify the catalog instances -----------------------------------
    entries, certificates = [], []
    for fam in catalog.FAMILIES:
        for index, params in enumerate(fam.instances):
            program = fam.build(*params)
            cert = expr.certify(program)  # raises if any instance is not typable
            name = label(fam.name, params)
            entries.append({"name": name, "function": f"{fam.name}_{index}", "family": fam,
                            "params": params, "program": program, "certified": True,
                            "bulk": fam.bulk(*params), "discrete": fam.discrete,
                            "cuts": [float.fromhex(j["right_x"]) for j in cert.junctions], "cert": cert})
            certificates.append({"name": name, "function": f"{fam.name}_{index}",
                                 **cert.to_json(with_steps=index == 0)})
    rejected_report = []
    for index, item in enumerate(catalog.REJECTED):
        reasons = {}
        for scope, (lo, hi) in (("all_inputs", (-expr.DBL_MAX, expr.DBL_MAX)), ("bulk_range", item.bulk)):
            try:
                expr.certify_interval(item.expression, lo, hi)
                reasons[scope] = "typable on this range"
            except expr.NotCertified as error:
                reasons[scope] = str(error)
        rejected_report.append({"name": item.name, "expression": item.expression.text(),
                                "comment": item.comment, "typable_alternative": item.typable_alternative,
                                "checker": reasons})
        entries.append({"name": item.name, "function": f"rejected_{index}", "family": None, "params": (),
                        "program": item.expression, "certified": False, "bulk": item.bulk,
                        "discrete": False, "cuts": top_cuts(item.expression), "cert": None})

    # 2. robustness of the typing to parameters --------------------------
    rng = random.Random(20261202)
    robustness = []
    for fam in catalog.FAMILIES:
        if not fam.params:
            continue
        failures = []
        for _ in range(args.random_parameters):
            params = fam.draw(rng)
            try:
                expr.certify(fam.build(*params))
            except expr.NotCertified as error:
                failures.append({"params": [p.hex() for p in params], "reason": str(error)})
        robustness.append({"family": fam.name, "drawn": args.random_parameters,
                           "certified": args.random_parameters - len(failures), "failures": failures[:5]})
    junction_studies = []
    tri = next(f for f in catalog.FAMILIES if f.name == "triangular")
    for study, build, draw in (
            ("triangular_textbook_branches", catalog._triangular_textbook, tri.draw),
            ("normal_erfc_erf_switch_at_b", catalog.normal_switch, lambda g: (g.uniform(-3.0, 1.0),))):
        failures = []
        for _ in range(args.random_parameters):
            params = draw(rng)
            try:
                expr.certify(build(*params))
            except expr.NotCertified as error:
                failures.append({"params": [p.hex() for p in params], "reason": str(error)})
        junction_studies.append({"study": study, "drawn": args.random_parameters,
                                 "junction_failures": len(failures), "examples": failures[:5]})

    # 3. generate C++ -----------------------------------------------------
    writer = expr.CxxWriter()
    probe_rng = random.Random(1)
    lines = ["// Generated by scripts/run_monocdf.py from monocdf/catalog.py. Do not edit.",
             "// Each certified function is nondecreasing on all non-NaN binary64 inputs under",
             "// round-to-nearest, no FP contraction, and the correctly rounded kernel contracts.",
             "#pragma once", 'extern "C" {']
    lines += [f"double cr_{k}(double);" for k in ("exp", "expm1", "log", "log1p", "erf", "erfc", "atanpi", "asinpi")]
    lines += ["double cr_pow(double, double);", "}", "namespace monocdf {"]
    table = []
    for entry in entries:
        program, fn = entry["program"], entry["function"]
        lines.append(f"// {entry['name']}: {program.text()}")
        lines.append(writer.function(fn, program))
        lo, hi = entry["bulk"]
        xs = [-math.inf, -expr.DBL_MAX, expr.DBL_MAX, math.inf, 0.0, lo, hi] + entry["cuts"]
        xs += [math.nextafter(c, -math.inf) for c in entry["cuts"]]
        xs += [probe_rng.uniform(lo, hi) for _ in range(24)]
        xs += [probe_rng.choice((-1, 1)) * 2.0 ** probe_rng.uniform(-1074, 1023) for _ in range(8)]
        probes = [(x, program.eval(x)) for x in xs]
        probes = [(x, v) for x, v in probes if v == v]
        lines.append(f"inline const double {fn}_cuts[] = {{{', '.join(map(expr.cxx_literal, entry['cuts'] or [0.0]))}}};")
        body = ", ".join(f"{{{expr.cxx_literal(x)}, {expr.cxx_literal(v)}}}" for x, v in probes)
        lines.append(f"struct Probe_{fn} {{ double x, expected; }};")
        table.append((entry, len(entry["cuts"]), len(probes), body))
    lines.append("struct Probe { double x, expected; };")
    for entry, _, _, body in table:
        lines.append(f"inline const Probe {entry['function']}_probes[] = {{{body}}};")
    lines.append("struct Entry { const char* name; const char* function; double (*f)(double); bool certified;"
                 " bool discrete; double bulk_lo, bulk_hi; const double* cuts; int ncuts;"
                 " const Probe* probes; int nprobes; };")
    lines.append("inline const Entry entries[] = {")
    for entry, ncuts, nprobes, _ in table:
        fn = entry["function"]
        lo, hi = entry["bulk"]
        lines.append(f'  {{"{entry["name"]}", "{fn}", {fn}, {"true" if entry["certified"] else "false"}, '
                     f'{"true" if entry["discrete"] else "false"}, {expr.cxx_literal(lo)}, {expr.cxx_literal(hi)}, '
                     f'{fn}_cuts, {ncuts}, {fn}_probes, {nprobes}}},')
    lines += ["};", "}  // namespace monocdf", ""]
    text = "\n".join(line for line in lines if not line.startswith("struct Probe_"))
    header = ROOT / "src" / "compositional" / "monocdf_generated.hpp"
    header.write_text(text, encoding="utf-8", newline="\n")

    # 4. compile and run the stress harness ------------------------------
    stress_rows, stress_ok = [], None
    if not args.skip_stress:
        exe = kernels.BUILD / "monocdf-stress.exe"
        kernel_objects = [str(o) for o in objects if o.name != "fl_helpers.o"]
        subprocess.run(["g++", *CXXFLAGS, "-Isrc/compositional", "src/compositional/stress.cpp",
                        *kernel_objects, "-o", str(exe)], cwd=ROOT, check=True)
        run = subprocess.run([str(exe), str(args.stress_scale)], cwd=ROOT, capture_output=True, text=True)
        (out / "monocdf-stress.jsonl").write_text(run.stdout, encoding="utf-8", newline="\n")
        rows = [json.loads(line) for line in run.stdout.splitlines() if line.strip()]
        stress_ok = rows[-1]["certified_entries_clean"]
        stress_rows = rows[:-1]

    # 5. accuracy against the independent high-precision references ------
    accuracy = []
    acc_rng = random.Random(42)
    for entry in entries:
        if not entry["certified"]:
            continue
        fam = entry["family"]
        accuracy.append({"name": entry["name"],
                         **measure_accuracy(entry["program"], fam.reference, entry["params"],
                                            entry["bulk"], args.accuracy_samples, acc_rng)})

    # 6. record -------------------------------------------------------------
    by_name = {row["name"]: row for row in stress_rows}
    acc_by_name = {row["name"]: row for row in accuracy}
    sources = ["monocdf/expr.py", "monocdf/catalog.py", "monocdf/kernels.py", "monocdf/fl_helpers.c",
               "scripts/run_monocdf.py", "src/compositional/stress.cpp",
               "src/compositional/monocdf_generated.hpp", *sorted(kernels.KERNEL_SOURCES.values())]
    summary = {
        "date": args.date,
        "kind": "compositional monotone CDFs: checker certificates plus diagnostic measurements",
        "certified_instances": sum(e["certified"] for e in entries),
        "families": len(catalog.FAMILIES),
        "rejected_formulas": rejected_report,
        "parameter_robustness": robustness,
        "junction_studies": junction_studies,
        "stress": {"scale": args.stress_scale, "certified_entries_clean": stress_ok, "rows": stress_rows},
        "accuracy": accuracy,
        "flags": CXXFLAGS,
        "source_sha256": {s: sha(ROOT / s) for s in sources},
        "elapsed_seconds": round(time.time() - started, 1),
    }
    (out / "monocdf-summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8", newline="\n")
    (out / "monocdf-certificates.json").write_text(json.dumps(certificates, indent=1), encoding="utf-8",
                                                   newline="\n")

    md = ["# Compositional monotone CDFs: measured summary", "",
          f"Run {args.date}. Certification = variance-calculus derivation by `monocdf`. The remaining columns "
          "are measurements on sampled inputs: zero reversals is a diagnostic, not the proof, and the ULP "
          "errors are observed maxima, not bounds.", "",
          "| instance | junctions | adjacent pairs | reversals | max ULP err (bulk) | max ULP err (any magnitude) | ns/call |",
          "| --- | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for entry in entries:
        if not entry["certified"]:
            continue
        s, a = by_name.get(entry["name"], {}), acc_by_name[entry["name"]]
        md.append(f"| `{entry['name']}` | {len(entry['cert'].junctions)} | {s.get('adjacent_pairs', '-')} | "
                  f"{s.get('reversals', '-')} | {a['max_ulp_error_bulk']:.3g} | {a['max_ulp_error_wide']:.3g} | "
                  f"{s.get('ns_per_call', '-')} |")
    md += ["", "## Formulas the calculus rejects", "",
           "| formula | checker's reason (bulk range) | adjacent pairs searched | reversals found | NaN outputs | worst drop (steps) | example x |",
           "| --- | --- | ---: | ---: | ---: | ---: | --- |"]
    for item in rejected_report:
        s = by_name.get(item["name"], {})
        example = s.get("examples", [{}])[0].get("x", "-") if s.get("examples") else "-"
        md.append(f"| `{item['name']}` | {item['checker']['bulk_range'][:90]} | {s.get('adjacent_pairs', '-')} | "
                  f"{s.get('reversals', '-')} | {s.get('nan_outputs', '-')} | {s.get('worst_drop_steps', '-')} | `{example}` |")
    md += ["", "## Junction studies (both branches typable; only the switch can fail)", ""]
    for study in junction_studies:
        md.append(f"- `{study['study']}`: {study['junction_failures']} of {study['drawn']} random parameter "
                  f"draws have a real order reversal at the junction.")
    md += ["", "## Parameter robustness of the certified families", ""]
    for row in robustness:
        md.append(f"- `{row['family']}`: {row['certified']} / {row['drawn']} random parameter draws certified.")
    (out / "monocdf-summary.md").write_text("\n".join(md) + "\n", encoding="utf-8", newline="\n")
    print(f"certified instances: {summary['certified_instances']} in {len(catalog.FAMILIES)} families")
    print(f"stress clean for certified entries: {stress_ok}")
    print(f"elapsed {summary['elapsed_seconds']} s; wrote {out / 'monocdf-summary.md'}")
    if stress_ok is False:
        sys.exit(1)


if __name__ == "__main__":
    main()
