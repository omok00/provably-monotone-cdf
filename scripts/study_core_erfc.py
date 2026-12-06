"""Trace the pinned CORE-MATH erfc without modifying the vendored source.

The trace is a reading aid, not an exhaustive correctness proof. The generated
copy retains the MIT header. Results are compared with both an unmodified
compilation and a directed MPFR reference interval.
"""

from pathlib import Path
import argparse
import hashlib
import json
import math
import re
import shutil
import subprocess


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "vendor/core-math/erfc.c"
EXPECTED_SHA = "53b96001983317d267b3d9867995a74fe21fffe44931d53cc51d0fd688fe9964"

TRACE = r"""
typedef struct {
  int fast, fast_family, erf_fast, erf_fast_index, accurate, accurate_family;
  int erf_accurate, erf_accurate_index, exception_family, exception_index;
  int asympt_fast_index, asympt_accurate_index, exp_fast, exp_accurate;
  double h, l, err, left, right, exp_fast_k;
  int exp_accurate_k;
} study_trace;
static study_trace study;
"""

DRIVER = r"""
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpfr.h>
double cr_erfc_original(double);

static unsigned long long raw(double x) {
  unsigned long long u;
  memcpy(&u, &x, sizeof x);
  return u;
}
static int same(double a, double b) {
  return (isnan(a) && isnan(b)) || raw(a) == raw(b);
}
static double reference(double x, mpfr_rnd_t rnd, int *used) {
  for (int p = 128; p <= 4096; p *= 2) {
    mpfr_t input, lower, upper;
    mpfr_inits2(p, input, lower, upper, (mpfr_ptr) 0);
    mpfr_set_d(input, x, MPFR_RNDN);
    mpfr_erfc(lower, input, MPFR_RNDD);
    mpfr_erfc(upper, input, MPFR_RNDU);
    double a = mpfr_get_d(lower, rnd), b = mpfr_get_d(upper, rnd);
    mpfr_clears(input, lower, upper, (mpfr_ptr) 0);
    if (same(a, b)) { *used = p; return a; }
  }
  fprintf(stderr, "MPFR reference unresolved at %a\n", x);
  exit(2);
}
int main(int argc, char **argv) {
  if (argc != 2) return 2;
  FILE *in = fopen(argv[1], "r");
  if (!in) return 2;
  int count = 0, mode;
  char input_text[128];
  const int modes[] = {FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO};
  const mpfr_rnd_t mp_modes[] = {MPFR_RNDN, MPFR_RNDD, MPFR_RNDU, MPFR_RNDZ};
  const char *names[] = {"nearest", "downward", "upward", "towardzero"};
  while (fscanf(in, "%127s %d", input_text, &mode) == 2) {
    fesetround(FE_TONEAREST);  /* parse decimal arguments consistently */
    double x = strtod(input_text, NULL);
    memset(&study, 0, sizeof study);
    study.erf_fast_index = study.erf_accurate_index = -1;
    study.asympt_fast_index = study.asympt_accurate_index = -1;
    study.exception_index = -1;
    feclearexcept(FE_ALL_EXCEPT);
    fesetround(modes[mode]);
    double y = cr_erfc(x);
    fesetround(FE_TONEAREST);
    study_trace observed = study;
    feclearexcept(FE_ALL_EXCEPT);
    fesetround(modes[mode]);
    double original = cr_erfc_original(x);
    fesetround(FE_TONEAREST);
    int p;
    double ref = reference(x, mp_modes[mode], &p);
    if (!same(y, original) || !same(y, ref)) {
      fprintf(stderr, "Mismatch x=%a mode=%s trace=%a original=%a ref=%a\n",
              x, names[mode], y, original, ref);
      return 1;
    }
    study = observed;
    printf("{\"x\":\"%a\",\"rounding\":\"%s\",\"result\":\"%a\","
           "\"reference_precision\":%d,\"fast_attempt\":%d,\"fast_family\":%d,"
           "\"erf_fast\":%d,\"erf_fast_index\":%d,\"accurate\":%d,"
           "\"accurate_family\":%d,\"erf_accurate\":%d,\"erf_accurate_index\":%d,"
           "\"exception_family\":%d,\"exception_index\":%d,"
           "\"asympt_fast_index\":%d,\"asympt_accurate_index\":%d,"
           "\"exp_fast\":%d,\"exp_fast_k\":\"%a\","
           "\"exp_accurate\":%d,\"exp_accurate_k\":%d,"
           "\"h\":\"%a\",\"l\":\"%a\",\"err\":\"%a\","
           "\"left\":\"%a\",\"right\":\"%a\"}\n",
           x, names[mode], y, p, study.fast, study.fast_family, study.erf_fast,
           study.erf_fast_index, study.accurate, study.accurate_family,
           study.erf_accurate, study.erf_accurate_index, study.exception_family,
           study.exception_index, study.asympt_fast_index, study.asympt_accurate_index,
           study.exp_fast, study.exp_fast_k, study.exp_accurate, study.exp_accurate_k,
           study.h, study.l, study.err, study.left, study.right);
    ++count;
  }
  fclose(in);
  return count ? 0 : 2;
}
"""


def instrument(source):
    def change(old, new):
        nonlocal source
        if source.count(old) != 1:
            raise RuntimeError(f"Trace anchor not unique: {old!r}")
        source = source.replace(old, new, 1)

    change("#include <fenv.h>", TRACE + "\n#include <fenv.h>")
    change("cr_erf_fast (double *h, double *l, double z)\n{",
           "cr_erf_fast (double *h, double *l, double z)\n{\n  study.erf_fast = z < 0.0625 ? 1 : 2;")
    change("const double *c = C[i-1];", "study.erf_fast_index = i-1;\n  const double *c = C[i-1];")
    change("cr_erf_accurate_tiny (double *h, double *l, double z)\n{",
           "cr_erf_accurate_tiny (double *h, double *l, double z)\n{\n  study.erf_accurate = 1;")
    change("cr_erf_accurate (double *h, double *l, double z)\n{",
           "cr_erf_accurate (double *h, double *l, double z)\n{\n  study.erf_accurate = 2;")
    change("const double *p = C2[i-1];", "study.erf_accurate_index = i-1;\n  const double *p = C2[i-1];")
    change("double k = roundeven_finite (xh * INVLOG2);",
           "double k = roundeven_finite (xh * INVLOG2);\n  study.exp_fast = 1; study.exp_fast_k = k;")
    change("int k = roundeven_finite (xh * INVLOG2acc);",
           "int k = roundeven_finite (xh * INVLOG2acc);\n  study.exp_accurate = 1; study.exp_accurate_k = k;")
    change("const double *p = T[i];", "study.asympt_fast_index = i;\n  const double *p = T[i];")
    change("const double *p = Tacc[i];", "study.asympt_accurate_index = i;\n  const double *p = Tacc[i];")
    change("cr_erfc_fast (double *h, double *l, double x)\n{",
           "cr_erfc_fast (double *h, double *l, double x)\n{\n  study.fast = 1;\n  study.fast_family = x < 0 ? 1 : (x <= THRESHOLD_STUDY ? 2 : 3);")
    # THRESHOLD1 is defined inside the original function, after our entry hook.
    source = source.replace("THRESHOLD_STUDY", "0x1.713786d9c7c09p+1")
    change("cr_erfc_accurate (double x)\n{",
           "cr_erfc_accurate (double x)\n{\n  study.accurate = 1;\n  study.accurate_family = x < 0 ? 1 : (x <= 0x1.b59ffb450828cp+0 ? 2 : 3);")
    change("if (x == 0x1.a8f7bfbd15495p+4)\n  {",
           "if (x == 0x1.a8f7bfbd15495p+4)\n  {\n    study.exception_family = 4; study.exception_index = 0;")
    for count, family in [(22, 3), (17, 1), (29, 2)]:
        old = (f"for (int i = 0; i < {count}; i++)\n"
               "    if (x == exceptions[i][0])\n"
               "      return exceptions[i][1] + exceptions[i][2];")
        # The erf-composition tables are indented two spaces further.
        if family != 3:
            old = "\n".join("  " + line for line in old.splitlines())
        new = old.replace("return exceptions[i][1] + exceptions[i][2];",
                          "{ study.exception_family = " + str(family)
                          + "; study.exception_index = i; return exceptions[i][1] + exceptions[i][2]; }")
        change(old, new)
    change("double right = h + (l + err);",
           "double right = h + (l + err);\n  study.h = h; study.l = l; study.err = err; study.left = left; study.right = right;")
    return source + DRIVER


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", nargs="*", help="Decimal or C hexadecimal inputs")
    parser.add_argument("--all-rounding", action="store_true")
    parser.add_argument("--worst-cases", type=Path,
                        help="Optionally sample a separately downloaded pinned erfc.wc")
    parser.add_argument("--output", type=Path,
                        default=ROOT / "build/erfc-study/trace.json")
    args = parser.parse_args()
    source_bytes = SOURCE.read_bytes()
    digest = hashlib.sha256(source_bytes).hexdigest()
    if digest != EXPECTED_SHA:
        raise RuntimeError("Vendored source changed; review trace anchors first")
    source = source_bytes.decode("utf-8")
    out = ROOT / "build/erfc-study"
    out.mkdir(parents=True, exist_ok=True)
    traced = out / "instrumented-erfc.c"
    traced.write_text(instrument(source), encoding="utf-8")
    compiler = shutil.which("gcc")
    if not compiler:
        raise RuntimeError("gcc not found")
    flags = ["-std=c11", "-O2", "-msse4.1", "-mavx", "-mfma", "-fno-fast-math",
             "-ffp-contract=off", "-frounding-math"]
    original_obj = out / "original-erfc.o"
    subprocess.run([compiler, *flags, "-Dcr_erfc=cr_erfc_original", "-c", str(SOURCE),
                    "-o", str(original_obj)], check=True, cwd=ROOT)
    exe = out / "trace-erfc.exe"
    subprocess.run([compiler, *flags, str(traced), str(original_obj), "-lmpfr", "-lgmp",
                    "-lm", "-o", str(exe)], check=True, cwd=ROOT)
    inputs = args.inputs or ["0", "-0", "1e-20", "-1e-20", "-8", "30", "inf", "-inf",
                             "nan", "0.01", "0.1", "1", "-1", "2", "3", "6", "26", "26.6", "27.2"]
    if not args.inputs:
        # Include every explicit exceptional input, and neighbors of branch cuts.
        inputs += re.findall(r"\{\s*(-?0x[0-9a-f.]+p[+-]?\d+)\s*,", source[source.index("static const double exceptions[22]"):])
        inputs += ["0x1.a8f7bfbd15495p+4"]
        for hx in ["-0x1.7744f8f74e94bp+2", "0x1.b39dc41e48bfdp+4",
                   "0x1.713786d9c7c09p+1", "0x1.b59ffb450828cp+0",
                   "0x1.9db1bb14e15cap+4", "0x1.c5bf891b4ef6ap-55",
                   "-0x1.c5bf891b4ef6ap-54", "0x1p-4", "0x1p-3"]:
            x = float.fromhex(hx)
            inputs += [math.nextafter(x, -math.inf).hex(), hx,
                       math.nextafter(x, math.inf).hex()]
    worst_case_count = 0
    if args.worst_cases:
        wc = [line.strip() for line in args.worst_cases.read_text().splitlines()
              if line.strip() and not line.startswith("#")]
        worst_case_count = len(wc)
        selected = min(192, len(wc))
        inputs += [wc[i * len(wc) // selected] for i in range(selected)]
    inputs = list(dict.fromkeys(inputs))
    cases = out / "inputs.txt"
    modes = range(4) if args.all_rounding else range(1)
    cases.write_text("".join(f"{x} {m}\n" for x in inputs for m in modes), encoding="ascii")
    completed = subprocess.run([str(exe), str(cases)], check=True, text=True,
                               capture_output=True, cwd=ROOT)
    rows = [json.loads(line) for line in completed.stdout.splitlines()]
    if hashlib.sha256(SOURCE.read_bytes()).hexdigest() != digest:
        raise RuntimeError("Source changed during diagnostic")
    report = {"source_sha256": digest, "compiler": compiler, "flags": flags,
              "mpfr_role": "Diagnostic reference only; not used inside cr_erfc",
              "rounding_modes": 4 if args.all_rounding else 1,
              "distinct_input_strings": len(inputs), "comparisons_passed": len(rows),
              "all_results_match_unmodified_source_and_directed_mpfr": True,
              "sampled_worst_case_file_records": worst_case_count,
              "worst_case_file_sha256": hashlib.sha256(args.worst_cases.read_bytes()).hexdigest()
              if args.worst_cases else None,
              "exception_family_counts": {str(i): sum(r["exception_family"] == i for r in rows)
                                           for i in range(1, 5)},
              "not_exhaustive_proof": True, "rows": rows}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Compared {len(rows)} calls with unmodified source and directed MPFR: all matched.")
    print(f"Trace: {args.output}")
    for r in rows[: min(20, len(rows))]:
        path = "special" if not r["fast_attempt"] else "accurate" if r["accurate"] else "fast"
        print(f"{r['x']:>25} {r['rounding']:>10} {path:>8} -> {r['result']}")


if __name__ == "__main__":
    main()
