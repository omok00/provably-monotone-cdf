"""Compare canonical-threshold rounding scans with SciPy on the same inputs.

Run under a pinned SciPy, e.g.
    uv run --no-project --python 3.12 --with scipy==1.18.1 --with numpy==2.4.2 \
        --with mpmath==1.3.0 python scripts/compare_scipy_scan.py OUT.json SPEC=SCAN.bin ...

SPEC is normal, gamma:<a>:<scale> or beta:<a>:<b>; SCAN.bin holds (x, value) pairs of
uint64 bit patterns written by `cr-tool scan`.  For every scan the script reports
  * SciPy's inversions (x_i < x_{i+1} but value_i > value_{i+1}) on the window,
  * inversions and value changes of the consistent outputs,
  * agreement between the two,
  * an independent mpmath check (60 digits) at every value change of the consistent
    outputs: with s the first input of the new value, F(pred s) < mu + eps and
    F(s) >= mu - eps, where mu is the midpoint crossed and eps = spacing * 2^-R,
  * an mpmath check that sampled consistent outputs are faithful (bracket F).
"""
import json
import sys

import mpmath
import numpy as np
from scipy import stats

mpmath.mp.dps = 60


def parse(spec):
    parts = spec.split(':')
    return parts[0], [float.fromhex(p) if p.startswith(('0x', '-0x')) else float(p) for p in parts[1:]]


def scipy_cdf(family, params, xs):
    if family == 'normal':
        return stats.norm.cdf(xs)
    if family == 'gamma':
        return stats.gamma.cdf(xs, params[0], scale=params[1])
    return stats.beta.cdf(xs, params[0], params[1])


def exact_cdf(family, params, x):
    x = mpmath.mpf(x)
    if family == 'normal':
        return mpmath.ncdf(x)
    if family == 'gamma':
        return mpmath.gammainc(mpmath.mpf(params[0]), 0, x / mpmath.mpf(params[1]), regularized=True)
    return mpmath.betainc(mpmath.mpf(params[0]), mpmath.mpf(params[1]), 0, x, regularized=True)


def inversions(v):
    return int(np.sum(v[1:] < v[:-1])), int(np.sum(v[1:] != v[:-1]))


def main():
    out_path, R = sys.argv[1], 30
    report = {'scipy': __import__('scipy').__version__, 'numpy': np.__version__, 'mpmath': mpmath.__version__,
              'mpmath_digits': mpmath.mp.dps, 'R': R, 'scans': []}
    for arg in sys.argv[2:]:
        spec, path = arg.split('=', 1)
        family, params = parse(spec)
        raw = np.fromfile(path, dtype=np.uint64).reshape(-1, 2)
        xs, ys = raw[:, 0].view(np.float64), raw[:, 1].view(np.float64)
        sp = scipy_cdf(family, params, xs)
        sp_inv, sp_changes = inversions(sp)
        cr_inv, cr_changes = inversions(ys)
        first_inv = None
        if sp_inv:
            i = int(np.argmax(sp[1:] < sp[:-1]))
            first_inv = {'x0': float(xs[i]).hex(), 'x1': float(xs[i + 1]).hex(),
                         'scipy0': float(sp[i]).hex(), 'scipy1': float(sp[i + 1]).hex()}
        # Independent check at every value change of the consistent outputs.
        threshold_checks, threshold_failures, worst = 0, 0, 0.0
        for i in np.nonzero(ys[1:] != ys[:-1])[0]:
            y_lo, y_hi = mpmath.mpf(float(ys[i])), mpmath.mpf(float(ys[i + 1]))
            if not (y_hi > y_lo):
                threshold_failures += 1
                continue
            # Every midpoint between the two values was crossed; with adjacent values there is one.
            a, b = float(ys[i]), float(np.nextafter(ys[i], 2.0))
            while True:
                mu = (mpmath.mpf(a) + mpmath.mpf(b)) / 2
                eps = (mpmath.mpf(b) - mpmath.mpf(a)) * mpmath.mpf(2) ** (-R)
                f_before, f_at = exact_cdf(family, params, xs[i]), exact_cdf(family, params, xs[i + 1])
                threshold_checks += 1
                if not (f_before < mu + eps and f_at >= mu - eps):
                    threshold_failures += 1
                worst = max(worst, float(abs(f_at - mu) / (mpmath.mpf(b) - mpmath.mpf(a))))
                if b >= float(ys[i + 1]):
                    break
                a, b = b, float(np.nextafter(b, 2.0))
        # Faithfulness of sampled outputs.
        rng = np.random.default_rng(5)
        sample = rng.choice(len(xs), size=min(400, len(xs)), replace=False)
        unfaithful, rn_agree = 0, 0
        for i in sample:
            f = exact_cdf(family, params, xs[i])
            y = mpmath.mpf(float(ys[i]))
            up = mpmath.mpf(float(np.nextafter(ys[i], 2.0)))
            down = mpmath.mpf(float(np.nextafter(ys[i], -1.0)))
            if not (down < f < up):
                unfaithful += 1
            if float(f) == float(ys[i]):
                rn_agree += 1
        report['scans'].append({
            'spec': spec, 'file': path.replace('\\', '/'), 'inputs': int(len(xs)),
            'first': float(xs[0]).hex(), 'last': float(xs[-1]).hex(),
            'scipy_inversions': sp_inv, 'scipy_value_changes': sp_changes, 'scipy_first_inversion': first_inv,
            'consistent_inversions': cr_inv, 'consistent_value_changes': cr_changes,
            'equal_to_scipy': int(np.sum(sp == ys)),
            'max_abs_ulp_difference_scipy_vs_consistent': float(np.max(np.abs(sp - ys) / np.spacing(ys))),
            'mpmath_threshold_checks': threshold_checks, 'mpmath_threshold_failures': threshold_failures,
            'max_threshold_distance_in_spacings': worst,
            'mpmath_sampled': int(len(sample)), 'mpmath_sampled_unfaithful': unfaithful,
            'mpmath_sampled_equal_rn': rn_agree,
        })
        print(json.dumps(report['scans'][-1]))
    with open(out_path, 'w', encoding='utf-8') as f:
        json.dump(report, f, indent=2)
        f.write('\n')


if __name__ == '__main__':
    main()
