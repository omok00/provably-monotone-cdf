"""Build cr-tool and run the canonical-threshold rounding experiments.

    python scripts/check_consistent_rounding.py [--out results/2026-12-04] [--jobs 4] [--skip-scipy]

Writes one JSON file per experiment plus manifest.json.  Every number is a
measurement on the listed inputs; the guarantees are the theorems in
docs/CONSISTENT_ROUNDING.md and formal/CdfProof/ConsistentRounding.lean.
"""
import argparse
import concurrent.futures as cf
import hashlib
import json
import os
import pathlib
import subprocess
import sys
import time

ROOT = pathlib.Path(__file__).resolve().parents[1]
EXE = ROOT / 'build' / 'cr-tool.exe'
RAW_REL = 'results/raw/consistent-rounding'  # relative paths keep local folder names out of the records
RAW = ROOT / RAW_REL
SOURCES = ['src/cr_tool.cpp', 'src/consistent_rounding.hpp', 'src/cr_oracles.hpp', 'src/beta_oracle.hpp',
           'src/gamma_oracle.hpp', 'formal/CdfProof/ConsistentRounding.lean', 'scripts/compare_scipy_scan.py',
           'scripts/check_consistent_rounding.py']
MIDPOINT_INPUTS = 'results/raw/normal-midpoints/inputs.bin'

GAMMA = ['0x1p-10:1', '0.1:1', '0.5:2', '1:1', '2.5:1', '10:0.5', '100:1', '1000:0x1p-20', '4096:1']
BETA = ['0x1p-6:0x1p-6', '0.5:2.5', '0.1:10', '1:1', '5:5', '100:3', '1024:1024']
SCIPY_POINTS = [('normal', '-0x1.0db6c2454e090p+0', 'scan-normal.bin'),
                ('gamma:0.1:1', '0x1.5602f6b297665p-1', 'scan-gamma0.1.bin'),
                ('beta:0.5:2.5', '0x1.6490ef1063e18p-3', 'scan-beta0.5-2.5.bin')]


def build():
    cmd = ['g++', '-std=c++17', '-O2', '-fno-fast-math', '-ffp-contract=off', '-Wall', '-Isrc', '-Ibuild',
           'src/cr_tool.cpp', 'src/normal_checked.cpp', 'src/table.cpp', 'src/sqrt2_rounding.cpp',
           'build/core-erfc-for-tails.o', '-o', str(EXE), '-lmpfr', '-lgmp']
    subprocess.run(cmd, cwd=ROOT, check=True)
    return ' '.join(cmd)


def experiments():
    jobs = [
        ('normal-random-R30', ['random', 'normal', '30', '20000', '11'], {}),
        ('normal-random-R2', ['random', 'normal', '2', '4000', '12'], {}),
        ('normal-file-R30', ['file', '30', MIDPOINT_INPUTS], {}),
        ('normal-file-R4', ['file', '4', MIDPOINT_INPUTS], {}),
        ('normal-file-p60-R2', ['file', '2', MIDPOINT_INPUTS], {'CR_P0': '60'}),
        ('normal-time-R30', ['time', 'normal', '30', '20000'], {}),
    ]
    for i, p in enumerate(GAMMA):
        tag = p.replace(':', '_')
        count = '600' if p.startswith(('1000', '4096')) else '2000'
        jobs.append((f'gamma-{tag}-random-R30', ['random', f'gamma:{p}', '30', count, str(100 + i)], {}))
        jobs.append((f'gamma-{tag}-random-R2', ['random', f'gamma:{p}', '2', '400', str(200 + i)], {}))
        jobs.append((f'gamma-{tag}-random-p64-R2', ['random', f'gamma:{p}', '2', '400', str(300 + i)],
                     {'CR_P0': '64'}))
    jobs.append(('gamma-2.5_1-random-p64-R2-5000', ['random', 'gamma:2.5:1', '2', '5000', '31'], {'CR_P0': '64'}))
    for i, p in enumerate(BETA):
        tag = p.replace(':', '_')
        jobs.append((f'beta-{tag}-random-R30', ['random', f'beta:{p}', '30', '1000', str(400 + i)], {}))
        jobs.append((f'beta-{tag}-random-R2', ['random', f'beta:{p}', '2', '200', str(500 + i)], {}))
    for spec, x0, name in SCIPY_POINTS:
        jobs.append((f'scan-{name[5:-4]}', ['scan', spec, '30', x0, '100000', '100000', f'{RAW_REL}/{name}'], {}))
    # Windows centred on a threshold in flat regions: with R = 2 every input is ambiguous.
    jobs.append(('tscan-normal-R2-right-tail', ['tscan', 'normal', '2', '8', '20000', '20000', '-', '60'], {}))
    jobs.append(('tscan-normal-R2-centre', ['tscan', 'normal', '2', '1e-10', '20000', '20000', '-', '60'], {}))
    for cap in ('60', '64', '72', '80', '96'):
        jobs.append((f'tscan-gamma2.5-R2-tail-naive{cap}',
                     ['tscan', 'gamma:2.5:1', '2', '30', '20000', '20000', '-', cap], {}))
    jobs.append(('tscan-gamma4096-R2-upper-tail-naive64', ['tscan', 'gamma:4096:1', '2', '4544', '3000', '3000', '-', '64'], {}))
    jobs.append(('tscan-beta0.5-2.5-R2-upper', ['tscan', 'beta:0.5:2.5', '2', '0.999', '3000', '3000', '-'], {}))
    return jobs


def run_job(job, out):
    name, args, env_extra = job
    env = dict(os.environ, **env_extra)
    t0 = time.time()
    proc = subprocess.run([str(EXE)] + args, cwd=ROOT, env=env, capture_output=True, text=True)
    record = {'name': name, 'argv': args, 'env': env_extra, 'exit_code': proc.returncode,
              'seconds': round(time.time() - t0, 2)}
    try:
        record['result'] = json.loads(proc.stdout.strip().splitlines()[-1])
    except (ValueError, IndexError):
        record['stdout'] = proc.stdout
    if proc.stderr:
        record['stderr'] = proc.stderr
    (out / f'{name}.json').write_text(json.dumps(record, indent=2) + '\n', encoding='utf-8')
    return record


def sha256(path):
    return hashlib.sha256((ROOT / path).read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default='results/2026-12-04')
    ap.add_argument('--jobs', type=int, default=4)
    ap.add_argument('--skip-scipy', action='store_true')
    args = ap.parse_args()
    out = ROOT / args.out
    out.mkdir(parents=True, exist_ok=True)
    RAW.mkdir(parents=True, exist_ok=True)
    build_cmd = build()
    records = []
    with cf.ThreadPoolExecutor(args.jobs) as pool:
        for rec in pool.map(lambda j: run_job(j, out), experiments()):
            print(rec['name'], rec['exit_code'], rec['seconds'], flush=True)
            records.append(rec)
    scipy = None
    if not args.skip_scipy:
        cmd = ['uv', 'run', '--no-project', '--python', '3.12', '--with', 'scipy==1.18.1', '--with',
               'numpy==2.4.2', '--with', 'mpmath==1.3.0', 'python', 'scripts/compare_scipy_scan.py',
               str(out / 'scipy-compare.json')]
        cmd += [f'{spec}={RAW_REL}/{name}' for spec, _, name in SCIPY_POINTS]
        scipy = subprocess.run(cmd, cwd=ROOT).returncode
    summary = []
    for r in records:
        res = r.get('result', {})
        summary.append({k: res.get(k) for k in ('mode', 'family', 'p1', 'p2', 'p0', 'R', 'inputs', 'agree_rn',
                                                 'agree_certified_rn', 'disagree_rn', 'disagree', 'unfaithful',
                                                 'max_scaled_midpoint_distance_of_disagreements', 'inversions',
                                                 'value_changes', 'naive_cap', 'naive_inversions',
                                                 'mean_us_per_call', 'consistent_us_per_call') if k in res}
                       | {'name': r['name'], 'exit_code': r['exit_code'],
                          'thresholds': res.get('stats', {}).get('threshold_computed'),
                          'refinements': res.get('stats', {}).get('refinements')})
    git = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    gcc = subprocess.run(['g++', '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    manifest = {'date': time.strftime('%Y-%m-%d'), 'git_head': git, 'working_tree_has_uncommitted_sources': True,
                'compiler': gcc, 'build_command': build_cmd, 'sources_sha256': {s: sha256(s) for s in SOURCES},
                'midpoint_inputs_sha256': sha256(MIDPOINT_INPUTS), 'scipy_compare_exit_code': scipy,
                'all_exit_codes_zero': all(r['exit_code'] == 0 for r in records), 'summary': summary,
                'note': 'Measurements on the listed inputs.  Proofs: docs/CONSISTENT_ROUNDING.md.'}
    (out / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n', encoding='utf-8')
    print(json.dumps({'all_exit_codes_zero': manifest['all_exit_codes_zero'], 'scipy': scipy}))
    return 0 if manifest['all_exit_codes_zero'] and scipy in (None, 0) else 1


if __name__ == '__main__':
    sys.exit(main())
