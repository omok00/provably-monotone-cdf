"""Time source-pinned search settings without adding any coverage evidence.

The running campaigns are neither stopped nor changed. Every trial uses the
specified hardness screen, canonical integer input interval, and verified build.
Timeouts remain incomplete; a native error stops the experiment.
"""
from pathlib import Path
import argparse, json, os, re, subprocess, time
import normal_chunk_search as search

ROOT = search.ROOT


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--run-date', default='2026-11-10')
    ap.add_argument('--e-in', type=int, default=5)
    ap.add_argument('--build-dir', type=Path, action='append',
                    help='Repeat to compare builds in rotating order on identical intervals.')
    ap.add_argument('--starts', type=int, nargs='+', required=True)
    ap.add_argument('--chunk-bits', type=int, default=36)
    ap.add_argument('--hardness', type=int, default=180)
    ap.add_argument('--initial-t', type=int, nargs='+', default=[23, 25, 27, 29])
    ap.add_argument('--threads', type=int, default=2)
    ap.add_argument('--timeout', type=float, default=20)
    ap.add_argument('--repetitions', type=int, default=1)
    args = ap.parse_args()
    assert re.fullmatch(r'\d{4}-\d{2}-\d{2}', args.run_date)
    assert 1 <= args.chunk_bits <= 48 and 1 <= args.threads <= 512
    assert args.timeout > 0 and args.repetitions > 0
    assert 0 <= args.hardness <= 180
    assert len(set(args.initial_t)) == len(args.initial_t)
    assert all(0 <= t <= 48 for t in args.initial_t)
    job = next(j for j in search.inventory()[0]
               if j['sign'] == 'negative' and j['e_in'] == args.e_in)
    width = 1 << args.chunk_bits
    assert all(job['t0'] <= a < a + width <= job['t1'] for a in args.starts)
    builds = [(ROOT / p).resolve() for p in (args.build_dir or
              [Path('build/bacsel-selected-raw-0_999-safe-project2')])]
    manifests = {b: search.verify_build(b) for b in builds}
    folder = ROOT / 'results' / args.run_date / 'search-schedule-pilots' / str(time.time_ns())
    folder.mkdir(parents=True)
    env = os.environ.copy()
    env['PATH'] = str(ROOT / 'build/bacsel-deps/mingw64/bin') + os.pathsep + env['PATH']
    env['OPENBLAS_NUM_THREADS'] = '1'
    report = {'timing_only': True, 'adds_global_coverage': False,
              'concurrent_campaigns_continue': True,
              'build_manifest_sha256': {b.relative_to(ROOT).as_posix(): manifests[b][0] for b in builds},
              'runner_sha256': search.sha(Path(__file__)), 'trials': []}
    expected = {}
    for repetition in range(args.repetitions):
        settings = args.initial_t[repetition % len(args.initial_t):] + args.initial_t[:repetition % len(args.initial_t)]
        order = builds[repetition % len(builds):] + builds[:repetition % len(builds)]
        for a in args.starts:
            for t in settings:
              for build in order:
                digest, manifest = manifests[build]
                exe = build / 'bacsel-survival.exe'
                env['PATH'] = str(ROOT / 'build/bacsel-deps/mingw64/bin') + os.pathsep + os.environ['PATH']
                stem = f'{build.name}-e{args.e_in}-a{a}-t{t}-r{repetition}'
                out, err = folder / (stem + '.out'), folder / (stem + '.err')
                cmd = [str(exe), '-rnd_mode', 'nearest', '-prec', '384',
                       '-n', '53', '-nn', '53', '-m', str(args.hardness), '-e_in', str(args.e_in),
                       '-t0', str(a), '-t1', str(a + width), '-t', str(t),
                       '-d', '9', '-alpha', '4', '-nthreads', str(args.threads), '-v']
                assert search.sha(exe) == manifest['executables'][exe.name]
                started = time.monotonic()
                with out.open('w') as stdout, err.open('w') as stderr:
                    process = subprocess.Popen(cmd, cwd=build, env=env, stdout=stdout, stderr=stderr)
                    try:
                        code = process.wait(timeout=args.timeout)
                    except (subprocess.TimeoutExpired, KeyboardInterrupt) as exception:
                        process.terminate(); process.wait(); code = None
                        if isinstance(exception, KeyboardInterrupt): raise
                    stdout.flush(); stderr.flush()
                    os.fsync(stdout.fileno()); os.fsync(stderr.fileno())
                elapsed = time.monotonic() - started
                state = search.native_outcome(code, err.read_text())
                record = {'command': cmd, 'state': state, 'exit_code': code,
                          'build_directory': build.relative_to(ROOT).as_posix(),
                          'build_manifest_sha256': digest,
                          'elapsed_seconds': elapsed, 'initial_t': t, 'repetition': repetition,
                          'cell_a': a, 'cell_b': a + width, 'job': job['id'],
                          'stdout': out.name, 'stderr': err.name,
                          'stdout_sha256': search.sha(out), 'stderr_sha256': search.sha(err),
                          'executable_sha256': search.sha(exe)}
                candidates = search.candidate_values(out)
                record['candidate_count'] = len(candidates)
                if state == 'search_completed':
                    search.verify_record(record, folder, job, a, a + width, args.hardness)
                    if a in expected:
                        assert candidates == expected[a], 'Completed settings disagree'
                    expected[a] = candidates
                    calls = re.search(r'Number of calls to LLL: (\d+) \((\d+) successful\)', err.read_text())
                    if calls:
                        record['lll_calls'] = int(calls[1])
                        record['successful_lll_calls'] = int(calls[2])
                report['trials'].append(record)
                search.atomic_json(folder / 'results.json', report)
                print(build.name, job['id'], a, 't', t, state, round(elapsed, 3),
                      'LLL', record.get('lll_calls'), flush=True)
                if state == 'failed':
                    raise RuntimeError('Native error; see ' + str(err))
    print('Timing-only report:', folder / 'results.json', flush=True)


if __name__ == '__main__':
    main()
