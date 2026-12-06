"""Compare initial cell sizes on retained native search commands.

Timing experiments never add checkpoint coverage. Native outputs and build
hashes are retained, including timeouts and unsuccessful attempts.
"""
from pathlib import Path
import argparse, json, os, re, sqlite3, subprocess, time
import normal_chunk_search as search


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-date', default='2026-11-09')
    parser.add_argument('--timeout', type=float, default=12)
    args = parser.parse_args()
    folder = search.ROOT / 'results' / args.run_date / 'tail-schedule-pilots'
    folder.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env['PATH'] = str(search.ROOT / 'build/bacsel-deps/mingw64/bin') + os.pathsep + env['PATH']
    env['OPENBLAS_NUM_THREADS'] = '1'
    trials = []
    for cohort in ('dbb85fadbac0', 'd39515f4eb5d'):
        checkpoint = search.ROOT / 'results/2026-11-03/normal-domain-chunks' / cohort / 'checkpoint.sqlite'
        db = sqlite3.connect(checkpoint)
        record = json.loads(db.execute('SELECT record FROM attempts ORDER BY id DESC LIMIT 1').fetchone()[0])
        db.close()
        original = record['command']
        build = Path(original[0]).parent
        digest, manifest = search.verify_build(build)
        e = int(search.option(original, '-e_in'))
        t0, t1 = (int(search.option(original, k)) for k in ('-t0', '-t1'))
        common = None
        for initial in ((21, 25, 27, 29, 31, 33) if e == 6 else (25, 27, 29, 31, 33)):
            command = list(original)
            command[command.index('-t') + 1] = str(initial)
            command[command.index('-t1') + 1] = str(min(t1, t0 + 2**35))
            stem = f'{cohort}-e{e}-t{initial}-{time.time_ns()}'
            out, err = folder / (stem + '.out'), folder / (stem + '.err')
            begin = time.monotonic()
            with out.open('wb') as stdout, err.open('wb') as stderr:
                process = subprocess.Popen(command, cwd=build, env=env, stdout=stdout, stderr=stderr)
                try:
                    code = process.wait(timeout=args.timeout)
                except subprocess.TimeoutExpired:
                    process.terminate(); process.wait(); code = None
            complete = code == 0 and re.search(r'^Done\s*$', err.read_text(), re.M) is not None
            values = search.candidate_values(out) if complete else None
            if complete:
                if common is not None:
                    assert common == values, 'Completed parameter variants disagree.'
                common = values
            row = {'cohort': cohort, 'initial_t': initial, 'command': command,
                   'build_manifest_sha256': digest, 'exit_code': code,
                   'elapsed_seconds': time.monotonic() - begin, 'complete': complete,
                   'candidate_inputs': values, 'stdout': out.name, 'stderr': err.name,
                   'stdout_sha256': search.sha(out), 'stderr_sha256': search.sha(err)}
            trials.append(row)
            search.atomic_json(folder / 'results.json', {'trials': trials, 'timing_only': True,
                'adds_global_coverage': False, 'all_input_successful_totality_proved': False})
            print(cohort, 'e', e, 't', initial, 'seconds', round(row['elapsed_seconds'], 3),
                  'completed', complete, flush=True)


if __name__ == '__main__':
    main()
