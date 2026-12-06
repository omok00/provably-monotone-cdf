"""Check exact ownership, scheduling masks, and zero proof credit for skips."""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile
from unittest.mock import patch

import normal_campaign_partition as partition
import normal_chunk_search as search


def points(intervals):
    return {i for a, b in intervals for i in range(a, b)}


def snapshot(jobs, covered):
    rows = []
    for j in jobs:
        intervals = partition.union([[i, i + 1] for i in covered if j['t0'] <= i < j['t1']])
        count = len(points(intervals))
        rows.append({'job': j['id'], 'required_inputs': j['t1'] - j['t0'],
                     'certified_or_searched_inputs': count,
                     'complete': count == j['t1'] - j['t0'],
                     'covered_mantissa_intervals': intervals})
    return {'certifying_source_builds_only': True,
            'target_hardness_bits_on_searched_domain': 180,
            'required_active_inputs': sum(j['t1'] - j['t0'] for j in jobs),
            'unique_certified_or_searched_inputs': len(covered), 'per_job': rows}


def check_controller_wait_and_batch():
    """Run the real controller with simulated children, never real evidence."""
    import run_normal_full_campaign as campaign
    jobs = [{'id': 'first', 'e_in': 0, 't0': 0, 't1': 4, 'input_count': 4},
            {'id': 'second', 'e_in': 1, 't0': 4, 't1': 8, 'input_count': 4}]
    cases = []
    for case, covered in [('owned_complete', {0, 1, 2}), ('owned_pending', {0})]:
        with tempfile.TemporaryDirectory(prefix='normal-controller-test-') as temp:
            root = Path(temp); folder = root / 'results/2026-11-03'
            folder.mkdir(parents=True)
            frozen = folder / 'frozen.json'; frozen.write_text(json.dumps(snapshot(jobs, set())))
            plan = partition.create_plan(root, frozen, jobs)
            planpath = folder / 'plan.json'; planpath.write_text(json.dumps(plan))
            current = snapshot(jobs, covered)
            current.update(complete_jobs=sum(r['complete'] for r in current['per_job']),
                           required_jobs=2, pending_jobs=[r['job'] for r in current['per_job'] if not r['complete']],
                           domain_coverage_complete=False)
            stop = root / 'stop'
            commands = []

            class Child:
                def __init__(self, command, **kwargs):
                    commands.append(command)
                    self.command = command

                def wait(self):
                    if self.command[1] == 'scripts/audit_normal_combined.py':
                        (folder / 'normal-certifying-coverage.json').write_text(json.dumps(current))
                    elif self.command[1] == 'scripts/normal_chunk_search.py':
                        stop.touch()
                    else:
                        raise AssertionError('Incomplete global coverage reached finalization')
                    return 0

            argv = ['run_normal_full_campaign.py', '--partition-file', str(planpath),
                    '--stop-file', str(stop), '--build-dir', 'build/simulated']
            with patch.object(campaign, 'ROOT', root), \
                 patch.object(campaign.search, 'inventory', return_value=(jobs, 8)), \
                 patch.object(campaign.subprocess, 'Popen', Child), \
                 patch.object(campaign.sys, 'argv', argv), \
                 patch.object(campaign.time, 'sleep', side_effect=lambda _: stop.touch()):
                campaign.main()
            state = json.loads((folder / 'normal-full-campaign.json').read_text())
            assert state['stage'] == 'stopped_at_batch_boundary'
            batches = [c for c in commands if c[1] == 'scripts/normal_chunk_search.py']
            assert len(batches) == (1 if case == 'owned_pending' else 0)
            if batches:
                maskpath = Path(search.option(batches[0], '--skip-covered'))
                assert maskpath.name == 'normal-full-campaign-scheduling-exclusions.json'
                mask = json.loads(maskpath.read_text())
                allowed = set(range(8)) - set().union(*(points(r['covered_mantissa_intervals']) for r in mask['per_job']))
                assert allowed == {1, 2}
            cases.append(case + ': no premature finalization; stop honored')
    return cases


def check_shared_significands():
    # Real binades reuse the same 53-bit significand coordinates. Ownership is
    # over (job ID, significand), not the significand integer alone.
    first = 2**52
    jobs = [{'id': name, 't0': first, 't1': first + 4, 'input_count': 4}
            for name in ['positive', 'negative']]
    domain = [(j['id'], i) for j in jobs for i in range(first, first + 4)]
    checks = 0
    for bits in range(256):
        covered = {point for k, point in enumerate(domain) if bits & (1 << k)}
        rows = [snapshot([j], {i for name, i in covered if name == j['id']})['per_job'][0] for j in jobs]
        data = {'certifying_source_builds_only': True,
                'target_hardness_bits_on_searched_domain': 180,
                'required_active_inputs': 8, 'unique_certified_or_searched_inputs': len(covered),
                'per_job': rows}
        assignments = partition.allocate(data, jobs)
        owned = {lane: {(name, i) for name, intervals in assignments[lane].items()
                        for i in points(intervals)} for lane in partition.LANES}
        assert set.union(*owned.values()) == set(domain) - covered
        assert sum(map(len, owned.values())) == 8 - len(covered)
        for lane in partition.LANES:
            mask, remaining = partition.lane_mask({'assignments': assignments}, data, jobs, lane)
            excluded = {(r['job'], i) for r in mask['per_job'] for i in points(r['covered_mantissa_intervals'])}
            assert set(domain) - excluded == owned[lane]
            assert remaining == len(owned[lane])
            checks += 1
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    jobs = [{'id': 'first', 't0': 0, 't1': 4, 'input_count': 4},
            {'id': 'second', 't0': 4, 't1': 8, 'input_count': 4}]
    domain = set(range(8))
    mask_checks = 0
    for bits in range(256):
        covered = {i for i in domain if bits & (1 << i)}
        current = snapshot(jobs, covered)
        assignments = partition.allocate(current, jobs)
        plan = {'assignments': assignments}
        owned = {lane: set().union(*(points(v) for v in assignments[lane].values()))
                 for lane in partition.LANES}
        assert set.union(*owned.values()) == domain - covered
        assert sum(map(len, owned.values())) == len(domain - covered)
        # Also check masks after independently completing any one missing point.
        updates = [covered] + [covered | {i} for i in domain - covered]
        for updated in updates:
            for lane in partition.LANES:
                mask, remaining = partition.lane_mask(plan, snapshot(jobs, updated), jobs, lane)
                excluded = set().union(*(points(r['covered_mantissa_intervals']) for r in mask['per_job']))
                assert domain - excluded == owned[lane] - updated
                assert remaining == len(owned[lane] - updated)
                expected_jobs = [j['id'] for j in jobs if points(assignments[lane][j['id']]) - updated]
                assert mask['assigned_pending_jobs'] == expected_jobs
                mask_checks += 1
    boundary_checks = []
    with tempfile.TemporaryDirectory(prefix='normal-partition-') as temp:
        root = Path(temp)
        folder = root / 'results'; folder.mkdir()
        source = folder / 'frozen.json'
        source.write_text(json.dumps(snapshot(jobs, {0, 7})))
        plan = partition.create_plan(root, source, jobs)
        path = folder / 'plan.json'; path.write_text(json.dumps(plan))
        assert partition.load_plan(root, path, jobs) == plan
        plan['assignments']['main']['first'] = [[0, 4]]
        path.write_text(json.dumps(plan))
        try:
            partition.load_plan(root, path, jobs)
        except ValueError:
            boundary_checks.append('tampered assignment rejected')
        else:
            raise AssertionError('Tampered ownership accepted')
        plan = partition.create_plan(root, source, jobs)
        path.write_text(json.dumps(plan)); source.write_text(json.dumps(snapshot(jobs, {0, 1, 7})))
        try:
            partition.load_plan(root, path, jobs)
        except ValueError:
            boundary_checks.append('changed frozen snapshot rejected')
        else:
            raise AssertionError('Changed snapshot accepted')
        # Exercise the actual persistent runner's exclusion operation. Even an
        # exclusion covering the ENTIRE inventory must contribute zero evidence.
        db = search.connect(root / 'checkpoint.sqlite')
        search.init(db, {'target_m': 180}, jobs)
        excluded = folder / 'mask.json'
        excluded.write_text(json.dumps({'target_hardness_bits_on_searched_domain': 180,
            'per_job': [{'job': j['id'], 'covered_mantissa_intervals': [[j['t0'], j['t1']]]} for j in jobs]}))
        search.skip_covered(db, excluded)
        audited = search.audit(db, root, {'target_m': 180}, jobs)
        assert audited['unique_completed_search_inputs'] == 0
        assert audited['complete_jobs'] == 0
        assert db.execute("SELECT COUNT(*) FROM cells WHERE state='skipped'").fetchone()[0] == 2
        boundary_checks.append('persistent skipped cells receive zero audited coverage')
        db.close()
    for bad in [(0, 1, 2), (1, 2), (1, -1, 2)]:
        try:
            partition.allocate(snapshot(jobs, set()), jobs, bad)
        except ValueError:
            boundary_checks.append('invalid weights rejected: ' + repr(bad))
        else:
            raise AssertionError('Invalid weights accepted')
    result = {'exhaustive_initial_coverage_subsets': 256,
              'lane_mask_and_incremental_coverage_checks': mask_checks,
              'boundary_checks': boundary_checks,
              'controller_simulation_checks': check_controller_wait_and_batch(),
              'shared_53_bit_significand_lane_checks': check_shared_significands(),
              'passed': True, 'scope': 'Scheduling checks; no new numerical certificate',
              'source_sha256': {name: hashlib.sha256((search.ROOT / name).read_bytes()).hexdigest()
                  for name in ['scripts/normal_campaign_partition.py', 'scripts/run_normal_full_campaign.py',
                               Path(__file__).resolve().relative_to(search.ROOT).as_posix()]}}
    if args.output:
        target = search.ROOT / args.output
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
