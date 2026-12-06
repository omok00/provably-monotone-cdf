"""Disjoint search scheduling. An assignment or exclusion is NEVER evidence.

The independent union auditor credits only completed native attempts and the
existing tail certificates. Keep one frozen plan for the lifetime of its three
checkpoint cohorts: the chunk runner persists scheduling exclusions as skipped.

Ownership invariant: concatenate the missing half-open integer intervals into
[0,N). The cuts floor(N * cumulative_weight / total_weight) partition [0,N)
exactly, including endpoints and empty pieces. Mapping each piece back to its
original interval therefore assigns every missing input to exactly one lane.
At later batches the allowed set is ownership intersected with the complement
of actual audited coverage. Such scheduling sets never enter the union proof.
"""
import hashlib
import json

LANES = ('main', 'middle', 'tails')


def union(intervals):
    result = []
    for a, b in sorted(intervals):
        if not isinstance(a, int) or not isinstance(b, int) or a >= b:
            raise ValueError('Invalid half-open integer interval')
        if result and a <= result[-1][1]:
            result[-1][1] = max(result[-1][1], b)
        else:
            result.append([a, b])
    return result


def complement(intervals, a, b):
    result, cursor = [], a
    for first, end in union(intervals):
        if first < a or end > b:
            raise ValueError('Interval outside the input inventory')
        if cursor < first:
            result.append([cursor, first])
        cursor = end
    if cursor < b:
        result.append([cursor, b])
    return result


def gaps(coverage, jobs):
    if (coverage.get('certifying_source_builds_only') is not True
            or coverage.get('target_hardness_bits_on_searched_domain') != 180):
        raise ValueError('A source-pinned H180 coverage snapshot is required')
    rows = {row['job']: row for row in coverage['per_job']}
    if len(rows) != len(coverage['per_job']) or set(rows) != {j['id'] for j in jobs}:
        raise ValueError('Coverage inventory differs from the actual input domain')
    result = {}
    for job in jobs:
        row = rows[job['id']]
        covered = union(row['covered_mantissa_intervals'])
        missing = complement(covered, job['t0'], job['t1'])
        count = sum(b - a for a, b in covered)
        if (row['required_inputs'] != job['t1'] - job['t0']
                or row['certified_or_searched_inputs'] != count
                or row['complete'] != (not missing)):
            raise ValueError('Inconsistent coverage counts')
        result[job['id']] = missing
    if (sum(j['t1'] - j['t0'] for j in jobs) != coverage['required_active_inputs']
            or sum(b - a for v in result.values() for a, b in v)
            != coverage['required_active_inputs'] - coverage['unique_certified_or_searched_inputs']):
        raise ValueError('Inconsistent global coverage count')
    return result


def allocate(coverage, jobs, weights=(2, 1, 2)):
    """Split the ordered union of missing integer points in the ratio 2:1:2."""
    if len(weights) != len(LANES) or any(type(w) is not int or w <= 0 for w in weights):
        raise ValueError('Three positive integer weights are required')
    missing = gaps(coverage, jobs)
    count = sum(b - a for v in missing.values() for a, b in v)
    cuts = [count * sum(weights[:i]) // sum(weights) for i in range(4)]
    result = {lane: {j['id']: [] for j in jobs} for lane in LANES}
    cursor = 0
    for job in jobs:
        for a, b in missing[job['id']]:
            for i, lane in enumerate(LANES):
                first, end = max(cursor, cuts[i]), min(cursor + b - a, cuts[i + 1])
                if first < end:
                    result[lane][job['id']].append([a + first - cursor, a + end - cursor])
            cursor += b - a
    assert cursor == count
    return result


def create_plan(root, snapshot, jobs, weights=(2, 1, 2)):
    path = (root / snapshot).resolve()
    if not path.is_relative_to((root / 'results').resolve()):
        raise ValueError('Keep the frozen snapshot under results/')
    raw = path.read_bytes()
    return {'kind': 'scheduling_partition_not_a_certificate', 'schema': 1,
            'coverage_snapshot': path.relative_to(root).as_posix(),
            'coverage_sha256': hashlib.sha256(raw).hexdigest(),
            'lane_order': list(LANES), 'weights': list(weights),
            'assignments': allocate(json.loads(raw), jobs, weights),
            'all_input_successful_totality_proved': False}


def load_plan(root, path, jobs):
    plan = json.loads((root / path).read_text())
    expected = create_plan(root, plan['coverage_snapshot'], jobs, tuple(plan['weights']))
    if plan != expected:
        raise ValueError('Scheduling plan or its frozen snapshot changed')
    return plan


def lane_mask(plan, coverage, jobs, lane):
    """Return a runner exclusion mask and the number of assigned points left."""
    missing = gaps(coverage, jobs)
    remaining, rows, pending_jobs = 0, [], []
    for job in jobs:
        assigned = plan['assignments'][lane][job['id']]
        job_remaining = 0
        for a, b in assigned:
            job_remaining += sum(max(0, min(b, end) - max(a, first))
                                 for first, end in missing[job['id']])
        remaining += job_remaining
        if job_remaining:
            pending_jobs.append(job['id'])
        excluded = complement(assigned, job['t0'], job['t1'])
        excluded += complement(missing[job['id']], job['t0'], job['t1'])
        rows.append({'job': job['id'], 'covered_mantissa_intervals': union(excluded)})
    return {'kind': 'scheduling_exclusions_not_a_coverage_certificate',
            'target_hardness_bits_on_searched_domain': 180, 'per_job': rows,
            'assigned_pending_jobs': pending_jobs,
            'all_input_successful_totality_proved': False}, remaining
