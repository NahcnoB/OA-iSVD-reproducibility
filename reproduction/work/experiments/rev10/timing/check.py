"""Recompute the timing sensitivity and rank deficits from archived records."""
import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import fmean

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
TIMES = BASE / 'paper/verification'
CHANNEL = BASE / 'rev7/study'
LIMIT = dict(x=1e-12, u=1e-11, v=1e-11, s=1e-10, top=1e-11)
METHOD = {'plain': 'OA', 'O': 'OA'}


def read(path):
    with path.open(newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f))


def method(row):
    m = row.get('method', row.get('key'))
    return METHOD.get(m, m)


def verify_outputs(rows, expected):
    assert len(rows) == expected and len({int(r['n']) for r in rows}) == expected
    assert all(0 <= float(r[k]) <= lim for r in rows for k, lim in LIMIT.items())


def analyze(data, methods, channel=False):
    """Each condition maps repetition IDs to method -> (accepted s, retries, first s)."""
    result = {'methods': {}, 'reference': {}}
    groups = [g for case in data.values() for g in case.values()]
    for g in groups:
        assert set(g) == set(methods)
        assert all(math.isfinite(t) and t > 0 and n >= 0 for t, n, _ in g.values())
    for m in methods:
        n = sum(g[m][1] for g in groups)
        result['methods'][m] = dict(rejected=n, attempts=n + len(groups), accepted=len(groups))
    for case, reps in data.items():
        assert len(reps) == 20
        means = {m: fmean(g[m][0] for g in reps.values()) for m in ('H', 'R')}
        result['reference'][case] = min(means, key=means.get)

    def contrast(keep, column=0):
        oa, ref, counts = [], [], {}
        for case, reps in data.items():
            fixed = result['reference'][case]
            used = [g for g in reps.values() if keep(g, fixed)]
            assert used
            counts[case] = len(used)
            oa.append(fmean(g['OA'][column] for g in used))
            ref.append(fmean(g[fixed][column] for g in used))
        a, b = math.fsum(oa), math.fsum(ref)
        return dict(pairs=sum(counts.values()), by_case=counts, oa_s=round(a, 10),
                    reference_s=round(b, 10), saving_pct=round(100 * (1 - a / b), 8))

    result['accepted'] = contrast(lambda g, m: True)
    result['first_pass_pairs'] = contrast(lambda g, m: g['OA'][1] == g[m][1] == 0)
    if channel:
        result['first_attempts'] = contrast(lambda g, m: True, column=2)
        result['first_pass_groups'] = contrast(lambda g, m: all(v[1] == 0 for v in g.values()))
    return result


def continuous(series, cases):
    methods = ('OA', 'H', 'R', 'D')
    data = {c: {j: {} for j in range(1, 21)} for c in cases}
    if series == 'ab':
        r = read(HERE / 'set_I_retries.csv')
        retries = {(x['case'], int(x['rep'])): x for x in r}
        assert len(r) == len(retries) == 20 * len(cases)
    for row in read(TIMES / f'{series}_times.csv'):
        c, j, m = row['case'], int(row['rep']), method(row)
        if c not in data:
            continue
        assert m not in data[c][j] and row.get('ok', '1') == '1'
        if series == 'ab':
            t, n = float(row['wall_ms']) / 1000, int(retries[c, j][m])
        else:
            t, n = float(row['wall_s']), int(row['attempts']) - 1
        data[c][j][m] = t, n, None
    outputs = defaultdict(list)
    for row in read(TIMES / f'{series}_audit.csv'):
        outputs[row['case'], method(row)].append(row)
    for c in cases:
        for m in methods:
            verify_outputs(outputs[c, m], 235 if series == 'ab' else 250)
    return analyze(data, methods)


def channel_times():
    methods = ('OA', 'H', 'R', 'T', 'N')
    slots = defaultdict(list)
    for r in read(CHANNEL / 'attempts.csv'):
        slots[r['case'], int(r['block']), method(r)].append(r)
    data = {'A': defaultdict(dict), 'B': defaultdict(dict)}
    for (c, j, m), seq in slots.items():
        assert [int(r['attempt']) for r in seq] == list(range(1, len(seq) + 1))
        assert [int(r['accept']) for r in seq] == [0] * (len(seq) - 1) + [1]
        assert all(r['match'] == '1' and 0 < float(r['wall']) < math.inf for r in seq)
        data[c][j][m] = float(seq[-1]['wall']), len(seq) - 1, float(seq[0]['wall'])
    assert set(data['A']).isdisjoint(data['B'])
    audit = read(CHANNEL / 'audit.csv')
    batch = {int(r['n']): int(r['r99']) for r in read(CHANNEL / 'ref.csv')}
    all_gaps, q6 = Counter(), Counter()
    results = {}
    for c, reps in data.items():
        for m in methods:
            rows = [r for r in audit if r['case'] == c and method(r) == m]
            assert [int(r['n']) for r in rows] == list(range(33, 321))
            assert all(int(r['r99']) == int(r['batch99']) == batch[int(r['n'])] for r in rows)
            verify_outputs([r for r in rows if r['emit'] == '1'], 150 if c == 'A' else 90)
            if (c, m) != ('B', 'OA'):
                continue
            held = None
            for j, r in enumerate(rows, 1):
                q = (4, 2, 6, 3)[(j - 1) // 72]
                assert int(r['q']) == q and int(r['emit']) == int(j % q == 0)
                if j % q == 0:
                    held = batch[j + 32]
                elif held is not None:
                    gap = batch[j + 32] - held
                    all_gaps[gap] += 1
                    if q == 6:
                        q6[gap] += 1
        results[c] = analyze({c: reps}, methods, channel=True)

    def histogram(counts):
        return dict(nonrequests=sum(counts.values()),
                    underestimates=sum(n for gap, n in counts.items() if gap > 0),
                    histogram={str(g): counts[g] for g in sorted(counts)})
    return results, {'all': histogram(all_gaps), 'q6': histogram(q6)}


def compute():
    if not __debug__:
        raise RuntimeError('Run Python with assertions enabled.')
    times, deficits = channel_times()
    return dict(continuous={'I': continuous('ab', 'PA PB TA TB VA VB'.split()),
                            'II': continuous('cross', 'P1 P2 P3 P4 V1 V2 V3 V4'.split())},
                channel=times, rank_deficit_B=deficits)


if __name__ == '__main__':
    actual = compute()
    assert actual == json.loads((HERE / 'summary.json').read_text(encoding='utf-8')), 'Timing summary differs.'
    print('Verified continuous trials, open-channel timings and 99% energy rank deficits.')
