"""Verify the archived OA-iSVD tables without running a solver or accessing a network."""
from collections import Counter, defaultdict
from pathlib import Path
import csv
import hashlib
import json
import math
import os
import shutil
import statistics
import subprocess
import sys
import tempfile

if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):
    raise SystemExit('Use Python without -O, -OO or PYTHONOPTIMIZE.')
for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'
import numpy as np

ROOT = Path(__file__).resolve().parent
P = ROOT / 'work/experiments'
Q = P / 'paper/verification'
A = P / 'rev2/analysis'
S = P / 'rev3/verification'
LIMIT = dict(x=1e-12, u=1e-11, v=1e-11, s=1e-10, top=1e-11)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open(newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f))


def load(path):
    return json.loads(path.read_text(encoding='utf-8'))


def compare(a, b, label):
    """Check all fields, allowing small differences in derived floating-point summaries."""
    if isinstance(a, dict):
        assert a.keys() == b.keys(), label
        for name in a:
            compare(a[name], b[name], f'{label}/{name}')
    elif isinstance(a, list):
        assert len(a) == len(b), label
        for i, (x, y) in enumerate(zip(a, b)):
            compare(x, y, f'{label}/{i}')
    elif a != b:
        if isinstance(a, (int, bool)) or (isinstance(a, str) and a.isdigit()):
            raise AssertionError((label, a, b))
        assert math.isclose(float(a), float(b), rel_tol=2e-11, abs_tol=0.0), (label, a, b)


def inventory():
    for path, base in ((ROOT/'SHA256SUMS.txt', ROOT), (S/'frozen_subset.sha256', S.parent)):
        rows = path.read_text().splitlines()
        for line in rows:
            h, name = line.split('  ', 1)
            target = (base/name).resolve()
            assert target.is_relative_to(ROOT) and sha(target) == h, name
        print(f'Checked {len(rows)} file digests from {path.name}.')
    ref = read(ROOT/'work/reference/sigma.csv')
    assert len(ref) == 19604
    i = 0
    for n in range(32, 201):
        v = ref[i:i+n]
        assert [(int(r['n']), int(r['i'])) for r in v] == [(n, j) for j in range(1, n+1)]
        a = [float(r['sigma']) for r in v]
        assert all(math.isfinite(t) and t > 0 for t in a) and a == sorted(a, reverse=True)
        i += n
    assert i == len(ref)


def reproduce():
    # Delete each derived target in the temporary copy before running its producer.
    jobs = [
        ('paper', 'analyse.py', 'verification/summary.json verification/emitted.csv verification/boundary.csv verification/transport.csv verification/example.csv'),
        ('paper', 'paired.py', 'verification/matched.csv'),
        ('paper', 'check_extra.py', 'verification/bounds.csv verification/extra.json'),
        ('rev2', 'budget.py', 'analysis/interval.csv'),
        ('rev2', 'tracking.py', 'analysis/angle.csv'),
        ('rev2', 'analysis_new.py', 'analysis/new.json'),
        ('rev2', 'sham_test.py', 'analysis/control.json'),
        ('rev2/qr', 'summarize.py', 'maxima.csv pairs.csv blocks.csv results.json'),
        ('rev3', 'tests/precheck.py', 'verification/accuracy.json verification/expected.txt tests/order.txt'),
        ('rev3', 'tests/report.py', 'verification/times.json verification/table.csv'),
    ]
    with tempfile.TemporaryDirectory(prefix='oa-check-') as directory:
        copy = Path(directory)/'experiments'
        shutil.copytree(P, copy)
        for folder, script, files in jobs:
            work = copy/folder
            for rel in files.split():
                (work/rel).unlink()
            proc = subprocess.run([sys.executable, '-B', script], cwd=work, stdout=subprocess.PIPE, text=True, check=True)
            if script == 'tracking.py':
                (work/files).write_text(proc.stdout)
            for rel in files.split():
                a, b = P/folder/rel, work/rel
                if a.read_bytes() == b.read_bytes():
                    continue
                if rel.endswith('.json'):
                    compare(load(a), load(b), rel)
                elif 'angle.csv' in rel:
                    compare(a.read_text().split(), b.read_text().split(), rel)
                elif rel.endswith('.csv'):
                    compare(read(a), read(b), rel)
                else:
                    raise AssertionError(rel)
            print(f'Checked {folder}/{script}.')


def check_accuracy(rows):
    assert rows
    for row in rows:
        for k, limit in LIMIT.items():
            assert 0 <= float(row[k]) <= limit, (row, k)


def inspect_main():
    s = load(Q/'summary.json')
    for suite, count, saving in [('ab', 1504, 10.09), ('cross', 2332, 4.73)]:
        r = read(Q/f'{suite}_audit.csv')
        check_accuracy(r)
        assert s[suite+'Audplain']['outputs'] == count
        assert len([x for x in r if x.get('key', x.get('method')) == 'plain']) == count
        assert round(s[suite+'PVHR']['saving'], 2) == saving
    assert s['gateall']['outputs'] == len(read(Q/'matched.csv')) == 450
    assert s['check']['points'] == 90
    assert s['forced']['first'] == 43 and s['forced']['viol'] == 158
    # Whole-stream choice by condition, including the work of switching.
    obs = read(Q/'mixed.csv')
    save = defaultdict(float)
    for r in obs:
        if r['case'][0] == 'C':
            continue
        ref = s['cross'+r['case']]['winner']
        save[int(r['q'])] += (float(r[ref+'_ms']) - float(r['plain_ms'])) / 1000
    expected = s['crossPVHR']['base'] - s['crossPVHR']['method']
    print('Set II block contributions in seconds, q = 1, 2, 3, 4:', [round(save[q], 3) for q in range(1, 5)])
    assert abs(sum(save.values())-expected) < 1e-8, (save, expected)
    print('Main experiments: 3,836 OA-iSVD outputs, 450 matched recoveries.')


def segments():
    # Rebuild segment totals without using the accepted flag as the decision rule.
    groups = defaultdict(list)
    for x in read(Q/'segment_counters.csv'):
        ok = all(x[k] == x['p'+k] for k in ('user','sys','instr','cycles'))
        assert ok == bool(int(x['accepted']))
        groups[x['case'], x['rep'], x['method']].append(x)
    records = read(Q/'seg_times.csv')
    assert len(groups) == len(records) == 420
    for r in records:
        rows = groups[r['case'], r['rep'], r['method']]
        length = 168 if r['case']=='CA' else 480
        pos, attempt = 1, 1
        for row in rows:
            assert (int(row['lo']), int(row['hi']), int(row['attempt'])) == (pos, min(pos+19, length), attempt)
            if row['accepted']=='1':
                pos, attempt = int(row['hi'])+1, 1
            else:
                attempt += 1
        assert pos == length+1
        total = math.fsum(float(x['wall']) for x in rows if x['accepted']=='1')
        assert math.isclose(total, float(r['wall']), rel_tol=2e-13)
    for name in ('plain','brand','hss'):
        rows = [x for (c, _, k), rr in groups.items() if c != 'CA' and k == name for x in rr]
        rejected = sum(x['accepted']=='0' for x in rows) / len(rows)
        t = math.fsum(float(x['wall']) for x in rows if x['attempt']=='1') / 20
        print(f'{name}: {100*rejected:.2f}% of timed segments rejected, mean first-attempt sum {t:.3f} s.')
    c = next(r for r in read(Q/'seg_audit.csv') if r['case']=='CA' and r['method']=='brand')
    assert int(c['violations']) == 32 and int(c['outputs']) == 94


def diagnostics():
    transitions = read(A/'switch.csv')
    assert len(transitions) == 15
    for r in transitions:
        assert math.isclose(float(r['p'])**2, 2*float(r['c'])**2 + 2*float(r['a'])**2, rel_tol=1e-12)
        assert abs(float(r['d']) - float(r['p0'])) <= float(r['rad'])
    assert max(abs(float(r['p0'])/float(r['d'])-1) for r in transitions[:8]) < .01
    interval = read(A/'interval.csv')
    assert len(interval)==528 and all(float(r['lower']) <= float(r['delta']) <= float(r['upper']) for r in interval)
    ctrl = [x for x in interval if x['case'] != 'Craw']
    assert len(ctrl) == 360
    print('Median upper bound / defect over 360 diagnostic appends:', [round(statistics.median(float(t[k])/float(t['delta']) for t in ctrl), 2) for k in ('B1','upper')])
    assert load(A/'new.json')['polar']['wins'] == 120
    assert load(A/'control.json')['control']['better'] == 120
    for path in A.glob('audit*.csv'):
        data = [x for x in read(path) if x['emit']=='1']
        assert len(data)==250
        check_accuracy(data)
    for r in read(A/'fields.csv'):
        assert float(r['relative_residual']) == float(r['residual_norm'])/float(r['input_norm'])
        assert float(r['relative_batch_difference']) == float(r['difference_norm'])/float(r['batch6_norm'])
    m = read(A/'gram.csv')[1]
    assert (m['method'],m['row'],m['column']) == ('forced','2','114')
    assert round(100*float(m['tail10_squared'])/float(m['gram_fro'])**2, 2) == 5.37
    assert len(read(P/'rev2/qr/attempts.csv'))==85
    assert len(read(P/'rev2/qr/times.csv'))==40


def suffix():
    a = read(S/'attempt.csv')
    assert len(a)==240 and all(x['ok']=='1' for x in a)
    assert Counter((x['case'],x['q'],x['key']) for x in a) == Counter({(c,q,k):20 for c in 'PV' for q in ('4','12') for k in 'HRN'})
    checks = read(S/'check.csv')
    emit = [x for x in checks if x['emit']=='1']
    assert len(checks)==3072 and len(emit)==512
    check_accuracy(emit)
    ev = {(x['case'],x['q'],x['key'],x['n']):float(x['v']) for x in emit}
    assert len(ev)==512
    for (c, q, k, n), e in ev.items():
        if k in 'NZ':
            assert e < ev[c,q,'R',n]
    for c, d in load(S/'times.json').items():
        assert d['RH']['ci'][1]<0 and d['NR']['ci'][0]<0<d['NR']['ci'][1]
        print(f"{c}: R vs H {d['RH']['change']:+.2f}%, N vs R {d['NR']['change']:+.2f}%.")
    print('Suffix experiment: 240 timed runs, 512 accuracy checks including Z. The q = 12 outputs also occur at q = 4.')


if __name__ == '__main__':
    inventory()
    reproduce()
    inspect_main()
    segments()
    diagnostics()
    suffix()
    subprocess.run([sys.executable, '-B', ROOT/'check_transfer.py'], check=True)
    subprocess.run([sys.executable, '-B', S.parent/'independent/entry320/verify.py', '--records'], check=True)
    print('All recorded-table checks passed. No solver or timed benchmark was run.')
