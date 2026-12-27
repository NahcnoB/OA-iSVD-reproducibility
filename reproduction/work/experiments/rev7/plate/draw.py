"""Final-state pressure diagnostic. Run with python3 -B draw.py."""
import csv
import hashlib
import json
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
os.chdir(HERE)
sys.path.insert(0, str(HERE / 'engine'))
for var in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[var] = '1'
import numpy as np
from koo_tec import Figure, render
from layouts import Grid

src = Path('rank_curve.csv')
digest = hashlib.sha256(src.read_bytes()).hexdigest()
assert digest == '68bd7dcbed9a6a21f8241ed26a8fc51a49db2ad7d148d4eca4b8ae9fe83913d4'
with src.open(newline='') as stream:
    rows = list(csv.DictReader(stream))
r = np.arange(1, 201)
data = {}
assert len(rows) == 800
for key in ('batch', 'OA', 'H', 'forced_R'):
    records = [t for t in rows if t['method'] == key]
    assert np.array_equal([int(t['r']) for t in records], r)
    data[key] = d = {c: np.array([float(t[c]) for t in records]) for c in records[0] if c not in ('method', 'r')}
    for c in ('res_direct', 'res_dual'):
        assert [int(r[d[c] <= target][0]) for target in (.1, .01, .001, .0001)] == [5, 9, 15, 20]
    # Both map errors and the direct-dual gap have the same batch norm denominator.
    a, b, g = [d[c] for c in ('map_direct', 'map_dual', 'map_direct_dual')]
    eps = 2e-22 + 2e-12 * np.maximum(a, b)
    assert np.all(abs(a-b) <= g+eps) and np.all(g <= a+b+eps)

R, O = data['forced_R'], data['OA']
assert np.array_equal(r[R['map_direct'] > 1e-6], r[31:])
assert np.array_equal(r[O['map_direct'] > 1e-8], [128])
assert np.all(R['map_dual'] < 1e-6)
assert max(R['map_direct'][:20]) < 5e-10
summary = dict(source_sha256=digest, first_ranks=[5, 9, 15, 20],
               max_relative_residual_difference_through_199=max(abs(R['res_direct'][:-1]/O['res_direct'][:-1]-1)),
               selected={key: {str(k): {c:y[k-1] for c,y in d.items()} for k in (20,32,128,200)} for key,d in data.items()})

f = Figure('Figure10', width_mm=166, line_width=.75)
grid = Grid(f, 1, 3, aspect=1.01, left=40, right=9, hgap=47, legend=1)
def panel(col, name, title, ylabel):
    low, high = ((-15.3, .6) if col == 0 else (-15.5, -4.4))
    ticks = range(-15, 1, 3) if col == 0 else range(-15, -4, 2)
    b = grid.box(0, col, [0,210], [10.**low,10.**high], [0,50,100,150,200],
                 {10.**k: '10^{%d}' % k for k in ticks}, log='y',
                 xlabel=r'Retained velocity modes, $r$', ylabel=ylabel, off=32,
                 name=name, title=title)
    b.titles = ('Retained velocity modes', ylabel)
    return b
field = panel(0, 'field', 'Pressure reconstruction', 'Relative residual')
forced = panel(1, 'forced', 'Forced R', 'Relative map discrepancy')
normal = panel(2, 'normal', 'OA-iSVD', 'Relative map discrepancy')
def curve(b, y, c, ls, label, markers=(), symbol='o'):
    assert np.isfinite(y).all() and np.all((y > b.yr[0]) & (y < b.yr[1]))
    b.xy(r, y, c, ls, name=label)
    if markers:
        i = np.array(markers)-1
        b.mark(r[i], y[i], c, m=symbol, name=label+' selected ranks')
curve(field, O['res_direct'], 'blue', '-', 'OA direct', (200,))
curve(field, R['res_direct'], 'red', '--', 'Forced R direct', (20,32,200), 's')
curve(forced, R['map_direct'], 'red', '--', 'Forced R direct vs batch', (20,32,200), 's')
curve(forced, R['map_dual'], 'teal', '-', 'Forced R dual vs batch', (20,32,200), 'd')
curve(normal, O['map_direct'], 'blue', '-', 'OA direct vs batch', (20,32,128,200))
curve(normal, O['map_direct_dual'], 'ink', '-.', 'OA direct vs OA dual', (128,), '^')
grid.legend([('OA-iSVD direct', 'blue', '-', 'o'), ('Forced R direct', 'red', '--', 's'),
             ('Forced R dual', 'teal', '-', 'd'), ('OA-iSVD direct vs. dual', 'ink', '-.', '^')])
render(backend='matplotlib')
Path('metrics.json').write_text(json.dumps(summary, indent=2)+'\n')
