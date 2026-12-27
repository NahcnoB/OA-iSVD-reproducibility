"""Check the reviewed vector plate against the archived pressure diagnostics."""
import csv, hashlib, os, re, sys, zlib
from pathlib import Path
here = Path(__file__).resolve().parent
os.chdir(here)
sys.path.insert(0, str(here / 'engine'))
from validate import verify

verify(Path('Figure10.check.json'))
raw = Path('rank_curve.csv')
assert hashlib.sha256(raw.read_bytes()).hexdigest() == '68bd7dcbed9a6a21f8241ed26a8fc51a49db2ad7d148d4eca4b8ae9fe83913d4'
with raw.open(newline='') as f:
    rows = {(d['method'], int(d['r'])): d for d in csv.DictReader(f)}
assert len(rows) == 800
spec = {
    'field': [('OA', 'res_direct', [200]), ('forced_R', 'res_direct', [20,32,200])],
    'forced': [('forced_R', 'map_direct', [20,32,200]), ('forced_R', 'map_dual', [20,32,200])],
    'normal': [('OA', 'map_direct', [20,32,128,200]), ('OA', 'map_direct_dual', [128])],
}
for pane, sources in spec.items():
    lines = Path('layers/Figure10_'+pane+'.dat').read_text().splitlines()
    zones = []
    for line in lines[1:]:
        if line.startswith('ZONE '):
            zones.append([])
        else:
            x,y = map(float,line.split())
            zones[-1].append((x,y))
    expected = []
    for method, col, marks in sources:
        for ranks in (range(1,201), marks):
            expected.append([(x,float(rows[method,x][col])) for x in ranks])
    assert zones == expected, pane
    print(pane, 'two complete curves and all markers match the archived CSV')
# Count explicit line-width commands for this Matplotlib + pdfLaTeX build.
buf = Path('Figure10.pdf').read_bytes()
counts = []
for m in re.finditer(rb'\bstream\r?\n', buf):
    try:
        stream = zlib.decompress(buf[m.end():])
    except zlib.error:
        continue
    widths = re.findall(rb'\b([\d.]+) w\b', stream)
    count = sum(abs(float(w)-.75) < 1.e-4 for w in widths)
    if count:
        counts.append(count)
assert sorted(counts)==[2,2,2,4], counts
print('PDF stroke widths verified for six curves and four legend lines at 0.75 bp.')
