"""Summarize archived or regenerated CSVs. Python standard library only."""
import csv
import itertools
import json
from pathlib import Path
from statistics import median
import sys

if not __debug__:
    raise RuntimeError('Run without -O to enable the numerical checks.')
if len(sys.argv)>2:
    raise SystemExit('Usage: python3 report.py [RESULTS_DIRECTORY]')
root=Path(sys.argv[1]) if len(sys.argv)==2 else Path(__file__).resolve().parent

def rows(name):
    with (root/name).open(encoding='utf-8',newline='') as stream:
        return list(csv.DictReader(stream))

def sweep(name):
    records=rows('data/'+name+'.csv')
    assert [int(v['rank']) for v in records]==list(range(1,201))
    return {k:[float(v[k]) if v[k] else None for v in records] for k in records[0]}

def count(a,b):
    return sum(x<y for x,y in zip(a,b,strict=True))

def ratio(a,b):
    return [x/y for x,y in zip(a,b,strict=True)]

a=sweep('all_ranks')
b=sweep('extra')
s=sweep('true_spectrum')
z=sweep('redone')
o=sweep('reorder')
cuts=sweep('cuts')
names=['batch','oa','H']
batch,oa,h=(a[k] for k in names)
assert cuts['D32']==h and cuts['D68']==oa
assert a['denominator']==b['denominator']==z['denominator']==o['denominator']==cuts['denominator']
print('Relative spectral error of the pressure map, one simulated wake, n = 200')
print('Method     median       peak         peak rank   e(129)       e(200)        minima')
for key in names:
    t=a[key]
    minima=sum(t[i]==min(a[k][i] for k in names) for i in range(200))
    print(f'{key:8}   {median(t):.5e}  {max(t):.5e}  {t.index(max(t))+1:3d}         {t[128]:.5e}  {t[-1]:.5e}    {minima:3d}')
for left,right in itertools.combinations(names,2):
    x,y=a[left],a[right]
    swaps=sum((u<v)!=(p<q) for u,v,p,q in zip(x,y,s[left],s[right],strict=True))
    print(f'{right} below {left} at {count(y,x)} ranks, median {left}/{right} = {median(ratio(x,y)):.7g}, reversals after spectrum substitution = {swaps}')
    assert swaps==0
print('Ranks with batch error below OA:',[j for j,(x,y) in enumerate(zip(batch,oa),1) if x<y])
print('Relative gap and batch error at 106 and 128:',[(i,a['next_gap'][i-1],batch[i-1]) for i in [106,128]])
print('Median ratio DGESVD/DGESDD:',median(ratio(b['DGESVD'],batch)))
c=b['CGS2_DGESDD']
print('CGS2 error at 128:',c[127])
print('CGS2 below batch, CGS2 below OA, OA below CGS2:',count(c,batch),count(c,oa),count(oa,c))
print('Median absolute relative shift after redecomposing OA coordinates:',median(abs(v-1) for v in ratio(z['OA_redone'],oa)))
for key in ['OA_redone','H_redone']:
    print(key,'at rank 128:',z[key][127], 'ranks below batch:',count(z[key],batch))
matches=[count(o[f'{i}_OA'],o[f'{i}_batch']) for i in range(8)]
print('OA below batch for each common row order:',matches)
print('OA below batch at rank 128, out of 8 orders:',sum(o[f'{i}_OA'][127]<o[f'{i}_batch'][127] for i in range(8)))
print('Median and rank 128 error for each final D column:')
for k in ('D32','D33','D40','D50','D68','D100','D128','D200'):
    print(k,median(cuts[k]),cuts[k][127])
print('OA below fixed D:',count(oa,cuts['D200']))
print('Temporal Gram defects:',[(q['name'],float(q['W_gram'])) for q in rows('control/controls.csv')[:3]])
print('First excluded input at 128. Signed projection, gain ratio and one-term residual:')
for q in rows('independent/pair.csv'):
    print(q['method'],q['mixing'],q['gain_ratio'],q['single_term_residual'])
print('Signed mixing at 128. Coordinate term, spectral residual and projection:')
for q in rows('control/adjacent.csv'):
    if q['i']=='128':
        print(q['key'],q['from_R'],q['from_spectral'],q['projection'])
split=rows('independent/spatial_split.csv')
d={k:[float(q['discarded']) for q in split if q['method']==k and q['r']!='200'] for k in names}
assert all(len(y)==199 for y in d.values())
print('Discarded subspace, OA below batch out of 199:',count(d['oa'],d['batch']))
print('Discarded subspace, median batch/OA:',median(ratio(d['batch'],d['oa'])))
print('Maximum relative residual before rounding:',max(v['relative_residual'] for v in json.loads((root/'data/residuals.json').read_text()).values()))
audit=rows('independent/audit_all.csv')
assert len(audit)==600 and len({(q['key'],int(q['r'])) for q in audit})==600
delta=max(abs(a[q['key']][int(q['r'])-1]/float(q['refined'])-1) for q in audit)
print('Maximum relative difference across 600 responses in the separate GMP check:',delta)
assert delta<5e-13
print('Largest paired error ratio and its rank:',max((v,i) for i,v in enumerate(ratio(batch,oa),1)))
print('Smallest adjacent relative gap and its rank:',min((v,i) for i,v in enumerate(a['next_gap'][:-1],1)))
print('Ranks with a smaller error for OA in all eight row orders:',sum(all(o[f'{i}_OA'][j]<o[f'{i}_batch'][j] for i in range(8)) for j in range(200)))
permuted=[median(ratio(o[f'{i}_batch'],o[f'{i}_OA'])) for i in range(8)]
print('Range of median batch/OA ratios across row orders:',min(permuted),max(permuted))
print('Selected ranks in units of 1e-9, in order 20, 126, 127, 128, 129, 130, 131, 200:')
for k in names:
    print(k,*(f'{a[k][j-1]*1e9:.3g}' for j in [20,126,127,128,129,130,131,200]))
print('Spatial principal angles, sine of maximum for leading 128 and 129 modes:')
for r in rows('angles.csv'):
    if r['method'] in names and int(r['first'])==1 and int(r['last']) in (128,129):
        print(r['method'],r['last'],r['sin_max_U'])
for q in split:
    if q['r']=='109' and q['method']=='batch':
        print('Batch retained subspace norm / total at 109:',q['kept_ratio'])
    if q['r']=='200':
        print(q['method'],'retained and external subspace norms at 200:',q['kept'],q['external'])
print('Magnitude of the coordinate term exceeds that of the spectral term:')
mix={}
for m in ('HH','OA','H','CGS2'):
    rs=[q for q in rows('control/adjacent.csv') if q['key']==m]
    assert [int(q['i']) for q in rs]==list(range(1,200)) and all(int(q['j'])==int(q['i'])+1 for q in rs)
    print(m,sum(abs(float(q['from_R']))>abs(float(q['from_spectral'])) for q in rs))
    mix[m]=[abs(float(q['projection'])) for q in rs]
print('Adjacent temporal projections smaller for OA than for HH:',count(mix['OA'],mix['HH']))

def report_supplementary_controls():
 print("The following additional controls use the distributed jacobi, control and dual tables.")
 import csv,statistics
 from pathlib import Path
 root=Path(__file__).resolve().parent
 with (root/'jacobi/data/jacobi.csv').open() as f: rr=list(csv.DictReader(f))
 a,h,b,j=([float(r[k]) for r in rr] for k in ('OA','H','DGESDD','DGEJSV'))
 assert len(rr)==200 and sum(x<y for x,y in zip(a,j))==27
 print('Jacobi median, largest, rank of largest, rank 128', statistics.median(j),max(j),1+j.index(max(j)),j[127])
 with (root/'control/controls.csv').open() as f: print('CGS2 temporal Gram defect',next(r['W_gram'] for r in csv.DictReader(f) if r['name']=='CGS2_DGESDD'))
 print('OA below Jacobi',sum(x<y for x,y in zip(a,j)))
 print('Jacobi below H',sum(x<y for x,y in zip(j,h)))
 print('Ranks 1 through 20, OA below DGESDD, Jacobi below OA, maximum of original three',sum(x<y for x,y in zip(a[:20],b[:20])),sum(x<y for x,y in zip(j[:20],a[:20])),max(a[:20]+b[:20]+h[:20]))
 with (root/'dual/direct_dual.csv').open() as f: print('Rank 128 dual / direct',next(csv.DictReader(f))['dual_over_direct'])
report_supplementary_controls()
