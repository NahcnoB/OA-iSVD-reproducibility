from pathlib import Path
from decimal import Decimal as D, getcontext
from csv import DictReader
from math import isfinite
from hashlib import sha256
getcontext().prec=64
here=Path(__file__).resolve().parent
def read(p):
    with (here/p).open() as f:
        return list(DictReader(f))
outs=read("outputs.csv")
full=read("../../verification/check.csv")
def key(r):return r["case"],r["key"],int(r["n"])
replay={key(r):r for r in outs}
assert len(replay)==len(outs)==32
used=[r for r in full if r['emit']=='1' and int(r['n'])<=332]
assert len(used)==32
for r in used:
    assert r['probe']==replay[key(r)]['probe']
print('Stored replay matched all probes at n=324,328,332 (q=4) plus n=332 (q=12), 32 comparisons covering 24 distinct outputs.')
for r in outs:
    if int(r['n'])==320:
        assert all(0<=float(r[k])<=lim for k,lim in zip(('x','u','v','s','top'),(1e-12,1e-11,1e-11,1e-10,1e-11)))
import sys
if '--records' not in sys.argv:
    for c in 'PV':
        for name,nn in [('B',320*(4260 if c=='P' else 8192)),('s',320)]+[(k,320*320) for k in ['C','CN','CZbuild','V','R','N','Z','WH','WR','WN','WZ']]:
            assert (here/'dumps'/f'{c}_{name}.bin').stat().st_size==8*nn
        assert (here/'dumps'/f'{c}_WH.bin').read_bytes()==(here/'dumps'/f'{c}_V.bin').read_bytes()
def near(x,y):
    assert abs(x/y-1)<D('2e-14'),(x,y)
rows=read("entry.csv")
assert len(rows)==6
for c in 'PV':
    dct={r['key']:{k:D(t) for k,t in r.items() if k not in ['case','key']} for r in rows if r['case']==c}
    for k,r in dct.items():
        assert all(x.is_finite() for x in r.values())
        v,j,a,mu,p,pi=r['v'],r['j'],r['alpha'],r['mu'],r['p'],r['pi']
        assert 2<=p/r['c']<=r['kappa']+1/r['kappa']
        near((2*(a*a+r['c']**2)).sqrt(),p)
        assert mu<=min(a*a,r['kappa']*r['c']**2)
        # Use squared relation for the cosine near zero.
        near(pi*pi,v*v+p*p+2*p*v*r['cos'])
        ctr=v if k=='Z' else pi
        rad=(1+v)*(2*mu+mu*mu) if k=='Z' else a*a+(2*a+a*a)*v
        near(rad,r['ideal_radius'])
        rad+=2*(1+v).sqrt()*(1+(mu if k=='Z' else a))*j+j*j
        near(rad,r['radius']);near(ctr-rad,r['lo']);near(ctr+rad,r['hi'])
        assert r['lo']<=r['d_stored']<=r['hi'] and r['closure']<D('1e-26')
        if k=='Z':assert abs(r['d_ideal_minus_v'])<=r['ideal_radius']
    b,n,z=[dct[x] for x in 'RNZ']
    assert b['lo']>max(n['hi'],z['hi'])
    print(c,'pi relative error (%)',float(abs(b['pi']/b['d_stored']-1)*100),
          'dZ vs v (%)',float((z['d_stored']/z['v']-1)*100),
          'N/R',float(n['d_stored']/b['d_stored']),'Z/R',float(z['d_stored']/b['d_stored']))
    for k,r in dct.items():
        print(c,k,*[f"{x}={float(r[x]):.8g}" for x in ('pi','v','cos','mu','j','d_ideal','d_stored','lo','hi','closure')])
    zoutputs=[r for r in full if r['case']==c and r['key']=='Z' and r['emit']=='1' and r['q']=='4']
    assert len(zoutputs)==48
    print(c,'Z maxima scheduled',*[f"{k}={max(float(r[k]) for r in zoutputs):.8g}" for k in ('x','u','v','s','top')])
print('All six stored defects lie inside their measured-radius intervals. Each corrected upper endpoint is below the corresponding R lower endpoint.')
