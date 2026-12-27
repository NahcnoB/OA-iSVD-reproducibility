import csv,numpy as np,json
from pathlib import Path
def read(f):return list(csv.DictReader(open(f)))
a={(z['case'],z['n'],z['key']):z for z in read('verification/check.csv') if z['q']=='4' and z['emit']=='1'}
r=read('precision/gram.csv')
assert len(r)==len(a)==384
for u in r:
 t=a[u['case'],u['n'],u['key']]
 assert t['probe']==u['probe'] and t['v']==u['binary64']
v=lambda k,f='compensated': np.array([float(z[f])for z in r if z['key']==k])
d={}
for k in 'HRNO':
 z=v(k);g=v(k,'binary64')
 d[k]=dict(comp_peak=z.max(),comp_median=np.median(z),raw_peak=g.max(),raw_median=np.median(g),median_ratio=np.median(z/g),max_rel=np.max(abs(z/g-1)))
 print(k,*(f'{m:.6g}' for m in d[k].values()))
for p in ['ON','OH','OR','NR','NH']:
 x,y=map(v,p)
 d[p]=dict(median_ratio=np.median(x/y),lower=int(sum(x<y)))
 print(p,d[p]['median_ratio'],d[p]['lower'])
Path('precision/results.json').write_text(json.dumps(d,indent=2))
