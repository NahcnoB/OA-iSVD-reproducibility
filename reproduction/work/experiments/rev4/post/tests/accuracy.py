from pathlib import Path
import csv,numpy as np,json,os
os.chdir(Path(__file__).resolve().parent.parent)
v=Path("verification")
a=list(csv.DictReader((v/'check.csv').open()))
keys='HRNO';fields=['x','u','v','s','top']
d={}; out=[]
for c in ['PV','P','V']:
 rows={k:np.array([[float(z[f])for f in fields]for z in a if z['case']in c and z['emit']=='1' and z['q']=='4' and z['key']==k]) for k in keys}
 for k,t in rows.items():
  assert t.shape==(48*len(c),5)
  d[c+k]=dict(maxima=dict(zip(fields,t.max(0))),medians=dict(zip(fields,np.median(t,axis=0))))
  print(c,k,len(t),*(f'{j:.4g}'for j in t.max(0)))
  out.append([c,k,len(t),*t.max(0),*np.median(t,axis=0)])
 for p in ['ON','OR','OH','NH','NR']:
  x,y=map(rows.get,p)
  r=x/y
  assert np.isfinite(r).all()
  d[c+p]=dict(med_ratio=dict(zip(fields,np.median(r,axis=0))),lower=dict(zip(fields,(x<y).sum(0).tolist())),same=dict(zip(fields,(x==y).sum(0).tolist())))
  print(c,p,'median x,v',*(f'{j:.4g}'for j in np.median(r,axis=0)[[0,2]]),'lower counts',*d[c+p]['lower'].values())
(v/'errors.json').write_text(json.dumps(d,indent=2))
with open(v/'errors.csv','w')as f:
 w=csv.writer(f);w.writerow(['input','method','count']+['max_'+s for s in fields]+['median_'+s for s in fields]);w.writerows(out)
