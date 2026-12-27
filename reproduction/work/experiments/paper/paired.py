import csv,numpy as np
from pathlib import Path
p=Path('verification')
def read(k):return list(csv.DictReader(open(p/k)))
out=[]
for s in ('ab','cross'):
 r=read(s+'_audit.csv')
 f={(x['case'],x['n']):x for x in r if x.get('key',x.get('method'))=='R'}
 for x in r:
  if x.get('key',x.get('method'))!='plain' or x.get('state',x.get('path'))!='R':continue
  y=f[x['case'],x['n']];a,b=float(x['v']),float(y['v'])
  out.append(dict(series=s,case=x['case'],n=x['n'],k_policy=x['kappa'],k_R=y['kappa'],v_policy=a,v_R=b,rel_k=abs(float(x['kappa'])/float(y['kappa'])-1),ratio=a/b))
print(len(out),min(out,key=lambda x:x['ratio']),max(out,key=lambda x:x['ratio']))
rat=np.array([x['ratio']for x in out])
print('maximum relative k difference',max(x['rel_k']for x in out),'count ratios < .5, >2',sum(rat<.5),sum(rat>2),np.median(rat))
with (p/'matched.csv').open('w')as o:
 w=csv.DictWriter(o,fieldnames=out[0]);w.writeheader();w.writerows(out)
