"""Rebuild the statistics for the separate QR comparison from measured trials."""
from pathlib import Path
import numpy as np,csv,os,itertools
from collections import Counter
os.chdir(Path(__file__).resolve().parent)
def read(name):
 with open(name+'.csv')as f:return list(csv.DictReader(f))
alltimes=read('times')
trials=[r for r in read('attempts') if r['mode']=='time']
schedule=read('orders')
keys=['plain','qr','monitor']
assert len(schedule)==48 and len(alltimes)==144
assert all((t['pcore']=='1')==all(t[k]==t[k+'_P'] for k in ['user','system','instructions','cycles']) for t in trials)
assert [x['label'] for x in alltimes]==[x['label'] for x in trials if x['pcore']=='1']
rng=np.random.default_rng(2612270835)
rows=[]
for q in ('4','60'):
 reps=[int(x['i']) for x in schedule if x['q']==q]
 assert len(reps)==24 and sorted(Counter(tuple(x[y]for y in ['first','second','third']) for x in schedule if x['q']==q).values())==[4]*6
 def values(rr):
  assert len(rr)==72
  table={(int(x['rep']),x['key']):float(x['wall']) for x in rr}
  return np.array([[table[i,k]for k in keys] for i in reps])
 mt=values([r for r in alltimes if r['q']==q])
 first=values([r for r in trials if r['q']==q and r['trial']=='1'])
 which=rng.integers(0,len(mt),size=(20000,len(mt)))
 sample=mt[which].mean(1)
 print('q=',q,'means',mt.mean(0),'std',mt.std(0,ddof=1),'first',first.mean(0))
 for j,k in enumerate(keys):
  n=sum(r['q']==q and r['key']==k for r in trials)
  pc=lambda a:100*(a[...,0]/a[...,j]-1)
  ci=np.quantile(pc(sample),[.025,.975])
  z=dict(q=q,method=k,requests=480//int(q),attempts=n,retries=n-24,mean=mt[:,j].mean(),sd=mt[:,j].std(ddof=1),change=pc(mt.mean(0)),lo=ci[0],hi=ci[1],first=first[:,j].mean(),first_change=pc(first.mean(0)))
  rows.append(z)
  print(k,'attempts',n,'change',z['change'],ci,z['first_change'])
with open('report.csv','w')as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
