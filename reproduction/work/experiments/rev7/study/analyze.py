from pathlib import Path
import numpy as np, json, csv, hashlib, collections, sys
def read(name):return list(csv.DictReader(open(name+'.csv')))
assert hashlib.sha256(Path("protocol.md").read_bytes()).hexdigest()==Path("lock.txt").read_text().splitlines()[1].split()[0]
assert hashlib.sha256(Path("plan.txt").read_bytes()).hexdigest()==Path("input.sha").read_text().splitlines()[2].split()[0]
audit,ref,ts=map(read,['audit','ref','attempts'])
plan=[s.split() for s in Path("plan.txt").read_text().splitlines()]
cnt=list(csv.reader(open("counters.csv")))
assert len(cnt)==len(ts) and len(plan)==40 and len(audit)==2880 and len(ref)==288
meth='OTNHR'
assert all(int(r['n'])==i and float(r['min'])>0 for i,r in enumerate(ref,33))
R={'attempts':len(cnt),'discard':len(cnt)-200,'gap6':min(float(r['gap6']) for r in ref),'max_condition':max(float(r['max'])/float(r['min']) for r in ref)}
for row,c in zip(ts,cnt):
 c=list(map(int,c))
 assert c[1]==33 and min(c[2],c[6],c[8])>0 and all(u>=p>=0 for u,p in zip(c[2::2],c[3::2]))
 assert int(row['accept'])==int(c[2::2]==c[3::2]) and int(row['match'])==1
 assert float(row['wall'])>0 and float(row['cpu'])>0
idx=0
for b,(s,v) in enumerate(plan,1):
 assert sorted(v)==sorted(meth)
 for slot,m in enumerate(v,1):
  for att in range(1,101):
   r=ts[idx];idx+=1
   assert [r[k] for k in ['block','case','slot','method','attempt']]==[str(b),s,str(slot),m,str(att)]
   if r['accept']=='1':break
  else:raise AssertionError('incomplete')
assert idx==len(ts)
limits=dict(x=1e-12,u=1e-11,v=1e-11,s=1e-10,top=1e-11)
for s,Q in [('A',[4,2,1,3]),('B',[4,2,6,3])]:
 x=R[s]={}
 blocks=[i for i,(k,v) in enumerate(plan,1) if k==s]
 assert len(blocks)==20
 for m in meth:
  assert sorted([plan[b-1][1].index(m)for b in blocks])==sorted(list(range(5))*4)
  a=[r for r in audit if r['case']==s and r['method']==m]
  assert len(a)==288
  for j,r in enumerate(a,1):
   q=Q[(j-1)//72]
   assert int(r['n'])==j+32 and int(r['q'])==q and int(r['emit'])==int(j%q==0)
   assert r['batch99']==ref[j-1]['r99']
   if j%q==0:assert int(r['probe']) and all(np.isfinite(float(r[k])) for k in limits)
  z=[r for r in a if int(r['emit'])]
  err={k:max(float(r[k]) for r in z) for k in limits}
  fail=sum(any(float(r[k])>v for k,v in limits.items()) for r in z)
  stale=0;held=None;maximum=0
  for r in a:
   if r['emit']=='1':held=int(r['batch99'])
   elif held is not None:
    dif=int(r['batch99'])-held;stale+=int(dif!=0);maximum=max(maximum,abs(dif))
  x[m]=dict(maxima=err,fail=fail,requests=len(z),repairs=sum(int(r['repair']) for r in a),rank99errors=sum(r['r99']!=r['batch99'] for r in a),routes=dict(collections.Counter(r['route'] for r in a)),stale_after_first=stale,max_stale=maximum,attempts=sum(r["case"]==s and r["method"]==m for r in ts))
 assert not x['O']['fail']
 valid=[m for m in 'HR' if not x[m]['fail']]
 assert valid
 for key,f in [('accepted','accept'),('first','attempt')]:
  data={m:np.array([float(r['wall']) for r in ts if r['method']==m and r['case']==s and r[f]=='1']) for m in meth}
  assert all(len(v)==20 for v in data.values())
  rng=np.random.default_rng(271226+ord(s))
  ix=rng.integers(0,20,size=(20000,20))
  means={m:v.mean() for m,v in data.items()}
  boot={m:v[ix].mean(axis=1) for m,v in data.items()}
  win=min(valid,key=lambda m:means[m])
  out=x[key]={'best':win,'means':means,'sd':{m:v.std(ddof=1) for m,v in data.items()}}
  for m in ['best','T','N','H','R']:
   if m!='best' and x[m]['fail']:continue
   v=win if m=='best' else m
   d=np.minimum.reduce([boot[k]for k in valid]) if m=='best' else boot[m]
   p=100*(1-means['O']/means[v])
   lo,hi=np.percentile(100*(1-boot['O']/d),[2.5,97.5])
   out['vs'+m]=[p,lo,hi,int((data['O']<data[v]).sum())]
p=Path("summary.json")
if '--verify' in sys.argv:
 def compare(a,b):
  if isinstance(b,dict):
   assert set(a)==set(b)
   for k in a:compare(a[k],b[k])
  elif isinstance(b,list):
   assert len(a)==len(b)
   for i in range(len(a)):compare(a[i],b[i])
  elif isinstance(b,float):assert np.isclose(a,b,rtol=1e-10,atol=1e-20)
  else:assert a==b
 compare(R,json.loads(p.read_text()))
else:p.write_text(json.dumps(R,indent=2,allow_nan=False)+'\n')
print('Transfer verified:',len(ts),'attempts, 200 accepted, 2880 audit steps')
for k in 'AB':
 for j in ['accepted','first']:
  t=R[k][j];print(k,j,t['best'],*(np.round(t['vs'+m],3).tolist() for m in ['best','T','N']))
