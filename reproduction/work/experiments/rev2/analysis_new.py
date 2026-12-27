from pathlib import Path
import csv,numpy as np,json,statistics as st
D=Path(__file__).resolve().parent
base=D/'analysis'
read=lambda p:list(csv.DictReader(open(p)))
cut=['2','4','99'];cases=['P1','V1'];r=read(base/'times.csv')
if len(r)!=120:print('timing pending',len(r));exit(0)
ct=[x for x in csv.reader(open(base/'counters.csv')) if x[2]=='0']
assert sum(x[3]=='0' for x in ct)==120
for x in ct:assert (x[3]=='0')==all(x[i]==x[i+1] for i in range(6,14,2))
gt=read(D/'../paper/verification/cross_audit.csv')
original={(x['case'],x['n']):x for x in gt if x['key']=='plain'}
g=np.random.default_rng(261226)
bs=g.integers(20,size=(20000,20))
res={}
def bounds(t,u):
 ratio=lambda A,B:100*(A/B-1)
 avg=ratio(t.mean(),u.mean())
 w=ratio(t[bs].mean(1),u[bs].mean(1))
 return [float(v) for v in (avg,*np.percentile(w,[2.5,97.5]))]
limits=np.array([1e-12,1e-11,1e-11,1e-10,1e-11])
def accuracy(t):
 e=np.array([[float(x[k]) for k in ['x','u','v','s','top']]for x in t])
 assert np.isfinite(e).all() and (e<=limits).all()
 return list(e.max(0))
for c in cases:
 data=lambda k:np.array([float(x['wall']) for x in r if x['cut']==k and x['case']==c])
 for k in cut:
  t=data(k);assert len(t)==20 
  u=data('4'); a=[x for x in ct if x[0]==c and x[1]==k]
  cnt=sum(x[3]=='76' for x in a)
  L=[float(x) for x in (t.mean(),st.stdev(t),*bounds(t,u),cnt)]
  z={'time_sd_change_ci_discard':L}
  q=base/('audit'+c+k+'.csv')
  if q.exists() and len(read(q))==480:
   b=[x for x in read(q) if x['emit']=='1']
   assert len(b)==250 and all((c,x['n']) in original for x in b)
   if k=='4':assert all(original[c,x['n']]['probe']==x['probe'] for x in b)
   z.update(max_errors=accuracy(b))
  res[c+k]=z
  print(c,k, '%.5f +/- %.4f, change %.3f [%.3f,%.3f] rejected %d'%tuple(L),len(z))
print('retry',len(ct)-120,'of',len(ct))
if (base/'polar.csv').exists() and len(read(base/'polar.csv'))==240:
 q=read(base/'polar.csv')
 b=[x for x in q if x['kind']=='base'];y=[x for x in q if x['kind']=='refined']
 assert all(original[x['case'],x['n']]['probe']==x['probe'] for x in b)
 assert len(y)==len(b)==120
 for i,j in zip(b,y):assert (i['case'],i['n'])==(j['case'],j['n'])
 print('max_B',accuracy(b),'max_R',accuracy(y))
 a=lambda t,k:np.array([float(x[k]) for x in t])
 ratio=a(y,'v')/a(b,'v'); correct=a(b,'post')/a(b,'pre')
 for t in (ratio,ratio[::15],ratio[14::15],correct):
  print('N, wins, min, median, max',len(t),sum(t<1),t.min(),np.median(t),t.max())
 print('P3-96',b[30]['v'],y[30]['v'])
 for i in range(0,120,15):print(b[i]['case'],ratio[i],ratio[i+14])
 res['polar']={'base':accuracy(b),'refined':accuracy(y),'n':120,'wins':int(sum(ratio<1)),'median':float(np.median(ratio))}
(base/'new.json').write_text(json.dumps(res,indent=2))
