from pathlib import Path
import csv,numpy as np,json,os
os.chdir(Path(__file__).resolve().parent.parent)
v=Path("verification")
read=lambda p:list(csv.DictReader((v/(p+'.csv')).open()))
r=read('attempt');audit=read('check');qdata=json.loads((v/'accuracy.json').read_text())
counters=list(csv.reader((v/'time_counters.log').open()))
assert len(counters)==len(r)+12
accepted=[x for x in r if x['ok']=='1']
assert len(accepted)==240
assert [z.split() for z in Path('tests/order.txt').read_text().splitlines()]==[[x[k] for k in ['rep','case','q','key','pos']] for x in accepted]
expect={}
for c in 'PV':
 for q in ('4','12'):
  for k in 'HRNZ':
   data=[t for t in audit if (t['case'],t['q'],t['key'],t['emit'])==(c,q,k,'1')]
   assert len(data)==192//int(q)
   x=0
   for a in data:
    x=(1099511628211*x+int(a['probe']))%(2**64)
    assert all(0<=float(a[l])<=u for l,u in zip(['x','u','v','s','top'],[1e-12,1e-11,1e-11,1e-10,1e-11]))
   expect[c,q,k]=str(x)
   if q=='12':
    check={t['n']:t['probe']for t in audit if t['case']==c and t['key']==k and t['q']=='4'}
    assert all(t['probe']==check[t['n']]for t in data)
for x,pc in zip(r,counters[12:]):
 assert (x['ok']=='1')==all(pc[i]==pc[i+1]for i in [2,4,6,8])
 assert expect[x['case'],x['q'],x['key']]==x['digest']
g=np.random.default_rng(261227)
summary={}
for c in 'PV':
 for q in ('4','12'):
  u=[x for x in r if x['case']==c and x['q']==q]
  t=np.array([[float(x['wall'])for x in u if x['key']==k and x['ok']=='1']for k in 'HRN'])
  first=np.array([[float(x['wall'])for x in u if x['key']==k and x['try']=='1']for k in 'HRN'])
  assert t.shape==first.shape==(3,20)
  bs=g.integers(0,20,(20000,20))
  d={}
  for i,k in enumerate('HRN'):
   d[k]=dict(avg=t[i].mean(),sd=t[i].std(ddof=1),first=first[i].mean(),attempts=sum(x['key']==k for x in u))
  for a,b in [(1,0),(2,0),(2,1)]:
   def dif(tt):return (tt[a].mean()/tt[b].mean()-1)*100
   y=(t[a][bs].mean(1)/t[b][bs].mean(1)-1)*100
   d['HRN'[a]+'HRN'[b]]=dict(change=dif(t),ci=list(np.percentile(y,[2.5,97.5])),first=dif(first))
  summary[c+q]=d
  fmt=lambda k:'%.2f [%.2f,%.2f]'%(d[k]['change'],*d[k]['ci'])
  print(c,q,' '.join('%.5f'%z for z in t.mean(1)),' '.join(fmt(k)for k in ('RH','NH','NR')),'first',' '.join('%.2f'%d[k]['first']for k in ('RH','NH','NR')))
print('rejections',len(r)-len(accepted),'of',len(r))
(v/'times.json').write_text(json.dumps(summary,indent=2))
with open(v/'table.csv','w')as f:
 w=csv.writer(f);w.writerow('case q H R N contrast change lo hi first_change'.split())
 for id,d in summary.items():
  for k in ['RH','NH','NR']:w.writerow([id[0],id[1:]]+[d[m]['avg'] for m in 'HRN']+[k,d[k]['change'],*d[k]['ci'],d[k]['first']])
