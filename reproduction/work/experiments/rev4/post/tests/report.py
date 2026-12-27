from pathlib import Path
import csv,numpy as np,json,os
os.chdir(Path(__file__).resolve().parent.parent)
v=Path("verification")
read=lambda p:list(csv.DictReader((v/(p+'.csv')).open()))
r=read('attempt');audit=read('check');qdata=json.loads((v/'accuracy.json').read_text())
counters=list(csv.reader((v/'time_counters.log').open()))
assert len(counters)==len(r)+16
accepted=[x for x in r if x['ok']=='1']
assert len(accepted)==320
assert [z.split() for z in Path('tests/order.txt').read_text().splitlines()]==[[x[k] for k in ['rep','case','q','key','pos']] for x in accepted]
expect={}
keys='HRNO';columns=['x','u','v','s','top']
for c in 'PV':
 for q in ('4','12'):
  for k in keys:
   data=[t for t in audit if (t['case'],t['q'],t['key'],t['emit'])==(c,q,k,'1')]
   assert len(data)==192//int(q)
   x=0
   for a in data:
    x=(1099511628211*x+int(a['probe']))%(2**64)
    assert all(0<=float(a[l])<=u for l,u in zip(columns,[1e-12,1e-11,1e-11,1e-10,1e-11]))
   expect[c,q,k]=str(x)
   if q=='12':
    check={t['n']:t['probe']for t in audit if t['case']==c and t['key']==k and t['q']=='4'}
    assert all(t['probe']==check[t['n']]for t in data)
for x,pc in zip(r,counters[16:]):
 assert (x['ok']=='1')==all(pc[i]==pc[i+1]for i in [2,4,6,8])
 assert expect[x['case'],x['q'],x['key']]==x['digest']
g=np.random.default_rng(2612274)
summary={};contrasts=['RH','NH','NR','OH','OR','NO']
for c in 'PV':
 for q in ('4','12'):
  u=[x for x in r if x['case']==c and x['q']==q]
  t=np.array([[float(x['wall'])for x in u if x['key']==k and x['ok']=='1']for k in keys])
  first=np.array([[float(x['wall'])for x in u if x['key']==k and x['try']=='1']for k in keys])
  assert t.shape==first.shape==(4,20)
  bs=g.integers(0,20,(20000,20))
  d={}
  for i,k in enumerate(keys):
   d[k]=dict(avg=t[i].mean(),sd=t[i].std(ddof=1),first=first[i].mean(),attempts=sum(x['key']==k for x in u),median=np.median(t[i]),minimum=t[i].min(),maximum=t[i].max())
   assert all(sum(z['key']==k and int(z['pos'])==p and z['ok']=='1'for z in u)==5 for p in range(1,5))
  for pair in contrasts:
   a,b=map(keys.index,pair)
   def dif(tt):return (tt[a].mean()/tt[b].mean()-1)*100
   y=(t[a][bs].mean(1)/t[b][bs].mean(1)-1)*100
   d[pair]=dict(change=dif(t),ci=list(np.percentile(y,[2.5,97.5])),first=dif(first),
                median=float(np.median(100*(t[a]/t[b]-1))),faster=int(np.count_nonzero(t[a]<t[b])))
  summary[c+q]=d
  fmt=lambda k:'%s %.2f [%.2f,%.2f]'%(k,d[k]['change'],*d[k]['ci'])
  print(c,q,' '.join('%.5f'%z for z in t.mean(1)),' '.join(fmt(k)for k in contrasts),'first',' '.join('%.2f'%d[k]['first']for k in contrasts))
print('rejections',len(r)-len(accepted),'of',len(r))
(v/'times.json').write_text(json.dumps(summary,indent=2))
with open(v/'table.csv','w')as f:
 w=csv.writer(f);w.writerow('case q H R N O contrast change lo hi first_change median_change faster'.split())
 for id,d in summary.items():
  for k in contrasts:w.writerow([id[0],id[1:]]+[d[m]['avg'] for m in keys]+[k,d[k]['change'],*d[k]['ci'],d[k]['first'],d[k]['median'],d[k]['faster']])
