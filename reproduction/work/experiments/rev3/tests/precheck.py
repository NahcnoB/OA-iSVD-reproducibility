from pathlib import Path
import csv, json, numpy as np,itertools,random
v=Path('verification')
rows=list(csv.DictReader((v/'check.csv').open()))
assert len(rows)==2*4*192*2,len(rows)
keys=['x','u','v','s','top'];lim=[1e-12,1e-11,1e-11,1e-10,1e-11]
eligible=True;peaks={}
lines=[]
for c,q in itertools.product('PV',[4,12]):
 ref=None
 for k in 'HRNZ':
  t=[z for z in rows if z['case']==c and z['key']==k and int(z['q'])==q]
  assert [int(x['n']) for x in t]==list(range(321,513))
  e=[z for z in t if z['emit']=='1']
  assert [int(x['n']) for x in e]==list(range(320+q,513,q))
  a=np.array([[float(z[l]) for l in keys] for z in e]);ok=np.isfinite(a).all() and np.all(a<=lim)
  peaks[c+str(q)+k]=dict(zip(keys,a.max(0)))|dict(passed=bool(ok),paths=''.join(x[0]for x in itertools.groupby(z['path']for z in t)),hmax=max(float(z['h'])for z in t),N=len(e))
  print(c,q,k,peaks[c+str(q)+k]['paths'],ok,*(f'{x:.3g}' for x in a.max(0)))
  if k!='Z':
   eligible=eligible and ok
   lines+=[f"{c} {q} {k} {z['n']} {z['probe']}" for z in e]
  if k=='R':ref=a[:,2]
  if k in 'NZ':peaks[c+str(q)+k]['v_ratio']=list(np.quantile(a[:,2]/ref,[0,.5,1]))
(v/'accuracy.json').write_text(json.dumps(peaks,indent=2))
assert eligible
(v/'expected.txt').write_text('\n'.join(lines)+'\n')
rng=random.Random(261227);orders={};s=[]
for c,q in itertools.product('PV',[4,12]):
 perms=list(itertools.permutations('HRN'))*3+list(map(tuple,['HRN','NRH']))
 rng.shuffle(perms);orders[c,q]=perms
for r in range(1,21):
 blocks=list(orders);rng.shuffle(blocks)
 for c,q in blocks:
  s.extend(f"{r} {c} {q} {k} {pos}" for pos,k in enumerate(orders[c,q][r-1],1))
Path('tests/order.txt').write_text('\n'.join(s)+'\n')
