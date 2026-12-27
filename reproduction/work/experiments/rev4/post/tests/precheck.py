from pathlib import Path
import csv,json,numpy as np,random,itertools
v=Path('verification')
def read(p):return list(csv.DictReader(Path(p).open()))
rows=read(v/'check.csv')
ref=read('../../rev3/verification/check.csv')
assert len(rows)==2*4*192*2
fields=['x','u','v','s','top']
lim=np.array([1e-12,1e-11,1e-11,1e-10,1e-11])
ix=lambda r:tuple(r[i] for i in ['case','key','q','n'])
archive={ix(r):r for r in ref}
a={ix(r):r for r in rows}
peaks={};lines=[];matched=0
for c,q,k in itertools.product('PV',['4','12'],'HRNO'):
 t=[a[c,k,q,str(n)] for n in range(321,513)]
 assert all(z['path']==('H' if k=='H' else 'R') for z in t)
 e=[z for z in t if z['emit']=='1'];assert [int(z['n']) for z in e]==list(range(320+int(q),513,int(q)))
 for z in e:
  assert all(z[key]==a[c,k,'4',z['n']][key] for key in ['probe']+fields)
  if k!='O':
   assert all(z[key]==archive[ix(z)][key] for key in ['probe']+fields)
   matched+=1
  else:assert all(z[key]==a[c,'R',q,z['n']][key] for key in ['u','s','top'])
 values=np.array([[float(z[key])for key in fields]for z in e])
 assert (values>=0).all() and (values<=lim).all()
 peaks[c+q+k]=dict(zip(fields,values.max(0)))
 print(c,q,k,*(f'{v:.4g}'for v in values.max(0)))
 lines.extend(f"{c} {q} {k} {z['n']} {z['probe']}" for z in e)
print('Matched R3 H/R/N all probes and five metrics',matched)
assert matched==384
(v/'accuracy.json').write_text(json.dumps(peaks,indent=2))
(v/'expected.txt').write_text('\n'.join(lines)+'\n')
rng=random.Random(2612274);orders={};s=[]
for c,q in itertools.product('PV',[4,12]):
 perms=[]
 for j in range(5):
  letters=list('HRNO');rng.shuffle(letters)
  base=[0,1,3,2]
  perms.extend([[letters[(v+d)%4] for v in base]for d in range(4)])
 rng.shuffle(perms);orders[c,q]=perms
 for i in range(4):assert all([p[i] for p in perms].count(k)==5 for k in 'HRNO')
for r in range(1,21):
 blocks=list(orders);rng.shuffle(blocks)
 for c,q in blocks:
  s.extend(f"{r} {c} {q} {k} {pos}" for pos,k in enumerate(orders[c,q][r-1],1))
Path('tests/order.txt').write_text('\n'.join(s)+'\n')
