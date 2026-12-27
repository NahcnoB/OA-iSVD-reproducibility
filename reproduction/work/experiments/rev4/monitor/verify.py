"""Aggregate the stored prefix audit. Use --native after replay.sh to rebuild it."""
from pathlib import Path
from itertools import accumulate
import csv, hashlib, io, math, os, sys
os.chdir(Path(__file__).resolve().parent)
base=Path('../..')
patterns=dict(zip('1234',['12432314','23143421','34214132','41321243']))
cases=[d+c for d in 'PVC' for c in patterns]+['CA']
def read(p):
 with open(p,newline='') as f: return list(csv.DictReader(f))
def write(p,rows):
 with open(p,'w',newline='') as f:
  w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n'); w.writeheader();w.writerows(rows)
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def length(case):return 200 if case[0]=='C' else 512
def schedule(case,n):
 b,r=divmod(n-33,80 if case=='CA' else 36 if case[0]=='C' else 60)
 q=int('182'[b] if case=='CA' else '3' if case[0]=='C' and b==4 else patterns[case[1]][b])
 return q,int((r+1)%q==0 or n==length(case))
def requests():
 root=base/'paper/verification'
 data={(r['case'],int(r['n'])):r for r in read(root/'cross_audit.csv') if r['key']=='plain'}
 data.update({('CA',int(r['n'])):r for r in read(root/'ab_audit.csv') if r['method']=='plain' and r['case']=='CA'})
 assert len(data)==2332+94
 return data
def collect():
 import numpy as np
 def energy(s):
  assert np.isfinite(s).all() and s[-1]>0 and (np.diff(s)<=0).all()
  # Stable rank test after exact conversion of all positive binary64 values
  # to integer multiples of a shared power of two. No rounding in 10*S >= 9*T.
  ratio=[float(x).as_integer_ratio() for x in s]
  scale=max(y for _,y in ratio)
  squares=[(x*(scale//y))**2 for x,y in ratio]
  total=sum(squares)
  sums=list(accumulate(squares))
  k=next(i for i,v in enumerate(sums,1) if 10*v>=9*total)
  margin=min(10*sums[k-1]-9*total,9*total-(10*sums[k-2] if k>1 else 0))/(10*total)
  return k,margin,np.array([v/total for v in sums])
 hp=next(f for f in [base/'cross/reference/sigma.csv',base/'../reference/sigma.csv'] if f.is_file())
 assert digest(hp)=='7b0c32e66b61e90f7abcef558aae0d0bbbc024f8d38c126081059c9ebc388fd9'
 c=read(hp)
 assert [(int(r['n']),int(r['i']))for r in c]==[(n,i)for n in range(32,201)for i in range(1,n+1)]
 refs={('C',n):np.array([float(r['sigma'])for r in c if int(r['n'])==n]) for n in range(32,201)}
 for label,h in zip('PVC',['029689a4e906d2661f69d5ae9211f38c06a5ba4741d7374eaf5cf5a9ed17ac92','0022014193fec6341386266c366eb466eff4df5f2a3f20d5af43852d598b0a02','9d67c0104c3c705aea4188f1761f50dbc6406b290365011cdfe7576898c5c179']):
  assert digest(base/f'cross/inputs/{label}.bin')==h
  if label=='C':continue
  for n in range(33,513):
   f=next(x/f'{label}/{n}.bin' for x in [base/'cross/refs',Path('tmp')] if (x/f'{label}/{n}.bin').is_file())
   assert f.stat().st_size==8*(n+6*(4260 if label=='P' else 8192))
   refs[label,n]=np.fromfile(f,'<f8',count=n)
 result=[]
 for case in cases:
  label=case[0]
  steps=read(f'tmp/{case}.csv')
  allsv=np.fromfile(f'tmp/{case}.f64','<f8')
  assert len(allsv)==sum(range(32,length(case)+1))
  pos=32
  start=energy(allsv[:32])[0]
  for row in steps:
   n=int(row['n'])
   s=allsv[pos:pos+n];pos+=n
   ref=refs[label,n]
   rel=np.abs(s/ref-1.)
   k,margin,f=energy(s);kr,mr,fr=energy(ref)
   # Match the archived C driver, which divides the absolute difference.
   archive_error=float(np.max(np.abs(s-ref)/ref)) if label=='C' else float(rel.max())
   result.append(dict(**row,initial_rank=start,r90=k,batch_r90=kr,e_sigma=float(rel.max()),
     mode=int(rel.argmax()+1),archive_error=archive_error,max_fraction_difference=float(np.max(abs(f-fr))),
     batch_margin=mr,oa_margin=margin))
 write('prefixes.csv',result)
if '--native' in sys.argv:collect()
data=read('prefixes.csv')
prior=requests()
assert [(r['case'],int(r['n'])) for r in data]==[(c,n) for c in cases for n in range(33,length(c)+1)]
counters=read('counters.csv')
assert [a['case'] for a in counters if a['status']=='0']==cases
for a in counters:
 assert a['status'] in {'0','76'}
 assert (a['status']=='0')==all(a[k]==a[k+'_p'] for k in ['instructions','cycles','user','system'])
batch={}
for row in data:
 case=row['case']; n=int(row['n']); q,on=schedule(case,n)
 assert (q,on)==(int(row['q']),int(row['request']))
 assert row['path'] in ['D','H','R'] and row['repair']==row['locked']=='0'
 assert all(math.isfinite(float(row[k])) and float(row[k])>=0 for k in ['e_sigma','archive_error','max_fraction_difference','batch_margin','oa_margin'])
 assert 1<=int(row['mode'])<=n and 1<=int(row['r90'])<=n
 if n==33:last=held=int(row['initial_rank'])
 current=int(row['batch_r90'])
 assert current==batch.setdefault((case[0],n),current)
 row['change']=int(current!=last)
 row['age_error']=abs(current-held) if not on else 0
 last=current
 if on:
  held=current
  a=prior.pop((case,n))
  assert row['path']==a.get('path',a.get('state'))
  assert math.isclose(float(row['kappa']),float(a['kappa']),rel_tol=3e-15)
  assert math.isclose(float(row['archive_error']),float(a['s']),rel_tol=3e-15),(case,n,row['archive_error'],a['s'])
  if case!='CA':assert row['probe']==a['probe'] and q==int(a['q'])
 else:assert int(row['probe'])==0
assert not prior and len(batch)==1128
summary=[]
for name,group in [('II',cases[:-1]),('PV',cases[:8]),('P',cases[:4]),('V',cases[4:8]),('C',cases[8:12])]+[(k,[k])for k in cases]:
 for req,kind in [('*','all'),('1','request'),('0','between')]:
  a=[r for r in data if r['case'] in group and (req=='*' or req==r['request'])]
  val=lambda x:float(x['e_sigma'])
  worst=max(a,key=val)
  summary.append(dict(group=name,subset=kind,appends=len(a),singular_values=sum(int(x['n']) for x in a),
     e_sigma=val(worst),case=worst['case'],n=worst['n'],mode=worst['mode'],over_limit=sum(val(x)>1e-10 for x in a),
     disagreements=sum(x['r90']!=x['batch_r90'] for x in a),min_rank=min(int(x['r90']) for x in a),max_rank=max(int(x['r90']) for x in a),
     rank_changes=sum(x['change'] for x in a),between_different_from_held=sum(x['age_error']>0 for x in a),
     max_held_rank_difference=max(x['age_error'] for x in a),min_batch_margin=min(float(x['batch_margin']) for x in a),
     max_fraction_difference=max(float(x['max_fraction_difference']) for x in a)))
out=io.StringIO()
w=csv.DictWriter(out,summary[0].keys(),lineterminator='\n');w.writeheader();w.writerows(summary)
if '--native' in sys.argv:Path('summary.csv').write_text(out.getvalue())
assert Path('summary.csv').read_text()==out.getvalue()
print('Verified all 4,512 set II appends and 168 set I CA appends, with all archived requests matched.')
print('Set II requested samples matched at all 2,332 outputs. CA uses 94 state, condition and spectral error checks.')
print('\n'.join(line for line in out.getvalue().splitlines() if line.split(',')[0] in ['group','II','PV','P','V','C','CA']))
assert all(r['over_limit']==r['disagreements']==0 for r in summary)
