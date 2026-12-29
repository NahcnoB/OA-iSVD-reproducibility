"""Split response map by spatial input subspaces, preserving their signs within each projection."""
import numpy as np,csv
from scipy.linalg import eigh
u=np.load('ref_tmp.npz');U0=u['U0'];F0=u['F0']
rel={(r['key'],int(r['r'])):(float(r['numerator']),float(r['denominator'])) for r in csv.DictReader(open('audit_all.csv'))}
def norm2(A):
 if min(A.shape)==0:return 0.
 B=(A@A.T if A.shape[0]<=A.shape[1] else A.T@A)
 k=len(B)-1
 return np.sqrt(eigh(B,subset_by_index=(k,k),eigvals_only=True,check_finite=False)[0])
rows=[]
for m in ['batch','oa','H']:
 a=np.load(m+'_tmp.npz');dU=a['dU'];dF=a['dF'];F=F0+dF
 Y=np.linalg.qr(np.column_stack([dF,F]),mode='r')
 Z=np.linalg.qr(np.column_stack([U0,dU]),mode='r')
 for i in range(1,201):
  A=Y[:,:i]@Z[:i,:i].T + Y[:,200:200+i]@Z[:i,200:200+i].T
  B=Y[:,200:200+i]@Z[i:200,200:200+i].T
  C=Y[:,200:200+i]@Z[200:,200:200+i].T
  n,d=rel[m,i]
  AB=norm2(np.column_stack([A,B]))
  E=norm2(np.column_stack([A,B,C]))
  assert abs(E/n-1)<1e-12,(m,i,E,n)
  nk,nd,nc=map(norm2,(A,B,C))
  rows.append(dict(method=m,r=i,kept=nk/d,discarded=nd/d,external=nc/d,in_span=AB/d,full=n/d,kept_ratio=nk/n,discarded_ratio=nd/n,external_ratio=nc/n,in_span_ratio=AB/n,closure=E/n-1))
  if i in (34,42,109,127,128,129,200):
   print(m,i,*['%.4g'%v for v in (nk/d,nd/d,nc/d,AB/d,n/d)],'ratios',*['%.4g'%v for v in (nk/n,nd/n,nc/n,AB/n)],flush=True)
with open('spatial_split.csv','w') as f:
 a=csv.DictWriter(f,fieldnames=rows[0].keys());a.writeheader();a.writerows(rows)
for key in ('kept','discarded','external','in_span','full'):
 x=np.array([r[key] for r in rows]).reshape(3,200)
 y=x[:,41:199]
 print(key,'r42..199','median ratio batch/OA',np.median(y[0]/y[1]),'OA wins',sum(y[1]<y[0]),'H wins',sum(y[2]<y[0]))
 if key!='full':
  u=np.array([r[key+'_ratio'] for r in rows]).reshape(3,200)[:,41:199]
  print('median norm ratios',np.median(u,axis=1),'min ratios',np.min(u,axis=1))
