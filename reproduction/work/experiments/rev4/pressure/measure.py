"""Sensitivity (no timings). Run via run.sh after building entry.cpp."""
import os,ctypes,csv,hashlib,sys
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
assert {os.environ[x] for x in ('OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS')}=={'1'}
mon=ctypes.CDLL(str(Path('tmp/monitor.dylib').resolve()))
mon.begin_check.restype=None
mon.begin_check()
import numpy as np
from numpy.linalg import norm
from scipy.io import loadmat
from scipy.linalg import solve,svdvals,qr
def rd(name):
 with open(name) as f:return list(csv.DictReader(f))
def write_csv(name,rows):
 with open(name,'w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def op(X):return svdvals(X,check_finite=False)[0]
def center(T):return T-T.mean(axis=0)
def close(a,b,rtol=2e-12):
 assert abs(a-b)<=rtol*abs(b),(a,b)
def norm_product(A,B):
 # Compute ||A B^T||_2 using economy QR, without a full 2850 by 5700 matrix.
 def R(A):return qr(A,mode='r',check_finite=False)[0][:A.shape[1]]
 return op(R(A)@R(B).T)
def mapgap(diff,F,U,U0):
 # F U' - F0 U0' = (F-F0) U0' + F (U-U0)'.
 du=U-U0
 z=max(norm(du)/norm(U0),1e-15)
 return norm_product(np.column_stack([diff,F*z]),np.column_stack([U0,du/z]))
src=Path(os.environ['WAKE'])
assert hashlib.sha256(src.read_bytes()).hexdigest()=='99d9e1f9da7d2dff113ff2723373237b455e2de6c6747ac681846fe86fbba3d0'
mat=loadmat(src);mask=mat['X_star'][:,0]<=5
X=mat['U_star'][mask].transpose(1,0,2).reshape(5700,200).copy(order='F')
assert X.T.tobytes()==Path('../../cross/inputs/C.bin').read_bytes()
P=mat['p_star'][mask].copy(order='F')
assert P.shape==(2850,200)
P-=P.mean(axis=0)
states={(int(r['n']),r['method']):r for r in rd('states.csv')}
orig={int(r['n']):r for r in rd('../../rev2/analysis/switch.csv') if r['case']=='Ctrial'}
assert len(states)==28 and len(orig)==7
ref={n:[] for n in orig}
hp=Path('../../../reference/sigma.csv')
if not hp.is_file():hp=Path('../../cross/reference/sigma.csv')
assert hashlib.sha256(hp.read_bytes()).hexdigest()=='7b0c32e66b61e90f7abcef558aae0d0bbbc024f8d38c126081059c9ebc388fd9'
for r in rd(hp):
 if int(r['n']) in ref:ref[int(r['n'])].append(float(r['sigma']))
def read(n,m):
 a=np.fromfile(f'tmp/{n}{m}.bin','<f8')
 if n==200 and m in 'HB':
  expected={'H':'c763177a0cb0634bad6f84c9534b10f2bfbb45bddae63e3f6a4b924d307edb5a',
            'B':'c76ad8f9bdd272e0b77db20c2892f0ca26211474bef184c62f0015854eed2553'}
  if os.getenv('STRICT_REFERENCE','1')=='1':
   assert hashlib.sha256(a[:n+5700*n+n*n].tobytes()).hexdigest()==expected[m]
 s=a[:n];U=a[n:n+5700*n].reshape(n,-1).T
 W,S,GS,GW,E,D,A,C,Z=a[n+5700*n:].reshape(-1,n,n).transpose(0,2,1)
 r=states[n,m]
 for val,k in [(norm(E),'round'),(norm(GS),'dS'),(norm(GW),'dW'),(norm(A),'j'),(max(abs(s/ref[n]-1)),'s')]:
  close(val,float(r[k]))
 if m=='R':
  for k,j in [('dS','d'),('round','e'),('pi','p0'),('j','j')]:close(float(r[k]),float(orig[n][j]))
 if m!='B':
  assert all(float(r[k])<=limit for k,limit in [('x',1e-12),('u',1e-11),('v',1e-11),('s',1e-10),('top',1e-11)])
 return s,U,W,S,GS,GW,E,D,A,C,Z
def gain(W,G,s,p,pp):
 # Full nominal minus dual normalized pressure response via the stable identity.
 T=solve(W.T,G,check_finite=False)/s
 D=p@T
 assert norm((W.T@T)*s-G)<2e-14*norm(G)
 assert norm(D-((p@W)@G/s-(D*s)@G/s))<1e-12*norm(D)
 chi=s[0]*op(center(T));a=s[0]*op(D)/pp
 assert 0<=a<=chi*(1+1e-12)
 return chi,a,D
def run(n):
 p=P[:,:n].copy(order='F');p-=p.mean(axis=1,keepdims=True);pp=op(p)
 assert norm(p.mean(axis=1))<1.e-14*pp
 s0,U0,W0,*_=read(n,'B')
 F0=(p@W0)/s0
 batch=norm_product(F0,U0)
 sH,UH,V,_,_,GV,*_=read(n,'H')
 rows=[]
 for m in "HRN":
  s,U,W,S,GS,GW,E,D,A,C,Z=read(n,m)
  assert np.array_equal(s,sH)
  if m=='R':assert np.array_equal(U,UH)
  r=states[n,m]
  chiS,aS,_=gain(S,GS,s,p,pp)
  chiW,aW,shift=gain(W,GW,s,p,pp)
  # Independent check of returned Gram, using library products only as a coarse check
  # because GW is accumulated separately with two-component arithmetic.
  assert np.max(abs(W.T@W-np.eye(n)-GW))<3e-15
  pred=GV
  if m!='H':
   L=(s[:,None]*D)/s
   pred=GV+L+L.T
   close(norm(pred),float(r['pi']))
  estimate=s[0]*op(center((V@pred)/s))
  pressure_est=s[0]*op((p@(V@pred))/s)/pp
  sign=np.sign((U0*U).sum(axis=0))
  assert min(abs((U0*U).sum(axis=0)))>0.999
  U=U*sign; W=W*sign;shift*=sign
  F=(p@W)/s
  dF=(p@(W-W0))/s+F0*((s0-s)/s)
  gap=mapgap(dF,F,U,U0)/batch
  dgap=mapgap(dF-shift,F-shift,U,U0)/batch
  # Naive map gap computed separately to reveal cancellation in F-F0.
  raw=mapgap(F-F0,F,U,U0)/batch
  # Stable pressure reconstruction residual p(WW^T-I)=p W^(-T) G W^T.
  rec=norm((shift*s)@W.T)/norm(p)
  rows.append(dict(n=n,method=m,kappa=s[0]/s[-1],h=np.finfo(float).eps*np.sqrt(n)*s[0]/s[-1],
    dS=float(r['dS']),dW=float(r['dW']),rounding=norm(E),formation=norm(A),pi=float(r['pi']),
    chiS=chiS,chiW=chiW,chiEstimate=estimate,actualS=aS,actualW=aW,actualEstimate=pressure_est,
    fraction=aW/chiW,relative_response=op(shift)/op(F),map_batch=gap,dual_batch=dgap,naive_batch=raw,
    map_shift=norm_product(shift,U)/batch,pressure_recon=rec))
  if os.getenv('SAVE_RESPONSE')=='1':
   np.savez(f'tmp/response{n}{m}.npz',Xi=F,deltaXi=shift,sign=sign,pressure=p)
 _,_,_,_,_,_,_,_,_,C0,_=read(n,'H')
 _,_,WR,_,_,_,_,_,_,CR,ZR=read(n,'R')
 _,_,WN,_,_,_,_,_,_,CN,ZN=read(n,'N')
 assert np.array_equal(CR,C0)
 np.savez(f'tmp/copy{n}.npz',sigma=sH,V=V,C=C0,CN=CN,ZR=ZR,ZN=ZN,WR=WR,WN=WN)
 return rows
rows=[]
for n in sorted(orig):
 for attempt in range(12):
  mon.begin_check()
  z=run(n)
  if mon.end_check():break
 else:raise RuntimeError('P-core counters failed for n='+str(n))
 rows.extend(z)
 for r in z:print(n,r['method'],*(f'{r[k]:.5g}'for k in ('dS','dW','rounding','chiS','chiW','actualS','actualW','fraction','map_batch','dual_batch','map_shift')),flush=True)
write_csv('pressure.csv',rows)
base={k:np.array([r[k] for r in rows if r['method']=='R']) for k in rows[0] if k not in ('n','method')}
summary=[]
for k in ('dS','dW','rounding','chiS','chiW','actualS','actualW','fraction','map_batch','dual_batch','map_shift','pressure_recon'):
 for m in 'RHN':
  vals=np.array([r[k] for r in rows if r['method']==m]);ratio=vals/base[k]
  summary.append(dict(metric=k,method=m,minimum=min(vals),median=np.median(vals),maximum=max(vals),wins_vs_R=int(sum(ratio<1)),min_ratio=min(ratio),median_ratio=np.median(ratio),max_ratio=max(ratio)))
  print(k,m,*(f'{v:.7g}'for v in list(summary[-1].values())[2:]))
write_csv('summary.csv',summary)
