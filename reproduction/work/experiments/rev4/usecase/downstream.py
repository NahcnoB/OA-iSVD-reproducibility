"""Column-group response audit. Inputs: R3 archived CFD velocity SVD factors and original pressure.
Run from work/experiments/rev4/usecase using . ../../env.sh; python downstream.py
"""
import os, hashlib, csv
from pathlib import Path
import numpy as np
from scipy.io import loadmat
from numpy.linalg import norm
os.chdir(Path(__file__).resolve().parent)
src=Path(os.environ['WAKE'])
assert hashlib.sha256(src.read_bytes()).hexdigest()=='99d9e1f9da7d2dff113ff2723373237b455e2de6c6747ac681846fe86fbba3d0'
mat=loadmat(src)
ix=mat['X_star'][:,0]<=5
X=mat['U_star'][ix,:,:].transpose(1,0,2).reshape(5700,200).copy(order='F')
P=mat['p_star'][ix,:].copy(order='F')
P-=P.mean(axis=0); P-=P.mean(axis=1,keepdims=True)
N,n=X.shape
assert P.shape==(2850,n)
def load(path):
 z=np.fromfile(Path('../../diagnostics/cfd')/(path+'.bin'),'<f8')
 return z[:n],z[n:n+n*N].reshape(N,n,order='F'),z[n+n*N:].reshape(n,n,order='F')
def gram(W):
 # Dot products of the actual binary64 factors, compensated by TwoProduct / TwoSum.
 split=134217729.0
 a=split*W
 hi=a-(a-W)
 lo=W-hi
 u=-np.eye(n)
 v=np.zeros_like(u)
 for w,h,l in zip(W,hi,lo):
  prod=np.outer(w,w)
  err=((np.outer(h,h)-prod)+np.outer(h,l)+np.outer(l,h))+np.outer(l,l)
  s=u+prod
  z=s-u
  v+=err+((u-(s-z))+(prod-z))
  u=s
 G=u+v
 assert np.max(abs(G-G.T))<1e-27
 return G
s0,U0,W0=load('batch')
assert norm((U0*s0)@W0.T-X)/norm(X)<2e-14
assert np.array_equal(load('forced')[0],load('explicit')[0])
assert np.array_equal(load('forced')[1],load('explicit')[1])
Y0=P@W0; F0=Y0/s0; np0=norm(P)
groups={'all':slice(0,n),'head6':slice(0,6),'rest':slice(6,n),'half':slice(100,n)}
out=[]
for m in ['forced','explicit','oa','batch']:
 s,U,W=load(m)
 sign=np.sign((U*U0).sum(axis=0)); W*=sign; U*=sign
 assert np.min(np.abs(np.sum(U*U0,axis=0)))>0.999
 G=gram(W); d=norm(G,2)
 assert d<1.e-8
 Y=P@W; F=Y/s; exact=P@np.linalg.solve(W.T,np.eye(n))/s
 # D = F - F*, evaluated without subtracting nearly equal pressure fields
 D=P@np.linalg.solve(W.T,G)/s
 A=Y@G/s
 B=-P@np.linalg.solve(W.T,G@G)/s
 e=norm(D-A-B)/norm(D)
 assert e<1e-12,(m,e)
 pp=norm(P,2)
 for name,j in groups.items():
  scale=norm(F[:,j]); ref=norm(F0[:,j])
  DF=norm(D[:,j])
  est=norm(A[:,j])/scale
  residual=pp/np.sqrt(1-d)*norm((G@G)[:,j]/s[j])/scale
  assert norm(B[:,j])/scale<=residual
  # Physically reconstructed response errors relative to the full pressure record
  reference=Y0[:,j]@W0[:,j].T
  rec=Y[:,j]@W[:,j].T
  dualrec=(exact[:,j]*s[j])@W[:,j].T
  diff=F[:,j]-F0[:,j]
  q=norm(diff); ratio=q/ref
  exact_ratio=norm(exact[:,j]-F0[:,j])/ref
  r=dict(method=m,block=name,d=d,pressure_fraction=(norm(Y0[:,j])/np0)**2,indicator=est,dual_norm=DF/scale,bound=residual,term2=norm(B[:,j])/scale,observed=ratio,after_dual=exact_ratio,unexplained=(norm(diff-D[:,j])/q if q else None),field=norm(rec-reference)/np0,field_dual=norm(dualrec-reference)/np0,weighted=(norm(D[:,j]*s[j])/np0),v_rms=norm(X@W[:,j]/s[j]-U[:,j])/np.sqrt(U[:,j].shape[1]),vel_gram=norm(U@(s[:,None]*G[:,j]/s[j]))/np.sqrt(U[:,j].shape[1]),vel_fraction=(norm(s0[j])/norm(s0))**2,dual_subtract_gap=norm(F[:,j]-exact[:,j]-D[:,j])/scale,observed_noalign=norm((F[:,j]-F0[:,j])@U0[:,j].T + F[:,j]@(U[:,j]-U0[:,j]).T)/ref)
  assert abs(DF/scale-est)<=residual+2e-13*est
  out.append(r)
  print(m,name,*[(k,'%.6g'%v)for k,v in r.items()if k not in ('method','block') and v is not None])
with open('summary.csv','w')as f:
 writer=csv.DictWriter(f,fieldnames=list(out[0]));writer.writeheader();writer.writerows(out)
