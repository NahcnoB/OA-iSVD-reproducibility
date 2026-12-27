"""Recompute signed changes from native factors. See the archive README."""
import os,sys,ctypes,hashlib, argparse
from pathlib import Path
for v in ['VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','OMP_THREAD_LIMIT']:os.environ[v]='1'
if sys.platform=='darwin':assert ctypes.CDLL(None).pthread_set_qos_class_self_np(33,0)==0
import numpy as np,csv,json
from numpy.linalg import norm
parser=argparse.ArgumentParser()
parser.add_argument('--archive',type=Path,default=None)
arg=parser.parse_args()
root=arg.archive or Path(__file__).resolve().parents[2]
b=root/'diagnostics'/'cfd'
k=root/'rev4/kernels'
d=root/'rev6/precision'
def h(x):return hashlib.sha256(x.read_bytes()).hexdigest()
def state(p):
 x=np.fromfile(p,dtype='<f8',count=200*(1+5700+200))
 return (x[:200],x[200:-40000].reshape(200,5700).T,x[-40000:].reshape(200,200).T)
P=np.load(b/'wake.npz')['p_fluct'].reshape(200,-1).T
assert P.shape[1]==200
g=np.load(k/'dense_last.npz')
s0,U0,W0=state(b/'batch.bin')
def obtain(name):
 s,U,W=state(d/'build'/(name+'.bin'))
 a=np.sign((U*U0).sum(axis=0))
 assert np.all(a)
 return P@(W*a)/s,U*a,W*a,s,a
F,U,W,s,a=obtain('base')
F0=P@W0/s0
assert (d/'build/base.bin').read_bytes().startswith((k/'dense_state.bin').read_bytes())
# Sign-adjust all Gram contributions in the same basis; singular factors are column oriented.
def component(key):
 T=g[key]*a[:,None]*a[None,:]
 return (P @ np.linalg.solve(W.T,T))/s
J,L=component('J'),component('L')
gram=sum(g[x]for x in g.files)
allG=(P @ np.linalg.solve(W.T,gram*a[:,None]*a[None,:]))/s
assert norm(gram*a[:,None]*a[None,:]-(W.T@W-np.eye(200)))<3.e-14
def spectral(A,B):return float(norm(np.linalg.qr(A,mode='r')@np.linalg.qr(B,mode='r').T,ord=2))
def diff(A,B,C,D,T=0):
 # (A-T)B^T-CD^T=(A-C-T)B^T+C(B-D)^T
 return spectral(np.c_[A-C-T,C],np.c_[B,B-D])
bn=spectral(F0,U0)
old=diff(F,U,F0,U0)
out={'comparison':'forced R DGESDD, n=200, same batch map and same sign convention, spectral norm, diagnostic only','map_reference_norm':bn,'baseline_error_over_batch':old/bn,'baseline_residual_J':diff(F,U,F0,U0,J)/old,'baseline_residual_L':diff(F,U,F0,U0,L)/old,'results':{}}
assert abs(out['baseline_residual_J']-.026124572169164334)<1e-9
for name in ['base','round','carry']:
 H,V,Q,sv,_=obtain(name)
 err=diff(H,V,F0,U0)
 changed=diff(F,U,H,V)
 aJ=diff(F,U,H,V,J)
 aL=diff(F,U,H,V,L)
 aG=diff(F,U,H,V,allG)
 rec=[]
 # Fit residuals with the actual temporal factors alone. No projection onto future states.
 for i in range(1,21):
  rec.append(float(norm(P-(P@Q[:,:i])@Q[:,:i].T)/norm(P)))
 hits=[next((i for i,x in enumerate(rec,1)if x<=target),None)for target in [.1,.01,.001,.0001]]
 assert hits==[5,9,15,20],hits
 fullrec=float(norm(P-(P@Q)@Q.T)/norm(P))
 target={'map_error':err/bn,'gram':float(norm(Q.T@Q-np.eye(200))),'P_residual_full':fullrec,'P_residual_first_20':rec,'first_ranks':hits,'reduction_factor':old/err,'change_norm_over_old_error':changed/old,'selected_rank_map_error':{}}
 if name!='base':
  target.update({'mismatch_J_over_old_error':aJ/old,'mismatch_L_over_old_error':aL/old,'mismatch_G_over_observed_change':aG/changed,'mismatch_J_over_observed_change':aJ/changed,'mismatch_L_over_observed_change':aL/changed,'J_upper_over_old_error':out['baseline_residual_J']+err/old})
  assert aJ/old<=target['J_upper_over_old_error']+1e-10
  # independent check of dominant singular values via alternative QR grouping
  other=spectral(np.c_[F-H-J,F-J],np.c_[V,U-V])
  assert abs(other/aJ-1)<1e-8
 for r in [5,6,9,15,20,50,100,150,180,190,200]:
  target['selected_rank_map_error'][r]=diff(H[:,:r],V[:,:r],F0[:,:r],U0[:,:r])/spectral(F0[:,:r],U0[:,:r])
 out['results'][name]=target
print(json.dumps(out,indent=2))
