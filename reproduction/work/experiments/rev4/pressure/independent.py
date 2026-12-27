"""Independent check of all Gram entries and expansion residuals by integer arithmetic."""
from pathlib import Path
import os,csv,ctypes,hashlib
os.chdir(Path(__file__).resolve().parent)
mon=ctypes.CDLL(str(Path("tmp/monitor.dylib").resolve()))
mon.begin_check.restype=None
mon.begin_check()
import numpy as np
from scipy.linalg import eigvalsh
from scipy.io import loadmat
from numpy.linalg import norm
assert os.environ['VECLIB_MAXIMUM_THREADS']=='1'
def tab(f):
 with open(f) as src:return {(int(r['n']),r['method']):r for r in csv.DictReader(src)}
ref=tab('pressure.csv')
mat=loadmat(os.environ['WAKE'])
p=mat['p_star'][mat['X_star'][:,0]<=5]
# All scaled binary64 inputs are integers when multiplied by this power of two.
K=2**160
def ints(A):
 y=np.ldexp(A,160)
 assert np.all(np.isfinite(y)) and np.all(np.floor(y)==y)
 return np.frompyfunc(int,1,1)(y)
def op(A):
 g=A.T@A
 return np.sqrt(eigvalsh(g,subset_by_index=[len(g)-1]*2)[0])
def check(n,m):
 d=np.load(f'tmp/copy{n}.npz')
 s=d['sigma']
 V=d['V'] if m=='H' else d['W'+m]
 W=ints(V)
 refrow=ref[n,m]
 a=np.fromfile(f'tmp/{n}{m}.bin','<f8')[5701*n:].reshape(-1,n,n).transpose(0,2,1)
 assert np.array_equal(a[0],V)
 # G is evaluated exactly, with a single rounding when forming a float64 array.
 G=np.array((W.T@W-np.eye(n,dtype=int).astype(object)*(K*K))/(K*K),dtype=np.float64)
 errG=norm(G-a[3])/norm(G)
 errE=0
 if m!='H':
  C=ints(d['CN'] if m=='N' else d['C'])
  Z=ints(d['Z'+m])
  L=ints(s)
  E=np.array((W*L-Z.T@C)/(L*K),dtype=np.float64)
  errE=norm(E-a[4])/norm(E)
 # W^{-T}G = W(I+G)^{-1}G = W(G - G^2 + ...) independently of the direct solve.
 T=V@(G-G@G)/s
 P=p[:,:n]-p[:,:n].mean(axis=0)
 P=P-P.mean(axis=1,keepdims=True)
 g=op(T-T.mean(axis=0))*s[0]
 a=op(P@T)*s[0]/op(P)
 errchi=abs(g/float(refrow['chiW'])-1)
 erractual=abs(a/float(refrow['actualW'])-1)
 assert max(errG,errE,errchi,erractual)<5e-13,(n,m,errG,errE,errchi,erractual)
 return dict(n=n,method=m,gram_rel=errG,output_rounding_rel=errE,chi_rel=errchi,pressure_rel=erractual)
out=[]
for n,m in ref:
 for k in range(10):
  mon.begin_check()
  val=check(n,m)
  if mon.end_check():break
 else:raise RuntimeError((n,m,'P-core verification failed'))
 print(val,flush=True)
 out.append(val)
with open('independent.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
