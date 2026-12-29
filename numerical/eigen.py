"""Offline reference for the archived 200-column wake only.
Use single-threaded BLAS. Run in an empty working folder.
python eigen.py path/to/C.bin [path/to/work/reference/sigma.csv]
"""
import numpy as np, mpmath as mp, csv,sys,hashlib
from pathlib import Path
mp.mp.dps=70
X=np.fromfile(sys.argv[1],'<f8').reshape(200,5700).T
print('C.bin',hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest(),flush=True)
from integer_products import chunks,integer_gemm
Xscaled=np.ldexp(X,75)
assert (np.rint(Xscaled)==Xscaled).all()
xi=np.frompyfunc(int,1,1)(Xscaled)
x=chunks(xi,80)
G=integer_gemm([a.T for a in x],x)
assert (G==G.T).all()
for i,j in [(0,0),(199,199),(3,106),(55,94),(127,128)]:
 assert G[i,j]==sum(int(a)*int(b) for a,b in zip(xi[:,i],xi[:,j]))
n=200
H=mp.matrix(G.tolist())*mp.mpf(2)**-150
print('Gram exact, starting 70-digit eigensolve',flush=True)
E,V=mp.eigsy(H)
print('Eigensolve done',flush=True)

sig=[mp.sqrt(E[n-1-i]) for i in range(n)]
ref=np.array([float(t) for t in sig])
# SHA256 of the final 200 stored singular values in work/reference/sigma.csv.
assert hashlib.sha256(ref.astype('<f8').tobytes()).hexdigest()=='0b3b2aed285459707e22d77789362951db76b1ca005657da2236efc5bae078be'
if len(sys.argv)>2:
 refcsv=np.array([float(r['sigma']) for r in csv.DictReader(open(sys.argv[2])) if int(r['n'])==n])
 assert np.array_equal(ref,refcsv)
res={}
for j in range(200):
 v=V[:,n-1-j]
 res[str(j+1)]={'relative_residual':float(mp.norm(H*v-sig[j]**2*v)/sig[j]**2),'unit_defect':float(abs(mp.norm(v)-1))}
print('max relative eigenpair residual',max(t['relative_residual'] for t in res.values()),flush=True)
L=mp.mpf(2)**180
# Convert W/sigma into fixed-point coefficients for the product U = X W/sigma.
def scaled(v):return int(mp.nint(v*L))
K=np.array([[scaled(V[i,n-1-j]/sig[j]) for j in range(n)] for i in range(n)],dtype=object)
W=np.array([[float(V[i,n-1-j]) for j in range(n)] for i in range(n)])
np.savetxt('coefficients.txt',K,fmt='%s')
import json
Path('residuals.json').write_text(json.dumps(res,indent=2))
y=chunks(K,209)
out=np.empty_like(X);low=np.empty_like(X)
for k in range(0,len(X),240):
 a=integer_gemm([v[k:k+240] for v in x],y)
 out[k:k+240]=np.ldexp(np.asarray(a,dtype='d'),-255)
 hi=np.frompyfunc(int,1,1)(np.ldexp(out[k:k+240],255))
 low[k:k+240]=np.ldexp(np.asarray(a-hi,dtype='d'),-255)
s=ref
print('U,W orthogonality, reconstruction',np.linalg.norm(out.T@out-np.eye(n)),np.linalg.norm(W.T@W-np.eye(n)),np.linalg.norm((out*s)@W.T-X)/np.linalg.norm(X),flush=True)
slo=np.array([float(t-float(t))for t in sig])
Wlo=np.array([[float(V[i,n-1-j]-float(W[i,j])) for j in range(n)]for i in range(n)])
np.savez('high.npz',U=out,W=W,s=s,Ulo=low,Wlo=Wlo,slo=slo)
print('SVD written',flush=True)
