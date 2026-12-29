"""Reference for the 200-column shear record. Run from the extraction directory."""
from pathlib import Path
import numpy as np,mpmath as mp,sys, json,hashlib
from integer_products import chunks,integer_gemm
n=200
mp.mp.dps=70
X=np.fromfile('X.bin','<f8').reshape(n,-1).T
assert X.shape==(4096,n) and np.isfinite(X).all()
ex=np.frexp(X[X!=0])[1]
bits=max(0,53-int(min(ex)))
Xi=np.frompyfunc(int,1,1)(np.ldexp(X,bits))
x=chunks(Xi,bits+int(max(ex))+2)
G=integer_gemm([v.T for v in x],x)
assert (G==G.T).all()
for i,j in [(0,0),(199,199),(3,106),(55,94),(127,128)]:
 assert G[i,j]==sum(int(a)*int(b) for a,b in zip(Xi[:,i],Xi[:,j]))
H=mp.matrix(G.tolist())*mp.mpf(2)**(-2*bits)
print('Exact Gram, binary shift',bits,'starting 70-digit eigensolve',flush=True)
E,V=mp.eigsy(H)
print('Eigensolve done. min eigenvalue',E[0],flush=True)
assert E[0]>0
sig=[mp.sqrt(E[n-1-i]) for i in range(n)]
s=np.array([float(t) for t in sig])
res={}
for j in range(n):
 v=V[:,n-1-j]
 res[str(j+1)]={'relative_residual':float(mp.norm(H*v-sig[j]**2*v)/sig[j]**2),'unit_defect':float(abs(mp.norm(v)-1))}
print('relative residual',max(t['relative_residual'] for t in res.values()),'condition',s[0]/s[-1],flush=True)
L=mp.mpf(2)**180
K=np.array([[int(mp.nint(V[i,n-1-j]*L/sig[j])) for j in range(n)] for i in range(n)],dtype=object)
W=np.array([[float(V[i,n-1-j]) for j in range(n)] for i in range(n)])
np.savetxt('coefficients.txt',K,fmt='%s')
Path('residuals.json').write_text(json.dumps(res,indent=2))
y=chunks(K,max(abs(i).bit_length() for i in K.flat))
out=np.empty_like(X);low=np.empty_like(X)
for k in range(0,len(X),240):
 a=integer_gemm([v[k:k+240] for v in x],y)
 out[k:k+240]=np.ldexp(np.asarray(a,dtype='d'),-bits-180)
 hi=np.frompyfunc(int,1,1)(np.ldexp(out[k:k+240],bits+180))
 low[k:k+240]=np.ldexp(np.asarray(a-hi,dtype='d'),-bits-180)
print('rounded orthogonality and reconstruction',np.linalg.norm(out.T@out-np.eye(n)),np.linalg.norm(W.T@W-np.eye(n)),np.linalg.norm((out*s)@W.T-X)/np.linalg.norm(X),flush=True)
slo=np.array([float(t-float(t))for t in sig])
Wlo=np.array([[float(V[i,n-1-j]-float(W[i,j])) for j in range(n)]for i in range(n)])
np.savez('high.npz',U=out,W=W,s=s,Ulo=low,Wlo=Wlo,slo=slo)
