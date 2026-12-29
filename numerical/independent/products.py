import numpy as np, subprocess as sp, hashlib
from pathlib import Path
import sys
pr=Path('../data')
cf=Path(sys.argv[1])
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
fields=np.load(cf/'wake.npz')
X=fields['raw'].reshape(200,-1).T
P=fields['p_fluct'].reshape(200,-1).T
for label,t in [('x',X),('p',P)]:t.copy(order='C').tofile(label+'.tmp')
def prod(name,K):
  n=5700 if name=='x' else 2850
  b='75' if name=='x' else '100'
  x=sp.check_output(['./exact_gmp',str(n),b,name+'.tmp'],input='\n'.join(map(str,K.T.ravel())).encode())
  return np.frombuffer(x,'<f8').reshape(2,n,200)
K0=np.array([[int(t) for t in row.split()] for row in (pr/'coefficients.txt').read_text().splitlines()],dtype=object)
U0,Ulo=prod('x',K0);F0,Flo=prod('p',K0)
assert (U0==np.load(pr/'high.npz')['U']).all()
print('exact reference agrees with original high.npz',flush=True)
np.savez('ref_tmp.npz',U0=U0,Ulo=Ulo,F0=F0,Flo=Flo)
def rounded(w,s):
 a,b=float(w).as_integer_ratio();c,d=float(s).as_integer_ratio()
 q,r=divmod((a*d)<<180,b*c)
 return q+int(2*r>b*c or (2*r==b*c and q%2!=0))
for short,n,hashref in [('oa','oa','c763177a0cb0634bad6f84c9534b10f2bfbb45bddae63e3f6a4b924d307edb5a'),('H','explicit','f1686ca7a3ecea87bf3712e1a0cab2403be3eb5fc8f8f500b462b8d8be56f9be'),('batch','batch','c76ad8f9bdd272e0b77db20c2892f0ca26211474bef184c62f0015854eed2553')]:
 path=cf/(n+'.bin');assert sha(path)==hashref
 a=np.fromfile(path,'<f8'); s=a[:200]; W=a[-40000:].reshape(200,200).T;U=a[200:-40000].reshape(200,5700).T
 sign=np.sign(np.sum(U0*U,axis=0));assert sign.all(); U=U*sign; W=W*sign
 K=np.array([[rounded(w,s[j]) for j,w in enumerate(row)] for row in W],dtype=object)
 dF,dflo=prod('p',K-K0)
 du=U-U0-Ulo
 np.savez(short+'_tmp.npz',dF=dF,dU=du,U=U)
 print(short, 'done',flush=True)
