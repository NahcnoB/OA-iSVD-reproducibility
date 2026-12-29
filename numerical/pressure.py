"""Reference check. Run after eigen.py in the same folder. Inputs are the archived wake.npz and factors."""
import numpy as np,sys,json,mpmath as mp,hashlib,csv
from pathlib import Path
from integer_products import chunks,integer_gemm
mp.mp.dps=70
base=Path(sys.argv[1])
X=np.fromfile(sys.argv[2],'<f8').reshape(200,5700).T
w=np.load(base/'wake.npz')
assert np.array_equal(w['raw'].reshape(200,-1).T,X)
P=w['p_fluct'].reshape(200,-1).T
pbits=100
assert np.all(np.ldexp(P,pbits)==np.rint(np.ldexp(P,pbits)))
pi=chunks(np.frompyfunc(int,1,1)(np.ldexp(P,pbits)),114)
def Pdot(K):
 k=chunks(K,209)
 out=np.empty((len(P),K.shape[1]))
 for j in range(0,len(P),200):
  a=integer_gemm([v[j:j+200] for v in pi],k)
  out[j:j+200]=np.ldexp(a.astype('d'),-180-pbits)
 return out
hi=np.load('high.npz')
K0=np.array([[int(t) for t in row.split()] for row in Path('coefficients.txt').read_text().splitlines()],dtype=object)
F0=Pdot(K0)
U0=hi['U'];W0=hi['W'];s0=hi['s']
def qr(a):return np.linalg.qr(a,mode='r')
def op(a,b):return float(np.linalg.svd(qr(a)@qr(b).T,compute_uv=False)[0])
ranks=[20,126,127,128,129,130,131,200]
den={r:op(F0[:,:r],U0[:,:r]) for r in ranks}
directions={}
states={}
scale=mp.mpf(2)**180
hashes=['c76ad8f9bdd272e0b77db20c2892f0ca26211474bef184c62f0015854eed2553','c763177a0cb0634bad6f84c9534b10f2bfbb45bddae63e3f6a4b924d307edb5a','f1686ca7a3ecea87bf3712e1a0cab2403be3eb5fc8f8f500b462b8d8be56f9be']
for key,h in zip(['batch','oa','explicit'],hashes):
 f=base/(key+'.bin')
 assert hashlib.sha256(f.read_bytes()).hexdigest()==h
 v=np.fromfile(f,'<f8')
 W=v[-40000:].reshape(200,200).T;U=v[200:-40000].reshape(200,5700).T;s=v[:200]
 sig=np.sign((U*U0).sum(axis=0));assert sig.all()
 W=W*sig;U=U*sig
 dU=U-U0
 K=np.array([[int(mp.nint(mp.mpf(float(W[i,j]))*scale/mp.mpf(float(s[j])))) for j in range(200)] for i in range(200)],dtype=object)
 dF=Pdot(K-K0)
 print(key,'pressure factors computed',flush=True)
 f=F0+dF
 states[key]=(U,W,s,dF)
 directions[key]={}
 for u,j in [(127,128),(128,127)]:
  directions[key][str(u+1)]={'relative_sigma':abs(s[u]/s0[u]-1),'U_diff':np.linalg.norm(dU[:,u]),'W_diff':np.linalg.norm(W[:,u]-W0[:,u]),'other_projection':U0[:,j]@dU[:,u]}
states['hi']=(U0,W0,s0,np.zeros_like(F0))
rows=[]
for ref in ('hi','batch'):
 Ur,Wr,sr,er=states[ref]
 for key in ('batch','oa','explicit'):
  if key==ref:continue
  U,W,s,e=states[key]
  for r in ranks:
   f=F0[:,:r]+e[:,:r];df=e[:,:r]-er[:,:r]
   u=Ur[:,:r];du=U[:,:r]-u
   # dM = dF Uref^T + F dU^T. Balance blocks for the small QR norm.
   t=np.linalg.norm(du)/np.linalg.norm(u)
   y=np.column_stack([df,f*t]);z=np.column_stack([u,du/t])
   n=op(y,z);d=den[r] if ref=='hi' else op(F0[:,:r]+er[:,:r],u)
   rows.append(dict(reference=ref,method=key,r=r,relative=n/d,numerator=n,denominator=d))
   if r in (128,129,200):print(ref,key,r,n/d,flush=True)
with open('comparison.csv','w') as g:
 a=csv.DictWriter(g,fieldnames=rows[0].keys());a.writeheader();a.writerows(rows)
Path('directions.json').write_text(json.dumps(directions,indent=2))
print('gap',1-s0[128]/s0[127],flush=True)
