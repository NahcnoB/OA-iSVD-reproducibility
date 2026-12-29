"""Run inside data/ after eigen.py. The reference at every r uses the same n=200 flow record."""
from pathlib import Path as Path
import os,sys,csv,json,hashlib,mpmath as mp
import numpy as np
from scipy.linalg import svdvals
from integer_products import chunks,integer_gemm
mp.mp.dps=70
base=Path(sys.argv[1])
X=np.fromfile(sys.argv[2],'<f8').reshape(200,5700).T
assert hashlib.sha256(Path(sys.argv[2]).read_bytes()).hexdigest()=='9d67c0104c3c705aea4188f1761f50dbc6406b290365011cdfe7576898c5c179'
w=np.load(base/'wake.npz')
assert np.array_equal(w['raw'].reshape(200,-1).T,X)
P=w['p_fluct'].reshape(200,-1).T
assert np.all(np.ldexp(P,100)==np.rint(np.ldexp(P,100)))
pi=chunks(np.frompyfunc(int,1,1)(np.ldexp(P,100)),114)
def Pdot(K):
 k=chunks(K,209); out=np.empty((len(P),K.shape[1]))
 for j in range(0,len(P),200):
  a=integer_gemm([v[j:j+200] for v in pi],k)
  out[j:j+200]=np.ldexp(a.astype('d'),-280)
 return out
hi=np.load('high.npz')
K0=np.array([[int(t) for t in row.split()] for row in Path('coefficients.txt').read_text().splitlines()],dtype=object)
F0=Pdot(K0)
U0=hi['U'];W0=hi['W'];s0=hi['s']
np.save('F0.npy',F0)
def qr(a):return np.linalg.qr(a,mode='r')
def op(m):return float(svdvals(m,check_finite=False)[0])
def curve(A,B):
 # Product of skinny factors A B^T. Every leading prefix of columns is represented by the leading triangular blocks.
 Q,L=qr(A),qr(B)
 return np.array([op(Q[:r,:r]@L[:r,:r].T) for r in range(1,201)])
def both(A,B,C,D):
 # A B^T + C D^T with a single QR pair. Scale the two products in pairs and interleave columns.
 t=np.linalg.norm(D,axis=0)/np.linalg.norm(B,axis=0)
 assert t.min()>0
 Y=qr(np.stack([A,C*t],axis=2).reshape(len(A),400))
 Z=qr(np.stack([B,D/t],axis=2).reshape(len(B),400))
 return np.array([op(Y[:r,:r]@Z[:r,:r].T) for r in range(2,401,2)])
den=curve(F0,U0)
D={'rank':np.arange(1,201),'sigma':s0,'next_gap':np.r_[1-s0[1:]/s0[:-1],np.nan],'denominator':den}
methods=['batch','oa','H']
scale=mp.mpf(2)**180
hashes=['c76ad8f9bdd272e0b77db20c2892f0ca26211474bef184c62f0015854eed2553','c763177a0cb0634bad6f84c9534b10f2bfbb45bddae63e3f6a4b924d307edb5a','f1686ca7a3ecea87bf3712e1a0cab2403be3eb5fc8f8f500b462b8d8be56f9be']
def save(file,dicts):
 with open(file,'w') as g:
  writer=csv.DictWriter(g,fieldnames=list(dicts))
  writer.writeheader()
  for j in range(200):writer.writerow({k:(v[j] if np.isfinite(v[j])else '') for k,v in dicts.items()})
for key,h,alias in zip(methods,hashes,['batch','oa','explicit']):
 f=base/(alias+'.bin')
 assert hashlib.sha256(f.read_bytes()).hexdigest()==h
 v=np.fromfile(f,'<f8')
 W=v[-40000:].reshape(200,200).T;U=v[200:-40000].reshape(200,5700).T;s=v[:200]
 sig=np.sign((U*U0).sum(axis=0));assert sig.all()
 W=W*sig;U=U*sig
 dU=(U-U0)-hi['Ulo'];dW=(W-W0)-hi['Wlo'];ds=(s-s0)-hi['slo']
 K=np.array([[int(mp.nint(mp.mpf(float(W[i,j]))*scale/mp.mpf(float(s[j])))) for j in range(200)] for i in range(200)],dtype=object)
 dF=Pdot(K-K0);F=F0+dF
 np.savez(key+'.npz',U=U,W=W,s=s,dU=dU,dW=dW,ds=ds,dF=dF)
 print(key,'difference ready',flush=True)
 # dM= dF U*^T + F dU^T. U* in the product may be rounded after computing dU.
 err=both(dF,U0,F,dU)/den
 D[key]=err
 print(key,'max',err.max(),'at',np.argmax(err)+1,'median',np.median(err),'rank128',err[127],flush=True)
for a,b in [('batch','oa'),('batch','H'),('H','oa')]:
 rr=D[a]/D[b];D[a+'_over_'+b]=rr
 print(a,b,'num first lower',sum(rr<1),'median',np.median(rr),'min',np.min(rr),np.argmin(rr)+1,'max',np.max(rr),np.argmax(rr)+1,flush=True)
save('all_ranks.csv',D)
for key in methods:
 with np.load(key+'.npz') as z:U,W,s,dU,dW,ds,dF=[z[k] for k in ('U','W','s','dU','dW','ds','dF')]
 F=F0+dF
 dFs=-F0*(ds/s);dFw=dF-dFs
 # exact telescoping order, reference -> singular values -> temporal -> spatial modes
 terms={'rank':np.arange(1,201),'total':D[key],'sigma_term':curve(dFs,U0)/den,'W_term':curve(dFw,U0)/den,'U_term':curve(F,dU)/den,'F_joint':curve(dF,U0)/den,
        'roundU':both(dF,U0,F,U-U0)/den,
        'sv_reldiff':abs(ds/s0),'U_direction':np.linalg.norm(dU,axis=0),'W_direction':np.linalg.norm(dW,axis=0),
        'dF_column':np.linalg.norm(dF,axis=0),'column_pressure_projection':np.linalg.norm(dFw*s,axis=0),
        'norm_P_dW_unit':np.linalg.norm(dFw*s,axis=0)/np.linalg.norm(dW,axis=0),
        'q_spatial_next':np.r_[np.sum(dU[:,:-1]*U0[:,1:],axis=0),np.nan],
        'q_temporal_next':np.r_[np.sum(dW[:,:-1]*W0[:,1:],axis=0),np.nan]}
 save(key+'_terms.csv',terms)
 print(key,'decomposition complete',flush=True)
