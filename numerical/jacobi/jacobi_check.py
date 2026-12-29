"""Run inside data/ after eigen.py. The reference at every r uses the same n=200 flow record."""
from pathlib import Path as Path
import os,sys,csv,json,hashlib,mpmath as mp
import numpy as np
from scipy.linalg import svdvals
from integer_products import chunks,integer_gemm
mp.mp.dps=70

X=np.fromfile(sys.argv[2],'<f8').reshape(200,5700).T
assert hashlib.sha256(Path(sys.argv[2]).read_bytes()).hexdigest()=='9d67c0104c3c705aea4188f1761f50dbc6406b290365011cdfe7576898c5c179'
w=np.load(Path(sys.argv[1])/'wake.npz')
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
F0=np.load('F0.npy')
U0=hi['U'];W0=hi['W'];s0=hi['s']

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
for key in ["DGEJSV"]:
 from scipy.linalg.lapack import dgejsv
 import scipy
 s,U,W,aux,iaux,info=dgejsv(np.array(X,order='F'),joba=4,jobu=0,jobv=0,jobr=1,jobt=0,jobp=1)
 print('SciPy',scipy.__version__,'NumPy',np.__version__,'status',info,'aux',aux,'iaux',iaux,flush=True)
 assert info==0 and aux[0]==aux[1] and iaux[0]==200 and iaux[1]==200
 rec=np.linalg.norm((U*s)@W.T-X)/np.linalg.norm(X)
 assert rec<1.e-12
 print('Relative reconstruction residual',rec)
 print('DGEJSV temporal Gram defect',np.linalg.norm(W.T@W-np.eye(200)))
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
a=np.genfromtxt('all_ranks.csv',delimiter=',',names=True)
D['OA']=a['oa'];D['H']=a['H'];D['DGESDD']=a['batch']
save('jacobi.csv',D)
for name in ['OA','H','DGESDD']:
 print(name,'lower than Jacobi at',sum(D[name]<err),'ranks; median Jacobi/method',np.median(err/D[name]),'first 20',sum(D[name][:20]<err[:20]))
