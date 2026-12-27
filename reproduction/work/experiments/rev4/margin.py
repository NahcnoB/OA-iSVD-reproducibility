from pathlib import Path
import os,csv,numpy as np
from scipy.fft import fft2,ifft2,fftfreq
from numpy.linalg import norm
os.chdir(Path(__file__).resolve().parent)
d=Path('../diagnostics/field/raw')
def curl(A):
 v=A.T.reshape(-1,2,64,64);f=fftfreq(64,1/64);f[32]=0
 return ifft2(1j*(f[None,None,:]*fft2(v[:,1])-f[None,:,None]*fft2(v[:,0]))).real.reshape(len(v),-1).T
def tail(v):
 return np.r_[np.cumsum(v[::-1])[::-1],0]
def audit(Y,A,W,k,l):
 B=A.T@A; a=.1;tr=tail(np.diag(B));bb=tail(2*(np.triu(B,1)**2).sum(1)+B.diagonal()**2)
 m=a*tr[0]-tr;nf=np.sqrt(a*a*bb[0]+(1-2*a)*bb)
 margin=abs(m)/nf;K=np.argmax(m>=0)
 j=np.argmin(margin[:K+1]);M=a*B;M[j:,j:]-=B[j:,j:]
 assert abs(norm(M)/nf[j]-1)<1e-12
 G=-np.trace(M)*M/norm(M)**2; T=np.linalg.cholesky(np.eye(512)+G).T
 assert abs(norm(G)-margin[j])<1e-12
 residual=Y-A@W.T;D=norm(residual)
 radius=norm(W.T@W-np.eye(512))
 e=2*np.sqrt(a*a*tr[0]+(1-2*a)*tr)*np.sqrt(1+radius)*D+(1-a)*D**2
 q=(nf*radius+e)/abs(m)
 assert np.max(q[:K+1])<1
 for r in [K-1,K]:
  actual=1-(norm(Y-A[:,:r]@W[:,:r].T)/norm(Y))**2
  assert abs(actual-(1-tr[r]/tr[0]))<1e-12
  print(l,k,r,'direct',actual)
 assert abs(norm(A[:,j:]@T[:,j:].T)**2/norm(A@T.T)**2-a)<1e-12
 for fac in [.99,1.01]:
  T=np.linalg.cholesky(np.eye(512)+G*fac).T
  z=a-(norm(A[:,j:]@T[:,j:].T)/norm(A@T.T))**2
  assert np.sign(z)==np.sign((1-fac)*m[j])
 print(l,k,'rank, limiting index, margin, relative budget, defect, residual',K,j,margin[j],max(q[:K+1]),radius,D/norm(Y))
 return dict(method=k,measure=l,rank=K,limiting=j,radius=margin[j],fraction=max(q[:K+1]),delta=radius,residual=D/norm(Y))
X=np.fromfile('../rev3/data/V.bin','<f8').reshape(512,-1).T; Y=curl(X)
out=[]
for k in 'RHNZ':
 rd=lambda t:np.fromfile(d/('V'+k+'512'+t),'<f8')
 s=rd('S');A=rd('U').reshape(512,-1).T*s;W=rd('W').reshape(512,512).T
 B=curl(A)
 for input_,design,title in [(X,A,'velocity'),(Y,B,'vorticity')]:out.append(audit(input_,design,W,k,title))
 if k=='R':
  fields=[]
  for t in [255,511]:
   fields.append(Y[:,t])
   for r in (260,328):
    z=B[:,:r]@W[t,:r]
    fields.append(z)
    print(t+1,r,'retained',1-norm(z-Y[:,t])**2/norm(Y[:,t])**2)
  z=np.asarray(fields).reshape(-1,64,64);print('display',z.min(),z.max())
  np.save('plots/two.npy',z)
with open('margin.csv','w')as o:
 w=csv.DictWriter(o,fieldnames=out[0]);w.writeheader();w.writerows(out)
