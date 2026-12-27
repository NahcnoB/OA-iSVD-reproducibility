import csv,json,numpy as np
import scipy.linalg as la
from pathlib import Path
import os
os.chdir(Path(__file__).resolve().parent)
norm=np.linalg.norm
result=[]
for c in 'PV':
 X,Y=np.split(np.fromfile('../../rev3/data/'+c+'.bin','<f8').reshape(512,-1).T,2)
 for n in [324,512]:
  x,y=X[:,:n],Y[:,:n]
  U0,s0,Vh=la.svd(x,full_matrices=False,lapack_driver='gesdd'); W0=Vh.T
  print(c,n,'cond',s0[0]/s0[-1])
  for k in 'HRNZ':
   b='raw/'+c+k+str(n)
   W=np.fromfile(b+'W','<f8').reshape(n,n).T;s=np.fromfile(b+'S','<f8')
   W*=np.sign(np.sum(W*W0,axis=0))
   yz=y@W; y0=y@W0
   G=W.T@W-np.eye(n)
   rr=dict(case=c,n=n,k=k,ev=norm(G),sv=np.max(abs(s/s0-1)),angle=np.min(np.sum(W*W0,axis=0)),coeferr=norm(yz/s-y0/s0)/norm(y0/s0),
     coef_col_max=max(norm(yz/s-y0/s0,axis=0)/norm(y0/s0,axis=0)),yfull=norm(yz@W.T-y)/norm(y))
   for cutoff in [.90,.99]:
    suff=str(int(100*cutoff))
    r=int(1+np.searchsorted(np.cumsum(s0**2)/np.dot(s0,s0),cutoff))
    assert r==int(1+np.searchsorted(np.cumsum(s*s)/np.dot(s,s),cutoff))
    a=yz[:,:r]@W[:,:r].T
    ref=y0[:,:r]@W0[:,:r].T
    # QR for the projector onto the same computed temporal subspace
    Q=np.linalg.qr(W[:,:r])[0]
    rr['r'+suff]=r;rr['fit'+suff]=norm(y-a)/norm(y);rr['diff'+suff]=norm(a-ref)/norm(y);rr['proj'+suff]=norm(a-(y@Q)@Q.T)/norm(y)
   result.append(rr)
   print(k,'gram slope full diff90 diff99 fit90 fit99',*[f'{rr[f]:.4g}' for f in ['ev','coeferr','yfull','diff90','diff99','fit90','fit99']])
with open('metrics.csv','w')as f:
 w=csv.DictWriter(f,fieldnames=result[0]);w.writeheader();w.writerows(result)
