"""Pressure-independent extension to temporal factorizations for all 96 prefixes."""
import os, csv
from pathlib import Path
import numpy as np
from numpy.linalg import norm
from scipy.linalg import svdvals,solve
os.chdir(Path(__file__).resolve().parent)
rows=[]
for c in 'PV':
 for n in range(324,513,4):
  for k in 'RN':
   base=f'../../diagnostics/field/raw/{c}{k}{n}'
   s=np.fromfile(base+'S',dtype='<f8')
   G=np.fromfile(base+'G',dtype='<f8').reshape(n,n)
   W=np.fromfile(base+'W',dtype='<f8').reshape(n,n).T
   assert np.max(abs(W.T@W-np.eye(n)-G))<5e-15
   T=solve(W.T,G,check_finite=False)/s
   gain=lambda v:svdvals(v,check_finite=False)[0]
   Z=T-T.mean(axis=0)
   q=dict(case=c,n=n,k=k,s1=s[0],all=gain(Z)*s[0],head6=gain(Z[:,:6])*s[0],raw=gain(T)*s[0])
   if n==512:
    U=np.fromfile(base+'U',dtype='<f8').reshape(n,-1).T
    Q=np.linalg.qr(U,mode='r')
    assert abs(gain(Z@Q.T)/gain(Z)-1)<1e-12
   rows.append(q)
with open('prefix.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
for sel in ['P','V','PV']:
 for mode in ['all','head6','raw']:
  R,N=[np.array([r[mode]for r in rows if r['case']in sel and r['k']==k])for k in 'RN']
  print(sel,mode,len(R),sum(N<R),min(N/R),np.median(N/R),max(N/R),R.max(),N.max())
