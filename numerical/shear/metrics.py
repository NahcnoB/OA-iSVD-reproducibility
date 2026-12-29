"""Compute the five final accuracy metrics, fitted residuals and response diagnostics."""
import numpy as np, csv,json
from pathlib import Path
from scipy.linalg.blas import dsyrk
import sys
from numpy.linalg import norm
def orth(x):
 a=np.triu(dsyrk(1.,np.asfortranarray(x),trans=1))-np.eye(x.shape[1])
 return norm(a+a.T-np.diag(np.diag(a)))
def load(name,n):
 v=np.fromfile(name+'.bin','<f8')
 return v[:n],v[n:-n*n].reshape(n,-1).T,v[-n*n:].reshape(n,n).T
def write(p,rows):
 with open(p,'w') as f:
  g=csv.DictWriter(f,fieldnames=list(rows[0]));g.writeheader();g.writerows(rows)
n=200
X,P=[np.fromfile(f+'.bin','<f8').reshape(n,-1).T for f in ['X','P']]
h=np.load('high.npz')
A=np.genfromtxt('curves.csv',delimiter=',',names=True)
methods=dict(batch='batch',oa='oa',H='explicit',cgs='cgs')
gap_order=np.argsort(A['next_gap'][:-1])
Q0=np.linalg.qr(h['U'][:,:6])[0]
assert np.array_equal(h['s'],A['sigma'])
res=[];comp=[];angles=[];ranks=[]
targets=[.1,.01,.001,.0001]
def build(W):
 R=P.copy()
 S=P@W
 return np.array([norm(np.subtract(R,np.outer(S[:,i],W[:,i]),out=R))/norm(P) for i in range(n)])
for label in ['reference']+list(methods):
 if label=='reference': ww=h['W']
 else: ww=load(methods[label],n)[2]
 pp=build(ww)
 rr=[int(np.flatnonzero(pp<=t)[0])+1 for t in targets]
 for k in set(rr+[i-1 for i in rr if i>1]):
  dd=norm(P-(P@ww[:,:k])@ww[:,:k].T)/norm(P)
  assert abs(pp[k-1]-dd)<1e-13
 ranks.append(dict(method=label,**dict(zip(['p10','p1','p01','p001'],rr))))
 if label=='reference':continue
 s,U,W=load(methods[label],n)
 q=np.linalg.qr(U[:,:6])[0]
 rel=np.abs((s-h['s']-h['slo'])/h['s'])
 vals=[norm(X-(U*s)@W.T)/norm(X),orth(U),orth(W),norm(q-Q0@(Q0.T@q))/np.sqrt(6),float(rel.max())]
 row=dict(method=label,**dict(zip(['e_X','e_U','e_V','e_sub6','e_sigma'],vals)),at=int(rel.argmax())+1,n_bad_sigma=int(np.sum(rel>1e-10)),passes=all(v<=t for v,t in zip(vals,[1e-12,1e-11,1e-11,1e-11,1e-10])))
 print(row,flush=True);res.append(row)
 e=A[label];dual=A[label+'_dual']
 k=int(e.argmax());g=gap_order[0]
 order=1+int(np.where(gap_order==k)[0][0]) if k<199 else None
 ratio=float(e[k]/e[k+1]) if k<199 else None
 comp.append(dict(method=label,peak=int(k+1),maximum=float(e.max()),median=float(np.median(e)),gap_order=order,gap=float(A['next_gap'][k]) if order else None,dual_ratio=float(dual[k]/e[k]),reduction=ratio,passed=bool(order and order<=5 and dual[k]>=.9*e[k] and ratio>=3),at_min=float(e[g]),min_reduction=float(e[g]/e[g+1]),min_dual=float(dual[g]/e[g]),min_peak_ratio=float(e[g]/e.max()),rank200=float(e[-1]),min_dual_all=float((dual/e).min()),max_dual_all=float((dual/e).max()),oa_below=int(np.sum(A['oa']<e)),max_fitted=float(e[:max(rr)].max())))
 for i in range(n):
  angles.append(dict(method=label,mode=i+1,relative_sigma=rel[i],fitted_pressure_residual=pp[i],omega=norm(P@h['W'][:,i])/h['s'][i],abs_velocity_overlap=abs(U[:,i]@h['U'][:,i])))
 print(comp[-1],flush=True)
print('pressure thresholds',ranks)
rcheck=np.genfromtxt('response_checks.csv',names=True,delimiter=',',dtype=None,encoding='utf-8')
checks={k:float(max(rcheck[k])) for k in rcheck.dtype.names if k.endswith('check') or k=='inverse_residual'}
residual=max(t['relative_residual'] for t in json.loads(Path('residuals.json').read_text()).values())
summary=dict(cond=float(h['s'][0]/h['s'][-1]),sig1=float(h['s'][0]),sig200=float(h['s'][-1]),npassed=sum(v['passed'] for v in comp),r_min=int(gap_order[0]+1),gap_min=float(A['next_gap'][gap_order[0]]),shortlist=[int(v)+1 for v in gap_order[:5]],residual=residual,checks=checks,quality=res,response=comp,targets=ranks)
print('first gaps',summary['shortlist'],'min',summary['gap_min'],'checks',checks)
for file,rows in [('quality',res),('summary',comp),('targets',ranks),('modes',angles)]:write(file+'.csv',rows)
Path('summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
