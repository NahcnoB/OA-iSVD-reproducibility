"""Separate formation of R from the spectral decomposition of R at a selected pair."""
from pathlib import Path
import sys,math
from control import *
sys.path.insert(0,str(ref.resolve()))
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from integer_products import chunks,integer_gemm
B=110
def integers(x):
 t=np.ldexp(x,B);assert np.all(t==np.rint(t))
 return np.frompyfunc(int,1,1)(t)
def exactgram(x):
 a=chunks(integers(x),133);return integer_gemm([u.T for u in a],a)
G=exactgram(X)
def audit(R,s,W,key,pairs=None):
 W=W*np.sign((W*W0).sum(0))
 RH=exactgram(R) if R.dtype!=object else R
 Wint=integers(W);Sint=integers(s)
 out=[]
 if pairs is None:pairs=[(20,21),(126,127),(127,128),(128,129),(129,128),(129,130),(199,200)]
 for ir,jr in pairs:
  i=ir-1;j=jr-1
  k=K0[:,j]; wi=Wint[:,i]; lam=Sint[i]**2
  mm=k@k; gk=G@k; gg=k@gk
  # All products and differences in integers up to the final ratio.
  # e = v_j^T ((R^TR - X^TX) wi + (lambda_i I - R^TR) wi)/(lambda_i - lambda_j).
  denom=(lam*mm-gg)*(1<<B)
  scale=np.ldexp(float(s0[j]),-180)
  rhs=k@(RH@wi); gx=gk@wi; kw=k@wi
  f=lambda a:(a*mm/denom)*scale
  qrpart=f(rhs-gx)
  svdpart=f(lam*kw-rhs)
  resid=((gx*mm-gg*kw)/denom)*scale
  dot=kw/(1<<B)*scale
  assert abs(dot-(qrpart+svdpart+resid))<1.e-19
  assert abs(dot-W0[:,j]@(W[:,i]-W0[:,i]))<1.e-15
  out.append(dict(key=key,i=ir,j=jr,projection=dot,from_R=qrpart,from_spectral=svdpart,reference_residual=resid,relative_gap=(lam*mm-gg)/(lam*mm),offdiag_R=(rhs-gx)/(1<<(B*3))*scale))
  if ir==128: print(key,out[-1],flush=True)
 return out
if __name__=='__main__':
 entries=[]
 batch=svd(X)
 rng=np.random.default_rng
 views=[('HH',X,lib.run_qr),('CGS2',X,lib.cgs2)]+[('HH_row_'+str(k),X[rng(1226+k).permutation(len(X)),:],lib.run_qr)for k in range(8)]
 for key,x,fn in views:
  q,R=orth(x,fn)
  for d in ([0,1] if key in ('HH','CGS2') else [0]):
   u,s,w=svd(R,d)
   if fn==lib.run_qr:
    u2,s2,w2=svd(x,d)
    assert np.array_equal(s,s2) and np.array_equal(w,w2)
   entries.extend(audit(R,s,w,key+('_DGESVD' if d else '_DGESDD')))
 with open('projection.csv','w') as g:
  a=csv.DictWriter(g,fieldnames=entries[0]);a.writeheader();a.writerows(entries)
