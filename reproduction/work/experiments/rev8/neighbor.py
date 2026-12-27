"""Post hoc ambiguity check at the maximum direct-map discrepancy.
Run with local factor files or a working extraction after native state regeneration.
The ratios describe squared vector differences, not relative map errors."""
from pathlib import Path
import re,hashlib,json,sys,numpy as np
names=['batch','oa','explicit']
fold=Path(sys.argv[1] if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'diagnostics/cfd')
text=(Path(__file__).resolve().parent.parent/'rev6/ranktest/rank_curve.py').read_text()
def load(x,i):
 p=fold/(x+'.bin')
 assert hashlib.sha256(p.read_bytes()).hexdigest()==re.findall(r"'([a-f0-9]{64})'",text)[i]
 arr=np.fromfile(p,dtype='<f8')
 s=arr[:200];U=arr[200:-40000].reshape(200,5700).T;W=arr[-40000:].reshape(200,200).T
 return s,U,W
ref=load('batch',0);d={}
for j,name in enumerate(names[1:],1):
 state=load(name,j)
 sign=np.sign(np.sum(ref[1]*state[1],axis=0))
 for h,k in enumerate(['U','W'],1):
  A=state[h]*sign;B=ref[h]
  for i,l in [(127,128),(128,127)]:
   v=A[:,i]-B[:,i];unit=B[:,l]/np.linalg.norm(B[:,l]);norm=np.linalg.norm(v)
   d[f'{name}_{k}_{i+1}']=[norm,float(unit@v),float((unit@v/norm)**2)]
print(json.dumps(d,indent=1))
