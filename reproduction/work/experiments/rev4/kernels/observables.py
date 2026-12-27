"""Operator-norm gain and attained pressure fraction at the last forced output."""
import numpy as np,os,csv
from pathlib import Path
from numpy.linalg import norm
os.chdir(Path(__file__).resolve().parent)
b=Path('../../diagnostics/cfd')
assert b.is_dir()
P=np.load(b/'wake.npz')['p_fluct'].reshape(200,-1).T
op=lambda x:norm(x,2)
rows=[]
for k in ('structured','uncompressed','dense'):
 f=np.load(k+'_last.npz')
 G=sum(f[x]for x in f.files)
 a=np.fromfile(k+'_state.bin','<f8')
 s=a[:200];W=a[-40000:].reshape(200,200,order='F')
 T=np.linalg.solve(W.T,G)/s
 chi=s[0]*op(T-T.mean(axis=0))
 actual=s[0]*op(P@T)/op(P)
 z=dict(method=k,gain=chi,pressure=actual,attained=actual/chi)
 assert 0<actual<=chi
 rows.append(z);print(k,chi,actual,actual/chi)
with open('observables.csv','w')as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
