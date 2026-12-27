from pathlib import Path
import numpy as np,csv,os,sys,ctypes
from numpy.linalg import norm
os.chdir(Path(__file__).resolve().parent)
if sys.platform=='darwin':assert ctypes.CDLL(None).pthread_set_qos_class_self_np(33,0)==0
b=Path('../../diagnostics/cfd')
assert b.is_dir()
f=np.load(b/'wake.npz')
def read(file):
 z=np.fromfile(file,'<f8')
 return z[:200],z[200:-40000].reshape(5700,200,order='F'),z[-40000:].reshape(200,200,order='F')
def delta(P,U,H,V):
 # Stable differences, using both the basis mismatch and the pressure mismatch.
 AQ=np.linalg.qr(np.column_stack((P-H,P)),mode='r')
 BQ=np.linalg.qr(np.column_stack((V,U-V)),mode='r')
 y=AQ@BQ.T
 return np.array([norm(y,2),norm(y)])
def mn(P,U):
 y=np.linalg.qr(P,mode='r')@np.linalg.qr(U,mode='r').T
 return np.array([norm(y,2),norm(y)])
s0,U0,W0=read(b/'batch.bin')
P=f['p_fluct'].reshape(200,-1).T
H=P@W0/s0
def tbl(name):return list(csv.DictReader(open(name+'.csv')))
rows=[]
for mode in ['structured','uncompressed','dense']:
 path=tbl(mode+'_trace')
 assert len(path)==168
 g=np.load(mode+'_last.npz')
 Z=sum(g[k] for k in g.files)
 s,U,W=read(mode+'_state.bin')
 assert np.allclose(norm(Z),float(path[-1]['delta']),atol=0,rtol=5e-13)
 if mode=='structured':
  for x,y in zip(path,tbl('../ledger/trace')):
   assert all(x[k]==y[k] for k in y)
  assert Path(mode+'_state.bin').read_bytes()==(b/'forced.bin').read_bytes()
 assert norm(W.T@W-np.eye(200)-Z)<2.e-14
 a=np.sign((U*U0).sum(axis=0))
 U=U*a;W=W*a
 def contrib(G):return P@np.linalg.solve(W.T,G*a[:,None]*a)/s
 J=contrib(g['J']);G=contrib(Z);F=P@W/s
 v=delta(F,U,H,U0);j=v/mn(H,U0)
 r=delta(F-J,U,H,U0)/v;r0=delta(F-G,U,H,U0)/v
 m=tbl(mode+'_ledger');c=tbl(mode+'_sources')
 hold=[t for t in c if t['term']=='J']
 assert len(hold)==168
 z=dict(solver=mode,lowP=sum(int(t['lowP'])for t in path),lowQ=sum(int(t['lowQ'])for t in path),fails=sum(float(t['delta'])>1.e-11 for t in path),first=next((int(t['n']) for t in path if float(t['delta'])>1.e-11),0),J_disagreement=sum((float(t['delta'])>1.e-11)!=(float(u['norm'])>1.e-11) for t,u in zip(path,hold)),dW=norm(Z),j_norm=norm(g['J']),j_Gram=norm(Z-g['J'])/norm(Z),closure=max(float(t['rel'])for t in m),peak_i=m[-1]['i'],peak_j=m[-1]['j'],map_rel=j[0],map_residual=r[0],map_residual_f=r[1],fullG_residual=r0[0],dual_diff=norm(G-J,2)/norm(G,2),unmatched=norm(F-H-J)/norm(F-H),except114=norm(np.delete(F-H-J,113,axis=1))/norm(np.delete(F-H,113,axis=1)))
 z['L_norm']=norm(g['L'])
 z['L_gram']=norm(Z-g['L'])/norm(Z)
 z['L_share']=mn(contrib(g['L']),U)[0]/v[0]
 z['J_share']=mn(J,U)[0]/v[0]
 z['svd_residual']=norm(U*s@W.T-f['raw'].reshape(200,-1).T)/norm(f['raw'])
 if mode!='structured':assert z['lowP']==z['lowQ']==0
 rows.append(z)
 print(mode,' '.join(f'{k}={float(w):.7g}' for k,w in list(z.items())[1:]))
with open('maps.csv','w')as o:
 w=csv.DictWriter(o,fieldnames=rows[0]);w.writeheader();w.writerows(rows)

