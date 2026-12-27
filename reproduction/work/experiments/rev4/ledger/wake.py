from pathlib import Path
import numpy as np,os
from numpy.linalg import norm
os.chdir(Path(__file__).resolve().parent)
b=Path('../../diagnostics/cfd')
assert b.is_dir()
f=np.load(b/'wake.npz')
g=np.load('last.npz')
def read(name):
 z=np.fromfile(b/(name+'.bin'),'<f8')
 return z[:200],z[200:-40000].reshape(5700,200,order='F'),z[-40000:].reshape(200,200,order='F')
_,U0,_=read('batch')
s,U,W=read('forced')
sg=np.sign((U*U0).sum(axis=0));U=U*sg;W=W*sg
P=f['p_fluct'].reshape(200,-1).T
assert np.array_equal(W,f['forced_W'])
j=113
def eval_field(G):
 A=G[:,j]*sg*sg[j]/s[j]
 return (U@(s*A))[2850:].reshape(50,57), (P@np.linalg.solve(W.T,A)).reshape(50,57)
G=sum(g[k] for k in g.files)
print('Gram closure after alignment',norm(G*sg[:,None]*sg-f['forced_G'])/norm(G))
assert norm(G*sg[:,None]*sg-f['forced_G'])/norm(G)<5e-12
v=f['forced_E114'][1]
p=f['forced_fluct_p114']-f['batch_fluct_p114']
cv,cp=eval_field(G)
jv,jp=eval_field(g['J'])
for key,m,y,x in [('V',v,cv,jv),('P',p,cp,jp)]:
 print(key,'full G, J, mismatch, J alignment',norm(y-m)/norm(m),norm(x-m)/norm(m),norm(x-y)/norm(y),np.sum(x*m)/norm(m)**2)
 for t in (m,x,m-x):print('range',t.min()*1e6,t.max()*1e6)
print('signed entry ratios',g['J'][1,j]/G[1,j])
np.savez('../plots/terms.npz',x=f['x'],y=f['y'],V=np.stack((v,jv,v-jv))*1e6,P=np.stack((p,jp,p-jp))*1e6)
