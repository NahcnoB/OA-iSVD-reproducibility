from pathlib import Path
from scipy.io import loadmat
import numpy as np,hashlib,csv,json
import os
src=Path(os.environ['WAKE'])
assert hashlib.sha256(src.read_bytes()).hexdigest()=='99d9e1f9da7d2dff113ff2723373237b455e2de6c6747ac681846fe86fbba3d0'
mat=loadmat(src); ij=mat['X_star'][:,0]<=5
X=mat['U_star'][ij,:,:].transpose(1,0,2).reshape(5700,200).copy(order='F')
P=mat['p_star'][ij,:].copy(order='F')
gx,gy=np.unique(mat['X_star'][ij,0]),np.unique(mat['X_star'][ij,1])
assert np.array_equal(np.array(np.meshgrid(gx,gy)).reshape(2,-1).T,mat['X_star'][ij,:])
assert X.T.tobytes()==Path('../../cross/inputs/C.bin').read_bytes()
assert Path('probe.log').read_text().splitlines()[:2]==['oa 6761940883168019641','forced 3056091652944771875']
t=mat['t'].ravel()
N,M=X.shape
def load(name):
 z=np.fromfile(name+'.bin',dtype='<f8')
 return z[:M],z[M:M+M*N].reshape(N,M,order='F'),z[M+M*N:].reshape(M,M,order='F')
def norm(x):return np.linalg.norm(x)
def vec(x):return np.linalg.norm(x,axis=0)
methods=('batch','oa','forced','explicit')
s0,U0,W0=load('batch')
print('first 8 singular values',s0[:8], 'mode 114',s0[113],s0[-1])
print('energies',np.cumsum(s0**2)[:6]/sum(s0**2), 'mode 114',s0[113]**2/sum(s0**2))
print('gaps 114',s0[112:115],(s0[112]-s0[113])/s0[113],(s0[113]-s0[114])/s0[113])
for met in methods:
 s,U,W=load(met)
 sign=np.sign((U*U0).sum(0));U=U*sign;W=W*sign
 G=W.T@W-np.eye(M)
 uv=X@W/s
 print(met,'Xerr,e_V,backproj max1-6,114,max,imax,rel114 p error to batch')
 print(*(f'{x:.6g}' for x in [norm((U*s)@W.T-X)/norm(X),norm(G),np.max(vec(uv-U)[:6]),vec(uv-U)[113],max(vec(uv-U)),np.argmax(vec(uv-U))+1,vec(P@W-P@W0)[113]/vec(P@W0)[113]]))
 print('114',*[f'{x:.6g}'for x in [vec(U-U0)[113],vec(W-W0)[113],vec(uv-U0)[113],G[1,113],G[1,113]*s[1]/s[113],(U[:,1]@(uv[:,113]-U[:,113]))]])
 print('6 POD relative deviation from batch',norm((U[:,:6]*s[:6])@W[:,:6].T-(U0[:,:6]*s0[:6])@W0[:,:6].T)/norm(X))
