"""Fetch the pinned public input only when the path is the literal --download."""
from pathlib import Path
import sys,hashlib,json,subprocess,tempfile
import h5py, numpy as np
url='https://huggingface.co/datasets/polymathic-ai/shear_flow/resolve/1bca59aef4f2167f1d07d875ace6ea8c646d7cce/data/test/shear_flow_Reynolds_1e4_Schmidt_1e0.hdf5'
digest='9a9be873a7802ed60c7733020967b4a02529b99ef06f98dfcfb3747478e2eac0'
def sha(p):
 with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def extract(path):
 assert sha(path)==digest
 def blocks(a):
  assert a.shape==(256,512) and a.dtype==np.float32 and np.isfinite(a).all()
  return np.ascontiguousarray(a,dtype='<f8').reshape(32,8,64,8).mean(axis=(1,3)).reshape(-1)
 with h5py.File(path,'r') as f:
  assert f.attrs['Reynolds']==10000 and f.attrs['Schmidt']==1
  t=f['dimensions/time'][...]
  assert np.allclose(t,np.arange(200)*.1,rtol=0,atol=1.e-10)
  vel=f['t1_fields/velocity'];prs=f['t0_fields/pressure']
  assert vel.shape==(4,200,256,512,2) and prs.shape==vel.shape[:-1]
  u=[];p=[]
  for i in range(200):
   v=vel[0,i]
   u.append(np.concatenate([blocks(v[:,:,j]) for j in (0,1)]))
   p.append(blocks(prs[0,i]))
 X=np.array(u,dtype='<f8');P=np.array(p,dtype='<f8')
 P-=P.mean(axis=1,keepdims=True);P-=P.mean(axis=0,keepdims=True)
 assert np.isfinite(X).all() and np.isfinite(P).all()
 X.tofile('X.bin'); P.tofile('P.bin')
 info=dict(url=url,hdf5_sha256=digest,trajectory_index=0,n=200,nx=256,ny=512,block=8,shape=[32,64],float_input=32,t0=t[0],t1=t[-1],max_step_error=float(np.abs(np.diff(t)-.1).max()),X=sha('X.bin'),P=sha('P.bin'),mean_p_space=float(np.abs(P.mean(axis=1)).max()),mean_p_time=float(np.abs(P.mean(axis=0)).max()))
 print(info);Path('input.json').write_text(json.dumps(info,indent=2)+'\n')
if __name__=='__main__':
 if sys.argv[1]=='--download':
  with tempfile.TemporaryDirectory() as tmp:
   path=Path(tmp)/'shear.h5'
   subprocess.run(['curl','--fail','--location','--retry','3',url,'-o',str(path)],check=True)
   extract(path)
 else:extract(sys.argv[1])
