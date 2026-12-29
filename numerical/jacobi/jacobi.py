"""Replay the optional Jacobi comparison. Use a new output directory."""
import os, sys, shutil, tempfile, hashlib, subprocess as sp
from pathlib import Path
if not __debug__: raise RuntimeError('Python assertions are required.')
if len(sys.argv)!=4: raise SystemExit('Usage: python3 -Bu jacobi.py ARCHIVE WAKE_MAT NEW_OUTPUT')
root=Path(__file__).resolve().parent
repo,wake,out=[Path(x).resolve() for x in sys.argv[1:]]
if out.exists() or repo in out.parents:raise ValueError('Specify a new directory outside the input archive.')
for k in ('REPLAY_DENSE','UNCOMPRESSED','POD_CORE_RECORD','PYTHONOPTIMIZE'):os.environ.pop(k,None)
os.environ.update(OMP_NUM_THREADS='1',OMP_THREAD_LIMIT='1',VECLIB_MAXIMUM_THREADS='1',
                  OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',HOMEBREW_NO_AUTO_UPDATE='1',
                  WAKE=str(wake),PYTHON=sys.executable,PYTHONDONTWRITEBYTECODE='1')
sys.dont_write_bytecode=True
sys.path.insert(0,str(repo))
import regenerate_cfd as src
import numpy as np
from scipy.io import loadmat
assert Path(src.__file__).resolve()==repo/'regenerate_cfd.py'
assert src._sha(wake)==src.MAT_SHA=='99d9e1f9da7d2dff113ff2723373237b455e2de6c6747ac681846fe86fbba3d0'
out.mkdir(parents=True)
with tempfile.TemporaryDirectory(dir=out) as tmpdir:
 tmp=Path(tmpdir)
 os.environ.update(TMPDIR=tmpdir,CLANG_MODULE_CACHE_PATH=str(tmp/'cache'))
 cm=src._stage(repo/'reproduction',tmp,wake)
 c=cm/'diagnostics/cfd'; x=cm/'cross/inputs/C.bin'
 sp.run(['bash','run.sh'],cwd=c,check=True)
 raw=loadmat(wake,variable_names=['X_star','p_star'])
 p=raw['p_star'][raw['X_star'][:,0]<=5].copy(order='F')
 p-=p.mean(axis=0);p-=p.mean(axis=1,keepdims=True)
 assert hashlib.sha256(p.T.tobytes()).hexdigest()=='07ec989edf777170a59df45141361e7ae2646a93b99fc72cfd39913321d4024a'
 np.savez(c/'wake.npz',p_fluct=p.T,raw=np.fromfile(x,dtype='<f8').reshape(200,-1))
 ref=tmp/'reference'
 ref.mkdir()
 sp.run([sys.executable,root/'eigen.py',x],cwd=ref,check=True)
 sp.run([sys.executable,root/'scan.py',c,x],cwd=ref,check=True)
 sp.run([sys.executable,root/'jacobi_check.py',c,x],cwd=ref,check=True)
 shutil.copyfile(ref/'jacobi.csv',out/'jacobi.csv')
 a=np.genfromtxt(out/'jacobi.csv',names=True,delimiter=',')
 b=np.genfromtxt(root/'data/jacobi.csv',names=True,delimiter=',')
 for k in a.dtype.names:np.testing.assert_allclose(a[k],b[k],rtol=1e-8,atol=1e-22,equal_nan=True)
 print('Verified 200 Jacobi comparisons')
