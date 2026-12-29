"""Reconstruct both direct and dual pressure curves for the cylinder in Table 11 and Supplementary Section S4."""
from pathlib import Path as P
import sys,os,subprocess as sp,hashlib,shutil
if len(sys.argv)!=4 or not __debug__:raise SystemExit('python3 -B wake_check.py ARCHIVE WAKE_MAT NEW_OUTPUT')
root=P(__file__).resolve().parent
repo,source,out=[P(arg).resolve() for arg in sys.argv[1:]]
assert hashlib.sha256(source.read_bytes()).hexdigest()=='99d9e1f9da7d2dff113ff2723373237b455e2de6c6747ac681846fe86fbba3d0'
if out.exists() or repo in out.parents or root in out.parents:raise ValueError('Use a new output directory outside the source and input directories')
out.mkdir(parents=True)
os.environ.update(OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1',HOMEBREW_NO_AUTO_UPDATE='1')
import numpy as np
from scipy.io import loadmat
raw=loadmat(source,variable_names=['X_star','U_star'])
vel=raw['U_star'][raw['X_star'][:,0]<=5]
np.ascontiguousarray(vel.transpose(2,1,0),dtype='<f8').tofile(out/'X.bin')
def go(src,*args):
 sp.run([sys.executable,'-Bu',root/src,*args],cwd=out,check=True)
go('wake_input.py',source)
go('factors/run.py',repo,'X.bin','200','factors')
for name in ('oa','batch','explicit','cgs'):
 shutil.copyfile(out/'factors'/(name+'.bin'),out/(name+'.bin'))
go('../eigen.py','X.bin')
go('response.py','200')
go('metrics.py')
for f in sorted((root/'wake_records').glob('*.csv')):
 assert f.read_bytes()==(out/f.name).read_bytes(),f.name
 print('Verified',f.name)
