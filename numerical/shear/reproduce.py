"""Run in a new output directory. Input must be a local path or the literal --download."""
from pathlib import Path as P
import os,shutil,subprocess as sp,sys,hashlib,json
if len(sys.argv)!=4 or not __debug__:raise SystemExit('python3 -Bu reproduce.py ARCHIVE SHEAR_H5_OR_--download NEW_OUTPUT')
root=P(__file__).resolve().parent
repo=P(sys.argv[1]).resolve()
source=sys.argv[2] if sys.argv[2]=='--download' else str(P(sys.argv[2]).resolve())
out=P(sys.argv[3]).resolve()
if out.exists() or repo in out.parents or root in out.parents:raise ValueError('Use a new output directory outside the source and input directories')
out.mkdir(parents=True)
os.environ.update(OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1',HOMEBREW_NO_AUTO_UPDATE='1')
def go(src,*args):
 print('Running',src,flush=True)
 sp.run([sys.executable,'-Bu',root/src,*args],cwd=out,check=True)
go('extract.py',source)
go('factors/run.py',repo,'X.bin','200','factors')
for name in ('oa','batch','explicit','cgs'):
 shutil.copyfile(out/'factors'/(name+'.bin'),out/(name+'.bin'))
go('eigen.py')
go('response.py','200')
go('control.py')
go('metrics.py')
go('prefix/run.py','X.bin','factors/spectra.csv','prefix','high.npz','cgs.bin')
go('audit.py',out)
sp.run([sys.executable,'-Bu',root/'shear.py',out],cwd=out,check=True)
files=[f.relative_to(root/'records') for f in sorted((root/'records').rglob('*')) if f.is_file()]
diff=[str(f) for f in files if (root/'records'/f).read_bytes()!=(out/f).read_bytes()]
print('Records regenerated:',len(files),'identical:',len(files)-len(diff))
if diff:raise AssertionError('Differences from the recorded environment: '+','.join(diff))
