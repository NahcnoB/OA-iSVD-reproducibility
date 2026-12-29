"""Replay the cylinder pressure response comparisons. Use a new output directory."""
import os, sys, shutil, tempfile, hashlib, subprocess as sp
from pathlib import Path
if not __debug__: raise RuntimeError('Python assertions are required.')
if len(sys.argv)!=4: raise SystemExit('Usage: python3 -Bu run.py ARCHIVE WAKE_MAT NEW_OUTPUT')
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
 run=tmp/'run'
 for d in ('data','control','independent'):(run/d).mkdir(parents=True)
 for folder in ('.','control','independent'):
  for f in (root/folder).iterdir():
   if f.suffix in ('.py','.sh','.cc','.cpp') and f.name!='run.py':
    shutil.copyfile(f,run/folder/f.name)
 def go(wd,*args):
  print('Running',Path(args[0]).name,Path(args[1]).name,flush=True)
  sp.run(args,cwd=run/wd,check=True)
 def py(wd,script,*args):go(wd,sys.executable,script,*args)
 ctrl=run/'control';ref=run/'data';ind='independent'
 py('data','../eigen.py',x)
 py('data','../scan.py',c,x)
 py('data','../pressure.py',c,x)
 def path(*args):return sp.check_output(args,text=True).strip()
 sdk=path('xcrun','--show-sdk-path')
 gmp=path('brew','--prefix','gmp')
 mpfr=path('brew','--prefix','mpfr')
 go(ind,'clang++','-isystem',sdk+'/usr/include/c++/v1','-O3','-std=c++17','-I'+gmp+'/include','-I'+mpfr+'/include','exact_gmp.cpp','-L'+gmp+'/lib','-L'+mpfr+'/lib','-lgmp','-lmpfr','-o','exact_gmp')
 py(ind,'products.py',c)
 for n in ('audit','pair','projections','split'):py(ind,n+'.py')
 go('control','bash','reproduce.sh',c,ref,repo,wake,x)
 go('control','bash','cut.sh',repo/'reproduction/work/experiments/cross',x,c)
 for s in ('basis_again','adjacent'):py('control',s+'.py',c,ref)
 for name,folder in [('extra',ctrl),('redone',ctrl),('reorder',ctrl/'permuted'),('cuts',ctrl)]:
  py('data','../'+name+'.py',c,x,folder)
 py('control','cross_check.py')
 for s in ('angles','orders','quantify'):py('.',s+'.py')
 records=[]
 for folder in ('.','data','independent','control'):
  for f in sorted((run/folder).iterdir()):
   if f.suffix in ('.json','.csv','.sha256'):
    rel=f.relative_to(run)
    (out/rel).parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(f,out/rel)
    records.append(rel)
 expected=[f.relative_to(root) for folder in ('.','data','independent','control')
           for f in (root/folder).iterdir() if f.suffix in ('.json','.csv','.sha256')]
 assert set(records)==set(expected),set(records)^set(expected)
 diff=[str(rel) for rel in records if (out/rel).read_bytes()!=(root/rel).read_bytes()]
 print('Regenerated',len(records),'records. Matches',len(records)-len(diff))
 if diff:raise RuntimeError('Nonidentical records: '+', '.join(diff))
 py('data','../pressure_fields.py',ref,wake,out/'pressure_fields.npz')
