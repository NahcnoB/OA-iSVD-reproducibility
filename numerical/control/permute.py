"""Recompute all three methods on identical row permutations. No chronology is altered."""
from pathlib import Path
import os,subprocess as sp,tempfile,sys,hashlib
from control import *
repo=Path(sys.argv[3])
wake=Path(sys.argv[4])
wake=wake.resolve();repo=repo.resolve()
sys.path.insert(0,str(repo))
import regenerate_cfd as src
assert src._sha(wake)==src.MAT_SHA
env=dict(os.environ,WAKE=str(wake),PYTHON=sys.executable,HOMEBREW_NO_AUTO_UPDATE='1')
for k in ['POD_CORE_RECORD','PYTHONOPTIMIZE','UNCOMPRESSED','REPLAY_DENSE']:env.pop(k,None)
dest=Path('permuted');dest.mkdir(exist_ok=True)
hashes={}
with tempfile.TemporaryDirectory(dir=Path.cwd()) as td:
 env.update(TMPDIR=td,CLANG_MODULE_CACHE_PATH=str(Path(td)/'cache'))
 cm=src._stage(repo/'reproduction',Path(td),wake)
 base=cm/'diagnostics/cfd'
 sp.run(['bash','run.sh'],cwd=base,env=env,check=True)
 original=Path(sys.argv[1])
 for method in ('oa','batch','explicit'):
  assert src._sha(base/(method+'.bin'))==src._sha(original/(method+'.bin'))
 print('original three factor files verified byte-for-byte')
 for k in range(8):
  i=np.random.default_rng(1226+k).permutation(len(X));inv=np.argsort(i)
  np.asarray(X[i,:].T,dtype='<f8',order='C').tofile(cm/'cross/inputs/C.bin')
  sp.run(['./extract','../../cross/inputs/C.bin'],cwd=base,env=env,check=True,stdout=sp.DEVNULL)
  for label,name in [('batch','batch'),('OA','oa'),('H','explicit')]:
   u,s,w=stored(name,base);u=u[inv,:]
   p=dest/f'{k}_{label}.bin'
   with p.open('wb') as g:
    for a in [s,u.T,w.T]:np.asarray(a,dtype='<f8').tofile(g)
   hashes[p]=src._sha(p)
   compare(f'{k}_{label}',(u,s,w),outfile='permutations.csv')
   if name=='batch':
    r=next(r for r in csv.DictReader(open('controls.csv')) if r['name']==f'random_rows_{k}')
    assert all(abs(float(r['e'+str(idx)])/rows[-1]['e'+str(idx)]-1)<1e-9 for idx in ranks)
Path('permuted.sha256').write_text(''.join(h+'  '+str(p)+'\n' for p,h in hashes.items()))
