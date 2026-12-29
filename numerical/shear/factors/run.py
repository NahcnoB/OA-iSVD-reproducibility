"""Replay the archived SVD factors, not a benchmark. Run with Python 3.10+ on Apple Silicon."""
import os,sys,subprocess as sp,hashlib,ctypes as ct,json,tempfile,csv
from pathlib import Path
from collections import Counter
for k in ('REPLAY_DENSE','UNCOMPRESSED','POD_CORE_RECORD'):os.environ.pop(k,None)
os.environ.update(OMP_NUM_THREADS='1',OMP_THREAD_LIMIT='1',VECLIB_MAXIMUM_THREADS='1',
                  OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',HOMEBREW_NO_AUTO_UPDATE='1')
import numpy as np

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def cgs(lib,x,out):
    # Same C++ routine, Accelerate DGESDD and NumPy expansion as in the CGS2 control.
    m,n=x.shape
    q=x.copy(order='F')
    r=np.zeros((n,n),order='F')
    ptr=lambda y:ct.c_void_p(y.ctypes.data)
    if lib.cgs2(ptr(q),m,n,ptr(r)):raise ValueError('CGS2 breakdown')
    z=np.empty_like(r);s=np.empty(n);vt=np.empty_like(r)
    code=lib.run_svd(ptr(r),n,n,ptr(z),ptr(s),ptr(vt),0)
    if code: raise ValueError('CGS2 DGESDD info='+str(code))
    with (out/'cgs.bin').open('wb') as f:
        for field in (s,(q@z).T,vt):np.asarray(field,dtype='<f8').tofile(f)

def run(repo,velocity,n,out):
    root=Path(__file__).resolve().parent
    if not (33<=n<=200):raise ValueError('Use 33..200 columns of schedule 1')
    if out.exists():raise ValueError('Use an unused output directory')
    repo=repo/'reproduction/work/experiments'
    for f,h in json.loads((root/'headers.json').read_text()).items():
        if sha(repo/f)!=h:raise ValueError('Archive changed: '+f)
    x=np.fromfile(velocity,dtype='<f8').reshape(n,-1).T
    m=len(x)
    if m<n or m*n*8!=velocity.stat().st_size or not np.isfinite(x).all():
        raise ValueError('Expected finite column-major binary64 data and rows >= columns')
    out.mkdir(parents=True)
    def path(*args):return sp.check_output(args,text=True).strip()
    sdk=path('xcrun','--show-sdk-path');omp=path('brew','--prefix','libomp')
    base=['clang++','-isystem',sdk+'/usr/include/c++/v1','-O3','-ffp-contract=off',
          '-std=c++17','-Wno-deprecated-declarations']
    inc=repo/'cross'
    with tempfile.TemporaryDirectory(dir=out) as folder:
        tmp=Path(folder)
        src=(repo/'diagnostics/cfd/extract.cpp').read_text().split('int main(')[0]
        (tmp/'extract.cpp').write_text(src+(root/'driver.inc').read_text())
        (tmp/'input.bin').symlink_to(velocity)
        env=os.environ.copy()
        env.update(CLANG_MODULE_CACHE_PATH=str(tmp/'cache'))
        sp.run(base+['-Xpreprocessor','-fopenmp','-I'+omp+'/include','-DWITH_GPU','-x','objective-c++',
               '-fobjc-arc','-framework','Metal','-framework','MetalPerformanceShaders','-framework',
               'Foundation','-I'+str(inc),'-I'+str(inc/'build'),'extract.cpp','-L'+omp+'/lib','-lomp',
               '-framework','Accelerate','-DFAIR','-o','extract'],cwd=tmp,check=True,env=env)
        sp.run([tmp/'extract',tmp/'input.bin',str(m),str(n)],cwd=out,check=True,env=env)
        sp.run(base+['-dynamiclib',root/'apple.cc','-framework','Accelerate','-o','apple.dylib'],
               cwd=tmp,check=True,env=env)
        cgs(ct.CDLL(str(tmp/'apple.dylib')),x,out)
    result=dict(shape=[m,n],seed=1226,n0=32,velocity_sha256=sha(velocity),factor_sha256={},paths={})
    for name in ('batch','oa','explicit','cgs'):
        f=out/(name+'.bin')
        buf=np.fromfile(f,'<f8')
        if len(buf)!=n+n*m+n*n or not np.isfinite(buf).all() or not (buf[:n]>0).all() or (np.diff(buf[:n])>0).any():
            raise ValueError('Invalid factor '+name)
        result['factor_sha256'][name]=sha(f)
    with (out/'trace.csv').open() as f:trace=list(csv.DictReader(f))
    for method in ('oa','explicit'):
        rows=[r for r in trace if r['method']==method]
        result['paths'][method]={'routes':dict(Counter(r['actual'] for r in rows)),
            'requests':sum(int(r['requested']) for r in rows),
            **{key:[int(r['n']) for r in rows if int(r[key])] for key in ('changes','repairs','root_retry','dense_core')}}
    (out/'factors.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result))
if __name__=='__main__':
    if len(sys.argv)!=5:raise SystemExit('Usage: python3 -B run.py ARCHIVE X.bin n OUT')
    run(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve(),int(sys.argv[3]),Path(sys.argv[4]).resolve())
