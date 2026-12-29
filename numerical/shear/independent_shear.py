"""Check all 800 shear map errors with GMP products and largest eigenvalues.
Run python3 -B independent_shear.py SHEAR_RESULTS NEW_CSV on macOS.
Use the factors and unrounded reference coefficients from the shear replay.
"""
from pathlib import Path
import csv, os, subprocess as sp, sys, tempfile
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.linalg import eigh

def paired(a,b):
    return np.stack((a,b),axis=-1).reshape(len(a),-1)

def norms(y,z,step):
    g=y.T@y
    r=np.linalg.qr(z,mode='r')
    values=[]
    for j in range(step,r.shape[1]+1,step):
        b=r[:j,:j]
        h=b@g[:j,:j]@b.T
        value=eigh(h,subset_by_index=(j-1,j-1),eigvals_only=True)[0]
        assert value>0.
        values.append(value**.5)
    return np.array(values)

def quantized(w,s):
    a,b=float(w).as_integer_ratio()
    c,d=float(s).as_integer_ratio()
    q,r=divmod((a*d)<<180,b*c)
    return q+int(2*r>b*c or (2*r==b*c and q%2!=0))

def run(work,ref,output):
    def prefix(*args):
        return sp.check_output(args,text=True).strip()
    g=prefix('brew','--prefix','gmp')
    m=prefix('brew','--prefix','mpfr')
    sdk=prefix('xcrun','--show-sdk-path')
    exe=work/'exact_gmp'
    src=Path(__file__).resolve().parents[1]/'independent/exact_gmp.cpp'
    sp.run(['clang++','-isystem',sdk+'/usr/include/c++/v1','-O3','-std=c++17','-I'+g+'/include','-I'+m+'/include',src,'-L'+g+'/lib','-L'+m+'/lib','-lgmp','-lmpfr','-o',exe],check=True)
    def multiply(key,k):
        a=np.fromfile(ref/(key+'.bin'),'<f8').reshape(200,-1).T
        bits=max(0,53-int(np.frexp(a[a!=0])[1].min()))
        x=np.ldexp(a,bits)
        assert np.array_equal(x,np.rint(x))
        file=work/(key+'.raw')
        a.copy(order='C').tofile(file)
        payload='\n'.join(map(str,k.T.ravel())).encode()
        v=sp.check_output([exe,str(len(a)),str(bits),file],input=payload)
        return np.frombuffer(v,'<f8').reshape(2,len(a),200)
    k0=np.array([[int(t) for t in row.split()] for row in (ref/'coefficients.txt').read_text().splitlines()],dtype=object)
    u0,ulo=multiply('X',k0)
    f0,_=multiply('P',k0)
    assert np.array_equal(u0,np.load(ref/'high.npz')['U'])
    den=norms(f0,u0,1)
    errors=np.genfromtxt(ref/'curves.csv',names=True,delimiter=',')
    rows=[]
    for key,name in [('batch','batch'),('oa','oa'),('H','explicit'),('cgs','cgs')]:
        a=np.fromfile(ref/(name+'.bin'),'<f8')
        s,u,w=a[:200],a[200:-40000].reshape(200,-1).T,a[-40000:].reshape(200,200).T
        sign=np.sign(np.sum(u*u0,axis=0))
        assert sign.all()
        u,w=u*sign,w*sign
        k=np.array([[quantized(v,s[j]) for j,v in enumerate(row)] for row in w],dtype=object)
        df,_=multiply('P',k-k0)
        du=(u-u0)-ulo
        t=np.linalg.norm(du,axis=0)
        assert np.min(t)>0
        # F0 dU^T + dF U^T, with unit column scaling on the right.
        val=norms(paired(f0*t,df),paired(du/t,u),2)/den
        dif=np.abs(val/errors[key]-1)
        print(key,'max relative difference',max(dif),'at rank',dif.argmax()+1,flush=True)
        rows.extend((key,j+1,x,errors[key][j],dif[j]) for j,x in enumerate(val))
    with output.open('x') as f:
        writer=csv.writer(f)
        writer.writerow(['method','rank','alternative','primary','relative_difference'])
        writer.writerows(rows)
    print('Overall',max(v[-1] for v in rows),'over',len(rows),'values')

if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        run(Path(tmp),Path(sys.argv[1]),Path(sys.argv[2]))
