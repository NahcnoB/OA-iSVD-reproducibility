"""Exploratory pressure ranks at n=200. Run in this folder using
source ../../env.sh && python3 -B rank_curve.py > run.log 2> cores.csv
Inputs are read-only. No trajectory refitted, no clock/throughput claim.
"""
import os, sys, ctypes, csv, hashlib
from pathlib import Path
for var in ('VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS',
            'OMP_THREAD_LIMIT','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[var]='1'
os.environ.pop('POD_CORE_RECORD',None)
os.chdir(Path(__file__).resolve().parent)
targets=(.1,.01,.001,.0001)
print("pressure relative Frobenius sensitivity targets",targets,flush=True)
mac=sys.platform=='darwin'
if mac:
    assert ctypes.CDLL(None).pthread_set_qos_class_self_np(33,0)==0
    mon=ctypes.CDLL(str(Path('../../rev4/pressure/tmp/monitor.dylib').resolve()))
    mon.begin_check.restype=None
    mon.end_check.restype=ctypes.c_int
import numpy as np
import scipy as sp
from scipy.io import loadmat
from scipy.linalg import solve, qr, eigh
from numpy.linalg import norm
print(sys.version.split()[0],np.__version__,sp.__version__,flush=True)
def monitored(tag,fn):
    for rep in range(1,11):
        if mac: mon.begin_check()
        answer=fn()
        if not mac or mon.end_check():
            print('accepted' if mac else 'no counters',tag,rep,flush=True)
            return answer
    raise RuntimeError('P-core counter mismatch '+tag)

b=Path('../../diagnostics/cfd')
def checked(path,sha):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha,path
    return path
names={'batch':'batch','OA':'oa','H':'explicit','forced_R':'forced'}
hashes=['c76ad8f9bdd272e0b77db20c2892f0ca26211474bef184c62f0015854eed2553',
        'c763177a0cb0634bad6f84c9534b10f2bfbb45bddae63e3f6a4b924d307edb5a',
        'f1686ca7a3ecea87bf3712e1a0cab2403be3eb5fc8f8f500b462b8d8be56f9be',
        '1919c98833300a574e6d95f26acb19b6b518f80c9f4dfc4cb3b599e90ab0390b']
n=200
def load():
    mat=loadmat(checked(Path(os.environ['WAKE']),
      '99d9e1f9da7d2dff113ff2723373237b455e2de6c6747ac681846fe86fbba3d0'))
    ix=mat['X_star'][:,0]<=5
    X=mat['U_star'][ix].transpose(1,0,2).reshape(5700,n).copy(order='F')
    p=mat['p_star'][ix].copy(order='F')
    p-=p.mean(axis=0)
    p-=p.mean(axis=1,keepdims=True)
    f=np.load(b/'wake.npz')
    assert np.array_equal(X,f['raw'].reshape(n,-1).T)
    assert np.array_equal(p,f['p_fluct'].reshape(n,-1).T)
    assert (b/'forced.bin').read_bytes()==Path('../../rev4/kernels/structured_state.bin').read_bytes()
    arr={}
    for (key,alias),sha in zip(names.items(),hashes):
        z=np.fromfile(checked(b/(alias+'.bin'),sha),'<f8')
        s=z[:n];u=z[n:-n*n].reshape(n,5700).T;w=z[-n*n:].reshape(n,n).T
        if key=='batch': base=u
        sign=np.sign((u*base).sum(axis=0))
        u=u*sign; w=w*sign
        assert np.array_equal(w,f[alias+'_W'])
        assert norm((u*s)@w.T-X)/norm(X)<1.e-12
        arr[key]=(s,u,w)
    assert all(np.array_equal(arr['H'][i],arr['forced_R'][i]) for i in (0,1))
    return p,arr
P,states=monitored('input',load)
s0,U0,W0=states['batch']
def QR(A):
    return qr(A,mode='r',check_finite=False)[0][:A.shape[1]]
def op(A):
    # top singular value only, from the smaller self-product of A itself.
    gram=A@A.T if len(A)<=A.shape[1] else A.T@A
    k=len(gram)-1
    return np.sqrt(eigh(gram,lower=True,check_finite=False,eigvals_only=True,
                        subset_by_index=(k,k))[0])
def compensated_gram(w):
    # Dekker product split and compensated sum, with the -I included before summing.
    t=(2.**27+1)*w
    h=t-(t-w);l=w-h
    acc=-np.eye(n);tail=np.zeros_like(acc)
    for x,a,b0 in zip(w,h,l):
        prod=np.outer(x,x)
        err=((np.outer(a,a)-prod)+np.outer(a,b0)+np.outer(b0,a))+np.outer(b0,b0)
        y=acc+prod
        z=y-acc
        tail+=((acc-(y-z))+(prod-z))+err
        acc=y
    return acc+tail

# QR reductions preserve the norms. Compute small differences before projections.
rp,pn,ps,F0=monitored('pressure QR',lambda:(QR(P),norm(P),op(P),(P@W0)/s0))
def baseline():
    qf=QR(F0);qu=QR(U0)
    return np.array([op(qf[:r,:r]@qu[:r,:r].T) for r in range(1,n+1)])
den=monitored('batch denominators',baseline)
def curves(key):
    s,U,W=states[key]
    def init():
        G=compensated_gram(W)
        assert norm(G-(W.T@W-np.eye(n)))<2e-14
        T=solve(W.T,G,check_finite=False)
        # Eq. 46: shift before taking first r columns. No separate fit on r.
        assert norm(W-T-solve(W.T,np.eye(n),check_finite=False))<1e-13
        # F-F0 = P(W-W0)/s + F0 (s0-s)/s. Compute stable product on original P.
        dF=(P@(W-W0))/s + F0*((s0-s)/s)
        F=(P@W)/s
        shift=(P@T)/s
        # The map gap is dF U0^T + F (U-U0)^T. Compress independently
        # by thin QR for each map, preserving small terms in cancellation.
        dU=U-U0; scale=max(norm(dU)/norm(U0),1e-15)
        uf=QR(np.column_stack((U0,dU/scale)))
        df=QR(np.column_stack((dF,F*scale)))
        xf=QR(np.column_stack((dF-shift,(F-shift)*scale)))
        sh=QR(shift); ur=QR(U)
        return G,T,df,xf,uf,sh,ur,rp@W,rp@(W-T)
    G,T,df,xf,uf,sh,ur,direct,dual=monitored(key+' prep',init)
    print('Gram',key,norm(G))
    def calc(start,end):
        rows=[]
        for r in range(start,end+1):
            ii=np.r_[0:r,n:n+r]
            def gap(a):return op(a[:n+r,ii]@uf[:n+r,ii].T)/den[r-1]
            def res(a):return norm(rp-a[:,:r]@W[:,:r].T)/pn
            rows.append(dict(method=key,r=r,res_direct=res(direct),res_dual=res(dual),
                map_direct=gap(df) if key!='batch' else 0.,map_dual=gap(xf),
                map_direct_dual=op(sh[:r,:r]@ur[:r,:r].T)/den[r-1],
                chi_pressure=s[0]*op(sh[:r,:r])/ps))
        return rows
    rows=[]
    for j in range(1,n+1,20):
        rows+=monitored(key+' '+str(j),lambda:calc(j,j+19))
    def verify():
        # Compare selected ranks against unreduced fields and SVD of the reduced map.
        ranks={1,6,20,24,32,114,127,128,129,163,n}|{next(x['r'] for x in rows if x['res_direct']<=t) for t in targets}
        Tcheck=solve(W.T,np.eye(n),check_finite=False)
        for r in sorted(ranks):
            item=rows[r-1]
            for col,B in [('res_direct',W),('res_dual',Tcheck)]:
                a=norm(P-(P@B[:,:r])@W[:,:r].T)/pn
                assert abs(a-item[col])<6.e-15,(key,col,r,a,item[col])
            ii=np.r_[0:r,n:n+r]
            for col,A in [('map_direct',df),('map_dual',xf)]:
                value=norm(A[:,ii]@uf[:,ii].T,2)/den[r-1]
                assert np.isclose(value,item[col],rtol=2e-12,atol=1e-24),(key,col,r,value,item[col])
            assert abs(item['map_direct']-item['map_dual']) <= item['map_direct_dual']+2e-22+2e-12*item['map_direct']
        print(key,'crossings',[[next(x['r'] for x in rows if x[col]<=t) for t in targets] for col in ('res_direct','res_dual')])
        print('r 6',rows[5]);print('r 200',rows[-1])
    monitored(key+' verification',verify)
    return rows
results=[row for key in names for row in curves(key)]
assert len(results)==800
def audit():
    g=(s0[:-1]-s0[1:])/s0[:-1]
    print("minimum relative gap after batch rank",np.argmin(g)+1,g.min())
    for method in names:
        rec=[v for v in results if v["method"]==method]
        for field in ("map_direct","map_dual","map_direct_dual"):
            print(method,field,"max r<=20",max((v[field],v["r"]) for v in rec[:20]),"max",max((v[field],v["r"]) for v in rec))
            # descriptive thresholds inspected after computation
            for tol in (1e-8,1e-6):
                bad=[v["r"] for v in rec if v[field]>tol]
                if bad: print('exceeds',tol,'first,last,count',bad[0],bad[-1],len(bad))
    for stop in (20,199,200):
        print("max residual difference to batch through rank",stop,max(abs(v[field]-results[v["r"]-1]["res_direct"]) for v in results if v["r"]<=stop for field in ("res_direct","res_dual")))
monitored("summary",audit)
assert abs(results[-1]['map_direct']/9.27220437744e-6-1)<2.e-4
assert abs(results[-1]['chi_pressure']/0.001860328985694176-1)<5.e-12
with open('rank_curve.csv','w',newline='') as handle:
    w=csv.DictWriter(handle,fieldnames=results[0])
    w.writeheader();w.writerows(results)
