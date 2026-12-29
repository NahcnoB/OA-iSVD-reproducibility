"""Independent checks of the additional record. Uses the original inputs and
stored high-precision eigenvectors (hi + low) but no production calculations.
Run under single-thread BLAS. No manipulation of production files.
"""
from pathlib import Path
import csv,hashlib,json
import numpy as np
from scipy.linalg import solve
from scipy.sparse.linalg import svds
from numpy.linalg import norm
import sys
root=Path(sys.argv[1]).resolve()
N=200
read=lambda file: np.fromfile(root/file,'<f8')
x,p=[read(f+'.bin').reshape(N,-1).T.copy() for f in ('X','P')]
info=json.loads((root/'input.json').read_text())
for label in ('X','P'):
    assert hashlib.sha256((root/(label+'.bin')).read_bytes()).hexdigest()==info[label]
h=np.load(root/'high.npz')
table=np.genfromtxt(root/'curves.csv',delimiter=',',names=True)
check=np.genfromtxt(root/'spectrum_control.csv',delimiter=',',names=True)
field=np.load(root/'fields.npz')
print('Input shapes:',x.shape,p.shape)
assert x.shape==(4096,200) and p.shape==(2048,200)
def scaled(a):
    # exact binary64 integer representation of a stored array
    b=max(0,53-int(np.frexp(a)[1].min()))
    z=np.ldexp(a,b)
    assert np.array_equal(z,np.rint(z))
    return np.frompyfunc(int,1,1)(z),b
def asfixed(hi,lo):
    # combine a high and low component with exact shifting
    i,b=scaled(hi)
    j,c=scaled(lo)
    return (i<<(max(b,c)-b)) + (j<<(max(b,c)-c)),max(b,c)
def gemm(a,b):
    # Signed radix-2^18 matrix convolution in blocks. Accumulate the dot
    # products by direct addition at their own scales. Different radix and
    # evaluation order from the primary code. Check several entries directly.
    def pieces(z):
        i=0
        zz=np.abs(z); sg=np.sign(z)
        while zz.any():
            yield i,((zz & ((1<<18)-1))*sg).astype('d')
            zz >>= 18
            i+=18
    zz=np.zeros((len(a),b.shape[1]),dtype=object)
    assert a.shape[1]*2**36<2**53
    bb=list(pieces(b))
    for i,u in pieces(a):
        for j,v in bb:
            z=u@v
            zz += (z.astype('int64').astype(object) << (i+j))
    for i,j in [(0,0),(-1,-1),(75,64),(-2,33)]:
        assert zz[i,j]==a[i]@b[:,j]
    return zz
def coef(w,we,s,se):
    # floor, 204 fractional bits. No reliance on primary coefficients.txt.
    return ((w<<(204+se)) // (s<<we))
def norm_top(A):
    # Form the entire response array explicitly and compute the dominant
    # singular value by Lanczos iteration, independently of the skinny QR.
    return float(svds(A,k=1,tol=1e-13,v0=np.linspace(.3,1,min(A.shape)),return_singular_vectors=False)[0])
def load(label):
    raw=read(label+'.bin')
    S=raw[:N];U=raw[N:-N*N].reshape(N,-1).T;W=raw[-N*N:].reshape(N,N).T
    orient=np.sign(np.sum(U*h['U'],axis=0))
    assert orient.all()
    return S,U*orient,W*orient
wi0,bw0=asfixed(h['W'],h['Wlo'])
si0,bs0=asfixed(h['s'],h['slo'])
Q=coef(wi0,bw0,si0,bs0)
xi,bx=scaled(x)
pi,bp=scaled(p)
s,U,W=load('oa')
wi,bw=scaled(W)
si,bs=scaled(s)
ki=coef(wi,bw,si,bs)
G=gemm(wi.T,wi) - (np.eye(N,dtype='int64').astype(object)<<(2*bw))
# W^-T = W - W^-T G. Compute the correction using a direct factorization.
G=np.ldexp(G.astype(float),-2*bw)
D=solve(W.T,G,assume_a='gen')
assert norm(W.T@D-G)/norm(G) < 1e-13
print('Exact residual correction solver backward residual',norm(W.T@D-G)/norm(G))
end=140
Ui0=gemm(xi,Q[:,:end])
Ui,bu=scaled(U[:,:end])
du=np.ldexp(((Ui<<(bx+204-bu))-Ui0).astype(float),-bx-204)
U0=np.ldexp(Ui0.astype(float),-bx-204)
print('Vel discrepancy vs stored reference',norm(U0-h['U'][:,:end]))
F0=np.ldexp(gemm(pi,Q[:,:end]).astype(float),-bp-204)
df=np.ldexp(gemm(pi,ki[:,:end]-Q[:,:end]).astype(float),-bp-204)
dual_shift=p@D[:,:end]/s[:end]
Qin=U0[:,139].copy()
pos=np.argmax(np.abs(Qin))
Qin*=np.sign(Qin[pos])
assert pos+1==536 and np.array_equal(field['ranks'],[139,140]) and field['positive_pivot']==536
overall=[]
for j,r in enumerate((139,140)):
    sl=slice(None,r)
    UF=U[:,:r].T
    F=F0[:,:r]
    reference=F@U0[:,:r].T
    den=norm_top(reference)
    calc=F@du[:,:r].T+df[:,:r]@UF
    dual=calc-dual_shift[:,:r]@UF
    delta=np.ldexp(((si[:r]<<(bs0-bs))-si0[:r]).astype(float),-bs0)/h['s'][:r]
    control=calc+((F+df[:,:r])*delta)@UF
    print('rank',r,'direct, dual, singular replacement')
    for A,expect in [(calc,table['oa'][r-1]),(dual,table['oa_dual'][r-1]),(control,check['oa'][r-1])]:
        actual=norm_top(A)/den
        rel=abs(actual/expect-1)
        print(actual,expect,rel)
        overall.append(rel)
    yy=calc@Qin/den
    print('signed directional discrepancy',norm(yy-field['oa'][j])/norm(yy),'fraction',norm(yy)/table['oa'][r-1])
    overall.extend([norm(yy-field['oa'][j])/norm(yy),abs(den/table['denominator'][r-1]-1)])
assert max(overall)<2.e-12
print('maximum relative discrepancy',max(overall))
g=np.array([float((a-b)/a) for a,b in zip(si0[:-1],si0[1:])])
print('minimum cuts',1+np.argsort(g)[:5])
assert np.max(abs(g-table['next_gap'][:-1])) < 3e-16
names={'batch':'batch','oa':'oa','H':'explicit','cgs':'cgs'}
sums={row['method']:row for row in json.loads((root/'summary.json').read_text())['response']}
keys=['peak','gap_order','maximum','dual_ratio','reduction','passed','oa_below']
for key,file in names.items():
    S,V,T=load(file)
    xerr=norm(x-V@(S[:,None]*T.T))/norm(x)
    errU=norm(V.T@V-np.eye(N))
    errT=norm(T.T@T-np.eye(N))
    U6=np.linalg.qr(V[:,:6])[0]
    R6=np.linalg.qr(h['U'][:,:6])[0]
    sub=norm(U6-R6@(R6.T@U6))/np.sqrt(6)
    Sraw,sb=scaled(S)
    e=np.array([float(abs((a<<(bs0-sb))-t)/t) for a,t in zip(Sraw,si0)])
    print(key,'metric values',xerr,errU,errT,sub,max(e),int(sum(e>1e-10)),1+int(np.argmax(e)))
    assert xerr<1e-12 and max(errU,errT,sub)<1e-11 and max(e)>1e-10
    # Check the pressure thresholds by direct residual products.
    residuals=np.array([norm(p-(p@T[:,:r])@T[:,:r].T)/norm(p) for r in range(1,32)])
    ranks=[int(min(np.flatnonzero(residuals<=t)))+1 for t in [.1,.01,.001,.0001]]
    assert ranks==[10,14,20,31]
    k=int(np.argmax(table[key]))
    rank=int(1+np.count_nonzero(g<g[k]))
    z=table[key][k];ratio=table[key+'_dual'][k]/z
    improve=z/table[key][k+1]
    passes=rank<=5 and ratio>=.9 and improve>=3
    observed=[k+1,rank,z,ratio,improve,passes,int(sum(table['oa']<table[key]))]
    print('peak, gap order, e, dual ratio, gain, passes, OA lower',observed)
    assert all(sums[key][name]==a for name,a in zip(keys,observed))
    print('spectrum control change percent at own peak',100*(check[key][k]/z-1),'peak',np.argmax(check[key])+1)
print('OA field reduction',norm(field['oa'][0])/norm(field['oa'][1]))
print('targets',ranks,'all numerical comparisons PASS')
