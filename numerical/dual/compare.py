"""Compare direct and dual pressure response maps at rank 128 against the same reference."""
import sys,csv
from pathlib import Path
import numpy as np
from scipy.linalg import solve,svdvals

data,wake,out=map(Path,sys.argv[1:])
with (data/'all_ranks.csv').open() as f:
    reference=list(csv.DictReader(f))[127]
assert int(reference['rank'])==128
scale=float(reference['denominator'])
baseline=float(reference['oa'])
u_ref=np.load(data/'high.npz')['U']
pressure=np.load(wake/'wake.npz')['p_fluct'].reshape(200,-1).T
f_ref=np.load(data/'F0.npy')
factors=np.load(data/'oa.npz')
u,w,s=[factors[k] for k in ('U','W','s')]

# Compute the exact Gram defect of the stored temporal basis before conversion.
integer_w=np.ldexp(w,110)
assert np.all(integer_w==np.rint(integer_w))
integer_w=np.frompyfunc(int,1,1)(integer_w)
gram=integer_w.T@integer_w-np.eye(200,dtype=np.int64).astype(object)*(1<<220)
gram=np.ldexp(gram.astype(float),-220)
# W^{-T}(W^T W-I) = W-W^{-T}. Solve before truncating to prevent cancellation.
difference=solve(w.T,gram)
shift=(pressure@difference)/s
r=128

def product_norm(a,b):
    ra=np.linalg.qr(a,mode='r')
    rb=np.linalg.qr(b,mode='r')
    return float(svdvals(ra@rb.T)[0])

def relative_error(c):
    # A common scaling balances the factors of the second product.
    k=1e-8
    left=np.column_stack((c[:,:r],k*(f_ref+c)[:,:r]))
    right=np.column_stack((u_ref[:,:r],factors['dU'][:,:r]/k))
    return product_norm(left,right)/scale

direct=relative_error(factors['dF'])
dual=relative_error(factors['dF']-shift)
gap=product_norm(shift[:,:r],u[:,:r])/scale
assert abs(direct/baseline-1)<1e-11
assert abs(dual-direct)<=gap
values=dict(rank=r,reference_norm=scale,e_direct=direct,e_dual=dual,
            dual_over_direct=dual/direct,direct_dual_gap=gap,triangle_lower=1-gap/direct)
with out.open('w',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(values))
    writer.writeheader()
    writer.writerow(values)
print(values)
