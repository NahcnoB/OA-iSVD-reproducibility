"""Fixed-pressure comparisons on the stored shear matrix and on its velocity candidates."""
from pathlib import Path
import sys
from random_rounding import reference, candidates, SEEDS, N, save_and_compare
import numpy as np
from scipy.linalg import svd, svdvals, qr

def norm(A):
    return svdvals(A)[0]

def change(P, ref, other, k, rotation=None):
    # Compute the norm of the map difference via two thin QR factors.
    U,s,W=ref
    V,t,Z=other
    a=(P@W)[:,:k]/s[:k]
    if rotation is None:
        b=(P@Z[:,:k])/t[:k]
    else:
        # For the analytic pair test rotate after projecting the fixed pressure.
        projected=P@W
        projected[:,138:140]=(P@W[:,138:140])@rotation
        b=projected[:,:k]/t[:k]
    L=qr(np.hstack((a,-b)),mode="economic")[1]
    R=qr(np.hstack((U[:,:k],V[:,:k])),mode="economic")[1]
    return norm(L@R.T)/norm(a)

def test(path, folder, output):
    X,U,s,W=reference(path,folder)
    P=np.fromfile(folder/"P.bin","<f8").reshape(N,-1).T
    ref=U,s,W
    # A separate factor construction, without rounding or clipping on the fine grid.
    h=138
    pair=slice(h,h+2)
    Q=np.array([[1.,-1.],[1.,1.]])/np.sqrt(2)
    V=U.copy();V[:,pair]=U[:,pair]@Q
    Z=W.copy();Z[:,pair]=W[:,pair]@Q
    D=(s[h]-s[h+1])/np.linalg.norm(s)
    print("Ideal rotation relative residual, measured value",D,np.linalg.norm(X-(V*s)@Z.T)/np.linalg.norm(X))
    print("Rotated Gram residuals",*[np.linalg.norm(F.T@F-np.eye(N)) for F in (V,Z)])
    for k in (139,140):
        mask=np.diag([1/s[h],0. if k==139 else 1/s[h+1]])
        exact=norm((P@W[:,pair])@(Q@mask@Q.T-mask))/norm((P@W)[:,:k]/s[:k])
        direct=change(P,ref,(V,s,Z),k,Q)
        print("Ideal rotation rank, formula, full map",k,exact,direct)
        assert abs(exact-direct)<1.e-12
    rows=[]
    for seed,Y in zip(SEEDS,candidates(path,X)):
        # Apply the same orthogonal embedding as in the angle calculation.
        Z=(Y-X)@W
        T=U.T@Z
        A,t,Ct=svd(np.vstack((np.diag(s)+T,Z-U@T)),full_matrices=False,lapack_driver="gesvd")
        approx=(U@A[:N,:]+A[N:,:],t,W@Ct.T)
        B,b,Rt=svd(Y,full_matrices=False,lapack_driver="gesdd")
        for k in (31,139,140):
            x=change(P,ref,approx,k)
            y=change(P,ref,(B,b,Rt.T),k)
            root_mean_square_sine=np.linalg.norm(Ct[:k,k:])/np.sqrt(k)
            rows.append(dict(seed=seed,rank=k,relative_change=x,direct_change=y,
                        rms_sine=root_mean_square_sine,haar_root_expected_square=np.sqrt(1-k/N)))
    for k in (31,139,140):
        a=np.array([[r['relative_change'],r['direct_change'],r['rms_sine']] for r in rows if r['rank']==k])
        print("rank, min, median, max, largest map disagreement", k,a.min(0),np.median(a,axis=0),a.max(0),max(abs(a[:,0]-a[:,1])))
    output.mkdir(exist_ok=False)
    save_and_compare(output,"maps.csv",rows)
if __name__=="__main__":
    if len(sys.argv)!=4:
        raise SystemExit("Usage: python3 maps.py SHEAR_HDF5 SHEAR_RESULTS NEW_OUTPUT")
    test(*map(Path,sys.argv[1:]))
