"""Run from the directory containing the fields, factors and offline reference.

python3 -Bu /path/to/response.py N

N is the final number of snapshots. All prefix ranks use the same final
decomposition. The dual uses the full W^{-T} before selecting columns.
curves.csv reports operator errors relative to the reference at each rank.
At each method's largest nonfinal error k, peaks.csv uses the first omitted reference
mode at k as the common input to both k and k+1. fields.npz uses OA's cut
for all methods, preserving native pressure ordering. Ranks are one-based.
The peak_rank column also considers rank N, which has no right neighbor.
response_checks.csv includes the smallest-gap and common OA cuts.
"""
import csv
import os
from pathlib import Path
import sys

for var in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
from numpy.linalg import norm
from scipy.linalg import svdvals
from integer_products import chunks

B = 180  # fractional bits in both the stored reference and test coefficients
METHODS = dict(batch="batch", oa="oa", H="explicit", cgs="cgs")


def dyadic(A):
    """Recover all entries of a binary64 array exactly with a common scale."""
    if not np.isfinite(A).all():
        raise ArithmeticError("non-finite input")
    bits = max(0, 53 - int(np.frexp(A)[1].min()))
    x = np.ldexp(A, bits)
    assert np.all(np.isfinite(x)) and np.array_equal(x, np.rint(x))
    return np.frompyfunc(int, 1, 1)(x), bits


def digits(A):
    return chunks(A, max(1, int(abs(A).max()).bit_length()))


def exact_product(left, right):
    """Multiply signed base-2^19 digit matrices. Each BLAS dot and the sum
    along each digit antidiagonal are exact under the integer bound below.
    Accumulate in Horner order with unbounded Python integers.
    """
    limit = left[0].shape[1] * ((1 << 19) - 1)**2 * min(len(left),len(right))
    assert limit < 2**53
    out = 0
    for k in reversed(range(len(left) + len(right) - 1)):
        z = sum(left[i] @ right[k-i] for i in range(max(0,k+1-len(right)),min(k+1,len(left))))
        assert np.array_equal(z, np.rint(z))
        out = (out << 19) + z.astype("int64").astype(object)
    return out


def multiply(A, B):
    return exact_product(digits(A), digits(B))


def inverse_transpose(Wi, we):
    """Refine the full inverse transpose, starting from W. The Newton
    products and the final inverse residual are evaluated as exact integers.
    Round the corrections to a grid with at least 240 fractional bits.
    """
    n = len(Wi)
    yb = max(240, we)
    Y = Wi << (yb-we)
    d = we + yb
    I = np.eye(n, dtype=np.int64).astype(object) << d
    for step in range(12):
        R = I - multiply(Wi.T, Y)
        rel = norm(np.ldexp(R.astype(float), -d))
        if rel < 2.**-220:
            return Y, yb, rel, step
        if rel >= 1:
            raise ArithmeticError("inverse refinement outside convergence guard")
        Y += (multiply(Y,R) + (1 << (d-1))) >> d
    raise ArithmeticError("dual residual exceeds tolerance")


def coefficient(a, exp, sigma):
    c, d = float(sigma).as_integer_ratio()
    q, r = divmod((a*d) << B, c << exp)
    return q + int(2*r > (c << exp) or (2*r == (c << exp) and q % 2))


coeff = np.frompyfunc(coefficient, 3, 1)


def read_factors(file, U0):
    m,n = U0.shape
    v = np.fromfile(file, "<f8")
    assert len(v) == n*(1+m+n) and np.isfinite(v).all()
    s = v[:n]
    assert s.min() > 0 and np.all(np.diff(s) <= 0)
    U = v[n:-n*n].reshape(n,m).T
    W = v[-n*n:].reshape(n,n).T
    signs = np.where((U*U0).sum(axis=0)<0, -1, 1)
    return s, U*signs, W*signs


def pressure_product(parts, pe, K):
    out = np.empty((len(parts[0]),K.shape[1]))
    C = digits(K)
    for j in range(0,len(out),192):
        block = exact_product([p[j:j+192] for p in parts], C)
        out[j:j+192] = np.ldexp(block.astype(float),-pe-B)
    return out


def qr(A):
    return np.linalg.qr(A, mode="r")


def op(A):
    return svdvals(A, check_finite=False)[0]


def prefix_norms(A,B,step):
    R,S = qr(A),qr(B)
    return np.array([op(R[:k,:k]@S[:k,:k].T) for k in range(step,A.shape[1]+1,step)])


def error_curve(dF, F0, dU, U0, den):
    # Delta = dF U0^T + (F0+dF) dU^T. Interleave columns to reuse a
    # single QR pair over all ranks. Balance each rank-one product.
    t = norm(dU,axis=0)/norm(U0,axis=0)
    t[t==0] = 1.
    A = np.stack([dF,(F0+dF)*t],axis=2).reshape(len(F0),-1)
    C = np.stack([U0,dU/t],axis=2).reshape(len(U0),-1)
    return prefix_norms(A,C,2)/den


def reverse_norm(dF,F0,dU,U):
    # Reverse the telescoping order and regroup columns independently.
    t = norm(dU)/norm(U) or 1.
    R = qr(np.column_stack([dF,F0*t]))
    S = qr(np.column_stack([U,dU/t]))
    return op(R@S.T)


def exact_input(Xi, xe, K0, U0, k):
    # The reference vector q = X K0[:,k] is kept as an integer until
    # after each map acts on q. k is the one-based cut, hence q is mode k+1.
    qi = Xi @ K0[:,k]
    pivot = int(np.argmax(np.abs(U0[:,k])))
    if qi[pivot] < 0:
        qi = -qi
    qb = xe + B
    q = np.ldexp(qi.astype(float),-qb)
    np.testing.assert_array_equal(q, U0[:,k]*np.sign(U0[pivot,k]))
    assert abs(norm(q)-1) < 1e-12
    v0 = K0.T @ (Xi.T @ qi)
    return q, qi, qb, v0, pivot+1


def integer_field(Pi,pe,K,K0,r,v,v0,qb,ub,den):
    # Subtract the two applications at a common fixed-point scale.
    # v = U^T q has ub+qb fractional bits. v0 = U0^T q has 2*qb.
    common = max(ub, qb)
    diff = ((K[:,:r] @ v[:r]) << (common-ub)) - ((K0[:,:r] @ v0[:r]) << (common-qb))
    return np.ldexp((Pi@diff).astype(float),-(pe+B+qb+common))/den


def write_csv(path,rows):
    with open(path,"w",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main(n):
    X,P = (np.fromfile(f+".bin", "<f8").reshape(n,-1).T for f in ("X","P"))
    with np.load("high.npz") as h:
        U0,Ulo,s0 = h["U"],h["Ulo"],h["s"]
    assert X.shape == U0.shape == Ulo.shape and s0.shape == (n,)
    assert min(s0)>0 and np.all(np.diff(s0)<0) and n>=2
    K0 = np.array([[int(t) for t in line.split()] for line in Path("coefficients.txt").read_text().splitlines()],dtype=object)
    assert K0.shape == (n,n)
    Xi,xe = dyadic(X)
    Pi,pe = dyadic(P)
    parts = digits(Pi)
    F0 = pressure_product(parts,pe,K0)
    den = prefix_norms(F0,U0,1)
    if not np.all(np.isfinite(den) & (den>0)):
        raise ArithmeticError("zero or nonfinite reference norm")
    data = dict(rank=np.arange(1,n+1), sigma=s0, next_gap=list(1-s0[1:]/s0[:-1])+[""], denominator=den)
    print("N, m, p, X and P fractional bits",n,len(X),len(P),xe,pe,flush=True)
    min_gap = int(np.argmin(data["next_gap"][:-1])) + 1
    peaks, fields, audit = [], {}, []
    # Evaluate OA first to fix a common input direction for the contour panel.
    for name in ("oa","batch","H","cgs"):
        s,U,W = read_factors(METHODS[name]+".bin",U0)
        dU = (U-U0)-Ulo
        Wi,we = dyadic(W)
        Y,yb,res,iters = inverse_transpose(Wi,we)
        Ks = [coeff(Wi,we,s),coeff(Y,yb,s)]
        errors = [pressure_product(parts,pe,K-K0) for K in Ks]
        direct,dual = [error_curve(dF,F0,dU,U0,den) for dF in errors]
        assert np.isfinite(direct).all() and np.isfinite(dual).all()
        data[name],data[name+"_dual"] = direct,dual
        peak = int(np.argmax(direct))+1
        k = int(np.argmax(direct[:-1]))+1
        print(name,"peak",peak,"error",direct[peak-1],"dual",dual[peak-1],"cut",k,"inverse residual",res,flush=True)
        Ui,ub = dyadic(U)
        if name=="oa":
            common = k
            fields.update(ranks=np.array([k,k+1]), input=k+1, input_mode=k+1, denominator=den[k-1:k+1])
        for cut in sorted({k,common,min_gap}):
            q,qi,qb,v0,pivot = exact_input(Xi,xe,K0,U0,cut)
            v = Ui.T @ qi
            if cut==common:
                fields.update(input_pivot=pivot, positive_pivot=pivot)
                vecs = []
            for r in (cut,cut+1):
                a = r-1
                row = dict(method=name, peak_rank=peak, cut=cut, rank=r, input_mode=cut+1, pivot=pivot,
                           min_gap_cut=int(cut==min_gap), common_cut=int(cut==common), peak_cut=int(cut==k),
                           direct=direct[a],dual=dual[a],dual_over_direct=dual[a]/direct[a],
                           inverse_residual=res,newton_steps=iters)
                for tag,K,dF,value in zip(("direct","dual"),Ks,errors,(direct[a],dual[a])):
                    F,f,u = F0[:,:r],dF[:,:r],dU[:,:r]
                    y = (f@(U0[:,:r].T@q) + (F+f)@(u.T@q))/den[a]
                    yy = integer_field(Pi,pe,K,K0,r,v,v0,qb,ub,den[a])
                    gain = norm(yy)
                    vdiff = norm(yy-y)
                    delta = reverse_norm(f,F,u,U[:,:r])/den[a]
                    # Relative discrepancies are recorded even if the chosen
                    # vector reveals only a tiny fraction of the operator error.
                    if not (vdiff <= 5e-10*value and abs(delta-value) <= 5e-10*value and gain <= (1+5e-10)*value):
                        raise ArithmeticError((name,r,tag,vdiff,value,delta,gain))
                    row[tag+"_field_norm"] = gain
                    row[tag+"_fraction"] = gain/value
                    row[tag+"_field_check"] = vdiff/gain if gain else ""
                    row[tag+"_operator_check"] = abs(delta-value)/value
                    if cut==common and tag=="direct":
                        vecs.append(yy)
                audit.append(row)
                if cut==k:
                    peaks.append(row)
            if cut==common:
                fields[name] = np.array(vecs)
    keys = ["rank","sigma","next_gap","denominator",*METHODS,*[key+"_dual" for key in METHODS]]
    write_csv("curves.csv", [{key:data[key][i] for key in keys} for i in range(n)])
    write_csv("peaks.csv",peaks)
    write_csv("response_checks.csv",audit)
    np.savez_compressed("fields.npz",**fields)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    if len(sys.argv)!=2:
        raise SystemExit("Usage: python3 -Bu response.py N")
    main(int(sys.argv[1]))
