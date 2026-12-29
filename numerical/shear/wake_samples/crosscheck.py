"""One independent, direct 60-digit eigensolve for the largest map change."""
import os
for var in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[var] = "1"

from pathlib import Path
import hashlib
import sys
import csv

import mpmath as mp
import numpy as np
from numpy.linalg import norm


def scale(A, binary_places):
    t = np.ldexp(A, binary_places)
    if not np.all(np.isfinite(t)) or not np.array_equal(t, np.rint(t)):
        raise ArithmeticError("non-integral scaling")
    return np.frompyfunc(int, 1, 1)(t)


def exact_gram(Y):
    # Base 2**19, signed digits. Bound on every intermediate integer of a dot.
    mask = 2**19-1
    if len(Y)*mask**2 >= 2**53:
        raise ArithmeticError("digit width too large")
    mag = abs(Y)
    sign = np.sign(Y)
    parts = []
    while mag.any():
        parts.append(np.ascontiguousarray(sign * (mag & mask), dtype=np.float64))
        mag >>= 19
    G = np.zeros((Y.shape[1],)*2, dtype=object)
    for i, x in enumerate(parts):
        for j, y in enumerate(parts[:i+1]):
            t = x.T @ y
            if not np.array_equal(t, np.rint(t)):
                raise ArithmeticError("non-integral partial dot")
            q = t.astype("int64").astype(object) << (19*(i+j))
            G += q if i == j else q+q.T
    for i,j in [(0,0),(3,106),(127,128),(199,199)]:
        if G[i,j] != Y[:,i] @ Y[:,j]:
            raise ArithmeticError("direct dot mismatch")
    return G


def solve(folder, seed, expected_hash, r=128):
    mp.mp.dps = 60
    X,P = [np.fromfile(folder/(name+'.bin'),'<f8').reshape(200,-1).T for name in ('X','P')]
    with np.load(folder/'high.npz') as h:
        U,W,Wlo,s,slo = (h[k] for k in ('U','W','Wlo','s','slo'))
    # Independent draw in flat file order. The smaller spacing at a
    # nonzero binary number is the distance to its neighbor towards zero.
    g = np.random.Generator(np.random.PCG64(seed))
    a = np.abs(X.T.ravel())
    b = (a-np.nextafter(a,0.0))/2
    D = (g.uniform(-.999999,.999999,a.size)*b).reshape(X.T.shape).T
    digest = hashlib.sha256(D.T.astype('<f8').tobytes()).hexdigest()
    if digest != expected_hash:
        raise ArithmeticError('different draw')
    print('seed',seed,'D sha256',digest)
    bits = 170
    Y = scale(X,bits)+scale(D,bits)
    G = exact_gram(Y)
    print('Gram of exact dyadic perturbed input complete',flush=True)
    H = mp.matrix(G.tolist())*mp.mpf(2)**(-2*bits)
    e,V = mp.eigsy(H)
    print('direct eigensolve complete',flush=True)
    n = len(s)
    dK = np.empty((n,r))
    for j in range(r):
        v = V[:,n-1-j]
        sig = mp.sqrt(e[n-1-j])
        p = np.argmax(abs(W[:,j]))
        if float(v[int(p)])*W[p,j] < 0:
            v = -v
        u = mp.matrix([mp.mpf(float(h))+float(l) for h,l in zip(W[:,j],Wlo[:,j])])
        refsig = mp.mpf(float(s[j])) + float(slo[j])
        dK[:,j] = np.array((v/sig-u/refsig).tolist(),float).ravel()
        if j == r-1:
            residual = mp.norm(H*v-sig**2*v)/sig**2
            right = 2*mp.asin(mp.norm(v-u)/2)*180/mp.pi
    K = W[:,:r]/s[:r]
    dU = X@dK + D@(K+dK)
    left = np.degrees(2*np.arcsin(norm(dU[:,-1])/2))
    B = P@K
    dB = P@dK
    t = norm(dU)/norm(U[:,:r])
    A = np.linalg.qr(np.column_stack([B*t,dB]),mode='r')
    C = np.linalg.qr(np.column_stack([dU/t,U[:,:r]+dU]),mode='r')
    op = norm(A@C.T,2)/norm(B,2)
    print('mode',r,'relative eigenpair residual',mp.nstr(residual,8))
    if residual > mp.mpf('1e-39'):
        raise ArithmeticError("direct solve residual too large")
    return dict(left_deg=float(left),right_deg=float(right),map_rel=float(op))


if __name__ == '__main__':
    if len(sys.argv) != 3:
        raise SystemExit("python3 -Bu crosscheck.py WAKE_RESULTS BY_SEED_CSV")
    with Path(sys.argv[2]).open(newline='') as src:
        row = max(csv.DictReader(src),key=lambda x:float(x['map_rel']))
    result = solve(Path(sys.argv[1]),int(row['seed']),row['D_sha256'])
    for key, val in result.items():
        rel = abs(val / float(row[key]) - 1)
        print(key,format(val,'.15g'),'relative discrepancy',format(rel,'.6g'))
        if not rel < 1e-8:
            raise ArithmeticError("cross-check outside tolerance")
