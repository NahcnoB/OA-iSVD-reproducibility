"""Signed normalized pressure response errors, evaluated on a common unit input.

Run after extra.py, while the private calculation cache still exists.
Usage: python3 -B pressure_fields.py DATA_DIR WAKE_MAT NEW_NPZ
"""
import argparse
import csv
from hashlib import sha256
import os
from pathlib import Path

for key in ('VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from scipy.io import loadmat
from scipy.linalg import svdvals

RANKS = (128, 129)
METHODS = ('batch', 'oa', 'H', 'CGS2_DGESDD')


def coordinates(wake):
    if sha256(wake.read_bytes()).hexdigest() != '99d9e1f9da7d2dff113ff2723373237b455e2de6c6747ac681846fe86fbba3d0':
        raise ValueError('Unexpected wake file')
    raw = loadmat(wake, variable_names=['X_star', 'p_star', 'U_star'])
    mask = raw['X_star'][:, 0] <= 5
    x, y = raw['X_star'][mask].T
    # The crop order must match the stored pressure and velocity factors.
    p = raw['p_star'][mask].copy(order='F')
    p -= p.mean(axis=0)
    p -= p.mean(axis=1, keepdims=True)
    if sha256(p.T.tobytes()).hexdigest() != '07ec989edf777170a59df45141361e7ae2646a93b99fc72cfd39913321d4024a':
        raise ValueError('Unexpected pressure order or centering')
    if sha256(raw['U_star'][mask].T.tobytes()).hexdigest() != '9d67c0104c3c705aea4188f1761f50dbc6406b290365011cdfe7576898c5c179':
        raise ValueError('Unexpected velocity order')
    xx, yy = np.meshgrid(np.unique(x), np.unique(y))
    if xx.shape != (50, 57) or not np.array_equal([x, y], [xx.ravel(), yy.ravel()]):
        raise ValueError('Unexpected grid order')
    return x, y, p, raw['U_star'][mask].T.reshape(200, -1).T


def scaled(a, exponent):
    """Return exact integers for a binary64 field with the specified scale."""
    b = np.ldexp(a, exponent)
    if not np.array_equal(b, np.rint(b)):
        raise ValueError('Insufficient integer scale')
    return np.frompyfunc(int, 1, 1)(b)


def coefficients(w, s):
    """Compute the nearest 180-bit fractional coefficient from binary64 factors."""
    a, b = float(w).as_integer_ratio()
    c, d = float(s).as_integer_ratio()
    q, rem = divmod((a*d) << 180, b*c)
    return q + int(2*rem > b*c or (2*rem == b*c and q % 2))


def direct_check(data, p, X, q, pivot):
    """Check the vectors by applying both maps to the input in integer arithmetic.

    This check shares the reference coefficients from eigen.py. It uses neither
    dU nor dF. Both maps use fixed-point approximations to W / sigma.
    """
    with (data / 'coefficients.txt').open() as f:
        K0 = np.array([[int(t) for t in row.split()[:129]] for row in f], dtype=object)
    Pi, Xi = scaled(p, 100), scaled(X, 75)
    qi = Xi @ K0[:, 128]                 # scale 2^255
    if qi[pivot] < 0:
        qi = -qi
    np.testing.assert_array_equal(np.ldexp(qi.astype(float), -255), q)
    projections = K0.T @ (Xi.T @ qi)     # scale 2^510
    reference = {r: K0[:, :r] @ projections[:r] for r in RANKS}  # scale 2^690

    def apply(U, W, s):
        K = np.frompyfunc(coefficients, 2, 1)(W[:, :129], s[:129])
        v = scaled(U[:, :129], 100).T @ qi   # scale 2^355
        results = []
        for r in RANKS:
            # Align the scale of the two temporal vectors before subtraction.
            diff = ((K[:, :r] @ v[:r]) << 155) - reference[r]
            results.append(np.ldexp((Pi @ diff).astype(float), -790))
        return results
    return apply


def entries(path):
    with path.open(newline='') as f:
        return {int(row['rank']): row for row in csv.DictReader(f)}


def product_norm(A, B):
    return svdvals(np.linalg.qr(A, mode='r') @ np.linalg.qr(B, mode='r').T)[0]


def evaluate(data, wake):
    x, y, p, X = coordinates(wake)
    primary = entries(data / 'all_ranks.csv')
    control = entries(data / 'extra.csv')
    with np.load(data / 'high.npz') as h:
        U0, Ulo = h['U'], h['Ulo']
    F0 = np.load(data / 'F0.npy')
    # Resolve the arbitrary sign of the common input once for all panels.
    q = U0[:, 128]
    pivot = np.argmax(np.abs(q))
    q = q * np.sign(q[pivot])
    np.testing.assert_allclose(np.linalg.norm(q), 1, rtol=5e-15)
    np.testing.assert_allclose(U0[:, :129].T @ q, np.r_[np.zeros(128), np.sign(U0[pivot, 128])],
                               atol=1e-14, rtol=0)
    den = np.array([float(primary[r]['denominator']) for r in RANKS])
    for r, d in zip(RANKS, den):
        np.testing.assert_allclose(product_norm(F0[:, :r], U0[:, :r]), d, rtol=1e-13)
    out = dict(x=x, y=y, ranks=RANKS, labels=METHODS, denominator=den,
               input_mode=129, positive_pivot=pivot+1, grid_shape=(50,57))
    print('ranks', RANKS, 'denominators', den, 'positive input pivot (one based)', pivot+1)
    check = direct_check(data, p, X, q, pivot)
    print('method rank norm min max max_abs gain_fraction relative_check_difference')
    for key in METHODS:
        table = control if key == 'CGS2_DGESDD' else primary
        with np.load(data / (key + '.npz')) as a:
            U, dU, dF = a['U'], a['dU'], a['dF']
            direct = check(U, a['W'], a['s'])
        np.testing.assert_array_equal(dU, (U-U0)-Ulo)
        if (np.sum(U * U0, axis=0) < 0).any():
            raise ValueError('Unexpected mode signs')
        fields = []
        for r, d, exact in zip(RANKS, den, direct):
            # Delta M = F dU^T + dF U0^T. The dU and dF already
            # contain the small differences resolved by the reference code.
            u, f = dU[:, :r], dF[:, :r]
            z = ((F0[:, :r] + f) @ (u.T @ q) + f @ (U0[:, :r].T @ q)) / d
            # Reverse the telescoping order for an independent arithmetic check.
            alt = (F0[:, :r] @ (u.T @ q) + f @ (U[:, :r].T @ q)) / d
            norm = np.linalg.norm(z)
            err = float(table[r][key])
            if not (np.isfinite(z).all() and 0 < norm <= err*(1+1e-12)):
                raise ValueError('Inconsistent directional gain')
            if np.linalg.norm(z-alt) > 1e-12*norm:
                raise ValueError('Product ordering mismatch')
            gap = np.linalg.norm(z - exact/d) / norm
            if not gap < 1e-12:
                raise ValueError('Direct integer evaluation disagrees')
            print(key, r, norm, z.min(), z.max(), np.abs(z).max(), norm/err, gap)
            fields.append(z)
        out[key] = np.array(fields)
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data', type=Path)
    parser.add_argument('wake', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    fields = evaluate(args.data, args.wake)
    with args.output.open('xb') as f:
        np.savez_compressed(f, **fields)
