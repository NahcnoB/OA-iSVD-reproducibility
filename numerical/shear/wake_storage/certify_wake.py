"""Certify the gap at wake mode 128 by integer congruence and strict row dominance.

Usage: python3 -B certify_wake.py "$WAKE_MAT" "$WAKE_RESULTS"
Requires NumPy and SciPy. Produces a deterministic text report on stdout.
"""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np
from scipy.io import loadmat

MAT_SHA = '99d9e1f9da7d2dff113ff2723373237b455e2de6c6747ac681846fe86fbba3d0'
BIN_SHA = '9d67c0104c3c705aea4188f1761f50dbc6406b290365011cdfe7576898c5c179'
SCALE_X = 75
SCALE_W = 128
DEN = 10**14
GAP = Fraction(51, 10**9)
DELTA = Fraction(8, 10**14)
# Strict lower endpoints for sigma_j in units of 1/DEN. Each upper endpoint is
# the next integer in the same units. The proposals are checked, never assumed.
LOWER = {127: 8904227698, 128: 8890120488, 129: 8884988022}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_inputs(mat, results):
    require(sha256(mat.read_bytes()).hexdigest() == MAT_SHA, 'unexpected wake archive')
    d = loadmat(mat, variable_names=['X_star', 'U_star'])
    xy, vel = d['X_star'], d['U_star']
    require(xy.shape == (5000, 2) and vel.shape == (5000, 2, 200), 'shape')
    require(xy.dtype == vel.dtype == np.float64, 'expected stored binary64')
    v = vel[xy[:, 0] <= 5]
    X = v.transpose(1, 0, 2).reshape(5700, 200).copy()
    raw = (results / 'X.bin').read_bytes()
    require(sha256(raw).hexdigest() == BIN_SHA, 'unexpected X.bin')
    require(X.T.astype('<f8').tobytes() == raw, 'MAT and X.bin differ')
    print('wake MAT sha256', MAT_SHA)
    print('X_star', xy.shape, xy.dtype, 'U_star', vel.shape, vel.dtype)
    print('x <= 5, selected points', len(v), 'X', X.shape)
    print('X.bin sha256', BIN_SHA, 'bitwise equal')
    print('binary32-exact entries', np.count_nonzero(X.astype('f4').astype('f8') == X))
    with np.load(results / 'high.npz', allow_pickle=False) as ref:
        hi, lo, s = ref['W'], ref['Wlo'], ref['s']
    require(hi.shape == lo.shape == (200, 200) and s.shape == (200,), 'reference shape')
    for name, arr in [('W', hi), ('Wlo', lo), ('s', s)]:
        print(name, 'sha256 (C order, little-endian binary64)',
              sha256(arr.astype('<f8').tobytes()).hexdigest())
    print('reference sigma[127:129] (one-based, inclusive)', *(format(x, '.17g') for x in s[126:129]))
    return X, hi, lo


def scaled_ints(a, k):
    """Convert a finite binary64 array to 2**k times its value, exactly."""
    require(a.dtype == np.float64 and np.all(np.isfinite(a)), 'finite binary64 input')
    t = np.ldexp(a, k)
    require(np.all(np.isfinite(t)) and np.all(t == np.rint(t)), 'nonintegral scaling')
    z = np.frompyfunc(int, 1, 1)(t)
    require(z.dtype == object and all(type(x) is int for x in z.flat), 'Python integers')
    return z


def gram_and_transform(X, hi, lo):
    Y = scaled_ints(X, SCALE_X)
    B = scaled_ints(hi, SCALE_W) + scaled_ints(lo, SCALE_W)
    # NumPy object products call Python arbitrary-precision integer arithmetic.
    G = Y.T @ Y
    require(np.array_equal(G, G.T), 'Gram symmetry')
    print('exact Gram 2^150 X^T X sha256 (row-major decimal, LF per entry)',
          sha256(''.join(f'{z}\n' for z in G.flat).encode('ascii')).hexdigest(), flush=True)
    A = (B.T @ G) @ B
    C = B.T @ B
    require(np.array_equal(A, A.T) and np.array_equal(C, C.T), 'congruence symmetry')
    return A, C


def count_greater(A, C, k):
    """Inertia at a positive singular-value threshold k/DEN."""
    require(k > 0, 'threshold')
    H = DEN**2 * A - ((k*k) << (2*SCALE_X)) * C
    d = np.diag(H)
    r = np.sum(abs(H), axis=1) - abs(d)
    margin = min(abs(d) - r)
    require(margin > 0, 'inconclusive row-dominance test')
    # H is nonsingular. Since H is a congruence of the shifted Gram, B
    # must be nonsingular too. Scaling the off-diagonal part from 1 to 0
    # preserves strict row dominance, so inertia is the diagonal sign count.
    npos = int(np.count_nonzero(d > 0))
    print('k', k, 'inertia (+,-,0)', npos, len(d) - npos, 0,
          'min integer margin', margin)
    return npos


def certify_gap(A, C):
    print('thresholds k /', DEN)
    for j, k in LOWER.items():
        require(count_greater(A, C, k) == j, 'lower bracket')
        require(count_greater(A, C, k+1) == j-1, 'upper bracket')
    above = LOWER[127] - (LOWER[128]+1)
    below = LOWER[128] - (LOWER[129]+1)
    print('strict lower bounds for gaps above and below 128:', above, 'and', below, 'over', DEN)
    require(Fraction(min(above, below, LOWER[128]), DEN) > GAP,
            'gap does not clear 5.1e-8')
    print('PASS: symmetric dilation gap > 5.1e-8')


def check_rounding_bound(X):
    """Assume one final conversion to nearest binary64 for each stored entry."""
    # These values and both neighbors are normal. For 2**(e-1) <= |x| < 2**e,
    # half the larger adjacent spacing is exactly 2**(e-54), including
    # the binade boundary. Count entries by exponent to sum squares exactly.
    _, e = np.frexp(X)
    require(int(e.min()) >= -1020 and int(e.max()) <= 1023, 'binade range')
    ex, counts = np.unique(e.astype(np.int64) - 54, return_counts=True)
    q = int(ex[0])
    numerator = sum(int(c) << (2*(int(t)-q)) for t, c in zip(ex, counts))
    b2 = numerator * Fraction(2)**(2*q)
    require(b2 < DELTA**2, 'rounding envelope')
    print('squared Frobenius envelope', numerator, '* 2^', 2*q, sep=' ')
    print('Frobenius envelope (approximate)', format(float(b2)**0.5, '.10g'))
    print('PASS: Frobenius envelope < 8e-14')

    # For the acute principal angle, sin(theta)^2 <= 2 delta^2/(gap-delta)^2.
    # Use 3.14 < pi and sin(x) >= x-x^3/6 for a small positive radian x.
    x = Fraction(128, 10**6) * Fraction(314, 100) / 180
    require(0 < DELTA < GAP and 0 < x < 1, 'angle bound domain')
    require(2 * (DELTA / (GAP - DELTA))**2 < (x-x**3/6)**2, 'angle comparison')
    print('PASS: right mode 128 angle < 0.000128 deg under final rounding only')


def main():
    if len(sys.argv) != 3:
        raise SystemExit('usage: certify_wake.py WAKE_MAT WAKE_RESULTS')
    X, hi, lo = read_inputs(*map(Path, sys.argv[1:]))
    certify_gap(*gram_and_transform(X, hi, lo))
    check_rounding_bound(X)


if __name__ == '__main__':
    main()
