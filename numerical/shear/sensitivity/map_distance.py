"""Measure the direct and dual map distance and the next reference term."""
import argparse
from pathlib import Path

import numpy as np
from scipy.linalg import svdvals

from records_io import report

METHODS = {'batch': 'batch', 'oa': 'oa', 'H': 'explicit', 'cgs': 'cgs'}


def integers(matrix):
    shift = max(0, 53 - int(np.frexp(matrix)[1].min()))
    scaled = np.ldexp(matrix, shift)
    assert np.all(scaled == np.rint(scaled))
    return np.frompyfunc(int, 1, 1)(scaled), shift


def dot_defect(W, bits):
    # Each digit product is an exact integer in binary64. Accumulate in integers
    # and subtract the identity before converting the defect to binary64.
    n = W.shape[0]
    z, shift = integers(W)
    z = abs(z)
    sign = np.sign(W)
    digits = []
    while z.any():
        digit = ((z & ((1 << bits) - 1)) * sign).astype(float)
        digits.append(np.ascontiguousarray(digit))
        z = z >> bits
    assert n * (2**bits - 1)**2 < 2**53
    D = -(np.eye(n, dtype=int).astype(object) << (2 * shift))
    for i, a in enumerate(digits):
        for j, b in enumerate(digits):
            product = (a.T @ b).astype(np.int64).astype(object)
            D = D + (product << ((i + j) * bits))
    return np.ldexp(D.astype(float), -2 * shift)


def distance(P, U, s, W, k):
    G = dot_defect(W, 17)
    np.testing.assert_array_equal(G, dot_defect(W, 19))
    # Solve for the full W - W^(-T) before selecting k columns.
    D = np.linalg.solve(W.T, G)
    residual = np.linalg.norm(W.T @ D - G) / np.linalg.norm(G)
    two_term = W @ (G - G @ G)
    cross = np.linalg.norm(two_term - D) / np.linalg.norm(D)
    assert residual < 1e-13 and cross < 1e-13
    A, B = P @ D[:, :k] / s[:k], U[:, :k]
    norm = svdvals(np.linalg.qr(A, mode='r') @ np.linalg.qr(B, mode='r').T)[0]
    alt = np.sqrt(np.max(np.linalg.eigvals((A.T @ A) @ (B.T @ B)).real))
    assert abs(alt / norm - 1) < 1e-12
    return norm, residual, cross, abs(alt / norm - 1)


def evaluate(folder, flow):
    curves = np.genfromtxt(folder / 'curves.csv', names=True, delimiter=',')
    P = np.fromfile(folder / 'P.bin', '<f8').reshape(200, -1).T
    h = np.load(folder / 'high.npz')
    np.testing.assert_array_equal(h['s'], curves['sigma'])
    # The archived reference coefficients are W_0 / sigma_0 scaled by 2^180.
    C = np.loadtxt(folder / 'coefficients.txt', dtype=object).astype(str)
    C = np.frompyfunc(int, 1, 1)(C)
    P_int, shift = integers(P)
    for m, filename in METHODS.items():
        i = int(np.argmax(curves[m]))
        k = i + 1
        assert k < 200
        f = np.fromfile(folder / (filename + '.bin'), '<f8')
        s, U = f[:200], f[200:-40000].reshape(200, -1).T
        W = f[-40000:].reshape(200, 200).T
        absolute, residual, cross, norm_check = distance(P, U, s, W, k)
        den = curves['denominator'][i]
        delta = absolute / den
        frac = delta / curves[m][i]
        ratio = curves[m + '_dual'][i] / curves[m][i]
        assert abs(1 - ratio) < frac + 1e-12 and frac < ratio + 1 + 1e-12
        # Zero-based index k is the first omitted mode. Its reference spatial
        # vector has unit norm, so only the pressure coefficient is needed.
        added = np.ldexp((P_int @ C[:, k]).astype(float), -shift - 180)
        change = np.linalg.norm(P @ h['W'][:, k]) / h['s'][k] / den
        coefficient_check = abs(np.linalg.norm(added) / den / change - 1)
        assert coefficient_check < 1e-6, coefficient_check
        errors = abs((s - h['s'] - h['slo']) / h['s'])
        bad = np.flatnonzero(errors > 1e-10) + 1
        print(flow, m, k, 'distance / error', frac, 'next term / error', change / curves[m][i])
        yield dict(flow=flow, method=m, k=k,
                   computed_min_gap_cut=int(np.argmin(1 - s[1:] / s[:-1])) + 1,
                   direct_dual_distance_over_reference=delta,
                   distance_over_direct_error=frac, dual_error_over_direct_error=ratio,
                   reference_added_mode_over_reference=change,
                   added_mode_over_direct_error=change / curves[m][i],
                   max_sigma_error=max(errors), failed_sigma_count=len(bad),
                   failed_sigma_in_retained=int(np.sum(bad <= k)),
                   solve_residual=residual, relative_difference_two_term=cross,
                   norm_relative_difference=norm_check,
                   failed_sigma_indices=' '.join(map(str, bad)),
                   reference_term_fixed_point_over_direct_error=np.linalg.norm(added) / den / curves[m][i],
                   reference_term_relative_difference=coefficient_check)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('wake', type=Path)
    parser.add_argument('shear', type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    rows = list(evaluate(args.wake, 'wake')) + list(evaluate(args.shear, 'shear'))
    report('map_distance.csv', rows, args.output)
