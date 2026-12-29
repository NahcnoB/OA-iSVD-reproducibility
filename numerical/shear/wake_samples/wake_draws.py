"""Twelve final-rounding candidates for the cylinder velocity matrix.

Run with Python 3 and NumPy/SciPy. See README.md for the quantities tested.
"""
import csv
import hashlib
import os
from pathlib import Path
import sys

for var in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
from numpy.linalg import norm
from scipy.linalg import svdvals

RANK = 128
DIGEST = {
    "X.bin": "9d67c0104c3c705aea4188f1761f50dbc6406b290365011cdfe7576898c5c179",
    "P.bin": "07ec989edf777170a59df45141361e7ae2646a93b99fc72cfd39913321d4024a",
    "U": "c7b23bdcaea55eea9d8d521b1518eb3e058b143564b319c574c451e19f4b6d1e",
    "W": "64da1ad7ede114c6c0f09e43397c9b91d5ea6dcb8a793a4ccf79c707944856c4",
    "s": "0b3b2aed285459707e22d77789362951db76b1ca005657da2236efc5bae078be",
    "slo": "74a90cf11a29eec673c64816d879704304241cd95256d8ec57ca989475a46d4f",
}


def sha(A):
    return hashlib.sha256(A.astype("<f8", copy=False).tobytes(order="C")).hexdigest()


def load(folder):
    X, P = [np.fromfile(folder / k, "<f8").reshape(200, -1).T for k in ("X.bin", "P.bin")]
    with np.load(folder / "high.npz", allow_pickle=False) as h:
        ref = {k: h[k] for k in ("U", "W", "s", "slo")}
    for k, a in {"X.bin": X.T, "P.bin": P.T, **ref}.items():
        if a.dtype != np.dtype("<f8") or sha(a) != DIGEST[k]:
            raise ValueError(f"unexpected input {k}")
    U, W, s, slo = (ref[k] for k in ("U", "W", "s", "slo"))
    if X.shape != (5700, 200) or P.shape != (2850, 200) or U.shape != X.shape:
        raise ValueError("unexpected input dimensions")
    if W.shape != (200, 200) or s.shape != (200,) or slo.shape != s.shape:
        raise ValueError("unexpected reference dimensions")
    if not np.all(np.diff(s) < 0) or s[-1] <= 0:
        raise ValueError("expected distinct, descending positive singular values")
    return X, P, U, W, s, slo


def draw(X, seed):
    # Draw in binary file order, by snapshot, then component, then point.
    if seed == 0:
        return np.zeros_like(X)
    g = np.random.Generator(np.random.PCG64(seed))
    b = np.minimum(np.nextafter(X, np.inf) - X, X - np.nextafter(X, -np.inf)) / 2
    D = b * g.uniform(-.999999, .999999, size=X.T.shape).T
    D[X == 0] = X[X == 0]
    if not np.all(abs(D[X != 0]) < b[X != 0]):
        raise ArithmeticError("candidate outside open rounding cell")
    # The sum is used only to verify the stored bits. All calculations use D.
    if not np.array_equal((X + D).view("<u8"), X.view("<u8")):
        raise ArithmeticError("stored bits differ")
    return D


def corrections(s, slo, F, r):
    # Solve all leading r eigenvectors e_j + z_j with (z_j)_j = 0.
    # Keep d_j - d_i and lambda_j - d_j separate to retain small shifts.
    j = np.arange(r)
    diff = (s[:r] - s[:, None]) + (slo[:r] - slo[:, None])
    gaps = diff * (s[:r] + s[:, None])
    gaps[j, j] = np.inf
    z = np.zeros((len(s), r))
    changes = []
    for _ in range(5):
        f = F[:, :r] + F @ z
        shift = f[j, j]
        nxt = f / (gaps + shift)
        changes.append(norm(nxt - z, axis=0).max())
        z = nxt
    gaps[j, j] = 0
    f = F[:, :r] + F @ z
    residual = f - (gaps + shift) * z
    residual[j, j] -= shift
    rel = norm(residual) / (norm(f) or 1.)
    if not (changes[-1] < 1e-23 and rel < 1e-13):
        raise ArithmeticError("shifted iteration has not converged")
    return z, shift, changes, rel


def response(U, W, s, slo, P, D, r=RANK):
    Z = D @ W
    T = U.T @ Z
    ST = s[:, None] * T
    F = ST + ST.T + Z.T @ Z
    z, shift, changes, rel = corrections(s, slo, F, r)
    # alpha_j = sqrt((1 + shift_j / s_j^2)(1 + z_j^T z_j)) - 1.
    beta = shift / s[:r]**2
    zz = np.sum(z*z, axis=0)
    a = beta + zz + beta*zz
    alpha = a / (1 + np.sqrt(1 + a))
    delta = U @ (s[:, None] * z) + Z[:, :r] + Z @ z
    dU = (delta / s[:r] - U[:, :r] * alpha) / (1 + alpha)
    PW = P @ W
    B = PW[:, :r] / s[:r]
    dB = ((PW @ z) / s[:r] - B * alpha) / (1 + alpha)

    # M' - M = dB U_r^T + (B+dB) dU^T. Use balanced thin QR factors.
    def R(A, C):
        return np.linalg.qr(np.column_stack([A, C]), mode="r")
    scale = norm(dU) or 1.
    core = R(dB, (B+dB)*scale) @ R(U[:, :r], dU/scale).T
    op = svdvals(core)[0] / svdvals(B)[0]
    k = r - 1
    u, du = U[:, k], dU[:, k]
    left = np.arctan2(norm(du - u*(du @ u)), 1 + du @ u)
    right = np.arctan(norm(z[:, k]))
    return dict(left_deg=np.degrees(left), right_deg=np.degrees(right), map_rel=op,
                norm2_rel=svdvals(D)[0]/s[0], normF=norm(D),
                step2=changes[1], step3=changes[2], step5=changes[4], shifted_residual=rel)


def main(folder, out):
    X, P, U, W, s, slo = load(folder)
    rows = []
    print("shape", X.shape, "zeros", np.count_nonzero(X == 0), "mode and rank", RANK)
    for seed in [0, *range(20261229, 20261241)]:
        D = draw(X, seed)
        row = response(U, W, s, slo, P, D)
        if seed == 0 and any(row.values()):
            raise ArithmeticError("unperturbed control failed")
        rows.append(dict(seed=seed, **row, D_sha256=sha(D.T)))
    # Exclusive creation protects the distributed records.
    with out.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("12 draws, control excluded. Minimum, median and maximum")
    for key in row:
        vals = [q[key] for q in rows[1:]]
        print(key, *(format(v, ".12g") for v in (min(vals), np.median(vals), max(vals))))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("python3 -B wake_draws.py WAKE_RESULTS NEW_CSV")
    main(Path(sys.argv[1]), Path(sys.argv[2]))
