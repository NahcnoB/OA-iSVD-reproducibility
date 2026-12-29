"""Check the sensitivity of temporal POD subspaces to binary32 velocity storage."""
import argparse
import csv
import hashlib
import os
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "VECLIB_MAXIMUM_THREADS",
            "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import h5py
import numpy as np
from scipy.linalg import svd, svdvals

SHA256 = "9a9be873a7802ed60c7733020967b4a02529b99ef06f98dfcfb3747478e2eac0"
SEEDS = tuple(range(20261229, 20261241))
N = 200
M = 4096
J = 138  # Zero-based index of mode 139.


def reference(path, results):
    with path.open("rb") as file:
        if hashlib.file_digest(file, "sha256").hexdigest() != SHA256:
            raise ValueError("Unexpected HDF5 checksum")
    X = np.fromfile(results / "X.bin", "<f8").reshape(N, M).T
    with np.load(results / "high.npz", allow_pickle=False) as data:
        U, s, W = (data[name] for name in ("U", "s", "W"))
    if U.shape != (M, N) or W.shape != (N, N) or s.shape != (N,):
        raise ValueError("Unexpected reference factor dimensions")
    if any(a.dtype != np.float64 or not np.isfinite(a).all() for a in (X, U, s, W)):
        raise ValueError("Expected finite binary64 reference arrays")
    if s[-1] <= 0 or np.any(np.diff(s) > 0):
        raise ValueError("Check singular value order and positivity")
    # Guard against using factors from a different calculation.
    checks = (np.linalg.norm((U * s) @ W.T - X) / s[0],
              np.linalg.norm(U.T @ U - np.eye(N)),
              np.linalg.norm(W.T @ W - np.eye(N)))
    if not np.all(np.asarray(checks) < 1e-11):
        raise ValueError("Inconsistent reference factors")
    return X, U, s, W


def average(field):
    return field.reshape(32, 8, 64, 8).mean(axis=(1, 3), dtype=np.float64).ravel()


def candidates(path, X):
    """Perturb each fine-grid value before averaging. Check every stored bit."""
    generators = [np.random.Generator(np.random.PCG64(seed)) for seed in SEEDS]
    draws = np.empty((len(SEEDS), M, N), dtype=np.float64)
    count = zeros = 0
    with h5py.File(path, "r") as source:
        velocity = source["t1_fields/velocity"]
        if velocity.shape != (4, N, 256, 512, 2) or velocity.dtype != np.float32:
            raise ValueError("Unexpected velocity dimensions or precision")
        for t in range(N):
            frame = velocity[0, t]
            for k in range(2):
                part = slice(2048*k, 2048*(k+1))
                raw = frame[:, :, k].copy()
                y = raw.astype(np.float64)
                if not np.array_equal(average(y).view("u8"), X[part, t].view("u8")):
                    raise ValueError(f"X.bin differs at frame {t}, component {k}")
                # At powers of two the two adjacent spacings can differ.
                b = 0.5 * np.minimum(np.nextafter(raw, np.float32(np.inf)) - y,
                                     y - np.nextafter(raw, np.float32(-np.inf)))
                mask = raw == 0
                count += raw.size
                zeros += np.count_nonzero(mask)
                for i, rng in enumerate(generators):
                    v = y + rng.uniform(-0.999999, 0.999999, size=y.shape) * b
                    v[mask] = y[mask]
                    if not np.array_equal(v.astype("f4").view("u4"), raw.view("u4")):
                        raise ValueError(f"Bit mismatch for seed {SEEDS[i]}, frame {t}, component {k}")
                    draws[i, part, t] = average(v)
    if count != 52_428_800:
        raise ValueError("Incomplete velocity record")
    print(f"{len(SEEDS)} draws, {count} entries per draw, {zeros} zeros, 0 bit differences")
    return draws


def degrees(sine):
    return np.degrees(np.arcsin(np.minimum(1.0, np.abs(sine))))


def angles(C):
    """Largest principal angles and same-index vector angles in degrees."""
    leading = np.array([degrees(svdvals(C[r:, :r])[0]) for r in range(1, N)])
    off_diagonal = C.copy()
    np.fill_diagonal(off_diagonal, 0)
    individual = degrees(np.linalg.norm(off_diagonal, axis=0))
    complement = np.delete(C[:, J:J+2], [J, J+1], axis=0)
    return leading, individual, degrees(svdvals(complement)[0])


def refine(K, s, x, iterations):
    """Auxiliary mode-139 diagnostic. It does not enter the subspace angles."""
    A = K / s
    for _ in range(iterations):
        lam = np.linalg.norm(K @ x)**2
        v = np.linalg.solve(A.T @ A - np.diag(lam / s**2), x / s) / s
        x = v / np.linalg.norm(v)
    lam = np.linalg.norm(K @ x)**2
    residual = np.linalg.norm(K.T @ (K @ x) - lam * x) / lam
    return degrees(np.linalg.norm(np.delete(x, J))), residual


def evaluate(seed, Y, X, U, s, W):
    D = Y - X
    noise = svdvals(D) / s[0]
    # Right singular vectors expressed in the reference temporal basis.
    Z = D @ W
    T = U.T @ Z
    K = np.vstack([np.diag(s) + T, Z - U @ T])
    _, sk, ct = svd(K, full_matrices=False, lapack_driver="gesvd")
    lead, mode, pair = angles(ct.T)
    # Use the actual binary64 block averages directly in this second route.
    _, _, vt = svd(Y, full_matrices=False, lapack_driver="gesdd")
    direct, individual, pair_direct = angles(W.T @ vt.T)
    refined, residual = refine(K, s, ct.T[:, J], 5 if seed else 0)
    summary = dict(
        seed=seed, norm_rel=noise[0], sigma139_rel=sk[J] / s[0],
        lead31=lead[30], lead100=lead[99], lead139=lead[J], lead140=lead[J+1],
        mode139=mode[J], pair139_140=pair, mode139_refined=refined,
        scaled_resid=residual, delta_lead_all=max(abs(lead - direct)),
        delta_mode139=abs(mode[J] - individual[J]), delta_pair=abs(pair - pair_direct),
        sigma1_noise=noise[0], sigma139_noise=noise[J], sigma200_noise=noise[-1])
    ranks = [dict(seed=seed, rank=i+1, lead_deg=lead[i], individual_deg=mode[i],
                  direct_lead_deg=direct[i], direct_individual_deg=individual[i],
                  noise_sigma_over_original_first=noise[i]) for i in range(N-1)]
    print(f"seed {seed}, maximum leading-angle difference {summary['delta_lead_all']:.9g} deg")
    return summary, ranks


def save_and_compare(output, name, rows):
    """Compare the new table with the adjacent published record when available."""
    target = output / name
    fields = list(rows[0])
    values = np.array([[r[k] for k in fields] for r in rows])
    if not np.isfinite(values).all():
        raise ArithmeticError(f"Nonfinite values in {name}")
    with target.open("x", newline="", encoding="ascii") as file:
        writer = csv.DictWriter(file, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    record = Path(__file__).resolve().with_name(name)
    if not record.is_file():
        print(f"{name} comparison skipped (reference CSV absent)")
        return
    with record.open(newline="", encoding="ascii") as file:
        reader = csv.DictReader(file)
        if reader.fieldnames != fields:
            raise ValueError(f"Column mismatch in {name}")
        expected = np.array([[float(r[k]) for k in fields] for r in reader])
    if values.shape != expected.shape or not np.isfinite(expected).all():
        raise ValueError(f"Invalid reference table for {name}")
    for i, field in enumerate(fields):
        if field in ("seed", "rank") and not np.array_equal(values[:, i], expected[:, i]):
            raise ValueError(f"Row key mismatch in {name}")
    print(f"{name} has {len(rows)} rows, byte match = {target.read_bytes() == record.read_bytes()}")
    for field, diff in zip(fields, np.max(np.abs(values - expected), axis=0)):
        print(f"  {field} max absolute difference {diff:.9g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("SHEAR_HDF5", type=Path)
    parser.add_argument("SHEAR_RESULTS", type=Path)
    parser.add_argument("NEW_OUTPUT", type=Path)
    args = parser.parse_args()
    output = args.NEW_OUTPUT.resolve()
    if output.exists():
        parser.error("NEW_OUTPUT must be a new directory")
    X, U, s, W = reference(args.SHEAR_HDF5, args.SHEAR_RESULTS)
    draws = candidates(args.SHEAR_HDF5, X)
    summaries, ranks = [], []
    for seed, Y in zip((0, *SEEDS), (X, *draws), strict=True):
        summary, data = evaluate(seed, Y, X, U, s, W)
        summaries.append(summary)
        ranks.extend(data)
    output.mkdir(parents=True)
    save_and_compare(output, "all_angles.csv", ranks)
    save_and_compare(output, "by_seed.csv", summaries)
    print("Minimum, median and maximum over the 12 draws (control excluded)")
    for field in list(summaries[0])[1:]:
        a = np.array([r[field] for r in summaries[1:]])
        print(field, a.min(), np.median(a), a.max())


if __name__ == "__main__":
    main()
