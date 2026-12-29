"""Project the fixed pressure record on each candidate temporal basis."""
import sys
from pathlib import Path
import csv
from random_rounding import reference, candidates, SEEDS, N
import numpy as np
from scipy.linalg import svd

targets = (.1, .01, .001, .0001)
cuts = (9, 10, 13, 14, 19, 20, 30, 31)

def residuals(P, W):
    norm = np.linalg.norm(P)
    Y = P @ W
    # Sum trailing energies without subtracting nearly equal totals.
    d = np.array([np.linalg.norm(Y[:, k:]) / norm for k in range(1, N+1)])
    first = [int(np.flatnonzero(d <= t)[0]) + 1 for t in targets]
    for k in cuts:
        B = W[:, :k]
        direct = np.linalg.norm(P - P @ B @ B.T) / norm
        if abs(d[k-1]-direct) > 1.e-13:
            raise ArithmeticError("Residual cross-check failed")
    return first + [float(d[k-1]) for k in cuts]

def main(path, results, output):
    X, _, _, W = reference(path, results)
    P = np.fromfile(results / "P.bin", "<f8").reshape(N, -1).T
    if P.shape != (2048, 200) or not np.isfinite(P).all():
        raise ValueError("Unexpected pressure record")
    rows = [[0] + residuals(P, W)]
    for seed, A in zip(SEEDS, candidates(path, X)):
        WT = svd(A, full_matrices=False, lapack_driver="gesdd")[2]
        rows.append([seed] + residuals(P, WT.T))
    with output.open("x", newline="") as f:
        out = csv.writer(f)
        out.writerow(["seed", "rank10", "rank1", "rank0.1", "rank0.01"] +
                     ["residual" + str(i) for i in cuts])
        out.writerows(rows)
    changes = np.abs(np.array(rows)[1:, 5:] - np.array(rows)[0, 5:])
    print("First crossings and counts, candidates only",
          np.unique(np.array(rows, dtype=object)[1:, 1:5].astype(int), axis=0, return_counts=True))
    print("Largest absolute change at the eight cuts", changes.max())
    archived = Path(__file__).with_name("projection.csv")
    if archived.exists() and output.resolve() != archived.resolve():
        print("Byte match with archived results", archived.read_bytes() == output.read_bytes())

if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit("Usage: python3 projection.py SHEAR_HDF5 SHEAR_RESULTS NEW_CSV")
    main(*map(Path, sys.argv[1:]))
