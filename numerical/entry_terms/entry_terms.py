"""Full-order pressure map change on conversion from a copied H state to R.

Run from the numerical supplement root with Python assertions enabled.
    python3 -Bu entry/run.py ARCHIVE WAKE_MAT NEW_OUTPUT --keep-states
    python3 -Bu entry_terms/entry_terms.py NEW_OUTPUT

Read only the outputs of the first command. Write NEW_OUTPUT/entry_terms.csv.
Each map uses all modes before the next append. The signed matrix identity is
verified with integer products. The final QR reductions and norms use binary64.
"""
import csv
import hashlib
import os
from pathlib import Path
import sys

for key in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.linalg import svdvals



def factors(work, n, branch):
    a = np.fromfile(work / f"{n}{branch}.bin", "<f8")
    assert np.isfinite(a).all() and a.size == n * (5701 + 9*n)
    s = a[:n]
    u = a[n:n*5701].reshape(n, 5700).T
    w, _, _, _, es, d, a_z, c, z = a[n*5701:].reshape(9, n, n).transpose(0, 2, 1)
    return s, u, w, c, z, es, d, a_z


def evaluate(work, pressure, out, reference, exact):
    with reference.open() as f:
        rows = list(csv.DictReader(f))
    assert [int(r["n"]) for r in rows] == list(range(80, 201, 20))
    mul = exact.multiply
    results = []
    for row in rows:
        n = int(row["n"])
        s, u, v, c, *_ = factors(work, n, "H")
        sr, ur, w, cr, z, es, d, a_z = factors(work, n, "R")
        sn, un, *_ = factors(work, n, "N")
        assert np.array_equal(s, sr) and np.array_equal(s, sn)
        assert np.array_equal(u, ur) and np.array_equal(c, cr)
        assert not np.array_equal(u, un)
        # One common scale 2^k. D, J and E have scales 2^(2k), 2^(3k) and 2^(2k).
        arrays = [exact.dyadic(x) for x in (s, v, w, c, z)]
        k = max(j for _, j in arrays)
        si, vi, wi, ci, zi = [x << (k-j) for x, j in arrays]
        di = mul(ci.T, ci) - (np.eye(n, dtype="int64").astype(object) << (2*k))
        ji = (zi << (2*k)) - mul(ci*si, vi.T)
        ei = wi*si - mul(zi.T, ci)

        # The three integer terms sum exactly to (W-V) Sigma at scale 2^(4k).
        rotation = mul(vi*si, di)
        formation = mul(ji.T, ci)
        output = ei << (2*k)
        total = rotation + formation + output
        assert np.array_equal(((wi-vi)*si) << (2*k), total)

        def fp(a, bits):
            return np.ldexp(a.astype(float), -bits)

        # Compare with two-component quantities stored separately by entry.cpp.
        old = max(np.linalg.norm(x-y)/np.linalg.norm(y) for x, y in (
            (fp(di, 2*k), d), (fp(formation, 4*k)/s, a_z), (fp(ei, 2*k)/s, es)))
        assert old < 1e-13
        p = pressure[:, :n].copy(order="F")
        p -= p.mean(1, keepdims=True)
        rp = np.linalg.qr(p, mode="r")
        ru = np.linalg.qr(u, mode="r")

        def map_norm(a):
            return svdvals(rp @ (fp(a, 4*k)/s**2) @ ru.T)[0]

        change = map_norm(total)
        distance = change / float(row["norm_reference"])
        h, r = float(row["H"]), float(row["R"])
        assert abs(r-h) <= distance <= r+h
        residual = map_norm(formation+output)/change
        print(f"n={n:3d}  relative residual {100*residual:.8f}%")
        results.append(dict(
            n=n, exact_matrix_identity=True, old_components_relative_difference=old,
            change_over_reference=distance, D_over_change=map_norm(rotation)/change,
            J_over_change=map_norm(formation)/change, E_over_change=map_norm(output)/change,
            JE_over_change=residual,
            h=np.finfo(float).eps*np.sqrt(n)*s[0]/s[-1]))
    with (out / "entry_terms.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(results[0]))
        writer.writeheader()
        writer.writerows(results)
    lo, med, hi = 100*np.quantile([r["JE_over_change"] for r in results], [0, .5, 1])
    print(f"Seven exact identities. Spatial term only. Median {med:.2f}%, range {lo:.2f} to {hi:.2f}%.")


def main():
    if not __debug__:
        raise RuntimeError("Python assertions are required")
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python3 -Bu entry_terms/entry_terms.py NEW_OUTPUT")
    folder = Path(__file__).resolve().parent
    out = Path(sys.argv[1]).resolve()
    if out == folder:
        raise ValueError("Use the output directory created by entry/run.py")
    shear = (folder.parent / "shear").resolve()
    sys.path.insert(0, str(shear))
    import response as exact
    sys.path.pop(0)
    assert Path(exact.__file__).resolve() == shear / "response.py"
    states = out / "states"
    raw = (states / "P.bin").read_bytes()
    assert hashlib.sha256(raw).hexdigest() == "d9754a413a0bfc2fd4b37d7c84672cae556ac04908144d1c5eca49ef8b268b1b"
    pressure = np.frombuffer(raw, "<f8").reshape(200, 2850).T
    evaluate(states, pressure, out, out / "reference.csv", exact)
    with (folder / "entry_terms.csv").open() as f:
        expected = list(csv.DictReader(f))
    with (out / "entry_terms.csv").open() as f:
        observed = list(csv.DictReader(f))
    assert len(observed) == len(expected) == 7
    for observed_row, expected_row in zip(observed, expected):
        assert observed_row["n"] == expected_row["n"]
        assert observed_row["exact_matrix_identity"] == "True"
        for field in ("change_over_reference", "D_over_change", "J_over_change",
                      "E_over_change", "JE_over_change", "h"):
            np.testing.assert_allclose(float(observed_row[field]), float(expected_row[field]),
                                       rtol=1e-10, atol=0)
    print("PASS. All map ratios agree with the distributed table.")


if __name__ == "__main__":
    main()
