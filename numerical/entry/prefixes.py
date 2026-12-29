"""Full-order map errors at seven conversions using a refined Gram inverse."""
import csv
from pathlib import Path
import sys

import numpy as np
from numpy.linalg import norm
from scipy.linalg import svdvals

SHEAR = Path(__file__).resolve().parents[1] / "shear"
sys.path.insert(0, str(SHEAR))
import response as exact
sys.path.pop(0)
assert Path(exact.__file__).resolve() == SHEAR / "response.py"

BITS = 280                         # fractional bits in the inverse
exact.B = 260                      # fractional bits in W times inverse Sigma
multiply = exact.multiply


def read_csv(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def factors(work, n, name):
    data = np.fromfile(work / "tmp" / f"{n}{name}.bin", "<f8")
    # The remaining eight n by n blocks are diagnostics from the archive.
    assert data.size == n * (1 + 5700 + 9*n) and np.isfinite(data).all()
    s = data[:n]
    u = data[n:5701*n].reshape(n, 5700).T
    w = data[5701*n:5701*n+n*n].reshape(n, n).T
    assert min(s) > 0 and np.all(np.diff(s) <= 0)
    return s, u, w


def floating(a, bits):
    return np.ldexp(np.array(a, dtype="d"), -bits)


def qr(a):
    return np.linalg.qr(a, mode="r")


def op(a):
    return svdvals(a)[0]


def inverse(g, gb, w, s):
    """Refine Y on a fixed grid. The integer product gives the exact residual."""
    n = len(g)
    y, ye = exact.dyadic((w/(s*s)) @ w.T)
    assert BITS >= ye
    y = y << (BITS-ye)
    h = gb + BITS
    identity = np.eye(n, dtype="int64").astype(object) << h
    for _ in range(14):
        residual = identity - multiply(g, y)
        # n times the largest absolute entry bounds the spectral norm.
        bound = n * int(max(abs(residual).flat))
        if bound < 1 << (h-216):
            return y, bound / 2**h
        if norm(floating(residual, h)) >= 1:
            raise ArithmeticError("Inverse refinement outside convergence guard")
        y += (multiply(y, residual) + (1 << (h-1))) >> h
    raise ArithmeticError("Inverse refinement did not converge")


def calculate(work, x, pressure, out):
    logged = {(int(a["n"]), a["method"]): float(a["map_batch"])
              for a in read_csv(work / "pressure.csv")}
    final = read_csv(SHEAR / "wake_records/curves.csv")[-1]
    assert int(final["rank"]) == 200
    xi, xb = exact.dyadic(x)
    gram = multiply(xi.T, xi)
    assert np.array_equal(gram, gram.T)
    rows = []
    for n in range(80, 201, 20):
        p = pressure[:, :n].copy(order="F")
        p -= p.mean(axis=1, keepdims=True)
        rp = qr(p)
        sb, _, wb = factors(work, n, "B")
        y, bound = inverse(gram[:n, :n], 2*xb, wb, sb)
        assert bound < 3e-78
        e = xb + BITS
        # Z = XY. Keep the integer arrays until after taking the difference.
        z_integer = multiply(xi[:, :n], y)
        z = floating(z_integer, e)
        den = op(rp @ qr(z).T)
        assert np.isfinite(den) and den > 0
        grid = op(rp) * (norm(z)*bound/(1-bound) + 2*np.sqrt(n)*n*2**(-exact.B-1)) / den
        row = dict(n=n, norm_reference=den, inverse_residual_bound=bound,
                   relative_grid_effect=grid)
        for method in "BHRN":
            s, u, w = factors(work, n, method)
            if method == "H":
                sh, uh = s, u
            if method in "RN":
                assert np.array_equal(s, sh)
                if method == "R":
                    assert np.array_equal(u, uh)
            ui, ue = exact.dyadic(u)
            wi, we = exact.dyadic(w)
            assert norm(u) <= 2*np.sqrt(n) and ue + exact.B <= e
            k = exact.coeff(wi, we, s)
            a = multiply(ui, k.T) << (e-ue-exact.B)
            row[method] = op(rp @ qr(floating(a-z_integer, e)).T) / den
            if method == "B":
                batch = a
                batch_norm = op(rp @ qr(floating(a, e)).T)
            else:
                gap = op(rp @ qr(floating(a-batch, e)).T) / batch_norm
                row[method+"_batch"] = gap
                row[method+"_logged"] = logged[n, method]
                assert abs(gap - logged[n, method]) < 5e-14
        if n == 200:
            # The retained state follows OA. The fixed-H curve has a different history.
            for method, curve in (("B", "batch"), ("H", "oa")):
                difference = abs(row[method]/float(final[curve])-1)
                print("Terminal check against", curve, "relative difference", difference)
                assert difference < 1e-11
        for m in ("N", "H"):
            row[m+"_over_R"] = row[m] / row["R"]
            row[m+"_over_R_batch"] = row[m+"_batch"] / row["R_batch"]
        row["N_over_H"] = row["N"] / row["H"]
        rows.append(row)
        print(n, "B H R N", *(row[k] for k in "BHRN"), "inverse residual bound", bound)
    with (out / "reference.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
