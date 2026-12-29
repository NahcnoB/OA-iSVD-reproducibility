"""Check all map errors by high-precision Gram products and Cholesky factors."""
import csv
from pathlib import Path
import subprocess

import numpy as np
from scipy.linalg import eigh


def path(*cmd):
    return subprocess.check_output(cmd, text=True).strip()


def spectral_norm(a):
    n = len(a)
    top = eigh(a @ a.T, subset_by_index=(n-1, n-1), eigvals_only=True)[0]
    assert np.isfinite(top) and top > 0
    return np.sqrt(top)


def cross_check(work, velocity, pressure, out):
    with (out / "reference.csv").open() as f:
        ref = {int(t["n"]): t for t in csv.DictReader(f)}
    gmp = path("brew", "--prefix", "gmp")
    sdk = path("xcrun", "--show-sdk-path")
    exe = work / "tmp/verify"
    source = Path(__file__).resolve().with_suffix(".cpp")
    subprocess.run(["clang++", "-isystem", sdk+"/usr/include/c++/v1", "-O3", "-std=c++17",
                    "-Wno-deprecated-literal-operator", "-I"+gmp+"/include", source,
                    "-L"+gmp+"/lib", "-lgmpxx", "-lgmp", "-o", exe], check=True)
    data = subprocess.check_output([exe, velocity, work / "tmp"], cwd=work)
    assert len(data) == sum(5 * n*n*8 for n in range(80, 201, 20))
    rows = []
    offset = 0
    for n in range(80, 201, 20):
        p = pressure[:, :n].copy(order="F")
        p -= p.mean(axis=1, keepdims=True)
        rp = np.linalg.qr(p, mode="r")
        factors = np.frombuffer(data, dtype="<f8", count=5*n*n, offset=offset).reshape(5, n, n)
        offset += factors.nbytes
        assert np.isfinite(factors).all()
        den = spectral_norm(rp @ factors[0])
        for method, c in zip("BHRN", factors[1:]):
            err = spectral_norm(rp @ c) / den
            rel = abs(err/float(ref[n][method])-1)
            rows.append([n, method, err, rel])
            print(n, method, "GMP", err, "relative difference", rel)
    worst = max(t[-1] for t in rows)
    print("Largest relative difference in 28 errors", worst)
    assert len(rows) == 28 and worst < 2.16e-10
    with (out / "cholesky.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(("n", "method", "alternate", "relative_difference"))
        writer.writerows(rows)
