"""Check the two numerical records and summarize paired full-order map errors."""
import csv
from math import isclose, isfinite
from pathlib import Path
from statistics import median
import sys


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def main(root):
    ref = read(root / "reference.csv")
    alt = read(root / "cholesky.csv")
    prefixes = list(range(80, 201, 20))
    assert [int(r["n"]) for r in ref] == prefixes
    assert [(int(r["n"]), r["method"]) for r in alt] == [
        (n, method) for n in prefixes for method in "BHRN"]
    errors = {(int(r["n"]), r["method"]): float(r["alternate"]) for r in alt}
    discrepancies = []
    ratios = {"N_over_R": [], "H_over_R": [], "N_over_H": [],
              "N_over_R_batch": [], "H_over_R_batch": []}
    ratios_gmp = {k: [] for k in ratios if not k.endswith("_batch")}
    print("Relative spectral errors at full order for each prefix")
    print("  n        batch  H (retained)             R             N       N/R       N/H")
    for row in ref:
        n = int(row["n"])
        r = {key: float(val) for key, val in row.items()}
        assert all(isfinite(v) and v > 0 for v in r.values())
        assert r["inverse_residual_bound"] < 3e-78
        for method in "BHRN":
            e = errors[n, method]
            delta = abs(e/r[method]-1)
            assert isfinite(e) and 0 < e and delta < 2.16e-10
            discrepancies.append(delta)
            if method != "B":
                assert abs(r[method+"_batch"] - r[method+"_logged"]) < 5e-14
        for key in ratios:
            a, b = key.removesuffix("_batch").split("_over_")
            suffix = "_batch" if key.endswith("_batch") else ""
            ratio = r[a+suffix] / r[b+suffix]
            assert isclose(ratio, r[key], rel_tol=1e-15)
            ratios[key].append(ratio)
            if not suffix:
                check = errors[n, a] / errors[n, b]
                assert isclose(ratio, check, rel_tol=5e-10) and (ratio < 1) == (check < 1)
                ratios_gmp[key].append(check)
        print(f"{n:3}", *(f"{r[m]:13.6e}" for m in "BHRN"),
              f"{r['N_over_R']:9.6f}", f"{r['N_over_H']:9.6f}")
    assert discrepancies == [float(r["relative_difference"]) for r in alt]
    for label, data in (("Fixed-point inverse", ratios), ("GMP Cholesky", ratios_gmp)):
        print(label, "(paired ratios)")
        for key, a in data.items():
            print(f"  {key:17} range {min(a):.8f} to {max(a):.8f}, median {median(a):.8f},",
                  f"{sum(t<1 for t in a)} of 7 below one")
        reductions = [100*(1-v) for v in data["N_over_R"]]
        print(f"  Reduction from R to N, median {median(reductions):.2f}%,",
              f"range {min(reductions):.2f}% to {max(reductions):.2f}%")
    print("Largest relative difference between the two calculations", max(discrepancies))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Python assertions are required")
    if len(sys.argv) > 2:
        raise SystemExit("Usage: python3 -B entry/report.py [RESULTS_DIRECTORY]")
    main(Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).resolve().parent)
