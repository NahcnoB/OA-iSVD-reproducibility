"""Regenerate the 96-output tables from the full set of recorded row orders."""
import argparse
import csv
import hashlib
from pathlib import Path
from statistics import median
import tempfile
import numpy as np

ROOT = Path(__file__).resolve().parent
SEEDS = range(8101, 8121)
NAMES = {"P": 4260, "V": 8192}
COLS = range(324, 513, 4)
METHODS = "HRNZ"
RATIOS = ("N_R", "N_H", "Z_R", "Z_H", "R_H", "N_Z")


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def save(folder, name, records):
    path = folder / name
    if path.is_symlink():
        raise ValueError("Use regular files for the output tables")
    if path.exists():
        if rows(path) != [{k: str(v) for k, v in r.items()} for r in records]:
            raise ValueError(f"{name} already exists and differs")
    else:
        with path.open("x", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=records[0])
            writer.writeheader()
            writer.writerows(records)
    assert path.read_bytes() == (ROOT / name).read_bytes(), name


def pairs(table, seed):
    states = {(t["case"], t["key"], int(t["n"])): t for t in table if t["seed"] == str(seed)}
    assert set(states) == {(c, k, n) for c in NAMES for k in METHODS for n in COLS}
    for case in NAMES:
        for n in COLS:
            x = {k: states[case, k, n] for k in METHODS}
            values = {k: float(t["v"]) for k, t in x.items()}
            assert all(np.isfinite(v) and v > 0 for v in values.values())
            ratios = {key: values[key[0]] / values[key[-1]] for key in RATIOS}
            best = "".join(k for k in METHODS if values[k] == min(values.values()))
            unchanged = all(
                int(t["allow"]) == (k != "H") and int(t["repairs"]) == 0 and
                int(t["nR"]) == (n-320 if k != "H" else 0) and
                int(t["nH"]) == (n-320 if k == "H" else 0) and
                t["path"] == ("H" if k == "H" else "R") for k,t in x.items())
            yield dict(seed=seed, case=case, n=n, **values, **ratios, best=best,
                       N_lt_R=int(values["N"] < values["R"]),
                       Z_lt_R=int(values["Z"] < values["R"]),
                       H_lt_all=int(best == "H"), unchanged_routes=int(unchanged),
                       eV_max=max(values.values()), h_max=max(float(t["hmax"]) for t in x.values()))


def quantiles(values, label):
    keys = ("min", "p05", "q25", "median", "q75", "p95", "max")
    q = np.quantile(values, [0, .05, .25, .5, .75, .95, 1], method="linear")
    assert q[3] == median(values)
    return {label+"_"+k: float(v) for k,v in zip(keys, q)}


def summary(data):
    stats = dict(outputs=len(data),
                 N_lt_R=sum(x["N_lt_R"] for x in data),
                 N_eq_R=sum(x["N"] == x["R"] for x in data),
                 Z_lt_R=sum(x["Z_lt_R"] for x in data),
                 H_lt_N=sum(x["H"] < x["N"] for x in data),
                 H_lt_R=sum(x["H"] < x["R"] for x in data),
                 H_lt_Z=sum(x["H"] < x["Z"] for x in data),
                 N_lt_Z=sum(x["N"] < x["Z"] for x in data),
                 H_lt_all=sum(x["H_lt_all"] for x in data),
                 ties_for_min=sum(len(x["best"]) > 1 for x in data),
                 unchanged_routes=sum(x["unchanged_routes"] for x in data),
                 eV_max=max(x["eV_max"] for x in data),
                 h_max=max(x["h_max"] for x in data))
    for key in RATIOS:
        stats.update(quantiles([x[key] for x in data], key))
    return stats


def calculate(source, out):
    table = rows(source / "outputs.csv")
    if len(table) != 384 * (len(SEEDS)+1):
        raise ValueError("Full summaries require the original order and all 20 permutations")
    hashes = rows(source / "permutations.csv")
    assert len(hashes) == 40 and hashes == rows(ROOT / "permutations.csv")
    for item in hashes:
        m, s = NAMES[item["case"]], int(item["seed"])
        indices = np.random.default_rng(s).permutation(m)
        assert int(item["m"]) == m
        assert hashlib.sha256(indices.astype("<i8").tobytes()).hexdigest() == item["permutation_sha256"]
    baseline = list(pairs(table, "original"))
    data = [r for s in SEEDS for r in pairs(table, s)]
    assert len(baseline) == 96 and len(data) == 1920
    groups, per_seed, per_prefix, distributions = [], [], [], []
    for case in ("P", "V", "both"):
        def select(items):
            return [t for t in items if case == "both" or t["case"] == case]
        sub = select(data)
        groups.append(dict(order="original", case=case, **summary(select(baseline))))
        pooled = dict(order="permuted", case=case, **summary(sub))
        groups.append(pooled)
        by_seed = [dict(seed=s, case=case, **summary([x for x in sub if x["seed"] == s])) for s in SEEDS]
        per_seed.extend(by_seed)
        distribution = dict(case=case, permutations=len(SEEDS),
                            all_N_lt_R=sum(t["N_lt_R"] == t["outputs"] for t in by_seed),
                            all_Z_lt_R=sum(t["Z_lt_R"] == t["outputs"] for t in by_seed),
                            all_H_lt_all=sum(t["H_lt_all"] == t["outputs"] for t in by_seed))
        for k in RATIOS:
            distribution.update(quantiles([t[k+"_median"] for t in by_seed], k+"_med"))
        distributions.append(distribution)
        if case != "both":
            per_prefix.extend(dict(case=case, n=n, **summary([x for x in sub if x["n"] == n])) for n in COLS)
    for t in groups:
        print(t["order"], t["case"], "matched requests", t["outputs"],
              "N<R", t["N_lt_R"], "Z<R", t["Z_lt_R"], "H smallest", t["H_lt_all"],
              "N/R median", t["N_R_median"], "N/H median", t["N_H_median"])
    for name, items in (("baseline_paired", baseline), ("paired", data), ("by_seed", per_seed),
                        ("by_prefix", per_prefix), ("pooled", groups), ("seed_medians", distributions)):
        save(out, name+".csv", items)
    print("PASS. All six tables match the supplied records byte for byte.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", nargs="?", type=Path, default=ROOT)
    source = parser.parse_args().folder.resolve()
    if source == ROOT:
        with tempfile.TemporaryDirectory() as folder:
            calculate(source, Path(folder))
    else:
        calculate(source, source)
