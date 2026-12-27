"""Offline R7 verification. Use a clean extraction and Python with assertions."""
from pathlib import Path
from statistics import mean
import argparse
import csv
import hashlib
import json
import math
import os
import random
import subprocess
import sys

if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
    raise SystemExit("Run without -O, -OO or PYTHONOPTIMIZE.")
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
ROOT = Path(__file__).resolve().parent
CM = ROOT / "work/experiments"
R = CM / "rev7"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def rows(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def close(a, b, tol=2e-11, atol=0.):
    assert math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, rel_tol=tol, abs_tol=atol), (a, b)


def manifest():
    file = ROOT / "SHA256SUMS.txt"
    names = set()
    for line in file.read_text(encoding="utf-8").splitlines():
        expected, name = line.split("  ", 1)
        path = ROOT / name
        assert path.resolve().is_relative_to(ROOT) and not path.is_symlink() and path.is_file(), name
        assert name not in names and path.relative_to(ROOT).as_posix() == name and sha(path) == expected, name
        names.add(name)
    files = {p.relative_to(ROOT).as_posix() for p in ROOT.rglob("*") if p != file and p.is_file()}
    assert files == names, ("Use a clean extraction", files ^ names)
    print(f"Checked SHA-256 and membership for all {len(names)} files.", flush=True)


def maps():
    folder = R / "map"
    old = CM / "rev6/precision"
    signed = load(folder / "map_review.json")
    precision = load(old / "results.json")
    dense, = (r for r in rows(CM / "rev4/kernels/maps.csv") if r["solver"] == "dense")
    close(signed["baseline_error_over_batch"], float(dense["map_rel"]))
    close(signed["baseline_residual_J"], float(dense["map_residual"]))
    assert float(dense["L_norm"]) > float(dense["j_norm"])
    doc = (folder / "intervention.tex").read_text(encoding="utf-8")
    def tex(x, digits=2):
        m, k = f"{x:.{digits}e}".split("e")
        assert m + r"\times10^{" + str(int(k)) + "}" in doc, (x, m, k)

    b = signed["baseline_error_over_batch"]
    assert f'{100*signed["baseline_residual_J"]:.3f}\\%' in doc
    for name in ("base", "round", "carry"):
        a, ref = signed["results"][name], precision["modes"][name]
        close(a["map_error"], ref["direct_map_rel"])
        close(a["gram"], ref["gram_final"], 1.e-8)  # BLAS vs compensated Gram
        close(a["P_residual_full"], ref["pressure_recon_rel_F"])
        close(a["selected_rank_map_error"]["6"], ref["leading_six_direct_rel"])
        close(a["selected_rank_map_error"]["200"], a["map_error"])
        close(a["reduction_factor"], b/a["map_error"])
        res = a["P_residual_first_20"]
        assert len(res) == 20 and all(0 < v <= 1 for v in res)
        hits = [next(i for i, v in enumerate(res, 1) if v <= t) for t in (.1, .01, .001, .0001)]
        assert hits == a["first_ranks"] == [5, 9, 15, 20]
        tex(res[-1])
        tex(a["selected_rank_map_error"]["20"])
        tex(a["map_error"])
        if name != "round":
            tex(ref["gram_final"], 4)
        if name == "base":
            continue
        fraction = a["map_error"]/b
        ratio = a["change_norm_over_old_error"]
        assert abs(1-fraction) <= ratio <= 1+fraction
        if name == "carry":
            assert f"{100*fraction:.2f}\\%" in doc
        e = {key: a["mismatch_"+key+"_over_observed_change"] for key in "JLG"}
        assert 0 < e["G"] < e["J"] < e["L"]
        for key in "JLG":
            assert f"{100*e[key]:.2f}\\%" in doc
        for key in "JL":
            mismatch = a["mismatch_"+key+"_over_old_error"]
            close(mismatch, ratio*e[key])
            initial = signed["baseline_residual_"+key]
            assert abs(initial-fraction) <= mismatch <= initial+fraction
        close(a["J_upper_over_old_error"], signed["baseline_residual_J"]+fraction)

    t = rows(old / "times.csv")
    lines = (old / "counters.log").read_text().splitlines()
    assert len(t) == 40 and len(lines) == 2*(len(t)+3)
    for i, item in enumerate(t, 3):  # Exclude the three diagnostic runs.
        c = list(map(int, lines[2*i].split(",")))
        assert c[:2] == [0,33] and len(c) == 10 and c[2::2] == c[3::2]
        assert min(c[2],c[6],c[8]) > 0 and c[4] >= 0 and item["p_only"] == "1"
        tag, pair, mode, wall, unit, check = lines[2*i+1].split()
        assert (tag, pair, mode, unit, check) == ("trial", item["pair"], item["mode"], "s", "P=1")
        close(float(wall), float(item["wall_s"]), 5.e-6)
    x, y = [[float(r["wall_s"]) for r in t if r["mode"] == key] for key in ("base", "carry")]
    paired = [j/i for i,j in zip(x,y)]
    assert f"{mean(x):.3f} and {mean(y):.3f}" in doc
    assert f"{mean(y)/mean(x):.2f}" in doc and f"{min(paired):.2f} to {max(paired):.2f}" in doc
    print("DGESDD pressure summaries, signed-change normalizations, ranks and timing records agree.", flush=True)


def check_plate():
    plate = R / "plate"
    data = plate / "rank_curve.csv"
    metrics = load(plate / "metrics.json")
    assert sha(data) == metrics["source_sha256"] == sha(CM / "rev6/ranktest/rank_curve.csv")
    assert load(ROOT / "publicplots/order.json") == [1,2,8,3,4,5,6,9,10,"plate",11,12,13,7]
    d = {(v["method"], int(v["r"])): v for v in rows(data)}
    assert len(d) == 800 and metrics["first_ranks"] == [5,9,15,20]
    for method in ("batch","OA","H","forced_R"):
        for rank in (20,32,128,200):
            v = d[method,rank]
            assert metrics["selected"][method][str(rank)] == {k:float(v[k]) for k in v if k not in ("method","r")}
    diff = max(abs(float(d["forced_R",i]["res_direct"])/float(d["OA",i]["res_direct"])-1) for i in range(1,200))
    close(diff, metrics["max_relative_residual_difference_through_199"])
    assert [i for i in range(1,201) if float(d["forced_R",i]["map_direct"]) > 1.e-6] == list(range(32,201))
    assert [i for i in range(1,201) if float(d["OA",i]["map_direct"]) > 1.e-8] == [128]
    assert all(float(d["forced_R",i]["map_dual"]) < 1.e-6 for i in range(1,201))
    subprocess.run([sys.executable,"-B","verify.py"],cwd=plate,check=True)


def transfer():
    work = R / "study"
    digest = {name: h for h, name in (line.split() for line in (work / "input.sha").read_text().splitlines())}
    assert digest["protocol.md"] == sha(work / "protocol.md") == (work / "lock.txt").read_text().splitlines()[1].split()[0]
    assert digest["plan.txt"] == sha(work / "plan.txt")
    assert digest["input.bin"] == "2a2b2b365e506057d47cf594db4222cd1a6f1317ccb688487e0dc5144e00b562"
    # Recreate the locked crossover order without loading the underlying measurements.
    rng = random.Random(271226)
    plan = []
    for schedule in "AB":
        for _ in range(2):
            seq = rng.sample("OTNHR", 5)
            for s in [seq, seq[::-1]]:
                plan.extend((schedule, "".join(s[j:]+s[:j])) for j in range(5))
    rng.shuffle(plan)
    assert (work / "plan.txt").read_text() == "".join(f"{k} {v}\n" for k,v in plan)
    assert all(line.startswith("0,33,") for line in (work / "counters.csv").read_text().splitlines())
    subprocess.run([sys.executable,"-B","analyze.py","--verify"],cwd=work,check=True)


def native_map(working_copy):
    # Optional, only after regenerating the factor files in another extraction.
    p = subprocess.run([sys.executable, "-B", str(R / "map/audit_maps.py"), "--archive",
                        str(working_copy.resolve() / "work/experiments")],check=True,capture_output=False,stdout=subprocess.PIPE,text=True)
    observed = json.loads(p.stdout)
    def compare(x,y):
        if isinstance(x,dict):
            assert x.keys() == y.keys()
            for k in x: compare(x[k], y[k])
        elif isinstance(x,list):
            assert len(x) == len(y)
            for v,w in zip(x,y): compare(v,w)
        elif isinstance(x,float):
            close(x,y,1.e-8,1.e-17)
        else:
            assert x == y
    compare(load(R / "map/map_review.json"), observed)
    print("Matched the independent pressure calculation from the supplied native states.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native-map",type=Path,metavar="WORKING_COPY",help="also compare regenerated pressure factors from a second extraction")
    args = parser.parse_args()
    manifest()
    subprocess.run([sys.executable,"-B","verify_R6.py"],cwd=ROOT,check=True)
    maps()
    check_plate()
    transfer()
    if args.native_map:
        native_map(args.native_map)
    print("R7 archived checks passed.")
