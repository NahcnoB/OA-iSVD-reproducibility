"""Direct pressure-map errors for eight shear velocity-row permutations.

python3 -Bu permute.py ARCHIVE SHEAR_RESULTS NEW_OUTPUT
SHEAR_RESULTS is the completed directory from shear/reproduce.py.
Use --shear-code to select a standalone copy of the shear source directory.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile

for var in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OMP_THREAD_LIMIT",
            "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[var] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
import numpy as np
import scipy

M, N, CUT = 4096, 200, 139
SEEDS = range(1226, 1234)
METHODS = {"oa":"oa", "batch":"batch", "H":"explicit"}
PIN = {
    "X.bin":"f209fd14f8f39e2e07038be30d522038fa345adc399733b4ef4782785e226c5f",
    "P.bin":"177c96a15d55bb7281215135d6d3bf67412d8fce7b11159ba98b3af7c8e247d2",
    "high.npz":"16b21da51ffb1b2893420cb51e6bfe7d030df8fcee8602bbb0a24cdb3224b939",
    "coefficients.txt":"e9a0bbdb677e462e9cc5f904d73faa603426b0477ed9a348683df35a8335c3ab",
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def make_factors(source, repo, X, dest, seed):
    folder = dest / ("original" if seed is None else str(seed))
    folder.mkdir()
    perm = np.arange(M) if seed is None else np.random.default_rng(seed).permutation(M)
    assert np.array_equal(np.sort(perm),np.arange(M))
    np.asarray(perm,dtype="<i8").tofile(folder/"rows.bin")
    velocity = folder/"X.bin"
    np.asarray(X[perm,:].T,dtype="<f8",order="C").tofile(velocity)
    subprocess.run([sys.executable, "-Bu", source/"factors/run.py", repo, velocity,
                    str(N), folder/"factors"], check=True, cwd=folder)


def prepare():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("shear_results",type=Path)
    p.add_argument("new_output",type=Path)
    p.add_argument("--shear-code",type=Path,default=Path(__file__).resolve().parents[1])
    args = p.parse_args()
    source, repo, original, out = (s.resolve() for s in
        (args.shear_code, args.archive, args.shear_results, args.new_output))
    if not __debug__ or out.exists() or any(s in out.parents for s in [source,repo,original]):
        p.error("Use assertions and a new output directory outside all source/input directories")
    assert all(sha(original/k)==v for k,v in PIN.items())
    out.mkdir(parents=True)
    return source, repo, original, out


def analyze(source, original, store, out):
    sys.path.insert(0,str(source))
    import response as R
    assert R.B==180 and all(sha(original/k)==v for k,v in PIN.items())
    records = source/"records"
    assert sha(original/"curves.csv")==sha(records/"curves.csv")
    base = np.genfromtxt(original/"curves.csv", names=True, delimiter=",")
    X = np.fromfile(original/"X.bin", "<f8").reshape(N,M).T
    P = np.fromfile(original/"P.bin", "<f8").reshape(N,2048).T
    with np.load(original/"high.npz") as h:
        U0,Ulo,s0,slo = (h[k] for k in ("U","Ulo","s","slo"))
    K0 = np.array([[int(t) for t in line.split()] for line in
                   (original/"coefficients.txt").read_text().splitlines()],dtype=object)
    Pi,pe = R.dyadic(P)
    parts = R.digits(Pi)
    F0 = R.pressure_product(parts,pe,K0)
    den = R.prefix_norms(F0,U0,1)
    np.testing.assert_allclose(den,base["denominator"],rtol=5e-13,atol=0)
    assert np.array_equal(s0,base["sigma"]) and np.all(den>0)
    gap = 1-s0[1:]/s0[:-1]
    order = np.argsort(np.argsort(gap))+1
    assert order[CUT-1]==1
    details = dict(input_sha256=PIN, shape_X=list(X.shape), shape_P=list(P.shape),
                   python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                   factor_seed=1226, control="original", n0=32, permutations="numpy.default_rng(seed).permutation(4096)",
                   min_gap_rank=CUT, min_gap=float(gap[CUT-1]),
                   code_sha256={k:sha(source/k) for k in ("factors/run.py","factors/driver.inc",
                                 "factors/headers.json","response.py","integer_products.py")}, runs={})
    paths = json.loads((records/"factors/factors.json").read_text())["paths"]
    def route(trace):
        with trace.open() as f:
            return [tuple(list(row.values())[:12]) for row in csv.DictReader(f)]
    expected = route(records/"factors/trace.csv")
    rows, curves = [], []
    for seed in [None,*SEEDS]:
        label = "original" if seed is None else str(seed)
        folder = store/label
        files = folder/"factors"
        perm = np.fromfile(folder/"rows.bin","<i8")
        assert np.array_equal(perm, np.arange(M) if seed is None else np.random.default_rng(seed).permutation(M))
        inv = np.argsort(perm)
        Xp = np.fromfile(folder/"X.bin","<f8").reshape(N,M).T
        assert np.array_equal(Xp[inv],X)
        info = json.loads((files/"factors.json").read_text())
        assert info["paths"]==paths and route(files/"trace.csv")==expected
        assert info["velocity_sha256"]==sha(folder/"X.bin")
        assert info["seed"]==1226 and info["n0"]==32
        meta = dict(paths=paths, route_matches_original=True, trace_sha256=sha(files/"trace.csv"),
                    rows_sha256=sha(folder/"rows.bin"), X_sha256=info["velocity_sha256"], methods={})
        details["runs"][label] = meta
        E = {}
        for name,file in METHODS.items():
            path = files/(file+".bin")
            assert sha(path)==info["factor_sha256"][file]
            if seed is None:
                assert sha(path)==sha(original/path.name)
            # Determine signs in permuted coordinates, then restore the original rows.
            s,Up,W = R.read_factors(path,U0[perm])
            U = np.asfortranarray(Up[inv])
            overlap = np.sum(U*U0,axis=0)
            assert np.all(overlap>0)
            dU = (U-U0)-Ulo
            Wi,we = R.dyadic(W)
            K = R.coeff(Wi,we,s)
            dF = R.pressure_product(parts,pe,K-K0)
            e = R.error_curve(dF,F0,dU,U0,den)
            assert np.isfinite(e).all() and (e>0).all()
            if seed is None:
                np.testing.assert_allclose(e,base[name],rtol=5e-12,atol=0)
            k = int(e.argmax())+1
            checks = {}
            for r in sorted({CUT,CUT+1,k,min(k+1,N),N}):
                v = R.reverse_norm(dF[:,:r],F0[:,:r],dU[:,:r],U[:,:r])/den[r-1]
                diff = abs(float(v/e[r-1])-1)
                assert diff<=5e-10
                checks[str(r)] = diff
            E[name] = e
            meta["methods"][name] = dict(factor_sha256=sha(path), reverse_relative_difference=checks,
                   max_rel_sigma=float(np.max(np.abs((s-s0)-slo)/s0)),
                   min_spatial_overlap=float(overlap.min()),
                   relative_reconstruction=float(np.linalg.norm((U*s)@W.T-X)/np.linalg.norm(X)))
            if seed is None:
                meta["methods"][name]["max_rel_curve_difference"] = float(abs(e/base[name]-1).max())
            print(label,name,"peak",k,"order",order[k-1] if k<N else None,
                  "maximum",e.max(),"139/140",e[CUT-1]/e[CUT],flush=True)
        b,a,h = E["batch"],E["oa"],E["H"]
        for name,e in E.items():
            k = int(e.argmax())+1
            rows.append(dict(seed=label,method=name,peak_rank=k,maximum=e.max(),median=np.median(e),
                   gap_order=order[k-1] if k<N else "",gap=gap[k-1] if k<N else "",
                   peak_ratio=e[k-1]/e[k] if k<N else "",rank139=e[CUT-1],rank140=e[CUT],
                   ratio_139_140=e[CUT-1]/e[CUT],rank200=e[-1],
                   below_batch=int(sum(e<b)),below_H=int(sum(e<h)),below_oa=int(sum(e<a))))
        curves.extend(dict(seed=label,rank=r+1,sigma=s0[r],next_gap=gap[r] if r<N-1 else "",
                           denominator=den[r],oa=a[r],batch=b[r],H=h[r]) for r in range(N))
        R.write_csv(out/"summary.csv", rows)
        R.write_csv(out/"curves.csv", curves)
        (out/"details.json").write_text(json.dumps(details,indent=2,allow_nan=False)+"\n")
    return rows,curves


def totals(rows, curves, out):
    """Count only the eight permutations. The unpermuted control stays separate."""
    def limits(x):
        return [float(min(x)),float(max(x))]
    stats = {}
    for name in METHODS:
        selected = [r for r in rows if r["method"]==name and r["seed"]!="original"]
        assert [int(r["seed"]) for r in selected]==list(SEEDS)
        peaks = [int(r["peak_rank"]) for r in selected]
        ranks = [int(r["gap_order"] or 0) for r in selected]
        ratios = [float(r["ratio_139_140"]) for r in selected]
        stats[name] = dict(peak_ranks=peaks,gap_orders=[v or None for v in ranks],
            at_min_gap=peaks.count(CUT),among_five_smallest_gaps=sum(0<v<=5 for v in ranks),
            terminal_peaks=peaks.count(N),rank139_over_rank140=limits(ratios),
            ratio_ge_three=sum(v>=3 for v in ratios),ratio_gt_one=sum(v>1 for v in ratios),
            **{k+"_range":limits([float(r[k]) for r in selected]) for k in
               ("maximum","rank139","rank140","rank200")})
    E = {m:np.array([float(r[m]) for r in curves if r["seed"]!="original"]).reshape(len(SEEDS),N)
         for m in METHODS}
    for m,n in [("oa","batch"),("H","batch"),("oa","H")]:
        wins = E[m]<E[n]
        stats[m+"_lt_"+n] = dict(ranks_per_seed=wins.sum(axis=1).tolist(),total=int(wins.sum()),
            wins_all_seeds=int(np.sum(wins.all(axis=0))), wins_no_seed=int(np.sum(~wins.any(axis=0))),
            at_139=int(wins[:,CUT-1].sum()), at_140=int(wins[:,CUT].sum()),at_200=int(wins[:,-1].sum()),
            smaller_peak=int(np.sum(E[m].max(axis=1)<E[n].max(axis=1))))
    (out/"totals.json").write_text(json.dumps(stats,indent=2,allow_nan=False)+"\n")
    print(json.dumps(stats,indent=2,allow_nan=False))


def main():
    source,repo,original,out = prepare()
    X = np.fromfile(original/"X.bin","<f8").reshape(N,M).T
    # The archived factor program also emits an unused CGS2 control.
    # No CGS2, inverse-transpose or timing comparison is made here.
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        store = Path(tmp)
        for seed in [None,*SEEDS]:
            print("Factoring",seed if seed is not None else "original",flush=True)
            make_factors(source,repo,X,store,seed)
        rows,curves = analyze(source,original,store,out)
        totals(rows,curves,out)


if __name__=="__main__":
    main()
