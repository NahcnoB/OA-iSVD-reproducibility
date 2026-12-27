"""Reconstruct two ranks of one archived schedule-B output, without timing."""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile

for key in ("OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "VECLIB_MAXIMUM_THREADS",
            "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
os.environ.update(OMP_WAIT_POLICY="PASSIVE", KMP_BLOCKTIME="0")
os.environ.pop("POD_CORE_RECORD", None)
import numpy as np

M, N = 4048, 182
SOURCE = Path(__file__).resolve().parent
TOL = dict(x=1e-12, u=1e-11, v=1e-11, s=1e-10, top=1e-11)


def rows(p):
    with p.open(newline="") as f:
        return list(csv.DictReader(f))


def factors(p):
    a = np.fromfile(p, dtype="<f8")
    if a.size != N * (1 + M + N) or not np.isfinite(a).all():
        raise ValueError("Invalid factor array")
    s, u, v = np.split(a, [N, N*(M+1)])
    return s, u.reshape(M, N, order="F"), v.reshape(N, N, order="F")


def verify(work, study, output):
    archived = [r for r in rows(study/"audit.csv") if (r["case"],r["method"]) == ("B","O")]
    actual = rows(work/"replay.csv")
    if len(archived) != 288 or len(actual) != 288:
        raise ValueError("Incomplete audit")
    emitted = []
    for n, (a, b) in enumerate(zip(archived, actual), 33):
        if int(b["n"]) != n or b["r99"] != b["batch99"]:
            raise ValueError(f"Incorrect index or energy rank at n={n}")
        for key in ("n","q","emit","route","repair","lock","probe","r99","batch99"):
            if a[key] != b[key]:
                raise ValueError(f"Archive mismatch at n={n} for {key}")
        if b["emit"] == "1":
            emitted.append(b)
            for key, limit in TOL.items():
                if not 0 <= float(b[key]) <= limit:
                    raise ValueError(f"Failed {key} at n={n}")
    rank = np.array([int(r["r99"]) for r in actual])
    emit = np.array([r["emit"]=="1" for r in actual])
    if len(emitted) != 90 or [(int(r["n"]), int(r["r99"]), r["route"]) for r in emitted
                              if 176 <= int(r["n"]) <= N] != [(176,117,"H"),(182,120,"R")]:
        raise ValueError("Unexpected output sequence")

    X = np.fromfile(work/"input.bin", dtype="<f8").reshape(320, M)[:N].T
    s, U, V = factors(work/"oa.bin")
    d, P, Q = factors(work/"batch.bin")
    norm = np.linalg.norm
    fields = dict(X=X, s=s, rank=rank, emit=emit)
    stats = {
        "input_sha256": hashlib.sha256((work/"input.bin").read_bytes()).hexdigest(),
        "case": "B", "method": "O", "n": N, "raw_frame_one_based": 256+N,
        "archive_steps_matched": len(actual), "output_probes_matched": len(emitted),
        "r99_vs_batch_mismatches": 0,
        "max_over_outputs": {k:max(float(r[k]) for r in emitted) for k in TOL},
        "archive_diagnostics_bitwise_text_match": all(a[k]==b[k] for a,b in zip(archived,actual)
                                                     for k in [*TOL,"gap"]),
        "max_relative_singular_error_n182": float(np.max(np.abs(s/d-1))),
        "full_relative_F_n182": float(norm((U*s)@V.T-X)/norm(X)),
        "ranks": {}
    }
    for r in (117,120):
        Y = (U[:,:r]*s[:r])@V[:,:r].T
        Z = (P[:,:r]*d[:r])@Q[:,:r].T
        fields[f"Y{r}"] = Y
        R = X - Y
        stats["ranks"][str(r)] = {
            "energy_fraction": float((s[:r]@s[:r])/(s@s)),
            "total_F": float(norm(R)), "relative_F": float(norm(R)/norm(X)),
            "column182_l2": float(norm(R[:,-1])),
            "column182_relative_l2": float(norm(R[:,-1])/norm(X[:,-1])),
            "column182_vector_rms_cm_s": float(norm(R[:,-1])/np.sqrt(M//2)),
            "max_abs_difference_to_batch_cm_s": float(np.max(abs(Y-Z))),
            "relative_F_difference_to_batch": float(norm(Y-Z)/norm(Z))
        }
    output.mkdir(exist_ok=True,parents=True)
    np.savez(output/"fields.npz", **fields)
    (output/"stats.json").write_text(json.dumps(stats,indent=2,allow_nan=False)+"\n")
    shutil.copyfile(work/"replay.csv",output/"replay.csv")
    print(json.dumps(stats,indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bundle", type=Path, required=True,
                        help="Extracted archive root containing work/experiments")
    parser.add_argument("--mat", type=Path,
                        help="Local Hl_pPIV.mat. Omit to let R7 prepare.py download this file.")
    parser.add_argument("--out", type=Path, required=True, help="Writable results directory")
    args = parser.parse_args()
    if not __debug__ or os.getenv("PYTHONOPTIMIZE"):
        parser.error("Use Python without -O, -OO or PYTHONOPTIMIZE")
    cm = args.bundle.resolve()/"work/experiments"
    study = cm/"rev7/study"
    if args.mat is not None and not args.mat.is_file():
        parser.error("The supplied MAT file does not exist")
    with tempfile.TemporaryDirectory(prefix="channel-replay-") as temp:
        work = Path(temp)
        if args.mat is not None:
            shutil.copyfile(args.mat,work/"Hl_pPIV.mat")
        for name in ("lock.txt","protocol.md"):
            shutil.copyfile(study/name,work/name)
        result = subprocess.run([sys.executable, "-B", str(study/"prepare.py")], cwd=work,
                                check=True,stdout=subprocess.PIPE)
        if result.stdout.split() != (study/"input.sha").read_bytes().split():
            raise ValueError("R7 input, protocol or trial plan checksum mismatch")
        shutil.copyfile(SOURCE/"replay.cpp",work/"main.cpp")
        subprocess.run(["bash",str(study/"build.sh"),str(cm/"cross")],cwd=work,check=True)
        with (work/"replay.csv").open("wb") as fp:
            subprocess.run(["./trial"],cwd=work,check=True,stdout=fp)
        verify(work,study,args.out)


if __name__ == "__main__":
    main()
