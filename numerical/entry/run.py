"""Replay seven pressure-map comparisons from the archive and the original MAT file."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent
DRIVER = "8163b80698ec072741d2f60c3cd53e4d63f20a6fd9289d5712f7cfedde58ab2c"
MANIFEST = "ad0b0749fa404cf78db9b0e238fbf62f8ec2df2d06e40f1c8ba242abf817810a"
MAT = "99d9e1f9da7d2dff113ff2723373237b455e2de6c6747ac681846fe86fbba3d0"
PRESSURE = "07ec989edf777170a59df45141361e7ae2646a93b99fc72cfd39913321d4024a"
TERMINAL = {
    "B": "c76ad8f9bdd272e0b77db20c2892f0ca26211474bef184c62f0015854eed2553",
    "H": "c763177a0cb0634bad6f84c9534b10f2bfbb45bddae63e3f6a4b924d307edb5a",
}
PREFIXES = range(80, 201, 20)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify(path, expected):
    if digest(path) != expected:
        raise ValueError(f"Unexpected SHA-256 for {path.name}")


def setup(repo, wake, scratch, retries):
    """Regenerate both the spectrum used for checks and all 28 sets of factors."""
    verify(wake, MAT)
    verify(repo / "regenerate_cfd.py", DRIVER)
    archive = repo / "reproduction"
    manifest = archive / "SHA256SUMS.txt"
    verify(manifest, MANIFEST)
    hashes = {name: h for h, name in
              (line.split("  ", 1) for line in manifest.read_text().splitlines())}
    # Check the archived kernels and the baseline records before staging.
    for name, h in hashes.items():
        if name.startswith(("work/experiments/cross/", "work/experiments/rev4/pressure/")) or name in (
            "work/experiments/env.sh", "work/experiments/rev2/sham.cpp",
            "work/reference/build.sh", "work/reference/reference.cpp",
        ):
            verify(archive / name, h)
    sys.path.insert(0, str(repo))
    import regenerate_cfd as src
    assert Path(src.__file__).resolve() == repo / "regenerate_cfd.py"
    sys.path.pop(0)
    os.environ.update(TMPDIR=str(scratch), CLANG_MODULE_CACHE_PATH=str(scratch / "cache"))
    cm = src._stage(archive, scratch, wake)
    original = archive / "work/experiments"
    for name in ("rev2/sham.cpp", "rev4/pressure/entry.cpp",
                 "rev4/pressure/monitor.cpp", "rev4/pressure/build.sh"):
        shutil.copyfile(original / name, cm / name)
    ref = scratch / "work/reference"
    print("Rebuilding the archived spectrum")
    subprocess.run(["bash", "build.sh"], cwd=ref, check=True)
    verify(ref / "sigma.csv", hashes["work/reference/sigma.csv"])
    work = cm / "rev4/pressure"
    print("Replaying set II, schedule 1 and inspecting copies at seven prefixes")
    for trial in range(1 + retries):
        completed = subprocess.run(["bash", "build.sh"], cwd=work)
        if completed.returncode != 5:
            completed.check_returncode()
            break
        if trial == retries:
            raise RuntimeError("No P-core-only pass. Retry on a quieter system with a new output directory.")
        print("Native P-core check failed. Retrying the original block after a 60 s pause.")
        time.sleep(60)
    counters = list(map(int, (work / "entry_core.csv").read_text().strip().split(",")))
    assert len(counters) == 10 and counters[6] > 0 and counters[8] > 0
    assert counters[2::2] == counters[3::2]
    print("Verified P-core counts (user time, kernel time, instructions, cycles)", counters[2::2])
    verify(work / "states.csv", hashes["work/experiments/rev4/pressure/states.csv"])

    with (work / "states.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert [(int(r["n"]), r["method"]) for r in rows] == [
        (n, method) for n in PREFIXES for method in "BHRN"]
    limits = dict(x=1e-12, u=1e-11, v=1e-11, s=1e-10, top=1e-11)
    for row in rows:
        if row["method"] != "B":
            assert all(0 <= float(row[k]) <= t for k, t in limits.items())
    for method, expected in TERMINAL.items():
        with (work / "tmp" / f"200{method}.bin").open("rb") as f:
            assert hashlib.sha256(f.read(8*200*(1+5700+200))).hexdigest() == expected
    print("Matched the archived spectrum, 28 diagnostic rows and both final factor digests")
    print("All 21 H, R and N copies passed the five checks")
    return work, cm / "cross/inputs/C.bin"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, metavar="ARCHIVE")
    parser.add_argument("wake", type=Path, metavar="WAKE_MAT")
    parser.add_argument("output", type=Path, metavar="NEW_OUTPUT")
    parser.add_argument("--keep-states", action="store_true",
                        help="Keep local factor dumps and spatially centered pressure")
    parser.add_argument("--core-retries", type=int, default=0,
                        help="Additional native blocks after P-core rejection, separated by 60 s")
    args = parser.parse_args()
    if not 0 <= args.core_retries <= 15:
        parser.error("Use 0 through 15 for --core-retries")
    if not __debug__:
        raise RuntimeError("Python assertions are required")
    repo, wake, out = args.archive.resolve(), args.wake.resolve(), args.output.resolve()
    if out.exists() or repo in out.parents or ROOT.parent in out.parents:
        raise ValueError("Choose a new output path outside both source trees")
    for key in ("POD_CORE_RECORD", "PYTHONOPTIMIZE", "REPLAY_DENSE", "UNCOMPRESSED"):
        os.environ.pop(key, None)
    os.environ.update(OMP_NUM_THREADS="1", OMP_THREAD_LIMIT="1", MKL_NUM_THREADS="1",
                      VECLIB_MAXIMUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                      OMP_WAIT_POLICY="PASSIVE", KMP_BLOCKTIME="0", HOMEBREW_NO_AUTO_UPDATE="1",
                      PYTHONDONTWRITEBYTECODE="1", WAKE=str(wake), PYTHON=sys.executable)
    sys.dont_write_bytecode = True
    out.mkdir(parents=True)
    with tempfile.TemporaryDirectory(dir=out) as folder:
        work, velocity = setup(repo, wake, Path(folder), args.core_retries)
        import numpy as np
        from scipy.io import loadmat
        from prefixes import calculate
        from prefix_gmp import cross_check
        raw = loadmat(wake)
        mask = raw["X_star"][:, 0] <= 5
        x = raw["U_star"][mask].transpose(1, 0, 2).reshape(5700, 200).copy(order="F")
        assert x.T.tobytes() == velocity.read_bytes()
        p = raw["p_star"][mask].copy(order="F")
        assert p.shape == (2850, 200)
        p -= p.mean(axis=0)
        last = p - p.mean(axis=1, keepdims=True)
        assert hashlib.sha256(last.T.tobytes()).hexdigest() == PRESSURE
        calculate(work, x, p, out)
        cross_check(work, velocity, p, out)
        for name in ("reference.csv", "cholesky.csv"):
            verify(out / name, digest(ROOT / name))
        if args.keep_states:
            states = out / "states"
            states.mkdir()
            for n in PREFIXES:
                for method in "BHRN":
                    name = f"{n}{method}.bin"
                    (work / "tmp" / name).rename(states / name)
            # The separate spatial-term analysis centers time within each prefix.
            p.T.tofile(states / "P.bin")
            print("Saved 28 factor dumps and spatially centered pressure in states/")
    print("PASS. Both CSV files match the distributed records byte for byte.")


if __name__ == "__main__":
    main()
