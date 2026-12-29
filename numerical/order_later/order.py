"""Recompute the 96-output comparison from the original archive and MODULO ZIP.

Use --quick to run just the original order and permutation 8101.
"""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile

for key in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OMP_THREAD_LIMIT",
            "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
for key in ("POD_CORE_RECORD", "UNCOMPRESSED", "REPLAY_DENSE", "PYTHONOPTIMIZE"):
    os.environ.pop(key, None)
os.environ.update(HOMEBREW_NO_AUTO_UPDATE="1", PYTHONDONTWRITEBYTECODE="1",
                  OMP_WAIT_POLICY="PASSIVE", KMP_BLOCKTIME="0")
sys.dont_write_bytecode = True
import numpy as np

ROOT = Path(__file__).resolve().parent
SEEDS = range(8101, 8121)
DIMENSIONS = {"P": 4260, "V": 8192}
HASH = {
    "P": "7f3c98291729e2564000b6964f4fb3581b886c6b64002d3a7c108c23d48edc37",
    "V": "674adaf4f1ae551f0012807447cbd05e8d8e786bc216f5d5619e4bf17dbe9bb9",
}


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def save(path, records):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def prepare(repo, piv, stage):
    """Use the v1.0.0 window preparation and the archived second vortex realization."""
    driver = repo / "regenerate_piv.py"
    assert digest(driver) == "d198cca06f5ce6979cf8c1726984975fdc6d1f59fc45e04b4f591029d30e3c88"
    sys.path.insert(0, str(repo))
    import regenerate_piv as source
    sys.path.pop(0)
    assert Path(source.__file__).resolve() == driver
    assert digest(piv) == source.ZIP_SHA
    source._windows(piv, stage)
    matrices = {"P": stage / "rev3/data/P.bin",
                "V": repo / "reproduction/work/vortex/recorded/vortex_261227.bin"}
    for c, path in matrices.items():
        assert digest(path) == HASH[c], f"Different input for {c}"
    print("Matched the PIV ZIP and both original binary64 input digests")
    return matrices


def build(repo, stage):
    archive = repo / "reproduction"
    manifest = archive / "SHA256SUMS.txt"
    assert digest(manifest) == "ad0b0749fa404cf78db9b0e238fbf62f8ec2df2d06e40f1c8ba242abf817810a"
    hashes = {name: h for h, name in
              (line.split("  ", 1) for line in manifest.read_text().splitlines())}
    base = archive / "work/experiments"
    check = base / "rev3/verification/check.csv"
    files = [base / "cross/perf_scope.hpp", base / "rev3/tests/run.cpp", check]
    files += sorted((base / "cross/build").glob("*.hpp"))
    for path in files:
        assert digest(path) == hashes[str(path.relative_to(archive))], path.name
        if path != check:
            shutil.copyfile(path, stage / path.name)
    sdk = subprocess.check_output(["xcrun", "--show-sdk-path"], text=True).strip()
    omp = os.environ.get("LIBOMP_PREFIX") or subprocess.check_output(
        ["brew", "--prefix", "libomp"], text=True).strip()
    subprocess.run(["clang++", "-isystem", sdk+"/usr/include/c++/v1", "-O3", "-ffp-contract=off",
                    "-std=c++17", "-Wno-deprecated-declarations", "-Wno-return-type",
                    "-Xpreprocessor", "-fopenmp", "-I"+omp+"/include", "-DFAIR", "-I"+str(stage),
                    ROOT / "replay.cpp", "-L"+omp+"/lib", "-lomp", "-framework", "Accelerate",
                    "-o", stage / "replay"], cwd=stage, check=True)
    return rows(check)


def check_original(observed, archived):
    def key(t):
        return t["case"], t["key"], t["n"]
    ref = {key(t): t for t in archived if t["q"] == "4" and t["emit"] == "1"}
    assert len(observed) == len(ref) == 384 and set(map(key, observed)) == set(ref)
    for t in observed:
        assert all(t[k] == ref[key(t)][k] for k in ("probe", "path", "v", "h")), key(t)
    repeats = [t for t in archived if t["q"] == "12" and t["emit"] == "1"]
    assert len(repeats) == 128
    for t in repeats:
        assert all(t[k] == ref[key(t)][k] for k in ("probe", "path", "v", "h", "x", "u", "s", "top"))
    print("Matched 384 archived outputs and confirmed all 128 q=12 duplicates")


def generate(matrices, seed, stage):
    """Apply the same permutation to all columns, then check that it is reversible."""
    records = []
    for name, m in DIMENSIONS.items():
        path = stage / "data" / (name+".bin")
        if seed == "original":
            shutil.copyfile(matrices[name], path)
        else:
            indices = np.random.default_rng(seed).permutation(m)
            raw = np.fromfile(matrices[name], "<f8").reshape(512, m)
            raw[:, indices].tofile(path)
            restored = np.fromfile(path, "<u8").reshape(512, m)[:, np.argsort(indices)]
            assert np.array_equal(restored, raw.view("<u8"))
            records.append(dict(seed=str(seed), case=name, m=str(m),
                                permutation_sha256=hashlib.sha256(indices.astype("<i8").tobytes()).hexdigest(),
                                permuted_file_sha256=digest(path)))
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("piv_zip", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--quick", action="store_true", help="Replay the original order and seed 8101")
    args = parser.parse_args()
    repo, piv, out = args.archive.resolve(), args.piv_zip.resolve(), args.output.resolve()
    if out.exists() or ROOT in out.parents or repo in out.parents:
        raise ValueError("Use a new output directory outside the code and archive directories")
    print("Python", platform.python_version(), "NumPy", np.__version__, "one CPU thread")
    expected = rows(ROOT / "outputs.csv")
    digests = rows(ROOT / "permutations.csv")
    out.mkdir(parents=True)
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        stage = Path(tmp)
        os.environ.update(TMPDIR=tmp, CLANG_MODULE_CACHE_PATH=str(stage / "cache"))
        matrices = prepare(repo, piv, stage)
        archived = build(repo, stage)
        (stage / "data").mkdir()
        all_rows, checks = [], []
        for seed in ["original", *(SEEDS[:1] if args.quick else SEEDS)]:
            hashes = generate(matrices, seed, stage)
            assert hashes == [x for x in digests if x["seed"] == str(seed)]
            checks.extend(hashes)
            with (stage / "run.csv").open("w") as stream:
                subprocess.run([stage / "replay"], stdout=stream, cwd=stage, check=True)
            table = [dict(seed=str(seed), **t) for t in rows(stage / "run.csv")]
            if seed == "original":
                check_original(table, archived)
            assert len(table) == 384 and table == [x for x in expected if x["seed"] == str(seed)], seed
            print("Matched", seed, "at 96 requests on all four branches", flush=True)
            all_rows.extend(table)
        save(out / "outputs.csv", all_rows)
        save(out / "permutations.csv", checks)
    if args.quick:
        print("PASS. Original order and seed 8101 only. Full summaries require all 20 permutations.")
    else:
        for name in ("outputs.csv", "permutations.csv"):
            assert digest(out / name) == digest(ROOT / name), name
        subprocess.run([sys.executable, "-B", ROOT / "summarize.py", out], check=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    main()
