"""Post hoc sensitivity of the eight Set II conversion estimates to spatial row order.

Usage: python3 -Bu order.py ARCHIVE PIV_ZIP NEW_OUTPUT

ARCHIVE contains reproduction/SHA256SUMS.txt and the archived CPU implementation.
PIV_ZIP is the original experimental wake archive.
NEW_OUTPUT must be a new directory. This script does not time the solver.
"""
import argparse
import csv
import hashlib
import os
import platform
from pathlib import Path
import shutil
import subprocess
import tempfile
import zipfile

for k in ("OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "VECLIB_MAXIMUM_THREADS",
          "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
for key in ("POD_CORE_RECORD", "UNCOMPRESSED", "REPLAY_DENSE", "PYTHONOPTIMIZE"):
    os.environ.pop(key, None)
os.environ.update(HOMEBREW_NO_AUTO_UPDATE="1", PYTHONDONTWRITEBYTECODE="1")
import numpy as np

ROOT = Path(__file__).resolve().parent
MANIFEST = "ad0b0749fa404cf78db9b0e238fbf62f8ec2df2d06e40f1c8ba242abf817810a"
HASH = {
    "P": "029689a4e906d2661f69d5ae9211f38c06a5ba4741d7374eaf5cf5a9ed17ac92",
    "V": "0022014193fec6341386266c366eb466eff4df5f2a3f20d5af43852d598b0a02",
}
PREFIXES = {f"{kind}{i}": n for kind in "PV" for i,n in enumerate((152,332,92,392),1)}
SEEDS = list(range(8101,8121))


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def save(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def build(archive, scratch):
    manifest = archive / "SHA256SUMS.txt"
    assert digest(manifest) == MANIFEST
    hashes = {name: value for value,name in (
        line.split("  ", 1) for line in manifest.read_text().splitlines())}
    base = archive / "work/experiments"
    headers = [*sorted((base/"cross/build").glob("*.hpp")),base/"cross/perf_scope.hpp"]
    files = [base/"rev2/physical.cpp", base/"rev2/analysis/switch.csv",
             base/"paper/verification/routes.csv", base/"paper/verification/cross_audit.csv"]
    for src in headers + files:
        assert digest(src) == hashes[str(src.relative_to(archive))], src.name
    for src in headers + files[:1]:
        shutil.copyfile(src, scratch/src.name)
    # Preserve the diagnostic copy used by the archived rev2/run_diagnostics.sh.
    core = scratch/"core.hpp"
    assert core.read_text().count("const Vec&p=a;") == 1
    core.write_text(core.read_text().replace("const Vec&p=a;", "const Vec&p=a;seen_p=p;"))
    sdk = subprocess.check_output(["xcrun","--show-sdk-path"],text=True).strip()
    prefix = os.environ.get("LIBOMP_PREFIX") or subprocess.check_output(
        ["brew", "--prefix", "libomp"], text=True).strip()
    omp = Path(prefix)
    command = ["clang++","-isystem",sdk+"/usr/include/c++/v1","-O3","-ffp-contract=off",
               "-std=c++17","-Wno-deprecated-declarations","-Wno-return-type","-Xpreprocessor",
               "-fopenmp","-I"+str(omp/"include"),"-DFAIR","-I"+str(scratch),str(ROOT/"replay.cpp"),
               "-L"+str(omp/"lib"),"-lomp","-framework","Accelerate","-o",str(scratch/"replay")]
    print("System", platform.platform(), "Python",platform.python_version(),"NumPy",np.__version__)
    print(subprocess.check_output(["clang++","--version"], text=True).splitlines()[0])
    print("Single CPU thread, binary64, direct-update checks enabled (-DFAIR)")
    subprocess.run(command, check=True, cwd=scratch)
    entries = [x for x in read(files[1]) if x["case"] in PREFIXES]
    routes = {(x["case"],int(x["block"])):(x["q"], x["path"])
              for x in read(files[2]) if x["key"]=="plain"}
    probes = {(x["case"],int(x["n"])):(x["probe"],float(x["kappa"]))
              for x in read(files[3]) if x["key"]=="plain"}
    return entries, routes, probes


def replay(scratch, paths, out, order, tables):
    recorded, routes, probes = tables
    table = out/f"{order}.csv"
    steps = out/f"{order}_steps.csv"
    with table.open("w") as trace, steps.open("w") as log:
        subprocess.run([scratch/"replay", *paths], stdout=trace, stderr=log, check=True, cwd=scratch)
    rows = read(table)
    assert [(r["case"],int(r["n"])) for r in rows] == list(PREFIXES.items())
    assert all(np.isfinite(float(r[k])) for r in rows for k in r if k!="case")
    seq = read(steps)
    assert [(r["case"],int(r["n"])) for r in seq] == [
        (tag,n) for tag,end in PREFIXES.items() for n in range(33,end+1)]
    count = 0
    for row in seq:
        tag,n = row["case"],int(row["n"])
        assert (row["q"],row["path"]) == routes[tag,(n-33)//60+1]
        assert row["repairs"] == "0"
        assert (row["emit"] == "1") == ((tag,n) in probes)
        if row["emit"] == "1":
            count += 1
            if order == "original":
                assert (row["probe"],float(row["kappa"])) == probes[tag,n]
    assert count == 940 and len(seq) == 1680
    percent = np.array([abs(float(r["d"])-float(r["p0"]))/float(r["d"])*100 for r in rows])
    if order == "original":
        assert rows == recorded, "Original set II conversion values changed"
        assert round(np.median(percent),2)==0.38 and round(max(percent),2)==0.95
        print("Exact archival match at all 8 entries, 1680 routes and 940 request probes")
    print(order, "median and maximum (%)", np.median(percent), max(percent),
          "below 1%",sum(percent<1),flush=True)


def permute(inputs, seed, scratch, out):
    paths, hashes = [], []
    for src,m in zip("PV",(4260,8192)):
        original = np.fromfile(inputs/(src+".bin"),"<f8").reshape(512,m)
        indices = np.random.default_rng(seed).permutation(m)
        path = scratch/(src+".bin")
        original[:,indices].tofile(path)
        test = np.fromfile(path,"<u8").reshape(512,m)
        assert np.array_equal(test[:,np.argsort(indices)],original.view("<u8"))
        paths.append(path)
        hashes.append(dict(seed=seed,source=src,m=m,n=512,original_sha256=HASH[src],
                           permutation_i64_sha256=hashlib.sha256(indices.astype("<i8").tobytes()).hexdigest(),
                           permuted_sha256=digest(path), numpy=np.__version__))
    save(out/f"{seed}_inputs.csv",hashes)
    return paths


def prepare_inputs(repo, piv, inputs):
    # Reproduce the original PIV ordering and reference, then check its stored bytes.
    assert digest(piv) == "cb3a83af369f9f198a9fba6f167959b1c3f2fc4476b9bd3f796f487a65932908"
    inputs.mkdir()
    with zipfile.ZipFile(piv) as z:
        def frame(i):
            data = z.read(f"Res{i:05d}.dat").split(b"\n", 1)[1].decode("ascii")
            return np.fromstring(data,dtype="<f8",sep=" ").reshape(2130,2).T.copy().ravel()
        mean = np.stack([frame(i) for i in range(1,513)]).mean(0)
        p = np.stack([frame(i) for i in range(9729,10241)]) - mean
        p.tofile(inputs/"P.bin")
    shutil.copyfile(repo/"inputs/vortex_261222.bin.part2",inputs/"V.bin")
    paths = [inputs/(kind+".bin") for kind in "PV"]
    assert [digest(p) for p in paths] == list(HASH.values())
    print("Matched both original binary64 input matrices")
    return paths


def verify_summary(out):
    for name in ("conversions.csv", "groups.csv", "orders.csv", "inputs.csv"):
        expected, observed = read(ROOT/name), read(out/name)
        assert len(expected) == len(observed)
        for a,b in zip(expected,observed):
            assert a.keys() == b.keys()
            for key in a:
                if key == "numpy":
                    continue
                if a[key] != b[key]:
                    if "sha256" in key:
                        raise AssertionError(f"Different input digest in {name}")
                    np.testing.assert_allclose(float(a[key]),float(b[key]),atol=0,rtol=1e-11)
    print("PASS. Conversion diagnostics and permutation summaries match the supplied tables.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("piv_zip",type=Path)
    parser.add_argument("out",type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions")
    archive = args.archive.resolve()/"reproduction"
    piv, out = args.piv_zip.resolve(), args.out.resolve()
    if ROOT in out.parents or archive.parent in out.parents:
        raise ValueError("Choose a new output directory outside the archive and code trees")
    out.mkdir(parents=True,exist_ok=False)
    with tempfile.TemporaryDirectory(dir=out) as folder:
        scratch = Path(folder)
        os.environ.update(TMPDIR=folder,CLANG_MODULE_CACHE_PATH=folder+"/cache")
        inputs = scratch/"original_inputs"
        paths = prepare_inputs(archive.parent, piv, inputs)
        tables = build(archive, scratch)
        replay(scratch, paths, out, "original", tables)
        for seed in SEEDS:
            paths = permute(inputs, seed, scratch, out)
            replay(scratch, paths, out, seed, tables)
    from summarize import summarize
    summarize(out)
    verify_summary(out)


if __name__ == "__main__":
    main()
