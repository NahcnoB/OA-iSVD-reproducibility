"""Untimed OA-iSVD check of the six long streams in set I, with and without finite prechecks."""
from pathlib import Path
import csv
import hashlib
import json
import math
import os
import shutil
import subprocess as sp
import sys
import tempfile
import zipfile

if not __debug__ or len(sys.argv) not in (3, 4):
    raise SystemExit("python3 -Bu finite/replay.py ARCHIVE PIV_ZIP [NEW_OUTPUT]")
here = Path(__file__).resolve().parent
archive, piv = (Path(v).resolve(strict=True) for v in sys.argv[1:3])
base = archive / "reproduction/work/experiments"
out = Path(sys.argv[3]).resolve() if len(sys.argv) == 4 else None
if out:
    if archive in out.parents or here in out.parents:
        raise ValueError("Choose an unused directory outside both source trees.")
    out.mkdir(parents=True)
for key in ("POD_CORE_RECORD", "PYTHONOPTIMIZE", "UNCOMPRESSED", "REPLAY_DENSE"):
    os.environ.pop(key, None)
os.environ.update(OMP_NUM_THREADS="1", OMP_THREAD_LIMIT="1", VECLIB_MAXIMUM_THREADS="1",
                  OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_WAIT_POLICY="PASSIVE",
                  KMP_BLOCKTIME="0", PYTHONDONTWRITEBYTECODE="1", HOMEBREW_NO_AUTO_UPDATE="1")
import numpy as np

recorded = json.loads((here / "recorded.json").read_text())
cases = ("PA", "PB", "TA", "TB", "VA", "VB")
limits = dict(x=1e-12, u=1e-11, v=1e-11, s=1e-10, top=1e-11)
manifest = {key: val for val, key in (s.split(None, 1) for s in
            (archive / "reproduction/SHA256SUMS.txt").read_text().splitlines() if s)}


def sha(file):
    with file.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def checked(path):
    f = base / path
    assert sha(f) == manifest["work/experiments/" + str(path)], path
    return f


def inputs(tmp):
    assert sha(piv) == "cb3a83af369f9f198a9fba6f167959b1c3f2fc4476b9bd3f796f487a65932908"
    with zipfile.ZipFile(piv) as z:
        def frame(i):
            payload = z.read(f"Res{i:05d}.dat").split(b"\n", 1)[1]
            return np.fromstring(payload.decode("ascii"), dtype="<f8", sep=" ").reshape(2130, 2).T.copy().ravel()
        mean = np.stack([frame(i) for i in range(1, 513)]).mean(axis=0)
        for key, first in (("P", 5089), ("T", 8193)):
            data = np.stack([frame(i) for i in range(first, first + 512)]) - mean
            data.tofile(tmp / (key + ".bin"))
    shutil.copyfile(archive / "inputs/vortex_261222.bin.part1", tmp / "V.bin")
    for name in cases:
        assert sha(tmp / (name[0] + ".bin")) == recorded[name]["input"], name


def build(tmp):
    # Copy only the archived code needed by the two builds and the finite-check generator.
    k = tmp / "rev4/kernels"
    k.mkdir(parents=True)
    files = ["cross/perf_scope.hpp", "rev4/kernels/guard.py", "rev4/kernels/guard.sh"]
    files += ["rev4/monitor/" + f for f in ("monitor.cpp", "replay.sh", "verify.py", "prefixes.csv", "summary.csv")]
    files += [str(f.relative_to(base)) for f in (base / "cross/build").glob("*.hpp")]
    for path in files:
        (tmp / path).parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(checked(path), tmp / path)
    # Turn clock reads into constants in both temporary copies. They have no role in OA decisions.
    header = tmp / "cross/build/data.hpp"
    text = header.read_text()
    for fn in ("cpu", "now"):
        start = "double " + fn + "(){"
        line, = [s for s in text.splitlines() if s.startswith(start)]
        text = text.replace(line, start + "return 0.;}")
    header.write_text(text)
    sp.run([sys.executable, "-B", "guard.py"], cwd=k, check=True)
    safe = k / "safe"
    test = (k / "guard.sh").read_text().split("<<'CPP'\n", 1)[1].split("\nCPP\n", 1)[0]
    (safe / "test.cpp").write_text(test + "\n")
    sdk = sp.check_output(["xcrun", "--show-sdk-path"], text=True).strip()
    omp = sp.check_output(["brew", "--prefix", "libomp"], text=True).strip()
    cc = ["clang++", "-isystem", sdk + "/usr/include/c++/v1", "-std=c++17"]
    sp.run(cc + ["test.cpp", "-o", "test"], cwd=safe, check=True)
    sp.run(["./test"], cwd=safe, check=True)
    print("Six nonfinite injection checks passed.")
    flags = ["-O3", "-ffp-contract=off", "-Wno-deprecated-declarations", "-Xpreprocessor", "-fopenmp",
             "-I" + omp + "/include", "-DWITH_GPU", "-DFAIR", "-x", "objective-c++", "-fobjc-arc",
             "-framework", "Metal", "-framework", "MetalPerformanceShaders", "-framework", "Foundation",
             "-L" + omp + "/lib", "-lomp", "-framework", "Accelerate"]
    for variant, inc in (("original", tmp / "cross/build"), ("finite", safe)):
        cmd = cc + flags + ["-I", inc, "-I", tmp / "cross", here / "driver.cpp", "-o", tmp / variant]
        sp.run(cmd, cwd=tmp, check=True)


def compare(tmp, name, audit):
    logs = []
    for variant in ("original", "finite"):
        run = [tmp / variant, name, tmp / (name[0] + ".bin")]
        logs.append(sp.check_output(run, cwd=tmp))
        if out:
            (out / f"{name}_{variant}.csv").write_bytes(logs[-1])
    assert logs[0] == logs[1], (name, "changed numerical trace")
    rows = list(csv.DictReader(logs[1].decode("ascii").splitlines()))
    assert len(rows) == 480
    fields = ("n", "emit", "route", "kappa", "repair", "retry", "dense", "probe")
    common = "".join(",".join(t[key] for key in fields) + "\n" for t in rows)
    assert hashlib.sha256(common.encode("ascii")).hexdigest() == recorded[name]["trajectory"], name
    req = [t for t in rows if t["emit"] == "1"]
    old = [r for r in audit if r["case"] == name and r["method"] == "plain"]
    assert len(req) == len(old) == 235
    for a, b in zip(req, old):
        assert (a["n"], a["route"], a["kappa"]) == (b["n"], b["state"], b["kappa"])
        assert all(0 <= float(b[key]) <= lim for key, lim in limits.items())
    samples = [float(t["sketch"]) for t in rows if math.isfinite(float(t["sketch"]))]
    assert len(samples) == 30 and max(samples) <= 1e-11
    assert all(int(t["n"]) == i + 32 and t["repair"] == t["lock"] == "0" for i, t in enumerate(rows, 1))
    assert all(len(t["spectrum"]) == 64 and len(t["output"]) == 64 * int(t["emit"]) for t in rows)
    counts = [sum(t["route"] == route and math.isfinite(float(t["sketch"])) for t in rows)
              for route in "DHR"]
    assert counts == [10, 5, 15]
    path = "".join(r["route"] for r in rows[::80])
    print(name, path, "steps", len(rows), "probes", len(req), "sample pairs", len(samples),
          "peak", max(samples), "matching trajectory and output digests")
    return dict(case=name, path=path, appends=len(rows), requests=len(req), sample_pairs=len(samples),
                max_sample=max(samples), original_eligible=len(old), trace_sha256=hashlib.sha256(logs[1]).hexdigest())


with checked("paper/verification/ab_audit.csv").open() as table:
    audit = list(csv.DictReader(table))
with tempfile.TemporaryDirectory() as work:
    tmp = Path(work)
    os.environ.update(TMPDIR=work, CLANG_MODULE_CACHE_PATH=str(tmp / "cache"))
    inputs(tmp)
    build(tmp)
    summary = [compare(tmp, name, audit) for name in cases]
    assert summary == json.loads((here / "summary.json").read_text()), "Changed numerical trace"
if out:
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print("Both replays agree across 2880 appends, 180 paired samples and 1410 outputs.")
print("All 1410 historical output rows passed the five archived tolerances.")
