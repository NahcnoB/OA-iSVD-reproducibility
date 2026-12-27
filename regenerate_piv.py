"""Regenerate the MODULO panels for Figures 7 and 13 in a working archive.

Pass a trusted, extracted numerical archive and Ex_5_TR_PIV_Cylinder.zip
(version 1, https://osf.io/47ftd/). This script runs the original Apple
Silicon kernels and the five-branch phase check without downloading data
or measuring performance. It requires Apple Clang, the macOS SDK including
Accelerate and Homebrew libomp. The tested environment used Python 3.11,
NumPy 2.4.6 and SciPy 1.17.1. A different LAPACK build can change the
last digits of the batch SVD and fail the strict file checks.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import zipfile

import numpy as np

ZIP_SHA = "cb3a83af369f9f198a9fba6f167959b1c3f2fc4476b9bd3f796f487a65932908"
CONTINUATION_SHA = "71b949f5de2580ec46272e2f5654d174d8741cdaa62551faab5343e6bef0fa20"
PHASE_SHA = "7f3c98291729e2564000b6964f4fb3581b886c6b64002d3a7c108c23d48edc37"
SIX = "publicplots/data/six_modes.npz"
PLATE = "work/experiments/diagnostics/plate_data/piv.npz"
PLOT = "work/experiments/rev4/plots/piv.npz"
PHASE = "work/experiments/diagnostics/phase.csv"


def _sha(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def _rows(path):
    with path.open(newline="") as src:
        return list(csv.DictReader(src))


def _replace_once(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"Unexpected archived driver at {old!r}")
    return text.replace(old, new)


def _windows(piv, tmp):
    # Same row order and fixed reference as paper/prepare_inputs.py and
    # rev3/data/prepare.py. No CFD or vortex inputs are required here.
    with zipfile.ZipFile(piv) as z:
        def window(first, n):
            def frame(i):
                raw = z.read(f"Res{i:05d}.dat").split(b"\n", 1)[1]
                a = np.fromstring(raw.decode("ascii"), sep=" ", dtype="<f8")
                return a.reshape(2130, 2).T.copy().ravel()
            return np.stack([frame(i) for i in range(first, first+n)])

        mean = window(1, 512).mean(axis=0)
        for first, n, name, expected in (
            (9729, 640, "paper/extension.bin", CONTINUATION_SHA),
            (6209, 512, "rev3/data/P.bin", PHASE_SHA),
        ):
            path = tmp / name
            path.parent.mkdir(parents=True, exist_ok=True)
            (window(first, n) - mean).tofile(path)
            if _sha(path) != expected:
                raise ValueError(f"Unexpected prepared input for {name}")


def _native_archive(base, tmp, env):
    """Stage only the PIV calculations, retaining the original build flags."""
    for name in ("env.sh", "cross/perf_scope.hpp", "rev2/physical.sh",
                 "rev3/tests/run.cpp", "diagnostics/field/run.sh",
                 "diagnostics/phasecheck.py"):
        (tmp / name).parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(base / name, tmp / name)
    isolated = tmp / "rev2/isolated"
    (tmp / "rev2/analysis").mkdir()
    shutil.copytree(base / "cross/build", tmp / "cross/build")
    shutil.copytree(tmp / "cross/build", isolated)
    shutil.copyfile(tmp / "cross/perf_scope.hpp", isolated / "perf_scope.hpp")
    core = isolated / "core.hpp"
    core.write_text(_replace_once(core.read_text(), "const Vec&p=a;",
                                  "const Vec&p=a;seen_p=p;"))
    # Skip the separate conversion study. Keep the entire 640-frame input
    # and both the incremental and batch rank-six evaluations in physical.cpp.
    src = (base / "rev2/physical.cpp").read_text()
    loop = 'for(string id:{"P","V","C"})'
    (tmp / "rev2/physical.cpp").write_text(_replace_once(src, loop, "if(false)" + loop))
    # Keep all output requests and probes, but save factors only at n=512.
    src = (base / "diagnostics/field/read.cpp").read_text()
    src = _replace_once(src, 'for(string id:{"P","V"})', 'for(string id:{"P"})')
    dump = next(line for line in src.splitlines() if 'dump(stem+"S"' in line)
    src = _replace_once(src, dump, "    if(n==512){" + dump.strip() + "}")
    (tmp / "diagnostics/field/read.cpp").write_text(src)
    subprocess.run(["bash", "physical.sh", "-DFAIR", "-o", "isolated/physical"],
                   cwd=tmp / "rev2", env=env, check=True)
    subprocess.run(["./isolated/physical"], cwd=tmp / "rev2", env=env,
                   stdout=subprocess.DEVNULL, check=True)
    subprocess.run(["bash", "run.sh"], cwd=tmp / "diagnostics/field", env=env, check=True)
    expected = [r for r in _rows(base / "diagnostics/field/probe.csv") if r["case"] == "P"]
    actual = _rows(tmp / "diagnostics/field/probe.csv")
    if len(actual) != 192 or actual != expected:
        raise ValueError("PIV output probes differ from archived native replay")
    return len(actual)


def _six_modes(base, tmp, dest):
    fields = {}
    residuals = {}
    for row in _rows(base / "rev2/analysis/fields.csv"):
        n = int(row["n"])
        path = tmp / f"rev2/analysis/f{n}.bin"
        x, y, _, batch, _ = np.fromfile(path, "<f8").reshape(5, 2, 30, 71)
        norm = np.linalg.norm
        rel = norm(x-y) / norm(x)
        vs_batch = norm(y-batch) / norm(batch)
        np.testing.assert_allclose(rel, float(row["relative_residual"]), rtol=1e-12)
        if not vs_batch < 1e-11:
            raise ValueError("Rank-six field differs from the batch reconstruction")
        fields[f"v{n}"] = y[1]
        residuals[str(n)] = {"relative_residual": float(rel),
                             "relative_batch_difference": float(vs_batch)}
    if set(fields) != {"v540", "v544"}:
        raise ValueError("Unexpected continuation requests")
    np.savez_compressed(dest, **fields)
    return residuals


def _phase(base, tmp, env):
    diag = tmp / "diagnostics"
    # Only the R amplitudes and transverse basis enter the phase plate.
    # Match diagnostics/field/analysis.py, then run the archived PIV section.
    def factor(key):
        return np.fromfile(diag / ("field/raw/PR512" + key), dtype="<f8")
    u = factor("U").reshape(512, 4260).T
    w = factor("W").reshape(512, 512).T
    np.savez_compressed(diag / "field/contour.npz",
                        Pamp=(factor("S") * w)[:, 1:3], PU=u[:, 1:3])
    src = (base / "diagnostics/prepare_plots.py").read_text()
    piv_part, marker, _ = src.partition("v={r:z['Vw'")
    if not marker or "np.savez(D/'piv.npz'" not in piv_part:
        raise ValueError("Unexpected archived plotting script")
    (diag / "prepare_piv.py").write_text(piv_part)
    for script in ("prepare_piv.py", "phasecheck.py"):
        subprocess.run([sys.executable, "-B", script], cwd=diag, env=env,
                       stdout=subprocess.DEVNULL, check=True)
    with np.load(diag / "plate_data/piv.npz", allow_pickle=False) as plate:
        vel = plate["vel"]
        np.testing.assert_array_equal(plate["count"], [61, 70, 64, 63, 63, 59, 66, 66])
        np.testing.assert_array_equal(vel[:, 2], vel[:, 0] - vel[:, 1])
        residual = np.linalg.norm(vel[:, 2]) / np.linalg.norm(vel[:, 0])
        np.testing.assert_allclose(residual, 0.13399067, rtol=1e-7)
    rows = _rows(diag / "phase.csv")
    if len(rows) != 80:
        raise ValueError("Phase table should contain five methods and eight sectors")
    return {"rows": len(rows), "relative_residual": float(residual)}


def regenerate(root: Path, piv: Path) -> dict:
    """Verify all four figure inputs before installing them in a working copy."""
    root, piv = Path(root).resolve(strict=True), Path(piv).resolve(strict=True)
    if _sha(piv) != ZIP_SHA:
        raise ValueError("Expected MODULO Ex_5_TR_PIV_Cylinder.zip, version 1")
    base = root / "work/experiments"
    manifest = {}
    for line in (root / "SHA256SUMS.txt").read_text().splitlines():
        if line.strip():
            digest, name = line.split(None, 1)
            manifest[name] = digest
    for name in (SIX, PLATE, PLOT, PHASE):
        if name not in manifest:
            raise ValueError(f"Missing reference digest for {name}")
        out = root / name
        if out.exists() and _sha(out) != manifest[name]:
            raise FileExistsError(f"Refusing to overwrite a nonmatching file: {name}")
    env = dict(os.environ, PIV=str(piv), OMP_NUM_THREADS="1", OMP_THREAD_LIMIT="1",
               OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", MKL_NUM_THREADS="1",
               OMP_WAIT_POLICY="PASSIVE", KMP_BLOCKTIME="0")
    env.pop("POD_CORE_RECORD", None)
    env.pop("PYTHONOPTIMIZE", None)
    with tempfile.TemporaryDirectory(dir=root, prefix="piv-") as scratch:
        stage = Path(scratch)
        env["TMPDIR"] = str(stage)
        tmp = stage / "work/experiments"
        _windows(piv, tmp)
        probes = _native_archive(base, tmp, env)
        (stage / SIX).parent.mkdir(parents=True)
        six = _six_modes(base, tmp, stage / SIX)
        phase = _phase(base, tmp, env)
        (stage / PLOT).parent.mkdir(parents=True)
        shutil.copyfile(stage / PLATE, stage / PLOT)
        digests = {name: _sha(stage / name) for name in (SIX, PLATE, PLOT, PHASE)}
        bad = [name for name in digests if digests[name] != manifest[name]]
        if bad:
            raise ValueError(f"Replayed bytes differ from SHA256SUMS.txt for {bad}. "
                             "Check the compiler and numerical library versions.")
        for name in digests:
            if (root / name).exists():
                continue
            (root / name).parent.mkdir(exist_ok=True, parents=True)
            (stage / name).replace(root / name)
    return {"sha256": digests, "matching_probes": probes, "figure7": six, "figure13": phase}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("piv", type=Path)
    args = parser.parse_args()
    print(json.dumps(regenerate(args.root, args.piv), indent=2, allow_nan=False))
