"""Rebuild the eight cylinder diagnostics in a trusted numerical archive copy.

Supply the original PINNs cylinder_nektar_wake.mat. This runs the archived
Apple Silicon kernels and high-precision reference, without any timing trials.
Only diagnostic tables and plot inputs leave the temporary work directory.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np
from scipy.io import loadmat

MAT_SHA = "99d9e1f9da7d2dff113ff2723373237b455e2de6c6747ac681846fe86fbba3d0"
FLOW_SHA = "9d67c0104c3c705aea4188f1761f50dbc6406b290365011cdfe7576898c5c179"
OUTPUTS = (
    "work/reference/sigma.csv",
    "work/experiments/diagnostics/cfd/per_mode.csv",
    "work/experiments/diagnostics/plate_data/wake.npz",
    "work/experiments/rev4/plots/wake.npz",
    "work/experiments/rev4/plots/terms.npz",
    "work/experiments/rev6/precision/base_trace.csv",
    "work/experiments/rev6/precision/carry_trace.csv",
    "work/experiments/rev6/precision/round_trace.csv",
)


def _sha(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def _replace_once(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"Unexpected archived driver at {old!r}")
    return text.replace(old, new)


def _run(env, directory, *args):
    subprocess.run(args, cwd=directory, env=env, stdout=subprocess.DEVNULL, check=True)


def _stage(root, stage, wake):
    base = root / "work/experiments"
    cm = stage / "work/experiments"
    for name in ("../reference/build.sh", "../reference/reference.cpp",
                 "env.sh", "cross/perf_scope.hpp", "rev2/physical.sh",
                 "rev2/diagnose.cpp", "rev2/analysis/local.csv",
                 "diagnostics/cfd/extract.cpp", "diagnostics/cfd/run.sh",
                 "diagnostics/cfd/compute.py", "diagnostics/cfd/diagnostics.py",
                 "diagnostics/cfd/check.py", "rev4/pressure/pressure.csv",
                 "rev4/ledger/transport.cpp", "rev4/ledger/wake.py",
                 "rev4/ledger/run.sh", "rev4/ledger/split.py",
                 "rev4/kernels/prepare.py", "rev4/kernels/dense_trace.csv",
                 "rev4/kernels/maps.csv", "rev6/precision/run.sh"):
        (cm / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(base / name, cm / name)
    shutil.copytree(base / "cross/build", cm / "cross/build")
    isolated = cm / "rev2/isolated"
    shutil.copytree(cm / "cross/build", isolated)
    shutil.copyfile(cm / "cross/perf_scope.hpp", isolated / "perf_scope.hpp")
    core = isolated / "core.hpp"
    core.write_text(_replace_once(core.read_text(), "const Vec&p=a;",
                                  "const Vec&p=a;seen_p=p;"))

    # Cylinder portion of paper/prepare_inputs.py, in its original row order.
    raw = loadmat(wake, variable_names=["X_star", "U_star"])
    vel = raw["U_star"][raw["X_star"][:, 0] <= 5]
    path = cm / "cross/inputs/C.bin"
    path.parent.mkdir()
    np.ascontiguousarray(vel.transpose(2, 1, 0), dtype="<f8").tofile(path)
    if _sha(path) != FLOW_SHA:
        raise ValueError("Unexpected cylinder velocity matrix")
    (stage / "work/cyl").mkdir()
    shutil.copyfile(path, stage / "work/cyl/flow.bin")

    # Select just the cylinder loop in the archived double-double Gram audit.
    cpp = (base / "rev2/physical.cpp").read_text()
    cpp = _replace_once(cpp, 'for(string id:{"P","V","C"})', 'for(string id:{"C"})')
    cpp = _replace_once(cpp, ' Data d(4260,32,608,1226,', ' return;\n Data d(4260,32,608,1226,')
    (cm / "rev2/physical.cpp").write_text(cpp)

    # Run the original cylinder panel calculations without loading PIV data.
    src = (base / "diagnostics/prepare_plots.py").read_text()
    prefix = src[:src.index("z=np.load('field/contour.npz')")]
    first = src.index("t=np.load('cfd/wake.npz')")
    last = src.index("h=list(csv.DictReader(open('../../../publicplots/data/history.csv')))")
    (cm / "diagnostics/prepare_cfd.py").write_text(prefix + src[first:last])

    # Retain the three diagnostic passes (rep = -1), omitting clocks and trials.
    cpp = (base / "rev6/precision/intervention.cpp").read_text()
    cpp = _replace_once(cpp, "    auto before=perf_scope::sample(); double cstart=cpu(), start=now();", "")
    cpp = cpp[:cpp.index("    double elapsed=now()-start")] + "    return true;\n}\n" + cpp[cpp.index("int main(){"):]
    stop = "for(int i:{0,1,2}) stream(d,i,-1,i,timing);"
    cpp = cpp[:cpp.index('ofstream timing("times.csv")')] + "ofstream timing;\n    " + cpp[cpp.index(stop):cpp.index(stop) + len(stop)] + "\n}\n"
    (cm / "rev6/precision/intervention.cpp").write_text(cpp)
    for script in (cm / "rev6/precision/run.sh", cm / "rev4/ledger/run.sh"):
        s = script.read_text()
        if script.parent.name == "precision":
            s = _replace_once(s, "python3 -B assess.py", "")
        script.write_text(_replace_once(s, "python3 -B", '"$PYTHON" -B'))
    return cm


def _pressure(root, cm, env):
    """Check the final full-order pressure response against the batch SVD."""
    base = root / "work/experiments/rev6/precision"
    prec = cm / "rev6/precision"
    recorded = json.loads((base / "results.json").read_text())
    # The archived dense state contains exactly s, U and W, in that order.
    # Independently validate this prefix against the archival digest before
    # making it available to the original evaluator in its usual location.
    state = "../../rev4/kernels/dense_state.bin"
    with (prec / "build/base.bin").open("rb") as f:
        block = f.read(8 * (200 + 5700 * 200 + 200 * 200))
    if hashlib.sha256(block).hexdigest() != recorded["inputs_sha256"][state]:
        raise ValueError("Dense final state differs from archived s, U, W")
    (prec / state).write_bytes(block)
    # Preserve the archived QR evaluation of the relative spectral norm.
    # Skip the separate analysis of paired timing trials.
    src = (base / "assess.py").read_text()
    src = src[:src.index("times=rows('times.csv')")] + src[src.index("Path('results.json').write_text"):]
    (prec / "assess.py").write_text(src)
    _run(env, prec, sys.executable, "-B", "assess.py")
    result = json.loads((prec / "results.json").read_text())
    if result["inputs_sha256"] != recorded["inputs_sha256"]:
        raise ValueError("Changed pressure-response inputs")
    errors, failures = {}, {}
    for mode in ("base", "carry", "round"):
        row, ref = result["modes"][mode], recorded["modes"][mode]
        errors[mode], failures[mode] = row["direct_map_rel"], row["gram_failures"]
        np.testing.assert_allclose(errors[mode], ref["direct_map_rel"], rtol=1e-10, atol=0)
        if failures[mode] != ref["gram_failures"]:
            raise ValueError(f"Changed Gram failure count in {mode}")
    ratio = errors["base"] / errors["carry"]
    np.testing.assert_allclose(ratio, 1 / recorded["direct_map_rel_carry_over_base"],
                               rtol=1e-10, atol=0)
    return {"direct_map_rel": errors, "base_over_carry": ratio, "gram_failures": failures}


def _gram(root, stage, cm, env):
    rev = cm / "rev2"
    _run(env, rev, "bash", "physical.sh", "-DFAIR", "-o", "isolated/physical")
    _run(env, rev, "./isolated/physical")
    grams = {}
    with np.load(root / "publicplots/data/gram.npz", allow_pickle=False) as ref:
        for key, file in (("oa", "c1"), ("forced", "cf")):
            grams[key] = np.fromfile(rev / f"analysis/{file}.bin", "<f8").reshape(200, 200)
            np.testing.assert_array_equal(grams[key], ref[key])
    # diagnostics.py reads just these two arrays, both recomputed above.
    data = stage / "publicplots/data"
    data.mkdir(parents=True)
    np.savez(data / "gram.npz", **grams)


def regenerate(root: Path, wake: Path) -> dict:
    """Recompute and check all eight outputs before installing any missing files."""
    root, wake = Path(root).resolve(strict=True), Path(wake).resolve(strict=True)
    if _sha(wake) != MAT_SHA:
        raise ValueError("Expected the original PINNs cylinder_nektar_wake.mat")
    sums = (root / "SHA256SUMS.txt").read_text().splitlines()
    expected = {name: sha for sha, name in (line.split(None, 1) for line in sums if line)}
    for name in OUTPUTS:
        if (root / name).exists() and _sha(root / name) != expected[name]:
            raise FileExistsError(f"Refusing to replace an altered file: {name}")
    env = dict(os.environ, WAKE=str(wake), PYTHON=sys.executable,
               OMP_NUM_THREADS="1", OMP_THREAD_LIMIT="1", VECLIB_MAXIMUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_WAIT_POLICY="PASSIVE",
               KMP_BLOCKTIME="0", HOMEBREW_NO_AUTO_UPDATE="1")
    for key in ("POD_CORE_RECORD", "PYTHONOPTIMIZE", "REPLAY_DENSE", "UNCOMPRESSED"):
        env.pop(key, None)
    with tempfile.TemporaryDirectory(dir=root, prefix="cfd-") as scratch:
        stage = Path(scratch)
        env.update(TMPDIR=scratch, CLANG_MODULE_CACHE_PATH=str(stage / "cache"))
        cm = _stage(root, stage, wake)
        _gram(root, stage, cm, env)
        diag = cm / "diagnostics"
        _run(env, diag / "cfd", "bash", "run.sh")
        for script in ("diagnostics.py", "check.py"):
            _run(env, diag / "cfd", sys.executable, "-B", script)
        _run(env, diag, sys.executable, "-B", "prepare_cfd.py")
        (cm / "rev4/plots").mkdir()
        shutil.copyfile(diag / "plate_data/wake.npz", cm / "rev4/plots/wake.npz")
        _run(env, cm / "rev4/ledger", "bash", "run.sh")
        _run(env, cm / "rev4/ledger", sys.executable, "-B", "wake.py")
        _run(env, cm / "rev4/kernels", sys.executable, "-B", "prepare.py")
        _run(env, cm / "rev6/precision", "bash", "run.sh")
        pressure = _pressure(root, cm, env)
        _run(env, stage / "work/reference", "bash", "build.sh")

        digests = {name: _sha(stage / name) for name in OUTPUTS}
        for name, sha in digests.items():
            if sha != expected[name]:
                raise ValueError(f"Different from archived SHA-256 for {name}: {sha}")
        for name in OUTPUTS:
            dest = root / name
            if not dest.exists():
                dest.parent.mkdir(exist_ok=True, parents=True)
                (stage / name).replace(dest)
    return {"sha256": digests, "matching_gram_matrices": 2, "pressure_200_modes": pressure}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("wake", type=Path)
    args = parser.parse_args()
    print(json.dumps(regenerate(args.root, args.wake), indent=2, allow_nan=False))
