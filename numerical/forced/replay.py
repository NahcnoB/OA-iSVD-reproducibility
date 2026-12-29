"""Rebuild forced DGESDD diagnostics in temporary storage. No timing trials."""
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess as sp
import sys
import tempfile

if not __debug__ or len(sys.argv) not in (3, 4):
    raise SystemExit("python3 -Bu forced/replay.py ARCHIVE WAKE_MAT [WAKE_DUAL_RESULTS]")
here = Path(__file__).resolve().parent
archive, wake = (Path(x).resolve(strict=True) for x in sys.argv[1:3])
for key in ("UNCOMPRESSED", "POD_CORE_RECORD", "PYTHONOPTIMIZE"):
    os.environ.pop(key, None)
os.environ.update(OMP_NUM_THREADS="1", OMP_THREAD_LIMIT="1", VECLIB_MAXIMUM_THREADS="1",
                  MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", REPLAY_DENSE="1",
                  HOMEBREW_NO_AUTO_UPDATE="1", PYTHON=sys.executable, PYTHONDONTWRITEBYTECODE="1")
sys.dont_write_bytecode = True
sys.path.insert(0, str(archive))
import regenerate_cfd as src
import numpy as np
from numpy.linalg import norm, solve
from scipy.io import loadmat
from scipy.linalg import svdvals

assert Path(src.__file__).resolve() == archive / "regenerate_cfd.py"
assert src._sha(wake) == src.MAT_SHA == "99d9e1f9da7d2dff113ff2723373237b455e2de6c6747ac681846fe86fbba3d0"
original = archive / "reproduction"
base = original / "work/experiments"
expected = json.loads((base / "rev6/precision/results.json").read_text())
hashes = json.loads((here / "fingerprints.json").read_text())
records = json.loads((here / "results.json").read_text())
modes = ("base", "round", "carry")
manifest = {k: v for v, k in (ln.split(None, 1) for ln in
            (original / "SHA256SUMS.txt").read_text().splitlines() if ln)}


def digest(a):
    return hashlib.sha256(a.tobytes(order="C")).hexdigest()


def rows(file):
    with file.open() as f:
        return list(csv.DictReader(f))


def regenerate(tmp):
    os.environ.update(TMPDIR=str(tmp), CLANG_MODULE_CACHE_PATH=str(tmp / "cache"))
    work = src._stage(original, tmp, wake)  # diagnostic passes only
    k, p = work / "rev4/kernels", work / "rev6/precision"
    sp.run([sys.executable, "-B", "prepare.py"], cwd=k, check=True)
    core = k / "inc/core.hpp"
    token = "st.sketch=max(left,right);"
    guard = 'if(!isfinite(left)||!isfinite(right)) throw runtime_error("nonfinite precheck");'
    core.write_text(src._replace_once(core.read_text(), token, guard + token))
    # Both forced drivers disable recovery. The recovery retest is unreachable.
    build = next(s for s in (base / "rev4/kernels/run.sh").read_text().splitlines()
                 if s.startswith("clang++"))
    sp.run(["bash", "-eu", "-c", 'omp=$(brew --prefix libomp)\n' + build], cwd=k, check=True)
    with (k / "trace.csv").open("w") as f:
        sp.run(["./counter"], cwd=k, stdout=f, check=True)
    sp.run([sys.executable, "-B", "replay.py"], cwd=k, stdout=sp.DEVNULL, check=True)
    sp.run(["bash", "run.sh"], cwd=p, check=True)
    for name in ("trace", "ledger", "sources"):
        key = "work/experiments/rev4/kernels/dense_" + name + ".csv"
        assert src._sha(k / (name + ".csv")) == manifest[key] == src._sha(original / key), key
    assert src._sha(k / "state.bin") == expected["inputs_sha256"]["../../rev4/kernels/dense_state.bin"]
    with np.load(k / "last.npz") as data:
        terms = dict(data)
    assert {name: digest(x) for name, x in terms.items()} == hashes["terms"]
    assert all(np.isfinite(x).all() for x in terms.values())
    states = {}
    dense = rows(k / "trace.csv")
    for mode in modes:
        trace = p / (mode + "_trace.csv")
        assert src._sha(trace) == manifest["work/experiments/rev6/precision/" + trace.name], mode
        hist = rows(trace)
        assert len(hist) == len(dense) == 168
        assert all(int(t["n"]) == j for j, t in enumerate(hist, 33))
        if mode == "base":
            assert all(t[q] == d[q] for t, d in zip(hist, dense) for q in ("probe", "delta"))
        delta = np.array([float(t["delta"]) for t in hist])
        assert np.isfinite(delta).all() and np.count_nonzero(delta > 1e-11) == 168
        assert delta[-1] == expected["modes"][mode]["gram_final"]
        file = p / "build" / (mode + ".bin")
        assert src._sha(file) == hashes["state"][mode], mode
        a = np.fromfile(file, "<f8")
        assert np.isfinite(a).all() and len(a) == 2400200
        # [s, U, W, B, C, Z] in Fortran order.
        if mode == "base":
            assert a[:1180200].tobytes() == (k / "state.bin").read_bytes()
            B, Z = a[1180200:2320200], a[-40000:]
        np.testing.assert_array_equal(a[1180200:2320200], B)
        np.testing.assert_array_equal(a[-40000:], Z)
        states[mode] = factors(a)
        print(mode, "verified trace and state, Gram failures 168/168, final", delta[-1])
    print("Verified dense trace, ledger, sources, eight signed terms and common final B and Z.")
    x = np.fromfile(work / "cross/inputs/C.bin", "<f8").reshape(200, -1).T
    raw = loadmat(wake, variable_names=["X_star", "p_star"])
    pressure = raw["p_star"][raw["X_star"][:, 0] <= 5].copy(order="F")
    pressure -= pressure.mean(axis=0)
    pressure -= pressure.mean(axis=1, keepdims=True)
    assert digest(pressure.T) == "07ec989edf777170a59df45141361e7ae2646a93b99fc72cfd39913321d4024a"
    return states, terms, x, pressure


def factors(a):
    s = a[:200]
    assert np.all(s > 0) and np.all(np.diff(s) < 0)
    return s, a[200:1140200].reshape(200, 5700).T, a[1140200:1180200].reshape(200, 200).T


def align(triplet, u0):
    s, u, w = triplet
    signs = np.sign((u0 * u).sum(axis=0))
    assert np.all(signs)
    return s, u * signs, w * signs


def signed(states, z, p):
    s, u, w = states["base"]
    g = sum(z.values())  # include the final output-rounding discrepancy
    assert norm(w.T @ w - np.eye(200) - g) < 2e-14
    print("Gram fractions, residual without L and contribution J",
          norm(g - z["L"]) / norm(g), norm(z["J"]) / norm(g))
    rp = np.linalg.qr(p, mode="r")
    terms = [rp @ (solve(w.T, t) / s) for t in (z["J"], z["L"], g)]
    for name in ("round", "carry"):
        s1, u1, w1 = align(states[name], u)
        # M0 - M1 = P' [(W/S - W1/S1) U^T + (W1/S1)(U-U1)^T].
        # The same two orthogonal bases reduce the change and every signed term.
        r = np.linalg.qr(np.column_stack((u, u - u1)), mode="r")
        change = rp @ ((w / s - w1 / s1) @ r[:200] + (w1 / s1) @ r[200:])
        den = svdvals(change)[0]
        assert den > 0
        errors = [100 * svdvals(change - a @ r[:200])[0] / den for a in terms]
        print(name, "e(A_J), e(A_L), e(G_W) in percent", *errors)
        target = [records[name]["signed_percent"][t] for t in ("J", "L", "G")]
        np.testing.assert_allclose(errors, target, atol=1e-8, rtol=0)


def reconstruction(states, x, p):
    # Test both in-sample definitions at each rank through the last crossing.
    den = norm(p)
    for name, (s, u, w) in states.items():
        a = p @ w[:, :20]
        b = (u[:, :20].T @ x) / s[:20, None]
        for label, wt in (("temporal", w[:, :20].T), ("map_on_X", b)):
            err = np.array([norm(p - a[:, :j] @ wt[:j]) / den for j in range(1, 21)])
            np.testing.assert_allclose(err, records[name][label], rtol=0, atol=1e-14)
            ranks = [int(np.flatnonzero(err <= e)[0] + 1) for e in (0.1, 0.01, 0.001, 0.0001)]
            print(name, label, "first ranks", ranks, "residual at 20", err[-1])
            assert ranks == [5, 9, 15, 20] and abs(err[-1] - 8.07e-5) < 5e-8


def references(states, x, p, folder):
    # Reuse the wake reference and the supplement's integer pressure products.
    shear = here.parent / "shear"
    sys.path.insert(0, str(shear))
    import response as r
    assert Path(r.__file__).resolve() == shear / "response.py"
    for f, a in (("P.bin", p), ("X.bin", x)):
        assert src._sha(folder / f) == digest(a.T), f
    assert src._sha(folder / "batch.bin") == expected["inputs_sha256"]["../../diagnostics/cfd/batch.bin"]
    batch = factors(np.fromfile(folder / "batch.bin", "<f8"))
    with np.load(folder / "high.npz") as h:
        u0, ulo = h["U"], h["Ulo"]
    coefs = folder / "coefficients.txt"
    assert {"U": digest(u0), "Ulo": digest(ulo), "coefficients.txt": src._sha(coefs)} == hashes["reference"]
    k0 = np.array([[int(v) for v in line.split()] for line in coefs.read_text().splitlines()], dtype=object)
    pi, pe = r.dyadic(p)
    parts = r.digits(pi)
    f0 = r.pressure_product(parts, pe, k0)
    den = r.prefix_norms(f0, u0, 1)
    high, binary = {}, {}
    for name, triplet in [("batch", batch), *states.items()]:
        s, u, w = align(triplet, u0)
        wi, we = r.dyadic(w)
        k = r.coeff(wi, we, s)
        df = r.pressure_product(parts, pe, k - k0)
        du = (u - u0) - ulo
        direct = r.error_curve(df, f0, du, u0, den)
        assert np.isfinite(direct).all()
        for j in (9, 20, 200):
            alt = r.reverse_norm(df[:, :j], f0[:, :j], du[:, :j], u[:, :j]) / den[j - 1]
            np.testing.assert_allclose(alt, direct[j - 1], rtol=1e-11, atol=0)
        if name == "batch":
            old = np.genfromtxt(shear / "wake_records/curves.csv", names=True, delimiter=",")["batch"]
            np.testing.assert_allclose(direct, old, rtol=1e-13, atol=0)
            ub, kb = u, k
            fb = r.pressure_product(parts, pe, kb)
            db = r.prefix_norms(fb, ub, 1)
            continue
        high[name] = direct
        diff = r.pressure_product(parts, pe, k - kb)
        binary[name] = r.error_curve(diff, fb, u - ub, ub, db)
        assert abs(binary[name][-1] - expected["modes"][name]["direct_map_rel"]) < 1e-13
        assert np.all(abs(direct - binary[name] * db / den) <= old + 1e-19)
    for label, errors in (("batch", binary), ("high", high)):
        ratio = errors["base"] / errors["carry"]
        print("Reference", label, "rank, base, round, carry, base/carry")
        for j in (9, 20, 200):
            observed = [errors[name][j - 1] for name in modes]
            print(j, *observed, ratio[j - 1])
            target = [records[name][label][str(j)] for name in modes]
            np.testing.assert_allclose(observed, target, rtol=1e-10, atol=0)
        assert ratio[8] < 1 and abs(ratio[19] - 2.78) < 0.005
    ratio = high["base"] / high["carry"]
    np.testing.assert_allclose(ratio[-1], 31.41841748, rtol=1e-9, atol=0)
    assert (np.flatnonzero(ratio < 1) + 1).tolist() == [3, 4, 7, 8, 9, 10, 11, 12, 13]
    print("Carry smaller than base against high precision at", np.sum(ratio > 1),
          "of 200 nested ranks and at", np.sum(ratio[:20] > 1), "of the first 20.")


with tempfile.TemporaryDirectory() as tmp:
    states, terms, x, p = regenerate(Path(tmp))
    signed(states, terms, p)
    reconstruction(states, x, p)
    if len(sys.argv) == 4:
        references(states, x, p, Path(sys.argv[3]).resolve(strict=True))
    else:
        print("Optional comparison with batch and higher precision skipped.")
