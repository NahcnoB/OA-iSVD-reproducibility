"""Rebuild the omitted diagnostics and verify the numerical supplement."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import zipfile

from fetch_sources import fetch, outside_checkout, sha

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "reproduction"
MANIFEST = "ad0b0749fa404cf78db9b0e238fbf62f8ec2df2d06e40f1c8ba242abf817810a"
QR = "c591b35269c74fa2a592e6c7b046b3e8ebdac5a5fc09728e185b044138daa983"
VORTEX = "work/vortex/recorded/vortex_261222.bin"
PY = [sys.executable, "-B"]


def require(test, what):
    if not test:
        raise ValueError(what)


def prepare(root):
    # The original manifest stays immutable. It covers the fully restored tree.
    manifest = ARCHIVE / "SHA256SUMS.txt"
    require(sha(manifest) == MANIFEST, "Numerical manifest changed")
    expected = {p: h for h, p in (r.split("  ", 1) for r in manifest.read_text().splitlines())}
    derive = (HERE / "derive.txt").read_text().splitlines()
    packed = {p for p in expected if "/qr/raw/" in p and p.endswith(".gz")}
    missing = set(derive) | {VORTEX} | packed
    require(len(expected) == 765 and len(derive) == 12 and len(packed) == 352
            and len(missing) == 365 and missing <= expected.keys(), "Unexpected inventory")
    root.mkdir()
    shutil.copyfile(manifest, root / manifest.name)
    for name in sorted(expected.keys() - missing):
        src = ARCHIVE / name
        require(src.is_file() and not src.is_symlink() and sha(src) == expected[name], name)
        dst = root / name
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, dst)
    dst = root / VORTEX
    with dst.open("xb") as stream:
        for i in (1, 2):
            with (HERE / "inputs" / f"{dst.name}.part{i}").open("rb") as part:
                shutil.copyfileobj(part, stream)
    require(sha(dst) == expected[VORTEX], "Synthetic vortex input changed")
    qr = HERE / "inputs/qr-records.zip"
    require(sha(qr) == QR, "QR record package changed")
    with zipfile.ZipFile(qr) as z:
        require(sorted(z.namelist()) == sorted(packed), "QR record list changed")
        for name in sorted(packed):
            dst = root / name
            dst.parent.mkdir(parents=True, exist_ok=True)
            data = z.read(name)
            require(hashlib.sha256(data).hexdigest() == expected[name], name)
            dst.write_bytes(data)
    require(all(not (root / name).exists() for name in derive), "Nonempty regeneration target")
    print("Verified 753 retained files. All 12 derivation targets are absent.", flush=True)
    return set(derive), expected


def run(cwd, *command):
    subprocess.run([*PY, *command], cwd=cwd, check=True)


def raster(pdf):
    ppm = subprocess.check_output(["pdftoppm", "-singlefile", "-r", "300", pdf])
    require(ppm.startswith(b"P6"), "Invalid RGB raster")
    return hashlib.sha256(ppm).hexdigest()


def figures(root, raw, out):
    out.mkdir()
    run(root, "publicplots/test_plots.py", "--piv", raw["piv"])
    import render_branch
    import render_curves
    import render_panels
    import render_spectra
    hashes = {}
    for module in (render_branch, render_curves, render_panels, render_spectra):
        print("Drawing", module.__name__, flush=True)
        hashes.update(module.render(root, raw["piv"], out))
    cm = Path("work/experiments")
    with TemporaryDirectory(dir=out) as tmp:
        plate = Path(tmp) / "plate"
        shutil.copytree(root / cm / "rev7/plate", plate)
        (plate / "Figure10.pdf").unlink()
        for script in ("draw.py", "verify.py"):
            run(plate, script)
        shutil.copyfile(plate / "Figure10.pdf", out / "Figure10.pdf")
    f10 = raster(out / "Figure10.pdf")
    require(f10 == raster(root / cm / "rev7/plate/Figure10.pdf"), "Figure 10 raster changed")
    # Preserve the new PDF and compare the diagnostics before the scratch copy expires.
    with TemporaryDirectory(dir=out) as folder:
        work = Path(folder)
        fig, study = cm / "rev9/fig", cm / "rev7/study"
        for rel in (fig, study, cm / "cross"):
            shutil.copytree(root / rel, work / rel)
        (work / study / "Hl_pPIV.mat").symlink_to(raw["channel"])
        outputs = ["replay/replay.csv", "replay/stats.json", "ranks.csv", "metrics.json"]
        for name in outputs + ["Figure15.pdf"]:
            (work / fig / name).unlink()
        run(work, work / fig / "replay/replay.py", "--bundle", work, "--mat",
            raw["channel"], "--out", work / fig / "replay")
        for script in ("draw.py", "verify.py"):
            run(work / fig, script, "--study", work / study)
        for name in outputs:
            a, b = (work / fig / name).read_bytes(), (root / fig / name).read_bytes()
            require((json.loads(a) == json.loads(b)) if name.endswith(".json") else (a == b), name)
        f15 = raster(work / fig / "Figure15.pdf")
        require(f15 == raster(root / fig / "Figure15.pdf"), "Figure 15 raster changed")
        shutil.copyfile(work / fig / "Figure15.pdf", out / "Figure15.pdf")
        stats = json.loads((work / fig / "replay/stats.json").read_text())
        channel = {k: stats[k] for k in ("archive_steps_matched", "output_probes_matched",
                                        "r99_vs_batch_mismatches")}
    for n in range(1, 16):
        pdf = out / f"Figure{n:02d}.pdf"
        require(pdf.read_bytes().startswith(b"%PDF-"), str(pdf))
        subprocess.run(["pdfinfo", pdf], stdout=subprocess.DEVNULL, check=True)
    hashes.update({"10": f10, "15": f15})
    require(set(hashes) == {str(i) for i in range(1, 16)}, "Incomplete figure checks")
    return dict(rendered=15, raster_300dpi_rgb_sha256={str(i): hashes[str(i)] for i in range(1,16)},
                channel=channel)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path, help="new directory outside the checkout")
    p.add_argument("--cache", type=Path, help="external directory for verified source files")
    p.add_argument("--offline", action="store_true", help="read the specified cache without downloading")
    p.add_argument("--full", action="store_true", help="also regenerate the open-channel case and 15 figures")
    args = p.parse_args()
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        p.error("Enable Python assertions.")
    if sys.version_info[:2] != (3, 11) or (platform.system(), platform.machine()) != ("Darwin", "arm64"):
        p.error("Strict native replay currently targets Apple Silicon macOS and Python 3.11.")
    if args.offline and not args.cache:
        p.error("--offline needs --cache")
    out = outside_checkout(args.output)
    if out.exists():
        p.error("Choose a new output directory. Existing results are preserved.")
    out.mkdir(mode=0o700, parents=True)
    for key in ("OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "VECLIB_MAXIMUM_THREADS",
                "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[key] = "1"
    for key in ("POD_CORE_RECORD", "PYTHONPATH", "REPLAY_DENSE", "UNCOMPRESSED"):
        os.environ.pop(key, None)
    os.environ.update(OMP_WAIT_POLICY="PASSIVE", KMP_BLOCKTIME="0", PYTHONNOUSERSITE="1",
                      PYTHONDONTWRITEBYTECODE="1", HOMEBREW_NO_AUTO_UPDATE="1",
                      KOO_FIGURES_BACKEND="matplotlib", MPLBACKEND="Agg",
                      MPLCONFIGDIR=str(out / "mpl"),
                      PATH=str(Path(sys.executable).parent) + os.pathsep + os.environ["PATH"])
    import numpy
    import scipy
    import regenerate_piv
    import regenerate_cfd
    from check_speed import reanalyse
    report = dict(python=platform.python_version(), numpy=numpy.__version__, scipy=scipy.__version__,
                  macos=platform.mac_ver()[0], machine=platform.machine(), timing_trials_run=0)
    root = out / "reproduction"
    derive, expected = prepare(root)
    raw, report["sources"] = fetch(args.cache or out / "raw", args.full, args.offline)
    print("Replaying measured wake", flush=True)
    report["piv"] = regenerate_piv.regenerate(root, raw["piv"])
    print("Replaying simulated wake, pressure response and high-precision reference", flush=True)
    report["cfd"] = regenerate_cfd.regenerate(root, raw["cfd"])
    got = report["cfd"]["sha256"] | report["piv"]["sha256"]
    require(got == {p: expected[p] for p in derive}, "Unexpected derived records")
    run(root, "verify_R10.py", "--native-example")
    report["timing_from_archived_records"] = reanalyse(root)
    if args.full:
        report["figures"] = figures(root, raw, out / "figures")
    require(sha(root / "SHA256SUMS.txt") == MANIFEST, "Manifest changed during replay")
    names = {f.relative_to(root).as_posix() for f in root.rglob("*") if f.is_file()}
    require(names == set(expected) | {"SHA256SUMS.txt"}, "Unexpected archive members")
    for path, digest in expected.items():
        require(sha(root / path) == digest, path)
    report.update(verified_files=len(expected), rebuilt_files=len(got), manifest=MANIFEST, passed=True)
    (out / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print("PASS. See", out / "report.json")


if __name__ == "__main__":
    main()
