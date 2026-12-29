"""Check a koo_tec figure at creation, then recheck its portable file set read-only."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import numpy as np


def require(ok, message):
    if not ok:
        raise ValueError(message)


def layer_dir(backend):
    require(backend in ("matplotlib", "tecplot"), f"Unknown backend: {backend}")
    return Path("layers" if backend == "matplotlib" else "native")


def files(name, panels, *, backend="tecplot"):
    folder = layer_dir(backend)
    require(
        re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", name) and panels,
        "Invalid figure or no panels",
    )
    result = [name + ext for ext in (".pdf", ".png", "_gray.png", ".tex")]
    for p in panels:
        stem, kind = p["name"], p["kind"]
        require(
            re.fullmatch(name + r"_[A-Za-z0-9_]+", stem),
            f"Unexpected panel name {stem}",
        )
        require(kind in ("line", "field"), f"Invalid panel kind for {stem}")
        extensions = [".dat"]
        if backend == "tecplot":
            extensions.extend([".mcr", ".lay", "_edit.lay"])
            if kind == "line":
                extensions.append(".eps")
        extensions.append(".pdf" if kind == "line" else ".png")
        result.extend((folder / (stem + ext)).as_posix() for ext in extensions)
    require(
        len(set(f.casefold() for f in result)) == len(result),
        "Conflicting panel filenames",
    )
    return result


def hashes(root, name, panels, *, backend="tecplot"):
    folder = layer_dir(backend)
    require(not (root / folder).is_symlink(), f"Expected a local {folder} directory")
    result = {}
    for rel in files(name, panels, backend=backend):
        path = root / rel
        require(
            not path.is_symlink() and path.is_file() and path.stat().st_size,
            f"Missing, empty or linked output {rel}",
        )
        digest = hashlib.sha256()
        with path.open("rb") as src:
            if path.suffix == ".png":
                require(
                    src.read(8) == b"\x89PNG\r\n\x1a\n", f"Invalid PNG header in {path}"
                )
                src.seek(0)
            for part in iter(lambda: src.read(1024 * 1024), b""):
                digest.update(part)
        result[rel] = digest.hexdigest()
    return result


def layout(path, dat):
    """Resolve the simple Tecplot layout aliases without executing macro text."""
    aliases = {}
    refs = []
    for line in path.read_text(encoding="latin1").splitlines():
        assign = re.fullmatch(r"\s*\$!VarSet\s+(\|\w+\|)\s*=\s*(.+)", line, re.I)
        read = re.fullmatch(r"\s*\$!ReadDataSet\s+(.+)", line, re.I)
        if assign or read:
            value = (assign or read).groups()[-1].strip().strip("'\"")
            value = re.sub(r"\|\w+\|", lambda m: aliases.get(m[0].upper(), m[0]), value)
            if assign:
                aliases[assign[1].upper()] = value
            else:
                refs.append(value.replace("\\", "/"))
    require(
        len(refs) == 1 and refs[0] in (dat, "./" + dat),
        f"{path} must read the adjacent {dat}, found {refs}",
    )


def dat_summary(path, panel):
    """Read the generated POINT subset, checking every row and zone independently."""
    field = panel["kind"] == "field"
    cols = 3 if field else 2
    zones = []

    def rows():
        with path.open(encoding="utf-8-sig") as src:
            header = next(src, "").strip()
            require(
                header
                == ('VARIABLES="X","Y","Value"' if field else 'VARIABLES="X","Y"'),
                f"Unexpected variables in {path}",
            )
            left = 0
            for line in src:
                if not line.strip():
                    continue
                if line.startswith("ZONE "):
                    dims = dict(
                        re.findall(r"\b([IJ])\s*=\s*(\d+)", line.rsplit('"', 1)[-1])
                    )
                    require(
                        left == 0 and set(dims) == set("IJ" if field else "I"),
                        f"Malformed zone in {path}",
                    )
                    nx, ny = int(dims["I"]), int(dims.get("J", 1))
                    require(nx and ny, f"Empty zone in {path}")
                    zones.append([nx, ny])
                    left = nx * ny
                else:
                    require(left > 0, f"Extra data row in {path}")
                    left -= 1
                    yield line
            require(zones and left == 0, f"Missing data in {path}")

    values = np.loadtxt(rows(), comments=None, ndmin=2)
    require(
        values.shape == (panel["rows"], cols) and np.isfinite(values).all(),
        f"Invalid dimensions or nonfinite data in {path}",
    )
    if "data" in panel:
        require(
            np.array_equal(values, panel["data"]),
            f"DAT differs from input values in {path}",
        )
    if field:
        require(len(zones) == 1, f"Expected one field zone in {path}")
        nx, ny = zones[0]
        x, y = values[:, :2].reshape(ny, nx, 2).transpose(2, 0, 1)
        require(
            (x == x[:1]).all()
            and (y == y[:, :1]).all()
            and (np.diff(x[0]) > 0).all()
            and (np.diff(y[:, 0]) > 0).all(),
            f"Grid changed order or lost precision in {path}",
        )
    return {
        "zones_ij": zones,
        "min": values.min(0).tolist(),
        "max": values.max(0).tolist(),
        "first_middle_last": values[[0, len(values) // 2, -1]].tolist(),
    }


def pdf_summary(path, width_mm):
    def tool(*args):
        run = subprocess.run(
            [*args, str(path.resolve())],
            env=dict(os.environ, LC_ALL="C"),
            capture_output=True,
            encoding="utf-8",
            errors="replace",
        )
        require(
            run.returncode == 0, f"{args[0]} failed for {path} {run.stderr.strip()}"
        )
        return run.stdout

    info = tool("pdfinfo")
    match = re.search(r"^Page size:\s+([\d.]+) x ([\d.]+) pts", info, re.M)
    require(
        match and re.search(r"^Pages:\s+1\s*$", info, re.M),
        f"Expected one page in {path}",
    )
    w, h = (float(v) * 25.4 / 72 for v in match.groups())
    require(w > 0 and h > 0, f"Invalid page size in {path}")
    if width_mm is not None:
        require(
            width_mm > 0 and abs(w - width_mm) <= 0.15,
            f"{path} width {w:.3f} mm differs from requested {width_mm} mm",
        )
    fonts = [line.split() for line in tool("pdffonts").splitlines()[2:] if line.strip()]
    require(
        fonts and all(len(f) >= 6 and f[-5] == "yes" for f in fonts),
        f"Expected embedded fonts in {path}. Check pdffonts output",
    )
    xml = tool("pdftohtml", "-xml", "-q", "-stdout", "-i", "-zoom", "3")
    sizes = sorted({int(s) for s in re.findall(r'<fontspec\b[^>]*\bsize="(\d+)"', xml)})
    return {
        "width_mm": round(w, 4),
        "height_mm": round(h, 4),
        "embedded_fonts": [f[0] for f in fonts],
        "font_pt_estimates": [round(s / 3, 2) for s in sizes],
    }


def inspect(root, name, panels, width_mm, previous=None, *, backend="tecplot"):
    digests = hashes(root, name, panels, backend=backend)
    if previous is not None:
        changed = [key for key in digests if previous.get(key) != digests[key]]
        require(
            digests == previous, "File list or SHA-256 changed " + ", ".join(changed)
        )
    folder = root / layer_dir(backend)
    details = []
    for p in panels:
        stem = p["name"]
        if backend == "tecplot":
            for ext in (".lay", "_edit.lay"):
                layout(folder / (stem + ext), stem + ".dat")
        summary = dat_summary(folder / (stem + ".dat"), p)
        details.append({**{k: v for k, v in p.items() if k != "data"}, "dat": summary})
    pdf = pdf_summary(root / (name + ".pdf"), width_mm)
    return {
        "format": 1,
        "backend": backend,
        "name": name,
        "target_width_mm": width_mm,
        "pdf": pdf,
        "panels": details,
        "sha256": digests,
    }


def snapshot_hash(result):
    raw = json.dumps(
        result, sort_keys=True, allow_nan=False, default=lambda value: value.tolist()
    )
    return hashlib.sha256(raw.encode("utf-8")).hexdigest()


def report(result, width_mm=None):
    pdf = result["pdf"]
    width = pdf["width_mm"] if width_mm is None else width_mm
    require(
        math.isfinite(width) and width > 0, "Expected a positive finite width in mm"
    )
    print(
        f"{result['name']} checked {len(result['sha256'])} files, "
        f"PDF {pdf['width_mm']:.2f} x {pdf['height_mm']:.2f} mm, "
        f"{len(pdf['embedded_fonts'])} embedded fonts"
    )
    for panel in result["panels"]:
        probe = panel.get("color_probe")
        if probe and probe["status"] != "sampled":
            print("Review layer colors manually", panel["name"], probe)
    sizes = [s * width / pdf["width_mm"] for s in pdf["font_pt_estimates"]]
    if sizes:
        print(
            f"Estimated type at {width:.2f} mm including scripts {min(sizes):.1f}–{max(sizes):.1f} pt"
        )
        if round(min(sizes), 1) < 6:
            print("Review small text and scripts at final size (estimate below 6 pt)")
    else:
        print("No font size estimate available. Inspect labels in the final proof.")


def color_probe(panel, *, backend="tecplot"):
    """Advisory RGB check at interior nodes, including the viewport's y reversal."""
    folder = layer_dir(backend)
    try:
        from PIL import Image
    except ImportError:
        return {"status": "unavailable", "reason": "Pillow not installed"}
    x0, x1, y0, y1 = panel["bounds"]
    data = panel["data"]
    norm = (data[:, :2] - [x0, y0]) / [x1 - x0, y1 - y0]
    take = np.flatnonzero(((norm > 0.025) & (norm < 0.975)).all(axis=1))
    if not len(take):
        return {"status": "unavailable", "reason": "no interior grid nodes"}
    idx = take[np.linspace(0, len(take) - 1, min(len(take), 257), dtype=int)]
    xy = norm[idx].copy()
    xy[:, 1] = 1.0 - xy[:, 1]
    if backend == "tecplot":
        xy = 0.02 + 0.96 * xy  # Only the Tecplot macro leaves a 2% frame margin.
    with Image.open(folder / (panel["name"] + ".png")) as im:
        px = np.floor(xy * im.size).astype(int)
        rgb = im.convert("RGB")
        observed = np.array([rgb.getpixel(tuple(v)) for v in px])
    sc = panel["scale"]
    colors = np.asarray(panel["colors"])
    stops = np.linspace(sc["lo"], sc["hi"], len(colors))
    expected = np.column_stack([np.interp(data[idx, 2], stops, c) for c in colors.T])
    dev = np.max(abs(observed - expected), axis=1)
    return {
        "status": "review" if np.quantile(dev, 0.90) > 15 else "sampled",
        "samples": len(idx),
        "median_error_rgb8": round(float(np.median(dev)), 2),
        "p90_error_rgb8": round(float(np.quantile(dev, 0.9)), 2),
    }


def record(name, panels, width_mm=None, *, backend="tecplot", legends=None):
    """Publish a new snapshot only after the entire figure passes validation."""
    require(all("data" in p for p in panels), "Missing input data for DAT comparison")
    for panel in panels:
        if panel["kind"] == "field" and panel.get("colors"):
            panel["color_probe"] = color_probe(panel, backend=backend)
    result = inspect(Path.cwd(), name, panels, width_mm, backend=backend)
    if legends:
        result["legends"] = legends
    result["snapshot_sha256"] = snapshot_hash(result)
    text = (
        json.dumps(
            result,
            indent=2,
            ensure_ascii=False,
            allow_nan=False,
            default=lambda value: value.tolist(),
        )
        + "\n"
    )
    out = tempfile.NamedTemporaryFile(dir=".", mode="w", encoding="utf-8", delete=False)
    temp = Path(out.name)
    try:
        with out:
            out.write(text)
        temp.replace(name + ".check.json")
    finally:
        temp.unlink(missing_ok=True)
    report(result)
    return result


def verify(path, width_mm=None):
    path = Path(path)
    saved = json.loads(path.read_text(encoding="utf-8"))
    recorded_hash = saved.pop("snapshot_sha256")
    require(recorded_hash == snapshot_hash(saved), "Manifest contents changed")
    require(
        saved["format"] == 1 and path.name == saved["name"] + ".check.json",
        "Unexpected manifest version or name",
    )
    result = inspect(
        path.parent,
        saved["name"],
        saved["panels"],
        saved["target_width_mm"],
        saved["sha256"],
        backend=saved.get("backend", "tecplot"),  # Original v1 snapshots predate selection.
    )
    if "legends" in saved:
        result["legends"] = saved["legends"]
    require(result["panels"] == saved["panels"], "Recorded DAT summary changed")
    report(result, width_mm)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument(
        "--width-mm", type=float, help="Estimate type size at another placement width"
    )
    parser.add_argument(
        "--claims", type=Path,
        help="Also check this reviewed figure against a sibling koo-paper claims record",
    )
    args = parser.parse_args()
    try:
        verify(args.manifest, args.width_mm)
        if args.claims is not None:
            checker = Path(__file__).resolve().parents[2] / "koo-paper" / "scripts" / "paper_claims.py"
            require(checker.is_file(), "Install the linked koo-paper skill beside koo-figures")
            # Use the installed sibling, never a script path supplied by a manuscript.
            sys.stdout.flush()
            run = subprocess.run([sys.executable, "-B", str(checker), "figure",
                                  str(args.claims), str(args.manifest)])
            if run.returncode:
                parser.exit(1, "CHECK Figure claims not verified\n")
    except (OSError, ValueError, TypeError, KeyError, AttributeError) as exc:
        parser.exit(1, f"CHECK {exc}\n")
