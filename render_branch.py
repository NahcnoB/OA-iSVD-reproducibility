"""Redraw Figure 3 from the archived four-branch output audit."""
import csv
import hashlib
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


# Poppler P6 header, dimensions and RGB samples at 300 dpi.
EXPECTED = {"3": "b9651e822129b8adb1bb5a0477486f357b97b3ed4a2e3597821d5b99be74f48b"}


def _draw(root: Path):
    base = root / "work/experiments"
    sys.path.insert(0, str(base / "rev9/fig/engine"))
    import numpy as np
    from koo_tec import Figure, render as draw
    from layouts import Grid

    with (base / "rev3/verification/check.csv").open(newline="", encoding="utf-8") as src:
        records = [row for row in csv.DictReader(src) if row["q"] == "4" and row["emit"] == "1"]
    curves = (
        ("H", "Retain H", "ink", "-.", None),
        ("R", "Enter R", "red", "--", None),
        ("N", r"Correct $C$", "blue", "-", None),
        ("Z", "Correct coordinates", "teal", "", "o"),
    )
    figure = Figure("Figure03", width_mm=166, line_width=.75)
    grid = Grid(figure, 1, 2, aspect=1.19, left=44, right=9, hgap=22, sharey=True, legend=1)
    for j, (case, title) in enumerate([("P", "Measured wake"), ("V", "Translating vortices")]):
        box = grid.box(0, j, [315, 519], [.9, 7.55], [320, 352, 384, 416, 448, 480, 512],
                       [1, 2, 3, 4, 5, 6, 7], xlabel=r"Snapshots, $n$",
                       ylabel=r"$10^{13}\delta_n$", title=title)
        for key, name, color, style, mark in curves:
            rows = [r for r in records if r["case"] == case and r["key"] == key]
            n = np.array([int(r["n"]) for r in rows])
            y = np.array([1e13 * float(r["v"]) for r in rows])
            if not np.array_equal(n, np.arange(324, 513, 4)) or not np.isfinite(y).all():
                raise ValueError(f"Unexpected output audit for {case}/{key}")
            options = dict(mark=mark, sz=2.55) if mark else {}
            box.xy(n, y, color, style, lw=.75, name=name, **options)
    grid.legend([curve[1:] for curve in curves], placement="bottom")
    draw(names=["Figure03"], backend="matplotlib")


def render(root: Path, piv: Path, out: Path) -> dict:
    """Replace the portable PDF only after confirming the manuscript raster.

    The common rendering interface includes piv. This plot needs only the audit.
    """
    root, out = root.resolve(), out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out) as scratch:
        work = Path(scratch)
        env = dict(os.environ, KOO_FIGURES_BACKEND="matplotlib", PYTHONDONTWRITEBYTECODE="1",
                   MPLBACKEND="Agg")
        env.setdefault("MPLCONFIGDIR", str(work / "mpl"))
        subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), root],
                       cwd=work, env=env, check=True)
        pdf = work / "Figure03.pdf"
        ppm = subprocess.check_output(["pdftoppm", "-singlefile", "-r", "300", pdf])
        digest = hashlib.sha256(ppm).hexdigest()
        if digest != EXPECTED["3"]:
            raise ValueError(f"Figure 3 raster changed: {digest}")
        pdf.replace(out / pdf.name)
        return {"3": digest}


if __name__ == "__main__":
    _draw(Path(sys.argv[1]))
