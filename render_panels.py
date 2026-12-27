"""Rebuild the cylinder and vortex panels from the restored data and OSF measurements."""
from pathlib import Path
import hashlib
import os
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory


# SHA-256 of the full P6 stream (header, dimensions, and RGB samples) as in reproduce.py.
EXPECTED = {
    "12": "f8989450c5aaf9beac5ceab29af5aab583cc4de80cd0aee1edba02787a5e1e98",
    "7": "a11f778367d86088c0e35d519bc5b170f5b360cffb668181f9daf7222fde0d60",
    "9": "7d2c1b9a87d747ca9479c032c2d528d8c0295fa2bb432b4b628eafd818def27a",
    "13": "0050f209562344de883db79bec094d90ec919ac064854eb80cfffda69dfd01d2",
}


def _wake(root: Path, piv: Path):
    """Run in an isolated plotting process, with its own working directory."""
    sys.path.insert(0, str(root / "publicplots"))
    sys.path.insert(0, os.environ["KIT"])
    from plot import load_wake
    from koo_tec import Box, Figure, Scale, render as draw

    x, y, columns = load_wake(piv)
    f = Figure("Fig5", width_mm=166, line_width=.75)
    w = (166 * 72 / 25.4 - 2 - 36 - 27 - 7) / 2
    h = w * (y[-1] - y[0]) / (x[-1] - x[0])
    scale = Scale(-8, 8, "diverging", "velocity")
    for j, n in enumerate([540, 544]):
        for i, title in enumerate(["Measured", "Six modes", "Residual"]):
            z = columns[j][i]
            box = Box(f, f"c{j}r{i}", 36 + (27 + w) * j, 69 + (2 - i) * (h + 23),
                      w, h, [x[0], x[-1]], [y[0], y[-1]], range(10, 61, 10),
                      [-10, -5, 0, 5, 10], xlabel=r"$x$ (mm)" if i == 2 else "",
                      ylabel=r"$y$ (mm)" if not j else "", off=25,
                      title=title + r", $n=%d$ (%s)" % (n, "RH"[j]),
                      tag="abcdef"[i * 2 + j], xl=i == 2, yl=not j)
            box.titles = ("x (mm)", "y (mm)")
            box.flood(x, y, z, scale=scale)
            box.contours(x, y, z, [-2, 2], opt="ink,line width=.40bp",
                         negative="dash pattern=on 1.5bp off 1.0bp")
    f.bar(86, 12, 310, scale=scale, ticks=range(-8, 9, 2),
          title=r"Transverse velocity relative to the reference or residual (m s$^{-1}$)")
    draw(names=["Fig5"], backend="matplotlib")


def render(root: Path, piv: Path, out: Path) -> dict:
    """Verify all manuscript rasters before replacing the portable PDFs."""
    root, piv, out = root.resolve(), piv.resolve(), out.resolve()
    engine, = (root / "work").glob("*/rev9/fig/engine")
    source = engine.parents[2] / "rev4/plots"
    env = dict(os.environ, KIT=str(engine),
               KOO_FIGURES_BACKEND="matplotlib", PYTHONDONTWRITEBYTECODE="1",
               MPLBACKEND="Agg")
    with TemporaryDirectory(dir=out) as scratch:
        work = Path(scratch)
        env.setdefault("MPLCONFIGDIR", str(work / "mpl"))
        subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), root, piv],
                       cwd=work, env=env, check=True)
        for name in ("two.npy", "vortex.npz"):
            shutil.copyfile(source / name, work / name)
        for script, data, args in [("terms.py", "terms.npz", []),
                                   ("fields.py", "piv.npz", ["phase", "vort"])]:
            shutil.copyfile(source / script, work / script)
            shutil.copyfile(source / data, work / data)
            subprocess.run([sys.executable, "-B", script, *args],
                           cwd=work, env=env, check=True)
        generated = {"7": work / "Fig5.pdf", "9": work / "figures/terms.pdf",
                     "12": work / "figures/vortex.pdf", "13": work / "figures/piv.pdf"}
        digests = {}
        for number, pdf in generated.items():
            ppm = subprocess.check_output(["pdftoppm", "-singlefile", "-r", "300", pdf])
            digests[number] = hashlib.sha256(ppm).hexdigest()
            if digests[number] != EXPECTED[number]:
                raise ValueError(f"Figure {number} raster changed: {digests[number]}")
        for number, pdf in generated.items():
            pdf.replace(out / f"Figure{int(number):02d}.pdf")
        return digests


if __name__ == "__main__":
    _wake(Path(sys.argv[1]), Path(sys.argv[2]))
