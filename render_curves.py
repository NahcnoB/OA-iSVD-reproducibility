"""Rebuild six manuscript plates directly from the archived diagnostic tables."""
import csv
import hashlib
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

# SHA-256 of the complete RGB PPM stream, including the P6 header.
EXPECTED = {
    "1": "7ab19769bb01491731e56c2ca61a59016e76439c532e2bbdf2bb838060fc06cf",
    "2": "9e04ac141057fc12c2313649df32ee7017a952b976e642652de4cbca22ba996d",
    "4": "c1ba2d98ef2d3f9d637e7d8db66593afe0575481b7fc5ba0a4a4e9a378c5a938",
    "5": "ba2122c8dc06ffc0334bdfe030cb05ba89d97aa137e6e797dadc0c3e7ea21e74",
    "6": "487753807a39514c26530e45da69bcde0da31563df20ad8357c49299817ea715",
    "14": "bba34a77829e5f9dd6f4cf9e23bce75dad7f5dd204c9ecb469694dde1e0021c4",
}
CASES = [("P", "Cylinder wake (PIV)"), ("V", "Translating vortices")]
STYLES = [("blue", "-", "o"), ("red", "--", "s"), ("teal", "-.", "d"), ("violet", ":", "^")]


def _draw(root: Path):
    """Keep the plotting engine's global figure registry in a separate process."""
    engine, = (root / "work").glob("*/rev9/fig/engine")
    sys.path.insert(0, str(engine))
    import numpy as np
    from koo_tec import Box, Figure, Scale, render as draw
    from layouts import Grid

    data = root / "publicplots/data"

    def rows(name):
        with (data / (name + ".csv")).open(encoding="utf-8", newline="") as f:
            return list(csv.DictReader(f))

    def col(records, key):
        return np.array([float(r[key]) for r in records])

    def powers(start, stop):
        return {10.**i: "10^{" + str(i) + "}" for i in range(start, stop+1)}

    def grid(name, columns=2, **options):
        fig = Figure(name, width_mm=166, line_width=.75)
        return Grid(fig, 1, columns, legend=1, right=10, left=43, **options)

    # Figure 1. Both ratios use the same matched prefix.
    table = rows("history")
    g = grid("Figure01", aspect=1.28, hgap=57)
    b = g.box(0, 0, [8e-15, 2.6e-12], [.1, 12], powers(-14, -12), {.1:"0.1", 1:"1", 10:"10"},
              xlabel=r"Condition indicator, $h_n$", ylabel=r"$\delta_n / h_n$", log="xy",
              title="Recovered right factors")
    b.xy([8e-15, 2.6e-12], [1, 1], "fog", "--", name="Unit ratio", lw=.55)
    b.xy([8e-15, 2.6e-12], [5, 5], "fog", ":", name="Ratio five", lw=.55)
    c = g.box(0, 1, [24, 524], [.28, 3.2], [50, 150, 250, 350, 450], {.5:"0.5", 1:"1", 2:"2", 3:"3"},
              xlabel=r"Number of snapshots, $n$", ylabel=r"$\delta_n^{\mathrm{OA}} / \delta_n^{\mathrm{R}}$",
              log="y", title="Matched prefixes")
    c.xy([24, 524], [1, 1], "fog", "--", name="Equal defects", lw=.55)
    labels = []
    for j, prefix in enumerate(["PT", "V"]):
        name = CASES[j][1]
        color, _, mark = STYLES[j]
        series = [r for r in table if r["case"][0] in prefix]
        for box, key, denom in [(b, "h", "h"), (c, "n", "v_R")]:
            box.xy(col(series, key), col(series, "v_OA") / col(series, denom), color, "",
                   mark=mark, name=name, sz=2.65, lw=.55)
        labels.append((name, color, "", mark))
    g.legend(labels, placement="bottom")

    # Figure 2. Take the median of control ratios at the same append offset.
    table = rows("correction")
    g = grid("Figure02", aspect=1.34, sharey=True, hgap=22)
    for j, (prefix, title) in enumerate(CASES):
        b = g.box(0, j, [1, 63], [.29, 1.09], list(range(4, 61, 8)), [.3, .4, .5, .6, .7, .8, .9, 1],
                  xlabel="Appends since conversion", ylabel="Defect ratio", title=title)
        b.xy([1, 63], [1, 1], "fog", "--", name="No change", lw=.55)
        schedules = [[r for r in table if r["case"] == prefix + str(i)] for i in range(1, 5)]
        offsets = np.arange(4, 61, 4)
        for series in schedules:
            np.testing.assert_array_equal(col(series, "n") - col(series, "start"), offsets)
        med = np.median([col(s, "control") / col(s, "base") for s in schedules], axis=0)
        b.xy(offsets, med, "ink", "-", lw=.75, name="Control median")
        for i, (color, line, mark) in enumerate(STYLES):
            series = schedules[i]
            b.xy(offsets, col(series, "corrected") / col(series, "base"), color, line,
                 mark=mark, sz=3.25, lw=.75, name=f"Schedule {i+1}")
    labels = [(f"Schedule {i}", *style) for i, style in enumerate(STYLES, 1)]
    g.legend(labels + [("Control median", "ink", "-", None)], placement="bottom")

    # Figure 4. The three intervals share the same ordinate.
    table = rows("bounds")
    g = grid("Figure04", 3, aspect=.88, sharey=True, hgap=16)
    intervals = [("P3", [90, 155], [92, 112, 132, 152], "PIV, H to R"),
                 ("V1", [450, 516], [452, 472, 492, 512], "Vortices, D to R"),
                 ("Craw", [28, 206], [40, 90, 140, 190], "CFD, forced R")]
    for j, (case, limits, ticks, title) in enumerate(intervals):
        series = [r for r in table if r["case"] == case]
        b = g.box(0, j, limits, [1e-15, 3e-6], ticks, powers(-15, -6), log="y",
                  xlabel=r"Snapshots, $n$", ylabel="Right orthogonality defect", title=title)
        b.xy(limits, [1e-11]*2, "ink", ":", lw=.75, name="Tolerance")
        for key, color, line in [("B1", "red", "--"), ("upper", "teal", "-."), ("delta", "blue", "-")]:
            b.xy(col(series, "n"), col(series, key), color, line, name=key, lw=.75)
    g.legend([(r"Measured $\delta_n$", "blue", "-", None), (r"$B_1$", "red", "--", None),
              (r"$B_{\mathrm{loc}}$", "teal", "-.", None), ("Tolerance", "ink", ":", None)],
             placement="bottom")

    # Figure 5. Plot the archived Gram defects, with row 1 at the bottom.
    fig = Figure("Figure05", width_mm=166, line_width=.75)
    scale = Scale(-21, -10, "sequential", "gram")
    modes, ticks = np.arange(1, 201), [1, 50, 100, 150, 200]
    with np.load(data / "gram.npz", allow_pickle=False) as store:
        for j, (key, title) in enumerate([("oa", "OA-iSVD, schedule 1"), ("forced", "Forced recovery")]):
            box = Box(fig, f"p{j}", 37+j*225, 69, 197, 197, [1, 200], [1, 200], ticks, ticks,
                      xlabel=r"Mode index, $j$", ylabel=r"Mode index, $i$" if not j else "",
                      off=24, title=title, tag="ab"[j], yl=not j)
            box.titles = ("Mode j", "Mode i")
            box.flood(modes, modes, np.log10(np.abs(store[key])), scale=scale)
    fig.bar(90, 12, 300, scale=scale, ticks=[-21, -19, -17, -15, -13, -11, -10],
            title=r"$\log_{10}|(W^{\mathsf T}W-I)_{ij}|$")

    # Figure 6. The indicator is recorded before recovery.
    table = rows("continuation")
    g = grid("Figure06", aspect=1.32, hgap=56)
    n = col(table, "n")
    ticks = [512, 544, 576, 608, 640]
    b = g.box(0, 0, [507, 645], [1.73, 2.71], ticks, [1.8, 2, 2.2, 2.4, 2.6],
              xlabel=r"Snapshots, $n$", ylabel=r"$10^{12} h_n$", title="Condition indicator")
    b.xy([507, 645], [2, 2], "fog", "--", name="Threshold", lw=.6)
    b.xy([541, 541], [1.73, 2.71], "ink", ":", name="Recovery", lw=.6)
    b.xy(n, 1e12 * col(table, "hbefore"), "blue", "-", name="Indicator", lw=.75)
    b = g.box(0, 1, [507, 645], [.4, 4.25], ticks, [1, 2, 3, 4], xlabel=r"Snapshots, $n$",
              ylabel=r"$10^{13} \delta_n$", title="Right orthogonality defect")
    b.xy([541, 541], [.4, 4.25], "ink", ":", name="Recovery", lw=.6)
    b.xy(n, 1e13 * col(table, "raw_delta"), "red", "--", name="Continued recovery from coordinates", lw=.75)
    b.xy(n, 1e13 * col(table, "policy_delta"), "blue", "-", name="OA-iSVD", lw=.75)
    g.legend([("OA-iSVD", "blue", "-", None), ("Continued R", "red", "--", None),
              (r"$n=541$", "ink", ":", None)], placement="bottom")

    # Figure 14. The archived columns are signed percentage savings.
    table = rows("blocks")
    g = grid("Figure14", aspect=1.28, sharey=True, hgap=22)
    for j, (prefix, title) in enumerate(CASES):
        series = [r for r in table if r["source"] == prefix]
        b = g.box(0, j, [65, 536], [-162, 49], list(range(92, 513, 60)), list(range(-150, 41, 30)),
                  xlabel=r"Block endpoint, $n$", ylabel=r"Time saved by D (\%)", title=title)
        b.xy([65, 536], [0, 0], "fog", "--", name="Break even", lw=.55)
        for i, (color, line, mark) in enumerate(STYLES, 1):
            b.xy(col(series, "n"), col(series, f"q{i}"), color, line, mark=mark,
                 name=f"q{i}", sz=3.85, lw=.75)
    g.legend([(f"$q={i}$", *style) for i, style in enumerate(STYLES, 1)], placement="bottom")
    draw(names=[f"Figure{int(n):02d}" for n in EXPECTED], backend="matplotlib")


def render(root: Path, piv: Path, out: Path) -> dict:
    """Use only archived diagnostics. The common interface also accepts the raw PIV path."""
    root, out = root.resolve(), out.resolve()
    env = dict(os.environ, KOO_FIGURES_BACKEND="matplotlib", PYTHONDONTWRITEBYTECODE="1",
               MPLBACKEND="Agg")
    with TemporaryDirectory(dir=out) as scratch:
        work = Path(scratch)
        env.setdefault("MPLCONFIGDIR", str(work / "mpl"))
        subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), root],
                       cwd=work, env=env, check=True)
        pdfs = {n: work / f"Figure{int(n):02d}.pdf" for n in EXPECTED}
        digests = {}
        for n, pdf in pdfs.items():
            ppm = subprocess.check_output(["pdftoppm", "-singlefile", "-r", "300", pdf])
            digests[n] = hashlib.sha256(ppm).hexdigest()
            if digests[n] != EXPECTED[n]:
                raise ValueError(f"Figure {n} raster changed: {digests[n]}")
        for pdf in pdfs.values():
            pdf.replace(out / pdf.name)
        return digests


if __name__ == "__main__":
    _draw(Path(sys.argv[1]))
