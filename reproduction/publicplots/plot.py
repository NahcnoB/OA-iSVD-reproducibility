"""Plot the archived diagnostics for Figures 1–8 of the OA-iSVD study."""
import argparse
import csv
import hashlib
from pathlib import Path
import zipfile

import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import AutoMinorLocator, LogLocator
import numpy as np

DATA = Path(__file__).resolve().parent / "data"
PIV_SHA = "cb3a83af369f9f198a9fba6f167959b1c3f2fc4476b9bd3f796f487a65932908"
WIDTH = 166 / 25.4
STYLES = [("#18579b", "-", "o"), ("#c24411", "--", "s"),
          ("#007866", "-.", "d"), ("#6e408f", ":", "^")]
INK, GRAY = "#1c2530", "#919a9f"
NAMES = ["Cylinder wake (PIV)", "Translating vortices"]


def style(tex):
    mpl.rcParams.update({
        "text.usetex": tex, "font.family": "serif",
        "font.serif": ["Computer Modern Roman", "DejaVu Serif"],
        "mathtext.fontset": "cm", "font.size": 8.8, "axes.titlesize": 9.2,
        "axes.labelsize": 9.2, "axes.linewidth": 0.65,
        "xtick.labelsize": 8.0, "ytick.labelsize": 8.0,
        "lines.linewidth": 0.75, "legend.fontsize": 8.6, "pdf.fonttype": 42,
        "axes.unicode_minus": False, "path.simplify": False,
    })


def rows(name):
    with (DATA / (name + ".csv")).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def col(records, field):
    values = np.asarray([float(r[field]) for r in records])
    if not np.isfinite(values).all():
        raise ValueError("Missing or nonfinite values in " + field)
    return values


def axes_style(ax, title, panel, xlabel="", ylabel=""):
    ax.tick_params(which="both", direction="in", top=True, right=True,
                   length=3.7, width=.6, pad=3.1)
    ax.tick_params(which="minor", length=1.9, width=.45)
    for axis in (ax.xaxis, ax.yaxis):
        if axis.get_scale() == "log":
            axis.set_minor_locator(LogLocator(subs=[2, 4, 6, 8], numticks=100))
        else:
            axis.set_minor_locator(AutoMinorLocator(2))
    ax.set_title(r"$(" + "abcdefgh"[panel] + r")$ " + title, pad=5)
    ax.set_xlabel(xlabel, labelpad=2.2)
    ax.set_ylabel(ylabel, labelpad=3)


def pair(gap=.19, share=True, height=83):
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, height / 25.4), sharey=share)
    fig.subplots_adjust(left=.097, right=.976, top=.893, bottom=.276, wspace=gap)
    return fig, axes


def legend(fig, ax, ncol, *, handles=None):
    if handles is None:
        handles = ax.get_legend_handles_labels()[0]
    fig.legend(handles=handles, loc="lower center", frameon=False, ncol=ncol,
               bbox_to_anchor=(.5, .008), columnspacing=1.58, handletextpad=.55,
               handlelength=2.6, numpoints=1)


def curve(ax, x, y, idx, label, *, step=None, size=3.4):
    color, line, sym = STYLES[idx]
    return ax.plot(x, y, lw=.75, ls=line, color=color, marker=sym, markevery=step,
                   ms=size, markeredgewidth=.65, markerfacecolor="white",
                   label=label)[0]


def history():
    fig, (a, b) = pair(.32, False)
    a.set_xscale("log")
    a.set_yscale("log")
    b.set_yscale("log")
    a.set(xticks=[1e-14, 1e-13, 1e-12], xlim=(8e-15, 2.6e-12),
          yticks=[.1, 1, 10], yticklabels=["0.1", "1", "10"], ylim=(.1, 12))
    b.set(xticks=range(50, 451, 100), xlim=(24, 524), ylim=(.28, 3.2),
          yticks=[.5, 1, 2, 3], yticklabels=["0.5", "1", "2", "3"])
    axes_style(a, "Recovered right factors", 0, r"Condition indicator, $h_n$",
               r"$\delta_n/h_n$")
    axes_style(b, "Matched prefixes", 1, r"Number of snapshots, $n$",
               r"$\delta_n^{\mathrm{OA}}/\delta_n^{\mathrm{R}}$")
    for ax in (a, b):
        ax.yaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        ax.axhline(1, color=GRAY, ls="--", lw=.55)
    a.axhline(5, color=GRAY, ls=":", lw=.55)
    table = rows("history")
    for j, prefixes in enumerate(("PT", "V")):
        selected = [r for r in table if r["case"][0] in prefixes]
        color, _, marker = STYLES[j]
        for ax, x, scale in [(a, "h", "h"), (b, "n", "v_R")]:
            ax.plot(col(selected, x), col(selected, "v_OA") / col(selected, scale),
                    color=color, ls="none", marker=marker, markersize=2.7,
                    markeredgewidth=.55, markerfacecolor="white", label=NAMES[j])
    legend(fig, a, 2)
    return fig


def correction():
    fig, axes = pair()
    table = rows("correction")
    for j, case in enumerate("PV"):
        ax = axes[j]
        ax.set(xticks=range(4, 61, 8), xlim=(1, 63), ylim=(.29, 1.09),
               yticks=np.arange(3, 11) / 10.)
        axes_style(ax, NAMES[j], j, "Appends since conversion",
                   "Defect ratio" if not j else "")
        ax.axhline(1, color=GRAY, ls="--", lw=.55)
        branches, controls = [], []
        for i in range(4):
            rr = [r for r in table if r["case"] == case + str(i+1)]
            offset = col(rr, "n") - col(rr, "start")
            np.testing.assert_array_equal(offset, np.arange(4, 61, 4))
            branches.append(col(rr, "corrected") / col(rr, "base"))
            controls.append(col(rr, "control") / col(rr, "base"))
        control, = ax.plot(offset, np.median(controls, axis=0), color=INK,
                           lw=.75, label="Control median")
        lines = [curve(ax, offset, yy, i, f"Schedule {i+1}", size=3.25)
                 for i, yy in enumerate(branches)]
    legend(fig, axes[1], 5, handles=lines + [control])
    return fig


def bounds():
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 78/25.4), sharey=True)
    fig.subplots_adjust(left=.103, right=.982, top=.887, bottom=.285, wspace=.125)
    table = rows("bounds")
    for j, (case, title, lim, ticks) in enumerate([
            ("P3", "PIV, H to R", (90, 155), [92, 112, 132, 152]),
            ("V1", "Vortices, D to R", (450, 516), [452, 472, 492, 512]),
            ("Craw", "CFD, forced R", (28, 206), [40, 90, 140, 190])]):
        ax = axes[j]
        rr = [r for r in table if r["case"] == case]
        ax.set_yscale("log")
        ax.set(xticks=ticks, xlim=lim, yticks=10. ** np.arange(-15, -5),
               ylim=(1e-15, 3e-6))
        axes_style(ax, title, j, r"Snapshots, $n$",
                   "Right orthogonality defect" if not j else "")
        ax.axhline(1e-11, color=INK, ls=":", lw=.75, label="Tolerance")
        for field, idx, label in [("B1", 1, r"$B_1$"), ("upper", 2, r"$B_{\mathrm{loc}}$"),
                                  ("delta", 0, r"Measured $\delta_n$")]:
            color, line, _ = STYLES[idx]
            ax.plot(col(rr, "n"), col(rr, field), ls=line, color=color,
                    lw=.75, label=label)
    lines = axes[0].lines
    legend(fig, axes[0], 4, handles=[lines[i] for i in (3, 1, 2, 0)])
    return fig


def colorbar(fig, image, ticks, title, y, length):
    box = fig.add_axes([.5-length/2, y, length, .027])
    scale = fig.colorbar(image, cax=box, ticks=ticks, orientation="horizontal")
    scale.ax.tick_params(length=2, width=.45, pad=2)
    scale.set_label(title, labelpad=2)


def gram():
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 105/25.4), sharey=True)
    fig.subplots_adjust(left=.09, right=.962, top=.9, bottom=.26, wspace=.145)
    cmap = LinearSegmentedColormap.from_list("gram", [
        "#f8faf4", "#cdebdD", "#8fcfc9", "#53aeba",
        "#2d89a8", "#256497", "#204375", "#15254a"], N=512)
    ticks = [1, 50, 100, 150, 200]
    with np.load(DATA / "gram.npz", allow_pickle=False) as store:
        for j, (key, title) in enumerate([("oa", "OA-iSVD, schedule 1"),
                                         ("forced", "Forced recovery")]):
            z = np.log10(np.abs(store[key]))
            if z.shape != (200, 200) or not ((z >= -21) & (z <= -10)).all():
                raise ValueError("Unexpected Gram matrix or color range")
            ax = axes[j]
            image = ax.imshow(z, origin="lower", extent=(.5, 200.5, .5, 200.5),
                              interpolation="bilinear", interpolation_stage="data",
                              vmin=-21, vmax=-10, cmap=cmap)
            ax.set(xticks=ticks, yticks=ticks, xlim=(1, 200), ylim=(1, 200))
            axes_style(ax, title, j, r"Mode index, $j$", r"Mode index, $i$" if not j else "")
    colorbar(fig, image, [-21, -19, -17, -15, -13, -11, -10],
             r"$\log_{10}|(W^{\mathsf{T}}W-I)_{ij}|$", .123, .64)
    return fig


def continuation():
    table = rows("continuation")
    fig, (a,b) = pair(.30, False)
    n = col(table, "n")
    for ax in (a,b):
        ax.set(xticks=range(512, 641, 32), xlim=(507, 645))
    a.set(ylim=(1.73, 2.71), yticks=[1.8, 2, 2.2, 2.4, 2.6])
    b.set(ylim=(.4, 4.25), yticks=[1, 2, 3, 4])
    axes_style(a, "Condition indicator", 0, r"Snapshots, $n$", r"$10^{12}h_n$")
    axes_style(b, "Right orthogonality defect", 1, r"Snapshots, $n$", r"$10^{13}\delta_n$")
    a.axhline(2, color=GRAY, ls="--", lw=.6)
    for ax in (a,b):
        switch = ax.axvline(541, color=INK, ls=":", lw=.6, label=r"$n=541$")
    a.plot(n, 1e12*col(table, "hbefore"), lw=.75, color=STYLES[0][0])
    raw, = b.plot(n, 1e13*col(table, "raw_delta"), lw=.75, ls="--",
                  color=STYLES[1][0], label="Continued R")
    oa, = b.plot(n, 1e13*col(table, "policy_delta"), lw=.75, color=STYLES[0][0],
                 label="OA-iSVD")
    legend(fig, b, 3, handles=[oa, raw, switch])
    return fig


def load_wake(path):
    """Read the public OSF archive in place, including its mesh coordinates."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            digest.update(chunk)
    if digest.hexdigest() != PIV_SHA:
        raise ValueError("Expected OSF file 47ftd, version 1. SHA-256 mismatch.")
    with zipfile.ZipFile(path) as z:
        def field(member):
            with z.open(member) as text:
                return np.loadtxt(text, skiprows=1).reshape(30, 71, 2)
        mesh = field("MESH.dat")
        x, y = mesh[0,:,0], mesh[:,0,1]
        if not ((np.diff(x) > 0).all() and (np.diff(y) > 0).all()
                and (mesh[:,:,0] == x).all() and (mesh[:,:,1] == y[:,None]).all()):
            raise ValueError("Unexpected mesh order")
        def velocity(frame):
            return field(f"Res{frame:05d}.dat")[:,:,1]
        reference = np.zeros((30, 71))
        for i in range(1, 513):
            reference += velocity(i)
        reference /= 512
        measured = [velocity(i) - reference for i in (10268, 10272)]
    with np.load(DATA / "six_modes.npz", allow_pickle=False) as store:
        reconstructions = [store["v540"], store["v544"]]
    return x, y, [(v, m, v-m) for v, m in zip(measured, reconstructions)]


def wake(path):
    x, y, columns = load_wake(path)
    cmap = LinearSegmentedColormap.from_list("velocity", [
        "#11356f", "#2f64ac", "#6e9fd4", "#bcd6ef", "#fdfdfc",
        "#f7cbba", "#e68a6f", "#c44839", "#84182a"], N=513)
    fig, axes = plt.subplots(3, 2, figsize=(WIDTH, 143/25.4), sharex=True, sharey=True)
    fig.subplots_adjust(left=.087, right=.978, top=.948, bottom=.183, wspace=.133, hspace=.25)
    for j, (n, route) in enumerate([(540, "R"), (544, "H")]):
        for i, name in enumerate(["Measured", "Six modes", "Residual"]):
            ax, z = axes[i,j], columns[j][i]
            if z.shape != (len(y), len(x)) or not np.all(np.abs(z) <= 8):
                raise ValueError("Unexpected wake matrix or color range")
            # Interpolate the scalar to a regular display grid before applying color.
            xx = np.linspace(x[0], x[-1], 1600)
            yy = np.linspace(y[0], y[-1], 720)
            z1 = np.array([np.interp(xx, x, line) for line in z])
            z2 = np.array([np.interp(yy, y, line) for line in z1.T]).T
            dx, dy = (xx[1]-xx[0])/2, (yy[1]-yy[0])/2
            image = ax.imshow(z2, cmap=cmap, origin="lower", interpolation="none",
                              extent=(x[0]-dx, x[-1]+dx, y[0]-dy, y[-1]+dy),
                              vmin=-8, vmax=8, aspect="equal")
            ax.contour(x, y, z, levels=[-2, 2], colors=INK, linewidths=.40,
                       linestyles=[(0, (3.75, 2.5)), "solid"])
            ax.set(xticks=range(10, 61, 10), yticks=range(-10, 11, 5),
                   xlim=(x[0], x[-1]), ylim=(y[0], y[-1]))
            axes_style(ax, name + rf", $n={n}$ ({route})", 2*i+j,
                       r"$x$ (mm)" if i==2 else "", r"$y$ (mm)" if j==0 else "")
    colorbar(fig, image, range(-8, 9, 2),
             r"Transverse velocity relative to the reference or residual (m s$^{-1}$)",
             .090, .665)
    return fig


def blocks():
    fig, axes = pair()
    table = rows("blocks")
    for j, case in enumerate("PV"):
        ax = axes[j]
        rr = [r for r in table if r["source"] == case]
        ax.set(xticks=range(92, 513, 60), xlim=(65, 536),
               yticks=range(-150, 41, 30), ylim=(-162, 49))
        pct = r"\%" if mpl.rcParams["text.usetex"] else "%"
        axes_style(ax, NAMES[j], j, r"Block endpoint, $n$",
                   f"Time saved by D ({pct})" if not j else "")
        ax.axhline(0, color=GRAY, ls="--", lw=.55)
        for q in range(1, 5):
            curve(ax, col(rr, "n"), col(rr, f"q{q}"), q-1, rf"$q={q}$", size=3.85)
    legend(fig, axes[0], 4)
    return fig


def branches():
    fig, axes = pair(height=86)
    table = rows("branches")
    codes = [
        ("H", "Retain H", INK, "-.", None),
        ("R", "Enter R", STYLES[1][0], "--", None),
        ("N", r"Correct $C$", STYLES[0][0], "-", None),
        ("Z", "Correct coordinates", STYLES[2][0], "none", "o"),
    ]
    for j, case in enumerate("PV"):
        ax = axes[j]
        ax.set(xlim=(315, 519), xticks=range(320, 513, 32),
               ylim=(.9, 7.55), yticks=range(1, 8))
        axes_style(ax, "Measured wake" if not j else NAMES[j], j,
                   r"Snapshots, $n$", r"$10^{13}\delta_n$" if not j else "")
        for key, label, color, line, marker in codes:
            rr = [r for r in table if r["case"] == case and r["key"] == key and r["q"] == "4"]
            n = col(rr, "n")
            np.testing.assert_array_equal(n, np.arange(324, 513, 4))
            ax.plot(n, 1e13*col(rr, "v"), label=label, color=color, ls=line,
                    lw=.75, marker=marker, ms=2.55, markerfacecolor="white",
                    markeredgewidth=.55)
    legend(fig, axes[0], 4)
    return fig


PLOTS = {1: history, 2: correction, 3: bounds, 4: gram,
         5: continuation, 6: wake, 7: blocks, 8: branches}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("figures"))
    parser.add_argument("--piv", type=Path, help="Path to Ex_5_TR_PIV_Cylinder.zip")
    parser.add_argument("--tex", action="store_true", help="Use LaTeX for all labels")
    parser.add_argument("--only", type=int, choices=list(PLOTS), nargs="+")
    args = parser.parse_args()
    if args.only and 6 in args.only and not args.piv:
        parser.error("Figure 6 requires --piv")
    style(args.tex)
    args.out.mkdir(exist_ok=True, parents=True)
    for number in args.only or PLOTS:
        if number == 6 and not args.piv:
            print("Skipping Figure 6. Supply the OSF ZIP using --piv.")
            continue
        fig = wake(args.piv) if number == 6 else PLOTS[number]()
        target = args.out / f"Figure{number:02d}.pdf"
        fig.savefig(target, dpi=600, metadata={"CreationDate": None})
        plt.close(fig)
        print(target)


if __name__ == "__main__":
    main()
