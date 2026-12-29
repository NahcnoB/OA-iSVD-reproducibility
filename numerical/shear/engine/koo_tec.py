"""Python numerical layers and TeX plates, with optional legacy Tecplot export."""

# Derived from shear-layer-scattering v1.0.0. See ENGINE_LICENSE.txt.
import os, sys, re, math, warnings, json, tempfile, shutil, subprocess as sp
from pathlib import Path
from dataclasses import asdict, dataclass
import numpy as np
from flow import FlowMixin
from validate import layer_dir, record

native = Path("native")
layers = Path("layers")
plots = {}
pal = {
    "blue": (24, 87, 155),
    "red": (194, 68, 17),
    "teal": (0, 120, 102),
    "ink": (28, 37, 48),
    "fog": (145, 154, 159),
    "violet": (110, 64, 143),
}
ramp = [
    (17, 53, 111),
    (47, 100, 172),
    (110, 159, 212),
    (188, 214, 239),
    (253, 253, 252),
    (247, 203, 186),
    (230, 138, 111),
    (196, 72, 57),
    (132, 24, 42),
]
palettes = {
    "diverging": ramp,
    "sequential": [
        (248, 250, 244),
        (205, 235, 221),
        (143, 207, 201),
        (83, 174, 186),
        (45, 137, 168),
        (37, 100, 151),
        (32, 67, 117),
        (21, 37, 74),
    ],
    "cyclic": [
        (76, 48, 128),
        (46, 102, 177),
        (28, 159, 177),
        (91, 188, 128),
        (225, 203, 84),
        (231, 131, 55),
        (196, 62, 69),
        (144, 43, 111),
        (76, 48, 128),
    ],
}
styles = {"-": "solid", "--": "dashed", ":": "dotted", "-.": "dash dot", "": ""}
shapes = {
    ".": "CIRCLE",
    "o": "CIRCLE",
    "s": "SQUARE",
    "^": "DEL",
    "d": "DIAMOND",
    "": "CIRCLE",
}


def rgb(c):
    return "R=%d G=%d B=%d" % tuple(c)


def texcol(k, c):
    return r"\definecolor{%s}{RGB}{%d,%d,%d}" % (k, *c)


def pt(x, y):
    if not math.isfinite(x) or not math.isfinite(y):
        raise ValueError("Nonfinite drawing coordinate")
    return "(%.5f,%.5f)" % (x, y)


def sym(c):
    return list(pal).index(c) + 1


def ag(x):
    if not isinstance(x, (int, float, np.floating, np.integer)):
        return str(x)
    t = "%g" % x
    if "e" in t:
        base, power = t.split("e")
        return ("" if base == "1" else base + r"\times ") + "10^{%d}" % int(power)
    return t


@dataclass(frozen=True)
class Scale:
    lo: float
    hi: float
    cmap: str = "diverging"
    group: str = "main"

    def __post_init__(self):
        object.__setattr__(self, "lo", float(self.lo))
        object.__setattr__(self, "hi", float(self.hi))
        if not (
            math.isfinite(self.lo) and math.isfinite(self.hi) and self.lo < self.hi
        ):
            raise ValueError("Scale needs finite increasing bounds")
        if (
            self.cmap not in palettes
            or not isinstance(self.group, str)
            or not self.group.strip()
        ):
            raise ValueError("Use a named scale group and a supported palette")
        if self.cmap == "diverging" and self.lo != -self.hi:
            raise ValueError("Diverging scales must be symmetric about zero")

    @property
    def colors(self):
        return palettes[self.cmap]


def _scale(lim, scale):
    if (lim is None) == (scale is None):
        raise ValueError("Specify either lim or scale")
    if scale is not None:
        if not isinstance(scale, Scale):
            raise TypeError("Expected Scale")
        return scale
    return lim if isinstance(lim, Scale) else Scale(-float(lim), float(lim))


header = (
    r"""\documentclass[border=1bp]{standalone}
\usepackage{tikz,amsmath,newtxtext,newtxmath,graphicx}
\usetikzlibrary{arrows.meta}
"""
    + "\n".join(
        texcol(k, c)
        for k, c in list(pal.items())
        + [
            (name + str(i), c)
            for name, colors in palettes.items()
            for i, c in enumerate(colors)
        ]
        + [("p" + str(i), c) for i, c in enumerate(ramp)]
    )
    + r"""
\begin{document}
\fontsize{8.8}{10}\selectfont
"""
)
picture = r"\begin{tikzpicture}[x=1bp,y=1bp,line width=.56bp,text=ink,draw=ink,inner sep=0,outer sep=0,>=Stealth]"


def _marker(x, y, m, c, sz):
    r = sz / 2
    if m in ("o", "."):
        shape = pt(x, y) + " circle(%.4fbp)" % r
    else:
        offsets = {
            "s": [(-0.9, -0.9), (-0.9, 0.9), (0.9, 0.9), (0.9, -0.9)],
            "d": [(0, 1.1), (-1.1, 0), (0, -1.1), (1.1, 0)],
            "^": [(0, 1.1), (-1, -0.8), (1, -0.8)],
        }
        shape = (
            " -- ".join(pt(x + r * dx, y + r * dy) for dx, dy in offsets[m])
            + " -- cycle"
        )
    return r"\draw[fill=%s,draw=%s,line width=.72bp] %s;" % (
        c if m == "." else "white",
        c,
        shape,
    )


DEFAULT_LINE_BP = 0.75


class Figure:
    def __init__(s, name, width_mm=None, *, line_width=DEFAULT_LINE_BP):
        if not re.fullmatch("[A-Za-z][A-Za-z0-9_]*", name) or name.casefold() in {
            k.casefold() for k in plots
        }:
            raise ValueError("Invalid or duplicate figure name: " + name)
        if width_mm is not None and not (math.isfinite(width_mm) and width_mm > 1):
            raise ValueError("Invalid final width")
        if not math.isfinite(line_width) or line_width <= 0:
            raise ValueError("Invalid data line width")
        s.line_width = float(line_width)
        s.width_mm = width_mm
        s.key = name
        plots[name] = s
        s.panes = []
        s.back = []
        s.fg = []
        s.bars = []
        s.grid = None
        s.legends = []
        s.legend_placements = []

    def put(s, a):
        s.fg.append(a)

    def label(s, x, y, st, at="center", c="ink", size=8.8, angle=0, options=""):
        s.put(
            r"\node[anchor=%s,rotate=%s,text=%s,font={\fontsize{%.2f}{10}\selectfont},%s] at %s {%s};"
            % (at, angle, c, size, options, pt(x, y), st)
        )

    def line(s, a, b, opt=""):
        s.put(r"\draw[%s] %s -- %s;" % (opt, pt(*a), pt(*b)))

    def keyline(s, x, y, t, c="blue", style="-", m=None, lw=None):
        if (
            c not in pal
            or style not in styles
            or (m is not None and m not in shapes)
            or not (style or m)
        ):
            raise ValueError("Invalid or invisible legend entry")
        if style:
            width = s.line_width if lw is None else lw
            if not math.isfinite(width) or width <= 0:
                raise ValueError("Invalid legend line width")
            s.line((x, y), (x + 16, y), f"{c},line width={width:g}bp," + styles[style])
        if m:
            s.put(_marker(x + 8, y, m, c, 3.8))
        s.label(x + 19, y, t, "west", size=8.4)

    def legend(
        s,
        items,
        *,
        bottom=None,
        panels=None,
        placement="auto",
        rows=1,
        outside_label=None,
    ):
        """One semantic group. bottom=(center x, top y, usable width) in bp."""
        from legend_fit import CORNERS

        items = list(items)
        if placement not in ("auto", "inside", "bottom", "top", *CORNERS):
            raise ValueError("Unknown legend placement")
        if (
            not isinstance(rows, int)
            or not 1 <= rows <= len(items)
            or (
                bottom is not None
                and (
                    len(bottom) != 3
                    or not all(map(math.isfinite, bottom))
                    or bottom[2] <= 0
                )
            )
        ):
            raise ValueError("Invalid legend rows or outside space")
        keys = []
        saved = s.fg
        try:
            s.fg = []
            if outside_label:
                s.label(0, 0, outside_label, at="west", size=8.4)
            prefix = s.fg
            for item in items:
                s.fg = []
                s.keyline(0, 0, *item)
                keys.append(s.fg)
        finally:
            s.fg = saved
        s.legends.append(
            dict(
                keys=keys,
                prefix=prefix,
                bottom=bottom,
                rows=rows,
                hosts=None if panels is None else tuple(panels),
                mode=placement,
            )
        )

    def bar(s, x, y, w, lim=None, title="", ticks=None, *, scale=None, height=6):
        sc = _scale(lim, scale)
        if (
            not all(map(math.isfinite, (x, y, w, height)))
            or not w > 0
            or not height > 0
        ):
            raise ValueError("Bar dimensions must be positive")
        labs = ticks if ticks is not None else [sc.lo, (sc.lo + sc.hi) / 2, sc.hi]
        pairs = (
            list(labs.items()) if isinstance(labs, dict) else [(a, ag(a)) for a in labs]
        )
        if (
            not pairs
            or len({a for a, _ in pairs}) != len(pairs)
            or not all(sc.lo <= a <= sc.hi for a, _ in pairs)
        ):
            raise ValueError("Invalid colorbar ticks")
        s.bars.append(sc)
        k = w / (len(sc.colors) - 1)
        for j in range(len(sc.colors) - 1):
            s.put(
                r"\shade[left color=%s%d,right color=%s%d] %s rectangle %s;"
                % (
                    sc.cmap,
                    j,
                    sc.cmap,
                    j + 1,
                    pt(x + j * k, y),
                    pt(x + (j + 1) * k + 0.03, y + height),
                )
            )
        s.put(r"\draw %s rectangle %s;" % (pt(x, y), pt(x + w, y + height)))
        for a, lab in pairs:
            xx = x + (a - sc.lo) / (sc.hi - sc.lo) * w
            s.line((xx, y), (xx, y + 1.7))
            s.label(xx, y - 2, "$" + str(lab) + "$", "north", size=8.25)
        if title:
            s.label(x + w / 2, y + height + 4, title, "south")

    def preflight(s):
        if not s.panes:
            raise ValueError("Empty plate " + s.key)
        scales = {}
        for p in s.panes:
            if p.field is None:
                if not p.curves:
                    raise ValueError("Empty line panel " + p.name)
                continue
            sc = p.scale
            if scales.setdefault(sc.group, sc) != sc:
                raise ValueError(
                    f"{p.name}: inconsistent limits or palette in group {sc.group}"
                )
        for bar in s.bars:
            if scales.get(bar.group) != bar:
                raise ValueError("Unmatched colorbar or mismatched scale: " + bar.group)
        if s.bars and set(scales) != {b.group for b in s.bars}:
            raise ValueError("One or more field groups have no matching colorbar")
        if not s.bars and len(scales) > 1:
            raise ValueError("Separate field groups need distinct colorbars")
        if s.grid:
            s.grid.check()

    def build(s, *, backend):
        code = [picture] + s.back + [p.overlays() for p in s.panes] + s.fg
        s.legend_placements = []
        if s.legends:
            from legend_fit import arrange

            keys, s.legend_placements = arrange(s, code)
            code.extend(keys)
        code.append(r"\end{tikzpicture}")
        tex = "\n".join(code)
        if s.width_mm is not None:
            tex = (
                r"\resizebox{%.7fbp}{!}{" % (s.width_mm * 72 / 25.4 - 2)
                + "%\n"
                + tex
                + "%\n}"
            )
        Path(s.key + ".tex").write_text(header + tex + "\n\\end{document}\n")
        run(
            [
                "pdflatex",
                "-no-shell-escape",
                "-halt-on-error",
                "-interaction=nonstopmode",
                s.key + ".tex",
            ]
        )
        run(
            [
                "pdftoppm",
                "-scale-to",
                "1500",
                "-singlefile",
                "-png",
                s.key + ".pdf",
                s.key,
            ]
        )
        run(
            [
                "pdftoppm",
                "-gray",
                "-scale-to",
                "1100",
                "-singlefile",
                "-png",
                s.key + ".pdf",
                s.key + "_gray",
            ]
        )
        record(
            s.key,
            [p.metadata() for p in s.panes],
            s.width_mm,
            backend=backend,
            legends=s.legend_placements,
        )


def ticks(v):
    return v if isinstance(v, dict) else {k: ag(k) for k in v}


class Box(FlowMixin):
    def __init__(
        s,
        f,
        name,
        x,
        y,
        w,
        h,
        xr,
        yr,
        xt,
        yt,
        xlabel="",
        ylabel="",
        tag="",
        log="",
        off=28,
        title="",
        yl=True,
        xtop=True,
        xl=True,
    ):
        if not re.fullmatch("[A-Za-z0-9_]+", name):
            raise ValueError("Invalid panel name")
        if (
            len(xr) != 2
            or len(yr) != 2
            or not np.isfinite([x, y, w, h, *xr, *yr]).all()
            or not (w > 0 and h > 0 and xr[1] > xr[0] and yr[1] > yr[0])
        ):
            raise ValueError("Invalid geometry or axis bounds")
        if (
            log not in ("", "x", "y", "xy")
            or ("x" in log and xr[0] <= 0)
            or ("y" in log and yr[0] <= 0)
        ):
            raise ValueError("Invalid log axes")
        xt, yt = ticks(xt), ticks(yt)
        if not all(xr[0] <= v <= xr[1] for v in xt) or not all(
            yr[0] <= v <= yr[1] for v in yt
        ):
            raise ValueError("Tick outside axis limits")
        s.titles = ("X", "Y")
        s.name = f.key + "_" + name
        s.f = f
        s.w = w
        s.h = h
        s.x = x
        s.y = y
        s.xr = tuple(xr)
        s.yr = tuple(yr)
        s.log = log
        s.curves = []
        s.field = None
        if any(s.name.casefold() == p.name.casefold() for p in f.panes):
            raise ValueError("Duplicate panel name " + s.name)
        s.scale = None
        f.panes.append(s)
        s.X = lambda t: x + w * s.norm(t, s.xr, "x")
        s.Y = lambda t: y + h * s.norm(t, s.yr, "y")
        f.put(r"\draw %s rectangle %s;" % (pt(x, y), pt(x + w, y + h)))
        for axis, tk, lo, hi, scale in [("x", xt, *xr, s.X), ("y", yt, *yr, s.Y)]:
            labs = ticks(tk)

            def tick(t, n):
                if not lo <= t <= hi:
                    return
                a = scale(t)
                if axis == "x":
                    for b, d in [(y, n), (y + h, -n)][: 2 if xtop else 1]:
                        f.line((a, b), (a, b + d))
                else:
                    for b, d in [(x, n), (x + w, -n)]:
                        f.line((b, a), (b + d, a))

            if axis in log:
                for j in range(int(np.floor(np.log10(lo))), int(np.ceil(np.log10(hi)))):
                    for m in [1, 2, 3, 4, 5, 6, 7, 8, 9]:
                        if hi / lo > 1.0e4 and m not in [1, 2, 5]:
                            continue
                        if m * 10.0**j not in labs:
                            tick(m * 10.0**j, 2.2 if m == 1 else 1.35)
            else:
                v = sorted(labs)
                for a, b in zip(v, v[1:]):
                    tick((a + b) / 2, 1.5)
            for a, t in labs.items():
                tick(a, 3.1)
                if t is None or t == "":
                    continue
                t = str(t)
                if axis == "x" and xl:
                    f.label(scale(a), y - 3, "$" + t + "$", "north", size=8.35)
                elif axis == "y" and yl:
                    f.label(x - 3, scale(a), "$" + t + "$", "east", size=8.35)
        if xlabel:
            f.label(x + w / 2, y - 15, xlabel, "north", size=9.3)
        if ylabel:
            f.label(
                x - off,
                y + h / 2,
                ylabel,
                angle=0 if ylabel in ("$A$", "$H$", "$y$", "$X$") else 90,
                size=9.3,
            )
        if tag:
            f.label(x - 7, y + h + 5, "$(" + tag + ")$", "south east", size=9.4)
        if title:
            f.label(x + w / 2, y + h + 5, title, "south")

    def norm(s, t, r, d):
        if d in s.log:
            return np.log(t / r[0]) / np.log(r[1] / r[0])
        return (t - r[0]) / (r[1] - r[0])

    def xy(s, x, y, c="blue", ls="-", mark="", name="", lw=None, sz=3.65):
        lw = s.f.line_width if lw is None else lw
        if c not in pal or ls not in styles or mark not in shapes or not (mark or ls):
            raise ValueError("Unsupported or invisible line style")
        if not (math.isfinite(lw) and math.isfinite(sz) and lw > 0 and sz > 0):
            raise ValueError("Invalid line or symbol size")
        x, y = (_vector(v) for v in (x, y))
        if len(x) != len(y) or (len(x) == 1 and not mark):
            raise ValueError(
                "Need paired x,y values and visible marks for isolated points"
            )
        if ("y" in s.log and np.any(y <= 0)) or ("x" in s.log and np.any(x <= 0)):
            raise ValueError(
                "Nonpositive coordinate on logarithmic axis. Split the curve and disclose omitted zeros."
            )
        if any(u in name for u in ['"', chr(39), "\n", "\r"]):
            raise ValueError("Use a simple plain-text zone title.")
        s.curves.append(
            (
                np.column_stack([x, y]),
                c,
                ls,
                mark,
                name or "curve %d" % (len(s.curves) + 1),
                lw,
                sz,
            )
        )

    def mark(s, x, y, c="blue", m="o", **kw):
        s.xy(x, y, c, "", m, **kw)

    def flood(s, x, y, z, lim=None, *, scale=None):
        if s.field is not None:
            raise ValueError("Only one flood layer per panel")
        if s.log:
            raise ValueError("Field panels require linear coordinates")
        sc = _scale(lim, scale)
        x, y = (_vector(v) for v in (x, y))
        if (
            min(len(x), len(y)) < 2
            or not np.all(np.diff(x) > 0)
            or not np.all(np.diff(y) > 0)
        ):
            raise ValueError("Expected increasing field axes")
        if np.ma.is_masked(z) or np.iscomplexobj(z):
            raise ValueError("Resolve masked or complex values before plotting")
        z = np.asarray(z, dtype=float)
        if z.shape != (len(y), len(x)) or not np.isfinite(z).all():
            raise ValueError("Expected finite z[ny,nx]")
        if sc.cmap == "cyclic" and any(
            np.any(abs(np.diff(z, axis=ax)) > (sc.hi - sc.lo) / 2) for ax in (0, 1)
        ):
            warnings.warn(
                f"{s.name}: phase jump exceeds half a cycle. Check the branch cut and phase resolution."
            )
        tol = (sc.hi - sc.lo) * 1e-10
        if z.min() < sc.lo - tol or z.max() > sc.hi + tol:
            raise ValueError(
                f"{s.name}: scale does not cover data [{z.min()}, {z.max()}]"
            )
        X, Y = np.meshgrid(x, y)
        s.field = (np.c_[X.ravel(), Y.ravel(), z.ravel()], sc, len(x), len(y))
        s.scale = sc

    def note(s, x, y, t, c="ink", **kw):
        s.f.label(s.X(x), s.Y(y), t, c=c, **kw)

    def overlays(s):
        if s.field is None or not s.curves:
            return ""
        out = [
            r"\begin{scope}\clip %s rectangle %s;"
            % (pt(s.x, s.y), pt(s.x + s.w, s.y + s.h))
        ]
        for data, c, ls, mark, name, lw, sz in s.curves:
            positions = [(s.X(x), s.Y(y)) for x, y in data]
            if ls:
                out.append(
                    r"\draw[%s,%s,line width=%.3fbp] " % (c, styles[ls], lw)
                    + " -- ".join(pt(*p) for p in positions)
                    + ";"
                )
            if mark:
                out.extend(_marker(x, y, mark, c, sz) for x, y in positions)
        return "\n".join(out + [r"\end{scope}"])

    def metadata(s):
        field = s.field is not None
        data = s.field[0] if field else np.vstack([curve[0] for curve in s.curves])
        return dict(
            name=s.name,
            kind="field" if field else "line",
            rows=len(data),
            data=data,
            bounds=list(map(float, (*s.xr, *s.yr))),
            scale=asdict(s.scale) if field else None,
            colors=[list(color) for color in s.scale.colors] if field else None,
            overlays=len(s.curves) if field else 0,
        )

    def write_dat(s, folder):
        """Write the same full-precision POINT data for either renderer."""
        line = s.field is None
        with (folder / (s.name + ".dat")).open("w", encoding="utf-8") as a:
            print('VARIABLES="X","Y"' + ("" if line else ',"Value"'), file=a)
            if line:
                for d, c, ls, m, n, l, z in s.curves:
                    print('ZONE T="%s", I=%d, F=POINT' % (n, len(d)), file=a)
                    np.savetxt(a, d, fmt="%.17g")
            else:
                v, _, nx, ny = s.field
                print('ZONE T="%s", I=%d, J=%d, F=POINT' % (s.name, nx, ny), file=a)
                np.savetxt(a, v, fmt="%.17g")

    def macro(s):
        native.mkdir(exist_ok=True)
        s.write_dat(native)
        line = s.field is None
        tp = "XYLINE" if line else "CARTESIAN2D"
        ax = "XYLINEAXIS" if line else "TWODAXIS"
        a = f'''$!NEWLAYOUT
$!READDATASET '"{s.name}.dat"'
  READDATAOPTION=NEW
  INITIALPLOTTYPE={tp}
$!FRAMELAYOUT SHOWBORDER=NO SHOWHEADER=NO WIDTH=6 HEIGHT={6 * s.h / s.w:.9f}
$!{ax} AXISMODE=INDEPENDENT
 VIEWPORTPOSITION {{X1=2 X2=98 Y1=2 Y2=98}}
'''
        for j, r in [("x", s.xr), ("y", s.yr)]:
            a += " %sDETAIL %s {SHOWAXIS=NO %s RANGEMIN=%.17g RANGEMAX=%.17g}\n" % (
                j.upper(),
                "1" if line else "",
                "COORDSCALE=LOG" if j in s.log else "",
                *r,
            )
        a += f"$!{ax} GRIDAREA {{DRAWBORDER=NO}}\n"
        if line:
            for k, t in pal.items():
                a += "$!BASICCOLOR CUSTOM%d {%s}\n" % (sym(k), rgb(t))
            a += "$!GLOBALLINEPLOT LEGEND {SHOW=NO}\n$!DELETELINEMAPS\n"
            for i, (d, c, ls, m, n, l, z) in enumerate(s.curves, 1):
                col = "CUSTOM%d" % sym(c)
                # Tecplot EPS uses width and height differently for tall line plots.
                z *= {"s": 1.20, "^": 1.13, "d": 1.08}.get(m, 1.0)
                fill = "USELINECOLOR" if m == "." else "USEBACKGROUNDCOLOR"
                shape = shapes[m]
                pat = {
                    "-": "SOLID",
                    "--": "DASHED",
                    ":": "DOTTED",
                    "-.": "DASHDOT",
                    "": "SOLID",
                }[ls]
                a += f"""$!CREATELINEMAP
$!LINEMAP [{i}]
 NAME = '{n}'
 ASSIGN {{ZONE={i} XAXISVAR=1 YAXISVAR=2}}
 LINES {{SHOW={"YES" if ls else "NO"} COLOR={col} LINETHICKNESS={l * 96 / s.h:.4f} LINEPATTERN={pat} PATTERNLENGTH={700 / max(s.w, 1.3 * s.h):.3f}}}
 SYMBOLS {{SHOW={"YES" if m else "NO"} COLOR={col} SYMBOLSHAPE {{GEOMSHAPE={shape}}} SIZE={z * 96 / s.w:.3f} LINETHICKNESS={72 / s.h:.3f} FILLMODE={fill}}}
"""
            a += f"""$!ACTIVELINEMAPS = [1-{len(s.curves)}]
$!LINEPLOTLAYERS SHOWSYMBOLS=YES
$!PRINTSETUP PALETTE=COLOR
$!EXPORTSETUP EXPORTFORMAT=EPS
$!EXPORTSETUP EXPORTFNAME='{s.name}.eps'
"""
        else:
            sc = s.scale
            cname = "Koo" + sc.cmap.title()
            a += f"$!CREATECOLORMAP\n NAME='{cname}'\n NUMCONTROLPOINTS={len(sc.colors)}\n"
            for i, t in enumerate(sc.colors):
                a += (
                    " CONTROLPOINT %d {COLORMAPFRACTION=%.5f LEADRGB {%s} TRAILRGB {%s}}\n"
                    % (i + 1, i / (len(sc.colors) - 1), rgb(t), rgb(t))
                )
            a += f"""$!GLOBALCONTOUR 1 VAR=3
 COLORMAPNAME='{cname}'
 LEGEND {{SHOW=NO}}
 COLORMAPFILTER {{COLORMAPDISTRIBUTION=CONTINUOUS CONTINUOUSCOLOR {{CMIN={sc.lo} CMAX={sc.hi}}}}}
$!FIELDMAP [1] CONTOUR {{CONTOURTYPE=FLOOD FLOODCOLORING=GROUP1}}
$!FIELDLAYERS SHOWMESH=NO SHOWCONTOUR=YES SHOWEDGE=NO SHOWSHADE=NO
$!EXPORTSETUP EXPORTFORMAT=PNG
$!EXPORTSETUP IMAGEWIDTH={max(980, round(s.w * 9.0))}
$!EXPORTSETUP EXPORTFNAME='{s.name}.png'
"""
        a += "$!EXPORT EXPORTREGION=CURRENTFRAME\n$!SAVELAYOUT '" + s.name + ".lay'\n"
        titles = s.titles
        if len(titles) != 2 or not all(
            re.fullmatch(r"[a-zA-Z0-9 ()_.,+/%^-]+", w) for w in titles
        ):
            raise ValueError("Use simple ASCII titles")
        for j, t in zip(["X", "Y"], titles):
            a += (
                '$!%s %sDETAIL %s {SHOWAXIS=YES TITLE {TITLEMODE=USETEXT TEXT="%s"}}\n'
                % (ax, j, "1" if line else "", t)
            )
        a += "$!%s VIEWPORTPOSITION {X1=15 X2=%s Y1=17 Y2=%s}\n" % (
            ax,
            94 if line else 73,
            92 if line else 75,
        )
        if not line:
            a += (
                "$!CONTOURLEVELS NEW\n CONTOURGROUP=1\n RAWDATA\n5\n"
                + "\n".join("%.17g" % t for t in np.linspace(sc.lo, sc.hi, 5))
                + "\n"
            )
            a += "$!GLOBALCONTOUR 1 LEGEND {SHOW=YES HEADER {SHOW=NO} XYPOS {X=98 Y=84} NUMBERTEXTSHAPE {HEIGHT=2.7}}\n"
        a += "$!SAVELAYOUT '" + s.name + "_edit.lay'\n"
        (native / (s.name + ".mcr")).write_text("#!MC 1410\n" + a)
        return a

    def finish(s):
        b = native / s.name
        line = s.field is None
        path = b.with_suffix(".lay")
        txt = path.read_text(encoding="latin1").replace(str(native.resolve()), ".")
        path.write_text(txt, encoding="latin1")
        edit = native / (s.name + "_edit.lay")
        edit.write_text(
            edit.read_text(encoding="latin1").replace(str(native.resolve()), "."),
            encoding="latin1",
        )
        if line:
            path = b.with_suffix(".eps")
            txt = path.read_text(encoding="latin1")
            bounds = re.search(r"7 z ([-0-9]+) ([-0-9]+) (\d+) (\d+) erc", txt)
            if not bounds:
                raise ValueError(f"Unrecognized Tecplot EPS bounds: {path}")
            x, y, w, h = map(int, bounds.groups())
            txt = re.sub(r"%%HiResBoundingBox: [^\n]*\n", "", txt)
            txt = txt.replace(
                "%%EndComments",
                "%%%%HiResBoundingBox: %.4f %.4f %.4f %.4f\n%%%%EndComments"
                % (x * 0.025, y * 0.025, (x + w) * 0.025, (y + h) * 0.025),
            )
            path.write_text(txt, encoding="latin1")
            run(["epstopdf", "--hires", str(path)])
        ext = ".pdf" if line else ".png"
        s.place(b.with_suffix(ext), viewport=0.96)

    def place(s, path, viewport=1.0):
        """TeX owns the axes. Only the Tecplot export has a 2% inset per edge."""
        width, height = s.w / viewport, s.h / viewport
        # Matplotlib omits an explicit PDF stroke command for the default 1 bp.
        # Restore that default so imported lines don't inherit the 0.56 bp frame.
        reset = r"\pgfsetlinewidth{1bp}" if path.suffix == ".pdf" else ""
        s.f.back.append(
            r"\begin{scope}%s\clip %s rectangle %s;"
            % (reset, pt(s.x, s.y), pt(s.x + s.w, s.y + s.h))
            + r"\node[anchor=south west] at %s {\includegraphics[width=%.6fbp,height=%.6fbp]{%s}};\end{scope}"
            % (
                pt(s.x - (width - s.w) / 2, s.y - (height - s.h) / 2),
                width,
                height,
                path,
            )
        )


def _vector(data):
    if np.ma.is_masked(data) or np.iscomplexobj(data):
        raise ValueError("Resolve masked or complex data explicitly")
    arr = np.atleast_1d(np.asarray(data, dtype=float))
    if arr.ndim != 1 or not arr.size or not np.isfinite(arr).all():
        raise ValueError("Expected a nonempty finite 1-D coordinate")
    return arr


def run(cmd, cwd=None):
    proc = sp.run(
        cmd,
        stdout=sp.PIPE,
        stderr=sp.STDOUT,
        cwd=cwd,
        env=dict(os.environ, PWD=str(Path(cwd or ".").resolve())),
    )
    if proc.returncode:
        raise RuntimeError(
            f"{cmd[0]} failed ({proc.returncode}): "
            + proc.stdout[-2200:].decode(errors="replace")
        )
    return proc.stdout


def _paths(fig, folder):
    paths = [
        fig.key + ext for ext in [".pdf", ".png", "_gray.png", ".tex", ".check.json"]
    ]
    for pane in fig.panes:
        extensions = [".dat", ".png", ".pdf"]
        if folder == native:
            extensions += [".mcr", ".lay", "_edit.lay", ".eps"]
        paths.extend(str(folder / (pane.name + ext)) for ext in extensions)
    return paths


def _check_names(work, root, folder):
    owners = {}

    def claim(path, who):
        key = path.casefold()
        if key in owners:
            raise ValueError(
                f"Output filename collision: {path} ({owners[key]}, {who})"
            )
        owners[key] = who

    for f in work:
        f.preflight()
        for path in _paths(f, folder):
            claim(path, f.key)
    # A render selected by plate name must not overwrite a sibling, even in a later run.
    for path in root.glob("*.check.json"):
        if path.name in {f.key + ".check.json" for f in work}:
            continue
        obj = json.loads(path.read_text())
        for key in obj.get("sha256", {}):
            if key.casefold() in owners:
                raise ValueError(f"Output {key} already belongs to {path.name}")
    if (root / folder).is_symlink():
        raise ValueError(f"Use a dedicated local directory for {folder} files")


def _tecplot(panes, tec):
    (native / "render.mcr").write_text(
        "#!MC 1410\n" + "".join(p.macro() for p in panes)
    )
    log = run([tec, "-b", "render.mcr"], native)
    Path("tecplot.log").write_bytes(log)
    for p in panes:
        if not (native / (p.name + "_edit.lay")).is_file():
            raise RuntimeError(
                p.name + " failed: " + log[-1800:].decode(errors="replace")
            )
        p.finish()


def _matplotlib(panes):
    from mpl_layers import draw_layer

    for p in panes:
        path = layers / (p.name + (".pdf" if p.field is None else ".png"))
        p.write_dat(layers)
        draw_layer(p, path, pal)
        p.place(path)


def render(names=None, *, backend=None):
    """Use Matplotlib by default. Opt into Tecplot explicitly for LAY files."""
    if backend is None:
        backend = os.environ.get("KOO_FIGURES_BACKEND", "matplotlib")
    folder = layer_dir(backend)
    wanted = sys.argv[1:] if names is None else names
    if isinstance(wanted, str):
        wanted = [wanted]
    if set(wanted) - set(plots):
        raise ValueError("Unknown plate: " + str(set(wanted) - set(plots)))
    work = [f for k, f in plots.items() if not wanted or k in wanted]
    if not work:
        raise ValueError("No matching plate")
    root = Path.cwd()
    _check_names(work, root, folder)
    if backend == "tecplot":
        tec = shutil.which(os.environ.get("TEC", ""))
        if not tec:
            raise RuntimeError("Set TEC for Tecplot export or use backend='matplotlib'")
        tec = str(Path(tec).resolve())
    if "SKIP" in os.environ:
        warnings.warn("SKIP is ignored. Regenerating all numerical layers.")
    panes = [p for f in work for p in f.panes]
    with tempfile.TemporaryDirectory(prefix="koo_build_", dir=root) as tmp:
        try:
            os.chdir(tmp)
            folder.mkdir()
            for f in work:
                f.back.clear()
            if backend == "matplotlib":
                _matplotlib(panes)
            else:
                _tecplot(panes, tec)
            for f in work:
                f.build(backend=backend)
            pending = [
                p
                for p in Path(".").rglob("*")
                if p.is_file()
                and (
                    p.suffix
                    in (".json", ".png", ".tex", ".pdf", ".mcr", ".eps", ".dat", ".lay")
                    or p.name == "tecplot.log"
                )
            ]
            for p in pending:
                out = root / p
                if out.is_symlink() or (out.exists() and not out.is_file()):
                    raise ValueError(f"Invalid output destination {out}")
            (root / folder).mkdir(exist_ok=True)
            for p in sorted(pending, key=lambda path: path.suffix == ".json"):
                os.replace(p, root / p)
        finally:
            os.chdir(root)
