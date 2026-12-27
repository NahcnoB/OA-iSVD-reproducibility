"""Full-bleed numerical layers for the common TeX axes and vector annotations."""

import numpy as np


def draw_layer(pane, path, palette):
    """Write a vector line PDF or a scalar field PNG, without a display server."""
    if pane.field is None:
        _lines(pane, path, palette)
    else:
        _field(pane, path)


def _lines(pane, path, palette):
    from matplotlib import rc_context
    from matplotlib.backends.backend_pdf import FigureCanvasPdf
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D

    # Match the printed dash lengths in bp, independent of linewidth and DPI.
    strokes = {
        "-": "-",
        "--": (0, (4, 4)),
        "-.": (0, (4, 1.6, 0.8, 1.6)),
        ":": (0, (0.8, 2)),
        "": "none",
    }
    marks = {
        "o": ("o", 1),
        ".": ("o", 1),
        "s": ("s", 0.9),
        "d": ("D", 1.1 / np.sqrt(2)),
        "^": ("^", 1),
        "": ("none", 1),
    }
    with rc_context(
        {
            "path.simplify": False,
            "path.sketch": None,
            "lines.scale_dashes": False,
            "figure.autolayout": False,
            "figure.constrained_layout.use": False,
        }
    ):
        fig = Figure(figsize=(pane.w / 72, pane.h / 72), dpi=72, frameon=False)
        canvas = FigureCanvasPdf(fig)
        for data, key, style, symbol, _, width, size in pane.curves:
            # Use the same transform as the TikZ ticks, even for small intervals
            # at large offsets, where Matplotlib's axis limits could auto-expand.
            x = pane.norm(data[:, 0], pane.xr, "x")
            y = pane.norm(data[:, 1], pane.yr, "y")
            color = np.asarray(palette[key]) / 255
            marker, factor = marks[symbol]
            line = Line2D(
                x,
                y,
                color=color,
                linewidth=width,
                linestyle=strokes[style],
                solid_capstyle="butt",
                dash_capstyle="butt",
                marker=marker,
                markersize=size * factor,
                markeredgecolor=color,
                markeredgewidth=0.72,
                markerfacecolor=color if symbol == "." else "white",
                fillstyle="full",
            )
            fig.add_artist(line, clip=True)
        # Direct PDF output bypasses savefig.bbox and GUI backend settings.
        canvas.print_pdf(path, metadata={"CreationDate": None})


def _samples(axis, limits, n):
    """Locate output pixel centers on a possibly nonuniform increasing axis."""
    a, b = limits
    coord = a + (b - a) * ((np.arange(n) + 0.5) / n)
    i = np.searchsorted(axis, coord, side="right").clip(1, len(axis) - 1) - 1
    u = (coord - axis[i]) / (axis[i + 1] - axis[i])
    return i, u.clip(0, 1), (coord >= axis[0]) & (coord <= axis[-1])


def _field(pane, path):
    from PIL import Image

    data, scale, nx, ny = pane.field
    grid = data.reshape(ny, nx, 3)
    w = max(980, round(9 * pane.w))
    h = max(1, round(w * pane.h / pane.w))
    i, u, inside_x = _samples(grid[0, :, 0], pane.xr, w)
    j, v, inside_y = _samples(grid[:, 0, 1], pane.yr[::-1], h)
    z = grid[:, :, 2]
    colors = np.asarray(scale.colors)
    stops = np.linspace(scale.lo, scale.hi, len(colors))
    cyclic = scale.cmap == "cyclic"
    if cyclic:
        # Interpolate unit phasors to avoid a false stripe at the phase cut.
        omega = 2 * np.pi / (scale.hi - scale.lo)
        z = np.exp(1j * omega * (z - scale.lo))

    def sample_rows(rows):
        return (1 - u) * z[rows, i] + u * z[rows, i + 1]

    # Limit temporary arrays on large publication plates.
    rgb = np.empty((h, w, 3), dtype=np.uint8)
    for start in range(0, h, 64):
        s = slice(start, start + 64)
        rows, t = j[s, None], v[s, None]
        value = (1 - t) * sample_rows(rows) + t * sample_rows(rows + 1)
        valid = inside_y[s, None] & inside_x
        # Figure 15. Mask bilinear cells that touch an excluded PIV site.
        if hasattr(pane, "valid_sites"):
            m = pane.valid_sites
            valid &= m[rows, i] & m[rows + 1, i] & m[rows, i + 1] & m[rows + 1, i + 1]
        if cyclic:
            valid &= np.abs(value) > 1e-12
            value = scale.lo + (np.angle(value) % (2 * np.pi)) / omega
        for k, channel in enumerate(colors.T):
            rgb[s, :, k] = np.rint(np.interp(value, stops, channel))
        rgb[s][~valid] = 205 if hasattr(pane, "valid_sites") else 255
    Image.fromarray(rgb).save(path)
