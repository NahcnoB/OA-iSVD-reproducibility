"""Publication grids in final-size bp. Rows run from top to bottom."""

import math
from string import ascii_lowercase
from koo_tec import Box, ticks


class Grid:
    def __init__(
        self,
        figure,
        rows,
        cols,
        *,
        aspect=1.45,
        sharex=False,
        sharey=False,
        bars=None,
        legend=0,
        left=39,
        right=11,
        hgap=None,
        vgap=None,
        tags=True,
    ):
        if figure.width_mm is None or figure.grid is not None or figure.panes:
            raise ValueError("Start with a fresh Figure(width_mm=...)")
        if (
            not all(isinstance(v, int) and v > 0 for v in (rows, cols))
            or rows * cols > 26
        ):
            raise ValueError("Expected a positive panel grid of at most 26 cells")
        if (
            bars not in (None, "row", "figure")
            or not isinstance(legend, int)
            or legend < 0
        ):
            raise ValueError(
                "Use bars='row' or 'figure' and a nonnegative legend row count"
            )
        self.f = figure
        self.rows, self.cols = rows, cols
        self.sharex, self.sharey = sharex, sharey
        self.tags = tags
        self.bars, self.legend_rows = bars, legend
        self.items, self.axes, self.bar_scales = {}, {}, {}
        self.has_legend = False
        self.W = figure.width_mm * 72 / 25.4 - 2
        self.left = left
        self.dx = (24 if sharey else 47) if hgap is None else hgap
        self.dy = (26 if sharex else 46) if vgap is None else vgap
        self.w = (self.W - left - right - (cols - 1) * self.dx) / cols
        aspects = (
            [float(aspect)] * rows if isinstance(aspect, (float, int)) else list(aspect)
        )
        if len(aspects) != rows or not all(math.isfinite(a) and a > 0 for a in aspects):
            raise ValueError("Specify positive width/height per row")
        self.heights = [self.w / a for a in aspects]
        if min(self.w, *self.heights) < 30 or min(self.dx, self.dy, left, right) < 0:
            raise ValueError(
                "Grid too narrow. Increase width, change aspect, or split the figure."
            )
        self.span = self.W - left - right
        self.ys = [0.0] * rows
        # Reserve space below both the x labels and the lowest colorbar.
        self.legend_ys = [8 + 14 * i for i in reversed(range(legend))]
        self.footer = self.legend_ys[0] + 9 if legend else 0
        level = self.footer + 29 + (36 if bars else 0)
        for i in reversed(range(rows)):
            self.ys[i] = level
            level += self.heights[i] + self.dy + (36 if bars == "row" else 0)
        self.top = self.ys[0] + self.heights[0]
        figure.grid = self
        # Reserve the exact intended frame even when labels are very short.
        figure.put(
            r"\path (0,%.6f) -- (%.6f,%.6f);" % (self.footer, self.W, self.footer)
        )

    def box(self, row, col, xr, yr, xt, yt, **kwargs):
        if (
            not (0 <= row < self.rows and 0 <= col < self.cols)
            or (row, col) in self.items
        ):
            raise ValueError("Cell outside grid or already in use")
        xt, yt = ticks(xt), ticks(yt)
        for shared, key, r, t in [
            (self.sharex, ("x", col), xr, xt),
            (self.sharey, ("y", row), yr, yt),
        ]:
            if shared:
                spec = (tuple(r), dict(t), key[0] in kwargs.get("log", ""))
                if self.axes.setdefault(key, spec) != spec:
                    raise ValueError(f"Mismatched shared axis {key}")
        if self.sharex and row != self.rows - 1:
            kwargs.update(xl=False, xlabel="")
        if self.sharey and col != 0:
            kwargs.update(yl=False, ylabel="")
        if self.tags:
            kwargs.setdefault("tag", ascii_lowercase[row * self.cols + col])
        name = kwargs.pop("name", f"r{row + 1}c{col + 1}")
        kwargs.setdefault("off", 29)
        b = Box(
            self.f,
            name,
            self.left + col * (self.w + self.dx),
            self.ys[row],
            self.w,
            self.heights[row],
            xr,
            yr,
            xt,
            yt,
            **kwargs,
        )
        self.items[row, col] = b
        return b

    def colorbar(self, scale, title="", *, row=None, ticks=None, width=None):
        if (
            self.bars is None
            or (self.bars == "figure" and row is not None)
            or (self.bars == "row" and row not in range(self.rows))
        ):
            raise ValueError("Match the colorbar to the specified grid mode and row")
        if row in self.bar_scales:
            raise ValueError("Duplicate grid colorbar")
        w = min(self.span * 0.66, 215) if width is None else width
        if not 0 < w <= self.span:
            raise ValueError("Insufficient space for this colorbar")
        y = (
            self.footer + 12
            if row is None or row == self.rows - 1
            else self.ys[row] - (33 if self.sharex else 53)
        )
        self.f.bar(
            self.left + (self.span - w) / 2,
            y,
            w,
            scale=scale,
            title=title,
            ticks=ticks,
            height=6.1,
        )

        self.bar_scales[row] = scale

    def legend(self, items, *, placement="auto", panels=None, outside_label=None):
        """One shared key. Defer fitting until all panels and notes exist."""
        if not self.legend_rows or self.has_legend:
            raise ValueError(
                "Reserve positive legend rows and supply a single entry list"
            )
        self.f.legend(
            items,
            rows=self.legend_rows,
            placement=placement,
            panels=panels,
            outside_label=outside_label,
        )
        self.has_legend = True

    def check(self):
        if len(self.items) != self.rows * self.cols:
            raise ValueError("Missing grid panel")
        if self.legend_rows and not self.has_legend:
            raise ValueError("Reserved legend was not supplied")
        if self.bars:
            expected = set()
            for (i, j), p in self.items.items():
                if p.field is None:
                    continue
                key = i if self.bars == "row" else None
                expected.add(key)
                if self.bar_scales.get(key) != p.scale:
                    raise ValueError(f"{p.name}: scale and grid colorbar do not match")
            if not expected or expected != set(self.bar_scales):
                raise ValueError("Grid colorbar does not match the field panels")
