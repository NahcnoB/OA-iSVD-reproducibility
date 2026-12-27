"""CFD annotations for the final TikZ plate. Positions are in physical coordinates."""

import numpy as np


def _finite(values):
    a = np.asarray(values, dtype=float)
    if not np.isfinite(a).all():
        raise ValueError("Expected finite coordinates and parameters.")
    return a


def _points(values, minimum=1):
    p = _finite(values)
    if p.ndim != 2 or p.shape[1] != 2 or len(p) < minimum:
        raise ValueError(f"Supply at least {minimum} coordinate pairs.")
    return p


def _grid(x, y, *fields, mask=None):
    x, y = _finite(x), _finite(y)
    for axis in (x, y):
        if axis.ndim != 1 or len(axis) < 2 or not np.all(np.diff(axis) > 0):
            raise ValueError("Use strictly increasing one-dimensional x and y axes.")
    shape = (len(y), len(x))
    blocked = np.zeros(shape, dtype=bool) if mask is None else np.array(mask, copy=True)
    if blocked.shape != shape or blocked.dtype.kind != "b":
        raise ValueError("Use a Boolean mask of shape (len(y), len(x)).")
    arrays = [np.ma.asarray(f, dtype=float) for f in fields]
    for a in arrays:
        if a.shape != shape:
            raise ValueError("Field shape must equal (len(y), len(x)).")
        blocked |= np.ma.getmaskarray(a)
    if blocked.all() or any(not np.isfinite(a.data[~blocked]).all() for a in arrays):
        raise ValueError("The unmasked field must be finite and nonempty.")
    return x, y, *(np.ma.array(a.data, mask=blocked) for a in arrays)


def _pt(x, y):
    if not (np.isfinite(x) and np.isfinite(y)):
        raise ValueError("Nonfinite overlay position.")
    return f"({x:.5f},{y:.5f})"


def _draw(opt, path):
    return rf"\draw[{opt}] {path};"


def _arrow(a, b, opt):
    length = np.linalg.norm(np.subtract(b, a))
    if length == 0:
        return ""
    tip = min(2.7, length * 0.6)
    return _draw(
        opt + f",-{{Stealth[length={tip:.4f}bp,width={0.78 * tip:.4f}bp]}}",
        _pt(*a) + "--" + _pt(*b),
    )


def _paths(segments):
    # Earlier Matplotlib versions return successive two-point segments.
    path = []
    for segment in segments:
        if len(segment) < 2:
            continue
        if path and np.array_equal(segment[0], path[-1]):
            path.extend(segment[1:])
        else:
            if path:
                yield path
            path = list(segment)
    if path:
        yield path


class FlowMixin:
    """Overlay methods for linear Cartesian Box panels. Call in desired paint order."""

    def _page(self, x, y):
        if self.log:
            raise ValueError("Flow overlays require linear Cartesian axes.")
        return self.X(x), self.Y(y)

    def _clip_flow(self, commands):
        corner = _pt(self.x, self.y)
        opposite = _pt(self.x + self.w, self.y + self.h)
        self.f.put(
            rf"\begin{{scope}}\clip {corner} rectangle {opposite};"
            + "\n".join(commands)
            + r"\end{scope}"
        )

    def _path(self, points):
        return "--".join(_pt(*self._page(x, y)) for x, y in points)

    def section(self, a, b, *, opt="ink,dashed,line width=.65bp"):
        """Mark a section between two physical points."""
        p = _points([a, b], 2)
        if np.array_equal(*p):
            raise ValueError("A section needs distinct endpoints.")
        self._clip_flow([_draw(opt, self._path(p))])

    def circle(self, x, y, r, *, opt="draw=ink,fill=white,line width=.65bp"):
        """Cylinder boundary with radius r in data units."""
        x, y, r = _finite([x, y, r])
        if r <= 0:
            raise ValueError("Radius must be positive.")
        u, v = self._page(x, y)
        rx, ry = self.X(x + r) - u, self.Y(y + r) - v
        _finite([rx, ry])
        path = _pt(u, v) + f" ellipse [x radius={rx:.5f}bp,y radius={ry:.5f}bp]"
        self._clip_flow([_draw(opt, path)])

    def polygon(self, points, *, opt="draw=ink,fill=white,line width=.65bp"):
        self._clip_flow([_draw(opt, self._path(_points(points, 3)) + "--cycle")])

    def vortex_centers(self, points, *, opt="draw=ink,fill=white,line width=.55bp"):
        """Mark supplied centers. This method does not identify or track vortices."""
        marks = []
        for x, y in _points(points):
            u, v = self._page(x, y)
            marks.append(_draw(opt, _pt(u, v) + " circle[radius=2.3bp]"))
            marks.append(
                _draw(
                    opt,
                    _pt(u - 1.6, v)
                    + "--"
                    + _pt(u + 1.6, v)
                    + " "
                    + _pt(u, v - 1.6)
                    + "--"
                    + _pt(u, v + 1.6),
                )
            )
        self._clip_flow(marks)

    def quiver(
        self, x, y, u, v, *, scale, stride=1, mask=None, opt="ink,line width=.35bp"
    ):
        """Arrow displacements equal scale times (u, v), without local normalization."""
        x, y, u, v = _grid(x, y, u, v, mask=mask)
        if not isinstance(stride, (int, np.integer)) or stride < 1:
            raise ValueError("Stride must be a positive integer.")
        if not np.isfinite(scale) or scale <= 0:
            raise ValueError("Specify a positive finite velocity-to-length scale.")
        arrows = []
        for j in range(0, len(y), stride):
            for i in range(0, len(x), stride):
                if u.mask[j, i]:
                    continue
                start = self._page(x[i], y[j])
                end = self._page(x[i] + scale * u[j, i], y[j] + scale * v[j, i])
                arrows.append(_arrow(start, end, opt))
        self._clip_flow(arrows)

    def contours(
        self,
        x,
        y,
        z,
        levels,
        *,
        mask=None,
        opt="ink,line width=.48bp",
        negative="dashed",
        positive="solid",
        zero="dotted",
    ):
        """Signed isolines from a rectilinear field, including nonuniform grids."""
        from contourpy import contour_generator

        x, y, z = _grid(x, y, z, mask=mask)
        levels = _finite(levels)
        if levels.ndim != 1 or not levels.size or not np.all(np.diff(levels) > 0):
            raise ValueError("Use a nonempty sequence of increasing levels.")
        engine = contour_generator(
            x=x, y=y, z=z, corner_mask=False, line_type="Separate"
        )
        curves = []
        for level in levels:
            style = negative if level < 0 else positive if level > 0 else zero
            for path in engine.lines(level):
                if len(path) > 1:
                    curves.append(_draw(opt + "," + style, self._path(path)))
        self._clip_flow(curves)

    def streamlines(
        self,
        x,
        y,
        u,
        v,
        *,
        density=1.0,
        seeds=None,
        mask=None,
        opt="ink,line width=.38bp",
    ):
        """Integrate a snapshot on a uniform grid, without opening a GUI."""
        from matplotlib.figure import Figure

        x, y, u, v = _grid(x, y, u, v, mask=mask)
        for axis in (x, y):
            if not np.allclose(np.diff(axis), axis[1] - axis[0], atol=0, rtol=1e-6):
                raise ValueError("Streamlines require a uniform Cartesian grid.")
        if not np.isfinite(density) or density < 1 / 30:
            raise ValueError("Use finite streamline density >= 1/30.")
        starts = None if seeds is None else _points(seeds)
        fig = Figure()
        try:
            plot = fig.subplots().streamplot(
                x, y, u, v, density=density, start_points=starts
            )
            curves = []
            for path in _paths(plot.lines.get_segments()):
                coords = np.array([self._page(*p) for p in path])
                distance = np.cumsum(np.linalg.norm(np.diff(coords, axis=0), axis=1))
                if distance[-1] == 0:
                    continue
                mid = np.searchsorted(distance, distance[-1] / 2)
                curves.append(_draw(opt, "--".join(_pt(*p) for p in coords)))
                curves.append(_arrow(coords[mid], coords[mid + 1], opt))
            self._clip_flow(curves)
        finally:
            fig.clear()

    def roi(
        self,
        xr,
        yr,
        *,
        inset=None,
        opt="ink,dashed,line width=.6bp",
        links="ink,line width=.35bp",
    ):
        """Outline a region and optionally join its facing edge to an inset Box."""
        (x0, x1), (y0, y1) = _finite([xr, yr])
        if not (
            self.xr[0] <= x0 < x1 <= self.xr[1] and self.yr[0] <= y0 < y1 <= self.yr[1]
        ):
            raise ValueError("The selected region must lie inside the source panel.")
        l, b = self._page(x0, y0)
        r, t = self._page(x1, y1)
        lines = []
        if inset is not None:
            if (
                inset.f is not self.f
                or inset.log
                or not np.allclose([inset.xr, inset.yr], [xr, yr], atol=0, rtol=1e-9)
            ):
                raise ValueError(
                    "Inset must use this figure and the selected physical bounds."
                )
            left, bottom = inset.x, inset.y
            right, top = left + inset.w, bottom + inset.h
            if left >= r or right <= l:
                a, c = (r, left) if left >= r else (l, right)
                pairs = [((a, b), (c, bottom)), ((a, t), (c, top))]
            elif bottom >= t or top <= b:
                a, c = (t, bottom) if bottom >= t else (b, top)
                pairs = [((l, a), (left, c)), ((r, a), (right, c))]
            else:
                raise ValueError("Place the inset outside the selected region.")
            lines = [_draw(links, _pt(*p) + "--" + _pt(*q)) for p, q in pairs]
        self._clip_flow([_draw(opt, _pt(l, b) + " rectangle " + _pt(r, t))])
        for line in lines:
            self.f.put(line)
