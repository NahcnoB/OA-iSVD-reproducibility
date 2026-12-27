"""Fit measured TeX legend keys to the ink of a complete, unscaled plate."""

from pathlib import Path
from tempfile import TemporaryDirectory
import math
import re

import numpy as np
from PIL import Image

from koo_tec import header, picture, run

# Distances are in PostScript points (bp), in the unscaled drawing.
CORNERS = ("upper right", "upper left", "lower right", "lower left")
PPB = 4
BOUNDS = (
    r"\makeatletter\typeout{KOOBOX:\number\pgf@picminx,\number\pgf@picminy,"
    r"\number\pgf@picmaxx,\number\pgf@picmaxy}\makeatother"
)


def _measure(plate, entries):
    """Use one throwaway TeX pass for all keys and the unlegended proof."""
    parts = [header]
    for entry in entries:
        parts.extend(
            [r"\setbox0=\hbox{%", picture, *entry, BOUNDS, r"\end{tikzpicture}}%"]
        )
    parts.extend([*plate, BOUNDS, r"\end{tikzpicture}", r"\end{document}"])
    with TemporaryDirectory(dir=".") as folder:
        p = Path(folder) / "measure"
        p.with_suffix(".tex").write_text("\n".join(parts))
        run(
            [
                "pdflatex",
                "-no-shell-escape",
                "-halt-on-error",
                "-interaction=nonstopmode",
                "-output-directory=" + folder,
                str(p.with_suffix(".tex")),
            ]
        )
        log = p.with_suffix(".log").read_text(errors="replace")
        boxes = [
            tuple(int(s) / 65536 * 72 / 72.27 for s in row.split(","))
            for row in re.findall(r"KOOBOX:([0-9,-]+)", log)
        ]
        if len(boxes) != len(entries) + 1:
            raise ValueError("Could not measure the TeX legend and plot")
        x0, y0, x1, y1 = boxes.pop()
        run(
            [
                "pdftoppm",
                "-singlefile",
                "-r",
                str(PPB * 72),
                "-png",
                str(p.with_suffix(".pdf")),
                str(p),
            ]
        )
        with Image.open(p.with_suffix(".png")) as im:
            ink = np.any(np.asarray(im.convert("RGB")) < 254, axis=2)
        # standalone provides a 1 bp border. Reject an unexpected coordinate map.
        if (
            max(
                abs(v * PPB - n)
                for v, n in zip((x1 - x0 + 2, y1 - y0 + 2), ink.shape[::-1])
            )
            > 2
        ):
            raise ValueError("Unexpected TeX proof dimensions")
    return boxes, ink, x0 - 1, y1 + 1, y0


def _layout(boxes, rows):
    """Return exact total dimensions and offsets for a centered stack of rows."""
    lines = []
    for r in range(rows):
        group = boxes[r * len(boxes) // rows : (r + 1) * len(boxes) // rows]
        w = sum(b[2] - b[0] for b in group) + 12 * (len(group) - 1)
        lines.append((group, w, min(b[1] for b in group), max(b[3] for b in group)))
    width = max(line[1] for line in lines)
    offsets, y = [], 0
    for group, w, ymin, ymax in lines:
        x = 0 if len(group) == 1 and len(boxes) == rows else (width - w) / 2
        for left, _, right, _ in group:
            offsets.append((x - left, y - ymax))
            x += right - left + 12
        y -= ymax - ymin + 5
    return width, -y - 5, offsets


def _overlap(rect, other, gap):
    x, y, w, h = rect
    u, v, a, b = other
    return x < u + a + gap and u < x + w + gap and y > v - b - gap and v > y - h - gap


def arrange(f, plate):
    """Choose one host per semantic group. Coordinates refer to top left."""
    entries = []
    for group in f.legends:
        entries.extend(group["keys"])
        if group["prefix"]:
            entries.append(group["prefix"])
    boxes, ink, left, top, floor = _measure(plate, entries)
    start = min(p.x for p in f.panes)
    end = max(p.x + p.w for p in f.panes)
    used, code, report = [], [], []

    def clear(rect, gap):
        if any(_overlap(rect, old, gap) for old in used):
            return False
        x, y, w, h = rect
        i, j = (x - left) * PPB, (top - y) * PPB
        a, b = (max(0, math.floor(t - gap * PPB)) for t in (i, j))
        c, d = (max(0, math.ceil(t + gap * PPB)) for t in (i + w * PPB, j + h * PPB))
        return not ink[b:d, a:c].any()

    for group in f.legends:
        mode = group["mode"]
        keys = group["keys"]
        n = len(keys)
        sizes, boxes = boxes[:n], boxes[n:]
        # Center symbol-only samples over the same imaginary line as line samples.
        sizes = [(min(0, x), y, u, v) for x, y, u, v in sizes]
        prefix_box = boxes.pop(0) if group["prefix"] else None
        hosts = f.panes if group["hosts"] is None else group["hosts"]
        if not hosts or any(p not in f.panes for p in hosts):
            raise ValueError("Legend host must belong to this figure")
        options = []
        if mode not in ("bottom", "top"):
            for rows in dict.fromkeys([n, 1, n // 2 if n % 2 == 0 else n]):
                w, h, offsets = _layout(sizes, rows)
                for p in hosts:
                    if p.field is not None or w + 16 > p.w or h + 16 > p.h:
                        continue
                    # Keep large keys out of small panels even when the data are sparse.
                    if mode == "auto" and (
                        w * h > 0.16 * p.w * p.h or w > 0.60 * p.w or h > 0.54 * p.h
                    ):
                        continue
                    for corner in CORNERS:
                        if mode not in ("auto", "inside", corner):
                            continue
                        x = p.x + 8 if "left" in corner else p.x + p.w - 8 - w
                        y = p.y + h + 8 if "lower" in corner else p.y + p.h - 8
                        rect = (x, y, w, h)
                        if not clear(rect, 3):
                            continue

                        # Compare free space towards the curves, excluding the outer frame.
                        def room(d):
                            grow_x = min(d, p.w - w - 14)
                            grow_y = min(d, p.h - h - 14)
                            return clear(
                                (
                                    x - (grow_x if "right" in corner else 0),
                                    y + (grow_y if "lower" in corner else 0),
                                    w + grow_x,
                                    h + grow_y,
                                ),
                                2,
                            )

                        space = sum(room(d) for d in (2, 4, 7, 10, 14, 19))
                        score = space + 0.6 * ("upper" in corner) + 0.35 * (rows == n)
                        options.append((score, rect, offsets, corner, p.name, rows))
        if options:
            _, rect, offsets, position, host, rows = max(options, key=lambda a: a[0])
        else:
            if mode not in ("bottom", "top", "auto"):
                raise ValueError(
                    f"No clear {mode} legend position. Try auto or bottom."
                )
            # A key for the upper row should not be read as a key for unrelated
            # panels below it. Otherwise prefer the centered lower margin.
            above = mode == "top" or (
                mode == "auto"
                and group["bottom"] is None
                and any(p.y + p.h < min(q.y for q in hosts) for p in f.panes)
            )
            default = ((start + end) / 2, floor - 5, end - start)
            cx, y, span = default if above else (group["bottom"] or default)
            if prefix_box is not None:
                sizes = [prefix_box] + sizes
                keys = [group["prefix"]] + keys
            for rows in range(group["rows"], len(sizes) + 1):
                w, h, offsets = _layout(sizes, rows)
                if w <= span:
                    break
            else:
                raise ValueError(
                    "Legend label exceeds available width. Shorten or split it."
                )
            x = cx - w / 2
            if above:
                y = top + 4 + h
            else:
                for p in f.panes:
                    if p.x < x + w and x < p.x + p.w:
                        y = min(y, p.y - 4)
            rect = (x, y, w, h)
            while not clear(rect, 4):
                y += 1 if above else -1
                rect = (x, y, w, h)
            position, host = ("top" if above else "bottom"), None
        used.append(rect)
        x, y, w, h = rect
        info = dict(
            position=position,
            panel=host,
            rows=rows,
            items=n,
            rect_bp=[round(v, 3) for v in rect],
        )
        report.append(info)
        code.append(f"% Legend: {host or 'outside'} / {position} / {n} entries")
        for key, (dx, dy) in zip(keys, offsets, strict=True):
            code.extend(
                [
                    r"\begin{scope}[shift={(%.5f,%.5f)}]" % (x + dx, y + dy),
                    *key,
                    r"\end{scope}",
                ]
            )
    return code, report
