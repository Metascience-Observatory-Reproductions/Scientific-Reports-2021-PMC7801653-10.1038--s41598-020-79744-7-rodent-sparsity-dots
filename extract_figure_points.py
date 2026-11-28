"""Read the plotted dots of Figure 10c and 10d (page 12 of the article PDF) and convert them to axis units.

Needs PyMuPDF (`pip install pymupdf`) and the article PDF saved as
sources/10.1038--s41598-020-79744-7.pdf (open access, not redistributed with this repository).
Writes two CSV files that the other scripts read:

  axes.csv     the grid lines of the two scatter plots: PDF coordinate (pt) and tick label
  <name>.csv   one row per plotted dot: panel, day, dot number (drawing order within its day),
               PDF x and y (pt), and x and y converted to axis units
               (c: x = time in s, d: x = number of occupied bins per trial; y = coefficient sparsity)

How it works. Each dot is a filled circle drawn as four Bezier curves (3.4 pt wide); its centre is the
centre of its bounding box. The 8 dots of the legend (isolated, next to the words "Day 1" ... "Day 8")
give the colour of each day. The axes are calibrated from the light-grey grid lines of each panel
(horizontal grid lines for y, vertical ones for x), whose tick labels are read from the page text:
value = a + b * coordinate, least squares, and the largest tick residual is printed.
Dots keep the order in which the PDF draws them.

Run:  python extract_figure_points.py
"""

import csv
import re
import sys
from pathlib import Path

import fitz  # PyMuPDF
import numpy as np

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1038--s41598-020-79744-7.pdf"
OUT = HERE / "Scientific-Reports-2021-PMC7801653-10.1038--s41598-020-79744-7-rodent-sparsity-dots.csv"
AXES = HERE / "axes.csv"
PAGE = 12
GRID = (0.873, 0.873, 0.873)      # colour of the light-grey grid lines


def grid_panels(page):
    """The two scatter panels: (x0, x1, y0, y1 of the plot area, vertical lines x, horizontal lines y)."""
    panels = []
    for d in page.get_drawings(extended=True):
        if d.get("type") != "s" or not d.get("color") or len(d["items"]) < 12:
            continue
        if not all(abs(a - b) < 0.01 for a, b in zip(d["color"], GRID)):
            continue
        r = d["rect"]
        if r.y0 < 200:                           # panels a and b (bar charts) are above
            continue
        xs = sorted({round(it[1].x, 2) for it in d["items"] if abs(it[1].x - it[2].x) < 1e-6})
        ys = sorted({round(it[1].y, 2) for it in d["items"] if abs(it[1].y - it[2].y) < 1e-6})
        px = [v for it in d["items"] for v in (it[1].x, it[2].x)]    # the horizontal lines span the plot area
        py = [v for it in d["items"] for v in (it[1].y, it[2].y)]
        panels.append((min(px), max(px), min(py), max(py), xs, ys))
    panels.sort()
    return panels


def label_for(words, pos, axis, plot):
    """Numeric tick label of a grid line at `pos` (pt): left of the plot for y, below it for x."""
    for w in words:
        if not re.fullmatch(r"\d+(\.\d+)?", w[4]):
            continue
        cx, cy = (w[0] + w[2]) / 2, (w[1] + w[3]) / 2
        if axis == "y" and abs(cy - pos) < 4 and plot[0] - 12 < w[2] < plot[0]:
            return float(w[4])
        if axis == "x" and abs(cx - pos) < 4 and plot[3] < cy < plot[3] + 14:
            return float(w[4])
    return None


def main():
    if not PDF.exists():
        sys.exit(f"missing {PDF}: save the open-access article PDF there first")
    page = fitz.open(str(PDF))[PAGE - 1]
    words = page.get_text("words")
    panels = grid_panels(page)
    assert len(panels) == 2, len(panels)
    cal, axes_rows = {}, []
    for name, (x0, x1, y0, y1, xs, ys) in zip("cd", panels):
        for axis, lines in (("x", xs), ("y", ys)):
            pts = [(p, label_for(words, p, axis, (x0, x1, y0, y1))) for p in lines]
            pts = [(p, v) for p, v in pts if v is not None]
            pos = np.array([p for p, _ in pts])
            val = np.array([v for _, v in pts])
            b, a = np.polyfit(pos, val, 1)
            cal[(name, axis)] = (a, b)
            print(f"panel {name} {axis} axis: {len(pts)} grid lines, value = {a:.5f} + {b:.7f} * pt, "
                  f"largest tick residual {np.abs(a + b * pos - val).max():.5f} axis units")
            for p, v in pts:
                axes_rows.append({"panel": name, "axis": axis, "grid_pt": f"{p:.3f}", "tick_label": f"{v:g}"})

    # circles in drawing order
    dots, order = [], 0
    for d in page.get_drawings(extended=True):
        if d.get("type") in ("clip", "group"):
            continue
        order += 1
        r = d["rect"]
        if d["type"] == "fs" and [it[0] for it in d["items"]] == ["c"] * 4 and 3.3 < r.width < 3.5:
            dots.append({"order": order, "x": (r.x0 + r.x1) / 2, "y": (r.y0 + r.y1) / 2,
                         "fill": tuple(round(float(v), 3) for v in d["fill"])})
    # legend: dots to the right of the second panel's plot area, labelled "Day k"
    legend = {}
    for d in dots:
        if panels[0][1] < d["x"] < panels[1][0]:
            near = [w for w in words if abs((w[1] + w[3]) / 2 - d["y"]) < 3 and 0 < w[0] - d["x"] < 25
                    and re.fullmatch(r"\d", w[4])]
            legend[d["fill"]] = int(near[0][4])
    assert sorted(legend.values()) == list(range(1, 9)), legend

    rows, count = [], {}
    for d in dots:
        if d["fill"] not in legend:
            continue
        if panels[0][0] < d["x"] < panels[0][1]:
            panel = "c"
        elif panels[1][0] < d["x"] < panels[1][1]:
            panel = "d"
        else:
            continue
        day = legend[d["fill"]]
        count[(panel, day)] = count.get((panel, day), 0) + 1
        ax, bx = cal[(panel, "x")]
        ay, by = cal[(panel, "y")]
        rows.append({"figure": "Figure 10", "panel": panel, "day": day, "dot": count[(panel, day)],
                     "draw_order": d["order"], "x_pt": f"{d['x']:.4f}", "y_pt": f"{d['y']:.5f}",
                     "x_value": f"{ax + bx * d['x']:.4f}", "y_value": f"{ay + by * d['y']:.6f}"})
    rows.sort(key=lambda r: (r["panel"], r["day"], r["dot"]))
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    with open(AXES, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(axes_rows[0]))
        w.writeheader()
        w.writerows(axes_rows)
    print(f"wrote {OUT.name}: {len(rows)} dots in {len(count)} columns of "
          f"{sorted(set(count.values()))} dots; wrote {AXES.name}")


if __name__ == "__main__":
    main()
