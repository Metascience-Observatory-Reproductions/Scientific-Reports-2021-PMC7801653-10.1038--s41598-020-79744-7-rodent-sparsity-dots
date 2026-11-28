"""Consistency checks on the plotted values of Figure 10c and 10d.

Run:  python checks.py     (needs numpy and pymupdf; reads the CSV written by extract_figure_points.py and
                            the article PDF in sources/; the stream is replay.py's MATLAB randn port)
"""

import csv
import re

import fitz
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

from extract_figure_points import PDF, label_for
from replay import DATA, FIRST_DRAW, HERE, RECIPE, TOL, matlab_randn

N_STREAM = 16000                       # draws per seed that MATLAB's export holds; searched in full
z = matlab_randn(N_STREAM)
rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
col = {}
for r in rows:
    col.setdefault((r["panel"], int(r["day"])), []).append(r)
Y = {k: np.array([float(r["y_value"]) for r in v]) for k, v in col.items()}
X = {k: float(v[0]["x_value"]) for k, v in col.items()}
Z = {p: z[FIRST_DRAW[p]:FIRST_DRAW[p] + 30] for p in "cd"}

print("1. What was read from the PDF")
print(f"   {len(rows)} dots in {len(col)} columns of {sorted({len(v) for v in col.values()})} dots (8 days x 2 panels)")
axes = list(csv.DictReader(open(HERE / "axes.csv", encoding="utf-8")))
for p in "cd":
    for ax in "xy":
        t = sorted((float(a["grid_pt"]), float(a["tick_label"])) for a in axes if a["panel"] == p and a["axis"] == ax)
        pos, val = np.array([q[0] for q in t]), np.array([q[1] for q in t])
        b, a = np.polyfit(pos, val, 1)
        print(f"   panel {p} {ax} axis: {len(t)} grid lines, largest residual of the linear calibration "
              f"{np.abs(a + b * pos - val).max():.5f} axis units (1 pt = {abs(b):.6f})")
dx = {p: np.ptp([float(r["x_pt"]) for r in rows if r["panel"] == p and r["day"] == "1"]) for p in "cd"}
print(f"   within a column all dots share one x position (spread {max(dx.values()):.1e} pt): the x value is a day mean, not a per-dot value")

print("\n2. Best window of the stream for each column (all 16,000 draws, seed 0; correlation of dot heights with the draws)")
W = sliding_window_view(z, 30)
Wc = W - W.mean(1, keepdims=True)
Wc /= np.sqrt((Wc ** 2).sum(1, keepdims=True))
worst_best, best_second = 1.0, 0.0
for (p, d) in sorted(Y, key=lambda k: (k[0], k[1])):
    y = Y[(p, d)]
    yc = (y - y.mean()) / np.sqrt(((y - y.mean()) ** 2).sum())
    r = Wc @ yc
    k = int(np.argmax(np.abs(r)))
    others = np.abs(r).copy()
    others[max(0, k - 29):k + 30] = 0                   # windows that overlap the best one
    worst_best = min(worst_best, abs(r[k]))
    best_second = max(best_second, others.max())
    if d in (1, 8):
        print(f"   panel {p} day {d}: best window starts at draw {k} (r = {r[k]:.7f}); "
              f"best non-overlapping window |r| = {others.max():.3f}")
print(f"   all 16 columns: smallest best |r| = {worst_best:.7f}; largest |r| of any other window = {best_second:.3f}")

print("\n3. The eight days of a panel are one stream window scaled and shifted")
for p in "cd":
    m = np.array([Y[(p, d)] for d in range(1, 9)])
    r = np.corrcoef(m)
    print(f"   panel {p}: smallest correlation between two days = {r[np.triu_indices(8, 1)].min():.7f}; "
          f"every day ranks its 30 dots in the same order: {len({tuple(np.argsort(v)) for v in m}) == 1}")
rcd = [np.corrcoef(Y[("c", d)], Y[("d", d)])[0, 1] for d in range(1, 9)]
print(f"   panel c against panel d, same day: correlation of dot j with dot j = {min(rcd):.3f} to {max(rcd):.3f} "
      "(one value for all days, since each panel uses one window)")
dd = np.array([np.abs(Y[("c", d)] - Y[("d", d)]).mean() for d in range(1, 9)])
print(f"   mean |c - d| per dot = {dd.mean():.4f} (day means differ by {max(abs(Y[('c', d)].mean() - Y[('d', d)].mean()) for d in range(1, 9)):.4f} at most)")

print("\n4. Constants per day: least-squares fit of the dots of both panels to draws (not forced to round numbers)")
print("   day   A (offset)   B (scale)   recipe A, B     largest residual   |A - recipe|, |B - recipe|")
fits = {}
for d in range(1, 9):
    yy = np.concatenate([Y[("d", d)], Y[("c", d)]])
    zz = np.concatenate([Z["d"], Z["c"]])
    b, a = np.polyfit(zz, yy, 1)
    fits[d] = (a, b)
    print(f"   {d}     {a:.6f}     {b:.6f}    {RECIPE[d][0]:.6f}, {RECIPE[d][1]:.6f}   {np.abs(yy - (a + b * zz)).max():.2e}"
          f"           {abs(a - RECIPE[d][0]):.1e}, {abs(b - RECIPE[d][1]):.1e}")
print(f"   B ranges {min(b for a, b in fits.values()):.5f} to {max(b for a, b in fits.values()):.5f}; "
      f"A (day mean) is highest on days 4 and 8: {sorted(fits, key=lambda d: -fits[d][0])[:2]}")

print("\n5. Control: the same constants at every other start position of the stream")
hits = {}
for (p, d), y in Y.items():
    a, b = RECIPE[d]
    n = (np.abs(y[None, :] - (a + b * W)) <= TOL).sum(1)
    n[FIRST_DRAW[p]] = 0
    hits[(p, d)] = int(n.max())
print(f"   dots (of 30) within {TOL} at the best other start, per column: max {max(hits.values())}, "
      f"median {int(np.median(list(hits.values())))}  (the true start gives 30 in all 16 columns)")

# ----- bar charts of Figure 10a, 10b and Figure 9b: where the day means come from
doc = fitz.open(str(PDF))


def calibrate(page, axis, region, tick_color_pred):
    """Linear map pt -> value for the grid lines in `region` (x0, y0, x1, y1) whose colour satisfies the predicate."""
    for d in page.get_drawings(extended=True):
        if d.get("type") != "s" or not d.get("color") or len(d["items"]) < 12 or not tick_color_pred(d["color"]):
            continue
        r = d["rect"]
        if not (r.x0 >= region[0] and r.y0 >= region[1] and r.x1 <= region[2] and r.y1 <= region[3]):
            continue
        px = [v for it in d["items"] for v in (it[1].x, it[2].x)]
        py = [v for it in d["items"] for v in (it[1].y, it[2].y)]
        plot = (min(px), max(px), min(py), max(py))
        lines = sorted({round(it[1].y, 2) for it in d["items"] if abs(it[1].y - it[2].y) < 1e-6}) if axis == "y" else []
        pts = [(p, label_for(page.get_text("words"), p, "y", plot)) for p in lines]
        pts = [(p, v) for p, v in pts if v is not None]
        pos, val = np.array([p for p, _ in pts]), np.array([v for _, v in pts])
        b, a = np.polyfit(pos, val, 1)
        return a, b, np.abs(a + b * pos - val).max()
    raise RuntimeError("grid not found")


grey = lambda c: all(abs(v - 0.873) < 0.01 for v in c)
light = lambda c: all(abs(v - 0.908) < 0.01 for v in c)
p12, p11 = doc[11], doc[10]


def bar_tops(page, region):
    for d in page.get_drawings(extended=True):
        if d.get("type") == "f" and d["items"] and len(d["items"]) == 8 and all(it[0] == "re" for it in d["items"]):
            r = d["rect"]
            if r.x0 >= region[0] and r.x1 <= region[2] and r.y0 >= region[1] and r.y1 <= region[3]:
                return [it[1].y0 for it in d["items"]]
    raise RuntimeError("bars not found")


print("\n6. x positions of the dots against the bars of Figure 10a (mean time) and 10b (bins per trial)")
ta, tb = bar_tops(p12, (170, 40, 340, 200)), bar_tops(p12, (385, 40, 550, 200))
a1, b1, e1 = calibrate(p12, "y", (170, 40, 340, 200), grey)
a2, b2, e2 = calibrate(p12, "y", (385, 40, 550, 200), grey)
ma, mb = [a1 + b1 * t for t in ta], [a2 + b2 * t for t in tb]
print("   day:                 " + "  ".join(f"{d:7d}" for d in range(1, 9)))
print("   Fig. 10a bar (s):    " + "  ".join(f"{v:7.3f}" for v in ma))
print("   Fig. 10c dots x (s): " + "  ".join(f"{X[('c', d)]:7.3f}" for d in range(1, 9)))
print("   Fig. 10b bar (bins): " + "  ".join(f"{v:7.2f}" for v in mb))
print("   Fig. 10d dots x:     " + "  ".join(f"{X[('d', d)]:7.2f}" for d in range(1, 9)))
print(f"   largest |dot x - bar|: {max(abs(ma[d - 1] - X[('c', d)]) for d in range(1, 9)):.3f} s, "
      f"{max(abs(mb[d - 1] - X[('d', d)]) for d in range(1, 9)):.3f} bins")

print("\n7. Coefficient sparsity of Figure 9b (bar height = mean, error bar half-length) against the Figure 10 dots")
a9, b9, e9 = calibrate(p11, "y", (375, 50, 560, 200), light)
tops = bar_tops(p11, (375, 50, 560, 200))
ebars = {}
for d in p11.get_drawings(extended=True):
    if d.get("type") == "s" and d.get("width") and abs(d["width"] - 2.08) < 0.01 and len(d["items"]) > 10:
        for it in d["items"]:
            if abs(it[1].x - it[2].x) < 1e-6:
                ebars.setdefault(round(it[1].x, 1), []).append((it[1].y, it[2].y))
xs = sorted(ebars)
half = []
for x in xs:
    ys = [v for seg in ebars[x] for v in seg]
    half.append(abs(b9) * (max(ys) - min(ys)) / 2)
m9 = [a9 + b9 * t for t in tops]
print(f"   y calibration residual {e9:.5f}; {len(m9)} bars, {len(half)} error bars")
print("   day   Fig 9b mean   half error bar   dots A    dots B    A - mean   B / half error bar")
for d in range(1, 9):
    A, Bq = fits[d]
    print(f"   {d}     {m9[d - 1]:.4f}        {half[d - 1]:.4f}          {A:.4f}    {Bq:.5f}   {A - m9[d - 1]:+.4f}    {Bq / half[d - 1]:.3f}")
print(f"   A - mean ranges {min(fits[d][0] - m9[d - 1] for d in range(1, 9)):+.4f} to {max(fits[d][0] - m9[d - 1] for d in range(1, 9)):+.4f}; "
      f"the spread of the dots (B) is {min(fits[d][1] / half[d - 1] for d in range(1, 9)):.2f}-{max(fits[d][1] / half[d - 1] for d in range(1, 9)):.2f} of the error bar half-length")
print("   (the Figure 9b error bars are not described in the article; whether they are SD or SE is not stated)")

print("\n8. Stream bookkeeping")
print("   panel d: draws 3741-3770; panel c: draws 4041-4070 (0-based). Draws 0-3740 and 3771-4040 (270 = 9 x 30 draws) "
      "are not used by any dot of this figure.")

print("\n9. Other figures of the article: do other series of dots or polyline vertices follow the same stream?")
import collections


def best_window(v):
    n = len(v)
    Wn = sliding_window_view(z, n)
    Wn = Wn - Wn.mean(1, keepdims=True)
    Wn /= np.sqrt((Wn ** 2).sum(1, keepdims=True))
    vc = (v - v.mean()) / np.sqrt(((v - v.mean()) ** 2).sum())
    r = np.abs(Wn @ vc)
    return float(r.max()), int(r.argmax())


found, n_series, skipped = [], 0, []
for pno in range(len(doc)):
    pg = doc[pno]
    drs = pg.get_drawings(extended=True)
    if len(drs) > 20000:
        skipped.append(pno + 1)         # pages made of hundreds of thousands of small drawings
        continue
    series, cols = [], collections.defaultdict(list)
    for d in drs:
        if d.get("type") in ("clip", "group"):
            continue
        rr = d["rect"]
        if d["type"] == "fs" and [it[0] for it in d["items"]] == ["c"] * 4:
            cols[(round(rr.x0 + rr.width / 2, 2), tuple(d["fill"]))].append((rr.y0 + rr.y1) / 2)
        pts = [p for it in d["items"] if it[0] == "l" for p in (it[1], it[2])]
        if len(pts) >= 12:
            series += [[p.y for p in pts], [p.x for p in pts]]
    series += [v for v in cols.values() if len(v) >= 12]
    for v in series:
        if 12 <= len(v) <= 500:
            n_series += 1
            r, k = best_window(np.array(v, float))
            if r > 0.9:
                found.append((pno + 1, len(v), k, round(r, 4)))
print(f"   {n_series} series of 12-500 values (dot columns, polyline x and y) on pages other than {skipped}, searched in the 16,000 draws:")
print(f"   {len([f for f in found if f[3] > 0.999])} with |r| > 0.999: all on page {sorted({f[0] for f in found if f[3] > 0.999})} "
      f"(the 16 columns above); best of the rest |r| = {max([f[3] for f in found if f[3] <= 0.999] or [0]):.3f} (12-point series match some window by chance)")
