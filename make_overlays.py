"""Overlay the generated values on Figure 10 (panels c and d) of the article PDF.

Left: the figure as published. Right: the same crop with
  - a red ring around every dot that replay.py reproduces,
  - a black + at the generated value (A + B * z of MATLAB rng(0); randn), drawn at the dot's own x position
    and at the y position of the generated value,
  - a grey ring around every extracted dot that is not reproduced (none in this figure),
  - a label per panel with the stream positions and the constants of each day.
Writes overlays/figure_10_overlay.png. Needs PyMuPDF, NumPy and matplotlib. Run replay.py first: it writes compare.csv.
"""
import csv
from pathlib import Path

import fitz
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np
from matplotlib.lines import Line2D

from replay import DATA, FIRST_DRAW, RECIPE, TOL

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1038--s41598-020-79744-7.pdf"
OUT = HERE / "overlays"
ZOOM = 6          # render scale (pixels per pt)
PAGE = 12
CLIP = fitz.Rect(140, 224, 565, 392)      # both scatter plots with axes, labels and the legend


def main():
    OUT.mkdir(exist_ok=True)
    gen = {(r["panel"], int(r["day"]), int(r["dot"])): r for r in csv.DictReader(open(HERE / "compare.csv"))}
    dots = []
    for r in csv.DictReader(open(DATA, encoding="utf-8")):
        g = gen[(r["panel"], int(r["day"]), int(r["dot"]))]
        dots.append({"panel": r["panel"], "day": int(r["day"]), "x": float(r["x_pt"]), "y": float(r["y_pt"]),
                     "value": float(r["y_value"]), "generated": float(g["generated"]),
                     "diff": abs(float(g["diff"])), "ok": abs(float(g["diff"])) <= TOL})
    # y position (pt) of a generated value: the axis calibration of each panel is linear (pt = a * value + b)
    for p in "cd":
        pd = [d for d in dots if d["panel"] == p]
        a, b = np.polyfit([d["value"] for d in pd], [d["y"] for d in pd], 1)
        for d in pd:
            d["y_gen"] = a * d["generated"] + b

    page = fitz.open(PDF)[PAGE - 1]
    pix = page.get_pixmap(matrix=fitz.Matrix(ZOOM, ZOOM), clip=CLIP)
    img = np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)[..., :3]
    ok = [d for d in dots if d["ok"]]
    bad = [d for d in dots if not d["ok"]]
    xy = lambda rows, k="y": ([d["x"] for d in rows], [d[k] for d in rows])

    w_in = 7.5 * CLIP.width / max(CLIP.width, CLIP.height) + 0.5
    h_in = 7.5 * CLIP.height / max(CLIP.width, CLIP.height) + 0.9
    fig, axes = plt.subplots(1, 2, figsize=(2 * w_in, h_in), dpi=200)
    for ax in axes:
        ax.imshow(img, extent=[CLIP.x0, CLIP.x1, CLIP.y1, CLIP.y0], interpolation="lanczos")
        ax.set_xlim(CLIP.x0, CLIP.x1)
        ax.set_ylim(CLIP.y1, CLIP.y0)
        ax.axis("off")
    axes[0].set_title("Figure 10c and 10d as published", fontsize=11)
    axes[1].set_title(f"Figure 10: {len(ok)} of {len(dots)} dots reproduced by MATLAB rng(0); randn", fontsize=11)
    ax = axes[1]
    if bad:
        ax.scatter(*xy(bad), s=22, facecolors="none", edgecolors="0.55", linewidths=0.5)
    ax.scatter(*xy(ok), s=22, facecolors="none", edgecolors="#d62728", linewidths=0.5)
    ax.scatter(*xy(ok, "y_gen"), s=10, marker="+", color="black", linewidths=0.5)
    for panel, (x, y) in {"c": (232, 240), "d": (452, 238)}.items():
        first = FIRST_DRAW[panel]
        lines = [f"Panel {panel}: draws {first}-{first + 29}, y = A + B z"]
        lines += [f"day {k}: {RECIPE[k][0]:.6f} + {RECIPE[k][1]:.6f} z" for k in range(1, 9)]
        ax.text(x, y, "\n".join(lines), fontsize=4.6, va="top", ha="left", color="#d62728", family="monospace",
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#d62728", lw=0.4, alpha=0.92))
    handles = [
        Line2D([], [], ls="", marker="o", mfc="none", mec="#d62728", label="published dot, reproduced"),
        Line2D([], [], ls="", marker="+", color="black", label="generated value (A + B z)"),
        Line2D([], [], ls="", marker="o", mfc="none", mec="0.55", label="published dot, not reproduced (none)"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=8, frameon=False)
    fig.text(0.5, 0.085, f"max |published - generated| in this figure: {max(d['diff'] for d in ok):.2e} "
             "axis units (coefficient sparsity)", ha="center", fontsize=7.5, color="0.3")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.13, wspace=0.03)
    fig.savefig(OUT / "figure_10_overlay.png")
    plt.close(fig)
    print("wrote", sorted(p.name for p in OUT.glob("*.png")))


if __name__ == "__main__":
    main()
