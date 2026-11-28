"""Regenerate the 480 plotted coefficient-sparsity values of Figure 10c and 10d from MATLAB's default stream.

Paper: Donnarumma F, Prevete R, Maisto D, Fuscone S, Irvine EM, van der Meer MAA, Kemere C, Pezzulo G,
"A framework to identify structured behavioral patterns within rodent spatial trajectories",
Scientific Reports 11, 468 (2021). https://doi.org/10.1038/s41598-020-79744-7

The values are the heights (y axis, "Coefficient Sparsity") of the dots of the two scatter plots of
Figure 10, page 12 of the article PDF: 8 days x 30 dots in panel c and again in panel d. They are read
from the vector graphics by extract_figure_points.py into the CSV next to this script. The recipe is

    rng(0);  z = randn(4071, 1);                 % MATLAB's default Mersenne Twister, standard normals
    panel d, day k:  y = A(k) + B(k) * z(3742:3771)     % draws 3741-3770, counting from 0
    panel c, day k:  y = A(k) + B(k) * z(4042:4071)     % draws 4041-4070, counting from 0

with one (A, B) per day, the same in both panels. (A, B) were fitted to the dots (least squares over both
panels of a day); they are not round numbers.

A dot position in a PDF has no printed digits: the coordinates are stored to about 0.001 pt, and the grid
lines used for the axis calibration are stored to 0.01 pt. The comparison therefore uses a tolerance
TOL = 1e-5 axis units (0.009 pt in panel c, 0.007 pt in panel d; about 0.25% of the 3.4 pt dot diameter)
instead of a printed rounding step.

MATLAB's randn has no public specification, so it is re-implemented below on the raw 32-bit outputs of the
Mersenne Twister (NumPy's legacy RandomState with seed 5489, which is what rng(0) and rng('default') set),
as a 256-layer ziggurat. It agrees with MATLAB's randn to about 1e-14; replay.m uses MATLAB's own randn.

Run:  python replay.py     (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "Scientific-Reports-2021-PMC7801653-10.1038--s41598-020-79744-7-rodent-sparsity-dots.csv"
TOL = 1e-5            # axis units; see the docstring

# day -> (A, B): value = A + B * z
RECIPE = {
    1: (0.276923, 0.009454),
    2: (0.284251, 0.009365),
    3: (0.289626, 0.009448),
    4: (0.382739, 0.008772),
    5: (0.284466, 0.009451),
    6: (0.283360, 0.009379),
    7: (0.271742, 0.009371),
    8: (0.330120, 0.009479),
}
FIRST_DRAW = {"d": 3741, "c": 4041}      # 0-based stream position of dot 1 of each panel
N_DRAWS = 4071

R_TAIL = 3.6541528853610088        # start of the tail (Marsaglia & Tsang, 256 layers)


def _ziggurat_tables():
    M = 2.0 ** 52
    v = R_TAIL * math.exp(-R_TAIL ** 2 / 2) + math.sqrt(math.pi / 2) * math.erfc(R_TAIL / math.sqrt(2))
    w, k, f = [0.0] * 256, [0.0] * 256, [0.0] * 256
    x1 = R_TAIL
    w[255], f[255] = x1 / M, math.exp(-0.5 * x1 * x1)
    k[0], w[0], f[0] = int(x1 * f[255] / v * M), v / f[255] / M, 1.0
    for i in range(254, 0, -1):
        x = math.sqrt(-2 * math.log(v / x1 + f[i + 1]))
        k[i + 1], w[i], f[i] = int(x / x1 * M), x / M, math.exp(-0.5 * x * x)
        x1 = x
    k[1] = 0.0
    return w, k, f


def matlab_randn(n, seed=5489):
    """n draws of MATLAB's randn after rng('default') (seed 5489).  Per draw: two 32-bit words a, b;
    layer = (b >> 24) + 1 mod 256; mantissa = ((a >> 3) << 24 | b & 0xFFFFFF) - 2**52 (53 bits,
    signed); accepted when below the layer's bound, else a wedge test with one 53-bit uniform
    (two words) or, in the base layer, the tail algorithm (two uniforms per try)."""
    w, k, f = _ziggurat_tables()
    words = np.random.RandomState(seed).randint(0, 2 ** 32, size=int(n * 2.4) + 400, dtype=np.uint32)
    words = [int(x) for x in words]
    pos = 0

    def nxt():
        nonlocal pos
        pos += 1
        return words[pos - 1]

    def u53():
        a, b = nxt() >> 5, nxt() >> 6
        return (a * 67108864.0 + b) / 9007199254740992.0

    out = np.empty(n)
    for j in range(n):
        while True:
            a, b = nxt(), nxt()
            layer = ((b >> 24) + 1) & 255
            q = (((a >> 3) << 24) | (b & 0xFFFFFF)) - 2 ** 52
            x = q * w[layer]
            if abs(q) < k[layer]:
                break
            if layer == 0:                                   # tail
                while True:
                    xx, yy = -math.log(u53()) / R_TAIL, -math.log(u53())
                    if yy + yy >= xx * xx:
                        break
                x = (R_TAIL + xx) if q > 0 else -(R_TAIL + xx)
                break
            if f[layer] + u53() * (f[layer - 1] - f[layer]) < math.exp(-0.5 * x * x):
                break
        out[j] = x
    return out


# ---------------------------------------------------------------- compare ----------------------------
def main():
    z = matlab_randn(N_DRAWS)                      # randn(4071, 1) after rng(0)
    rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
    out, tally, worst = [], {}, 0.0
    for r in rows:
        panel, day, dot = r["panel"], int(r["day"]), int(r["dot"])
        a, b = RECIPE[day]
        pos = FIRST_DRAW[panel] + dot - 1
        pub, gen = float(r["y_value"]), float(a + b * z[pos])
        d = pub - gen
        ok = abs(d) <= TOL
        t = tally.setdefault(panel, [0, 0])
        t[0] += ok
        t[1] += 1
        worst = max(worst, abs(d))
        out.append({"panel": panel, "day": day, "dot": dot, "stream_position": pos, "published": r["y_value"],
                    "generated": repr(gen), "diff": "0" if d == 0 else f"{d:.2e}"})
    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    for panel in "cd":
        k, n = tally[panel]
        print(f"Figure 10{panel}: {k} of {n} dot heights within {TOL} of A + B * z")
    ok = sum(k for k, n in tally.values())
    n = sum(n for k, n in tally.values())
    print(f"largest |published - generated| = {worst:.2e} axis units")
    print(f"\n{ok} of {n} plotted coefficient-sparsity values (Figure 10c and 10d) within {TOL} of "
          f"A + B * z from MATLAB rng(0); randn")
    sys.exit(0 if ok == n else 1)


if __name__ == "__main__":
    main()
