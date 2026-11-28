# Reproducing data in "A framework to identify structured behavioral patterns within rodent spatial trajectories" with a random number generator

**Summary**

- The heights of the 480 dots of Figure 10c and 10d (y axis "Coefficient Sparsity": 8 days x 30 dots in each of two scatter plots, page 12 of the article PDF) equal `A + B * z`, where `z` are standard normals from MATLAB's default stream (`rng(0); randn`). `python replay.py` reproduces all 480.
- Panel d uses draws 3741-3770 and panel c uses draws 4041-4070. Within a panel, all eight day columns are the *same* 30 draws, each scaled and shifted by its own day constants (`A`, `B`).
- The caption describes them as "(c) Scatter Plot of coefficient sparsity versus time to complete the trial"; the article does not say they were simulated, and has no data availability statement.
- The match is at the resolution of a vector figure (0.001 pt), not at printed digits: the largest difference is 3.4e-06 in axis units, and no other start position of the stream puts more than 2 of 30 dots of any column within the tolerance.

## Paper

Donnarumma F, Prevete R, Maisto D, Fuscone S, Irvine EM, van der Meer MAA, Kemere C, Pezzulo G. "A framework to identify structured behavioral patterns within rodent spatial trajectories". *Scientific Reports* 2021; 11: 468.
DOI: [10.1038/s41598-020-79744-7](https://doi.org/10.1038/s41598-020-79744-7) · Europe PMC: [PMC7801653](https://europepmc.org/article/PMC/PMC7801653)

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

The paper learns dictionaries of "motor primitives" from the trajectories of rat R01 and tests them across eight days. Figure 10 relates the coefficient sparsity of the reconstructions to task demands. Caption: "Figure 10. Measures of task demands and complexity of the rodent task. (a) Average time in seconds and standard deviation required to complete a trial and secure a reward. (b) Spatial complexity of the maze: number of bins per trial occupied during the task. (c) Scatter Plot of coefficient sparsity versus time to complete the trial. (d) Scatter Plot of coefficient sparsity versus spatial complexity."

- Results, "Reconstruction across consecutive days using the best 30 dictionaries": "Figure 9 shows the reconstruction results for the best 30 SRSSD dictionaries." Figure 9b draws one bar and one error bar of coefficient sparsity per day.
- Results, same section: "The same results emerge if we plot coefficient sparsity versus time to complete the trial (Fig. 10c) and coefficient sparsity versus complexity (Fig. 10d). Note that days are color-coded and days 4 and 8 (orange and grey, respectively) have the highest values in both measures."
- Each panel has 30 dots per day, one colour per day (legend "Day 1" to "Day 8"). The article does not say what one dot is; 30 matches the "best 30 dictionaries".
- The article has no data availability statement and does not mention MATLAB, Python or R (searched in the XML). Its sentences on simulation and randomness concern other things (Fig. 1b primitives, Fig. 11 simulated trajectories, random patch selection, random dictionaries), not Figure 10.

## Finding

```matlab
rng(0);                                   % MATLAB default Mersenne Twister, same as rng('default')
z = randn(4071, 1);                       % one stream of standard normals
A = [0.276923 0.284251 0.289626 0.382739 0.284466 0.283360 0.271742 0.330120];   % day 1 to 8
B = [0.009454 0.009365 0.009448 0.008772 0.009451 0.009379 0.009371 0.009479];
zd = z(3742:3771);                        % draws 3741-3770 counting from 0: panel d
zc = z(4042:4071);                        % draws 4041-4070 counting from 0: panel c
sparsity_d = A(:) + B(:) * zd(:)';        % 8 days x 30 dots, Figure 10d y axis
sparsity_c = A(:) + B(:) * zc(:)';        % 8 days x 30 dots, Figure 10c y axis
disp(size(sparsity_c))
```

- **Dots.** Each dot is the centre of a filled circle read from the PDF's vector graphics (`extract_figure_points.py`) and converted to axis units with the panel's grid lines. Dot `j` of a day (in the PDF's drawing order) is draw `first + j - 1`.
- **Constants.** `A` is the day offset and `B` its scale, fitted by least squares over both panels of a day; they are not round numbers (`checks.py`, item 4). `A` is highest on days 4 and 8, as the text says of the sparsity.
- **Same draws every day.** All eight days of a panel correlate at 1.0000000 and rank the 30 dots identically. Panel c and panel d use different windows, so dot `j` of a day differs between them (correlation -0.049 between the two windows).
- **x positions** are not generated: they equal the bar heights of Figures 10a and 10b (item 6).
- The paper does not say these values were simulated or randomly generated.


`python replay.py` (NumPy only; MATLAB's `randn` rebuilt from its algorithm) and `octave --no-gui --quiet replay.m` (MATLAB's own `randn` in MATLAB) both end with:

```
480 of 480 plotted coefficient-sparsity values (Figure 10c and 10d) within 1e-05 of A + B * z from MATLAB rng(0); randn
```

## Published vs generated values

First and last dot of days 1, 4 and 8 in each panel (`compare.csv` has all 480). `published` is read off the y axis, `generated` is `A + B * z`.

<table>
<tr><th rowspan="2">Figure 10 panel</th><th rowspan="2">day</th><th rowspan="2">dot</th><th rowspan="2">stream position</th><th colspan="3">Coefficient Sparsity</th></tr>
<tr><th>published</th><th>generated</th><th>diff</th></tr>
<tr><td>c</td><td>1</td><td>1</td><td>4041</td><td>0.281290</td><td>0.281289</td><td>9.26e-07</td></tr>
<tr><td>c</td><td>1</td><td>30</td><td>4070</td><td>0.281052</td><td>0.281051</td><td>6.78e-07</td></tr>
<tr><td>c</td><td>4</td><td>1</td><td>4041</td><td>0.386789</td><td>0.386790</td><td>-1.11e-06</td></tr>
<tr><td>c</td><td>4</td><td>30</td><td>4070</td><td>0.386568</td><td>0.386570</td><td>-1.51e-06</td></tr>
<tr><td>c</td><td>8</td><td>1</td><td>4041</td><td>0.334497</td><td>0.334498</td><td>-6.19e-07</td></tr>
<tr><td>c</td><td>8</td><td>30</td><td>4070</td><td>0.334259</td><td>0.334259</td><td>-2.39e-07</td></tr>
<tr><td>d</td><td>1</td><td>1</td><td>3741</td><td>0.298524</td><td>0.298524</td><td>-2.90e-08</td></tr>
<tr><td>d</td><td>1</td><td>30</td><td>3770</td><td>0.281793</td><td>0.281793</td><td>-4.62e-07</td></tr>
<tr><td>d</td><td>4</td><td>1</td><td>3741</td><td>0.402783</td><td>0.402782</td><td>1.24e-06</td></tr>
<tr><td>d</td><td>4</td><td>30</td><td>3770</td><td>0.387260</td><td>0.387258</td><td>1.89e-06</td></tr>
<tr><td>d</td><td>8</td><td>1</td><td>3741</td><td>0.351779</td><td>0.351778</td><td>8.50e-07</td></tr>
<tr><td>d</td><td>8</td><td>30</td><td>3770</td><td>0.335003</td><td>0.335003</td><td>-3.42e-07</td></tr>
</table>

## Figure overlays

Red ring: a published dot the generator reproduces. Black `+`: the generated value, at the dot's own x position. Grey ring: an extracted dot that is not reproduced (none here). (`python make_overlays.py`)

![Figure 10: 480 of 480 dots reproduced](overlays/figure_10_overlay.png)
Figure 10 of Donnarumma et al. 2021 (CC BY 4.0), with markers added.

## Supporting observations

Output of `python checks.py`.

1. **Reading the PDF.** 480 dots in 16 columns of 30; calibration residuals are 0.00000 (panel c y), 0.00001 (panel d y), 0.00040 s (c x) and 0.0037 bins (d x). Every dot of a column has the same x.
2. **Window search.** For every column, the best of all 16,000 draws of the seed-0 stream is the window at 4041 (panel c) or 3741 (panel d), r = 1.0000000. The best non-overlapping window has |r| = 0.70 at most.
3. **Rank-1 structure.** The 8 days of a panel are one 30-draw window scaled and shifted (item 3 of the output). The sparsity of one dot is therefore perfectly correlated across days.
4. **Constants.** Fitted `A` 0.2717 to 0.3827, `B` 0.00877 to 0.00948; the largest residual of any dot is 3.1e-06.
5. **Control.** With the same constants at every other start position, at most 2 of 30 dots of a column fall within the tolerance, against 30 of 30 at the true start.
6. **x positions.** The dot x values of panels c and d equal the Figure 10a bar heights (largest difference 0.001 s) and the Figure 10b bar heights (0.004 bins): the x axis comes from the day means shown in panels a and b.
7. **Figure 9b.** The day means of the dots (`A`) are 0.016 to 0.022 above the bar heights of Figure 9b, and the spread `B` of the dots is 0.22-0.24 of the half-length of the error bars of Figure 9b (0.037-0.042). The article does not describe what the Figure 9b error bars are, so this is not explained.
8. **Stream use.** Draws 0-3740 and 3771-4040 (270 = 9 x 30) are not used by any dot of this figure.
9. **Other figures.** Of 1,374 series of 12-500 values (dot columns, polyline x and y) on the pages that could be scanned, only the 16 columns above have |r| > 0.999 with a window of the seed-0 `randn` stream; the best of the rest is 0.962 (12-point series match some window by chance). The stream tested is `randn`, not `rand`.

## Not explained

- **Origin of `A` and `B`.** They are day-level means and scales (about 0.27-0.38 and 0.009) fitted from the dots; they are not round numbers and equal no figure of the article. Item 7 shows they are close to, but different from, the Figure 9b means and error bars.
- **Draws 0-3740 and 3771-4040.** No scanned series of the PDF uses them (item 9).
- **Panel d before panel c.** Panel d's window comes first in the stream although panel c is drawn first in the figure.
- **Other figures.** Pages 4, 5, 6 and 13 (images made of many small drawings) were not scanned (item 9).

## Open checks

- Whether the dots of Figure 10 are the per-dictionary coefficient sparsity values behind Figure 9b: only the authors' data or code can answer this.
- How the values entered the figure: this repository cannot establish it, and the article does not say.

## Status

- Found with `rngdetect` version 0.1.0 (Europe PMC PDF screen, 2026-11-28).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.

This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents as data or results exactly from a standard random-number generator with a well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used that language), so you do not need to trust any detection tool: run them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every cell it reports as reproduced equals the published value, and any published cell that does not reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's output. It does not show how they got there. There can be innocent explanations, such as a placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed anonymisation. The sections above state what the paper says about the values and what is still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC7801653.1/PMC7801653.1.pdf [page 12], y 'p12-fam0' | `matlab:normal`, seed 0, value = `336.38929761706254 + -8.157878352248927 * draw` | — | 4041–4070 | 0 of 29 |
| F1B2 | https://pmc-oa-opendata.s3.amazonaws.com/PMC7801653.1/PMC7801653.1.pdf [page 12], y 'p12-fam0' | `matlab:normal`, seed 0, value = `332.8513874141108 + -6.831094805984835 * draw` | — | 3741–3770 | 0 of 30 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `Scientific-Reports-2021-PMC7801653-10.1038--s41598-020-79744-7-rodent-sparsity-dots.csv` | the 480 plotted dots read from the PDF (PDF and axis coordinates) |
| `axes.csv` | grid lines and tick labels used for the axis calibration |
| `extract_figure_points.py` | reads the dots and axes from `sources/10.1038--s41598-020-79744-7.pdf` (not committed) |
| `replay.py` | regenerates every dot with NumPy only, writes `compare.csv`, exits non-zero on a mismatch |
| `replay.m`, `zig_randn_from_state.m`, `mt19937_seed5489_state.txt` | the same recipe in MATLAB / GNU Octave (Octave rebuilds MATLAB's `randn` from the Mersenne Twister state) |
| `compare.csv` | published, generated and difference for each dot |
| `checks.py` | the supporting observations above |
| `readme_tables.py` | builds the table of this README from `compare.csv` |
| `make_overlays.py`, `overlays/figure_10_overlay.png` | the figure overlay |
| `rngdetect_replay_kit/` | the screen's own replay kit (its tolerance is the float32 step of the page coordinate; see Tolerance above) |
| `requirements.txt` | `numpy`, `pymupdf`, `matplotlib` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python extract_figure_points.py      # needs sources/10.1038--s41598-020-79744-7.pdf
python replay.py
python checks.py
octave --no-gui --quiet replay.m
python make_overlays.py
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Acknowledgements). "This research has received funding from the European Union’s Horizon 2020 Framework Programme for Research and Innovation under the Specific Grant Agreements No. 785907 and 945539 (Human Brain Project SGA2 and SGA3 to GP), the European Research Council under the Specific Grant Agreement No. 820213 (ThinkAhead to GP) and the Human Frontier Science Program (grant no. RGY0088/2014 to GP, MVDM and CK). The GEFORCE Titan GPU card used for this research was donated by the NVIDIA Corp. The funders had no role in study design, data collection and analysis, decision to publish, or preparation of the manuscript."
