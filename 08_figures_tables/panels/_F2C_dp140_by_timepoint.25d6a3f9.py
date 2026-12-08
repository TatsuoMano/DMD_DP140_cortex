#!/usr/bin/env python3
"""Figure 2B: Dp140 detection rate by organoid stage, with 95% Wilson intervals.

Counts are read from the D84-excluded reanalysis (2026-12-08; 28126_D84 excluded as non-telencephalic):
Analysis/2026-12-07_organoid_D84_regional/F2_noD84/F2_DP140_by_timepoint.csv, one row per stage
(days, n, n_isoform, n_DP140, pct_DP140). 28126_D84 is not in the object: it carries no FOXG1+ cell
and projects to hindbrain and cerebellum on the Braun 2023 atlas (a summary document of the reanalysis, not included).

Only stages with long-read data are drawn (n_isoform > 0), which leaves D137 (19101_D137) and D145
(21792_D145). D89 (21792_D89) has no Iso-Seq run, so no isoform call is possible there; the value is
missing rather than zero and the stage is not plotted. The denominator is n_isoform, the cells that
could be called.

Each plotted stage is a single organoid from a different iPSC line (NA19101 at D137, NA21792 at
D145), so the intervals describe sampling of cells within one organoid, not variation between
organoids.
"""
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
import os, sys
from math import sqrt
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.expanduser("~/bin"))
import figprov
import argparse
_ap = argparse.ArgumentParser(); _ap.add_argument("--figsize", nargs=2, type=float); _ap.add_argument("--out"); _A = _ap.parse_args()
FS = tuple(_A.figsize) if _A.figsize else cell(1, 1); NARROW = FS[0] < 1.6   # 2-unit cell of the NC 12-column grid

OUT = ((os.environ["DMD_ROOT"] + "/Manuscript/Figures/figures_for_final/") +
       "Fig02/fig2c_dp140_by_timepoint")

import csv
SRC = ((os.environ["DMD_ROOT"] + "/Analysis/2026-12-07_organoid_D84_regional/") +
       "F2_noD84/F2_DP140_by_timepoint.csv")
# iPSC line of each Yang et al. 2023 run (PRJNA947248; sample names 21792_D89, 19101_D137,
# 21792_D145). Used only for the wide-cell tick labels; the counts all come from SRC.
LINE = {89: "21792", 137: "19101", 145: "21792"}
# stage, iPSC line, DP140+ cells, cells with long-read data; stages without long-read data dropped
DATA = [(f"D{int(r['days'])}", LINE[int(r["days"])], int(r["n_DP140"]), int(r["n_isoform"]))
        for r in csv.DictReader(open(SRC)) if int(r["n_isoform"]) > 0]
DATA.sort(key=lambda d: int(d[0][1:]))
assert [d[0] for d in DATA] == ["D137", "D145"], DATA

def wilson(k, n, z=1.959963985):
    """Wilson score interval for a binomial proportion, as a percentage."""
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return 100 * (c - h), 100 * (c + h)

pct = [100 * k / n for _, _, k, n in DATA]
lo, hi = zip(*[wilson(k, n) for _, _, k, n in DATA])
err = np.array([np.array(pct) - np.array(lo), np.array(hi) - np.array(pct)])

figprov.apply_arial()
fig, ax = plt.subplots(figsize=FS, constrained_layout=True)
x = np.arange(len(DATA))
ax.bar(x, pct, width=0.6, color="#3b6db5", edgecolor="black", linewidth=0.5)
ax.errorbar(x, pct, yerr=err, fmt="none", ecolor="black", capsize=4, lw=1.0)
for xi, (stage, line, k, n), p, h in zip(x, DATA, pct, hi):
    ax.text(xi, h + 0.035, f"{p:.2f}" if NARROW else f"{p:.2f}%\n{k}/{n:,}", ha="center", va="bottom", fontsize=6)
ax.set_xticks(x)
ax.set_xticklabels([s if NARROW else f"{s}\n(line {l})" for s, l, _, _ in DATA], fontsize=6); ax.tick_params(axis="y", labelsize=6)
ax.set_xlabel("Days after\ninduction", fontsize=6.5)   # two lines: one line ran past the 2-unit cell (2026-09-25)
ax.set_ylabel("Dp140+ cells (%)", fontsize=6.5)
ax.set_ylim(0, 1.6)
ax.set_yticks([0, 0.4, 0.8, 1.2, 1.6])
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
ax.set_title("Dp140 by stage" if NARROW else "Dp140 detection by organoid stage\n(one organoid per stage, one line each)", fontsize=6.5, pad=4)

figprov.save_figure(
    fig, _A.out or OUT, savefig_kwargs={"bbox_inches": None}, inputs=[SRC], script=__file__,
    note="Figure 2B. Counts read from F2_noD84/F2_DP140_by_timepoint.csv (28126_D84 excluded as "
         "non-telencephalic); the two Iso-Seq-profiled stages D137 and D145 with 95% Wilson "
         "intervals. D89 has no long-read data and is not drawn.")
for (s, l, k, n), p, a, b in zip(DATA, pct, lo, hi):
    print(f"  {s} (line {l}): {k}/{n} = {p:.3f}%  95% Wilson [{a:.3f}, {b:.3f}]")
