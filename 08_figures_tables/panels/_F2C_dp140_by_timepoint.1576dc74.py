#!/usr/bin/env python3
"""Figure 2C: DP140 detection rate by organoid stage, with Wilson intervals.

Replaces an R-generated panel with two defects. It drew D89 as "0.000% (n=0)", but only three of
the six Yang organoids were Iso-Seq profiled (28126_D84, 19101_D137, 21792_D145); with no long-read
data at D89 no isoform call is possible, so the value is missing rather than zero. And it carried
no error bars at all, while the legend has been claiming 95% Wilson confidence intervals.

Each stage is a single organoid from a different iPSC line, so stage and line are fully confounded
and the intervals describe sampling of cells within one organoid, not variation between organoids.
The panel says so rather than leaving the reader to infer it.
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

# stage, iPSC line, DP140+ cells, total cells  (Yang et al. 2023, PRJNA947248)
DATA = [("D84", "28126", 17, 9018), ("D137", "19101", 36, 4383), ("D145", "21792", 33, 6588)]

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
ax.set_xlabel("Days after\ninduction", fontsize=6.5)   # two lines: one line ran past the 2-unit cell (r4, 2026-09-25)
ax.set_ylabel("Dp140+ cells (%)", fontsize=6.5)
ax.set_ylim(0, 1.6)
ax.set_yticks([0, 0.4, 0.8, 1.2, 1.6])
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
ax.set_title("Dp140 by stage" if NARROW else "Dp140 detection by organoid stage\n(one organoid per stage, one line each)", fontsize=6.5, pad=4)

figprov.save_figure(
    fig, _A.out or OUT, savefig_kwargs={"bbox_inches": None}, inputs=[], script=__file__,
    note="Figure 2C rebuilt. Counts from the three Iso-Seq-profiled Yang organoids. Adds the 95% "
         "Wilson intervals the legend already claimed, and drops the D89 bar, which the retired "
         "panel drew as a measured 0.000% for a stage with no long-read data.")
for (s, l, k, n), p, a, b in zip(DATA, pct, lo, hi):
    print(f"  {s} (line {l}): {k}/{n} = {p:.3f}%  95% Wilson [{a:.3f}, {b:.3f}]")
