#!/usr/bin/env python3
"""Supplementary Figure S1D: isoform composition of the DMD-positive cells of each class.

Panel A shows by eye that astrocyte coverage sits at the DP71 end of the locus while other classes
carry mostly 5' signal. This makes that quantitative: of the cells of each class that carry any
long read in the locus, what fraction falls into each diagnostic category.

The categories are mutually exclusive, so the bars sum to 100%, but they are NOT comparable to one
another in size. DP140 and DP71 are called from first-exon windows of 109 and 170 bp, whereas the
DP427 call is a region proxy over the 1.04 Mb lying 5' of the DP140 first exon, roughly 9,500 times
the target. A cell is far likelier to land in the DP427 category for that reason alone. What the
panel supports is the comparison of one category across cell classes, where the windows are
identical; it does not support ranking the isoforms against each other within a class.
"""
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
import csv, os, sys, collections
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.expanduser("~/bin"))
import figprov

ROOT = (os.environ["DMD_ROOT"])
BC = f"{ROOT}/Analysis/2026-04-27_results_inventory/human_FCtx_longread"
META = f"{ROOT}/Analysis/2026-06-12_server_analysis/fctx_results/09_FCtx1_meta_full.csv"
OUT = f"{ROOT}/Manuscript/Figures/figures_for_final/SupFig01/sfig1d_isoform_composition"

ct = {x[""].replace("-FCtx1", ""): x["celltype"] for x in csv.DictReader(open(META))}
S = {k: {l.split()[0] for l in open(f"{BC}/barcodes_{v}_FCtx1.txt") if l.strip()}
     for k, v in [("DP427", "Dp427"), ("DP140", "Dp140"), ("DP71", "Dp70"), ("DMD", "DMD")]}
coarse = lambda c: ("Excitatory neuron" if c.startswith("Ex_")
                    else "Inhibitory neuron" if c.startswith("In_") else c)

def category(b):
    """Cells carrying more than one call are assigned to the rarest, so DP427 is the residual."""
    if b in S["DP71"]:  return "Dp71 first exon"
    if b in S["DP140"]: return "Dp140 first exon"
    return "other (Dp427 5′ region)"

# Denominator is cells with an isoform assignment. Cells whose only reads fall in the shared
# downstream exons carry no isoform information and are excluded rather than shown as a category.
per = collections.defaultdict(collections.Counter)
assigned = S["DP427"] | S["DP140"] | S["DP71"]
for b, c in ct.items():
    if b in assigned:
        per[coarse(c)][category(b)] += 1

CATS = ["Dp71 first exon", "Dp140 first exon", "other (Dp427 5′ region)"]
COLS = ["#CC79A7", "#c0392b", "#2e86c1"]   # isoform colours of S1D, S2B, S3D (r4 PD-r4-406)
groups = [g for g, c in sorted(per.items(), key=lambda kv: -sum(kv[1].values()))
          if sum(c.values()) >= 50]

import argparse
ap = argparse.ArgumentParser(); ap.add_argument("--figsize", nargs=2, type=float, default=cell(1, 1)); ap.add_argument("--out", default=OUT); A_ = ap.parse_args()
FS = tuple(A_.figsize); OUT = A_.out
figprov.apply_arial()
fig, ax = plt.subplots(figsize=FS, constrained_layout=True)   # Figure S1C (composition), 1x1 cell
y = np.arange(len(groups))
left = np.zeros(len(groups))
tot = np.array([sum(per[g].values()) for g in groups], float)
_vals = {i: [] for i in range(len(groups))}
for cat, col in zip(CATS, COLS):
    v = np.array([100 * per[g][cat] / sum(per[g].values()) for g in groups])
    ax.barh(y, v, left=left, color=col, edgecolor="white", linewidth=0.6, height=0.68, label=cat)
    for yi, b_ in enumerate(v):
        _vals[yi].append(b_)
    left += v
# The panel is one grid unit wide, which is not enough for a number inside a segment of a
# few per cent, nor for three separate columns of numbers, nor for leader lines: the rows
# are 0.68 apart and a led-out label lands on its neighbour. One string per row, in the
# order of the legend, is what fits. The legend states the order.
for yi, vals in _vals.items():
    ax.text(104, yi, " / ".join(f"{b_:.0f}" for b_ in vals), ha="left", va="center",
            fontsize=6, color="#3c4450")
ax.set_yticks(y)
ax.set_yticklabels([f"{g} (n={int(t):,})" for g, t in zip(groups, tot)], fontsize=6)
ax.invert_yaxis()
ax.set_xlim(0, 136); ax.set_xticks([0, 50, 100]); ax.set_xlabel("nuclei with an isoform assignment (%)", fontsize=6.5); ax.tick_params(axis="x", labelsize=6)   # R22 (R-L2-45); R24 (R-L2-35, 2026-12-10): the R22 comment had swallowed the tick_params call, so the x ticks fell back to 10 pt
for sp in ("top", "right", "left"):
    ax.spines[sp].set_visible(False)
ax.tick_params(axis="y", length=0)
fig.legend(fontsize=6, frameon=False, loc="outside lower center", ncol=2, handlelength=1.0, columnspacing=0.8)   # below the x label (2026-09-25: anchored under the axis, it sat on the label)
ax.set_title("Isoform assignment of the\nisoform-positive nuclei of each class", fontsize=7)

figprov.save_figure(
    fig, OUT,
    inputs=[META] + [f"{BC}/barcodes_{v}_FCtx1.txt" for v in ("Dp427", "Dp140", "Dp70", "DMD")],
    script=__file__, savefig_kwargs={"bbox_inches": None},
    note=f"figsize={FS}. S1 composition panel (panel C after the 2026-09-04 re-layout). Composition of the DMD-positive cells of each class across the diagnostic "
         "categories, quantifying what panel A shows: astrocytes carry DP71-end signal, the other "
         "classes 5' signal. Denominator is cells with an isoform assignment; a cell positive "
         "for more than one is assigned to the rarest call it carries.")
for g in groups:
    n = sum(per[g].values())
    print(f"  {g:<20}n={n:>5}  " + "  ".join(f"{c.split()[0]} {100*per[g][c]/n:.1f}%" for c in CATS))
