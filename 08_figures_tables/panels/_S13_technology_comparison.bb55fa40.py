#!/usr/bin/env python3
"""Figure S13 A and B: how much of the DMD locus each long-read library reads, and how far each
dataset reproduces the published PacBio calls.

The layer-by-layer comparison that used to be panel A of this figure is now Figure 1B, so it is not
drawn twice; this file keeps only the two panels that describe the libraries themselves.

Source: Analysis/2026-09-03_full_reaudit/N_fctx_ont/technology_comparison.json, written by
analysis_technology_comparison.py. PacBio was re-mapped and re-called by the pipeline built for the ONT
libraries, so the four series differ only in donor and platform.
"""
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
import os, sys, json, argparse
import numpy as np
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT = (os.environ["DMD_ROOT"])
SRC = f"{ROOT}/Analysis/2026-09-03_full_reaudit/N_fctx_ont/technology_comparison.json"
OUT = f"{ROOT}/Manuscript/Figures/figures_for_final/SupFig13/sfig13_technology_comparison"
ap = argparse.ArgumentParser(); ap.add_argument("--figsize", nargs=2, type=float, default=cell(3, 1)); ap.add_argument("--out", default=OUT)
ap.add_argument("--panel", choices=["A","B","both"], default="both")
A_ = ap.parse_args()
FS = tuple(A_.figsize)
rows = json.load(open(SRC))
key = lambda r: (r["sample"], r["tech"])
COL = {("FCtx1", "PacBio"): "#e8a39a", ("FCtx1", "ONT"): "#c0392b",   # the four colours of Figure 1C (r4 PD-r4-403)
       ("FCtx2", "PacBio"): "#a9c0e0", ("FCtx2", "ONT"): "#3b6db5"}
LAB = {k: f"{k[0]} {'Nanopore' if k[1] == 'ONT' else k[1]}" for k in COL}
figprov.apply_arial()
from _pfmt import arial_mathtext; arial_mathtext()   # R24 (R-L2-42, 2026-12-10): mathtext mapped to Arial, for italic gene symbols
if A_.panel == "both":
    fig, axes = plt.subplots(1, 2, figsize=FS, constrained_layout=True)
else:
    fig, _ax = plt.subplots(figsize=FS, constrained_layout=True)
    axes = {"A": [_ax, _ax], "B": [_ax, _ax]}[A_.panel]
DRAW = {"A": {0}, "B": {1}, "both": {0, 1}}[A_.panel]
lab = [LAB[key(r)].replace(" ", "\n") for r in rows]

# ---- A: how much of the DMD locus each library actually reads ----
if 0 in DRAW:
  ax = axes[0]
  val = [r["dmd_locus"] / (8055 if r["sample"] == "FCtx1" else 7075) for r in rows]
  ax.bar(np.arange(4), val, color=[COL[key(r)] for r in rows], edgecolor="black", lw=0.3)
  for i, (v, r) in enumerate(zip(val, rows)):
    ax.text(i, v * 1.05, f"{v:.1f}", ha="center", fontsize=6)
  ax.set_xticks(np.arange(4)); ax.set_xticklabels(lab, fontsize=6); ax.tick_params(labelsize=6)
  ax.set_ylabel(r"$\mathit{DMD}$-locus reads per nucleus", fontsize=6.5)   # R24 (R-L2-42, 2026-12-10): gene symbol in italics (Arial-mapped mathtext)
  ax.set_title("Library depth over the locus", fontsize=7, loc="left")
  for sp in ("top", "right"): ax.spines[sp].set_visible(False)

# ---- B: agreement with the published PacBio DP140 set ----
if 1 in DRAW:
  ax = axes[1]
  ax.bar(np.arange(4), [100 * r["overlap_published"] / r["published"] for r in rows],
       color=[COL[key(r)] for r in rows], edgecolor="black", lw=0.3)
  for i, r in enumerate(rows):
    ax.text(i, 100 * r["overlap_published"] / r["published"] + 2, f"{r['overlap_published']}/{r['published']}", ha="center", fontsize=6)
  ax.set_xticks(np.arange(4)); ax.set_xticklabels(lab, fontsize=6); ax.tick_params(labelsize=6)
  ax.set_ylim(0, 112); ax.set_ylabel("published Dp140+ nuclei recovered (%)", fontsize=6.5)
  ax.set_title("Recovery of published calls", fontsize=7, loc="left")
  for sp in ("top", "right"): ax.spines[sp].set_visible(False)
figprov.save_figure(fig, A_.out, inputs=[SRC], script=__file__, savefig_kwargs={"bbox_inches": None, "dpi": 600},
                    note=f"Figure S4 donor x technology comparison of DP140 calling; panel={A_.panel}; figsize={FS}")
for r in rows:
    print(f"  {r['sample']} {r['tech']:<7} DP140+ {r['dp140']:>4}  L2/3 {r['L23']:.1f}%  L4 {r['L4']:.1f}%  L5/6 {r['L56']:.1f}%  trend p={r['trend_p']:.1e}")
