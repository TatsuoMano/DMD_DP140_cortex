#!/usr/bin/env python3
"""Figure 1C: DP140+ detection rate by cortical cell type in FCtx1.

Replaces the panel previously produced by _generate_new_panels_DEPRECATED_87.py, which drew on
the 87-gene-era outputs and on the metadata table's isoform flags. Isoform membership here comes
from the per-isoform barcode lists (Manuscript/Doc/DATA_CONTRACT.md, C1), so the DP140+ total is
191 and the Ex_Neuron_L4 rate is 9.70% rather than 9.91%.
"""
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
import csv, os, sys, argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.expanduser("~/bin"))
import figprov

ROOT = (os.environ["DMD_ROOT"])
SRC = f"{ROOT}/Analysis/2026-06-12_server_analysis/fctx_results/01_FCtx1_HTR2C_DP140_celltype_frozen.csv"
OUT = f"{ROOT}/Manuscript/Figures/figures_for_final/Fig01/fig1c_celltype_dp140_pct"

rows = list(csv.DictReader(open(SRC)))
rows = [r for r in rows if int(r["n_total"]) >= 25]      # drop bands too small to rate reliably
rows.sort(key=lambda r: -float(r["pct_DP140"]))

NICE = {"Ex_Neuron_L23": "Ex L2/3", "Ex_Neuron_L4": "Ex L4", "Ex_Neuron_L56": "Ex L5/6",
        "In_Neuron_PVALB": "In PVALB", "In_Neuron_SST": "In SST", "In_Neuron_VIP": "In VIP",
        "In_Neuron_LAMP5": "In LAMP5", "In_Neuron_ID2": "In ID2", "Astrocyte": "Astrocyte",
        "Oligodendrocytes": "Oligodendrocyte", "OPC": "OPC", "Microglia": "Microglia",
        "Endothelial": "Endothelial"}
labels = [r["celltype"] for r in rows]   # r4 PD-r4-402: the annotation names used in the text and legend (Ex_Neuron_L56, not "Ex L5/6")
vals = [float(r["pct_DP140"]) for r in rows]
ns = [(int(r["n_DP140"]), int(r["n_total"])) for r in rows]
# excitatory neurons carry the layer argument, so colour them apart
cols = ["#c0392b" if r["celltype"].startswith("Ex_") else "#95a5a6" for r in rows]

ap = argparse.ArgumentParser(); ap.add_argument("--figsize", nargs=2, type=float, default=cell(2, 1)); ap.add_argument("--out", default=OUT); A_ = ap.parse_args()
FS = tuple(A_.figsize); OUT = A_.out
figprov.apply_arial()
fig, ax = plt.subplots(figsize=FS, constrained_layout=True)  # 2x1 cell by default (Figure 1 stacked layout)
y = np.arange(len(rows))
ax.barh(y, vals, color=cols, edgecolor="black", linewidth=0.3, height=0.72)
ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=6); ax.tick_params(labelsize=6)
ax.invert_yaxis()
ax.set_xlabel("Dp140+ nuclei (%)", fontsize=6.5)   # R22 (R-L2-45): the unit is nuclei
ax.set_xlim(0, max(vals) * (1.30 if FS[0] < 3 else 1.22))
for yi, (v, (k, n)) in enumerate(zip(vals, ns)):
    ax.text(v + max(vals) * 0.02, yi, f"{v:.1f}% ({int(k):,}/{int(n):,})", va="center", fontsize=6)
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
ax.set_title("Dp140+ rate by cell type (FCtx1)", fontsize=7)

figprov.save_figure(
    fig, OUT, savefig_kwargs={"bbox_inches": None}, inputs=[SRC], script=__file__,
    note="Figure 1C. DP140 membership from the per-isoform barcode lists per DATA_CONTRACT C1 "
         "(191 cells); cell types with fewer than 25 cells are omitted because a rate over so few "
         "cells is not interpretable.")
for r in rows[:5]:
    print(f"  {r['celltype']:<18}{r['n_DP140']:>4}/{r['n_total']:<6} = {r['pct_DP140']}%")
