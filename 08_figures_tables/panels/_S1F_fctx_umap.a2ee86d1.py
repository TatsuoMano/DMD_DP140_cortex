#!/usr/bin/env python3
"""Figure S1 panel: the FCtx1 and FCtx2 nuclei by cell type.

The Results named the annotated cell types in prose; this panel shows the
annotation itself. Both donors are shown on the shared embedding they were
clustered on, coloured by the DATA_CONTRACT C1 assignment that every isoform call
in this paper is keyed to.

CLI: --figsize W H --out stem (figure-composite contract).
"""
import argparse, os, sys
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import matplotlib.patheffects as pe
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _cell import cell

ROOT = (os.environ["DMD_ROOT"])
SRC = f"{ROOT}/Analysis/2026-09-03_full_reaudit/L_panel_data/data/fctx_umap_htr2c.csv"
OUT = f"{ROOT}/Manuscript/Figures/figures_for_final/SupFig01/sfig1f_fctx_umap"

ap = argparse.ArgumentParser()
ap.add_argument("--figsize", nargs=2, type=float); ap.add_argument("--out", default=OUT)
ap.add_argument("--mode", choices=["identity", "dp140"], default="identity",
                help="dp140 draws the same two panels with the DP140+ nuclei in red")
A_ = ap.parse_args()
FS = tuple(A_.figsize) if A_.figsize else cell(3, 1)

df = pd.read_csv(SRC)
# the "sample" column is the Seurat project name for every row; the donor is the
# suffix of the barcode, which is how the two objects were merged
df["donor"] = df["cell"].str.rsplit("-", n=1).str[-1]
N_ONT = os.path.expanduser("~/Dropbox/Research/DMD-research/Analysis/2026-09-03_full_reaudit/N_fctx_ont")
_SRC = {"FCtx1": "data/FCtx1_combined/FCtx1_ONT_cells.tsv",
        "FCtx2": "data/FCtx2_combined/FCtx2_ONT_cells.tsv"}
import csv as _csv
DP = {k: {x["cb"] for x in _csv.DictReader(open(f"{N_ONT}/{v}"), delimiter="\t")
          if x["DP140_pos"] == "1" and int(x["exact_barcode_reads"]) > 0} for k, v in _SRC.items()}
df["dp140"] = [b.rsplit("-", 1)[0] in DP.get(d, set()) for b, d in zip(df["cell"], df["donor"])]
types = sorted(df["celltype"].unique(), key=str.lower)
# each type in a shade of its Figure 1A class colour; the numerals are the primary identifier (r4 PD-r4-400/401)
col = {"Astrocyte": "#16a085", "Endothelial": "#5d8aa8", "Ex_Neuron_L23": "#7fa7d1", "Ex_Neuron_L4": "#3f73a8", "Ex_Neuron_L56": "#1f4e79", "Fibroblast": "#b0c4d4", "In_Neuron_ID2": "#e0c6ea", "In_Neuron_LAMP5": "#c39bd3", "In_Neuron_PVALB": "#8e44ad", "In_Neuron_SST": "#5b2c6f", "In_Neuron_VIP": "#a569bd", "Microglia": "#7f8c8d", "Mural": "#7d9fb8", "Oligodendrocytes": "#e08a1e", "OPC": "#f3b95f", "Pericyte": "#9fb7c9"}
assert set(col) == set(types), sorted(set(types) ^ set(col))
figprov.apply_arial(); plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels
fig = plt.figure(figsize=FS)
# 0.80 of the height left no room for the titles, which are drawn above the
# axes: their tops sat 1.6 pt outside the page box and were clipped in the
# composite. 0.76 keeps the same axes width and buys that room back.
axs = [fig.add_axes([0.045, 0.14, 0.27, 0.76]), fig.add_axes([0.345, 0.14, 0.27, 0.76])]
for ax, s in zip(axs, ["FCtx1", "FCtx2"]):
    d = df[df["donor"] == s]
    o = d.sample(frac=1.0, random_state=0).index
    if A_.mode == "identity":
        ax.scatter(df.loc[o, "UMAP_1"], df.loc[o, "UMAP_2"], s=0.4, linewidths=0,
                   c=[col[t] for t in df.loc[o, "celltype"]], rasterized=True)
        for i, t in enumerate(types, start=1):
            sub = d[d["celltype"] == t]
            if len(sub) < 20: continue
            ax.text(sub["UMAP_1"].median(), sub["UMAP_2"].median(), str(i), fontsize=6,
                    fontweight="bold", ha="center", va="center",
                    path_effects=[pe.withStroke(linewidth=1.6, foreground="white")], zorder=5)
        ax.set_title(f"{s}  (n={len(d):,})", fontsize=6.5, loc="left")
    else:
        neg, posm = d[~d["dp140"]], d[d["dp140"]]
        ax.scatter(neg["UMAP_1"], neg["UMAP_2"], s=0.4, linewidths=0, color="#d9dde1",
                   rasterized=True)
        # Same marker size as the background. An enlarged positive marker covers the
        # neighbours it sits between: the lower Ex_Neuron_L56 streak of FCtx1 is 19 of 78
        # nuclei, and at 2.25x the area it read as if the whole streak were positive.
        ax.scatter(posm["UMAP_1"], posm["UMAP_2"], s=0.4, linewidths=0, color="#c0392b",
                   zorder=3, rasterized=True)
        ax.set_title(f"{s}  Dp140+ {len(posm):,} / {len(d):,}", fontsize=6.5, loc="left")
    ax.set_xlabel("UMAP 1", fontsize=6); ax.tick_params(labelsize=6, length=2, pad=1)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
axs[0].set_ylabel("UMAP 2", fontsize=6)
if A_.mode == "identity":
    h = [Line2D([], [], marker="o", linestyle="none", markersize=2.6, markerfacecolor=col[t],
                markeredgewidth=0, label=f"{i}  {t}") for i, t in enumerate(types, start=1)]
else:
    h = [Line2D([], [], marker="o", linestyle="none", markersize=2.6, markerfacecolor=c,
                markeredgewidth=0, label=l)
         for c, l in [("#c0392b", "Dp140 first-exon call"), ("#d9dde1", "no call")]]
    for i, t in enumerate(types, start=1):
        sub = df[df["celltype"] == t]
        if len(sub) >= 20:
            print(f"    {t:22}{int(sub['dp140'].sum()):5}/{len(sub):<6}"
                  f"{100*sub['dp140'].mean():6.1f}%")
fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.645, 0.98), frameon=False,
           fontsize=6, handletextpad=0.35, labelspacing=0.33, borderpad=0, handlelength=0.8, ncol=1)
figprov.save_figure(fig, A_.out, inputs=[SRC], script=__file__,
                    note=f"Figure S1: FCtx1 and FCtx2 nuclei by cell type, DATA_CONTRACT C1 assignment; figsize={FS}",
                    savefig_kwargs={"bbox_inches": None, "dpi": 600})
print("wrote", A_.out, len(types), "cell types")
