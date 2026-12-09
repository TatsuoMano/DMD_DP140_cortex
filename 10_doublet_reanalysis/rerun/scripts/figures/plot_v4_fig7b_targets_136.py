#!/usr/bin/env python3
"""Figure 7B (trial v4): regulon targets of the 13 candidate TF regulons that fall in the 136
cell-wise genes, with each TF removed from its own target list (LC, G11b). The TFs with at least
one such target are drawn on the upper row, their targets on the lower row; targets that are
SFARI Score 1+2 genes (MGI strict, LB1 g9 table) are triangles; Zfp148 is highlighted.

Drawing procedure, colors and type sizes from
Manuscript/Figures/figures_for_final/_F6_panels_PB50.py (Fig06/fig6a_master_regulators,
4.528 x 2.205 in). The axes rectangle is fixed at the one constrained_layout gave that panel
([0.0092, 0.1787, 0.9816, 0.7329]), so this panel and its pseudo-bulk counterpart (Figure S20D)
have the same page and axes. Overlaps are read from the LC tables, not recomputed.
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_v4_fig7b_targets_136.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.expanduser("~/bin"))
import figprov

ROOT = (os.environ["DMD_ROOT"])
HERE = None
OVL = DR.mirror("2026-09-29_cellwise_primary/results/LC/G11b_target_overlap_candidates13.tsv")
GEN = DR.mirror("2026-09-29_cellwise_primary/results/LC/G11b_overlap_genes_candidates13.tsv")
MEM = DR.mirror("2026-09-29_cellwise_primary/results/LB1/g9_membership_136.tsv")       # SFARI 1+2 membership of the 136 (MGI strict)
OUT = drfig.panel("v4_fig7b_targets_136")
NC = drfig.counts()
FIGSIZE = (4.528, 2.205)
AX_RECT = [0.0092, 0.1787, 0.9816, 0.7329]

matplotlib.rcParams.update({"font.family": "Arial", "font.size": 8, "savefig.dpi": 300,
                            "savefig.bbox": None, "pdf.fonttype": 42})
figprov.apply_arial()

ov = pd.read_csv(OVL, sep="\t")
gn = pd.read_csv(GEN, sep="\t")
mem = pd.read_csv(MEM, sep="\t").set_index("gene")
SFARI = set(mem.index[mem["SFARI"].astype(str).str.lower() == "true"])
assert ov.candidate13.all(); print("candidates:", len(ov))
# R17: the highlighted regulon is Zfp148 when it is a candidate (old data); in the main mirror it is not (limma p crosses
# 0.05, D1), and Hivep2, the regulon the text leads with under D1, is highlighted instead
HL = "Zfp148" if "Zfp148" in set(ov.TF) else "Hivep2"; print("highlighted:", HL)
# the per-gene table must match the per-TF counts (TF removed from its own targets)
cnt = gn.groupby("TF").size()
for _, r in ov.iterrows():
    assert int(r.overlap_136) == int(cnt.get(r.TF, 0)), r.TF
    assert r.TF not in set(gn.loc[gn.TF == r.TF, "gene"])

tf_with = ov.loc[ov.overlap_136 > 0].sort_values(["overlap_136", "n_targets"], ascending=[False, False]).TF.tolist()
edges = [(r.TF, r.gene) for r in gn.itertuples()]
targets = sorted(set(g for _, g in edges))
tf_idx = {tf: i for i, tf in enumerate(tf_with)}
targets = sorted(targets, key=lambda g: (np.mean([tf_idx[t] for t, gg in edges if gg == g]), g))
pos_tf = {tf: (i / max(1, len(tf_with) - 1), 1.0) for i, tf in enumerate(tf_with)}
pos_tg = {g: (i / max(1, len(targets) - 1), 0.0) for i, g in enumerate(targets)}

fig = plt.figure(figsize=FIGSIZE)
ax = fig.add_axes(AX_RECT)
for tf, g in edges:
    ax.plot([pos_tf[tf][0], pos_tg[g][0]], [pos_tf[tf][1], pos_tg[g][1]], color="#cccccc", lw=0.5, zorder=1)
for g in targets:
    x, y = pos_tg[g]
    if g in SFARI:
        ax.scatter(x, y, marker="^", s=60, color="#ffb300", edgecolor="black", lw=0.5, zorder=3)
    else:
        ax.scatter(x, y, marker="o", s=40, color="#8aa5c8", edgecolor="black", lw=0.4, zorder=3)
    # vertical names: 26 targets at 12 pt spacing; 45-degree names overlap as boxes
    ax.text(x, y - 0.11, g, fontsize=6, ha="center", va="top", fontstyle="italic", zorder=5, rotation=90)
for tf in tf_with:
    x, y = pos_tf[tf]
    hi = tf == HL
    ax.scatter(x, y, marker="s", s=210 if hi else 150, color="#c0392b" if hi else "#4a4a4a",
               edgecolor="black", lw=0.7, zorder=4)
    ax.text(x, y + 0.14, tf, fontsize=6.5 if hi else 6, ha="center", va="bottom",
            color="black", fontweight="bold", fontstyle="normal", zorder=6)   # R23 (RV-52): regulon names in roman, as in Supplementary Fig. 22 and the legend
leg = [Line2D([0], [0], marker="s", color="w", markerfacecolor="#c0392b", markeredgecolor="black", markersize=6, label=f"TF regulon ({HL})"),
       Line2D([0], [0], marker="s", color="w", markerfacecolor="#4a4a4a", markeredgecolor="black", markersize=5.5, label="TF regulon (other)"),
       Line2D([0], [0], marker="o", color="w", markerfacecolor="#8aa5c8", markeredgecolor="black", markersize=6, label=f"target in the {NC['cw_called']} genes"),
       Line2D([0], [0], marker="^", color="w", markerfacecolor="#ffb300", markeredgecolor="black", markersize=7, label="target that is a SFARI 1+2 gene")]
ax.set_ylim(-0.75, 1.5); ax.set_xlim(-0.04, 1.04)
ax.legend(handles=leg, loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=2, fontsize=6, frameon=False,
          handletextpad=0.4, columnspacing=0.8, labelspacing=0.9)
ax.set_title(f"Candidate regulons and their targets among the {NC['cw_called']} genes", fontsize=7)
ax.set_xticks([]); ax.set_yticks([])   # hidden ticks otherwise sit under the legend in the layout check
ax.axis("off")
figprov.save_figure(fig, OUT, inputs=[OVL, GEN, MEM], script=__file__, savefig_kwargs={"bbox_inches": None},
                    note=f"Figure 7c (R17, {DR.VARIANT} mirror): candidate regulon targets in the {NC['cw_called']} cell-wise genes, highlighted {HL}, TF removed "
                         "from its own targets; layout of fig6a_master_regulators.")
print("TFs drawn:", [(tf, int(ov.set_index('TF').loc[tf, 'overlap_136'])) for tf in tf_with])
print("no target:", ov.loc[ov.overlap_136 == 0].TF.tolist())
print(f"{len(targets)} distinct targets, {len(edges)} TF-target links; SFARI targets:", [g for g in targets if g in SFARI])
print("Up targets:", gn.loc[gn.direction == 'Up', 'gene'].tolist(), "; PB padj<0.05:", sorted(set(gn.loc[gn.pb_padj < 0.05, 'gene'])))
