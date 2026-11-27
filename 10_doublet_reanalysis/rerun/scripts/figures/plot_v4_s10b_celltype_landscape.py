#!/usr/bin/env python3
"""Figure S10B (trial v4): cell-wise mdx23-vs-mdx52 DE genes per cell type (SV4: FindMarkers wilcox,
min.pct 0.1, |log2FC| > 0.25, Bonferroni p < 0.05; 19 types with >= 20 nuclei in both genotypes),
with the part of each bar that overlaps the 136 PN_L6_Htr2c genes in the same direction drawn darker,
and the number of nuclei per type (all three genotypes) as a bar strip above, on the same x positions.

Drawing procedure, bar order, colors and type sizes from
Manuscript/Figures/figures_for_final/_F3_GO_landscape.py, part (2) (composite_nc_trial/panels/
s10c_celltype_landscape, 3.934 x 1.871 in). The axes rectangle is fixed at the one constrained_layout
gave that panel ([0.129, 0.331, 0.8604, 0.5648]); its upper part holds the nuclei strip (a right-hand
axis put the nuclei markers on the bar-top counts).
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_v4_s10b_celltype_landscape.py: inputs from the mirror of --mirror VARIANT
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
import matplotlib.patches as mp
from matplotlib.lines import Line2D
from matplotlib.legend_handler import HandlerTuple

sys.path.insert(0, os.path.expanduser("~/bin"))
import figprov

ROOT = (os.environ["DMD_ROOT"])
HERE = None
CSV = DR.mirror("2026-09-29_cellwise_primary/results/server/cw_by_celltype_overlap.csv")
N = drfig.counts()["cw_called"]
OUT = drfig.panel("v4_s10b_celltype_landscape")
FIGSIZE = (3.934, 1.871)
AX_RECT = [0.129, 0.331, 0.8604, 0.5648]          # outer rectangle of the partner panel
AX_DE = [0.129, 0.331, 0.8604, 0.395]
AX_NUC = [0.129, 0.755, 0.8604, 0.1408]
# --width-in W --out STEM: the same panel on a page of another width (2026-09-29, panels of Figure S10 re-ordered by first
# citation). The left and right margins keep their size in inches. Without the options the panel is drawn as before.
if "--width-in" in sys.argv:
    W = float(sys.argv[sys.argv.index("--width-in") + 1])
    L_, R_ = AX_DE[0] * FIGSIZE[0], (1 - AX_DE[0] - AX_DE[2]) * FIGSIZE[0]
    for r_ in (AX_RECT, AX_DE, AX_NUC):
        r_[0], r_[2] = L_ / W, (W - L_ - R_) / W
    FIGSIZE = (W, FIGSIZE[1])
if "--out" in sys.argv:
    OUT = drfig.panel(sys.argv[sys.argv.index("--out") + 1])
C_HTR, C_PN, C_NON = "#c0392b", "#e8a39a", "#bdc3c7"      # from _F3_GO_landscape.py
C_PN_OV, C_NON_OV = "#c8675a", "#7f8c8d"                    # darker shade of the same hue: same-direction overlap with the 136

plt.rcParams.update({"font.family": "Arial", "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
                     "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 7.5,
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 300, "pdf.fonttype": 42})
figprov.apply_arial()

ct = pd.read_csv(CSV)
ct = ct[ct.n_DE > 0].copy()
ct["isPN"] = ct.cell_type.str.startswith("PN")
ct = ct.sort_values(["isPN", "n_DE"], ascending=[False, False]).reset_index(drop=True)
assert int(ct.loc[ct.cell_type == "PN_L6_Htr2c", "n_DE"].iloc[0]) == N; print("cell types with DE genes:", len(ct))

fig = plt.figure(figsize=FIGSIZE)
ax = fig.add_axes(AX_DE)
axn = fig.add_axes(AX_NUC, sharex=ax)
xx = np.arange(len(ct))
for i, r in ct.iterrows():
    if r.cell_type == "PN_L6_Htr2c":
        ax.bar(i, r.n_DE, color=C_HTR, edgecolor="black", lw=.4, width=0.75)   # the 136 themselves
        continue
    base, dark = (C_PN, C_PN_OV) if r.isPN else (C_NON, C_NON_OV)
    ax.bar(i, r.n_DE, color=base, edgecolor="black", lw=.4, width=0.75)
    if r.overlap136_same_dir > 0:
        ax.bar(i, r.overlap136_same_dir, color=dark, edgecolor="none", width=0.75)
        ax.bar(i, r.n_DE, color="none", edgecolor="black", lw=.4, width=0.75)
for i, r in ct.iterrows():
    ax.text(i, r.n_DE + 3, f"{r.n_DE}", ha="center", va="bottom", fontsize=6)
ax.set_xticks(xx); ax.set_xticklabels(ct.cell_type, fontsize=6, rotation=90); ax.tick_params(labelsize=6, length=2)
ax.set_ylabel("cell-wise DEGs,\nmdx23 vs mdx52", fontsize=6.5)
ax.set_xlim(-0.6, len(ct) - 0.4)
ax.set_ylim(0, ct.n_DE.max() * 1.15)
axn.set_title("DEGs and nuclei per cell type", fontsize=7)

axn.bar(xx, ct.n_total / 1000, color="#555555", width=0.75, lw=0)
axn.set_ylim(0, 20); axn.set_yticks([0, 20])
axn.text(0.995, 0.95, "nuclei per cell type (×1,000)", transform=axn.transAxes, ha="right", va="top", fontsize=6.5)   # right end: the bars there are < 2
axn.tick_params(axis="y", labelsize=6, length=2); axn.tick_params(axis="x", bottom=False, labelbottom=False)
axn.spines["bottom"].set_visible(False)

h = [mp.Patch(color=C_HTR), mp.Patch(color=C_PN), mp.Patch(color=C_NON),
     (mp.Patch(color=C_PN_OV), mp.Patch(color=C_NON_OV))]
labs = [f"PN_L6_Htr2c (the {N})", "other excitatory PN", "non-PN", f"same direction as the {N}"]
ax.legend(h, labs, handler_map={tuple: HandlerTuple(ndivide=None, pad=0)}, loc="upper right",
          frameon=False, fontsize=6, handlelength=1.6, borderaxespad=0.2, labelspacing=0.3)
figprov.save_figure(fig, OUT, inputs=[CSV], script=__file__, savefig_kwargs={"bbox_inches": None},
                    note=f"R17 {DR.VARIANT} mirror. Supplementary build key S10F: cell-wise DE genes per cell type (SV4), {len(ct)} types, same-direction overlap "
                         f"with the {N} darker, nuclei per type on the right axis.")
for _, r in ct.iterrows():
    print(f"  {r.cell_type:<12} nuclei {r.n_total:>6}  DE {r.n_DE:>4}  same-dir {r.overlap136_same_dir:>3}  opposite {r.overlap136_opposite_dir}")
from scipy.stats import spearmanr
print("Spearman nuclei vs DE:", round(spearmanr(ct.n_total, ct.n_DE)[0], 3))
