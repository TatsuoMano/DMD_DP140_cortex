#!/usr/bin/env python3
"""Figure 5A (2026-09-04, redrawn locally in Arial to replace the server-generated fig5_main.png):
left, each PN_L6_Htr2c-receiver interaction as delta(mdx23 vs WT) against delta(mdx52 vs WT), coloured
by pathway, NRXN starred; right, the 15 interactions with the largest mdx52-specific reduction.
Data: Analysis/2026-04-27_results_inventory/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv (CellChat, ncnp-linux, Oct 2025)."""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Manuscript/Figures/figures_for_final/_F5A_cellchat_receiver.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import argparse as _argparse
_ap = _argparse.ArgumentParser(); _ap.add_argument("--figsize", nargs=2, type=float); _ap.add_argument("--out")
_ap.add_argument("--panel", choices=["scatter"], help="scatter only, square axes with the pathway key at its right (revision round 5, 2026-10-05: the two-part panel was too narrow)")
_A = _ap.parse_args(); _A.out = drfig.panel(_A.out)
ROOT = (os.environ["DMD_ROOT"])
SRC = DR.mirror("2026-04-27_results_inventory/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv")
OUT = None   # R17: --out required
d = pd.read_csv(SRC); d = d.dropna(subset=["delta52", "delta23"]).copy()
d["spec"] = d.delta52.abs() - d.delta23.abs()
PATH = ["CADM", "GABA-B", "Glutamate", "CNTN", "ADGRL", "EPHA", "NCAM", "GABA-A"]
COL = dict(zip(PATH, ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00", "#999999", "#F0E442", "#56B4E9"]))   # Okabe-Ito (colour-vision safe), 2026-09-25
MK = dict(zip(PATH, ["o", "s", "^", "v", "D", "P", "X", "h"]))   # shape as well as colour (r4 PD-r4-399)
figprov.apply_arial(); plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels
if _A.panel == "scatter":
    # square scatter at the left of the panel, key in the right part; the top-15 bars are left to panel B (pairs)
    fig = plt.figure(figsize=tuple(_A.figsize) if _A.figsize else cell(2, 1))
    _W, _H = fig.get_size_inches(); _s = min(_W * 0.56, _H * 0.80)
    ax = fig.add_axes([0.62 / _W, (_H - _s) / 2 / _H + 0.04, _s / _W, _s / _H]); ax2 = plt.figure().add_subplot()
else:
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(tuple(_A.figsize) if _A.figsize else cell(3, 1)), gridspec_kw={"width_ratios": [1, 1.25]}, constrained_layout=True)
oth = d[~d.pathway_name.isin(PATH)]
ax.scatter(oth.delta23, oth.delta52, s=5, color="#d9d9d9", alpha=0.7, edgecolor="none", label="other", zorder=1)
for p in PATH:
    s = d[d.pathway_name == p]
    ax.scatter(s.delta23, s.delta52, s=9, color=COL[p], marker=MK[p], alpha=0.85, edgecolor="none", label=p, zorder=2)
nx = d[d.pathway_name == "NRXN"]
ax.scatter(nx.delta23, nx.delta52, s=22, marker="*", color="black", edgecolor="black", lw=0.3, label="NRXN", zorder=3)
lim = [min(d.delta23.min(), d.delta52.min()) * 1.05, max(d.delta23.max(), d.delta52.max()) * 1.05]
ax.plot(lim, lim, ls="--", color="#999999", lw=0.6, zorder=0); ax.set_xlim(lim); ax.set_ylim(lim)
ax.set_xlabel("Δ communication probability (mdx23 vs WT)", fontsize=6.5); ax.set_ylabel("Δ communication probability (mdx52 vs WT)", fontsize=6.5); ax.tick_params(labelsize=6)
ax.set_title("PN_L6_Htr2c as receiver", fontsize=7)
if _A.panel == "scatter":
    ax.legend(fontsize=6, frameon=False, loc="center left", bbox_to_anchor=(1.04, 0.5), ncol=1, handletextpad=0.3, markerscale=1.2, labelspacing=0.35, title="pathway", title_fontsize=6)
else:
    ax.legend(fontsize=6, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=4, handletextpad=0.3, columnspacing=0.8, markerscale=1.2, labelspacing=0.25)   # under the axis: inside it the key covered points (2026-09-25)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
top = d.sort_values("spec", ascending=False).head(15)
y = np.arange(len(top))
ax2.barh(y + 0.2, top.delta52, height=0.4, color="#34495e", label="Δ mdx52 vs WT", edgecolor="black", lw=0.3)   # genotype contrasts as in Figures 3E, 4C, 5A (r4 PD-r4-391)
ax2.barh(y - 0.2, top.delta23, height=0.4, color="white", hatch="//////", label="Δ mdx23 vs WT", edgecolor="#7f8c8d", lw=0.3)
ax2.set_yticks(y); ax2.set_yticklabels([f"{r.ligand}→{r.receptor} ({r.source})" for r in top.itertuples()], fontsize=6, fontstyle="italic")
ax2.invert_yaxis(); ax2.axvline(0, color="black", lw=0.5); ax2.tick_params(axis="x", labelsize=6)
ax2.set_xlabel("Δ communication\nprobability vs WT", fontsize=6.5, loc="right")   # right-aligned: centred it ran past the right edge (r4 N37, 2026-09-27)
ax2.set_title("Top 15 interactions by Dp140-specificity", fontsize=7, loc="right")   # r4 PD-r4-397: the selection statistic
if _A.panel != "scatter":
    fig.legend(*ax2.get_legend_handles_labels(), fontsize=6, frameon=False, loc="outside lower right", ncol=2, handlelength=1.0, columnspacing=1.0)   # r4: under the plot; inside it the key covered the three lowest pairs
for sp in ("top", "right"): ax2.spines[sp].set_visible(False)
figprov.save_figure(fig, _A.out or OUT, inputs=[SRC], script=__file__, note=(f"R17 {DR.VARIANT} mirror. Figure 6A, scatter only, square axes with the key at the right (round 5, 2026-10-05)" if _A.panel == "scatter" else "Fig 5A redrawn locally (Arial) from the CellChat receiver delta table"), savefig_kwargs={"bbox_inches": None})
print("NRXN largest:", nx.sort_values("delta52").head(1)[["ligand","receptor","source","delta52","delta23"]].to_string(index=False))
