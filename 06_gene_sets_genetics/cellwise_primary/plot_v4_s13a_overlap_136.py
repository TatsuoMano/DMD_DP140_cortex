#!/usr/bin/env python3
"""Figure S13A (trial v4): overlap between the 136 cell-wise genes and the DEGs of the human
idiopathic-ASD HTR2C+ sub-cluster (Velmeshev 2019; MGI strict orthology; expressed-gene universe
N = 7,687), observed against the hypergeometric expectation. Values are read from the LB1 table.

Drawing procedure, colors and type sizes from
Manuscript/Figures/figures_for_final/_S7_velmeshev_null.py panel A (Fig04/sfig_velm_A,
3.366 x 2.392 in); the axes rectangle is fixed at the one constrained_layout gave that panel.
"""
import os, sys
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.expanduser("~/bin"))
import figprov

ROOT = (os.environ["DMD_ROOT"])
HERE = f"{ROOT}/Analysis/2026-09-29_cellwise_primary"
OVL = f"{HERE}/results/LB1/vel_overlap.tsv"
GEN = f"{HERE}/results/LB1/vel_overlap_genes.tsv"
OUT = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels/v4_s13a_overlap_136"
FIGSIZE = (3.366, 2.392)
AX_RECT = [0.1216, 0.1392, 0.866, 0.7793]
COL_OBS = "#c0392b"; COL_EXP = "#bdc3c7"

plt.rcParams.update({
    "font.family": "Arial", "font.size": 9, "axes.titlesize": 9.5, "axes.labelsize": 9,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 7.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "savefig.dpi": 300, "savefig.bbox": None, "pdf.fonttype": 42})
figprov.apply_arial()

ov = pd.read_csv(OVL, sep="\t")
r = ov[(ov["query"] == "all136") & (ov["membership_key"] == "HGNC_ID")].iloc[0]
gn = pd.read_csv(GEN, sep="\t")
gn = gn[gn["query"] == "all136"]
k, exp, p = int(r.hits), float(r.expected), float(r.p)
hits = list(gn.gene)          # italic gene names; direction (Rsrp1 Up, Tenm4 Down) goes in the legend
dirs = dict(zip(gn.gene, gn.mouse_direction_dp140_loss))
assert k == len(hits) == 2

fig = plt.figure(figsize=FIGSIZE)
axA = fig.add_axes(AX_RECT)
axA.bar([0, 1], [k, exp], color=[COL_OBS, COL_EXP], edgecolor="black", lw=0.5, width=0.6)
axA.set_xticks([0, 1]); axA.set_xticklabels(["observed", "expected\n(by chance)"], fontsize=6.5)
axA.set_ylabel("overlap with Velmeshev HTR2C+ ASD DEGs", fontsize=6.5); axA.tick_params(labelsize=6.5)
top = max(k, exp)
axA.set_ylim(0, top * 1.9 + 0.5)
axA.text(0, k + 0.06, f"{k}", ha="center", va="bottom", fontsize=7, fontweight="bold")
axA.text(0, k + 0.36, "\n".join(hits), ha="center", va="bottom", fontsize=6.5, color="#555", fontstyle="italic")
axA.text(1, exp + 0.06, f"{exp:.2f}", ha="center", va="bottom", fontsize=6.5)
axA.text(1, top * 1.55 + 0.3, f"hypergeometric p={p:.2f}\n(n.s.)", ha="center", va="center", fontsize=6.5)
axA.set_title("Overlap with Velmeshev HTR2C+ ASD DEGs", fontsize=7, loc="left")
figprov.save_figure(fig, OUT, inputs=[OVL, GEN], script=__file__, savefig_kwargs={"bbox_inches": None, "dpi": 600},
                    note="Figure S13A (trial v4): 136 cell-wise genes vs Velmeshev HTR2C+ ASD DEGs (MGI strict, N=7,687)")
print("directions", dirs)
print(f"K={int(r.K)} n={int(r.n)} N={int(r.N)} overlap={k} {hits} expected={exp:.3f} fold={r.fold:.2f} p={p:.3f}")
