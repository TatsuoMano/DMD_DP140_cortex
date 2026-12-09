#!/usr/bin/env python3
"""Figure S10 A/B (2026-09-04, Arial redraw of the R panels from _S11_cellchat_LR_dotplot.R).
(A) ligand/receptor genes in PN_L6_Htr2c by genotype (genes on y, genotypes on x; 1x1 cell);
(B) ligand genes across cortical cell types in WT (genes on y, cell types on x; 2x1 cell).
Data: results_S11/S11_LR_dotdata_PN_L6_Htr2c_by_genotype.csv and S11_ligand_dotdata_by_celltype.csv
(pct = % of nuclei with a UMI; avg_scaled = z of log1p mean expression across the groups of that panel)."""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Manuscript/Figures/figures_for_final/_S10AB_LR_dotplots.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
import os, sys, argparse, numpy as np, pandas as pd
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
ROOT = None; R = DR.mirror("2026-06-19_additional_9_analyses/results/results_S11")
OUTA = OUTB = None   # R17: --out required
ap = argparse.ArgumentParser(); ap.add_argument("--panel", default="both"); ap.add_argument("--figsize", nargs=2, type=float); ap.add_argument("--out"); A_ = ap.parse_args(); A_.out = drfig.panel(A_.out)
cmap = LinearSegmentedColormap.from_list("rdbu", ["#3b6db5", "#d3d3d3", "#c0392b"])
figprov.apply_arial()
plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels
def dot(ax, df, xorder, yorder, smax=22):
    xi = {g: i for i, g in enumerate(xorder)}; yi = {g: i for i, g in enumerate(yorder)}
    d = df[df.group.isin(xorder) & df.gene.isin(yorder)]
    v = max(abs(d.avg_scaled.min()), abs(d.avg_scaled.max()))
    sc = ax.scatter(d.group.map(xi), d.gene.map(yi), s=d.pct / 100 * smax + 0.5, c=d.avg_scaled, cmap=cmap, vmin=-v, vmax=v, edgecolor="none")
    ax.set_xticks(range(len(xorder))); ax.set_xticklabels(xorder, rotation=90, fontsize=6); ax.set_yticks(range(len(yorder))); ax.set_yticklabels(yorder, fontsize=6, style="italic")
    ax.tick_params(length=2, pad=1); ax.set_xlim(-0.6, len(xorder) - 0.4); ax.set_ylim(-0.6, len(yorder) - 0.4); ax.invert_yaxis()
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    return sc
def legend(fig, ax, sc, smax, bbox=(1.02, 0.5)):
    cb = fig.colorbar(sc, ax=ax, fraction=0.06, pad=0.02, shrink=0.5, aspect=10); cb.set_label("scaled expression", fontsize=6); cb.ax.tick_params(labelsize=6)
    for p in (25, 50, 75): ax.scatter([], [], s=p / 100 * smax + 0.5, c="#555", edgecolor="none", label=f"{p}%")
    ax.legend(title="% expressing", fontsize=6, title_fontsize=6, frameon=False, loc="upper left", bbox_to_anchor=bbox, handletextpad=0.3, labelspacing=0.4, borderaxespad=0)
if A_.panel in ("A", "both"):
    dA = pd.read_csv(f"{R}/S11_LR_dotdata_PN_L6_Htr2c_by_genotype.csv"); genes = list(dict.fromkeys(dA.gene))
    FS = tuple(A_.figsize) if (A_.figsize and A_.panel == "A") else cell(1, 1)
    fig, ax = plt.subplots(figsize=FS, constrained_layout=True)
    sc = dot(ax, dA, ["WT", "mdx23", "mdx52"], genes); ax.set_title("PN_L6_Htr2c\nby genotype", fontsize=7); legend(fig, ax, sc, 22, bbox=(1.05, 0.45))
    figprov.save_figure(fig, (A_.out if A_.panel == "A" and A_.out else OUTA), inputs=[f"{R}/S11_LR_dotdata_PN_L6_Htr2c_by_genotype.csv"], script=__file__, savefig_kwargs={"bbox_inches": None, "dpi": 600}, note=f"R17 {DR.VARIANT} mirror. Supplementary build key S18A LR genes in PN_L6_Htr2c by genotype; figsize={FS}")
if A_.panel in ("B", "both"):
    dB = pd.read_csv(f"{R}/S11_ligand_dotdata_by_celltype.csv"); genes = list(dict.fromkeys(dB.gene))
    cts = ["PN_L23_IT", "PN_L4_IT", "PN_L5_IT", "PN_L6_IT", "PN_L6_Htr2c", "PN_L6_CT", "IN_Pvalb", "IN_Sst", "IN_Vip", "IN_Lamp5", "IN_Cck",
           "Astrocyte", "ODC", "OPC", "Microglia", "Endothelial", "Pericyte", "Fibroblast", "Meningeal", "Ependymal"]   # R24 (R-L2-58): the order of Supplementary Fig. 20 (ORDER of plot_S20_diff_heatmap.py)
    assert sorted(dB.group.unique()) == sorted(cts), sorted(dB.group.unique())
    FS = tuple(A_.figsize) if (A_.figsize and A_.panel == "B") else cell(2, 1)
    fig, ax = plt.subplots(figsize=FS, constrained_layout=True)
    sc = dot(ax, dB, cts, genes); ax.set_title("Scaled ligand expression across mPFC cell types (WT)", fontsize=7)
    _cb = fig.colorbar(sc, ax=ax, fraction=0.04, pad=0.015, shrink=0.6, aspect=12); _cb.set_label("scaled expression", fontsize=6); _cb.ax.tick_params(labelsize=6)   # R22 (R-L2-36): panel b has its own colour scale (z across the 20 types spans a wider range than in a); the dot-size key is that of a   # mouse samples are mPFC (2026-09-27); legend(fig, ax, sc, 22, bbox=(1.12, 0.45))
    figprov.save_figure(fig, (A_.out if A_.panel == "B" and A_.out else OUTB), inputs=[f"{R}/S11_ligand_dotdata_by_celltype.csv"], script=__file__, savefig_kwargs={"bbox_inches": None, "dpi": 600}, note=f"R17 {DR.VARIANT} mirror. Supplementary build key S18B ligand genes by cell type in WT; figsize={FS}")
