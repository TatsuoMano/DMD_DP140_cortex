#!/usr/bin/env python3
"""Figure S2 (2026-09-04, redrawn locally in Arial): mouse cortex UMAP coloured by animal (A) and by cell type (B).
Data: Analysis/2026-09-03_full_reaudit/L_panel_data/data/mouse_umap.csv (NAS object, ncnp-trx40)."""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Manuscript/Figures/figures_for_final/_S2_mouse_umaps.py: inputs from the mirror of --mirror VARIANT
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
import matplotlib.patheffects as pe
# r4 PD-r4-413 (2026-09-25): tab20 replaced. Animals take shades of their genotype colour; cell types take the
# mouse palette shared with Figure S17 (PN_L6_Htr2c red as in Figures 3E, S10B, S15A), numbered in the S17 order
PAL_SAMPLE = {"WT_1": "#4d5656", "WT_2": "#7f8c8d", "WT_3": "#a6acaf", "WT_4": "#ccd1d1", "mdx23_1": "#1f3f73", "mdx23_2": "#3b6db5", "mdx23_3": "#7ea0d6", "mdx23_4": "#b8cbeb", "mdx52_1": "#7b241c", "mdx52_2": "#c0392b", "mdx52_3": "#e07b6f", "mdx52_4": "#f2b8b0"}
PAL_CT = {"Astrocyte": "#16a085", "Endothelial": "#5d8aa8", "Ependymal": "#c9b200", "Fibroblast": "#a7c0d3", "IN_Cck": "#e0c6ea", "IN_Lamp5": "#c39bd3", "IN_Pvalb": "#8e44ad", "IN_Sst": "#5b2c6f", "IN_Vip": "#a569bd", "Meningeal": "#34607f", "Microglia": "#7f8c8d", "ODC": "#e08a1e", "OPC": "#f3b95f", "Pericyte": "#82a6c0", "PN_L23_IT": "#f8cbc5", "PN_L4_IT": "#f0a79d", "PN_L5_IT": "#e58577", "PN_L6_CT": "#8e5b53", "PN_L6_Htr2c": "#c0392b", "PN_L6_IT": "#b9786f"}
ROOT = None; SRC = DR.mirror("2026-09-03_full_reaudit/L_panel_data/data/mouse_umap.csv")
META = DR.mirror("2026-04-27_results_inventory/S4_scCODA/L01_nuclei_metadata.csv.gz")   # placed by M00_place_fetched.py (fetch-map row, stage 3 B1)
OUTD = None   # R17: panel folder only
d = pd.read_csv(SRC).sample(frac=1, random_state=0); figprov.apply_arial()
plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels
_m = pd.read_csv(META, usecols=["barcode", "UMAP_1", "UMAP_2", "umap_source", "cell_type"]).set_index("barcode")
assert len(_m) == len(d) == DR.manifest()["nuclei"]["all_total"] and set(_m.index) == set(d.cell), "L01 metadata and mouse_umap.csv differ"
assert np.allclose(_m.loc[d.cell, "UMAP_1"].values, d.UMAP_1.values) and np.allclose(_m.loc[d.cell, "UMAP_2"].values, d.UMAP_2.values), "UMAP coordinates differ"
d["reinstated"] = (_m.loc[d.cell, "umap_source"].values == "transferred")
print("nuclei", len(d), "reinstated (transferred coordinates)", int(d.reinstated.sum()), "without cell type", int(d.celltype.isna().sum()))
# The two panels are the same embedding under two colourings, so they take the same
# cell. Giving them 1x1 and 2x1 made the reader allow for size when comparing them.
# full width each, stacked, so the 20-entry key of B has room without squeezing its
# axes; both panels take the same fixed rect, since constrained_layout would size the
# margins to each panel's own key and the boxes would differ again
# side by side, so each panel carries its key beside its own plot and the two plots
# are the same size; the per-type counts move to the legend text, since twenty
# "Astrocyte (5,772)" entries do not fit beside a half-column plot
PAIR = cell(3, 2, cols=6)
RECT = [0.115, 0.175, 0.47, 0.735]   # r4: 0.50 -> 0.47 so the numbered 20-type key fits beside B (same rect for A and B)
for name, col, cmap, out, FS in [("A", "Sample", plt.cm.tab20, "v4_s9a_umap_by_sample", PAIR), ("B", "celltype", plt.cm.tab20, "v4_s9b_umap_by_celltype", PAIR)]:
    fig = plt.figure(figsize=FS); ax = fig.add_axes(RECT)
    cats = sorted(d[col].dropna().unique(), key=(lambda s: (s.split("_")[0], s)) if col == "Sample" else str.lower)
    PAL = PAL_SAMPLE if col == "Sample" else PAL_CT; assert set(cats) <= set(PAL), sorted(set(cats) - set(PAL))
    ci = {c: i for i, c in enumerate(cats)}; dd = d[d[col].notna()]
    _na = d[d[col].isna()]   # R17: nuclei without a cell type (unassigned or pending), drawn first in grey
    if len(_na): ax.scatter(_na.UMAP_1, _na.UMAP_2, s=0.4, c="#d0d0d0", edgecolor="none", rasterized=True)
    ax.scatter(dd.UMAP_1, dd.UMAP_2, s=0.4, c=[PAL[c] for c in dd[col]], edgecolor="none", rasterized=True)   # one call in shuffled order: no category overplots another
    _num = []   # R22 (R-L2-50): numerals collected, separated where they overlap, then drawn
    for i, c in enumerate(cats):
        n = int((dd[col] == c).sum()); ax.scatter([], [], s=6, color=PAL[c], label=(str(c) if col == "Sample" else f"{i + 1} {c}"))
        if col == "celltype":
            _sub = dd[dd[col] == c]
            _num.append([_sub.UMAP_1.median(), _sub.UMAP_2.median(), str(i + 1)])
    _R = d.UMAP_1.max() - d.UMAP_1.min()
    for _it in range(200):   # push overlapping numeral pairs apart vertically (box about 0.04 R per digit wide, 0.065 R high)
        _moved = False
        for _a in range(len(_num)):
            for _b in range(_a + 1, len(_num)):
                _wx = 0.02 * _R * (len(_num[_a][2]) + len(_num[_b][2])) + 0.01 * _R; _hy = 0.065 * _R
                _dx = _num[_b][0] - _num[_a][0]; _dy = _num[_b][1] - _num[_a][1]
                if abs(_dx) < _wx and abs(_dy) < _hy:
                    _sh = (_hy - abs(_dy)) / 2 + 1e-3; _sg = 1 if _dy >= 0 else -1
                    _num[_b][1] += _sg * _sh; _num[_a][1] -= _sg * _sh; _moved = True
        if not _moved: break
    for _x, _y, _t in _num:
        ax.text(_x, _y, _t, fontsize=6, fontweight="bold", ha="center", va="center", path_effects=[pe.withStroke(linewidth=1.6, foreground="white")], zorder=5)
    _r = d[d.reinstated]   # R17: reinstated nuclei at their transferred coordinates, on top in both panels
    ax.scatter(_r.UMAP_1, _r.UMAP_2, s=1.0, c="black", edgecolor="none", rasterized=True, zorder=4)
    from matplotlib.lines import Line2D as _L2
    _extra = ([_L2([0], [0], marker="o", ls="", ms=2.4, color="#d0d0d0", label=f"no type ({len(_na):,})")] if len(_na) else []) + [_L2([0], [0], marker="o", ls="", ms=2.4, color="black", label=f"label transfer ({len(_r):,})")]
    # Same limits as the partner panel of this pair, by the same rule (16% padding on the
    # data range). Autoscale plus adjustable="box" gives each panel its own visible range,
    # so the same embedding came out at two scales and the clouds did not correspond.
    _px = 0.16 * (d.UMAP_1.max() - d.UMAP_1.min())
    _py = 0.16 * (d.UMAP_2.max() - d.UMAP_2.min())
    ax.set_xlim(d.UMAP_1.min() - _px, d.UMAP_1.max() + _px)
    ax.set_ylim(d.UMAP_2.min() - _py, d.UMAP_2.max() + 2.2 * _py)   # R17: room above the cloud for the flag key; the x range sets the scale under the equal aspect, so the cloud keeps its size (same rule in A and B)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("UMAP 1", fontsize=6.5); ax.set_ylabel("UMAP 2", fontsize=6.5, labelpad=2.5); ax.tick_params(labelsize=6); ax.tick_params(axis="y", pad=2)   # R23 (left edge): the y-axis title started left of the page; tick-label pad 2 pt and label pad 2.5 pt as Fig. 4a, axes rectangle unchanged (Supplementary Fig. 9a, 9b)
    ax.set_title(f"by animal (n={len(d):,})" if col == "Sample" else f"by cell type ({len(cats)} types)", fontsize=7)
    ax.legend(fontsize=6, frameon=False, loc="center left", bbox_to_anchor=(1.02, 0.5),
              ncol=(1 if col == "Sample" else 2), handletextpad=0.15, columnspacing=0.4,
              labelspacing=0.28, borderaxespad=0, handlelength=0.6)
    ax.add_artist(ax.get_legend())   # R17: the flag entries go in a second key in the empty upper-left corner (beside the 20-type key they ran off the page)
    ax.legend(handles=_extra, fontsize=6, frameon=False, loc="upper left", handletextpad=0.15, borderaxespad=0.05, labelspacing=0.1, handlelength=0.6)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    figprov.save_figure(fig, drfig.panel(out), inputs=[SRC, META], script=__file__, note=f"R17 {DR.VARIANT} mirror. Supplementary build key S9{name}: {len(d):,} nuclei, {int(d.reinstated.sum())} reinstated at transferred coordinates (black), {int(d.celltype.isna().sum())} without a cell type; figsize={FS}", savefig_kwargs={"bbox_inches": None, "dpi": 600})
