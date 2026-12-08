#!/usr/bin/env python3
"""Figure 2D: marker dot plot of the 19 organoid Seurat clusters (Arial redraw).

Since 2026-12-08 the values are the Seurat DotPlot() data written out directly on ncnp-linux from the
D84-excluded object (28126_D84 removed as non-telencephalic) by Analysis/2026-12-07_organoid_D84_regional/scripts/rerun_noD84_step2.R:
Analysis/2026-12-07_organoid_D84_regional/F2_noD84/organoid_marker_dotplot_direct_export.csv
(gene, cluster, pct_expressed, avg_exp, avg_exp_scaled; 34 genes x 19 clusters). Dot size is
pct_expressed and colour is avg_exp_scaled, as in DotPlot(). The genes are drawn in the order of the
export: the 30-gene panel of the earlier figure, then the regional markers FOXG1, LHX1, CA8 and SKOR2.

Until 2026-12-08 this script recovered the values from the vector geometry of the R/ggplot PDF
(fig2b_marker_dotplot_v2_2026-09-04_R_original.pdf); that earlier version of this script draws the
18-cluster figure of the four-organoid analysis.
"""
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
import os, sys, argparse, numpy as np, pandas as pd
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
ROOT = (os.environ["DMD_ROOT"])
CSV = f"{ROOT}/Analysis/2026-12-07_organoid_D84_regional/F2_noD84/organoid_marker_dotplot_direct_export.csv"
OUT = f"{ROOT}/Manuscript/Figures/figures_for_final/Fig02/fig2b_marker_dotplot"
ap = argparse.ArgumentParser(); ap.add_argument("--figsize", nargs=2, type=float, default=cell(2, 1)); ap.add_argument("--out", default=OUT); A_ = ap.parse_args()
FS = tuple(A_.figsize)

df = pd.read_csv(CSV)
GENES = list(dict.fromkeys(df["gene"]))                       # export order
CLUSTERS = sorted(df["cluster"].unique())
NG, NC = len(GENES), len(CLUSTERS)
assert (NG, NC) == (34, 19) and len(df) == NG * NC, (NG, NC, len(df))
assert GENES[-4:] == ["FOXG1", "LHX1", "CA8", "SKOR2"], GENES[-4:]
assert CLUSTERS == list(range(NC)), CLUSTERS
figprov.apply_arial()
# Fixed rectangles (2026-09-25): italic gene labels at 6 pt need a 5.2 pt column pitch, so the plot takes the
# full width and the colour bar and the size key share the band under the gene labels. 34 genes on this width
# give a 5.3 pt pitch (2026-12-08).
fig = plt.figure(figsize=FS); ax = fig.add_axes([0.104, 0.302, 0.874, 0.632])   # Figure 2D
cmap = LinearSegmentedColormap.from_list("seurat", ["#d3d3d3", "#0000ff"])
vmin, vmax = df.avg_exp_scaled.min(), df.avg_exp_scaled.max()
gi = {g: i for i, g in enumerate(GENES)}
sc = ax.scatter(df.gene.map(gi), df.cluster, s=(df.pct_expressed / 100) * 26 + 0.6, c=df.avg_exp_scaled, cmap=cmap, vmin=vmin, vmax=vmax, edgecolor="none")
ax.set_xticks(range(NG)); ax.set_xticklabels(GENES, rotation=90, fontsize=6, style="italic"); ax.set_yticks(range(NC)); ax.set_yticklabels(range(NC), fontsize=6)
ax.set_ylabel("Seurat cluster", fontsize=6.5); ax.tick_params(length=2, pad=1); ax.set_xlim(-0.7, NG - 0.3); ax.set_ylim(-0.7, NC - 0.3)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.set_title(f"Marker expression, {NC} clusters", fontsize=7)
cax = fig.add_axes([0.60, 0.115, 0.32, 0.028]); cb = fig.colorbar(sc, cax=cax, orientation="horizontal"); cb.set_label("scaled mean expression", fontsize=6, labelpad=2); cb.ax.tick_params(labelsize=6, length=2, pad=1)
for p in (25, 50, 75): ax.scatter([], [], s=(p / 100) * 26 + 0.6, c="#555", edgecolor="none", label=f"{p}%")
fig.legend(title="% expressing", fontsize=6, title_fontsize=6, frameon=False, loc="lower left", bbox_to_anchor=(0.09, 0.0), ncol=3, handletextpad=0.3, columnspacing=1.0, borderaxespad=0)   # under the plot, left of the colour bar (2026-09-25)
figprov.save_figure(fig, A_.out, inputs=[CSV], script=__file__, savefig_kwargs={"bbox_inches": None, "dpi": 600},
                    note=f"Figure 2D from the direct DotPlot() export of the D84-excluded object (F2_noD84, "
                         f"{NG} genes x {NC} clusters); figsize={FS}")
print(f"{NG} genes x {NC} clusters = {len(df)} dots; scaled mean {vmin:.3f}..{vmax:.3f}; genes: {', '.join(GENES)}")
print(df.groupby("gene").pct_expressed.max().sort_values(ascending=False).head(5))
