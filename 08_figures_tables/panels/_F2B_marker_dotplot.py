#!/usr/bin/env python3
"""Figure 2B (2026-09-04, Arial redraw): marker dot plot of the 18 organoid Seurat clusters.

The organoid Seurat object (combined_seurat_FINAL.rds) lives on ncnp-linux, which is unreachable, so the
per-cluster values are recovered from the vector geometry of the R/ggplot panel fig2b_marker_dotplot.pdf
(Seurat DotPlot: dot radius = percent expressing, calibrated on the 0/25/50/75 legend circles; fill colour =
scaled mean expression on the lightgrey-to-blue gradient, calibrated on the colour-bar ticks). The recovered
table is written to Analysis/2026-09-03_full_reaudit/L_panel_data/data/organoid_marker_dotplot_recovered.csv;
replace it with a direct DotPlot() export when the server is back (the values should agree to within 1% / 0.05).
"""
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
import os, sys, argparse, numpy as np, pandas as pd
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
ROOT = (os.environ["DMD_ROOT"])
SRC_PDF = f"{ROOT}/Manuscript/Figures/figures_for_final/Fig02/fig2b_marker_dotplot_v2_2026-09-04_R_original.pdf"   # the R/ggplot panel (versioned copy)
CSV = f"{ROOT}/Analysis/2026-09-03_full_reaudit/L_panel_data/data/organoid_marker_dotplot_recovered.csv"
OUT = f"{ROOT}/Manuscript/Figures/figures_for_final/Fig02/fig2b_marker_dotplot"
GENES = ["HES1","HES5","FABP7","SOX2","HOPX","ASPM","MKI67","EOMES","NEUROD2","NEUROD6","CUX2","SATB2","POU3F2","LHX2","RORB",
         "FEZF2","BCL11B","FOXP2","HTR2C","GAD1","GAD2","DLX1","GFAP","AQP4","SLC1A3","OLIG1","PDGFRA","CLDN5","TTR","RELN"]
ap = argparse.ArgumentParser(); ap.add_argument("--figsize", nargs=2, type=float, default=cell(2, 1)); ap.add_argument("--out", default=OUT); ap.add_argument("--recover", action="store_true"); A_ = ap.parse_args()
FS = tuple(A_.figsize)

def recover():
    import fitz
    pg = fitz.open(SRC_PDF)[0]
    circ = []
    for p in pg.get_drawings():
        if p.get("type") != "fs" or p.get("fill") is None: continue
        pts = [q for it in p["items"] if it[0] == "c" for q in (it[1], it[4])]
        if not pts: continue
        xs = [q.x for q in pts]; ys = [q.y for q in pts]; cx = (max(xs) + min(xs)) / 2; cy = (max(ys) + min(ys)) / 2
        circ.append((cx, cy, float(np.mean([np.hypot(q.x - cx, q.y - cy) for q in pts])), p["fill"]))
    leg = sorted([c for c in circ if c[0] > 1440], key=lambda c: c[1]); main = [c for c in circ if c[0] < 1440]
    # legend circles top to bottom are 0, 25, 50, 75 % -> linear radius calibration
    lr = np.array([c[2] for c in leg]); lp = np.array([0, 25, 50, 75]); slope, icpt = np.polyfit(lp, lr, 1)
    # colour bar: image extent and tick centres give the value range; gradient lightgrey (0.827) -> blue is linear in R
    ticks = {}
    for b in pg.get_text("dict")["blocks"]:
        for l in b.get("lines", []):
            for sp in l["spans"]:
                if sp["bbox"][0] > 1470 and sp["text"].replace("−", "-") in ("-1", "0", "1", "2") and 280 < sp["bbox"][1] < 365: ticks[int(sp["text"].replace("−", "-"))] = (sp["bbox"][1] + sp["bbox"][3]) / 2
    rect = pg.get_image_rects(pg.get_images()[0][0])[0]
    per_unit = (ticks[-1] - ticks[2]) / 3; vmax = 2 + (ticks[2] - rect.y0) / per_unit; vmin = -1 - (rect.y1 - ticks[-1]) / per_unit
    xs = sorted(set(round(c[0]) for c in main)); ys = sorted(set(round(c[1]) for c in main))   # 30 genes left->right, 18 clusters top(17)->bottom(0)
    assert len(xs) == 30 and len(ys) == 18, (len(xs), len(ys))
    rows = []
    for cx, cy, r, fill in main:
        g = GENES[min(range(30), key=lambda i: abs(xs[i] - cx))]; k = 17 - min(range(18), key=lambda i: abs(ys[i] - cy))
        pct = max(0.0, (r - icpt) / slope); t = 1 - fill[0] / 0.827; val = vmin + t * (vmax - vmin)
        rows.append(dict(gene=g, cluster=k, pct_expressed=round(pct, 1), scaled_mean=round(val, 3)))
    df = pd.DataFrame(rows).sort_values(["cluster", "gene"]); df.to_csv(CSV, index=False)
    print(f"recovered {len(df)} dots; radius calibration r = {icpt:.2f} + {slope:.4f}*pct; colour range {vmin:.2f}..{vmax:.2f}")
    return df

df = recover() if (A_.recover or not os.path.exists(CSV)) else pd.read_csv(CSV)
figprov.apply_arial()
# Fixed rectangles (2026-09-26): 30 italic gene labels at 6 pt need a 5.2 pt column pitch, so the plot takes the
# full width and the colour bar and the size key share the band under the gene labels.
fig = plt.figure(figsize=FS); ax = fig.add_axes([0.104, 0.302, 0.874, 0.632])   # Figure 2D
cmap = LinearSegmentedColormap.from_list("seurat", ["#d3d3d3", "#0000ff"])
vmin, vmax = df.scaled_mean.min(), df.scaled_mean.max()
gi = {g: i for i, g in enumerate(GENES)}
sc = ax.scatter(df.gene.map(gi), df.cluster, s=(df.pct_expressed / 100) * 26 + 0.6, c=df.scaled_mean, cmap=cmap, vmin=vmin, vmax=vmax, edgecolor="none")
ax.set_xticks(range(30)); ax.set_xticklabels(GENES, rotation=90, fontsize=6, style="italic"); ax.set_yticks(range(18)); ax.set_yticklabels(range(18), fontsize=6)
ax.set_ylabel("Seurat cluster", fontsize=6.5); ax.tick_params(length=2, pad=1); ax.set_xlim(-0.7, 29.7); ax.set_ylim(-0.7, 17.7)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.set_title("Marker expression, 18 clusters", fontsize=7)
cax = fig.add_axes([0.60, 0.115, 0.32, 0.028]); cb = fig.colorbar(sc, cax=cax, orientation="horizontal"); cb.set_label("scaled mean expression", fontsize=6, labelpad=2); cb.ax.tick_params(labelsize=6, length=2, pad=1)
for p in (25, 50, 75): ax.scatter([], [], s=(p / 100) * 26 + 0.6, c="#555", edgecolor="none", label=f"{p}%")
fig.legend(title="% expressing", fontsize=6, title_fontsize=6, frameon=False, loc="lower left", bbox_to_anchor=(0.09, 0.0), ncol=3, handletextpad=0.3, columnspacing=1.0, borderaxespad=0)   # under the plot, left of the colour bar (2026-09-26)
figprov.save_figure(fig, A_.out, inputs=[CSV, SRC_PDF], script=__file__, savefig_kwargs={"bbox_inches": None, "dpi": 600},
                    note=f"Figure 2B redrawn in Arial from values recovered from the R DotPlot PDF geometry (see docstring); figsize={FS}")
print(df.groupby("gene").pct_expressed.max().sort_values(ascending=False).head(5))
