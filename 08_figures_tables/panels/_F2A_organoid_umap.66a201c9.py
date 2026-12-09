#!/usr/bin/env python3
"""Figure 2C: organoid UMAP coloured by final cell type (Arial redraw, first made 2026-09-07).

Since 2026-12-08 the embedding is the D84-excluded reanalysis (28126_D84
was removed as non-telencephalic; a summary document of the reanalysis, not included): 13,292 cells of 21792_D89, 19101_D137 and
21792_D145, 19 Seurat clusters annotated as 18 cell types. The coordinates are
Analysis/2026-12-07_organoid_D84_regional/F2_noD84/organoid_umap_coords.csv (barcode, UMAP_1, UMAP_2,
celltype, seurat_clusters, sample = SRR run, days, cell_category, DP140_label, anterior), exported on
ncnp-linux by Analysis/2026-12-07_organoid_D84_regional/scripts/rerun_noD84_step2.R from the
re-integrated Seurat object.

The cell-type names sit in a numbered key (R/ggplot factor order, case-insensitive); only the numbers
are drawn on the embedding, at each type's median position. The axes rectangle, axis limits and
equal aspect are shared with the Dp140 panel of the same embedding (Figure 2E, _UMAP_pair.py
--dataset organoid --panel dp140 --axes-rect 0.14 0.42 0.83 0.51), so the two panels are the same size.

CLI: --figsize W H --out stem (figure-composite contract).
"""
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
import os, sys, argparse
import numpy as np, pandas as pd
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import hsv_to_rgb
import matplotlib.patheffects as pe

ROOT = (os.environ["DMD_ROOT"])
CSV = f"{ROOT}/Analysis/2026-12-07_organoid_D84_regional/F2_noD84/organoid_umap_coords.csv"   # D84 excluded (2026-12-08)
OUT = f"{ROOT}/Manuscript/Figures/figures_for_final/Fig02/fig2a_umap_final"

ap = argparse.ArgumentParser()
ap.add_argument("--figsize", nargs=2, type=float, default=cell(2, 1))
ap.add_argument("--out", default=OUT)
A_ = ap.parse_args()
FS = tuple(A_.figsize)


def ggplot_hue(n):
    """ggplot2 scales::hue_pal(): evenly spaced hues in HCL, c=100, l=65."""
    try:
        from colorspace import polarLUV, hexcols          # optional
        raise ImportError
    except ImportError:
        pass
    # HCL -> sRGB without a dependency: Luv polar, D65 white point.
    import math
    hs = [(15 + i * 360.0 / n) % 360 for i in range(n)]
    C, L = 100.0, 65.0
    out = []
    Xn, Yn, Zn = 95.047, 100.0, 108.883
    un = 4 * Xn / (Xn + 15 * Yn + 3 * Zn); vn = 9 * Yn / (Xn + 15 * Yn + 3 * Zn)
    for h in hs:
        U = C * math.cos(math.radians(h)); V = C * math.sin(math.radians(h))
        Y = Yn * (((L + 16) / 116) ** 3 if L > 8 else L / 903.3)
        u = U / (13 * L) + un; v = V / (13 * L) + vn
        X = 9 * Y * u / (4 * v); Z = (12 - 3 * u - 20 * v) * Y / (4 * v)
        x, y, z = X / 100, Y / 100, Z / 100
        r = 3.240479 * x - 1.537150 * y - 0.498535 * z
        g = -0.969256 * x + 1.875992 * y + 0.041556 * z
        b = 0.055648 * x - 0.204043 * y + 1.057311 * z
        f = lambda c: 1.055 * max(c, 0) ** (1 / 2.4) - 0.055 if c > 0.0031308 else 12.92 * max(c, 0)
        out.append(tuple(min(1.0, max(0.0, f(c))) for c in (r, g, b)))
    return out


df = pd.read_csv(CSV)
types = sorted(df["celltype"].unique(), key=str.lower)   # R/ggplot factor order (locale sort)
# Lineage families on Okabe-Ito hues (deep-layer PN blue, newborn neurons orange/vermillion, radial glia bluish
# green, others distinct); the numerals are the primary identifier (2026-09-25: the ggplot hue
# wheel put red and green types side by side). The 18 types of the D84-excluded object (2026-12-08): IPC,
# Mixed_neuron and the three non-telencephalic types (RELN_nonTel relabelled from cluster 17) are new; DeepPN_L6, DeepPN_L6_mature and RadialGlia no
# longer occur. The non-telencephalic pair takes dark brown and charcoal, apart from every telencephalic family.
cols = {"CajalRetzius": "#c9b200", "ChoroidPlexus": "#CC79A7", "Cycling_RG": "#004d3a", "DeepPN_immature": "#56B4E9",
        "Endothelial_Vasc": "#999999", "InhibitoryN": "#6a3d9a", "IPC": "#a6d854", "Mixed_low": "#cccccc",
        "Mixed_neuron": "#8da0cb", "Mixed_nonTel": "#8c564b", "NewbornN": "#f5c36b", "NewbornN_DeepPN": "#D55E00",
        "NewbornN_RG_trans": "#E69F00", "outerRG": "#4fc3a1", "PurkinjeLike_nonTel": "#3d3d3d",
        "RadialGlia_early": "#9ee0cb", "RadialGlia_mature": "#007a5a", "RELN_nonTel": "#b5895b"}
assert set(cols) == set(types), sorted(set(types) ^ set(cols))
counts = df["celltype"].value_counts()

figprov.apply_arial(); plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels
# Key to the right of the plot, not under it. Putting it under cost the embedding its
# height, and the partner panel then had to match that reduced height and carried the
# space the key would have used as blank. The plot takes the full height instead.
TALL = FS[1] > FS[0]   # NC 4x5-unit cell: key below the plot, rect shared with 2E (--axes-rect 0.14 0.42 0.83 0.51)
UMAP_RECT = [0.14, 0.42, 0.83, 0.51] if TALL else [0.095, 0.175, 0.575, 0.735]
fig = plt.figure(figsize=FS)
# same rect as the DP140 panel of this embedding, so the two are the same size;
# the 18-entry key moves below the plot rather than taking half the panel width
ax = fig.add_axes(UMAP_RECT)

order = df.sample(frac=1.0, random_state=0).index          # avoid one type painting over the rest
ax.scatter(df.loc[order, "UMAP_1"], df.loc[order, "UMAP_2"],
           c=[cols[t] for t in df.loc[order, "celltype"]],
           s=0.55, linewidths=0, rasterized=True)

def label_xy(sub):
    """Median of the type, unless the median falls outside the type's own cloud.

    A type annotated on two separate Seurat clusters (outerRG, clusters 8 and 12 of the D84-excluded
    object) has its median in the gap between them, where it lands on another type's number. When
    fewer than 10% of the type's cells lie within 1 UMAP unit of the median, the densest bin of an
    18 x 18 histogram is used instead, which is always inside the type it names.
    """
    mx, my = sub["UMAP_1"].median(), sub["UMAP_2"].median()
    if np.mean(np.hypot(sub["UMAP_1"] - mx, sub["UMAP_2"] - my) < 1.0) >= 0.10:
        return mx, my
    h, ex, ey = np.histogram2d(sub["UMAP_1"], sub["UMAP_2"], bins=18)
    bi, bj = np.unravel_index(np.argmax(h), h.shape)
    return (ex[bi] + ex[bi + 1]) / 2, (ey[bj] + ey[bj + 1]) / 2


for i, t in enumerate(types, start=1):
    lx, ly = label_xy(df[df["celltype"] == t])
    ax.text(lx, ly, str(i),
            fontsize=6, fontweight="bold", ha="center", va="center", color="black",
            path_effects=[pe.withStroke(linewidth=1.6, foreground="white")], zorder=5)

# Same limits as the partner panel of this pair, by the same rule (16% padding on the
# data range). Autoscale plus adjustable="box" gives each panel its own visible range,
# so the same embedding came out at two scales and the clouds did not correspond.
_px = 0.16 * (df["UMAP_1"].max() - df["UMAP_1"].min())
_py = 0.16 * (df["UMAP_2"].max() - df["UMAP_2"].min())
ax.set_xlim(df["UMAP_1"].min() - _px, df["UMAP_1"].max() + _px)
ax.set_ylim(df["UMAP_2"].min() - _py, df["UMAP_2"].max() + _py)
ax.set_aspect("equal", adjustable="box")

ax.set_xlabel("UMAP 1", fontsize=7); ax.set_ylabel("UMAP 2", fontsize=7)
ax.tick_params(labelsize=6, length=2, pad=1)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
# Centred on the axes rectangle (the same centre as the title of 2E), not left-aligned on the axes:
# equal aspect narrows the box of this taller embedding, which pushed a left-aligned title past the
# right edge of the panel (2026-12-08).
fig.text(UMAP_RECT[0] + UMAP_RECT[2] / 2, UMAP_RECT[1] + UMAP_RECT[3] + 0.012,
         f"Organoid cells (n={len(df):,}), {len(types)} cell types", fontsize=7, ha="center", va="bottom")

handles = [Line2D([], [], marker="o", linestyle="none", markersize=2.8,
                  markerfacecolor=cols[t], markeredgewidth=0, label=f"{i}  {t}")
           for i, t in enumerate(types, start=1)]
# tightened rather than set smaller: the 6 pt floor holds, and the width recovered from
# the handle and the column gap is what keeps "NewbornN_RG_trans" inside the panel
# 18 entries put nine rows in each column; the key starts a little higher and the rows sit a little
# closer than with 16 entries so the ninth row stays inside the panel (2026-12-08)
leg = fig.legend(handles=handles, **({"loc": "upper center", "bbox_to_anchor": (0.53, 0.305), "ncol": 2, "columnspacing": 0.8} if TALL else {"loc": "center left", "bbox_to_anchor": (0.685, 0.52), "ncol": 1}),
           frameon=False, fontsize=6, handletextpad=0.25,
           labelspacing=0.10 if TALL else 0.30, borderpad=0, handlelength=0.6)
fig.canvas.draw()
_lb = leg.get_window_extent().transformed(fig.transFigure.inverted())
assert _lb.y0 >= 0.0 and _lb.x0 >= 0.0 and _lb.x1 <= 1.0, f"key outside the panel: {_lb}"

figprov.save_figure(fig, A_.out, inputs=[CSV], script=__file__,
                    note=f"Figure 2C organoid UMAP from the D84-excluded Seurat embedding "
                         f"(F2_noD84, {len(df):,} cells, {len(types)} types); numbered medians + key; "
                         f"figsize={FS}",
                    savefig_kwargs={"bbox_inches": None, "dpi": 600})
print("wrote", A_.out)
for i, t in enumerate(types, start=1):
    print(f"  {i:2d}  {t:22s} n={counts[t]:,}")
