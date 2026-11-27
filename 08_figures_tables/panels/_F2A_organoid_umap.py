#!/usr/bin/env python3
"""Figure 2A (2026-09-07, Arial redraw): organoid UMAP coloured by final cell type.

The panel used to be the R/ggplot PNG exported at annotation time. That PNG carried the R
default sans face (the only non-Arial panel in the manuscript), rendered its title hyphen as
U+2212, and printed all 16 cell-type names both on the embedding and in the legend, so the
in-plot labels collided with each other and with the points.

Here the embedding is redrawn from the coordinates exported off the Seurat object on
ncnp-linux (Analysis/2026-09-03_full_reaudit/L_panel_data/server_scripts/export_organoid_umap.R
-> data/organoid_umap_coords.csv). Colours reproduce the ggplot2 hue palette the original used,
so the panel stays recognisable; the names move to a numbered legend and only the numbers sit
on the embedding.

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
CSV = f"{ROOT}/Analysis/2026-09-03_full_reaudit/L_panel_data/data/organoid_umap_coords.csv"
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
# green, others distinct); the numerals are the primary identifier (r4 PD-r4-387, 2026-09-25: the ggplot hue
# wheel put red and green types side by side)
cols = {"CajalRetzius": "#c9b200", "ChoroidPlexus": "#CC79A7", "Cycling_RG": "#004d3a", "DeepPN_immature": "#56B4E9", "DeepPN_L6": "#0072B2", "DeepPN_L6_mature": "#003f63", "Endothelial_Vasc": "#999999", "InhibitoryN": "#6a3d9a", "Mixed_low": "#cccccc", "NewbornN": "#f5c36b", "NewbornN_DeepPN": "#D55E00", "NewbornN_RG_trans": "#E69F00", "outerRG": "#4fc3a1", "RadialGlia": "#009E73", "RadialGlia_early": "#9ee0cb", "RadialGlia_mature": "#007a5a"}
assert set(cols) == set(types), sorted(set(types) ^ set(cols))
counts = df["celltype"].value_counts()

figprov.apply_arial()
# Key to the right of the plot, not under it. Putting it under cost the embedding its
# height, and the partner panel then had to match that reduced height and carried the
# space the key would have used as blank. The plot takes the full height instead.
TALL = FS[1] > FS[0]   # NC 4x5-unit cell: key below the plot, rect shared with 2E (--axes-rect 0.14 0.42 0.83 0.51)
UMAP_RECT = [0.14, 0.42, 0.83, 0.51] if TALL else [0.095, 0.175, 0.575, 0.735]
fig = plt.figure(figsize=FS)
# same rect as the DP140 panel of this embedding, so the two are the same size;
# the 16-entry key moves below the plot rather than taking half the panel width
ax = fig.add_axes(UMAP_RECT)

order = df.sample(frac=1.0, random_state=0).index          # avoid one type painting over the rest
ax.scatter(df.loc[order, "UMAP_1"], df.loc[order, "UMAP_2"],
           c=[cols[t] for t in df.loc[order, "celltype"]],
           s=0.55, linewidths=0, rasterized=True)

for i, t in enumerate(types, start=1):
    sub = df[df["celltype"] == t]
    ax.text(sub["UMAP_1"].median(), sub["UMAP_2"].median(), str(i),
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
ax.set_title(f"Organoid cells (n={len(df):,}), {len(types)} cell types", fontsize=7, loc="left")

handles = [Line2D([], [], marker="o", linestyle="none", markersize=2.8,
                  markerfacecolor=cols[t], markeredgewidth=0, label=f"{i}  {t}")
           for i, t in enumerate(types, start=1)]
# tightened rather than set smaller: the 6 pt floor holds, and the width recovered from
# the handle and the column gap is what keeps "NewbornN_RG_trans" inside the panel
fig.legend(handles=handles, **({"loc": "upper center", "bbox_to_anchor": (0.53, 0.29), "ncol": 2, "columnspacing": 0.8} if TALL else {"loc": "center left", "bbox_to_anchor": (0.685, 0.52), "ncol": 1}),
           frameon=False, fontsize=6, handletextpad=0.25,
           labelspacing=0.20 if TALL else 0.30, borderpad=0, handlelength=0.6)

figprov.save_figure(fig, A_.out, inputs=[CSV], script=__file__,
                    note=f"Figure 2A organoid UMAP redrawn in Arial from the exported Seurat "
                         f"embedding; numbered centroids + legend replace the 16 overlapping "
                         f"in-plot labels; figsize={FS}",
                    savefig_kwargs={"bbox_inches": None, "dpi": 600})
print("wrote", A_.out)
