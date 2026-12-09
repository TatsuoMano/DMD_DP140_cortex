#!/usr/bin/env python3
"""Figure 1B (2026-09-04, redrawn locally in Arial): UMAP of FCtx1 and FCtx2 nuclei colored by HTR2C
log-normalized expression. Data: Analysis/2026-09-03_full_reaudit/L_panel_data/data/fctx_umap_htr2c.csv
(extracted from 033_seurat_obj_annotated.obj on ncnp-trx40 by L_panel_data/server_scripts/extract_panel_data.R)."""
import os, sys, argparse, numpy as np, pandas as pd
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT = (os.environ["DMD_ROOT"]); SRC = f"{ROOT}/Analysis/2026-09-03_full_reaudit/L_panel_data/data/fctx_umap_htr2c.csv"
OUT = f"{ROOT}/Manuscript/Figures/figures_for_final/Fig01/fig1_htr2c_dp140_overlays"
ap = argparse.ArgumentParser(); ap.add_argument("--figsize", nargs=2, type=float, default=[2.26, 4.63]); ap.add_argument("--out", default=OUT); A_ = ap.parse_args()
FS = tuple(A_.figsize); OUT = A_.out
d = pd.read_csv(SRC); d["sample"] = d.cell.str.split("-").str[-1]; figprov.apply_arial(); plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels
from _pfmt import arial_mathtext; arial_mathtext()   # R24 (R-L2-42, 2026-12-10): mathtext mapped to Arial, for italic gene symbols
plt.rcParams["mathtext.sf"] = "Arial:italic"   # R24 (R-L2-42): \mathsf = italic Arial with italic digits (\mathit sets the 2 of HTR2C upright), as R23 did for Fig. 3c
VERT = FS[1] > FS[0]   # 1x2 cell: FCtx1 above FCtx2, colourbar below; otherwise side by side with colourbar at right
XL, YL = (-12.5, 16.2), (-18.1, 19.8)   # the embedding's range with a margin; both panels share it
if VERT:
    fig, axes = plt.subplots(2, 1, figsize=FS, constrained_layout=True, sharex=True, sharey=True)
else:
    # Fixed rectangles (2026-09-25): in a wide cell the two embeddings sit at the left at equal aspect, each as tall
    # as the cell allows, and the rest of the cell stays blank rather than stretching the UMAP to the cell width.
    W, H = FS; ah_in = H - 0.46; aw_in = ah_in * (XL[1] - XL[0]) / (YL[1] - YL[0])
    fig = plt.figure(figsize=FS)
    axes = [fig.add_axes([0.42 / W, 0.30 / H, aw_in / W, ah_in / H]), fig.add_axes([(0.82 + aw_in) / W, 0.30 / H, aw_in / W, ah_in / H])]
    axes[1].tick_params(labelleft=False)
vmax = np.percentile(d.HTR2C[d.HTR2C > 0], 98)
for ax, s in zip(axes, ["FCtx1", "FCtx2"]):
    sub = d[d["sample"] == s]; neg = sub[sub.HTR2C == 0]; pos = sub[sub.HTR2C > 0].sort_values("HTR2C")
    ax.scatter(neg.UMAP_1, neg.UMAP_2, s=0.6, color="#d9d9d9", edgecolor="none", rasterized=True)
    sc = ax.scatter(pos.UMAP_1, pos.UMAP_2, s=1.2, c=pos.HTR2C, cmap="viridis", vmin=0, vmax=vmax, edgecolor="none", rasterized=True)
    ax.set_title(f"{s} (n={len(sub):,}; $\\mathsf{{HTR2C}}$+ {100*(sub.HTR2C>0).mean():.1f}%)", fontsize=7, pad=4)   # R24 (R-L2-42, 2026-12-10): gene symbol in italics (Arial-mapped mathtext); pad 6 -> 4 pt, since the mathtext line box raised the title above the page box
    ax.set_xlabel("UMAP 1", fontsize=6.5); ax.tick_params(labelsize=6)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
if VERT:
    for ax in axes: ax.set_ylabel("UMAP 2", fontsize=6.5)
    axes[0].set_xlabel(""); axes[0].tick_params(labelbottom=True)
    cb = fig.colorbar(sc, ax=axes, orientation="horizontal", fraction=0.04, pad=0.02, shrink=0.8)
else:
    axes[0].set_ylabel("UMAP 2", fontsize=6.5)
    cax = fig.add_axes([(0.92 + 2 * aw_in) / W, (0.30 + 0.15 * ah_in) / H, 0.07 / W, 0.7 * ah_in / H]); cb = fig.colorbar(sc, cax=cax)
cb.set_label(r"$\mathsf{HTR2C}$ (log-normalized)", fontsize=6); cb.ax.tick_params(labelsize=6)   # R24 (R-L2-42, 2026-12-10): gene symbol in italics (Arial-mapped mathtext)
for ax in axes: ax.set_xlim(*XL); ax.set_ylim(*YL); ax.set_aspect("equal")   # the embedding is not stretched to the cell (2026-09-25)
figprov.save_figure(fig, OUT, inputs=[SRC], script=__file__, note=f"Fig 1B redrawn locally: FCtx1/FCtx2 UMAP colored by HTR2C; figsize={FS}", savefig_kwargs={"bbox_inches": None, "dpi": 600})
print(d.groupby("sample").apply(lambda x: pd.Series({"n": len(x), "HTR2C_pos_pct": 100 * (x.HTR2C > 0).mean()})))
