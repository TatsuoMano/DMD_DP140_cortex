#!/usr/bin/env python3
"""Paired UMAPs: cell identity on the left, DP140 detection on the right.

A single UMAP carrying both encodings at once -- colour for the cluster and a ring
for the DP140 call -- is what makes the current panels hard to read. Splitting the
two encodings across two panels of the same embedding lets each be read on its own.

    --dataset fctx      the 255 deep-layer nuclei of both donors (Figure 1D)
    --dataset fctx_all  all 15,130 cortical nuclei of both donors (Figure S2)
    --dataset organoid  the 13,292 organoid cells of the D84-excluded reanalysis (Figure 2E;
                        28126_D84 removed as non-telencephalic, 2026-12-08)
    --panel   identity | dp140
"""
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell
import csv, os, sys, argparse, collections
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.expanduser("~/bin"))
import figprov

ROOT = (os.environ["DMD_ROOT"])
N = f"{ROOT}/Analysis/2026-09-03_full_reaudit/N_fctx_ont"
L = f"{ROOT}/Analysis/2026-09-03_full_reaudit/L_panel_data/data"
# organoid only: the D84-excluded reanalysis (2026-12-08). fctx and fctx_all keep reading L.
ORG = f"{ROOT}/Analysis/2026-12-07_organoid_D84_regional/F2_noD84"
GREY, RED = "#d9dde1", "#c0392b"

ap = argparse.ArgumentParser()
ap.add_argument("--dataset", choices=["fctx", "fctx_all", "organoid"], required=True)
ap.add_argument("--coarse", action="store_true",
                help="group the 16 cortical types into broad classes, which is what fits "
                     "an in-plot label at half column width")
ap.add_argument("--panel", choices=["identity", "dp140"], required=True)
ap.add_argument("--figsize", nargs=2, type=float, default=cell(1, 1))
ap.add_argument("--out", required=True)
ap.add_argument("--axes-rect", nargs=4, type=float,
                help="left bottom width height; set it to align the axes frame with the paired panel")
A_ = ap.parse_args()
FS = tuple(A_.figsize)


def load_fctx():
    src = f"{N}/data/subcluster/FCtx_L56_subclusters.csv"
    rows = list(csv.DictReader(open(src)))
    # The number is part of the in-plot label because the text names these
    # sub-clusters by number ("sub-clusters 0 and 2"), which a name-only panel
    # gives the reader no way to follow.
    NAME = {"0": "0 NP-like", "1": "1 CT-like", "2": "2 IT-like",
            "3": "3 other", "4": "4 ET-like"}
    COL = {"0": "#c0392b", "1": "#3b6db5", "2": "#e08a1e", "3": "#7f8c8d", "4": "#8e44ad"}
    # same rule as the rest of Figure 1: a first-exon call whose barcode matched exactly
    SRC = {"FCtx1": "data/FCtx1_combined/FCtx1_ONT_cells.tsv",
           "FCtx2": "data/FCtx2_combined/FCtx2_ONT_cells.tsv"}
    DP = {k: {x["cb"] for x in csv.DictReader(open(f"{N}/{v}"), delimiter="\t")
              if x["DP140_pos"] == "1" and int(x["exact_barcode_reads"]) > 0}
          for k, v in SRC.items()}
    xs = np.array([float(r["sub_UMAP_1"]) for r in rows])
    ys = np.array([float(r["sub_UMAP_2"]) for r in rows])
    grp = [r["seurat_clusters"] for r in rows]
    pos = np.array([r["cell"].split("-")[0] in DP[r["sample"]] for r in rows])
    return xs, ys, grp, pos, NAME, COL, 5, src, "L5/6 nuclei, both donors"



def load_fctx_all():
    """Every cortical nucleus of both donors, not only the deep layer."""
    src = f"{L}/fctx_umap_htr2c.csv"
    rows = list(csv.DictReader(open(src)))
    SRC = {"FCtx1": "data/FCtx1_combined/FCtx1_ONT_cells.tsv",
           "FCtx2": "data/FCtx2_combined/FCtx2_ONT_cells.tsv"}
    DP = {k: {x["cb"] for x in csv.DictReader(open(f"{N}/{v}"), delimiter="\t")
              if x["DP140_pos"] == "1" and int(x["exact_barcode_reads"]) > 0}
          for k, v in SRC.items()}
    xs = np.array([float(r["UMAP_1"]) for r in rows])
    ys = np.array([float(r["UMAP_2"]) for r in rows])
    grp = [r["celltype"] for r in rows]
    # the sample column of this table is "SeuratProject" for every row; the donor is the
    # suffix of the cell id
    pos = np.array([r["cell"].split("-")[0] in DP.get(r["cell"].split("-")[-1], set())
                    for r in rows])
    if A_.coarse:
        # Sixteen keyed entries do not fit beside a half-column panel, and several of the
        # types are bimodal in this embedding so an in-plot label names the wrong cluster.
        # Broad classes are unimodal enough to label in place, and the full sixteen stay in
        # the supplementary version of this panel.
        def broad(c):
            if c.startswith("Ex_Neuron"): return "Excitatory"
            if c.startswith("In_Neuron"): return "Inhibitory"
            if c in ("Astrocyte",): return "Astrocyte"
            if c in ("Oligodendrocytes", "OPC"): return "Oligo / OPC"
            if c in ("Microglia",): return "Microglia"
            return "Vascular"
        grp = [broad(g) for g in grp]
        # red is reserved for the DP140 call in the companion panel, so no class takes it
        COL = {"Excitatory": "#1f4e79", "Inhibitory": "#8e44ad", "Astrocyte": "#16a085",
               "Oligo / OPC": "#e08a1e", "Microglia": "#7f8c8d", "Vascular": "#5d8aa8"}
        NAME = {k: k for k in COL}
        return xs, ys, grp, pos, NAME, COL, 1.6, src, "all cortical nuclei"
    cats = sorted(set(grp))
    pal = ["#c0392b", "#3b6db5", "#16a085", "#e08a1e", "#8e44ad", "#7f8c8d", "#2c3e50",
           "#d35400", "#27ae60", "#2980b9", "#c39bd3", "#f1948a", "#5d6d7e", "#48c9b0",
           "#f5b041", "#85929e", "#a569bd"]
    COL = {c: pal[i % len(pal)] for i, c in enumerate(cats)}
    NAME = {c: c.replace("_", " ").replace("Neuron ", "") for c in cats}
    return xs, ys, grp, pos, NAME, COL, 1.6, src, "all cortical nuclei, both donors"


def load_organoid():
    src = f"{ORG}/organoid_umap_coords.csv"
    rows = list(csv.DictReader(open(src)))
    xs = np.array([float(r["UMAP_1"]) for r in rows])
    ys = np.array([float(r["UMAP_2"]) for r in rows])
    grp = [r["cell_category"] for r in rows]
    pos = np.array([str(r["DP140_label"]).strip().upper() in ("1", "TRUE", "DP140+", "YES")
                    for r in rows])
    cats = sorted({g for g in grp})
    pal = ["#c0392b", "#3b6db5", "#16a085", "#e08a1e", "#8e44ad", "#7f8c8d",
           "#2c3e50", "#d35400", "#27ae60", "#2980b9"]
    COL = {c: pal[i % len(pal)] for i, c in enumerate(cats)}
    NAME = {c: c.replace("_", " ") for c in cats}
    return xs, ys, grp, pos, NAME, COL, 1.6, src, "organoid cells"


LOAD = {"fctx": load_fctx, "fctx_all": load_fctx_all, "organoid": load_organoid}
xs, ys, grp, pos, NAME, COL, S, SRC, WHAT = LOAD[A_.dataset]()
figprov.apply_arial()
plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): tick labels take U+2212, which Arial carries
if A_.axes_rect:
    fig = plt.figure(figsize=FS); ax = fig.add_axes(A_.axes_rect)
else:
    fig, ax = plt.subplots(figsize=FS, constrained_layout=True)
px, py = 0.16 * (xs.max() - xs.min()), 0.16 * (ys.max() - ys.min())
ax.set_xlim(xs.min() - px, xs.max() + px); ax.set_ylim(ys.min() - py, ys.max() + py)
# rasterise only a cloud dense enough to bloat the vector file; 255 points stay vector
RAST = len(xs) > 2000

if A_.panel == "identity":
    ax.scatter(xs, ys, s=S, c=[COL[g] for g in grp], edgecolor="none", rasterized=RAST)
    gx, gy = xs.mean(), ys.mean(); _labels = []; _anchor = []
    for g in sorted(set(grp)):
        m = [i for i, v in enumerate(grp) if v == g]
        # The centroid of a class that sits in several places is in none of them: the
        # interneurons span five clusters and their mean landed on the oligodendrocytes.
        # Label the densest bin instead, which is always inside the class it names.
        hx, ex, ey = np.histogram2d(xs[m], ys[m], bins=18)
        bi, bj = np.unravel_index(np.argmax(hx), hx.shape)
        cx, cy = (ex[bi] + ex[bi + 1]) / 2, (ey[bj] + ey[bj + 1]) / 2
        dx, dy = cx - gx, cy - gy
        n = (dx * dx + dy * dy) ** 0.5 or 1.0
        # A push sized for five well-spaced clusters carries a label clean across a
        # neighbour when there are sixteen, and it then appears to name the wrong one.
        # Nudge only, once the embedding is crowded.
        r = (0.10 if len(set(grp)) <= 6 else 0.025) * (xs.max() - xs.min())
        _anchor.append((cx, cy))
        _labels.append(ax.text(cx + r * dx / n, cy + r * dy / n, NAME[g], fontsize=6, ha="center",
                va="center", bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.6)))
    ax.set_title(f"Cell identity ({WHAT})", fontsize=7)
    # R22 (R-L2-50, 2026-12-09): a label pushed outward from the centre of the embedding
    # crossed the y axis for a cluster at the edge (Microglia in Fig. 1a, "3 other" in 1d).
    # A label that leaves the axes frame or meets a label already placed is moved to the
    # first free spot around its own cluster (above, below, left, right, diagonals).
    ax.set_aspect("equal", adjustable="box"); fig.canvas.draw()
    _r = fig.canvas.get_renderer(); _fr = ax.get_window_extent(_r)
    _d = 0.07 * (xs.max() - xs.min())
    def _box(t):
        return t.get_window_extent(_r).expanded(1.0, 1.0).padded(2)   # text box plus its white pad
    def _ok(bb, done):
        if bb.x0 < _fr.x0 + 2 or bb.x1 > _fr.x1 - 2 or bb.y0 < _fr.y0 + 2 or bb.y1 > _fr.y1 - 2:
            return False
        return not any(bb.overlaps(o) for o in done)
    _done = []
    for _t, (_cx, _cy) in zip(_labels, _anchor):
        bb = _box(_t)
        if not _ok(bb, _done):
            for _ox, _oy in [(0, 1), (0, 1.6), (0, 2.2), (0, 3.0), (0, -1), (0, -1.6), (-1, 0), (1, 0),
                             (-1, 1), (1, 1), (-1, -1), (1, -1), (-1.6, 0), (1.6, 0)]:
                _t.set_position((_cx + _ox * _d, _cy + _oy * _d)); bb = _box(_t)
                if _ok(bb, _done):
                    break
        _done.append(bb)
else:
    ax.scatter(xs[~pos], ys[~pos], s=S, color=GREY, edgecolor="none", rasterized=RAST)
    # In a dense embedding an oversized positive marker merges across a thin cluster and
    # reads as if the whole cluster were positive. Keep the enlargement small where the
    # cloud is dense; only the 255-nucleus panel can afford a clearly bigger marker.
    # A positive marker much larger than the background covers the neighbours it sits
    # between and inflates the apparent rate. Keep the enlargement small. The dense
    # embedding gets a little more only because 69 points in 13,292 are otherwise invisible.
    ax.scatter(xs[pos], ys[pos], s=S * (1.25 if RAST else 1.35), color=RED,
               edgecolor="none", zorder=3, rasterized=RAST)
    # No "x of y": not every nucleus plotted was testable. In the organoid set the D89
    # sample carries no long-read data, so those cells cannot be positive by construction,
    # and a denominator here would imply they could. The legend gives the tested count.
    # The organoid data are whole cells, not nuclei; the human cortex panels keep "nuclei".
    UNIT = "cells" if A_.dataset == "organoid" else "nuclei"
    CALL = "Dp140 call" if A_.dataset == "organoid" else "Dp140 first-exon call"   # organoid: scISOrSeqR isoform tag
    ax.set_title(f"{CALL} ({int(pos.sum()):,} {UNIT})", fontsize=7)

# equal aspect: a UMAP carries distance in both axes, and the partner panel of a pair
# uses it too, so leaving it off here made the same embedding fill more of its frame
ax.set_aspect("equal", adjustable="box")
ax.set_xlabel("UMAP 1", fontsize=6.5); ax.set_ylabel("UMAP 2", fontsize=6.5)
ax.tick_params(labelsize=6)
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
_UNIT = "cells" if A_.dataset == "organoid" else "nuclei"   # organoid data are whole cells
figprov.save_figure(fig, A_.out, savefig_kwargs={"bbox_inches": None, "dpi": 600},
                    inputs=[SRC],
                    script=__file__,
                    note=(f"Paired UMAP, dataset={A_.dataset}, panel={A_.panel}. "
                          f"{int(pos.sum())} DP140+ of {len(pos)} {_UNIT}. figsize={FS}"))
print(f"{A_.dataset}/{A_.panel}: {int(pos.sum())} DP140+ of {len(pos)} {_UNIT}, "
      f"{len(set(grp))} groups")
for g in sorted(set(grp), key=lambda k: -np.mean(pos[[i for i, v in enumerate(grp) if v == k]])):
    m = [i for i, v in enumerate(grp) if v == g]
    print(f"    {g:22}{int(pos[m].sum()):5}/{len(m):<6}{100*pos[m].mean():6.1f}%")
