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
        _anchor.append((cx, cy, len(m)))
        _labels.append((NAME[g], cx + r * dx / n, cy + r * dy / n))
    ax.set_title(f"Cell identity ({WHAT})", fontsize=7)
    # R24 (R-L2-23, 2026-12-10): the labels sat on white boxes over the points, and in
    # Fig. 1a "Excitatory" sat on the interneuron cluster below its own class. Fig. 1a and 1d
    # take fixed positions off the points (LABEL_AT below). Any other dataset is placed by search: over a grid of positions inside the frame, a label box that
    # covers no plotted point, meets no label already placed, and has a point of its own class
    # nearer than any point of another class; among those, the one closest to its own class.
    # A label sits 1.5 to 3 pt from its class; one that cannot is joined to the nearest point of
    # its class by a short leader line that crosses at most two stray points of another class. The class
    # is its main body, the points within 16% of the frame of its densest bin. Largest class first. This supersedes the R22 (R-L2-50) nudge.
    ax.set_aspect("equal", adjustable="box")
    if A_.dataset == "fctx":
        # R24 (R-L2-37): the 255-nucleus embedding is wider than tall, so equal aspect leaves
        # the plot shorter than its cell; pin it to the top so the title sits on the line of
        # the neighbouring panel titles (Fig. 1d, 1e against 1f)
        ax.set_anchor("N")
    fig.canvas.draw()
    _r = fig.canvas.get_renderer(); _fr = ax.get_window_extent(_r)
    _P = ax.transData.transform(np.column_stack([xs, ys]))
    _cls = sorted(set(grp)); _own = np.array([_cls.index(v) for v in grp])
    _pt = fig.dpi / 72.0   # display px per point
    _gxs = np.arange(_fr.x0 + 4, _fr.x1 - 4, 1.5 * _pt); _gys = np.arange(_fr.y0 + 4, _fr.y1 - 4, 1.5 * _pt)
    _done = []
    # Fig. 1a and 1d: positions chosen by eye on the rendered panel (data units), each checked
    # by the count printed below (points under the label box must be 0). A third value is the
    # point of the class that a leader line joins, or None for a label set right beside its class.
    LABEL_AT = {
        ("fctx_all", True): {"Excitatory": (6.0, -19.6, (1.0, -10.9)), "Inhibitory": (-5.6, 14.6, (-3.9, 7.9)),
                             "Microglia": (-10.6, 10.3, None), "Astrocyte": (2.0, 16.8, None),
                             "Vascular": (10.6, 9.4, None), "Oligo / OPC": (-9.6, 0.9, None)},
        # R24b (W-B-07, 2026-12-10): "0 NP-like" moved 0.9 units left and 0.2 down ((-1.7, -4.0) -> (-2.6, -4.2)); its box abutted the leftmost red points (0.5 left alone left a 0 pt gap at the top-right corner)
        ("fctx", False): {"0": (-2.6, -4.2, None), "1": (5.6, 4.3, None), "2": (-2.2, 6.9, None),
                          "3": (-10.1, -1.3, None), "4": (3.5, 9.0, None)},
    }.get((A_.dataset, A_.coarse))
    if LABEL_AT:
        _placed = []
        for _i, _g in enumerate(_cls):
            _x, _y, _to = LABEL_AT[_g]
            _nm = "Oligo /\nOPC" if NAME[_g] == "Oligo / OPC" else NAME[_g]   # two lines: one line does not fit beside its cluster
            if _to:
                _t = ax.annotate(_nm, xy=_to, xytext=(_x, _y), fontsize=6, ha="center", va="center", zorder=5,
                                 arrowprops=dict(arrowstyle="-", lw=0.4, color="#4d4d4d", shrinkA=1, shrinkB=0.5))
            else:
                _t = ax.text(_x, _y, _nm, fontsize=6, ha="center", va="center", zorder=5, linespacing=1.0)
            _placed.append((NAME[_g], _t))
        fig.canvas.draw()   # annotation text is positioned at draw time
        for _nm0, _t in _placed:
            _bb = matplotlib.text.Text.get_window_extent(_t, _r)   # the text alone, without its leader line
            _n = int(np.sum((_P[:, 0] > _bb.x0 - _pt) & (_P[:, 0] < _bb.x1 + _pt) & (_P[:, 1] > _bb.y0 - _pt) & (_P[:, 1] < _bb.y1 + _pt)))
            print(f"    label {_nm0!r}: {_n} points within 1 pt of its box; margins to the frame (left, right, bottom, top) "
                  f"{(_bb.x0 - _fr.x0) / _pt:.1f}, {(_fr.x1 - _bb.x1) / _pt:.1f}, {(_bb.y0 - _fr.y0) / _pt:.1f}, {(_fr.y1 - _bb.y1) / _pt:.1f} pt")
    for _i in ([] if LABEL_AT else sorted(range(len(_labels)), key=lambda k: -_anchor[k][2])):
        _txt = _labels[_i][0]
        _t = ax.text(0, 0, _txt, fontsize=6, ha="center", va="center"); _bb = _t.get_window_extent(_r); _t.remove()
        _w, _h = _bb.width + 2 * _pt, _bb.height + 1.5 * _pt
        _mine, _them = _P[_own == _i], _P[_own != _i]
        # the label names the main body of its class (around its densest bin), not an outlying
        # cluster or a stray point of the same class
        _A = np.array(ax.transData.transform((_anchor[_i][0], _anchor[_i][1])))
        _mine = _mine[np.hypot(*(_mine - _A).T) < 0.16 * (_fr.width + _fr.height) / 2]
        _best = None
        for _px in _gxs:
            bx0, bx1 = _px - _w / 2, _px + _w / 2
            if bx0 < _fr.x0 + 2 or bx1 > _fr.x1 - 2:
                continue
            _colx = _P[(_P[:, 0] > bx0) & (_P[:, 0] < bx1)]
            for _py in _gys:
                by0, by1 = _py - _h / 2, _py + _h / 2
                if by0 < _fr.y0 + 2 or by1 > _fr.y1 - 2:
                    continue
                if np.any((_colx[:, 1] > by0) & (_colx[:, 1] < by1)):
                    continue
                if any(not (bx1 < o[0] or bx0 > o[1] or by1 < o[2] or by0 > o[3]) for o in _done):
                    continue
                def _gap(Q):
                    ddx = np.maximum(np.maximum(bx0 - Q[:, 0], Q[:, 0] - bx1), 0)
                    ddy = np.maximum(np.maximum(by0 - Q[:, 1], Q[:, 1] - by1), 0)
                    d = np.hypot(ddx, ddy); k = int(np.argmin(d)); return d[k], Q[k]
                gm, qm = _gap(_mine)
                if gm < 1.5 * _pt:
                    continue   # keep a clear margin between the label and the points
                go = _gap(_them)[0] if len(_them) else np.inf
                if gm <= 3 * _pt and go > gm + 1.5 * _pt:
                    _c, _lead = gm, False          # next to its own class, nothing else nearer
                else:
                    # needs a leader line, which must not pass over a point of another class
                    _seg = np.linspace(0, 1, 30)[:, None] * (qm - np.array([_px, _py])) + np.array([_px, _py])
                    _seg = _seg[~((_seg[:, 0] >= bx0) & (_seg[:, 0] <= bx1) & (_seg[:, 1] >= by0) & (_seg[:, 1] <= by1))]
                    _o = _them[(_them[:, 0] > min(_px, qm[0]) - 3 * _pt) & (_them[:, 0] < max(_px, qm[0]) + 3 * _pt)
                               & (_them[:, 1] > min(_py, qm[1]) - 3 * _pt) & (_them[:, 1] < max(_py, qm[1]) + 3 * _pt)]
                    _nx = int(np.sum((((_o[:, None, :] - _seg[None, :, :]) ** 2).sum(-1) < (1.2 * _pt) ** 2).any(1))) if len(_seg) and len(_o) else 0
                    if _nx > 2:
                        continue   # a stray point or two of another class may lie on the line, no more
                    _c, _lead = gm + 4 * _pt + 2 * _pt * _nx, True
                if _best is None or _c < _best[0]:
                    _best = (_c, _px, _py, qm, (bx0, bx1, by0, by1), _lead, gm)
        print(f"    label {_txt!r}: " + ("no free spot, kept at its class" if _best is None else f"gap {_best[6] / _pt:.1f} pt to its class" + (", leader line" if _best[5] else "")))
        if _best is None:   # not reached for Fig. 1a, 1d
            ax.text(_anchor[_i][0], _anchor[_i][1], _txt, fontsize=6, ha="center", va="center", zorder=5)
            continue
        _xy = ax.transData.inverted().transform((_best[1], _best[2]))
        if _best[5]:
            _q = ax.transData.inverted().transform(_best[3])
            ax.annotate(_txt, xy=tuple(_q), xytext=tuple(_xy), fontsize=6, ha="center", va="center", zorder=5,
                        arrowprops=dict(arrowstyle="-", lw=0.4, color="#4d4d4d", shrinkA=1, shrinkB=1))
        else:
            ax.text(_xy[0], _xy[1], _txt, fontsize=6, ha="center", va="center", zorder=5)
        _done.append(_best[4])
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
if A_.dataset == "fctx":
    ax.set_anchor("N")   # R24 (R-L2-37): both panels of the Fig. 1d/1e pair, so they stay alike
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
