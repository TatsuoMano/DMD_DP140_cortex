#!/usr/bin/env python3
"""Figure 1 panels C-F: the layer gradient across donors and platforms, and the sub-structure of L5/6.

C  DP140 detection rate by cortical layer in each donor and on each long-read platform. Donor is
   colour, platform is shade, because the two axes mean different things: the donors are the
   biological replication and the platforms sequence the same 10x cDNA of each donor, so they test
   the platform and the calling pipeline rather than adding a biological observation.
D  Sub-clustering of the 255 Ex_Neuron_L56 nuclei of both donors, DP140+ nuclei ringed.
E  DP140 rate per sub-cluster on both platforms, with the near-projecting-like and
   intratelencephalic-like sub-clusters bracketed; those two are what the mouse Htr2c-defined
   cluster corresponds to.
F  Markers that define the sub-clusters, HTR2C among them but not required for the assignment.

Sources: N_fctx_ont/technology_comparison.json, N_fctx_ont/data/subcluster/FCtx_L56_subclusters.csv,
and the per-nucleus isoform calls of the four datasets.
"""
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
from _pfmt import pfmt, arial_mathtext; arial_mathtext()   # p values in the manuscript style, exponent form via Arial-mapped mathtext
import os, sys, csv, json, argparse, collections
import numpy as np
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
ROOT = (os.environ["DMD_ROOT"])
N = f"{ROOT}/Analysis/2026-09-03_full_reaudit/N_fctx_ont"
OUTD = f"{ROOT}/Manuscript/Figures/figures_for_final/Fig01"
ap = argparse.ArgumentParser(); ap.add_argument("--panel", default="all"); ap.add_argument("--figsize", nargs=2, type=float); ap.add_argument("--out")
A_ = ap.parse_args(); FS = tuple(A_.figsize) if A_.figsize else cell(1, 1)
figprov.apply_arial()
plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels
rows = json.load(open(f"{N}/technology_comparison.json"))
sub = list(csv.DictReader(open(f"{N}/data/subcluster/FCtx_L56_subclusters.csv")))
for r in sub: r["bc"] = r["cell"].split("-")[0]
SRC = {("FCtx1", "PacBio"): "data/FCtx1_PB/FCtx1_PB_cells.tsv", ("FCtx1", "ONT"): "data/FCtx1_combined/FCtx1_ONT_cells.tsv",
       ("FCtx2", "PacBio"): "data/FCtx2_PB/FCtx2_PB_cells.tsv", ("FCtx2", "ONT"): "data/FCtx2_combined/FCtx2_ONT_cells.tsv"}
DP = {k: {x["cb"] for x in csv.DictReader(open(f"{N}/{v}"), delimiter="\t")
          if x["DP140_pos"] == "1" and int(x["exact_barcode_reads"]) > 0} for k, v in SRC.items()}
CL = sorted(set(r["seurat_clusters"] for r in sub), key=int)
NAME = {"0": "NP-like", "1": "CT-like", "2": "IT-like", "3": "other", "4": "ET-like"}
SUBCOL = {"0": "#c0392b", "1": "#2e86c1", "2": "#e67e22", "3": "#95a5a6", "4": "#7b3fa0"}
def save(fig, stem, note, inputs):
    figprov.save_figure(fig, A_.out or f"{OUTD}/{stem}", inputs=inputs, script=__file__,
                        savefig_kwargs={"bbox_inches": None, "dpi": 600}, note=f"{note}; figsize={FS}")

# ---------------- C : layer x donor x platform ----------------
if A_.panel in ("C", "all"):
    fig, ax = plt.subplots(figsize=FS, constrained_layout=True)
    COL = {("FCtx1", "PacBio"): "#e8a39a", ("FCtx1", "ONT"): "#c0392b",
           ("FCtx2", "PacBio"): "#a9c0e0", ("FCtx2", "ONT"): "#3b6db5"}
    x = np.arange(3); w = 0.2
    for i, r in enumerate(rows):
        k = (r["sample"], r["tech"])
        ax.bar(x + (i - 1.5) * w, [r["L23"], r["L4"], r["L56"]], w, color=COL[k], edgecolor="black", lw=0.3,
               label=f"{r['sample']} {'Nanopore' if r['tech']=='ONT' else 'PacBio'}")
    ax.set_xticks(x); ax.set_xticklabels(["L2/3", "L4", "L5/6"], fontsize=6.5)
    ax.set_ylabel("Dp140+ nuclei (%)", fontsize=6.5); ax.tick_params(labelsize=6)
    ax.set_title("Dp140 detection by cortical layer", fontsize=7)
    ax.legend(fontsize=6, frameon=False, loc="upper left", handlelength=0.9, labelspacing=0.2, borderaxespad=0.15, ncol=2, columnspacing=0.8)   # two columns, one per donor: in one column the key ran into the annotation (r4 N39, 2026-09-27)
    ax.set_ylim(0, 32); ax.set_yticks([0, 5, 10, 15, 20])          # a band above the tallest bar for the key and the annotation
    ax.text(0.98, 0.83, f"OR 1.80 / layer step\n(donor-adjusted, Nanopore)\n{pfmt(3.5e-12)}",
            transform=ax.transAxes, ha="right", va="top", fontsize=6)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    save(fig, "fig1c_layer_by_donor_platform", "Fig 1C DP140 by layer, donor and platform", [f"{N}/technology_comparison.json"])
    plt.close(fig)

# ---------------- D : sub-cluster UMAP ----------------
if A_.panel in ("D", "all"):
    fig, ax = plt.subplots(figsize=FS, constrained_layout=True)
    xs = np.array([float(r["sub_UMAP_1"]) for r in sub]); ys = np.array([float(r["sub_UMAP_2"]) for r in sub])
    cols = [SUBCOL[r["seurat_clusters"]] for r in sub]
    ax.scatter(xs, ys, s=7, c=cols, edgecolor="none")
    dp = np.array([r["bc"] in DP[(r["sample"], "ONT")] for r in sub])
    ax.scatter(xs[dp], ys[dp], s=22, facecolor="none", edgecolor="black", lw=0.5, label=f"Dp140+ ({dp.sum()})")
    # Put each cluster name outside its own cloud: pushed from the centre of the
    # embedding through the cluster centroid, so it sits in the empty ring around the data
    # rather than on the points it names.
    gx, gy = xs.mean(), ys.mean()
    for c in CL:
        m = [i for i, r in enumerate(sub) if r["seurat_clusters"] == c]
        cx, cy = xs[m].mean(), ys[m].mean()
        dx, dy = cx - gx, cy - gy
        n = (dx * dx + dy * dy) ** 0.5 or 1.0
        r = 0.55 * (xs.max() - xs.min()) * 0.10
        ax.text(cx + r * dx / n, cy + r * dy / n, NAME[c], fontsize=6, ha="center",
                va="center", bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.6))
    px, py = 0.16 * (xs.max() - xs.min()), 0.16 * (ys.max() - ys.min())
    ax.set_xlim(xs.min() - px, xs.max() + px); ax.set_ylim(ys.min() - py, ys.max() + py)
    ax.set_xlabel("UMAP 1", fontsize=6.5); ax.set_ylabel("UMAP 2", fontsize=6.5); ax.tick_params(labelsize=6)
    ax.set_title(f"L5/6 nuclei re-clustered\n(n={len(sub)}, both donors)", fontsize=7)
    ax.legend(fontsize=6, frameon=False, loc="upper left", handletextpad=0.2, borderaxespad=0.15)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    save(fig, "fig1d_l56_subcluster_umap", "Fig 1D deep-layer sub-cluster UMAP", [f"{N}/data/subcluster/FCtx_L56_subclusters.csv"])
    plt.close(fig)

# ---------------- E : DP140 per sub-cluster ----------------
if A_.panel in ("E", "all"):
    fig, ax = plt.subplots(figsize=FS, constrained_layout=True)
    x = np.arange(len(CL)); w = 0.36
    for j, tech in enumerate(["PacBio", "ONT"]):
        v = []
        for c in CL:
            cs = [r for r in sub if r["seurat_clusters"] == c]
            v.append(100 * sum(1 for r in cs if r["bc"] in DP[(r["sample"], tech)]) / len(cs))
        ax.bar(x + (j - 0.5) * w, v, w, color=["#bdc3c7", "#34495e"][j], edgecolor="black", lw=0.3,
               label="Nanopore" if tech == "ONT" else "PacBio")
    # R22 (R-L2-07, 2026-12-09): the bracket "NP-like + IT-like" ran from bar 0 across bar 1
    # (CT-like) to bar 2, so it read as covering CT-like too. Dropped; the tested grouping is
    # named in the annotation at the top right and the bars carry their names.
    ax.set_xticks(x); ax.set_xticklabels([f"{c}\n{NAME[c]}" for c in CL], fontsize=6)
    ax.set_ylim(0, 44); ax.set_ylabel("Dp140+ nuclei (%)", fontsize=6.5); ax.tick_params(labelsize=6)
    ax.set_title("Dp140 detection per sub-cluster", fontsize=7)   # description, not the reading
    ax.legend(fontsize=6, frameon=False, loc="upper left", handlelength=0.9, borderaxespad=0.15, ncol=2, columnspacing=0.8)
    ax.text(0.97, 0.97, f"NP+IT vs rest\nOR 4.06, {pfmt(8.2e-4)}", transform=ax.transAxes, fontsize=6,
            ha="right", va="top")
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    save(fig, "fig1e_dp140_by_subcluster", "Fig 1E DP140 rate per deep-layer sub-cluster", [f"{N}/data/subcluster/FCtx_L56_subclusters.csv"])
    plt.close(fig)

# ---------------- F : sub-cluster markers ----------------
if A_.panel in ("F", "all"):
    FSF = tuple(A_.figsize) if A_.figsize else cell(2, 1)
    GENES = ["TSHZ2", "HTR2C", "FEZF2", "SYT6", "RORB", "THEMIS", "POSTN"]
    GENES = [g for g in GENES if f"g_{g}" in sub[0]]
    # r4 PD-r4-411: fixed rectangles, so the size key and the new colour bar share the column right of the plot
    fig = plt.figure(figsize=FSF); ax = fig.add_axes([0.085, 0.15, 0.735, 0.72])
    cmap = LinearSegmentedColormap.from_list("v", ["#efefef", "#2c3e50"])
    pts = []
    for i, c in enumerate(CL):
        cs = [r for r in sub if r["seurat_clusters"] == c]
        for j, g in enumerate(GENES):
            v = np.array([float(r[f"g_{g}"] or 0) for r in cs])
            pts.append((j, i, 100 * (v > 0).mean(), v[v > 0].mean() if (v > 0).any() else 0))
    mx = max(p[3] for p in pts) or 1
    # R24 (R-L2-08, 2026-12-10): a cell with no expressing nucleus drew a 1-pt² dot (size = % / 100 * 40 + 1),
    # so "no SYT6 in sub-cluster 4" showed a dot. Cells at 0% are now left empty.
    pts_d = [p for p in pts if p[2] > 0]
    sc = ax.scatter([p[0] for p in pts_d], [p[1] for p in pts_d], s=[p[2] / 100 * 40 + 1 for p in pts_d],
                    c=[p[3] for p in pts_d], cmap=cmap, vmin=0, vmax=mx, edgecolor="black", lw=0.25)   # same colours, in expression units
    print("    dot plot cells at 0% (not drawn):", [(GENES[p[0]], CL[p[1]]) for p in pts if p[2] == 0])
    ax.set_xticks(range(len(GENES))); ax.set_xticklabels(GENES, rotation=0, fontsize=6, style="italic")
    ax.set_yticks(range(len(CL))); ax.set_yticklabels([f"{c} {NAME[c]}" for c in CL], fontsize=6)
    ax.set_xlim(-0.6, len(GENES) - 0.4); ax.set_ylim(-0.6, len(CL) - 0.4); ax.tick_params(length=2, pad=1)
    ax.set_title("Sub-cluster markers", fontsize=7)
    for p_ in (25, 50, 75): ax.scatter([], [], s=p_ / 100 * 40 + 1, c="#555", edgecolor="none", label=f"{p_}%")
    ax.legend(title="% expressing", fontsize=6, title_fontsize=6, frameon=False,
              loc="upper left", bbox_to_anchor=(0.845, 0.93), bbox_transform=fig.transFigure, handletextpad=0.3, labelspacing=0.4, borderaxespad=0)
    _cax = fig.add_axes([0.855, 0.15, 0.012, 0.30]); _cb = fig.colorbar(sc, cax=_cax)
    _cb.set_label("mean expression\n(log-normalized,\npositive nuclei)", fontsize=6); _cb.ax.tick_params(labelsize=6, length=2)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    save(fig, "fig1f_subcluster_markers", "Fig 1F markers defining the deep-layer sub-clusters", [f"{N}/data/subcluster/FCtx_L56_subclusters.csv"])
    plt.close(fig)
print("panels written")
