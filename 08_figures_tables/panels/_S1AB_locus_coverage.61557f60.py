#!/usr/bin/env python3
"""Figure S1 A and B: long-read coverage of the DMD locus per nucleus, by cell type and by DP140 call.

Replaces the Millefy renderings, which required per-cell bigwig files on a host that is unavailable and
which labelled the cells from an annotation baked into the bigwig filenames rather than the one the rest
of the paper uses (DATA_CONTRACT C1). Coverage is recomputed from this study's own alignments
(N_fctx_ont/server_scripts/ont_locus_coverage.py) over both long-read platforms of FCtx1, and the cell
types come from 09_FCtx1_meta_full.csv.

Each panel shows the mean coverage per group across the locus, which is what the original average tracks
carried, above a heat map of the individual nuclei ordered by group. The gene models of the three
isoforms are drawn underneath from the RefSeq GTF, with the diagnostic first exons marked.
"""
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
import os, sys, csv, argparse, collections
import numpy as np
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
ROOT = (os.environ["DMD_ROOT"]); N = f"{ROOT}/Analysis/2026-09-03_full_reaudit/N_fctx_ont"
ap = argparse.ArgumentParser(); ap.add_argument("--panel", default="both"); ap.add_argument("--figsize", nargs=2, type=float); ap.add_argument("--out")
A_ = ap.parse_args(); FS = tuple(A_.figsize) if A_.figsize else cell(3, 1)
figprov.apply_arial()
from _pfmt import arial_mathtext; arial_mathtext()   # R24 (R-L2-42, 2026-12-10): mathtext mapped to Arial, for italic gene symbols
d = np.load(f"{N}/data/FCtx1_locus_coverage.npz", allow_pickle=True)
bc = list(d["barcodes"]); bins = d["bins"]; cov = d["cov"].astype(float)
meta = list(csv.DictReader(open(f"{ROOT}/Analysis/2026-06-12_server_analysis/fctx_results/09_FCtx1_meta_full.csv")))
ct = {r[""].split("-")[0]: r["celltype"] for r in meta}
# R24 (R-L2-46, 2026-12-10): class names as in the composition panel (Supplementary Fig. 3b) and the
# annotation: "Excitatory neuron", "Inhibitory neuron", "Oligodendrocytes" (were "Excitatory",
# "Inhibitory", "Oligodendrocyte")
COARSE = {"Ex_Neuron_L23": "Excitatory neuron", "Ex_Neuron_L4": "Excitatory neuron", "Ex_Neuron_L56": "Excitatory neuron",
          "In_Neuron_PVALB": "Inhibitory neuron", "In_Neuron_SST": "Inhibitory neuron", "In_Neuron_VIP": "Inhibitory neuron",
          "In_Neuron_LAMP5": "Inhibitory neuron", "In_Neuron_ID2": "Inhibitory neuron", "Astrocyte": "Astrocyte",
          "Oligodendrocytes": "Oligodendrocytes", "OPC": "OPC", "Microglia": "Microglia"}
grp_ct = [COARSE.get(ct.get(b, ""), "Vascular/meningeal") for b in bc]
dp = {l.strip() for l in open(f"{N}/fctx1_input/barcodes_Dp140_FCtx1.txt") if l.strip()}
grp_dp = ["Dp140+" if b in dp else "Dp140−" for b in bc]
ORDER_CT = ["Excitatory neuron", "Inhibitory neuron", "Astrocyte", "Oligodendrocytes", "OPC", "Microglia", "Vascular/meningeal"]
COL = dict(zip(ORDER_CT, ["#1f4e79", "#8e44ad", "#16a085", "#e08a1e", "#f3b95f", "#7f8c8d", "#5d8aa8"]))   # Figure 1A class colours, OPC a lighter shade of the oligodendrocyte orange (r4 PD-r4-405)   # oligodendrocyte blue, OPC orange, vascular grey (no two greys), 2026-09-25
COL.update({"Dp140+": "#c0392b", "Dp140−": "#95a5a6"})
# RefSeq models for the three isoforms
EX = collections.defaultdict(list)
for l in open(f"{N}/fctx1_input/DMD.gtf"):
    f = l.rstrip("\n").split("\t")
    if len(f) > 8 and f[2] == "exon":
        tx = f[8].split('transcript_id "')[1].split('"')[0]
        EX[tx].append((int(f[3]), int(f[4])))
TX = [("NM_000109.4", "Dp427", 33339259), ("NM_004020.4", "Dp140", 32155371), ("NM_004015.3", "Dp71", 31266810)]

def draw(groups, order, stem, title, note):
    idx = [i for g in order for i in np.argsort([g != x for x in groups]) if groups[i] == g]
    idx = []
    for g in order:
        idx += [i for i, x in enumerate(groups) if x == g]
    fig = plt.figure(figsize=FS, constrained_layout=True)
    gs = fig.add_gridspec(3, 1, height_ratios=[1.4, 2.9, 1.7], hspace=0.05)   # gene-model row: its cell also holds the x label, so the axis itself needs this share (2026-09-25)
    x = (bins - bins[0]) / 1e6
    O1 = int(bins[0]) + 1   # 1-based position of the first base of the first bin (bins are pysam 0-based starts; Methods: 1-based, inclusive) (r4 N14, 2026-09-27)
    # mean coverage per group
    ax = fig.add_subplot(gs[0])
    MINN = 25   # a mean over fewer nuclei than this is one or two molecules and would dominate the axis
    for g in order:
        m = np.array([i for i, v in enumerate(groups) if v == g])
        if len(m) < MINN: continue
        ax.plot(x, cov[m].mean(0), lw=0.7, color=COL[g], label=f"{g} ({len(m):,})")
    ax.set_xlim(x[0], x[-1]); ax.set_ylabel("mean reads\nper nucleus", fontsize=6.5)
    ax.set_ylim(0, ax.get_ylim()[1] * 1.05)
    ax.tick_params(labelsize=6, labelbottom=False); ax.set_title(title, fontsize=7)
    # the key sits under the gene models, outside every axis (2026-09-25: inside the track it covered the peaks)
    fig.legend(fontsize=6, frameon=False, ncol=len(order), loc="outside lower center",
               handlelength=1.0, columnspacing=1.0, borderaxespad=0.0)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    # per-nucleus heat map
    ax = fig.add_subplot(gs[1])
    M = cov[idx]
    ax.imshow(np.minimum(M, 3), aspect="auto", cmap=LinearSegmentedColormap.from_list("b", ["white", "#2c3e50"]),
              extent=[x[0], x[-1], len(idx), 0], interpolation="nearest", vmin=0, vmax=3)
    y0 = 0
    for k, g in enumerate(order):
        n = sum(1 for v in groups if v == g)
        if not n:
            continue
        ax.add_patch(plt.Rectangle((x[0] - 0.035, y0), 0.03, n, color=COL[g], clip_on=False))
        if k % 2:                                  # faint alternating band behind the block
            ax.add_patch(plt.Rectangle((x[0], y0), x[-1] - x[0], n, color=COL[g],
                                       alpha=0.055, lw=0, zorder=0))
        y0 += n
        if y0 < len(idx):                          # boundary between one class and the next
            ax.axhline(y0, color="#7f8c8d", lw=0.5, zorder=3)
    ax.set_ylabel(f"nuclei\n(n={len(idx):,})", fontsize=6.5, labelpad=10)   # two lines: one line ran into the track above (r4 N39, 2026-09-27)
    ax.set_yticks([]); ax.tick_params(labelsize=6, labelbottom=False)
    # gene models
    ax = fig.add_subplot(gs[2])
    for k, (tx, name, first) in enumerate(TX):
        ex = sorted(EX[tx]); y = -k
        ax.plot([(min(e[0] for e in ex) - O1) / 1e6, (max(e[1] for e in ex) - O1) / 1e6], [y, y], lw=0.4, color="#888")
        for a, b in ex:
            ax.add_patch(plt.Rectangle(((a - O1) / 1e6, y - 0.28), max((b - a + 1) / 1e6, 0.004), 0.56, color="#34495e", lw=0))
        ax.plot((first - O1) / 1e6, y, marker="v", ms=3, color="#c0392b", clip_on=False)
        ax.text((first - O1) / 1e6 + 0.025, y - 0.06, name, fontsize=6, va="center")   # beside its own first exon: stacked at the right edge the three names overlapped (2026-09-25)
    ax.set_xlim(x[0], x[-1]); ax.set_ylim(-2.45, 0.45); ax.set_yticks([])
    ax.set_xlabel(f"chrX position (Mb from {O1:,}, hg38, 1-based)", fontsize=6.5); ax.tick_params(labelsize=6)
    for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
    figprov.save_figure(fig, A_.out or f"{ROOT}/Manuscript/Figures/figures_for_final/SupFig01/{stem}",
                        inputs=[f"{N}/data/FCtx1_locus_coverage.npz"], script=__file__,
                        savefig_kwargs={"bbox_inches": None, "dpi": 600}, note=f"{note}; figsize={FS}")
    plt.close(fig)

if A_.panel in ("A", "both"):
    draw(grp_ct, ORDER_CT, "sfig1a_dmd_coverage_by_celltype",
         r"$\mathit{DMD}$-locus coverage by class (FCtx1)", "S1A locus coverage per nucleus, grouped by class")   # R24 (R-L2-42, R-L2-46): italic gene symbol; the groups are classes
if A_.panel in ("B", "both"):
    draw(grp_dp, ["Dp140+", "Dp140−"], "sfig1b_dmd_coverage_by_dp140",
         "The same nuclei split by the Dp140 first-exon call", "S1B locus coverage per nucleus, split by DP140 call")
print("panels written")
