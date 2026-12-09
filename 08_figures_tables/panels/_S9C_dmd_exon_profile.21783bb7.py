#!/usr/bin/env python3
"""Figure S9C: the DMD isoform switch as an exon profile along the gene.

Same content as analysis_dmd_exon_profile.py, drawn to the composite grid: Arial,
6 pt floor, --figsize/--out contract, figprov provenance.

Exon-level RPKM from bulk tissue, not read coverage. Figure S1 uses "coverage" for
per-nucleus read coverage, so this panel says "mean exon RPKM" throughout.
"""
import argparse, os, pickle, sys
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
sys.path.insert(0, os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell

ROOT = (os.environ["DMD_ROOT"])
CACHE = f"{ROOT}/Analysis/2026-09-03_full_reaudit/E_brainspan_exon/prototype/dmd_exon_matrix.pkl"
OUT = f"{ROOT}/Manuscript/Figures/figures_for_final/Fig02/fig2_supp_BrainSpan_exon_profile"
DP140_START, DP71_START = 32173487, 31284926
PER = [("early fetal 8-12 pcw", 0, 12.5, "#c0392b"), ("mid fetal 13-18", 12.5, 18.5, "#e8845f"),
       ("late fetal 19-37", 18.5, 40, "#9aa5ad"), ("adult 21-40 yr", 1050, 3000, "#3b6db5")]

ap = argparse.ArgumentParser()
ap.add_argument("--figsize", nargs=2, type=float)
ap.add_argument("--out", default=None)
A_ = ap.parse_args()
FS = tuple(A_.figsize) if A_.figsize else cell(3, 2)
OUTP = A_.out or OUT

d = pickle.load(open(CACHE, "rb")); dmd, cols, M = d["dmd"], d["cols"], d["M"]
order = np.argsort(-dmd.start.values)                 # minus strand: 5' = highest coordinate
S, X = dmd.start.values[order], M[order]
r = np.arange(1, len(S) + 1); ctx = cols.ctx.values
R140 = int(np.where(S == DP140_START)[0][0]) + 1
R71 = int(np.where(S == DP71_START)[0][0]) + 1

figprov.apply_arial(); plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62)
from _pfmt import arial_mathtext; arial_mathtext()   # R24 (R-L2-42, 2026-12-10): mathtext mapped to Arial, for italic gene symbols
fig, axes = plt.subplots(2, 1, figsize=FS, sharex=True,
                         gridspec_kw=dict(height_ratios=[2.0, 1]), constrained_layout=True)
BANDS = [(0.5, R140 - 0.5, "#eaf0f7"), (R140 - 0.5, R71 - 0.5, "#fdeeea"), (R71 - 0.5, len(S) + 0.5, "#eef7ef")]
ax = axes[0]
for x0, x1, c in BANDS: ax.axvspan(x0, x1, color=c, zorder=0)
means = {}
for lab, a, b, c in PER:
    m = ((cols.pcw >= a) & (cols.pcw < b)).values & ctx
    means[lab] = X[:, m].mean(1)
    ax.plot(r, means[lab], lw=0.8, color=c, marker="o", ms=1.3, label=f"{lab.replace('-', '–')} (n={m.sum()})", zorder=3)
ax.set_ylim(0, 19.5)
ax.set_ylabel("mean exon RPKM", fontsize=6)
ax.legend(fontsize=6, frameon=False, loc="upper left", bbox_to_anchor=(0.03, 1.0), ncol=2, handlelength=1.1,   # right of the DP427-promoter rule (r4 N39, 2026-09-27)
          columnspacing=0.9, borderpad=0.1, labelspacing=0.25)
for x, l in [(R140, "Dp140 first exon (intron 44)"), (R71, "Dp71 first exon (intron 62)")]:   # first exons, not exon 1 of the union (author 2026-11-04)
    ax.axvline(x, color="#444", ls="--", lw=0.6, zorder=2)
    ax.text(x + 0.9, 19.0, l, fontsize=6, va="top")
ax.axvline(1, color="#444", ls="--", lw=0.6, zorder=2)
ax.text(1.5, 12.4, "cortical Dp427 first exon", fontsize=6, va="top")   # R24b (W-B-08, 2026-12-10): the dashed line is the first exon of the cortical Dp427 promoter, as the legend says
ax.text((1 + R140) / 2, 6.0, "upstream of the Dp140 first exon (Dp427 and Dp260 exons)", fontsize=6, ha="center", color="#3b6db5")   # the bands mark shared exon sets, not isoform-unique exons (2026-11-04)
ax.text((R140 + R71) / 2, 13.4, "shared by Dp427,\nDp260, and Dp140", fontsize=6, ha="center", color="#c0392b")   # two lines: on one line it reached both dashed rules
ax.text((R71 + len(S)) / 2, 16.0, "shared by all isoforms", fontsize=6, ha="center", color="#1e7e34")   # "downstream of the Dp71 first exon" dropped: no room between the peaks and the marker label; the marker names the first exon
ax.tick_params(labelsize=6)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)

ax = axes[1]
ef, ad = means["early fetal 8-12 pcw"], means["adult 21-40 yr"]
lr = np.log2((ef + 0.05) / (ad + 0.05))
for x0, x1, c in BANDS: ax.axvspan(x0, x1, color=c, zorder=0)
ax.axhline(0, color="#444", lw=0.6, zorder=2)
ax.bar(r, lr, color=np.where(lr > 0, "#c0392b", "#3b6db5"), width=0.85, zorder=3, linewidth=0)
for x in (1, R140, R71): ax.axvline(x, color="#444", ls="--", lw=0.6, zorder=2)
ax.set_ylim(-5.8, 4.6)
ax.set_ylabel("log2 early fetal/adult", fontsize=6)   # R22 (R-L2-71): the legend term
ax.set_xlabel(f"$\\mathit{{DMD}}$ union-exon index, 5′ to 3′ ({len(S)} annotation rows, even spacing)", fontsize=6)   # R24 (R-L2-42, 2026-12-10): gene symbol in italics (Arial-mapped mathtext)   # 94 union rows exceed the 79 Dp427 exons (author 2026-11-04)
ax.tick_params(labelsize=6)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
a, b = lr[:R140 - 1], lr[R140 - 1:R71 - 1]
print(f"5′ side {int((a<0).sum())}/{len(a)} lower in fetal (median {np.median(a):+.2f}); "
      f"DP140 region {int((b>0).sum())}/{len(b)} higher (median {np.median(b):+.2f})")   # printed, not drawn: in the panel it ran over the bars, and the legend carries the numbers (r4 N39, 2026-09-27)

figprov.save_figure(fig, OUTP, inputs=[CACHE], script=__file__,
                    note=f"Candidate S9C: DMD exon-level RPKM along the gene by developmental period, "
                         f"BrainSpan cortical samples; the early-fetal minus adult sign flips at the DP140 "
                         f"first exon; figsize={FS}",
                    savefig_kwargs={"bbox_inches": None})
print("min font 6 pt;", f"figsize={FS}")
