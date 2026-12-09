#!/usr/bin/env python3
"""Figure S1 panel: the DP140 first exon in its locus context, and up close.

Two rows. The top row places the exon: the three cortical transcripts drawn to
scale across the 2.2 Mb locus with their exon models, the DP140 first exon marked
and the 12 kb zoom window shaded. The bottom row is the zoom itself, binned at
25 bp, which is the resolution at which a 99 bp exon is more than one bin.

The context row exists because the zoom alone does not say what it is looking at.
The nearest DP427 exons are 61 kb (exon 44) and 187 kb (exon 45) away, so they
cannot share an axis with a 99 bp feature: at a scale that holds them the exon is
0.04% of the width. Hence the two rows rather than one wider window.

CLI: --figsize W H --out stem (figure-composite contract).
"""
import argparse, os, sys
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.patches; import matplotlib.pyplot as plt
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _cell import cell

ROOT = (os.environ["DMD_ROOT"])
D = f"{ROOT}/Analysis/2026-09-03_full_reaudit/N_fctx_ont/data/coverage_by_dataset"
OUT = f"{ROOT}/Manuscript/Figures/figures_for_final/SupFig01/sfig1e_dp140_zoom"
EX = (32155370, 32155469)          # DP140 unique first exon, hg38
EXONS = f"{ROOT}/Manuscript/Figures/figures_for_final/_data/dmd_refseq_exons.json"
# the flanking DP427 exons, measured from the same RefSeq models
FLANK = {"44": 32216916, "45": 31968514}

ap = argparse.ArgumentParser()
ap.add_argument("--figsize", nargs=2, type=float); ap.add_argument("--out", default=OUT)
A_ = ap.parse_args()
FS = tuple(A_.figsize) if A_.figsize else cell(2, 1)

figprov.apply_arial()
from _pfmt import arial_mathtext; arial_mathtext()   # R24 (R-L2-42, 2026-12-10): mathtext mapped to Arial, for italic gene symbols
import json as _json
_ex = _json.load(open(EXONS))
fig = plt.figure(figsize=FS, constrained_layout=True)
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.5], hspace=0.05)
ctx = fig.add_subplot(gs[0, :])
axes = [fig.add_subplot(gs[1, 0])]
axes.append(fig.add_subplot(gs[1, 1], sharey=axes[0]))
inputs = [EXONS]

# ---- context row: the three cortical transcripts across the whole locus ----
_lo = min(e[0] for v in _ex.values() for e in v) / 1e6
_hi = max(e[1] for v in _ex.values() for e in v) / 1e6
for _i, (_name, _col) in enumerate((("DP427", "#2e86c1"), ("DP140", "#c0392b"),   # isoform colours of S2B, S3C, S3D (r4 PD-r4-406)
                                    ("Dp71", "#CC79A7"))):
    _y = 2 - _i
    _e = _ex[_name]
    ctx.hlines(_y, min(x[0] for x in _e) / 1e6, max(x[1] for x in _e) / 1e6,
               color="#999", lw=0.6, zorder=1)
    for _a, _b, _n in _e:
        ctx.add_patch(matplotlib.patches.Rectangle(
            (_a / 1e6, _y - 0.17), max((_b - _a) / 1e6, 0.004), 0.34,
            facecolor=_col, edgecolor="none", zorder=2))
    ctx.text(_lo - 0.02, _y, "Dp" + _name[2:], fontsize=6, ha="right", va="center", color=_col)
# the exon this figure is about, and the nearest DP427 exons on either side
ctx.annotate("Dp140 first exon",   # R22 (R-L2-66): one label per isoform
             xy=(EX[0] / 1e6, 0.78), xytext=(EX[0] / 1e6, 0.40),
             fontsize=6, color="#c0392b", ha="center", va="top",
             arrowprops=dict(arrowstyle="-", lw=0.7, color="#c0392b"))
# both labels at one height just above the DP427 row, one ending left of the shaded window and one
# starting right of it (2026-09-25: at two heights, exon 44 ran under the scale note and the exon-45
# leader crossed its own text)
for _n, _p, _ha, _dx in (("45", FLANK["45"], "right", -0.02), ("44", FLANK["44"], "left", 0.02)):
    ctx.plot([_p / 1e6, _p / 1e6], [2.20, 2.40], lw=0.5, color="#2e86c1", zorder=3)
    ctx.text(_p / 1e6 + _dx, 2.42, f"Dp427 exon {_n}", fontsize=6, color="#2e86c1", ha=_ha, va="bottom")
_w = 0.012  # Mb drawn; the real window is 12 kb and would be a hairline here
ctx.axvspan((EX[0] + EX[1]) / 2e6 - _w, (EX[0] + EX[1]) / 2e6 + _w,
            color="#f6c9bf", zorder=0)
ctx.set_title(r"12 kb window in $\mathit{DMD}$ (shaded, drawn wider than to scale)", fontsize=6.5, loc="left")   # R24 (R-L2-42, 2026-12-10): gene symbol in italics (Arial-mapped mathtext)   # the note was a separate text that collided with the exon-44 label (2026-09-25)
ctx.set_xlim(_lo - 0.09, _hi + 0.03)
ctx.set_ylim(-0.55, 3.25)
ctx.set_yticks([])
ctx.set_xlabel("chrX (Mb, hg38), minus strand, transcription right to left", fontsize=6)
ctx.tick_params(labelsize=6)
for _sp in ("top", "right", "left"): ctx.spines[_sp].set_visible(False)

for ax, key, title in zip(axes, ("FCtx1_ONT", "FCtx2_ONT"), ("FCtx1 Nanopore", "FCtx2 Nanopore")):
    f = f"{D}/{key}.npz"; inputs.append(f)
    z = np.load(f, allow_pickle=True)
    fb, fine = z["finebins"], z["fine"]
    ax.axvspan(EX[0] / 1e6, EX[1] / 1e6, color="#fdeeea", zorder=0)
    ax.fill_between(fb / 1e6, fine.mean(0), step="mid", color="#c0392b", linewidth=0, zorder=2)
    ax.set_title(f"{title}  ({fine.shape[0]} nuclei)", fontsize=6.5, loc="left")
    ax.set_xlabel("chrX (Mb, hg38)", fontsize=6)
    ax.tick_params(labelsize=6)
    ax.ticklabel_format(axis="x", useOffset=False, style="plain")
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
axes[0].set_ylabel("mean reads per nucleus\n(25 bp bins)", fontsize=6)
axes[0].annotate("Dp140 first exon", xy=(EX[0] / 1e6, axes[0].get_ylim()[1] * 0.9),
                 xytext=(4, 0), textcoords="offset points", fontsize=6, color="#c0392b", va="top")
figprov.save_figure(fig, A_.out, inputs=inputs, script=__file__,
                    note=f"Figure S1: DP140 first exon at 25 bp resolution in the two Nanopore libraries; figsize={FS}",
                    savefig_kwargs={"bbox_inches": None})
print("wrote", A_.out)
