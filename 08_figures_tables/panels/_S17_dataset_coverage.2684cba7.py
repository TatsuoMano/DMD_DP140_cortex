#!/usr/bin/env python3
"""Appendix figure: the DMD locus in each of the four long-read datasets.

Figure S1 shows FCtx1 with the two platforms pooled. This shows FCtx1 and FCtx2
separately on PacBio and on Nanopore, which is what the four-way replication in
Section 2.1 actually rests on, and it lets the depth difference between the
libraries be seen rather than described.

Coverage is accumulated from aligned blocks, so introns are not counted. Barcode
and cell-type assignment is the pipeline's own, joined by read name.

CLI: --figsize W H --out stem (figure-composite contract).
"""
import argparse, os, sys
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _cell import cell

ROOT = (os.environ["DMD_ROOT"])
D = f"{ROOT}/Analysis/2026-09-03_full_reaudit/N_fctx_ont/data/coverage_by_dataset"
OUT = f"{ROOT}/Manuscript/Figures/figures_for_final/SupFig17/sfig17_dataset_coverage"
SETS = [("FCtx1_PacBio", "FCtx1 PacBio"), ("FCtx1_ONT", "FCtx1 Nanopore"),
        ("FCtx2_PacBio", "FCtx2 PacBio"), ("FCtx2_ONT", "FCtx2 Nanopore")]
# hg38 first exons, taken from ISO in the pipeline's ont_dmd_barcodes_v2.py rather
# than written out again here, so the marks cannot drift from the calls.
MARK = [(33339258, "Dp427 first exon", "#2e86c1"), (32155370, "Dp140 first exon", "#c0392b"),
        (31266809, "Dp71 first exon", "#CC79A7")]   # R22 (R-L2-66): the isoform colours and names of Supplementary Figs. 1d, 2b and 3

ap = argparse.ArgumentParser()
ap.add_argument("--panel", default="all")
ap.add_argument("--figsize", nargs=2, type=float)
ap.add_argument("--out", default=OUT)
A_ = ap.parse_args()
FS = tuple(A_.figsize) if A_.figsize else cell(3, 2)

figprov.apply_arial()
from _pfmt import arial_mathtext; arial_mathtext()   # R24 (R-L2-42, 2026-12-10): mathtext mapped to Arial, for italic gene symbols

def _panel_axes(n, sel, figsize, **kw):
    """Return (fig, axes) where only the selected panel lands on the saved figure.

    Non-selected panels are drawn onto throwaway figures, so every panel's drawing
    code runs unchanged and only the one asked for is emitted. sel is None for the
    combined figure.
    """
    import matplotlib.pyplot as _plt
    if sel is None:
        return _plt.subplots(1, n, figsize=figsize, **kw)
    f, a = _plt.subplots(figsize=figsize, constrained_layout=True)
    return f, [a if i == sel else _plt.figure().add_subplot() for i in range(n)]

_SEL = None if A_.panel in ("all", "") else "ABCDEFGH".index(A_.panel.upper())
if _SEL is None:
    fig, axes = _panel_axes(4, _SEL, FS, sharex=True, constrained_layout=True)
else:
    # Each panel is emitted separately and the four are stacked by the composite, so the
    # plot areas have to start at the same x. constrained_layout sizes the left margin to
    # the tick labels, and "1.5", "15", "0.75" and "5" are not the same width, which is
    # what made the four rows sit slightly off one another. Fixed rect instead.
    import matplotlib.pyplot as _plt
    fig = _plt.figure(figsize=FS)
    RECT = (0.098, 0.32, 0.888, 0.60)          # left, bottom, width, height
    _ax = fig.add_axes(RECT)
    axes = [_ax if i == _SEL else _plt.figure(figsize=FS).add_axes(RECT)
            for i in range(4)]
inputs = []
for ax, (key, title) in zip(axes, SETS):
    f = f"{D}/{key}.npz"; inputs.append(f)
    z = np.load(f, allow_pickle=True)
    cov, bins = z["cov"], z["bins"]
    n = cov.shape[0]
    mean = cov.mean(0) if n else np.zeros(len(bins))
    ax.fill_between(bins / 1e6, mean, step="mid", color="#5b7fa6", linewidth=0, zorder=3)
    ax.set_ylabel(f"{title}\nmean reads/nucleus", fontsize=6)
    # placed over the empty stretch between the DP140 and DP427 markers: the left
    # end carries the DP71 exon label and the right end the DP427 one
    ax.text(0.62, 0.86, f"{n} nuclei, {cov.sum():,} read-blocks",
            transform=ax.transAxes, ha="left", fontsize=6, color="#555")
    for x, lab, c in MARK:
        # A marker at the axis, not a line through the plot. The exon-1 positions are where
        # the coverage peaks are, so a full-height rule sits on the peak it marks and hides
        # it; putting the rule behind the fill does not help, because the part above the
        # peak still reads as the peak. The triangle carries the position on its own.
        ax.plot(x / 1e6, 0, marker="^", ms=3.4, color=c, clip_on=False, zorder=6,
                markeredgewidth=0)
    ax.tick_params(labelsize=6)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
for (x, lab, c), ha in zip(MARK, ("right", "center", "left")):
    axes[0].text(x / 1e6, axes[0].get_ylim()[1] * 0.99, lab, fontsize=6, color=c, ha=ha, va="top")
if _SEL in (None, 3):
    axes[-1].set_xlabel(r"chrX position (Mb, hg38); $\mathit{DMD}$ is on the minus strand, so 5′ is at the right",  # R24 (R-L2-42, 2026-12-10): gene symbol in italics (Arial-mapped mathtext)
                        fontsize=6)
figprov.save_figure(fig, A_.out, inputs=inputs, script=__file__,
                    note=f"Appendix: DMD-locus coverage in each of the four long-read datasets; figsize={FS}",
                    savefig_kwargs={"bbox_inches": None})
print("wrote", A_.out)
