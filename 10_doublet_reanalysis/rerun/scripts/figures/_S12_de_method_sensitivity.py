#!/usr/bin/env python3
"""Supplementary Figure S12: how the 136-gene set behaves under alternative DE frameworks.

STAR Methods previously asserted three outcomes for these analyses without any saved output
("13 genes recovered", "numerically unstable", "did not reach pathway-level significance").
The analyses were run on 2026-09-01 and this panel reports what they actually returned.

  A  edgeR-QLF on the per-animal pseudo-bulk matrix (n=4 per genotype): how many genes reach
     significance, and how many of those fall inside the 136-gene cell-wise set.
  B  NEBULA convergence. Codes of -20 or lower indicate a convergence failure (package
     documentation), which is the case for over half the genes tested.
  C  Ranked-list GSEA on the edgeR-QLF ranking: the padj distribution, none of it significant.
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Manuscript/Figures/figures_for_final/_S12_de_method_sensitivity.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
import csv, os, sys, collections
import numpy as np
import matplotlib, matplotlib.ticker
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.expanduser("~/bin"))
import figprov

ROOT = (os.environ["DMD_ROOT"])
PA = DR.mirror("2026-06-19_additional_9_analyses/passA")
N = drfig.counts()["cw_called"]
OUT = "v4_s11_de_method_sensitivity"   # R17: panel folder only

num = lambda r, k: (float(r[k]) if r.get(k) not in ("", "NA", None) else None)

a1 = list(csv.DictReader(open(f"{PA}/A1_edgeR_QLF_mdx23_vs_mdx52.csv")))
a2 = list(csv.DictReader(open(f"{PA}/A2_NEBULA_mdx23_vs_mdx52.csv")))
a3 = list(csv.DictReader(open(f"{PA}/A3_fgsea_GOBP_mouse.csv")))

import argparse
ap = argparse.ArgumentParser(); ap.add_argument("--panel", default="all")
ap.add_argument("--figsize", nargs=2, type=float, default=cell(3, 1)); ap.add_argument("--out", default=OUT); A_ = ap.parse_args()
FS = tuple(A_.figsize); OUT = drfig.panel(A_.out)
figprov.apply_arial()
plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels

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
fig, axes = _panel_axes(3, _SEL, FS, constrained_layout=True)   # Figure S11, 3x1 cell

# ---- A: edgeR-QLF ----
ax = axes[0]
sig = [r for r in a1 if r["dp140_dir"] != "NS"]
inset = [r for r in sig if r["in_new_signature"] == "TRUE"]   # R17: the signature of the mirror
bars = [len(a1), len(sig), len(inset)]
labs = ["tested", "FDR<0.05\n|log2FC|>0.25", f"also in the\n{N}-gene set"]
ax.bar(range(3), bars, color=["#bdc3c7", "#2e86c1", "#c0392b"], edgecolor="black", linewidth=0.4)
ax.set_yscale("log"); ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{int(v):,}")); ax.set_xticks(range(3)); ax.set_xticklabels(labs, fontsize=6); ax.tick_params(labelsize=6)
ax.set_ylim(1, max(bars) * 3)   # R22 (R-L2-73): the bars start at 1 gene, so their heights are log counts
for i, v in enumerate(bars):
    ax.text(i, v * 1.25, f"{v:,}", ha="center", fontsize=6.5, fontweight="bold")
ax.set_ylabel("genes (log scale)", fontsize=6.5)
ax.set_title("edgeR-QLF, per-animal pseudo-bulk\n(n=4 per genotype)", fontsize=7, loc="left")
for sp in ("top", "right"): ax.spines[sp].set_visible(False)

# ---- B: NEBULA convergence ----
ax = axes[1]
conv = collections.Counter(int(float(r["convergence"])) for r in a2)
codes = sorted(conv)
ok = [c for c in codes if c >= -10]
vals = [conv[c] for c in codes]
cols = ["#3b6db5" if c >= -10 else "#7f8c8d" for c in codes]   # converged (code >= -10) blue, failure gray
# r4 PD-r4-416: code -10 (20 genes) is converged, but its bar is under a point high, so the black edge was all that
# showed. The edge takes the fill colour, and the tick and count labels carry the class colour too.
ax.bar(range(len(codes)), vals, color=cols, edgecolor=["black" if v > 0.02 * max(vals) else cl for v, cl in zip(vals, cols)], linewidth=0.4)
ax.set_xticks(range(len(codes))); ax.set_xticklabels([str(c).replace("-", "−") for c in codes], fontsize=6); ax.tick_params(labelsize=6)
for _t, _c in zip(ax.get_xticklabels(), codes): _t.set_color("#3b6db5" if _c >= -10 else "black")
ax.set_xlabel("NEBULA convergence code", fontsize=6.5)
ax.set_ylabel("genes", fontsize=6.5)
ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{int(v):,}"))   # r4c: thousands separator, as in the text
for i, v in enumerate(vals):
    ax.text(i, v + max(vals) * 0.02, f"{v:,}", ha="center", fontsize=6, color="#3b6db5" if codes[i] >= -10 else "black")
nfail = sum(conv[c] for c in codes if c < -10)
_pct = 100 * nfail / len(a2); _pct = f"{_pct:.1f}" if _pct >= 0.1 or nfail == 0 else f"{_pct:.2f}"   # R17: 3 of 9,109 read 0.0%
ax.set_title(f"NEBULA convergence\n{nfail:,} of {len(a2):,} genes fail ({_pct}%)",
             fontsize=7, loc="left")
import matplotlib.patches as _mp   # the colour note as a key, over the short middle bars (2026-09-25: as free text it sat on the bars)
ax.legend(handles=[_mp.Patch(facecolor="#3b6db5", edgecolor="black", lw=0.4, label="converged (≥ −10)"),
                   _mp.Patch(facecolor="#7f8c8d", edgecolor="black", lw=0.4, label="failed (≤ −20)")],
          fontsize=6, frameon=False, loc=("upper left" if vals[-1] == max(vals) else "upper center"), handlelength=1.0, borderaxespad=0.2)   # R17: with nearly all genes converged the tallest bar is the last one, under the centred key
for sp in ("top", "right"): ax.spines[sp].set_visible(False)

# ---- C: fgsea padj distribution ----
ax = axes[2]
padj = sorted(x for x in (num(r, "padj") for r in a3) if x is not None)
ax.hist(padj, bins=40, color="#7f8c8d", edgecolor="black", linewidth=0.3)
ax.axvline(0.05, color="#c0392b", ls="--", lw=1.0)
ax.text(0.05, ax.get_ylim()[1] * 0.92, "  padj=0.05", color="#c0392b", fontsize=6, va="top")
ax.set_xlabel("fgsea BH-adjusted p", fontsize=6.5); ax.tick_params(labelsize=6)
ax.set_ylabel("GO biological-process sets", fontsize=6.5)
ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{int(v):,}"))   # r4c
nsig = sum(1 for x in padj if x < 0.05)
ax.set_title(f"Ranked-list GSEA\non the edgeR ranking\n{nsig} of {len(padj):,} sets at padj<0.05\n"
             f"(minimum {min(padj):.2f})", fontsize=7, loc="left")
for sp in ("top", "right"): ax.spines[sp].set_visible(False)

figprov.save_figure(
    fig, OUT, savefig_kwargs={"bbox_inches": None},
    inputs=[f"{PA}/A1_edgeR_QLF_mdx23_vs_mdx52.csv", f"{PA}/A2_NEBULA_mdx23_vs_mdx52.csv",
            f"{PA}/A3_fgsea_GOBP_mouse.csv"],
    script=__file__,
    note=f"R17 {DR.VARIANT} mirror. Supplementary build key S11 panel {A_.panel}: edgeR-QLF, NEBULA and fgsea of L04 "
         "(12 animals, three-level design) on the analysis object of stage 1b.")
print(f"A: {len(a1)} tested, {len(sig)} significant, {len(inset)} in the {N}-gene set; significant genes: {[r['gene'] for r in sig]}")
print(f"B: {nfail}/{len(a2)} convergence failures; codes {dict(sorted(conv.items()))}")
print(f"C: {nsig}/{len(padj)} sets padj<0.05, minimum padj={min(padj):.3f}")
