#!/usr/bin/env python3
"""Figure S19A (trial v4): volcano of the direct mdx23-vs-mdx52 contrast in PN_L6_Htr2c, per-mouse pseudo-bulk
DESeq2 (the animal-level analysis). Data, encodings, labels and axis ranges are those of the third-version panel
Fig03/fig3_volcano_mdx23_vs_mdx52.pdf (_F3_volcano.py, small-cell branch); that script is not changed.

What differs from the third-version panel (author 2026-09-29):
- the gene names are set in two columns in the empty upper flanks with leader lines, as in Figure 3B
  (plot_v4_fig3b_cw_volcano.py); in the third version label_points put Homer1 and Nr4a1 next to other points;
- page size and axes rectangle are fixed with fig.add_axes to those of Figure 3B (its same-format pair), so the two
  volcanoes are placed at the same size; axis ranges are set explicitly (-4.5 to 6.2, -0.3 to 9.3) as in the third version.
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_v4_s19a_pb_volcano.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import csv, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov

ROOT = (os.environ["DMD_ROOT"])
PB = DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")
INV = DR.mirror(DS.F3)
STEPF = DR.mirror(f"2026-09-03_full_reaudit/K_pb_modules/genesets/{DS.mod('PB_step17')}.txt")
OUT = drfig.panel("v4_s19a_pb_volcano")
FS = (2.28, 2.84); RECT = [0.1454, 0.1210, 0.8363, 0.7739]   # page and axes rectangle of Figure 3B (plot_v4_fig3b_cw_volcano.py)

def f(v):
    try: return float(v)
    except ValueError: return np.nan

pb = list(csv.DictReader(open(PB)))
eff = {x["gene"]: x["dp140_effect"] for x in csv.DictReader(open(INV))}
eff = {g: v for g, v in eff.items() if v.startswith("DP140")}
X = np.array([-f(r["log2FoldChange"]) for r in pb])          # mdx52 vs mdx23
Y = np.array([-np.log10(f(r["pvalue"])) if f(r["pvalue"]) > 0 else 0 for r in pb])
genes = [r["gene"] for r in pb]
padj = np.array([f(r["padj"]) for r in pb])
in136 = np.array([g in eff for g in genes]); sig = padj < 0.05
PRAW = np.array([f(r["pvalue"]) for r in pb]); THR = float(np.nanmax(PRAW[sig]))
noadj = ~np.isfinite(padj) & np.isfinite(PRAW) & (PRAW <= THR) & np.isfinite(X)
isDown = sig & (X < 0); isUp = sig & (X > 0)
STEP = set(l.strip() for l in open(STEPF) if l.strip())
isStep = np.array([g in STEP for g in genes]) & sig
assert isDown.sum() + isUp.sum() == sig.sum() == len(DS.pb_sets()[0]), (int(sig.sum()), len(DS.pb_sets()[0]))

figprov.apply_arial()
plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
fig = plt.figure(figsize=FS); ax = fig.add_axes(RECT)
bg = ~sig & np.isfinite(X) & np.isfinite(Y)
ax.scatter(X[bg & ~noadj], Y[bg & ~noadj], s=5, color="#d9d9d9", alpha=.5, edgecolor="none", zorder=1, rasterized=True)
ax.scatter(X[bg & in136], Y[bg & in136], s=9, color="#b0b0b0", alpha=.8, edgecolor="none", zorder=2, label=f"cell-wise only ({int((bg & in136).sum())})")
ax.scatter(X[isDown], Y[isDown], s=26, color="#E69F00", alpha=.9, edgecolor="white", lw=.3, zorder=3, label=f"down ({isDown.sum()})")
ax.scatter(X[isUp], Y[isUp], s=26, color="#009E73", alpha=.9, edgecolor="white", lw=.3, zorder=3, label=f"up ({isUp.sum()})")
ax.scatter(X[isStep & isDown], Y[isStep & isDown], s=30, marker="D", color="#E69F00", edgecolor="white", lw=.45, zorder=5)
ax.scatter(X[isStep & isUp], Y[isStep & isUp], s=30, marker="D", color="#009E73", edgecolor="white", lw=.45, zorder=5)
ax.scatter(X[noadj], Y[noadj], s=9, facecolor="none", edgecolor="#7f8c8d", lw=.5, zorder=2.5, label=f"no padj ({int(noadj.sum())})")
ax.scatter([], [], s=30, marker="D", color="#7f8c8d", edgecolor="white", lw=.45, label=f"Dp140-step ({isStep.sum()})")
ax.set_xlim(-4.5, 6.2); ax.set_ylim(-0.3, 11.6)   # stage 3: 9.3 -> 11.6, room for the legend above the data
ax.axhline(-np.log10(THR), color="#555", lw=.6, ls=":")
for v in (-0.25, 0.25): ax.axvline(v, color="#555", lw=.6, ls=":")
NOTE = ["Camk2a", "Maml3", "Pde10a", "Sipa1l1", "Nr4a1", "Homer1"]          # the third-version names
LEAD = dict(arrowstyle="-", lw=0.35, color="#777", shrinkA=0, shrinkB=2)
lab = sorted([(g, X[genes.index(g)], Y[genes.index(g)]) for g in NOTE], key=lambda t: t[2])
assert all(sig[genes.index(g)] for g in NOTE)
for side in ("L", "R"):
    sub = [t for t in lab if (t[1] < 0) == (side == "L")]
    ys = np.linspace(5.4, 8.7, len(sub)) if side == "L" else np.linspace(7.6, 8.7, len(sub))
    xt = -4.3 if side == "L" else 6.1
    for (g, x, y), yt in zip(sub, ys):
        ax.annotate(g, (x, y), xytext=(xt, yt), textcoords="data", fontsize=6, style="italic", color="#555",
                    ha="left" if side == "L" else "right", va="center", zorder=6, arrowprops=LEAD)
ax.set_xlabel("log2FC (mdx52 vs mdx23)", fontsize=6.5)
ax.set_ylabel("−log10 p (pseudo-bulk DESeq2)", fontsize=6.5, labelpad=2.5)   # R23 (left edge): the y-axis title started left of the page; tick-label pad 2 pt and label pad 2.5 pt as Fig. 4a, axes rectangle unchanged (same-format pair)
ax.set_title(f"mdx23 vs mdx52, PN_L6_Htr2c\n{int(sig.sum())} genes at padj<0.05", fontsize=7)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=True, facecolor="white", edgecolor="none", framealpha=1, borderpad=0.15, fontsize=6, handlelength=0.8, labelspacing=0.3, columnspacing=0.8, handletextpad=0.4, borderaxespad=0.1)
assert np.nanmax(Y) < 9.3, np.nanmax(Y)   # the legend band is above every point
ax.tick_params(labelsize=6); ax.tick_params(axis="y", pad=2)   # R23 (left edge), as Fig. 4a
figprov.save_figure(fig, OUT, inputs=[PB, INV, STEPF], script=__file__, savefig_kwargs={"bbox_inches": None, "dpi": 600},
                    note=f"R17 {DR.VARIANT} mirror. Supplementary build key S19B: per-mouse pseudo-bulk volcano, mdx23 vs mdx52, PN_L6_Htr2c; {int(sig.sum())} at padj<0.05 "
                         f"({isDown.sum()} down, {isUp.sum()} up), step {isStep.sum()}; labels {NOTE} with leader lines; figsize={FS}, axes rect {RECT}")
plt.close(fig)
print("down", isDown.sum(), "up", isUp.sum(), "step", isStep.sum(), "cell-wise only", int((bg & in136).sum()), "no padj", int(noadj.sum()), "BH line -log10p", round(-np.log10(THR), 3))
