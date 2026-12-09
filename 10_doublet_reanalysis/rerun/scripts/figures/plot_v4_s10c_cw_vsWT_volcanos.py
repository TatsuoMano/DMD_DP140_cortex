#!/usr/bin/env python3
"""Figure S10C (trial v4): cell-wise mdx23-vs-WT and mdx52-vs-WT volcanos in PN_L6_Htr2c (SV1 full tables).

Replaces composite_nc_trial/panels/s10d_vsWT_volcanos.pdf (per-mouse pseudo-bulk, _S4_vsWT_volcanos.py):
same page size (3.034 x 1.871 in), the two axes rectangles of that panel (fixed with fig.add_axes), shared
y axis, type sizes and colors. x = avg_log2FC of the Seurat table (ident.1 = the mutant, positive = higher
in the mutant than in WT). Colored: genes passing the 136 definition in that contrast (Bonferroni p<0.05,
|log2FC|>0.25, max pct >= 0.1), orange lower and green higher in the mutant. Black edge: members of the 136.
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_v4_s10c_cw_vsWT_volcanos.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov

ROOT = (os.environ["DMD_ROOT"])
S = DR.mirror("2026-09-29_cellwise_primary/results/server")
F23, F52 = f"{S}/cw_full_mdx23_vs_WT.csv", f"{S}/cw_full_mdx52_vs_WT.csv"
CANON = DR.mirror(DS.F3)
OUT = drfig.panel("v4_s10c_cw_vsWT_volcanos")
FS = (3.03, 1.87)    # page size of the replaced PDF (218.16 x 134.64 pt; its sidecar argv says 3.034 x 1.871)
RECTS = [[0.1589, 0.1841, 0.3919, 0.6561], [0.5943, 0.1841, 0.3919, 0.6561]]
# --width-in W --out STEM: the same panel on a page of another width (2026-09-29, panels of Figure S10 re-ordered by first
# citation). The left margin, the gap between the two axes and the right margin keep their size in inches; the two axes
# share the rest. Without the options the panel is drawn as before.
if "--width-in" in sys.argv:
    W = float(sys.argv[sys.argv.index("--width-in") + 1])
    L_, G_, R_ = RECTS[0][0] * FS[0], (RECTS[1][0] - RECTS[0][0] - RECTS[0][2]) * FS[0], (1 - RECTS[1][0] - RECTS[1][2]) * FS[0]
    aw = (W - L_ - G_ - R_) / 2
    RECTS = [[L_ / W, 0.1841, aw / W, 0.6561], [(L_ + aw + G_) / W, 0.1841, aw / W, 0.6561]]
    FS = (W, FS[1])
if "--out" in sys.argv:
    OUT = drfig.panel(sys.argv[sys.argv.index("--out") + 1])
C_DOWN, C_UP, C_BG = "#E69F00", "#009E73", "#d9d9d9"
N_FEAT = 21823
canon = pd.read_csv(CANON); SET136 = set(canon.gene[canon.dp140_effect != "NS"]); assert len(SET136) == drfig.counts()["cw_called"]

def load(fn):
    d = pd.read_csv(fn); assert len(d) == N_FEAT
    d["Y"] = -np.log10(d.p_val)
    call = (d.p_val_adj < 0.05) & (d.avg_log2FC.abs() > 0.25) & (np.maximum(d["pct.1"], d["pct.2"]) >= 0.1)
    d["lo"] = call & (d.avg_log2FC < 0); d["hi"] = call & (d.avg_log2FC > 0); d["call"] = call
    d["in136"] = d.gene.isin(SET136)
    return d

figprov.apply_arial()
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "axes.unicode_minus": True})   # R22 (R-L2-62): U+2212 in tick labels
fig = plt.figure(figsize=FS)
ax0 = fig.add_axes(RECTS[0]); ax1 = fig.add_axes(RECTS[1], sharey=ax0)
ymax = 0; summ = []; LIMS = []
data = [(ax0, F23, "mdx23", "mdx23 vs WT\n(Dp427 loss)"), (ax1, F52, "mdx52", "mdx52 vs WT\n(Dp427 + Dp140 loss)")]
for ax, fn, mut, title in data:
    d = load(fn); X, Y = d.avg_log2FC, d.Y
    bg = ~d.call
    ax.scatter(X[bg & ~d.in136], Y[bg & ~d.in136], s=2, color=C_BG, alpha=.45, edgecolor="none", zorder=1, rasterized=True)
    ax.scatter(X[bg & d.in136], Y[bg & d.in136], s=7, color=C_BG, edgecolor="black", lw=.35, zorder=2)
    for m, col in [(d.lo, C_DOWN), (d.hi, C_UP)]:
        ax.scatter(X[m & ~d.in136], Y[m & ~d.in136], s=7, color=col, alpha=.85, edgecolor="white", lw=.2, zorder=3)
        ax.scatter(X[m & d.in136], Y[m & d.in136], s=7, color=col, alpha=.95, edgecolor="black", lw=.35, zorder=4)
    ax.scatter([], [], s=7, color=C_DOWN, edgecolor="white", lw=.2, label=f"lower in {mut} ({int(d.lo.sum())})")
    ax.scatter([], [], s=7, color=C_UP, edgecolor="white", lw=.2, label=f"higher in {mut} ({int(d.hi.sum())})")
    ax.scatter([], [], s=7, color="white", edgecolor="black", lw=.35, label=f"in the {len(SET136)} ({int(d.in136.sum())})")
    ax.axhline(-np.log10(0.05 / N_FEAT), color="#555", lw=.6, ls=":")
    for v in (-0.25, 0.25): ax.axvline(v, color="#555", lw=.6, ls=":")
    lim = np.abs(X).max() * 1.05; LIMS.append(lim)
    ymax = max(ymax, Y.max())
    ax.set_xlabel("log2FC", fontsize=6.5); ax.set_title(title, fontsize=7); ax.tick_params(labelsize=6)
    summ.append(dict(contrast=f"{mut} vs WT", lower=int(d.lo.sum()), higher=int(d.hi.sum()),
                     in136_sig=int((d.call & d.in136).sum()), in136_lower=int((d.lo & d.in136).sum()),
                     in136_higher=int((d.hi & d.in136).sum()), xlim=round(float(lim), 3), ymax=round(float(Y.max()), 2)))
ax0.set_ylim(-0.03 * ymax * 1.08, ymax * 1.08)
for ax in (ax0, ax1): ax.set_xlim(-max(LIMS), max(LIMS))   # R22 (R-L2-70): the two volcanos share one x range
for ax in (ax0, ax1):
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="none", framealpha=1, borderpad=0.15, fontsize=6.0, handletextpad=0.2, borderaxespad=0.1, labelspacing=0.25, handlelength=0.8)
plt.setp(ax1.get_yticklabels(), visible=False)
ax0.set_ylabel("−log10 p\n(cell-wise Wilcoxon)", fontsize=6.5)
figprov.save_figure(fig, OUT, inputs=[F23, F52, CANON], script=__file__, savefig_kwargs={"bbox_inches": None, "dpi": 600},
                    note=f"R17 {DR.VARIANT} mirror. Supplementary build key S10B: cell-wise vs-WT volcanos, signature definition colored, {len(SET136)} members edged; figsize={FS}; {summ}")
plt.close(fig)
for s in summ: print(s)
