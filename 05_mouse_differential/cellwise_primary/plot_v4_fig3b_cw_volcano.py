#!/usr/bin/env python3
"""Figure 3B (trial v4): cell-wise volcano of the direct mdx23-vs-mdx52 contrast in PN_L6_Htr2c.

Replaces Fig03/fig3_volcano_mdx23_vs_mdx52.pdf (per-mouse pseudo-bulk DESeq2, _F3_volcano.py). Same page
size (2.283 x 2.846 in), axes rectangle, type sizes and colors. x axis oriented as in the old panel,
log2FC of mdx52 against mdx23 (= -avg_log2FC of the Seurat table, whose ident.1 is mdx23).
Colored: the 136 genes (113 lower, 23 higher in mdx52), re-derived from the full table with the
canonical definition (Bonferroni p<0.05, |log2FC|>0.25, max pct >= 0.1) and asserted identical to
F3_v5_DP140_effect_136.csv. Black edge: those of the 136 at padj<0.05 in the per-mouse pseudo-bulk
DESeq2 (40 genes).
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov

ROOT = (os.environ["DMD_ROOT"])
CW = f"{ROOT}/Analysis/2026-09-29_cellwise_primary/results/server/cw_full_mdx23_vs_mdx52.csv"
PB = f"{ROOT}/Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"
CANON = f"{ROOT}/Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"
OUT = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels/v4_fig3b_cw_volcano"
FS = (2.28, 2.84)    # page size of the replaced PDF (164.16 x 204.48 pt; its sidecar argv says 2.283 x 2.846)
RECT = [0.1454, 0.1210, 0.8363, 0.7739]  # axes rectangle of the replaced panel (measured after its layout)
C_DOWN, C_UP, C_BG = "#E69F00", "#009E73", "#d9d9d9"
N_FEAT = 21823

d = pd.read_csv(CW)
assert len(d) == N_FEAT
d["X"] = -d.avg_log2FC                    # mdx52 vs mdx23
d["Y"] = -np.log10(d.p_val)
call = (d.p_val_adj < 0.05) & (d.avg_log2FC.abs() > 0.25) & (np.maximum(d["pct.1"], d["pct.2"]) >= 0.1)
d["down"] = call & (d.X < 0); d["up"] = call & (d.X > 0)
canon = pd.read_csv(CANON); canon = canon[canon.dp140_effect != "NS"]
assert set(d.gene[call]) == set(canon.gene) and d.down.sum() == 113 and d.up.sum() == 23
pb = pd.read_csv(PB).set_index("gene")
pbsig = set(pb.index[pb.padj < 0.05])
d["pb"] = call & d.gene.isin(pbsig)
assert d.pb.sum() == 40

figprov.apply_arial()
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
fig = plt.figure(figsize=FS)
ax = fig.add_axes(RECT)
bg = ~call
ax.scatter(d.X[bg], d.Y[bg], s=5, color=C_BG, alpha=.5, edgecolor="none", zorder=1, rasterized=True)
for m, col, lab in [(d.down, C_DOWN, "lower in mdx52"), (d.up, C_UP, "higher in mdx52")]:
    thin = m & ~d.pb; thick = m & d.pb
    ax.scatter(d.X[thin], d.Y[thin], s=16, color=col, alpha=.9, edgecolor="white", lw=.3, zorder=3,
               label=f"{lab} ({int(m.sum())})")
    ax.scatter(d.X[thick], d.Y[thick], s=16, color=col, alpha=.95, edgecolor="black", lw=.6, zorder=4)
ax.scatter([], [], s=16, color="white", edgecolor="black", lw=.6, label=f"pseudo-bulk padj < 0.05 ({int(d.pb.sum())})")
thr = -np.log10(0.05 / N_FEAT)            # Bonferroni boundary over all features
ax.axhline(thr, color="#555", lw=.6, ls=":")
for v in (-0.25, 0.25): ax.axvline(v, color="#555", lw=.6, ls=":")
ax.set_xlim(-1.25, 1.25); ax.set_ylim(-1.5, 55)
top = d[call].sort_values("p_val").gene.head(8).tolist()
NOTE = top + [g for g in ["Gria1", "Grin2b", "Camk2a", "Cacng2", "Hivep2"] if g not in top]
lab = d.set_index("gene").loc[NOTE]
# The other twelve sit inside the dense
# cluster, where every offset label_points tries lands on a neighboring gene's point, so they are set in
# two columns in the empty flanks (down genes left, up genes right) with leader lines, ordered by height
# so the lines do not cross.
LEAD = dict(arrowstyle="-", lw=0.35, color="#777", shrinkA=0, shrinkB=2)
# Pde10a heads the left column: the longer legend labels reach the space right of its point.
ax.annotate(NOTE[0], (lab.X.values[0], lab.Y.values[0]), xytext=(-1.2, 46.5), textcoords="data", fontsize=6, style="italic",
            color="#555", ha="left", va="center", zorder=6, arrowprops=LEAD)
rest = lab.iloc[1:]
for side, sub in [("L", rest[rest.X < 0]), ("R", rest[rest.X > 0])]:
    sub = sub.sort_values("Y")
    n = len(sub)
    ys = np.linspace(9, 42, n) if side == "L" else np.linspace(24, 32, n)
    xt = -1.2 if side == "L" else 1.2
    for (g, r), yt in zip(sub.iterrows(), ys):
        ax.annotate(g, (r.X, r.Y), xytext=(xt, yt), textcoords="data", fontsize=6, style="italic", color="#555",
                    ha="left" if side == "L" else "right", va="center", zorder=6, arrowprops=LEAD)
ax.set_xlabel("log2FC (mdx52 vs mdx23)", fontsize=6.5)
ax.set_ylabel("−log10 p (cell-wise Wilcoxon)", fontsize=6.5)
ax.set_title(f"mdx23 vs mdx52, PN_L6_Htr2c\n{int(call.sum())} genes, cell-wise", fontsize=7)
ax.legend(loc="upper right", frameon=False, fontsize=6, handlelength=1, labelspacing=0.3, borderaxespad=0.2)
ax.tick_params(labelsize=6)
figprov.save_figure(fig, OUT, inputs=[CW, PB, CANON], script=__file__, savefig_kwargs={"bbox_inches": None, "dpi": 600},
                    note=f"Figure 3B trial v4: cell-wise volcano, mdx23 vs mdx52, PN_L6_Htr2c; 136 colored "
                         f"({int(d.down.sum())} down, {int(d.up.sum())} up in mdx52), {int(d.pb.sum())} with pseudo-bulk padj<0.05 edged; "
                         f"figsize={FS}, axes rect {RECT}; labels {NOTE}")
plt.close(fig)
print("labels:", NOTE)
print("Bonferroni boundary -log10 p =", round(thr, 3), "; genes past p and |log2FC| but below min.pct:",
      int(((d.p_val_adj < 0.05) & (d.avg_log2FC.abs() > 0.25) & ~call).sum()))
print("PB-edged down/up:", int((d.pb & d.down).sum()), int((d.pb & d.up).sum()))
