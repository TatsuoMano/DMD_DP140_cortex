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
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_v4_fig3b_cw_volcano.py: inputs from the mirror of --mirror VARIANT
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
CW = DR.mirror("2026-09-29_cellwise_primary/results/server/cw_full_mdx23_vs_mdx52.csv")
PB = DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")
CANON = DR.mirror(DS.F3)   # the signature of the mirror (old file name, new content)
OUT = drfig.panel("v4_fig3b_cw_volcano")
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
_, NS = DS.signature()
assert set(d.gene[call]) == set(canon.gene) and d.down.sum() == NS["down"] and d.up.sum() == NS["up"]
pb = pd.read_csv(PB).set_index("gene")
pbsig = set(pb.index[pb.padj < 0.05])
d["pb"] = call & d.gene.isin(pbsig)
print("signature genes with pseudo-bulk padj<0.05:", int(d.pb.sum()))

figprov.apply_arial(); plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels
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
import itertools
def _cross(p1, p2, p3, p4):
    """True when the segments p1-p2 and p3-p4 cross."""
    o = lambda a, b, c: np.sign((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))
    return o(p1, p2, p3) * o(p1, p2, p4) < 0 and o(p3, p4, p1) * o(p3, p4, p2) < 0
def _fewest_crossings(X, Y, ys, x0):
    """Order of the points to put on the slots ys (ascending) with the fewest leader crossings (ties: closest to the order by height)."""
    best = None
    for perm in itertools.permutations(range(len(X))):
        segs = [((x0, ys[k]), (X[i], Y[i])) for k, i in enumerate(perm)]
        key = (sum(_cross(*segs[a], *segs[b]) for a in range(len(segs)) for b in range(a + 1, len(segs))), sum(abs(k - i) for k, i in enumerate(perm)))
        if best is None or key < best[0]:
            best = (key, perm)
    return list(best[1]), best[0][0]
def _extent(g, xt, yt, ha):
    """Data-space extent (x0, x1) of a name drawn at (xt, yt)."""
    t = ax.text(xt, yt, g, fontsize=6, style="italic", ha=ha, va="center"); fig.canvas.draw()
    e = ax.transData.inverted().transform(t.get_window_extent()); t.remove()
    return e[0][0], e[1][0]
# Pde10a heads the left column: the longer legend labels reach the space right of its point.
ax.annotate(NOTE[0], (lab.X.values[0], lab.Y.values[0]), xytext=(-1.2, 52.5 if lab.Y.values[0] < 49.5 else 46.5), textcoords="data", fontsize=6, style="italic",
            color="#555", ha="left", va="center", zorder=6, arrowprops=LEAD)
rest = lab.iloc[1:]
# R24 (R-L2-22, 2026-12-10): eight leader lines from one column converged on the cluster, and the Grm3 and Hunk lines
# ended on the same spot from the same side. Six names now sit beside their points, each with its own short line;
# Grm3 and Hunk (points 1 pt apart) are reached from opposite sides. Positions in data units (main mirror).
PLACE = {"Camk2a": (-0.20, 24.0, "left"), "Hivep2": (-0.20, 20.0, "left"), "Grin2b": (-0.20, 16.0, "left"),
         "Hecw2": (0.84, 22.0, "left"), "Hunk": (0.84, 17.0, "left"), "Grm3": (0.60, 21.0, "right")}
for g, (xt_, yt_, ha_) in PLACE.items():
    if g not in rest.index:
        continue
    ax.text(xt_, yt_, g, fontsize=6, style="italic", color="#555", ha=ha_, va="center", zorder=6)
    ax.annotate("", (rest.loc[g].X, rest.loc[g].Y), xytext=(xt_ - 0.015 if ha_ == "left" else xt_ + 0.015, yt_), textcoords="data", zorder=6, arrowprops=LEAD)
rest = rest[~rest.index.isin(list(PLACE))]
for side, sub in [("L", rest[rest.X < 0]), ("R", rest[rest.X > 0])]:
    if not len(sub):
        continue
    sub = sub.sort_values("Y")
    n = len(sub)
    ys = np.linspace(11, 35, n) if side == "L" else np.linspace(24, 32, n)
    xt = -1.2 if side == "L" else 1.2
    ha = "left" if side == "L" else "right"
    ext = {g: _extent(g, xt, 0, ha) for g in sub.index}
    x0 = (max(e[1] for e in ext.values()) + 0.03) if side == "L" else (min(e[0] for e in ext.values()) - 0.03)
    order, ncross = _fewest_crossings(sub.X.values, sub.Y.values, ys, x0); sub = sub.iloc[order]
    print(f"leader lines, side {side}: order {list(sub.index)}, crossings {ncross}")
    for (g, r), yt in zip(sub.iterrows(), ys):
        ax.text(xt, yt, g, fontsize=6, style="italic", color="#555", ha=ha, va="center", zorder=6)
        xe = ext[g][1] + 0.015 if side == "L" else ext[g][0] - 0.015
        ax.plot([xe, x0], [yt, yt], lw=LEAD["lw"], color=LEAD["color"], zorder=6, solid_capstyle="butt")
        ax.annotate("", (r.X, r.Y), xytext=(x0, yt), textcoords="data", zorder=6, arrowprops=LEAD)
ax.set_xlabel("log2FC (mdx52 vs mdx23)", fontsize=6.5)
ax.set_ylabel("−log10 p (cell-wise Wilcoxon)", fontsize=6.5, labelpad=2.5)   # R23 (RV-54): the title started 1.2 pt left of the page
ax.set_title(f"mdx23 vs mdx52, PN_L6_Htr2c\n{int(call.sum())} genes, cell-wise", fontsize=7)
ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="none", framealpha=1, borderpad=0.2, fontsize=6, handlelength=1, labelspacing=0.3, borderaxespad=0.2)
ax.tick_params(labelsize=6); ax.tick_params(axis="y", pad=2)   # R23 (RV-54); the axes rectangle (shared with Supplementary Fig. 11b) is unchanged
figprov.save_figure(fig, OUT, inputs=[CW, PB, CANON], script=__file__, savefig_kwargs={"bbox_inches": None, "dpi": 600},
                    note=f"Figure 4a (R17, {DR.VARIANT} mirror): cell-wise volcano, mdx23 vs mdx52, PN_L6_Htr2c; {int(call.sum())} colored "
                         f"({int(d.down.sum())} down, {int(d.up.sum())} up in mdx52), {int(d.pb.sum())} with pseudo-bulk padj<0.05 edged; "
                         f"figsize={FS}, axes rect {RECT}; labels {NOTE}")
plt.close(fig)
print("labels:", NOTE)
print("Bonferroni boundary -log10 p =", round(thr, 3), "; genes past p and |log2FC| but below min.pct:",
      int(((d.p_val_adj < 0.05) & (d.avg_log2FC.abs() > 0.25) & ~call).sum()))
print("PB-edged down/up:", int((d.pb & d.down).sum()), int((d.pb & d.up).sum()))
