#!/usr/bin/env python3
"""Figure S10D (trial v4): cell-wise against per-mouse pseudo-bulk log2FC for the 136 genes, mdx23 vs mdx52,
PN_L6_Htr2c.

Takes the frame of Fig03/fig3e_log2fc_scatter.pdf (_S4C_log2fc_scatter.py): page 3.484 x 1.871 in, square
axes at the rectangle measured from that panel, symmetric limits (max |value| x 1.05), y = x dashed, zero
lines, key in the right half. Both axes oriented as Figure 3B: log2FC of mdx52 against mdx23
(cell-wise: -avg_log2FC, ident.1 = mdx23; pseudo-bulk: -log2FoldChange of DESeq2 mdx23 vs mdx52).
Colored by direction of the 136 call (orange lower, green higher in mdx52); black edge, pseudo-bulk
padj<0.05 (40). Spearman rho is printed and stored in the note, not drawn.
"""
import os, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov

ROOT = (os.environ["DMD_ROOT"])
CW = f"{ROOT}/Analysis/2026-09-29_cellwise_primary/results/server/cw_full_mdx23_vs_mdx52.csv"
PB = f"{ROOT}/Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"
CANON = f"{ROOT}/Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"
OUT = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels/v4_s10d_cw_vs_pb_log2fc"
FS = (3.484, 1.871)
RECT = [0.1528, 0.2050, 0.3597, 0.6698]      # square axes of the replaced panel
LRECT = [0.5364, 0.1469, 0.3597, 0.7862]     # its key axes
C_DOWN, C_UP = "#E69F00", "#009E73"

canon = pd.read_csv(CANON); canon = canon[canon.dp140_effect != "NS"].set_index("gene")
assert len(canon) == 136
cw = pd.read_csv(CW).set_index("gene").loc[canon.index]
pb = pd.read_csv(PB).set_index("gene").reindex(canon.index)
assert pb.log2FoldChange.notna().all()
df = pd.DataFrame({"x": -cw.avg_log2FC, "y": -pb.log2FoldChange, "padj": pb.padj, "dir": canon.dp140_effect})
df["pbsig"] = df.padj < 0.05
assert df.pbsig.sum() == 40
rho, p_rho = spearmanr(df.x, df.y)
rho_d, _ = spearmanr(df.x[df.dir == "DP140_loss_Down"], df.y[df.dir == "DP140_loss_Down"])
rho_u, _ = spearmanr(df.x[df.dir == "DP140_loss_Up"], df.y[df.dir == "DP140_loss_Up"])
same_sign = int((np.sign(df.x) == np.sign(df.y)).sum())

figprov.apply_arial()
fig = plt.figure(figsize=FS)
ax = fig.add_axes(RECT); ax.set_box_aspect(1)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import plot_pair_log2fc as PAIR
assert (FS, RECT, LRECT) == (PAIR.FS, PAIR.RECT, PAIR.LRECT)
lim = PAIR.pair_lim()          # one limit for this panel and the mixed-model panel (same-format pair)
ax.plot([-lim, lim], [-lim, lim], ls="--", color="#aaa", lw=0.9, label="y = x", zorder=1)
ax.axhline(0, color="#ddd", lw=0.6, zorder=0); ax.axvline(0, color="#ddd", lw=0.6, zorder=0)
for key, col, lab in [("DP140_loss_Down", C_DOWN, "lower in mdx52"), ("DP140_loss_Up", C_UP, "higher in mdx52")]:
    m = df.dir == key
    ax.scatter(df.x[m & ~df.pbsig], df.y[m & ~df.pbsig], s=9, color=col, edgecolor="white", lw=0.3, zorder=3,
               label=f"{lab} ({int(m.sum())})")
    ax.scatter(df.x[m & df.pbsig], df.y[m & df.pbsig], s=9, color=col, edgecolor="black", lw=0.5, zorder=4)
ax.scatter([], [], s=9, color="white", edgecolor="black", lw=0.5, label=f"pseudo-bulk padj < 0.05 ({int(df.pbsig.sum())})")
ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
ax.set_xlabel("log2FC, cell-wise (mdx52 vs mdx23)", fontsize=6.5)
ax.set_ylabel("log2FC, pseudo-bulk\n(mdx52 vs mdx23)", fontsize=6.5)
ax.tick_params(labelsize=6)
ax.set_title("136 genes, PN_L6_Htr2c", fontsize=7)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
h, l = ax.get_legend_handles_labels()
lax = fig.add_axes(LRECT); lax.set_xticks([]); lax.set_yticks([]); lax.axis("off")
lax.legend(h, l, loc="center left", frameon=False, fontsize=6.5, labelspacing=1.0, borderaxespad=0)
note = (f"Figure S10D trial v4: 136 genes, cell-wise vs PB log2FC (mdx52 vs mdx23); Spearman rho={rho:.4f} "
        f"(p={p_rho:.2e}, n=136); Down-113 rho={rho_d:.4f}; Up-23 rho={rho_u:.4f}; same sign {same_sign}/136; lim={lim:.3f}; figsize={FS}")
figprov.save_figure(fig, OUT, inputs=[CW, PB, CANON], script=__file__, savefig_kwargs={"bbox_inches": None, "dpi": 600}, note=note)
plt.close(fig)
print(note)
print("x range", df.x.min(), df.x.max(), "y range", df.y.min(), df.y.max())
