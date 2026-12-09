#!/usr/bin/env python3
"""Figure S11D (trial v4): the 136 genes under a negative binomial mixed model with the animal as a random
effect (nebula 1.5.6 NBGMM, count ~ genotype + offset(log nCount_RNA) + (1|Sample)), mdx23 vs mdx52,
PN_L6_Htr2c (SV3, cw136_mixed_model.csv rows contrast == mdx23_vs_mdx52).

x = cell-wise Wilcoxon log2FC, y = nebula log2FC; both oriented as Figure 3B (mdx52 vs mdx23, i.e. the
negated ident.1 = mdx23 estimates). Filled by direction when nebula q (BH within the 136) < 0.05, open
gray otherwise. The single gene nebula flags as not converged after the HL refit (Herc1, code -10) is drawn
as a square. Same-format pair of Figure S10D (cell-wise against pseudo-bulk log2FC): page size, axes rectangle, key
rectangle and axis limit are those of plot_pair_log2fc.py (2026-09-29; before that the panel was a 2.205-in square).
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_v4_s11d_mixed_model.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import os, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov

ROOT = (os.environ["DMD_ROOT"])
S = DR.mirror("2026-09-29_cellwise_primary/results/server")
NC = drfig.counts(); N = NC["cw_called"]
MM, CW = f"{S}/cw136_mixed_model.csv", f"{S}/cw_full_mdx23_vs_mdx52.csv"
OUT = drfig.panel("v4_s11d_mixed_model")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import plot_pair_log2fc as PAIR
FS, RECT, LRECT = PAIR.FS, PAIR.RECT, PAIR.LRECT
C_DOWN, C_UP = "#E69F00", "#009E73"

mm = pd.read_csv(MM); mm = mm[mm.contrast == "mdx23_vs_mdx52"].set_index("gene")
assert len(mm) == N and (mm["ident.1"] == "mdx23").all() and (mm.reference == "mdx52").all()
cw = pd.read_csv(CW).set_index("gene").loc[mm.index]
df = pd.DataFrame({"x": -cw.avg_log2FC, "y": -mm.nebula_log2FC, "q": mm.nebula_q_BH136,
                   "dir": mm.canon_dir, "conv": mm.nebula_convergence})
df["sig"] = df.q < 0.05
df["nc"] = df.conv < 1          # nebula code 1 = converged; Herc1 carries -10 after the HL refit (SV3-b)
n_sig_d = int((df.sig & (df.dir == "DP140_loss_Down")).sum()); n_sig_u = int((df.sig & (df.dir == "DP140_loss_Up")).sum())
print("q<0.05 Down/Up:", n_sig_d, n_sig_u, "not converged:", int(df.nc.sum()), list(df.index[df.nc]))
same_sign = int((np.sign(df.x) == np.sign(df.y)).sum())
rho, _ = spearmanr(df.x, df.y)

figprov.apply_arial()
plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels
fig = plt.figure(figsize=FS)
ax = fig.add_axes(RECT); ax.set_box_aspect(1)
lim = PAIR.pair_lim()
ax.plot([-lim, lim], [-lim, lim], ls="--", color="#aaa", lw=0.9, label="y = x", zorder=1)
ax.axhline(0, color="#ddd", lw=0.6, zorder=0); ax.axvline(0, color="#ddd", lw=0.6, zorder=0)
for key, col, lab in [("DP140_loss_Down", C_DOWN, "lower in mdx52"), ("DP140_loss_Up", C_UP, "higher in mdx52")]:
    m = (df.dir == key) & df.sig & ~df.nc
    ax.scatter(df.x[m], df.y[m], s=9, color=col, edgecolor="white", lw=0.3, zorder=3,
               label=f"q < 0.05, {lab} ({int(((df.dir == key) & df.sig).sum())})")
m = ~df.sig & ~df.nc
ax.scatter(df.x[m], df.y[m], s=9, facecolor="none", edgecolor="#7f8c8d", lw=0.6, zorder=3, label=f"q ≥ 0.05 ({int((~df.sig).sum())})")
for _, r in df[df.nc].iterrows():
    fc = (C_DOWN if r.dir == "DP140_loss_Down" else C_UP) if r.sig else "none"
    ax.scatter([r.x], [r.y], s=14, marker="s", facecolor=fc, edgecolor="black", lw=0.5, zorder=4, label=f"not converged ({int(df.nc.sum())})")
ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
ax.set_xlabel("log2FC, cell-wise (mdx52 vs mdx23)", fontsize=6.5)
ax.set_ylabel("log2FC, mixed model\n(mdx52 vs mdx23)", fontsize=6.5)
ax.tick_params(labelsize=6)
ax.set_title(f"{N} genes, animal as random effect", fontsize=7)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
h, l = ax.get_legend_handles_labels()
lax = fig.add_axes(LRECT); lax.set_xticks([]); lax.set_yticks([]); lax.axis("off")
lax.legend(h, l, loc="center left", frameon=False, fontsize=6.5, labelspacing=1.0, borderaxespad=0)
herc = df[df.nc]
note = (f"R17 {DR.VARIANT} mirror. Supplementary build key S11A: nebula NBGMM on the {N}, mdx23 vs mdx52; q<0.05 (BH within the set) Down {n_sig_d}/{NC['cw_down']}, Up {n_sig_u}/{NC['cw_up']}, "
        f"total {n_sig_d + n_sig_u}/{N}; not converged {list(herc.index)}; same sign cell-wise vs nebula {same_sign}/{N}; "
        f"Spearman rho cell-wise vs nebula log2FC {rho:.3f}; lim={lim:.3f}; figsize={FS}")
figprov.save_figure(fig, OUT, inputs=[MM, CW], script=__file__, savefig_kwargs={"bbox_inches": None, "dpi": 600}, note=note)
plt.close(fig)
print(note)
print("x range", df.x.min(), df.x.max(), "y range", df.y.min(), df.y.max())
print("q>=0.05 genes:", sorted(df.index[~df.sig]))
