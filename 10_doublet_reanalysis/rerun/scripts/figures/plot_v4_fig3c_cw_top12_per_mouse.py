#!/usr/bin/env python3
"""Figure 3C (trial v4): per-mouse pseudo-bulk CPM of the 12 genes of the 136 with the smallest
cell-wise mdx23-vs-mdx52 p in PN_L6_Htr2c (SV5, cw_top12_per_mouse_cpm.csv, rank order from its cw_rank).

Replaces Fig03/fig3c_per_mouse_pb_top12.pdf (_F3C_per_mouse_PB_top12.py): same page size
(2.884 x 2.846 in), the same 4 x 3 axes rectangles (measured after that script's layout, fixed here with
fig.add_axes), type sizes, genotype colors, jitter seed, bar = group mean, y from 0 to 1.18 x max.
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_v4_fig3c_cw_top12_per_mouse.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.ticker
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov

ROOT = (os.environ["DMD_ROOT"])
SRC = DR.mirror("2026-09-29_cellwise_primary/results/server/cw_top12_per_mouse_cpm.csv")
OUT = drfig.panel("v4_fig3c_cw_top12_per_mouse")
FS = (2.884, 2.846)
XS = [0.1448, 0.4501, 0.7793]; YS = [0.8054, 0.5791, 0.3528, 0.1264]; W, H = 0.2062, 0.1456
COL = {"WT": "#7f8c8d", "mdx23": "#3b6db5", "mdx52": "#c0392b"}
rng = np.random.default_rng(3)

d = pd.read_csv(SRC)
order = d.drop_duplicates("gene").sort_values("cw_rank").gene.tolist()
assert len(order) == 12 and d.groupby("gene").size().eq(12).all()
figprov.apply_arial()
fig = plt.figure(figsize=FS)
rows = []
for k, g in enumerate(order):
    r, c = divmod(k, 3)
    ax = fig.add_axes([XS[c], YS[r], W, H])
    sub = d[d.gene == g]
    for i, cnd in enumerate(["WT", "mdx23", "mdx52"]):
        v = sub.loc[sub.Condition == cnd, "cpm"].values
        ax.scatter(np.full(len(v), i) + rng.uniform(-0.14, 0.14, len(v)), v, color=COL[cnd], s=12, edgecolor="black", lw=0.3, zorder=3)
        ax.hlines(v.mean(), i - 0.28, i + 0.28, color="black", lw=1.1, zorder=4)
        rows.append((g, cnd, len(v), v.mean(), v.std(ddof=1)))
    ax.set_xlim(-0.408, 2.408); ax.set_xticks([0, 1, 2])
    if r == 3:
        ax.set_xticklabels(["WT", "mdx23", "mdx52"], fontsize=6, rotation=45, ha="right")
    else:
        ax.set_xticklabels([])
    ax.tick_params(axis="y", labelsize=6, pad=1)
    ax.set_title(g, fontsize=7, style="italic", pad=2)
    ax.set_ylim(0, sub.cpm.max() * 1.18)
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    for s in ("top", "right"): ax.spines[s].set_visible(False)
fig.text(0.012, 0.5, "CPM per animal", rotation=90, ha="left", va="center", fontsize=6.5)
figprov.save_figure(fig, OUT, inputs=[SRC], script=__file__, savefig_kwargs={"bbox_inches": None},
                    note=f"Figure 4b (R17, {DR.VARIANT} mirror): per-mouse PB CPM of the 12 signature genes with the smallest cell-wise p; order {order}; figsize={FS}")
plt.close(fig)
print("order:", order)
for g, cnd, n, m, sd in rows: print(f"  {g:8s} {cnd:5s} n={n} mean={m:.1f} sd={sd:.1f}")
