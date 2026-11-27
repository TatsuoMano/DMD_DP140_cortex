#!/usr/bin/env python3
"""Figure S10F (trial v4): leave-one-mouse-out cell-wise re-runs of the mdx23-vs-mdx52 test in PN_L6_Htr2c (SV2).

For each of the 8 mdx23/mdx52 animals left out: the number of the 136 genes that pass the same definition
again (stacked: Down-113 orange, Up-23 green) and the number whose log2FC keeps the sign of the 136 call
(black tick). Counts come from cw_loo_by_mouse.csv and are re-derived from cw_loo_by_mouse_long.csv (asserted equal).

Frame of composite_nc_trial/panels/s10f_loo_reproducibility.pdf (_S4E_loo_reproducibility.py): page
3.484 x 1.871 in, the same axes rectangle (fixed with fig.add_axes), type sizes, one row per unit on y,
key inside the axes on an empty band above the rows.
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_v4_s10f_cw_loo.py: inputs from the mirror of --mirror VARIANT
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
NC = drfig.counts(); N = NC["cw_called"]
SUM, LONG = f"{S}/cw_loo_by_mouse.csv", f"{S}/cw_loo_by_mouse_long.csv"
OUT = drfig.panel("v4_s10f_cw_loo")
FS = (3.484, 1.871)
RECT = [0.1292, 0.1841, 0.8588, 0.7117]
C_DOWN, C_UP = "#E69F00", "#009E73"
COL_G = {"mdx23": "#3b6db5", "mdx52": "#c0392b"}

s = pd.read_csv(SUM).set_index("excluded_mouse")
l = pd.read_csv(LONG)
l["kept"] = l.def136 == l.canon_dir
l["sign"] = np.sign(l.avg_log2FC) == np.where(l.canon_dir == "DP140_loss_Down", 1, -1)
g = l.groupby("excluded_mouse")
chk = pd.DataFrame({"down": g.apply(lambda t: (t.kept & (t.canon_dir == "DP140_loss_Down")).sum(), include_groups=False),
                    "up": g.apply(lambda t: (t.kept & (t.canon_dir == "DP140_loss_Up")).sum(), include_groups=False),
                    "sign": g.sign.sum(), "n": g.size()})
assert (chk.n == N).all()
assert (chk.down == s.kept_down113).all() and (chk.up == s.kept_up23).all() and (chk.sign == s.sign_preserved_136).all()
assert (s.kept_down113 + s.kept_up23 == s.kept_136_same_def).all()
kept8 = int((l.groupby("gene").kept.sum() == 8).sum())

figprov.apply_arial()
fig = plt.figure(figsize=FS)
ax = fig.add_axes(RECT)
mice = list(s.index)
y = np.arange(len(mice))
ax.barh(y, s.kept_down113, height=0.62, color=C_DOWN, edgecolor="none", label=f"Down-{NC['cw_down']} called again")
ax.barh(y, s.kept_up23, left=s.kept_down113, height=0.62, color=C_UP, edgecolor="none", label=f"Up-{NC['cw_up']} called again")
for yi, tot in zip(y, s.kept_136_same_def):
    ax.text(tot + 1.5, yi, f"{tot}", va="center", ha="left", fontsize=6)
ax.plot(s.sign_preserved_136, y, "|", ms=7, mew=1.3, color="black", label="log2FC sign kept")
ax.set_yticks(y); ax.set_yticklabels(mice, fontsize=6)
for t, m in zip(ax.get_yticklabels(), mice): t.set_color(COL_G[s.loc[m, "genotype_excluded"]])
ax.set_ylim(len(mice) - 0.4, -1.9)            # rows top to bottom; empty band on top for the key
ax.set_xlim(0, N * 142 / 136)   # R17: same margin beyond the set size as before (142 for 136)
ax.set_xticks([t for t in range(0, N, 20) if N - t >= 10] + [N])
ax.set_xlabel(f"genes of the {N}", fontsize=6.5)
ax.tick_params(labelsize=6)
ax.set_title(f"{N} genes, cell-wise re-run with one animal left out", fontsize=7)
ax.legend(fontsize=6, frameon=False, loc="upper left", ncol=3, handlelength=1.0, borderaxespad=0.2, columnspacing=1.2)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
note = (f"R17 {DR.VARIANT} mirror. Supplementary build key S10E: LOO x8 cell-wise; kept (down/up/total) "
        + "; ".join(f"{m} {s.loc[m,'kept_down113']}/{s.loc[m,'kept_up23']}/{s.loc[m,'kept_136_same_def']}" for m in mice)
        + f"; sign kept {int(s.sign_preserved_136.min())}-{int(s.sign_preserved_136.max())}/{N}; genes kept in 8/8 runs {kept8}; figsize={FS}")
figprov.save_figure(fig, OUT, inputs=[SUM, LONG], script=__file__, savefig_kwargs={"bbox_inches": None}, note=note)
plt.close(fig)
print(note)
