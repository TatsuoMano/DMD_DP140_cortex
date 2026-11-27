#!/usr/bin/env python3
"""Figure 3C (2026-09-04): per-mouse pseudobulk CPM of the 12 genes with the smallest padj in the direct
mdx23-vs-mdx52 DESeq2 contrast in PN_L6_Htr2c. Data: Analysis/2026-09-03_full_reaudit/K_pb_modules/data/PB_top12_per_mouse_cpm.csv
(computed on ncnp-trx40 by server_scripts/pb_top12_per_mouse.R: per-animal summed counts / total UMIs x 1e6)."""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Manuscript/Figures/figures_for_final/_F3C_per_mouse_PB_top12.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import os, sys, argparse, numpy as np, pandas as pd
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT = (os.environ["DMD_ROOT"]); K = DR.mirror("2026-09-03_full_reaudit/K_pb_modules")
OUT = None   # R17: --out required
d = pd.read_csv(f"{K}/data/PB_top12_per_mouse_cpm.csv")
tiers = pd.read_csv(DR.mirror("2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv")).set_index("gene")
order = [g.strip() for g in open(f"{K}/genesets/{DS.mod('PB_top12_by_padj')}.txt") if g.strip()]
direction = {g: ("Down" if tiers.loc[g.upper(), "PB_log2FC_mdx23_vs_mdx52"] > 0 else "Up") for g in order}
COL = {"WT": "#7f8c8d", "mdx23": "#3b6db5", "mdx52": "#c0392b"}; rng = np.random.default_rng(3)
ap = argparse.ArgumentParser(); ap.add_argument("--figsize", nargs=2, type=float); ap.add_argument("--out"); A_ = ap.parse_args(); A_.out = drfig.panel(A_.out)
FS = tuple(A_.figsize) if A_.figsize else (12.5, 5.0)
figprov.apply_arial()
NR, NC = (4, 3) if FS[0] / FS[1] < 1.6 else (2, 6)   # square-ish cell (NC 5x6 units): 4 rows of 3
fig, axes = plt.subplots(NR, NC, figsize=FS, constrained_layout=True, sharex=True); axes = axes.ravel()   # sharex: genotype labels on the bottom row only, so the rows get the height (2026-09-25)
mono = 0
for ax, g in zip(axes, order):
    sub = d[d.gene == g]; means = sub.groupby("Condition").cpm.mean()
    for i, c in enumerate(["WT", "mdx23", "mdx52"]):
        v = sub.loc[sub.Condition == c, "cpm"].values
        ax.scatter(np.full(len(v), i) + rng.uniform(-0.14, 0.14, len(v)), v, color=COL[c], s=12, edgecolor="black", lw=0.3, zorder=3)
        ax.hlines(v.mean(), i - 0.28, i + 0.28, color="black", lw=1.1, zorder=4)
    if (means["WT"] > means["mdx23"] > means["mdx52"]) or (means["WT"] < means["mdx23"] < means["mdx52"]): mono += 1
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["WT", "mdx23", "mdx52"], fontsize=6, rotation=45, ha="right"); ax.tick_params(axis="y", labelsize=6, pad=1)
    ax.set_title(f"{g}", fontsize=7, style="italic", pad=2)
    ax.set_ylim(0, sub.cpm.max() * 1.18)
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))   # r4c: 1,000 as in the text
    for s in ("top", "right"): ax.spines[s].set_visible(False)
fig.supylabel("CPM per animal", fontsize=6.5)   # one label for the grid; the per-row labels were clipped at the panel edge (2026-09-25)
figprov.save_figure(fig, A_.out or OUT, inputs=[f"{K}/data/PB_top12_per_mouse_cpm.csv"], script=__file__, note=f"R17 {DR.VARIANT} mirror. Supplementary build key S19A: PB top-12 per-mouse CPM {order}; figsize={FS}", savefig_kwargs={"bbox_inches": None})
print("genes:", order); print("strictly monotonic WT>mdx23>mdx52 (or reverse):", mono)
for g in order:
    sub = d[d.gene == g].groupby("Condition").cpm.mean(); print(f"  {g:8s} WT {sub['WT']:.0f}  mdx23 {sub['mdx23']:.0f}  mdx52 {sub['mdx52']:.0f}")
