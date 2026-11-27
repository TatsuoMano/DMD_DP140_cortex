#!/usr/bin/env python3
"""Figure S10E (trial v4): overlap of the genes called in the three cell-wise contrasts in PN_L6_Htr2c
(SV1 full tables; call = Bonferroni p<0.05, |log2FC|>0.25, max pct >= 0.1, the definition of the 136).

Replaces composite_nc_trial/panels/s10b_3set_venn.pdf (pseudo-bulk DESeq2 contrasts, _S4D_3set_venn.py):
same page size (3.484 x 1.871 in), axes rectangle, circle order and colors (mdx52 vs WT slate, mdx23 vs WT
white with gray hatching, mdx23 vs mdx52 red), type sizes.
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_v4_s10e_cw_3set.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib_venn import venn3
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov

ROOT = (os.environ["DMD_ROOT"])
S = DR.mirror("2026-09-29_cellwise_primary/results/server")
CANON = DR.mirror(DS.F3)
OUT = drfig.panel("v4_s10e_cw_3set")
FS = (3.484, 1.871)
RECT = [0.1778, 0.0223, 0.6444, 0.8179]
FILES = [("mdx52 vs WT", f"{S}/cw_full_mdx52_vs_WT.csv"),
         ("mdx23 vs WT", f"{S}/cw_full_mdx23_vs_WT.csv"),
         ("mdx23 vs mdx52", f"{S}/cw_full_mdx23_vs_mdx52.csv")]
sets = []
for lab, fn in FILES:
    d = pd.read_csv(fn)
    call = (d.p_val_adj < 0.05) & (d.avg_log2FC.abs() > 0.25) & (np.maximum(d["pct.1"], d["pct.2"]) >= 0.1)
    sets.append(set(d.gene[call]))
canon = pd.read_csv(CANON)
assert sets[2] == set(canon.gene[canon.dp140_effect != "NS"])
print("set sizes (mdx52 vs WT, mdx23 vs WT, mdx23 vs mdx52):", [len(s) for s in sets])
a, b, c = sets
regions = {"mdx52_vs_WT_only": len(a - b - c), "mdx23_vs_WT_only": len(b - a - c), "mdx23_vs_mdx52_only": len(c - a - b),
           "mdx52WT_and_mdx23WT_only": len((a & b) - c), "mdx52WT_and_direct_only": len((a & c) - b),
           "mdx23WT_and_direct_only": len((b & c) - a), "all_three": len(a & b & c), "union": len(a | b | c)}

figprov.apply_arial()
fig = plt.figure(figsize=FS)
ax = fig.add_axes(RECT)
labels = [f"{lab.splitlines()[0]} ({len(s)})" + ("\n" + lab.splitlines()[1] if "\n" in lab else "") for (lab, _), s in zip(FILES, sets)]
v = venn3(sets, set_labels=labels, ax=ax, set_colors=("#34495e", "#ffffff", "#c0392b"), alpha=0.45)
for _id in ("010", "110", "011", "111"):
    pt = v.get_patch_by_id(_id)
    if pt is not None: pt.set_hatch("////"); pt.set_edgecolor("#7f8c8d"); pt.set_linewidth(0.4)
for t in (v.set_labels or []):
    if t: t.set_fontsize(6)
for t in (v.subset_labels or []):
    if t: t.set_fontsize(6.5)
ax.set_title("Cell-wise Wilcoxon contrasts, PN_L6_Htr2c\n(Bonferroni p < 0.05, |log2FC| > 0.25)", fontsize=7)
figprov.save_figure(fig, OUT, inputs=[fn for _, fn in FILES] + [CANON], script=__file__, savefig_kwargs={"bbox_inches": None},
                    note=f"R17 {DR.VARIANT} mirror. Supplementary build key S10C: overlap of cell-wise calls, sizes {'/'.join(str(len(s)) for s in sets)}; regions {regions}; figsize={FS}")
plt.close(fig)
print(regions)
