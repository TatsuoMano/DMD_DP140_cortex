#!/usr/bin/env python3
"""Figure 5A (trial v4, R6 2026-10-13): class shift on the cell-wise rankings with the expressed-gene universe as
the primary comparison (author decision 2026-10-13, the edit list of 2026-10-13).

Left (primary): class mean minus rest of the signed cell-wise Wilcoxon z per gene, against all other expressed
genes (universe 7,687), three contrasts, with the two-sided Wilcoxon rank-sum p above each bar ("n.s." when
p >= 0.05). Right (sensitivity): the detection-matched shift with its one-sided empirical p (20 detection bins,
20,000 draws), the content of the left panel of the previous version.

The previous script (plot_v4_fig5a_cw_class_shift.py, snapshot 04a0e8c60711) is left untouched; this one writes a
new stem. Page (6.85 x 2.205 in) and the two axes rectangles are those of the previous panel, so the composite
cell does not move. Same classes (four; G2P DD is in Supplementary Data 9 but not drawn, as before), colors,
hatching and bar width. p labels use figures_for_final/_pfmt.py (two significant digits, m x 10^e below 0.001,
Arial mathtext), as the per-animal counterpart does.
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_v4_fig5a_cw_class_shift_universe.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.expanduser("~/bin"))
import figprov
ROOT = (os.environ["DMD_ROOT"])
sys.path.insert(0, f"{ROOT}/Manuscript/Figures/figures_for_final")
from _pfmt import pfmt as _pfmt0, arial_mathtext
def pfmt(p, prefix="p=", sig=2):
    """_pfmt.pfmt with trailing zeros kept between 0.001 and 1 (two significant digits: 0.020, not 0.02)."""
    return (prefix + f"{float(p):#.{sig}g}") if 0.001 <= float(p) < 1 else _pfmt0(p, prefix=prefix, sig=sig)

LD = DR.mirror("2026-09-29_cellwise_primary/results/LD")
SUMMARY = f"{LD}/G2_class_tests_main_summary.tsv"     # matched shift, matched p, rank-sum p (main setting)
ALL = f"{LD}/G2_class_tests_all.tsv"                   # class mean and non-class mean (main setting rows)
OUT = drfig.panel("v4_fig5a_cw_class_shift_universe")
FS = (6.85, 2.205)
RECT_L = [0.0923, 0.151, 0.4606, 0.7134]
RECT_R = [0.6388, 0.151, 0.3290, 0.7134]

figprov.apply_arial()
plt.rcParams.update({"pdf.fonttype": 42, "axes.unicode_minus": True})
arial_mathtext()
from _psup import ptext   # R23 (R-L2-76 form, as Supplementary Fig. 15a): exponent kept against its mantissa in the rotated p labels

s = pd.read_csv(SUMMARY, sep="\t")
a = pd.read_csv(ALL, sep="\t")
a = a[a.setting == "main"]
NU = len(DS.universe5())
assert len(s) == 15 and len(a) == 15 and (s.universe == NU).all()
m = s.merge(a[["contrast", "set", "mean_stat_in", "mean_stat_out", "matched_shift", "matched_p_one_sided", "ranksum_p_two_sided"]],
            on=["contrast", "set"], suffixes=("", "_all"))
assert np.allclose(m.matched_shift, m.matched_shift_all) and np.allclose(m.matched_p_one_sided, m.matched_p_one_sided_all)
assert np.allclose(m.ranksum_p_two_sided, m.ranksum_p_two_sided_all)
m["unmatched_shift"] = m.mean_stat_in - m.mean_stat_out

sets = ["SFARI", "SynGO", "SynGO_post_only", "GENCC"]
lab = ["SFARI 1+2", "SynGO", "SynGO\npostsynaptic-only", "GenCC NDD"]
cons = ["Dp427-only step (mdx23 vs WT)", "mdx52 vs WT", "Dp140-loss step (mdx23 vs mdx52)"]
clab = ["mdx23 vs WT (Dp427 loss)", "mdx52 vs WT (Dp427 + Dp140 loss)", "mdx23 vs mdx52 (Dp140-loss step)"]
hat = ["////", None, None]; face = ["white", "#34495e", "#c0392b"]; edge = ["#7f8c8d", "black", "black"]
x = np.arange(len(sets)); w = 0.26
drawn = []


def bars(ax, col, pcol, off, panel, fs_tick):
    for i, c in enumerate(cons):
        sub = m[m.contrast == c].set_index("set").loc[sets]
        ax.bar(x + (i - 1) * w, sub[col], w, color=face[i], edgecolor=edge[i], hatch=hat[i], lw=0.4, label=clab[i])
        for xi, (k, v, p) in enumerate(zip(sets, sub[col], sub[pcol])):
            # R22 (R-L2-12, 2026-12-09): no draw of 20,000 reached the observed shift, so the empirical p sits at its
            # floor 1/20,001; printed as the bound "p<5×10⁻⁵" rather than the point value "p=5.0×10⁻⁵"
            t = (r"p<$5\times10^{-5}$" if (pcol == "matched_p_one_sided" and p <= 1.0 / 20001 * (1 + 1e-6))
                 else (pfmt(p) if p < 0.05 else "n.s."))
            if t.startswith("p<"): ptext(ax, xi + (i - 1) * w, max(v, 0) + off, 5e-5, prefix="p<", sig=1, ha="center", fontsize=6, rotation=90, va="bottom")   # R23: "p<5×10" with "−5" attached
            elif p < 0.001: ptext(ax, xi + (i - 1) * w, max(v, 0) + off, p, ha="center", fontsize=6, rotation=90, va="bottom")   # R23: m×10 with the exponent attached, as Supplementary Fig. 15a
            else: ax.text(xi + (i - 1) * w, max(v, 0) + off, t, ha="center", fontsize=6, rotation=90, va="bottom")
            drawn.append((panel, c, k, v, p, t))
    ax.axhline(0, color="black", lw=0.6); ax.set_xticks(x); ax.set_xticklabels(lab, fontsize=fs_tick)
    ax.tick_params(labelsize=6.5); ax.tick_params(axis="x", labelsize=fs_tick)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)


fig = plt.figure(figsize=FS)
ax = fig.add_axes(RECT_L)
bars(ax, "unmatched_shift", "ranksum_p_two_sided", 0.015, "left", 7)   # R22 (R-L2-63): 8 pt -> 7 pt; the composite scales this page by 1.035, so 7 pt prints at 7.2 pt
ax.set_xlim(-0.579, 3.579); ax.set_ylim(-0.1, 1.85)
ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8])   # R23 (RV-57): the axis line and ticks run the full height of the axes, so the
# two plot areas have the same height (the line used to end at 0.8, half the height of the right one); the key and the p labels stay inside
ax.set_ylabel("mean cell-wise z, class minus rest\n(all expressed genes)", fontsize=7)
ax.legend(fontsize=6, frameon=False, loc="upper left", borderaxespad=0.2)
ax.set_title("Cell-wise rankings, against all expressed genes\n"
             "(positive = lower in the genotype lacking more isoforms)", fontsize=7, loc="left")

ax = fig.add_axes(RECT_R)
bars(ax, "matched_shift", "matched_p_one_sided", 0.01, "right", 7)
ax.set_xlim(-0.45, 3.45); ax.set_ylim(-0.1, 0.6)
ax.set_ylabel("shift of mean cell-wise z\nvs detection-matched genes", fontsize=7)
ax.set_title("Detection-matched shift", fontsize=7, loc="left")

figprov.save_figure(fig, OUT, inputs=[SUMMARY, ALL], script=__file__, savefig_kwargs={"bbox_inches": None},
                    note=(f"Figure 5a (R17, {DR.VARIANT} mirror): left, class mean minus rest of the cell-wise Wilcoxon z against all "
                          f"expressed genes (universe {NU:,}) with two-sided rank-sum p; right, detection-matched shift with "
                          "one-sided empirical p (20 detection bins, 20,000 draws); SFARI 1+2 / SynGO / SynGO post-only / "
                          f"GenCC NDD, three contrasts, LD G2 main setting; page {FS}, axes {RECT_L} / {RECT_R}"),
                    extra={"setting": "main", "classes_drawn": sets, "primary": "rank-sum, all expressed genes",
                           "p_label": "_pfmt.pfmt (2 significant digits; m x 10^e below 0.001); n.s. if p >= 0.05; matched p at the floor 1/20,001 printed as p<5x10^-5 (R22)"})
plt.close(fig)
for panel, c, k, v, p, t in drawn:
    print(f"{panel:<6}{c:<34}{k:<17}value {v:+.3f}  p {p:.4g}  label {t}")
