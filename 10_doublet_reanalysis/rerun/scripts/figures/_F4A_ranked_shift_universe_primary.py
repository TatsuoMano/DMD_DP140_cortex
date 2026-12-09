#!/usr/bin/env python3
"""Figure S20A build key (final Figure S14A), trial v4 R6 2026-10-13: class shift on the per-animal pseudo-bulk
rankings with the expressed-gene universe as the primary comparison (author decision 2026-10-13,
the edit list of 2026-10-13).

Left (primary): class mean minus rest of the DESeq2 Wald statistic against all other expressed genes (MGI strict
one-to-one keepU, universe 7,687), three contrasts, with the two-sided Wilcoxon rank-sum p above each bar
("n.s." when p >= 0.05). Right (sensitivity): the expression-matched shift with its one-sided empirical p
(20 baseMean bins, 20,000 draws, seed 5), the content of the left panel of the previous version.

Input: Analysis/2026-09-24_mgi_strict_orthology/results/class_tests_A_matched_draws20000.tsv (analysis_02), whose
ranksum_p is scipy.stats.mannwhitneyu(class, rest) with the default two-sided alternative
(analysis_02_class_tests.py line 101). The previous panel script _F4A_ranked_shift_keepU.py and its output
Fig04/fig4a_ranked_shift_three_contrasts.pdf are left untouched; this one writes a new stem in the v4 panels folder.
Page (6.85 x 2.205 in) and the two axes rectangles are those of Figure 5A (measured from the previous per-animal
panel), so the composite cell does not move and the pair Figure 5A / Figure S20A stays the same size.
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Manuscript/Figures/figures_for_final/_F4A_ranked_shift_universe_primary.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import argparse
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
sys.path.insert(0, os.path.join(DR.DMD_ROOT, "Manuscript/Figures/figures_for_final"))   # R17: _pfmt.py of the original folder
from _pfmt import pfmt, arial_mathtext
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

ROOT = (os.environ["DMD_ROOT"])
IN = DR.mirror("2026-09-24_mgi_strict_orthology/results/class_tests_A_matched_draws20000.tsv")
MODE = "strict_keepU"
OUT = "v4_s20a_pa_class_shift_universe"
RECT_L = [0.0923, 0.151, 0.4606, 0.7134]
RECT_R = [0.6388, 0.151, 0.3290, 0.7134]

ap = argparse.ArgumentParser(); ap.add_argument("--figsize", nargs=2, type=float, default=(6.85, 2.205)); ap.add_argument("--out", default=OUT)
A_ = ap.parse_args(); FS = tuple(A_.figsize); A_.out = drfig.panel(A_.out); NU = len(DS.universe5())
figprov.apply_arial()
plt.rcParams.update({"pdf.fonttype": 42, "axes.unicode_minus": True})
arial_mathtext()
from _psup import ptext   # R22 (R-L2-76): exponent kept against its mantissa in the rotated p labels

d = pd.read_csv(IN, sep="\t")
d = d[d["mode"] == MODE].copy()
assert len(d) == 12 and (d.universe == NU).all(), f"expected 3 contrasts x 4 sets for mode {MODE}"
d["unmatched_shift"] = d.mean_stat_in - d.mean_stat_out
sets = ["SFARI", "SynGO", "SynGO_post_only", "GENCC"]; lab = ["SFARI 1+2", "SynGO", "SynGO\npostsynaptic-only", "GenCC NDD"]
cons = ["mdx23_vs_WT (DP427 loss)", "mdx52_vs_WT (DP427+DP140 loss)", "mdx23_vs_mdx52 (DP140 step)"]
clab = ["mdx23 vs WT (Dp427 loss)", "mdx52 vs WT (Dp427 + Dp140 loss)", "mdx23 vs mdx52 (Dp140-loss step)"]
hat = ["////", None, None]; face = ["white", "#34495e", "#c0392b"]; edge = ["#7f8c8d", "black", "black"]
x = np.arange(len(sets)); w = 0.26
drawn = []


def bars(ax, col, pcol, off, panel, fs_tick):
    for i, c in enumerate(cons):
        sub = d[d.contrast == c].set_index("set").loc[sets]
        ax.bar(x + (i - 1) * w, sub[col], w, color=face[i], edgecolor=edge[i], hatch=hat[i], lw=0.4, label=clab[i])
        for xi, (k, v, p) in enumerate(zip(sets, sub[col], sub[pcol])):
            t = pfmt(p) if p < 0.05 else "n.s."
            if p < 0.05: ptext(ax, xi + (i - 1) * w, max(v, 0) + off, p, ha="center", fontsize=6, rotation=90, va="bottom")
            else: ax.text(xi + (i - 1) * w, max(v, 0) + off, t, ha="center", fontsize=6, rotation=90, va="bottom")
            drawn.append((panel, c, k, v, p, t))
    ax.axhline(0, color="black", lw=0.6); ax.set_xticks(x); ax.set_xticklabels(lab, fontsize=fs_tick)
    ax.tick_params(labelsize=6.5); ax.tick_params(axis="x", labelsize=fs_tick)   # R23 (RV-53): tick sizes of Fig. 5a
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)


fig = plt.figure(figsize=FS)
ax = fig.add_axes(RECT_L)
bars(ax, "unmatched_shift", "ranksum_p", 0.008, "left", 7)   # R23 (RV-53): 8 -> 7 pt as Fig. 5a
ax.set_xlim(-0.579, 3.579); ax.set_ylim(-0.05, 1.0)
ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])   # R23 (RV-57 pair): the axis line and ticks run the full height of the axes, as in Fig. 5a
ax.set_ylabel("mean Wald statistic, class minus rest\n(all expressed genes)", fontsize=7)   # R23 (RV-53)
ax.legend(fontsize=6, frameon=False, loc="upper left", borderaxespad=0.2)
ax.set_title("Per-animal pseudo-bulk rankings, against all expressed genes\n"
             "(positive = lower in the genotype lacking more isoforms)", fontsize=7, loc="left")   # R23 (RV-53)

ax = fig.add_axes(RECT_R)
bars(ax, "matched_shift", "matched_p", 0.006, "right", 7)
ax.set_xlim(-0.45, 3.45); ax.set_ylim(-0.06, 0.33)
ax.set_ylabel("shift of mean Wald statistic\nvs expression-matched genes", fontsize=7)   # R23 (RV-53)
ax.set_title("Expression-matched shift", fontsize=7, loc="left")   # R23 (RV-53)

figprov.save_figure(fig, A_.out, inputs=[IN], script=__file__, savefig_kwargs={"bbox_inches": None},
                    note=(f"R17 {DR.VARIANT} mirror. Supplementary build key S20A: left, class mean minus rest of the DESeq2 Wald statistic "
                          f"against all expressed genes (mode {MODE}, universe {NU:,}) with two-sided Wilcoxon rank-sum p; right, "
                          f"expression-matched shift with one-sided empirical p (20,000 draws, 20 bins, seed 5); figsize={FS}, "
                          f"axes {RECT_L} / {RECT_R} as Figure 5A"),
                    extra={"mode": MODE, "draws": 20000, "primary": "rank-sum, all expressed genes",
                           "p_label_format": "_pfmt.pfmt (2 significant digits; m x 10^e below 0.001); n.s. if p >= 0.05"})
plt.close(fig)
for panel, c, k, v, p, t in drawn:
    print(f"{panel:<6}{c:<32}{k:<17}value {v:+.3f}  p {p:.4g}  label {t}")
