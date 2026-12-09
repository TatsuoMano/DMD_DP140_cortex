#!/usr/bin/env python3
"""Figure 7A (trial v4): regulon activity (AUCell) across PN_L6_Htr2c nuclei, mdx23 vs mdx52, all 192 regulons.
Source: results/LC/G11a_regulon_cellwise_all.tsv, contrast == "mdx23_vs_mdx52" (192 rows).
x = Cohen's d over nuclei, mdx52 minus mdx23 (the table's cohen_d_nuclei is mdx23 minus mdx52, so its sign is reversed);
y = -log10 of the BH q of the Wilcoxon test (wilcox_q). The 50 regulons at q<0.05 are coloured by direction
(lower in mdx52 orange, higher in mdx52 green, as in Figure 3B); the 13 candidate regulons (candidate13) have a black edge.
Named (stage 3 rule): Hivep2, Zfp148, the regulons at mixed-model q<0.05 and the four with the smallest Wilcoxon q. Dotted line: q = 0.05. 56 x 56 mm.
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_v4_fig7a_regulon_cellwise.py: inputs from the mirror of --mirror VARIANT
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
SRC = DR.mirror("2026-09-29_cellwise_primary/results/LC/G11a_regulon_cellwise_all.tsv")
OUT = drfig.panel("v4_fig7a_regulon_cellwise")
FS = (56 / 25.4, 56 / 25.4); RECT = [0.15, 0.155, 0.81, 0.70]
C_DOWN, C_UP, C_BG = "#E69F00", "#009E73", "#d9d9d9"

t = pd.read_csv(SRC, sep="\t"); d = t[t.contrast == "mdx23_vs_mdx52"].copy()
d["name"] = d.regulon.str.replace("(+)", "", regex=False)
d["X"] = -d.cohen_d_nuclei                   # mdx52 minus mdx23
d["Y"] = -np.log10(d.wilcox_q)
sig = d.wilcox_q < 0.05
down = sig & (d.X < 0); up = sig & (d.X > 0); cand = d.candidate13.astype(bool)
assert len(d) == 192; print("q<0.05:", int(sig.sum()), "lower", int(down.sum()), "higher", int(up.sum()), "candidates", int(cand.sum()))

figprov.apply_arial(); plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels
import sys as _sx; _sx.path.insert(0, (os.environ["DMD_ROOT"] + "/Manuscript/Figures/figures_for_final"))
from _pfmt import arial_mathtext as _amt; _amt()   # R22: before any draw, or mathtext keeps its DejaVu fonts cached
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
fig = plt.figure(figsize=FS); ax = fig.add_axes(RECT)
ax.scatter(d.X[~sig], d.Y[~sig], s=7, color=C_BG, edgecolor="none", zorder=1, label=f"q ≥ 0.05 ({int((~sig).sum())})")
for m, col, lab in [(down, C_DOWN, "lower in mdx52"), (up, C_UP, "higher in mdx52")]:
    ax.scatter(d.X[m & ~cand], d.Y[m & ~cand], s=12, color=col, edgecolor="white", lw=.3, zorder=3, label=f"{lab} ({int(m.sum())})")
    ax.scatter(d.X[m & cand], d.Y[m & cand], s=12, color=col, edgecolor="black", lw=.6, zorder=4)
ax.scatter(d.X[~sig & cand], d.Y[~sig & cand], s=12, color=C_BG, edgecolor="black", lw=.6, zorder=4)
ax.scatter([], [], s=12, color="white", edgecolor="black", lw=.6, label=f"candidate ({int(cand.sum())})")
ax.axhline(-np.log10(0.05), color="#555", lw=.6, ls=":")
ax.axvline(0, color="#bbb", lw=.5, zorder=0)
ax.set_xlim(-0.5, 0.42); ax.set_ylim(-0.6, 21)
top = d[sig].sort_values("wilcox_q").name.head(4).tolist()
LMM = d[d.lmm_q_wald < 0.05].sort_values("lmm_q_wald").name.tolist(); print("mixed-model (Wald) q<0.05:", LMM)
NOTE = list(dict.fromkeys([g for g in ["Hivep2", "Zfp148"] + LMM if g not in top] + top))
lab = d.set_index("name").loc[NOTE]
LEAD = dict(arrowstyle="-", lw=0.35, color="#777", shrinkA=0, shrinkB=2)
# The named regulons sit in the dense upper-left corner, where every offset label_points tries lands on a
# neighbouring point, so the names are set in one column in the empty space to the right of the cluster, ordered
# by height so the leader lines do not cross (as in Figure 3B).
COLY = {"Thrb": 19.8, "Hdac2": 17.7, "Hivep2": 13.6}     # left column (x=-0.20), label height by name
ABOVE = {"Zfp148": (-0.49, 18.5)}                         # named above-left of its point
L = lab[(lab.X < 0) & ~lab.index.isin(list(ABOVE))].sort_values("Y"); R = lab[lab.X > 0].sort_values("Y")
ys_L = [COLY.get(g, np.nan) for g in L.index]
if any(np.isnan(ys_L)):   # a name outside COLY (another mirror): the even column of the first version
    ys_L = np.linspace(8.5, 19.5, len(L))
for g, (xt, yt) in ABOVE.items():
    if g in lab.index:
        ax.annotate(g, (lab.loc[g].X, lab.loc[g].Y), xytext=(xt, yt), textcoords="data", fontsize=6, style="normal", color="#555",
                    ha="left", va="bottom", zorder=6, arrowprops=dict(LEAD, relpos=(0.25, 0)))
for sub, xt, ha, ys in [(L, -0.20, "left", ys_L), (R, 0.40, "right", np.linspace(5.6, 9.1, len(R)))]:
    for (g, r), yt in zip(sub.iterrows(), ys):
        ax.annotate(g, (r.X, r.Y), xytext=(xt, yt), textcoords="data", fontsize=6, style="normal", color="#555",
                    ha=ha, va="center", zorder=6, arrowprops=LEAD)
# R22 (R-L2-61, 2026-12-09): d in italic (Arial italic through the Arial-mapped mathtext set at the top); the
# direction mdx52 − mdx23 stays in the label, and panel d states its own direction (mdx23 − mdx52)
ax.set_xlabel(r"Cohen's $\mathit{d}$ over nuclei (mdx52 − mdx23)", fontsize=6.5)
ax.set_ylabel("−log10 q (Wilcoxon, BH)", fontsize=6.5, labelpad=2.5)   # R23 (RV-54): the title started 1.2 pt left of the page
ax.set_title("Regulon activity across nuclei", fontsize=7)
ax.tick_params(labelsize=6); ax.tick_params(axis="y", pad=2); ax.set_yticks([0, 5, 10, 15, 20])   # R23 (RV-54)
ax.legend(loc="upper right", bbox_to_anchor=(1.0, 1.0), frameon=False, fontsize=6, handlelength=0.8, labelspacing=0.25, borderaxespad=0.1)
figprov.save_figure(fig, OUT, inputs=[SRC], script=__file__, savefig_kwargs={"bbox_inches": None, "dpi": 600},
                    note=f"Figure 7a (R17, {DR.VARIANT} mirror): 192 regulons, mdx23 vs mdx52 over nuclei; q<0.05 {int(sig.sum())} "
                         f"({int(down.sum())} lower, {int(up.sum())} higher in mdx52); candidate13 edged; labels {NOTE}; figsize={FS}, axes rect {RECT}")
plt.close(fig)
print("n", len(d), "sig", int(sig.sum()), "down", int(down.sum()), "up", int(up.sum()), "cand", int(cand.sum()), "cand sig", int((cand & sig).sum()))
print(lab[["X", "Y", "wilcox_q"]].round(4).to_string())
print("x range", d.X.min(), d.X.max(), "y max", d.Y.max())
