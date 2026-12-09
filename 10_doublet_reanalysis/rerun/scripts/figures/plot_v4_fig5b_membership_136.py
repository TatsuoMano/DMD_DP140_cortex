#!/usr/bin/env python3
"""Figure 5B (trial v4): membership of the 136 cell-wise genes in SFARI Score 1+2, SynGO, GenCC
and G2P DD (MGI strict orthology), as an intersection plot split by direction (113 Down, 23 Up).

Drawing procedure and axis rectangles are taken from
Manuscript/Figures/figures_for_final/_F4B_membership_PB50.py (Fig04/fig4b_pb50_membership,
326.0 x 158.8 pt = 4.528 x 2.205 in), so this panel and its pseudo-bulk counterpart (Figure S20B)
have the same page, axes and type sizes. Membership is read from the LB1 table, not recomputed.
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_v4_fig5b_membership_136.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import os, sys, collections
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.expanduser("~/bin"))
import figprov

ROOT = (os.environ["DMD_ROOT"])
HERE = None
MEM = DR.mirror("2026-09-29_cellwise_primary/results/LB1/g9_membership_136.tsv")
CNT = DR.mirror("2026-09-29_cellwise_primary/results/LB1/g9_counts.tsv")
OUT = drfig.panel("v4_fig5b_membership_136")
NC = drfig.counts()
FIGSIZE = (4.528, 2.205)          # = fig4b_pb50_membership page

m = pd.read_csv(MEM, sep="\t")
cnt = pd.read_csv(CNT, sep="\t").set_index("subset")
REFS = [("SFARI", "SFARI"), ("SynGO", "SynGO"), ("GenCC", "GENCC"), ("G2P DD", "G2P_DD")]
for _, c in REFS:
    m[c] = m[c].astype(str).str.lower().eq("true")
assert len(m) == NC["cw_called"] and (m.direction == "Down").sum() == NC["cw_down"] and (m.direction == "Up").sum() == NC["cw_up"]
ALL = DS.label("all136")

combos, members = collections.Counter(), collections.defaultdict(list)
for _, r in m.iterrows():
    key = tuple(n for n, c in REFS if r[c])
    if key:
        combos[key] += 1
        members[key].append((r["gene"], r["direction"]))
order = sorted(combos, key=lambda k: (-len(k), -combos[k], [n for n, _ in REFS].index(k[0])))
n_ann = sum(combos.values())
# cross-check against the LB1 count table
tot = [int(m[c].sum()) for _, c in REFS]
assert tot == [int(cnt.loc[ALL, c]) for c in ("SFARI", "SynGO", "GENCC", "G2P_DD")], tot
assert n_ann == int(cnt.loc[ALL, "any_of_four(SFARI,SynGO,GENCC,G2P_DD)"])

COL_D, COL_U = "#E69F00", "#009E73"   # direction pair shared with Figure 3B
figprov.apply_arial()
fig = plt.figure(figsize=FIGSIZE)
ax_b = fig.add_axes([0.26, 0.50, 0.71, 0.38])     # intersection sizes
ax_m = fig.add_axes([0.26, 0.16, 0.71, 0.30])     # membership dots
ax_s = fig.add_axes([0.02, 0.16, 0.07, 0.30])   # R24 (R-L2-30): per-resource totals moved left, room for "GenCC NDD"

x = np.arange(len(order))
down = [sum(1 for _, d in members[k] if d == "Down") for k in order]
upn = [combos[k] - d for k, d in zip(order, down)]
ax_b.bar(x, down, color=COL_D, edgecolor="black", linewidth=0.35, label="lower in mdx52")   # R23 (RV-56): counts of all 125 dropped; the bars hold the annotated genes only, as in Supplementary Fig. 15b
ax_b.bar(x, upn, bottom=down, color=COL_U, edgecolor="black", linewidth=0.35, label="higher in mdx52")   # R23 (RV-56)
ymax = max(combos.values())
for xi, k in zip(x, order):
    ax_b.text(xi, combos[k] + ymax * 0.03, str(combos[k]), ha="center", fontsize=7)
ax_b.set_ylim(0, ymax * 1.28)
ax_b.set_ylabel("genes", fontsize=7); ax_b.tick_params(labelsize=6.5)   # R22 (R-L2-63): sizes within 6-7.3 pt after the composite's 1.035 scale
ax_b.set_xlim(-0.6, len(order) - 0.4); ax_b.set_xticks([])
for sp in ("top", "right", "bottom"):
    ax_b.spines[sp].set_visible(False)
# legend inside the empty upper-left corner, as in the pseudo-bulk panel: the axes run to 0.97 of the
# page width, so there is no room at the right, and below is the membership matrix
ax_b.legend(fontsize=6.5, frameon=False, loc="upper left", ncol=1)
ax_b.set_title(f"Membership of the {NC['cw_called']} genes in curated resources", fontsize=7, loc="left")

names = [n for n, _ in REFS]
ax_m.set_ylim(-0.6, len(names) - 0.4); ax_m.set_xlim(-0.6, len(order) - 0.4)
for j in range(len(names)):
    ax_m.axhspan(j - 0.5, j + 0.5, color="#f2f4f7" if j % 2 == 0 else "white", zorder=0)
ms = 5.5 if len(order) <= 14 else max(3.2, 5.5 * 14 / len(order))
for xi, k in zip(x, order):
    idx = [names.index(n) for n in k]
    ax_m.plot([xi, xi], [min(idx), max(idx)], color="#34495e", lw=1.2, zorder=1)
    for j, n in enumerate(names):
        ax_m.plot(xi, j, "o", ms=ms, zorder=2, color="#34495e" if n in k else "#d5dae1")
ax_m.set_yticks(range(len(names)))
ax_m.set_yticklabels([{"SFARI": "SFARI 1+2", "GenCC": "GenCC NDD"}.get(n, n) for n in names], fontsize=7)   # R24 (R-L2-30): the names of panel a
ax_m.tick_params(axis="y", length=0, pad=6)
ax_m.set_xticks([]); ax_m.invert_yaxis()
for sp in ax_m.spines.values():
    sp.set_visible(False)

ax_s.barh(range(len(names)), tot, color="#8d99a6", edgecolor="black", linewidth=0.3, height=0.55)
for j, v in enumerate(tot):
    ax_s.text(v + max(tot) * 0.05, j, str(v), va="center", ha="right", fontsize=7)
ax_s.set_ylim(-0.6, len(names) - 0.4); ax_s.invert_yaxis()
ax_s.set_yticks([]); ax_s.set_xticks([])
ax_s.set_xlim(max(tot) * 1.45, 0)
ax_s.set_xlabel("set size", fontsize=7, labelpad=2)
for sp in ax_s.spines.values():
    sp.set_visible(False)

quad = [k for k in order if len(k) == 4]
if quad:
    genes = ", ".join(sorted(g for g, _ in members[quad[0]]))
    _t4 = fig.text(0.24, 0.02, "all four: ", fontsize=6.5, color="#34495e", ha="left")   # R23 (RV-51): gene symbols in italics, as in Supplementary Fig. 15b
    ax_b.annotate(genes, xy=(1, 0), xycoords=_t4, ha="left", va="bottom", fontsize=6.5, color="#34495e", fontstyle="italic", annotation_clip=False)

figprov.save_figure(
    fig, OUT, savefig_kwargs={"bbox_inches": None}, inputs=[MEM, CNT], script=__file__,
    note=f"Figure 5b (R17, {DR.VARIANT} mirror): membership of the {NC['cw_called']} cell-wise genes in SFARI 1+2, SynGO, GenCC, "
         f"G2P DD (MGI strict), split by direction; layout of fig4b_pb50_membership.")
print(f"{n_ann} annotated genes in {len(order)} combinations; totals {dict(zip(names, tot))}")
for k, d, u in zip(order, down, upn):
    print(f"  {'+'.join(k):<28}{combos[k]:>3}  Down {d}  Up {u}")
