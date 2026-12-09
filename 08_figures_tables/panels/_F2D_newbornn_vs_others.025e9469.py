#!/usr/bin/env python3
"""Figure 2F: Dp140+ rate in NewbornN_DeepPN against all other organoid clusters, per stage.

First drawn 2026-07-06 to fill a legend panel that had no source file. Since 2026-12-08 the counts,
odds ratios and p values are read from the D84-excluded reanalysis (2026-12-08; 28126_D84 excluded as non-telencephalic):
Analysis/2026-12-07_organoid_D84_regional/F2_noD84/F2_fisher_newbornN_deepPN.csv
(two-sided Fisher, conditional OR, exact 95% CI; one row per subset). The panel draws the D137 and
D145 rows; the pooled and forebrain-projected rows of that table are not drawn.
The percentages are recomputed from the counts (nb_pos/nb_n, rest_pos/rest_n), the annotation takes
OR and p from the table, and p is printed with _pfmt.pfmt.
"""
import os  # code release: paths read from the environment (EDITS.md)
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
from _pfmt import pfmt, arial_mathtext; arial_mathtext()   # p values in the manuscript style, exponent form via Arial-mapped mathtext
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np
from matplotlib import font_manager
for fam in ["Arial","Helvetica","Liberation Sans","Nimbus Sans","DejaVu Sans"]:
    try:
        font_manager.findfont(fam, fallback_to_default=False); plt.rcParams["font.family"]=fam; break
    except Exception: continue
plt.rcParams["pdf.fonttype"]=42; plt.rcParams["ps.fonttype"]=42

# Iso-Seq data exist for two of the three organoids in the object (19101_D137, 21792_D145); 28126_D84
# was removed as non-telencephalic (a summary document of the reanalysis, not included). D89 (21792_D89) has no long-read data, so no
# isoform call is possible there and the stage is not drawn (missing, not zero).
# Others = all cells of the same stage outside NewbornN_DeepPN (Seurat cluster 1).
import csv
SRC=((os.environ["DMD_ROOT"] + "/Analysis/2026-12-07_organoid_D84_regional/") +
     "F2_noD84/F2_fisher_newbornN_deepPN.csv")
ROWS={r["subset"]: r for r in csv.DictReader(open(SRC))}
tps=["D137","D145"]
assert all(t in ROWS for t in tps), sorted(ROWS)
newbornn=[100*int(ROWS[t]["nb_pos"])/int(ROWS[t]["nb_n"]) for t in tps]
others  =[100*int(ROWS[t]["rest_pos"])/int(ROWS[t]["rest_n"]) for t in tps]
ann={i:f"OR={float(ROWS[t]['OR']):.1f}\n{pfmt(float(ROWS[t]['p']))}" for i,t in enumerate(tps)}

x=np.arange(len(tps)); w=0.38
import argparse
_ap=argparse.ArgumentParser()
_ap.add_argument("--figsize",nargs=2,type=float,default=cell(1, 1))
_ap.add_argument("--out",default="Fig02/fig2d_newbornn_vs_others")
_A=_ap.parse_args()
if _A.figsize[0] < 2.0: ann={i:f"OR={float(ROWS[t]['OR']):.1f}" for i,t in enumerate(tps)}   # narrow (3x4-unit) cell: the p values are in the legend
fig,ax=plt.subplots(figsize=tuple(_A.figsize),constrained_layout=True)  # default: 1x1 cell
ax.bar(x-w/2,newbornn,w,color="#3b6db5",label="NewbornN_DeepPN",edgecolor="black",linewidth=0.5)
ax.bar(x+w/2,others,w,color="#7f7f7f",label="Other clusters",edgecolor="black",linewidth=0.5)
NARROW=_A.figsize[0] < 2.0
for i,v in enumerate(newbornn):
    if v>0 and not NARROW: ax.text(x[i]-w/2,v+0.06,f"{v:.1f}",ha="center",va="bottom",fontsize=6)
for i,v in enumerate(others):
    if v>0 and not NARROW: ax.text(x[i]+w/2,v+0.06,f"{v:.2f}",ha="center",va="bottom",fontsize=6)
for i,t in ann.items():
    ax.text(x[i],max(newbornn[i],others[i])+0.42,t,ha="center",va="bottom",fontsize=6)
ax.set_ylabel("Dp140+ cells (%)",fontsize=6.5); ax.set_xlabel("Days after induction",fontsize=6.5); ax.tick_params(labelsize=6)
ax.set_xticks(x); ax.set_xticklabels(tps,fontsize=6.5); ax.tick_params(axis="y",labelsize=6.5); ax.set_ylim(0,4.4)
ax.legend(fontsize=6,frameon=False,loc="upper center",bbox_to_anchor=(0.5,-0.22),ncol=(1 if NARROW else 2),handlelength=1,columnspacing=0.8)
ax.set_title("NewbornN_DeepPN vs others" if NARROW else "NewbornN_DeepPN vs other clusters",fontsize=7)
ax.spines[["top","right"]].set_visible(False)   # R24 (R-L2-35, 2026-12-10): a trailing tick_params(labelsize=8) overrode the 6.5-pt tick labels set above (8 pt in the composite, over the 7-pt maximum); removed
OUT=_A.out
_sys.path.insert(0, _os.path.expanduser("~/bin"))
import figprov
figprov.save_figure(fig, OUT,
                    inputs=[SRC],
                    script=__file__,
                    savefig_kwargs={"bbox_inches": None},
                    note="Figure 2F: Dp140+ rate in NewbornN_DeepPN against the other clusters "
                         "at D137 and D145 (28126_D84 excluded); counts, OR and p read from "
                         "F2_noD84/F2_fisher_newbornN_deepPN.csv")
print("wrote", OUT+".{pdf,png}")
for i,t in enumerate(tps):
    r=ROWS[t]
    print(f"  {t}: NewbornN_DeepPN {r['nb_pos']}/{r['nb_n']} = {newbornn[i]:.3f}%  others "
          f"{r['rest_pos']}/{r['rest_n']} = {others[i]:.3f}%  OR {r['OR']} ({r['CI_low']}-{r['CI_high']}) "
          f"p {r['p']}  annotation {ann[i]!r}")
