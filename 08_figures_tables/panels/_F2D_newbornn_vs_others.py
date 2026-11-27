#!/usr/bin/env python3
"""Fig 2D — DP140+ enrichment in NewbornN_DeepPN vs other organoid clusters.

Generated 2026-07-06 to fill the legend-D panel that had no source file.
Data source: Analysis/2026-04-27_results_inventory/F2_organoid_annotation/
             F2_celltype_DP140_by_time.csv  (per-celltype x timepoint DP140+ counts)
             + F2_DP140_by_timepoint.csv    (per-timepoint totals, for "others")

Numbers reproduce manuscript Fig 2D legend exactly:
  D137: NewbornN_DeepPN 3.0% (15/499) vs others 0.54% (21/3884), Fisher OR=5.7, p=3.2e-6
  D145: NewbornN_DeepPN 2.0% (16/792) vs others 0.29% (17/5796), Fisher OR=7.0, p=2.6e-7
"""
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
from _pfmt import pfmt, arial_mathtext; arial_mathtext()   # p values in the manuscript style, exponent form via Arial-mapped mathtext (to-do #18)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np
from matplotlib import font_manager
for fam in ["Arial","Helvetica","Liberation Sans","Nimbus Sans","DejaVu Sans"]:
    try:
        font_manager.findfont(fam, fallback_to_default=False); plt.rcParams["font.family"]=fam; break
    except Exception: continue
plt.rcParams["pdf.fonttype"]=42; plt.rcParams["ps.fonttype"]=42

# Only three of the six Yang organoids were Iso-Seq profiled (28126_D84, 19101_D137, 21792_D145),
# so DP140 can only be called at those three stages. D89 was previously drawn as 0.0% for both
# bars, which reads as a measured absence; with no long-read data at that stage no isoform call is
# possible and the value is missing, not zero. D89 is therefore not plotted.
# NewbornN_DeepPN (cluster 1) DP140+ %: 0/621, 15/499, 16/792
# Others = (timepoint total DP140+ - NewbornN) / (total cells - NewbornN cells)
tps=["D84","D137","D145"]
newbornn=[0.0, 3.006, 2.020]
others  =[0.202, 0.541, 0.293]   # 17/8397, 21/3884, 17/5796
ann={1:f"OR=5.7\n{pfmt(3.2e-6)}", 2:f"OR=7.0\n{pfmt(2.6e-7)}"}

x=np.arange(len(tps)); w=0.38
import argparse
_ap=argparse.ArgumentParser()
_ap.add_argument("--figsize",nargs=2,type=float,default=cell(1, 1))
_ap.add_argument("--out",default="Fig02/fig2d_newbornn_vs_others")
_A=_ap.parse_args()
if _A.figsize[0] < 2.0: ann={1:"OR=5.7", 2:"OR=7.0"}   # narrow (3x4-unit) cell: the p values are in the legend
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
ax.set_ylabel("DP140+ cells (%)",fontsize=6.5); ax.set_xlabel("Days post-induction",fontsize=6.5); ax.tick_params(labelsize=6)
ax.set_xticks(x); ax.set_xticklabels(tps,fontsize=6.5); ax.tick_params(axis="y",labelsize=6.5); ax.set_ylim(0,4.4)
ax.legend(fontsize=6,frameon=False,loc="upper center",bbox_to_anchor=(0.5,-0.22),ncol=(1 if NARROW else 2),handlelength=1,columnspacing=0.8)
ax.set_title("NewbornN_DeepPN vs others" if NARROW else "NewbornN_DeepPN vs other clusters",fontsize=7)
ax.spines[["top","right"]].set_visible(False); ax.tick_params(labelsize=8)
OUT=_A.out
# Was a bare fig.savefig, so this panel carried no provenance sidecar and its
# mis-rounded p (3.3e-6 for a value of 3.247e-6) could not be traced to a run.
_sys.path.insert(0, _os.path.expanduser("~/bin"))
import figprov
figprov.save_figure(fig, OUT,
                    inputs=[SRC] if "SRC" in dir() else [],
                    script=__file__,
                    savefig_kwargs={"bbox_inches": None},
                    note="Figure 2D: DP140+ rate in NewbornN_DeepPN against the other "
                         "clusters at each Iso-Seq-profiled stage; Fisher p recomputed "
                         "from the counts as 3.247e-6")
print("wrote", OUT+".{pdf,png}")
