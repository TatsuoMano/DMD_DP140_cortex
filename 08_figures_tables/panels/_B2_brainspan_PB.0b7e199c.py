#!/usr/bin/env python3
"""B2 BrainSpan v2 — fix the jittery per-age means (uneven/tiny n per age, donor effects)
that obscured the developmental trend. Same data, better presentation:
  - per cortical SAMPLE points (not noisy per-age means)
  - LOWESS smoothed trend + 95% CI band
  - developmental-period binned mean ± 95% CI (pooled n)
  - log2(RPKM+1) for DMD
Data: BrainSpan RNA-Seq Gencode v10 RPKM (gene-level; DMD = total dystrophin proxy).
Overwrites Fig02 panels (Fig2E DMD, S10 module). Run with `python`.
"""
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
import os, csv, sys
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
import numpy as np
import matplotlib.pyplot as plt
from statsmodels.nonparametric.smoothers_lowess import lowess

plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42})
figprov.apply_arial(); plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62, R-L2-71): U+2212 in tick labels; "18 pcw" carries its unit
from _pfmt import arial_mathtext; arial_mathtext()   # R24 (R-L2-42, 2026-12-10): mathtext mapped to Arial, for italic gene symbols

BS = (os.environ["DMD_ROOT"] + "/Analysis/2026-06-19_additional_9_analyses/brainspan")
EFF = (os.environ["DMD_ROOT"] + "/Analysis/2026-06-19_additional_9_analyses/F3_v5_DP140_effect_136.csv")
FIGD = (os.environ["DMD_ROOT"] + "/Manuscript/Figures/figures_for_final/Fig02")
CORTEX = {"DFC","VFC","MFC","OFC","M1C","S1C","A1C","V1C","IPC","ITC","STC"}

def age_to_pcw(age):
    n, unit = age.split()
    n = float(n)
    if unit == "pcw": return n
    if unit == "mos": return 40 + n*4.345
    if unit == "yrs": return 40 + n*52.14
    return np.nan

# --- metadata ---
cols = list(csv.DictReader(open(os.path.join(BS,"columns_metadata.csv"))))
for i,c in enumerate(cols):
    c["idx"]=i; c["pcw"]=age_to_pcw(c["age"]); c["ctx"]=c["structure_acronym"] in CORTEX
ctx_idx = [c["idx"] for c in cols if c["ctx"]]
ctx_pcw = np.array([cols[i]["pcw"] for i in ctx_idx])

# --- gene -> row_num ---
sym2row={}
for r in csv.DictReader(open(os.path.join(BS,"rows_metadata.csv"))):
    sym2row.setdefault(r["gene_symbol"].upper(), int(r["row_num"]))
# 2026-09-03 restructure: module = the per-mouse pseudobulk DESeq2 sets (31 down / 19 up on DP140 loss)
GS=(os.environ["DMD_ROOT"] + "/Analysis/2026-09-03_full_reaudit/K_pb_modules/genesets")
down=[l.strip().upper() for l in open(f"{GS}/PB_Down31.txt") if l.strip()]
up  =[l.strip().upper() for l in open(f"{GS}/PB_Up19.txt") if l.strip()]
down=[g for g in down if g in sym2row]; up=[g for g in up if g in sym2row]
need={sym2row["DMD"]}|{sym2row[g] for g in down}|{sym2row[g] for g in up}

# --- read needed expression rows ---
row2vals={}
with open(os.path.join(BS,"expression_matrix.csv")) as fh:
    for line in fh:
        parts=line.split(",")
        rn=int(parts[0])
        if rn in need:
            row2vals[rn]=np.array(parts[1:],dtype=float)
def vec(g): return row2vals[sym2row[g]]
dmd=row2vals[sym2row["DMD"]]
# z-score module genes across ALL samples, then mean
def zrows(mat):
    mu=mat.mean(1,keepdims=True); sd=mat.std(1,keepdims=True); sd[sd==0]=1
    return (mat-mu)/sd
down_z=np.nanmean(zrows(np.vstack([vec(g) for g in down])),0)
up_z  =np.nanmean(zrows(np.vstack([vec(g) for g in up])),0)

# cortical-sample vectors
dmd_c=np.log2(dmd[ctx_idx]+1)         # log2(RPKM+1)
downz_c=down_z[ctx_idx]; upz_c=up_z[ctx_idx]

# --- developmental period bins (pooled n) ---
# (label, lo_pcw, hi_pcw)
PERIODS=[("early\nfetal\n8-12pcw",0,12.5),("mid\nfetal\n13-18",12.5,18.5),
         ("late\nfetal\n19-37",18.5,40),("infancy\n0-1yr",40,93),
         ("childhood\n2-11yr",93,650),("adolesc.\n13-19",650,1050),
         ("adult\n21-40yr",1050,3000)]
def binstat(pcw,y):
    out=[]
    for lab,lo,hi in PERIODS:
        m=(pcw>=lo)&(pcw<hi)&np.isfinite(y)
        yy=y[m]
        if len(yy)>0:
            ci=1.96*yy.std(ddof=1)/np.sqrt(len(yy)) if len(yy)>1 else 0
            out.append((lab, np.median(pcw[m]), yy.mean(), ci, len(yy)))
    return out

def lx(p): return np.log10(p)   # log x-axis in pcw

# ---- Figure 2E : total DMD ----
XT=[8,18,40,93,650,2200]; XL=["8 pcw","18 pcw","birth","1 yr","11 yr","40 yr"]   # same age axis as Figure 2E
import argparse as _argparse
_ap = _argparse.ArgumentParser(); _ap.add_argument("--panel", default="both", choices=["A", "B", "both"]); _ap.add_argument("--figsize", nargs=2, type=float); _ap.add_argument("--out"); _ap.add_argument("--legend-outside", action="store_true", help="legend to the right of the axes and a fixed axes rectangle shared by both panels (default off: output unchanged)"); _A = _ap.parse_args()
PAIR = tuple(_A.figsize) if _A.figsize else cell(3, 2, cols=6)   # both trajectory panels take the same cell
# --legend-outside (2026-09-29): only the axes placement and the legend position switch; the drawing is unchanged.
# The axes rectangle is fixed in inches (left, bottom, right, top margins) so panels A and B share it exactly;
# the right margin holds the legend (sized for the wider panel-B labels).
AX_MARGIN_IN = (0.44, 0.34, 1.86, 0.33)
def _new_fig():
    if not _A.legend_outside:
        return plt.subplots(figsize=PAIR,constrained_layout=True)
    w,h=PAIR; l,b,r,t=AX_MARGIN_IN
    fig=plt.figure(figsize=PAIR)
    return fig, fig.add_axes([l/w, b/h, (w-l-r)/w, (h-b-t)/h])
def _legend(ax, **kw):
    if _A.legend_outside:
        kw.update(loc="upper left", bbox_to_anchor=(1.01, 1.0), borderaxespad=0.0)
    return ax.legend(**kw)
fig,ax=_new_fig()
# R26 (2026-12-10, author decision): the shaded 8–24 pcw band and its legend entry removed
ax.axvline(lx(40),color="#888",ls="--",lw=.6,zorder=1)
ax.scatter(lx(ctx_pcw),dmd_c,s=4,color="#7a7a7a",alpha=.45,edgecolor="none",zorder=2,label="cortical samples (n=%d)"%len(ctx_idx),rasterized=True)
lo=lowess(dmd_c,lx(ctx_pcw),frac=.4,return_sorted=True)
ax.plot(lo[:,0],lo[:,1],color="#c0392b",lw=1.5,zorder=4,label="LOWESS trend")
bs=binstat(ctx_pcw,dmd_c)
ax.errorbar([lx(x[1]) for x in bs],[x[2] for x in bs],yerr=[x[3] for x in bs],
            fmt="o",color="#34495e",ms=3,capsize=2,lw=0.9,zorder=5,label="period mean ± 95% CI")
ax.set_xticks([lx(v) for v in XT]); ax.set_xticklabels(XL,fontsize=6); ax.tick_params(labelsize=6)
ax.set_xlabel("age (log scale)",fontsize=6.5)
ax.set_ylabel(r"$\mathit{DMD}$ expression, log2(RPKM+1)",fontsize=6.5)   # R24 (R-L2-42, 2026-12-10): gene symbol in italics (Arial-mapped mathtext)
ax.set_title("Total $\\mathit{DMD}$, BrainSpan (gene level;\nnot isoform-resolved)",fontsize=7)   # R24 (R-L2-42, 2026-12-10): gene symbol in italics (Arial-mapped mathtext)
_legend(ax,fontsize=6,loc="lower right",frameon=False,handlelength=1.0,labelspacing=0.25,borderaxespad=0.2)
figprov.save_figure(fig, (_A.out if _A.panel == "A" and _A.out else f"{FIGD}/fig2_supp_BrainSpan_DP140"), inputs=[], script=__file__, savefig_kwargs={"bbox_inches": None, "dpi": 600}, note="Figure S8A total DMD gene-level BrainSpan trajectory")
plt.close(fig)

# ---- Figure S9B : pseudobulk-set module ----
fig,ax=_new_fig()
# R26 (2026-12-10, author decision): the shaded 8–24 pcw band removed
ax.axvline(lx(40),color="#888",ls="--",lw=.6,zorder=1)
ax.axhline(0,color="#bbb",lw=.6,zorder=1)
nd=len([g for g in down if g in sym2row]); nu=len([g for g in up if g in sym2row])
for y,col,lab in [(downz_c,"#E69F00",f"PB Down ({nd} of 31 mapped)"),(upz_c,"#009E73",f"PB Up ({nu} of 19 mapped)")]:   # direction pair shared with Figure 3B (r4 PD-r4-389)
    ax.scatter(lx(ctx_pcw),y,s=4,color=col,alpha=.25,edgecolor="none",zorder=2,rasterized=True)
    lo=lowess(y,lx(ctx_pcw),frac=.45,return_sorted=True)
    ax.plot(lo[:,0],lo[:,1],color=col,lw=1.5,zorder=4,label=f"{lab}, LOWESS")
    bs=binstat(ctx_pcw,y)
    ax.errorbar([lx(x[1]) for x in bs],[x[2] for x in bs],yerr=[x[3] for x in bs],
                fmt="o",color=col,ms=3,capsize=2,lw=0.9,alpha=.8,zorder=5)
ax.set_xticks([lx(v) for v in XT]); ax.set_xticklabels(XL,fontsize=6); ax.tick_params(labelsize=6)
ax.set_xlabel("age (log scale)",fontsize=6.5)
ax.set_ylabel("module score (mean z)",fontsize=6.5)
ax.set_title(f"Dp140-loss gene sets across development",fontsize=7)
_legend(ax,fontsize=6,loc="upper left",frameon=False)
figprov.save_figure(fig, (_A.out if _A.panel == "B" and _A.out else f"{FIGD}/fig2_supp_BrainSpan_PB_module"), inputs=[], script=__file__, savefig_kwargs={"bbox_inches": None, "dpi": 600}, note="Figure S8B PB Down-31 / Up-19 BrainSpan module trajectories")
plt.close(fig)

# per-sample CSV for the record
import csv as _csv
with open((os.environ["DMD_ROOT"] + "/Analysis/2026-06-19_additional_9_analyses/B2_BrainSpan_persample.csv"),"w",newline="") as f:
    w=_csv.writer(f); w.writerow(["donor","age","pcw","structure","DMD_log2RPKM1","Down_module_z","Up_module_z"])
    for k,i in enumerate(ctx_idx):
        c=cols[i]; w.writerow([c["donor_id"],c["age"],c["pcw"],c["structure_acronym"],
                               round(dmd_c[k],4),round(downz_c[k],4),round(upz_c[k],4)])
print("done. cortical samples:",len(ctx_idx),"| DMD LOWESS peak region check:")
print("  median log2RPKM by period:",[(x[0].replace(chr(10),' '),round(x[2],2),"n=%d"%x[4]) for x in binstat(ctx_pcw,dmd_c)])
