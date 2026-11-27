#!/usr/bin/env python3
"""Prototype: the DMD isoform switch as an exon profile along the gene (BrainSpan).

Not yet a manuscript panel. Section 2.2 currently makes this point with three
separate age trajectories (Fig 2E). The same exon table supports showing it as one
picture: mean exon RPKM along DMD, 5' to 3', per developmental period. The sign of
early-fetal minus adult flips exactly at the DP140 first exon, which is the claim
"the fetal peak of total DMD is carried by DP140 rather than DP427" rendered
structurally.

Note this is exon-level RPKM from bulk tissue, NOT read coverage: it must not be
labelled a coverage plot, because Figure S1 uses that term for per-nucleus read
coverage and the two would be conflated.

Inputs: data/{rows_metadata,columns_metadata,expression_matrix}.csv (BrainSpan
RNA-Seq Gencode v10 summarized to exons). Writes prototype/dmd_exon_matrix.pkl so
the 1.1 GB matrix is walked only once.
"""
import os, pickle, sys
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov

HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, "..", "data")
CACHE = os.path.join(HERE, "dmd_exon_matrix.pkl")
CORTEX = {"DFC","VFC","MFC","OFC","M1C","S1C","A1C","V1C","IPC","ITC","STC"}
DP140_START, DP71_START = 32173487, 31284926
PER = [("early fetal 8-12 pcw",0,12.5,"#c0392b"), ("mid fetal 13-18",12.5,18.5,"#e8845f"),
       ("late fetal 19-37",18.5,40,"#9aa5ad"), ("adult 21-40 yr",1050,3000,"#3b6db5")]

def age_to_pcw(a):
    n, u = a.split(); n = float(n)
    return n if u == "pcw" else 40 + n*4.345 if u == "mos" else 40 + n*52.14

def load():
    if os.path.exists(CACHE):
        return pickle.load(open(CACHE, "rb"))
    rows = pd.read_csv(f"{D}/rows_metadata.csv")
    dmd = rows[rows.gene_symbol == "DMD"].sort_values("start").reset_index(drop=True)
    want = set(dmd.row_num.astype(int)); vals = {}
    with open(f"{D}/expression_matrix.csv") as f:          # walk once, keep only DMD rows
        for line in f:
            rn = int(line.split(",", 1)[0])
            if rn in want:
                vals[rn] = np.array(line.rstrip("\n").split(",")[1:], dtype=float)
                if len(vals) == len(want): break
    cols = pd.read_csv(f"{D}/columns_metadata.csv")
    cols["pcw"] = cols.age.map(age_to_pcw); cols["ctx"] = cols.structure_acronym.isin(CORTEX)
    obj = {"dmd": dmd, "cols": cols, "M": np.vstack([vals[int(r)] for r in dmd.row_num])}
    pickle.dump(obj, open(CACHE, "wb")); return obj

d = load(); dmd, cols, M = d["dmd"], d["cols"], d["M"]
order = np.argsort(-dmd.start.values)                       # DMD is minus strand: 5' = highest coordinate
S, X = dmd.start.values[order], M[order]
r = np.arange(1, len(S) + 1); ctx = cols.ctx.values
R140 = int(np.where(S == DP140_START)[0][0]) + 1
R71 = int(np.where(S == DP71_START)[0][0]) + 1
# ranks 1-3 are the three Dp427 first exons (cortical, muscle, Purkinje promoters)

figprov.apply_arial()
fig, axes = plt.subplots(2, 1, figsize=(9.0, 5.8), sharex=True,
                         gridspec_kw=dict(height_ratios=[2.1, 1]), constrained_layout=True)
BANDS = [(0.5, R140-0.5, "#eaf0f7"), (R140-0.5, R71-0.5, "#fdeeea"), (R71-0.5, len(S)+0.5, "#eef7ef")]
ax = axes[0]
for x0, x1, c in BANDS: ax.axvspan(x0, x1, color=c, zorder=0)
means = {}
for lab, a, b, c in PER:
    m = ((cols.pcw >= a) & (cols.pcw < b)).values & ctx
    means[lab] = X[:, m].mean(1)
    ax.plot(r, means[lab], lw=1.2, color=c, marker="o", ms=2.6, label=f"{lab}  (n={m.sum()})", zorder=3)
ax.set_ylim(0, 18); ax.set_ylabel("mean exon RPKM\n(cortical samples)", fontsize=9)
ax.legend(fontsize=8, frameon=False, loc="upper left", bbox_to_anchor=(0.055, 0.86))
for x, l in [(1, "Dp427 promoters (c/m/p)"), (R140, "DP140 ex1"), (R71, "Dp71 ex1")]:
    ax.axvline(x, color="#444", ls="--", lw=0.8, zorder=2); ax.text(x+0.8, 17.4, l, fontsize=8, va="top")
for xm, y, t, c in [((1+R140)/2, 7.0, "DP427-only region", "#3b6db5"),
                    ((R140+R71)/2, 15.6, "DP140 region", "#c0392b"),
                    ((R71+len(S))/2, 15.6, "Dp71 region", "#1e7e34")]:
    ax.text(xm, y, t, fontsize=10, ha="center", color=c)
ax.tick_params(labelsize=8)

ax = axes[1]
ef, ad = means["early fetal 8-12 pcw"], means["adult 21-40 yr"]
lr = np.log2((ef + 0.05) / (ad + 0.05))
for x0, x1, c in BANDS: ax.axvspan(x0, x1, color=c, zorder=0)
ax.axhline(0, color="#444", lw=0.8, zorder=2)
ax.bar(r, lr, color=np.where(lr > 0, "#c0392b", "#3b6db5"), width=0.8, zorder=3)
for x in (1, R140, R71): ax.axvline(x, color="#444", ls="--", lw=0.8, zorder=2)
ax.set_ylim(-5.6, 5.2); ax.set_ylabel("log2  early fetal / adult", fontsize=9)
ax.set_xlabel("DMD union exon, 5'→3' (Gencode v10; even spacing, not genomic scale)", fontsize=9)
ax.tick_params(labelsize=8)
a, b = lr[:R140-1], lr[R140-1:R71-1]
ax.text(0.5, -5.2, f"5' of DP140 ex1: {int((a<0).sum())}/{len(a)} exons lower in fetal, median {np.median(a):+.2f}"
                   f"      DP140 region: {int((b>0).sum())}/{len(b)} higher in fetal, median {np.median(b):+.2f}",
        fontsize=8, ha="left")
fig.savefig(os.path.join(HERE, "coverage_prototype_v3.png"), dpi=150)
print(f"DP140 ex1 rank {R140}, Dp71 ex1 rank {R71}")
print(f"5' of DP140: {int((a<0).sum())}/{len(a)} lower in fetal, median {np.median(a):+.2f}")
print(f"DP140 region: {int((b>0).sum())}/{len(b)} higher in fetal, median {np.median(b):+.2f}")
