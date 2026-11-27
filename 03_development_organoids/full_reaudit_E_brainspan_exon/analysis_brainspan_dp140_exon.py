"""DP140-specific developmental trajectory from BrainSpan exon-level RPKM.

The manuscript's Fig 2E / Fig S9 use the gene-level BrainSpan matrix and state that it cannot
separate DP140 from DP427. The exon-level matrix (RNA-Seq Gencode v10 summarized to exons,
brainspan.org well_known_file 267666524, 524 samples) contains the DP140 unique first exon as a
row: hg19 chrX:32,173,487-32,173,586, which is the hg38 window chrX:32,155,365-32,155,474 used
for the single-cell calls shifted by the 18,122-bp hg19/hg38 offset of the locus. The Dp71 first
exon (hg19 chrX:31,284,926-31,285,069) is present too. So the isoform-specific trajectory can be
read directly, at the level of primary human tissue, across 8 pcw to 40 years.

Conventions (cortex set, age conversion, period bins) follow Manuscript/Figures/figures_for_final/
_B2_brainspan_v2.py so the panel is a drop-in replacement.
"""
import os, sys, csv, argparse
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.expanduser("~/bin"))
import figprov
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from statsmodels.nonparametric.smoothers_lowess import lowess

HERE = os.path.dirname(os.path.abspath(__file__))
D = f"{HERE}/data"
CORTEX = {"DFC","VFC","MFC","OFC","M1C","S1C","A1C","V1C","IPC","ITC","STC"}
PERIODS = [("early fetal 8-12pcw",0,12.5),("mid fetal 13-18",12.5,18.5),("late fetal 19-37",18.5,40),
           ("infancy 0-1yr",40,93),("childhood 2-11yr",93,650),("adolesc. 13-19",650,1050),("adult 21-40yr",1050,3000)]
def age_to_pcw(age):
    n, unit = age.split(); n = float(n)
    return n if unit == "pcw" else 40 + n*4.345 if unit == "mos" else 40 + n*52.14

# ---- DMD exon rows: hg19 coordinates; DMD is on the minus strand so exon 1 has the largest start ----
rows = pd.read_csv(f"{D}/rows_metadata.csv")
dmd = rows[rows.gene_symbol == "DMD"].sort_values("start", ascending=False).reset_index(drop=True)
dmd["exon_rank"] = np.arange(1, len(dmd) + 1)          # 1 = most 5' (Dp427m exon 1) ... in the Gencode v10 union exon set
DP140_EX = dmd[(dmd.start == 32173487) & (dmd.end == 32173586)]
DP71_EX = dmd[(dmd.start == 31284926) & (dmd.end == 31285069)]
assert len(DP140_EX) == 1 and len(DP71_EX) == 1
r140, r71 = int(DP140_EX.row_num.iloc[0]), int(DP71_EX.row_num.iloc[0])
# DP427-specific region: exons 5' of the DP140 first exon (start > 32,173,586), excluding the alternative
# 5' exons of Dp427c/Dp427p (which are also 5'); shared region: exons 3' of the DP140 first exon but 5' of
# the Dp71 first exon (DP427 + DP260 + DP140 + DP116 share these; DP116 promoter lies in intron 55)
up = dmd[dmd.start > 32173586]; shared = dmd[(dmd.end < 32173487) & (dmd.start > 31285069)]
print(f"DMD exon rows: {len(dmd)}; DP140 first exon row {r140}; Dp71 first exon row {r71}; "
      f"5' (DP427-only) exons {len(up)}; shared DP140-region exons {len(shared)}")

# ---- read only the DMD rows of the 1.1-GB matrix ----
want = set(dmd.row_num.astype(int))
vals = {}
with open(f"{D}/expression_matrix.csv") as f:
    for line in f:
        rn = int(line.split(",", 1)[0])
        if rn in want:
            vals[rn] = np.array(line.rstrip("\n").split(",")[1:], dtype=float)
            if len(vals) == len(want): break
cols = pd.read_csv(f"{D}/columns_metadata.csv")
cols["pcw"] = cols.age.map(age_to_pcw); cols["ctx"] = cols.structure_acronym.isin(CORTEX)
assert len(cols) == len(next(iter(vals.values())))

dp140 = vals[r140]; dp71 = vals[r71]
up_mean = np.mean([vals[int(r)] for r in up.row_num], axis=0)
sh_mean = np.mean([vals[int(r)] for r in shared.row_num], axis=0)
cols["DP140_exon_RPKM"] = dp140; cols["Dp71_exon_RPKM"] = dp71
cols["DP427_5p_exons_meanRPKM"] = up_mean; cols["shared_exons_meanRPKM"] = sh_mean
cols["DP140_fraction_proxy"] = dp140 / (sh_mean + 1e-9)
cols.to_csv(f"{HERE}/brainspan_DMD_isoform_exons_persample.csv", index=False)

ctx = cols[cols.ctx].copy()
print(f"\ncortical samples: {len(ctx)} (structures {sorted(ctx.structure_acronym.unique())})")
def period_table(y, label):
    out = []
    for lab, lo, hi in PERIODS:
        m = (ctx.pcw >= lo) & (ctx.pcw < hi)
        yy = y[m]
        out.append(dict(period=lab, n=int(m.sum()), mean=yy.mean(), sem=yy.std(ddof=1) / np.sqrt(len(yy)) if len(yy) > 1 else np.nan,
                        median=np.median(yy)))
    t = pd.DataFrame(out); t.insert(0, "measure", label); return t
tabs = pd.concat([period_table(ctx.DP140_exon_RPKM.values, "DP140 first exon RPKM"),
                  period_table(ctx.Dp71_exon_RPKM.values, "Dp71 first exon RPKM"),
                  period_table(ctx.DP427_5p_exons_meanRPKM.values, "DP427-only 5' exons mean RPKM"),
                  period_table(ctx.shared_exons_meanRPKM.values, "shared exons mean RPKM"),
                  period_table(ctx.DP140_fraction_proxy.values, "DP140 first exon / shared exons")])
tabs.to_csv(f"{HERE}/brainspan_DMD_isoform_by_period.csv", index=False)
pd.set_option("display.width", 200)
for m, g in tabs.groupby("measure", sort=False):
    print(f"\n{m}:"); print(g[["period", "n", "mean", "sem", "median"]].to_string(index=False, float_format=lambda x: f"{x:.3f}"))

# prenatal vs postnatal, and fetal peak
pre = ctx[ctx.pcw < 40]; post = ctx[ctx.pcw >= 40]
for k in ["DP140_exon_RPKM", "Dp71_exon_RPKM", "DP427_5p_exons_meanRPKM", "DP140_fraction_proxy"]:
    u = stats.mannwhitneyu(pre[k], post[k], alternative="two-sided")
    print(f"{k:28s} prenatal median {pre[k].median():.3f} (n={len(pre)}) vs postnatal {post[k].median():.3f} (n={len(post)}); "
          f"ratio {pre[k].median()/max(post[k].median(),1e-9):.2f}; Mann-Whitney p={u.pvalue:.1e}")
rho = stats.spearmanr(ctx.pcw, ctx.DP140_exon_RPKM)
print(f"Spearman DP140 exon vs age (log pcw): rho={rho.statistic:.2f} p={rho.pvalue:.1e}")
lo = lowess(ctx.DP140_exon_RPKM, np.log10(ctx.pcw), frac=0.4, return_sorted=True)
pk = lo[np.argmax(lo[:, 1])]
print(f"LOWESS peak of DP140 first exon at {10**pk[0]:.1f} pcw (RPKM {pk[1]:.2f})")

# ---- figure: per-sample points + LOWESS + period means, DP140 first exon vs DP427-only exons vs Dp71 ----
ap = argparse.ArgumentParser(); ap.add_argument("--figsize", nargs=2, type=float); ap.add_argument("--out"); A_ = ap.parse_args()
FS = tuple(A_.figsize) if A_.figsize else (10.5, 3.2)
figprov.apply_arial()
fig, axes = plt.subplots(1, 3, figsize=FS, constrained_layout=True)
edges = [0, 12.5, 18.5, 40, 93, 650, 1050, 3000]
# Each isoform is represented by whatever the BrainSpan exon matrix can resolve: DP140 and
# Dp71 by their own first exon, DP427 by the mean of the exons unique to it, since it has
# no single diagnostic exon here. The titles say which, so the panels are not read alike.
for ax, (k, ttl, col) in zip(axes, [("DP140_exon_RPKM", "Dp140 first exon", "#c0392b"),
                                    ("DP427_5p_exons_meanRPKM", "Exons upstream of Dp140 (mean of %d)" % len(up), "#2c3e50"),   # 17 of the 53 are also DP260 exons (r4 N19, 2026-09-25)
                                    ("Dp71_exon_RPKM", "Dp71 first exon", "#1f77b4")]):
    x = np.log10(ctx.pcw); y = ctx[k].values
    ax.scatter(x, y, s=8, color="#9a9a9a", alpha=.45, edgecolor="none", zorder=2)
    l = lowess(y, x, frac=.4, return_sorted=True); ax.plot(l[:, 0], l[:, 1], color=col, lw=2, zorder=4)
    for lab, lo_, hi_ in PERIODS:
        m = (ctx.pcw >= lo_) & (ctx.pcw < hi_); yy = y[m]
        if len(yy) > 1:
            ax.errorbar(np.log10(np.median(ctx.pcw[m])), yy.mean(), yerr=1.96 * yy.std(ddof=1) / np.sqrt(len(yy)),
                        fmt="o", color="black", ms=3.5, capsize=2, lw=1, zorder=5)
    for e in edges[1:4]: ax.axvline(np.log10(e), color="#cccccc", lw=.6, ls="--", zorder=1)
    # six age labels collide once a sub-panel is narrower than about 2 in, so the
    # intermediate ones drop out and the ends and birth stay
    if FS[0] / 3.0 >= 2.0:
        ticks, labs = [8, 18, 40, 93, 650, 2200], ["8 pcw", "18", "birth", "1 yr", "11 yr", "40 yr"]
    else:
        ticks, labs = [8, 40, 650, 2200], ["8 pcw", "birth", "11 yr", "40 yr"]
    ax.set_xticks(np.log10(ticks))
    _narrow = FS[0] / 3.0 < 2.0   # the age labels collide when horizontal in a sub-panel this narrow (2026-09-25)
    ax.set_xticklabels(labs, fontsize=6, rotation=45 if _narrow else 0, ha="right" if _narrow else "center", rotation_mode="anchor" if _narrow else "default")
    ax.set_title(ttl.replace(" first exon", "\nfirst exon").replace(" of Dp140 (", " of\nDp140 (") if FS[0] / 3.0 < 2.0 else ttl, fontsize=7)   # two lines when narrow: one line ran into the next title (r4 N39, 2026-09-27)
    ax.set_ylabel("RPKM", fontsize=6.5); ax.tick_params(labelsize=6)
    ax.set_xlabel("age (log scale)", fontsize=6.5)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
figprov.save_figure(fig, A_.out or f"{HERE}/figures/brainspan_DP140_exon_trajectory", savefig_kwargs={"bbox_inches": None},
                    inputs=[f"{HERE}/brainspan_DMD_isoform_exons_persample.csv"], script=__file__,
                    note="DP140 first-exon RPKM across development, BrainSpan exon matrix 267666524")
