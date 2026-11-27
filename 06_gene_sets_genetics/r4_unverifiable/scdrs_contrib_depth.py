import os  # code release: paths read from the environment (EDITS.md)
# Read-only summary for PD-r4-277: per-nucleus number of scored scDRS disease genes detected (count>0),
# its relation to sequencing depth, and scDRS norm_score vs depth, by cell type and animal.
import sys, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from scipy.stats import spearmanr
P = (os.environ["DMD_SERVER_ROOT"])
a = ad.read_h5ad(f"{P}/server_analysis_2026-06-19/B1_scDRS_MAGMA/tl0234.h5ad")
sc = pd.read_csv(f"{P}/server_analysis_2026-09-24_scdrs_mgi/work/g500_c10000/ASD.full_score.gz", sep="\t", index_col=0, usecols=[0,1,2])
gs = pd.read_csv(f"{P}/server_analysis_2026-09-24_scdrs_mgi/results/asd_top500_mgi.gs", sep="\t")
genes = [g.split(":")[0] for g in gs.GENESET.iloc[0].split(",")]
X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
# scDRS filter: cells >=250 genes, genes detected in >=50 cells (flag-filter-data True)
ngc = np.asarray((X > 0).sum(1)).ravel(); keepc = ngc >= 250
ncell = np.asarray((X[keepc] > 0).sum(0)).ravel(); keepg = ncell >= 50
var = pd.Index(a.var_names)
scored = [g for g in genes if g in var and keepg[var.get_loc(g)]]
print(f"#h5ad {a.n_obs} cells x {a.n_vars} genes; filtered cells {keepc.sum()}; gene-set genes {len(genes)}; scored {len(scored)}")
idx = [var.get_loc(g) for g in scored]
Xs = X[keepc][:, idx]
contrib = np.asarray((Xs > 0).sum(1)).ravel()
umi = np.asarray(X[keepc].sum(1)).ravel()
obs = a.obs.loc[keepc].copy()
obs["contrib"] = contrib; obs["umi"] = umi
obs = obs.join(sc, how="left")
print(f"#cells with score {obs.norm_score.notna().sum()}")
r1 = spearmanr(obs.contrib, obs.umi); r2 = spearmanr(obs.norm_score, obs.umi, nan_policy="omit"); r3 = spearmanr(obs.raw_score, obs.umi, nan_policy="omit")
print(f"#all nuclei: contrib median {np.median(contrib):.0f} IQR {np.percentile(contrib,25):.0f}-{np.percentile(contrib,75):.0f} range {contrib.min()}-{contrib.max()}")
print(f"#spearman contrib~UMI rho={r1.correlation:.3f} p={r1.pvalue:.2g}; norm_score~UMI rho={r2.correlation:.3f} p={r2.pvalue:.2g}; raw_score~UMI rho={r3.correlation:.3f}")
ct = "cell_type"; an = [c for c in ["Sample","orig.ident","sample"] if c in obs.columns][0]
print("#by cell type")
print("cell_type\tn\tcontrib_median\tumi_median\trho_contrib_umi\trho_norm_umi")
for k, d in obs.groupby(ct, observed=True):
    print(f"{k}\t{len(d)}\t{np.median(d.contrib):.0f}\t{np.median(d.umi):.0f}\t{spearmanr(d.contrib,d.umi).correlation:.3f}\t{spearmanr(d.norm_score,d.umi,nan_policy='omit').correlation:.3f}")
print(f"#by animal ({an})")
print("animal\tn\tcontrib_median\tumi_median")
for k, d in obs.groupby(an, observed=True):
    print(f"{k}\t{len(d)}\t{np.median(d.contrib):.0f}\t{np.median(d.umi):.0f}")
g = obs.groupby(ct, observed=True).agg(c=("contrib","median"), u=("umi","median"), s=("norm_score","mean"))
print(f"#type-level spearman mean norm_score~median UMI rho={spearmanr(g.s,g.u).correlation:.3f} p={spearmanr(g.s,g.u).pvalue:.3g}; median contrib~median UMI rho={spearmanr(g.c,g.u).correlation:.3f}")
