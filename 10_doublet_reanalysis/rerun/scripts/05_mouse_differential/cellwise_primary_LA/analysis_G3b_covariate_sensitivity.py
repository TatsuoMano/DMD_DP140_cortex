#!/usr/bin/env python3
"""G3b: covariate sensitivity of the CW Down-113 and CW Up-23 modules in PN_L6_Htr2c (PB Down-31 reproduces
K_pb_modules/S4_covariate_sensitivity_PB.csv). Same covariates and formulas as
Manuscript/Figures/figures_for_final/_S4_qc_sensitivity_PB.py:
  per cell (n = 3,482, all three genotypes, reference = mdx23): OLS module ~ genotype [+ log10 UMI + percent.mt + IEG]
  per animal (8 mdx23 and mdx52 animals): OLS animal-mean module ~ is_mdx52 [+ mean log10 UMI + mean percent.mt + mean IEG]
  Pearson r per cell between the module and log10 UMI, percent.mt, IEG (as S4), plus raw UMI and detected genes (nFeature_RNA).
beta is mdx52 minus mdx23 in raw module units (negative = lower in mdx52); beta_WT_units divides it by the WT
animal mean of the module (the unit of G3a), so that it is comparable with the step.
Input: K_pb_modules/data/per_cell_modules_all_celltypes.csv. Extra rows (not in S4): per-animal model adjusted for log10 UMI only (5 residual df); animal-mean log10 UMI per genotype.
Outputs: G3b_covariate_models.tsv, G3b_cell_correlations.tsv."""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import numpy as np, pandas as pd, statsmodels.api as sm, statsmodels.formula.api as smf
from scipy import stats
from _la_common import *
import drsets as DS   # retargeted (wave 2)
check_genesets()
d = pd.read_csv(f"{KD}/per_cell_modules_all_celltypes.csv"); d = d[d.celltype42 == "PN_L6_Htr2c"].copy(); assert len(d) == DR.expected_n("PN_L6_Htr2c")
d["log_nCount"] = np.log10(d.nCount_RNA); d["log_nFeature"] = np.log10(d.nFeature_RNA)
d["Condition"] = pd.Categorical(d.Condition, ["mdx23", "WT", "mdx52"])
rows, cors = [], []
for s in DS.scorable(DS.mod_with_old(["CW_Down113", "CW_Up23", "PB_Down31"])):
    m0 = smf.ols(f"{s} ~ C(Condition, Treatment('mdx23'))", d).fit()
    m1 = smf.ols(f"{s} ~ C(Condition, Treatment('mdx23')) + log_nCount + Q('percent.mt') + IEG", d).fit()
    k52 = [c for c in m0.params.index if "mdx52" in c][0]
    a = d.groupby(["Sample", "Condition"], observed=True).agg(M=(s, "mean"), log_nCount=("log_nCount", "mean"), mt=("percent.mt", "mean"), IEG=("IEG", "mean")).reset_index()
    kWT = a.loc[a.Condition == "WT", "M"].mean()
    a = a[a.Condition.isin(["mdx23", "mdx52"])].copy(); a["is52"] = (a.Condition == "mdx52").astype(float); assert len(a) == 8
    pa0 = sm.OLS(a.M, sm.add_constant(a[["is52"]])).fit(); pa1 = sm.OLS(a.M, sm.add_constant(a[["is52", "log_nCount", "mt", "IEG"]])).fit()
    pa2 = sm.OLS(a.M, sm.add_constant(a[["is52", "log_nCount"]])).fit()   # extra (not in S4): log10 UMI only, 5 residual df
    for lvl, lab, m, kk, n in [("cell", "unadjusted", m0, k52, len(d)), ("cell", "adjusted (log10 UMI, mito, IEG)", m1, k52, len(d)),
                               ("animal", "unadjusted", pa0, "is52", 8), ("animal", "adjusted (log10 UMI, mito, IEG)", pa1, "is52", 8),
                               ("animal", "extra: adjusted (log10 UMI only)", pa2, "is52", 8)]:
        ci = m.conf_int().loc[kk]
        rows.append(dict(set=s, level=lvl, model=lab, n=n, beta_mdx52_vs_mdx23=m.params[kk], se=m.bse[kk], ci95_lo=ci[0], ci95_hi=ci[1],
                         beta_WT_units=m.params[kk] / kWT, t=m.tvalues[kk], p=m.pvalues[kk], df_resid=int(m.df_resid), test="OLS t test of the genotype coefficient"))
    for cov in ["log_nCount", "nCount_RNA", "nFeature_RNA", "log_nFeature", "percent.mt", "IEG"]:
        r, p = stats.pearsonr(d[s], d[cov]); rho = stats.spearmanr(d[s], d[cov]).statistic
        cors.append(dict(set=s, covariate=cov, n_cells=len(d), pearson_r=r, pearson_p=p, spearman_rho=rho))
    for c in ["mdx23", "mdx52"]:
        cors.append(dict(set=s, covariate=f"animal-mean log10 UMI, {c} (mean of 4 animals)", n_cells=int((d.Condition == c).sum()), pearson_r=np.nan, pearson_p=np.nan, spearman_rho=np.nan, value=a.loc[a.Condition == c, "log_nCount"].mean()))
res = pd.DataFrame(rows); cr = pd.DataFrame(cors)
_ref = DS.old_reference(DR.mirror("2026-09-03_full_reaudit/K_pb_modules/S4_covariate_sensitivity_PB.csv", must_exist=False), "G3b PB Down cell-level models")
if _ref is not None:   # retargeted: the old S4 table is an old output (replay mirrors only)
    old = pd.read_csv(_ref); pr = res[(res.set == DS.mod("PB_Down31")) & (res.level == "cell")]
    assert np.allclose(pr.beta_mdx52_vs_mdx23.values, old.beta_mdx52_vs_mdx23.values) and np.allclose(pr.se.values, old.se.values)
res.to_csv(f"{OUT}/G3b_covariate_models.tsv", sep="\t", index=False); cr.to_csv(f"{OUT}/G3b_cell_correlations.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); print(res.to_string(index=False)); print(cr.to_string(index=False))
