"""LC / G11a: nucleus-level test of SCENIC regulon activity (AUCell) in PN_L6_Htr2c.

For each of the 192 regulons and two contrasts (mdx23 vs mdx52 = Dp140-loss step; mdx23 vs WT = Dp427-only step):
  (i)   nucleus as unit: two-sided Wilcoxon rank-sum (Mann-Whitney U), mean difference, Cohen's d (pooled SD over nuclei)
  (ii)  linear mixed model AUC ~ genotype + (1 | animal), REML, statsmodels MixedLM; Wald z p (primary) and a
        conservative t p with df = n_animals - 2 = 6 (between-animal df) reported alongside
  (iii) animal-mean limma (lmFit + eBayes, 4 vs 4 animals). mdx23 vs mdx52: stored values copied from
        F6_limma_dp140_regulon_stats.csv and re-derived with a python re-implementation of limma (R is not installed
        locally; the same re-implementation was validated to 1e-14 in 2026-09-28_regulon_depth). mdx23 vs WT: no stored
        limma output exists, so the re-implementation is the only source.
BH q within each method and contrast over 192 regulons. Effects are mdx23 minus comparator (positive = lower in mdx52 / WT).
No random numbers are used. Run: python3.13 analysis_lc_regulon_cellwise.py
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os  # code release: paths read from the environment (EDITS.md)
import warnings
import numpy as np, pandas as pd
from pathlib import Path
from scipy.special import digamma, polygamma
from scipy.stats import t as tdist, norm, mannwhitneyu
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf

ROOT = Path((os.environ["DMD_ROOT"]))
OUT = Path(DR.out("2026-09-29_cellwise_primary/results/LC"))
AUC_CELLS = Path(DR.mirror("2026-09-28_r4_unverifiable/data/mouse_auc_matrix_with_loom_counts.csv.gz"))
F6 = Path(DR.mirror("2026-04-27_results_inventory/F6_SCENIC"))

trigamma = lambda x: polygamma(1, x)
def trigamma_inverse(x):
    if x > 1e7: return 1 / np.sqrt(x)
    if x < 1e-6: return 1 / x
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = trigamma(y); dif = tri * (1 - tri / x) / polygamma(2, y); y = y + dif
        if -dif / y < 1e-8: break
    return y
def fit_fdist(s2, df1):
    x = np.maximum(s2, 0); m = np.median(x); x = np.maximum(x, 1e-5 * m)
    e = np.log(x) - digamma(df1 / 2) + np.log(df1 / 2)
    emean = e.mean(); evar = ((e - emean) ** 2).sum() / (len(e) - 1) - trigamma(df1 / 2)
    if evar > 0:
        d0 = 2 * trigamma_inverse(evar); s20 = np.exp(emean + digamma(d0 / 2) - np.log(d0 / 2))
    else:
        d0 = np.inf; s20 = np.exp(emean)
    return d0, s20
def limma_ebayes(Y, X, c):
    XtXi = np.linalg.inv(X.T @ X); B = Y @ X @ XtXi.T; R = Y - B @ X.T
    df = X.shape[0] - X.shape[1]; s2 = (R ** 2).sum(1) / df; d0, s20 = fit_fdist(s2, df)
    s2post = (d0 * s20 + df * s2) / (d0 + df) if np.isfinite(d0) else np.full_like(s2, s20)
    coef = B @ c; su = np.sqrt(c @ XtXi @ c); tmod = coef / (su * np.sqrt(s2post))
    return coef, tmod, 2 * tdist.sf(np.abs(tmod), df + d0), d0
bh = lambda p: multipletests(np.asarray(p, float), method="fdr_bh")[1]

cells = pd.read_csv(AUC_CELLS, index_col=0)
regs = [c for c in cells.columns if c.endswith("(+)")]
assert len(cells) == DR.expected_n("PN_L6_Htr2c") and len(regs) == 192
cells = cells.copy(); cells["animal"] = cells["Sample"]; cells["genotype"] = cells["Sample"].str.split("_").str[0]
assert set(cells.genotype) == {"WT", "mdx23", "mdx52"} and cells.animal.nunique() == 12
animals = [f"{g}_{i}" for g in ("WT", "mdx23", "mdx52") for i in range(1, 5)]
amean = cells.groupby("animal")[regs].mean().loc[animals]
f6c = pd.read_csv(F6 / "F6C_per_mouse_AUC.csv").set_index("Sample").loc[animals, regs]
chk_amean = float(np.abs(f6c.values - amean.values).max())
assert chk_amean <= 1e-9, f"per-animal mean AUC differs from F6C_per_mouse_AUC.csv of the same L11 run (max {chk_amean:.3g} > 1e-9)"   # retargeted (F15)
stored = pd.read_csv(F6 / "F6_limma_dp140_regulon_stats.csv").set_index("regulon").loc[regs]
cand13 = sorted(stored.index[stored["P.Value"] < 0.05]); assert len(cand13) == 13 or DR.VARIANT != "replay"

log = [f"per-animal mean AUC vs F6C_per_mouse_AUC.csv max|diff| {chk_amean:.3g}"]
tabs = []
for comp in ("mdx52", "WT"):
    sub = cells[cells.genotype.isin(["mdx23", comp])].copy()
    sub["g23"] = (sub.genotype == "mdx23").astype(float)
    a, b = sub[sub.g23 == 1], sub[sub.g23 == 0]
    # animal-level limma
    an = [x for x in animals if x.split("_")[0] in ("mdx23", comp)]
    Y = amean.loc[an, regs].values.T; is23 = np.array([x.startswith("mdx23") for x in an], float)
    lcoef, lt, lp, d0 = limma_ebayes(Y, np.column_stack([np.ones(len(an)), is23]), np.array([0, 1.0]))
    rows = []
    for j, r in enumerate(regs):
        x, y = a[r].values, b[r].values
        md = x.mean() - y.mean()
        sp = np.sqrt(((len(x) - 1) * x.var(ddof=1) + (len(y) - 1) * y.var(ddof=1)) / (len(x) + len(y) - 2))
        wp = mannwhitneyu(x, y, alternative="two-sided").pvalue
        # mixed model on standardized response (Wald p invariant to scaling)
        sd = sub[r].std(); d = pd.DataFrame({"y": (sub[r] - sub[r].mean()) / sd, "g23": sub.g23, "animal": sub.animal})
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            fits = []
            for meth in ("lbfgs", "powell", "nm"):   # keep the highest REML log-likelihood with a finite SE
                try:
                    mm = smf.mixedlm("y ~ g23", d, groups=d["animal"]).fit(reml=True, method=meth, maxiter=2000)
                    if np.isfinite(mm.bse["g23"]) and np.isfinite(mm.llf): fits.append((mm.llf, meth, mm))
                except Exception as e:
                    pass
            warn = ";".join(sorted({type(ww.message).__name__ for ww in w}))
            if fits:
                llf, meth_used, m = max(fits, key=lambda f: f[0])
                beta, se = m.params["g23"] * sd, m.bse["g23"] * sd
                z = beta / se; conv = bool(m.converged); revar = float(m.cov_re.iloc[0, 0]) * sd ** 2
                resvar = float(m.scale) * sd ** 2
            else:
                beta = se = z = revar = resvar = np.nan; conv = False; meth_used = "none"
        rows.append(dict(regulon=r, contrast=f"mdx23_vs_{comp}", n_nuclei_mdx23=len(x), n_nuclei_comp=len(y),
                         mean_mdx23=x.mean(), mean_comp=y.mean(), mean_diff=md, cohen_d_nuclei=md / sp,
                         wilcox_p=wp, lmm_beta=beta, lmm_se=se, lmm_z=z, lmm_p_wald=2 * norm.sf(abs(z)),
                         lmm_p_t6=2 * tdist.sf(abs(z), 6), lmm_var_animal=revar, lmm_var_resid=resvar,
                         lmm_converged=conv, lmm_optimizer=meth_used, lmm_warnings=warn,
                         limma_logFC=lcoef[j], limma_t=lt[j], limma_p=lp[j]))
    T = pd.DataFrame(rows)
    T["wilcox_q"] = bh(T.wilcox_p); T["lmm_q_wald"] = bh(T.lmm_p_wald.fillna(1)); T["lmm_q_t6"] = bh(T.lmm_p_t6.fillna(1))
    T["limma_q"] = bh(T.limma_p)
    if comp == "mdx52":
        s = stored.loc[T.regulon]
        T["limma_stored_logFC"], T["limma_stored_p"], T["limma_stored_q"] = s.logFC.values, s["P.Value"].values, s["adj.P.Val"].values
        log.append("limma reimplementation vs stored (mdx23 vs mdx52): max|dlogFC| %.3g max|dp| %.3g max|dq| %.3g; d0 %.4f" % (
            np.abs(T.limma_logFC - T.limma_stored_logFC).max(), np.abs(T.limma_p - T.limma_stored_p).max(),
            np.abs(T.limma_q - T.limma_stored_q).max(), d0))
        _dl, _dp, _dq = (float(np.abs(T.limma_logFC - T.limma_stored_logFC).max()), float(np.abs(T.limma_p - T.limma_stored_p).max()),
                         float(np.abs(T.limma_q - T.limma_stored_q).max()))   # retargeted (F15)
        assert _dl <= 1e-9 and _dp <= 1e-6 and _dq <= 1e-6, f"limma reimplementation differs from the R limma table of the same L11 run: logFC {_dl:.3g} (tol 1e-9), p {_dp:.3g}, q {_dq:.3g} (tol 1e-6)"
    else:
        T["limma_stored_logFC"] = T["limma_stored_p"] = T["limma_stored_q"] = np.nan
        log.append(f"limma reimplementation mdx23 vs WT: d0 {d0:.4f} (no stored output)")
    T["candidate13"] = T.regulon.isin(cand13)
    assert T[["wilcox_p", "lmm_p_wald", "limma_p"]].notna().all().all()
    for k in ("wilcox_p", "lmm_p_wald", "limma_p"): T[k.replace("_p", "_rank").replace("_wald", "")] = T[k].rank(method="min").astype(int)
    tabs.append(T)
    for meth, q in (("wilcox", "wilcox_q"), ("lmm_wald", "lmm_q_wald"), ("lmm_t6", "lmm_q_t6"), ("limma", "limma_q")):
        hits = T.loc[T[q] < 0.05].sort_values(q)
        log.append(f"mdx23_vs_{comp} {meth}: q<0.05 n={len(hits)} ({len(hits[hits.mean_diff>0])} lower in {comp}, "
                   f"{len(hits[hits.mean_diff<0])} higher); names: " + ", ".join(hits.regulon.str.replace('(+)', '', regex=False)))
    log.append(f"mdx23_vs_{comp} lmm: converged {int(T.lmm_converged.sum())}/192; animal variance 0 (boundary) in "
               f"{int((T.lmm_var_animal < 1e-6 * T.lmm_var_resid).sum())} (var_animal < 1e-6 x residual); optimizer used {T.lmm_optimizer.value_counts().to_dict()}; nominal p<0.05 wilcox {int((T.wilcox_p<0.05).sum())}, lmm {int((T.lmm_p_wald<0.05).sum())}, limma {int((T.limma_p<0.05).sum())}")
all_ = pd.concat(tabs, ignore_index=True)
all_.to_csv(OUT / "G11a_regulon_cellwise_all.tsv", sep="\t", index=False, float_format="%.6g")
foc = all_[all_.candidate13 | all_.regulon.isin(["Hivep2(+)", "Zfp148(+)"])]
foc.to_csv(OUT / "G11a_regulon_cellwise_candidates13.tsv", sep="\t", index=False, float_format="%.6g")
(OUT / "G11a_log.txt").write_text("\n".join(log) + "\n")
print("\n".join(log))
