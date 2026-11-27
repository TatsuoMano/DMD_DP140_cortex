# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
# Depth-adjusted re-test of PN_L6_Htr2c regulon activity (AUCell) at the Dp140-loss step (mdx23 vs mdx52).
#
# Inputs (local copies in data/):
#   mouse_auc_matrix_with_loom_counts.csv.gz  per-cell AUCell (192 regulons) + loom nCount_RNA + Sample,
#       3,482 PN_L6_Htr2c nuclei, dumped from ncnp-linux:${DMD_SCI3_ROOT}/F6_production_mouse/
#       mouse_auc.loom and mouse_full.loom (see ../2026-09-28_r4_unverifiable/commands.log)
#   F6C_per_mouse_AUC.csv, F6_limma_dp140_regulon_stats.csv  the original per-mouse table and limma output
#       (../2026-04-27_results_inventory/F6_SCENIC/, produced by F6_limma_dp140.R)
#
# The original test (F6_limma_dp140.R) is limma lmFit + eBayes on per-mouse mean AUCell, mdx23 vs mdx52 only
# (n=4 vs 4), coefficient = mdx23 - mdx52. R is not installed locally, so limma's lmFit / squeezeVar
# (fitFDist, legacy path used when all residual df are equal) / moderated t are re-implemented below and checked
# against the stored limma output for all 192 regulons before any adjusted model is fitted.
import numpy as np, pandas as pd
from pathlib import Path
from scipy.special import digamma, polygamma
from scipy.stats import t as tdist
from statsmodels.stats.multitest import multipletests

HERE = Path(__file__).resolve().parent
RES = Path(DR.out("2026-09-28_regulon_depth/results"))   # retargeted: results in the mirror; the data/ copies are replaced by the L11 tables of the mirror
RES.mkdir(exist_ok=True)
trigamma = lambda x: polygamma(1, x)

def trigamma_inverse(x):
    x = np.asarray(x, float)
    if x > 1e7: return 1 / np.sqrt(x)
    if x < 1e-6: return 1 / x
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = trigamma(y)
        dif = tri * (1 - tri / x) / polygamma(2, y)
        y = y + dif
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
    """Y: regulons x samples, X: design, c: contrast vector. Returns dict of per-regulon arrays."""
    XtXi = np.linalg.inv(X.T @ X)
    B = Y @ X @ XtXi.T                      # regulons x p
    R = Y - B @ X.T
    df = X.shape[0] - X.shape[1]
    s2 = (R ** 2).sum(1) / df
    d0, s20 = fit_fdist(s2, df)
    s2post = (d0 * s20 + df * s2) / (d0 + df) if np.isfinite(d0) else np.full_like(s2, s20)
    coef = B @ c; su = np.sqrt(c @ XtXi @ c)
    tmod = coef / (su * np.sqrt(s2post)); dft = df + d0
    p = 2 * tdist.sf(np.abs(tmod), dft)
    return dict(coef=coef, se=su * np.sqrt(s2post), t=tmod, p=p, df_resid=df, d0=d0, s20=s20,
                resid_sd=np.sqrt(s2), std_coef=coef / np.sqrt(s2))

def cohen_d(a, b):  # rows = regulons; pooled within-group SD (ddof=1)
    na, nb = a.shape[1], b.shape[1]
    sp = np.sqrt(((na - 1) * a.var(1, ddof=1) + (nb - 1) * b.var(1, ddof=1)) / (na + nb - 2))
    return (a.mean(1) - b.mean(1)) / sp

def bh(p): return multipletests(p, method="fdr_bh")[1]
def rank(p): return pd.Series(p).rank(method="min").astype(int).values

# ---- 1. per-animal mean AUCell and depth --------------------------------------------------------------
cells = pd.read_csv(DR.mirror("2026-09-28_r4_unverifiable/data/mouse_auc_matrix_with_loom_counts.csv.gz"), index_col=0)
regs = [c for c in cells.columns if c.endswith("(+)")]
assert len(cells) == DR.expected_n("PN_L6_Htr2c") and len(regs) == 192, (len(cells), DR.expected_n("PN_L6_Htr2c"), len(regs))
animals = [f"{g}_{i}" for g in ("WT", "mdx23", "mdx52") for i in range(1, 5)]
auc = cells.groupby("Sample")[regs].mean().loc[animals]
cells = cells.copy(); cells["log10_nCount"] = np.log10(cells["loom_nCount_RNA"])
dep = pd.DataFrame({
    "genotype": [a.split("_")[0] for a in animals],
    "n_nuclei": cells.groupby("Sample").size().loc[animals].values,
    "nCount_median": cells.groupby("Sample")["loom_nCount_RNA"].median().loc[animals].values,
    "mean_log10_nCount": cells.groupby("Sample")["log10_nCount"].mean().loc[animals].values,
}, index=animals)
dep["log10_nCount_median"] = np.log10(dep["nCount_median"])
dep.to_csv(RES / "animal_depth.tsv", sep="\t", index_label="animal")

orig_auc = pd.read_csv(DR.mirror("2026-04-27_results_inventory/F6_SCENIC/F6C_per_mouse_AUC.csv")).set_index("Sample").loc[animals, regs]
max_abs_auc_diff = np.abs(orig_auc.values - auc.values).max()

# ---- 2. unadjusted reproduction --------------------------------------------------------------------------
g = dep["genotype"]
i8 = g.isin(["mdx23", "mdx52"]).values
Y8 = auc.values[i8].T; Y12 = auc.values.T
is23_8 = (g[i8] == "mdx23").astype(float).values
X_un = np.column_stack([np.ones(8), is23_8])          # coef2 = mdx23 - mdx52, as in F6_limma_dp140.R
un = limma_ebayes(Y8, X_un, np.array([0, 1.0]))
a23 = auc.values[(g == "mdx23").values].T; a52 = auc.values[(g == "mdx52").values].T
d_un = cohen_d(a23, a52)

orig = pd.read_csv(DR.mirror("2026-04-27_results_inventory/F6_SCENIC/F6_limma_dp140_regulon_stats.csv")).set_index("regulon").loc[regs]
repro = dict(max_abs_logFC=np.abs(orig.logFC.values - un["coef"]).max(),
             max_abs_t=np.abs(orig.t.values - un["t"]).max(),
             max_abs_p=np.abs(orig["P.Value"].values - un["p"]).max(),
             max_abs_q=np.abs(orig["adj.P.Val"].values - bh(un["p"])).max())
nominal_orig = sorted(orig.index[orig["P.Value"] < 0.05])
nominal_un = sorted(np.array(regs)[un["p"] < 0.05])

# ---- 3. depth-adjusted models --------------------------------------------------------------------------
res = {}
# U12: 12 animals, genotype(3) only, no depth -- separates the effect of adding WT animals from adding depth
res["U12"] = limma_ebayes(Y12, pd.get_dummies(dep["genotype"]).loc[:, ["WT", "mdx23", "mdx52"]].astype(float).values,
                          np.array([0, 1.0, -1.0]))
for cov in ("log10_nCount_median", "mean_log10_nCount"):
    z8 = dep[cov].values[i8]; z12 = dep[cov].values
    tag = "" if cov == "log10_nCount_median" else "_meanlog"
    # A8: AUC ~ genotype + depth, mdx23 and mdx52 only (residual df 5)
    res["A8" + tag] = limma_ebayes(Y8, np.column_stack([np.ones(8), is23_8, z8]), np.array([0, 1.0, 0]))
    # A12: AUC ~ 0 + genotype(3) + depth, 12 animals, contrast mdx23 - mdx52 (residual df 8)
    G = pd.get_dummies(g).loc[:, ["WT", "mdx23", "mdx52"]].astype(float).values
    res["A12" + tag] = limma_ebayes(Y12, np.column_stack([G, z12]), np.array([0, 1.0, -1.0, 0]))
    if tag: continue
    # R12: residualize each regulon on depth across the 12 animals (genotype-blind), then the unadjusted test
    Z = np.column_stack([np.ones(12), z12])
    E12 = Y12 - (Y12 @ Z @ np.linalg.inv(Z.T @ Z).T) @ Z.T
    res["R12"] = limma_ebayes(E12[:, i8], X_un, np.array([0, 1.0]))
    res["R12"]["cohen_d"] = cohen_d(E12[:, (g == "mdx23").values], E12[:, (g == "mdx52").values])
    # R8: residualize on depth within the 8 test animals only, then the unadjusted test
    Z8 = np.column_stack([np.ones(8), z8])
    E8 = Y8 - (Y8 @ Z8 @ np.linalg.inv(Z8.T @ Z8).T) @ Z8.T
    res["R8"] = limma_ebayes(E8, X_un, np.array([0, 1.0]))
    res["R8"]["cohen_d"] = cohen_d(E8[:, is23_8 == 1], E8[:, is23_8 == 0])

# depth vs genotype among the 8 test animals and across 12
from scipy.stats import ttest_ind, spearmanr
dz = dep["log10_nCount_median"]
depth_t = ttest_ind(dz[g == "mdx23"], dz[g == "mdx52"])
# correlation of each regulon's per-animal AUC with depth (12 animals)
rho12 = np.array([spearmanr(Y12[j], dz.values).correlation for j in range(192)])
# depth slope in A12
X12 = np.column_stack([pd.get_dummies(g).loc[:, ["WT", "mdx23", "mdx52"]].astype(float).values, dz.values])
slope = limma_ebayes(Y12, X12, np.array([0, 0, 0, 1.0]))

# ---- 4. tables -----------------------------------------------------------------------------------------
tab = pd.DataFrame(index=regs)
tab["mean_WT"], tab["mean_mdx23"], tab["mean_mdx52"] = [auc.values[(g == k).values].mean(0) for k in ("WT", "mdx23", "mdx52")]
tab["un_logFC"], tab["un_d"], tab["un_t"], tab["un_p"] = un["coef"], d_un, un["t"], un["p"]
tab["un_q"], tab["un_rank"] = bh(un["p"]), rank(un["p"])
for k, r in res.items():
    tab[f"{k}_coef"] = r["coef"]
    tab[f"{k}_effect"] = r["cohen_d"] if "cohen_d" in r else r["std_coef"]
    tab[f"{k}_t"], tab[f"{k}_p"], tab[f"{k}_q"], tab[f"{k}_rank"] = r["t"], r["p"], bh(r["p"]), rank(r["p"])
tab["rho_AUC_depth_12animals"] = rho12
tab["A12_depth_slope"], tab["A12_depth_slope_p"] = slope["coef"], slope["p"]
tab.index.name = "regulon"
tab.to_csv(RES / "regulon_depth_all.tsv", sep="\t", float_format="%.6g")

focus = ["Hivep2(+)", "Zfp148(+)"] + [r for r in nominal_orig if r not in ("Hivep2(+)", "Zfp148(+)")]
tab.loc[focus].to_csv(RES / "regulon_depth_focus.tsv", sep="\t", float_format="%.6g")

with open(RES / "summary.txt", "w") as f:
    P = lambda *a: print(*a, file=f)
    P(f"per-animal mean AUC vs F6C_per_mouse_AUC.csv: max |diff| {max_abs_auc_diff:.3g}")
    P("reproduction vs F6_limma_dp140_regulon_stats.csv: " + ", ".join(f"{k} {v:.3g}" for k, v in repro.items()))
    P(f"unadjusted: d0 {un['d0']:.4f}, s0^2 {un['s20']:.4g}, df.total {un['df_resid'] + un['d0']:.4f}; "
      f"nominal p<0.05 {len(nominal_un)} (orig {len(nominal_orig)}, identical {nominal_un == nominal_orig}); min q {bh(un['p']).min():.4f}")
    for k in ("Hivep2(+)", "Zfp148(+)"):
        j = regs.index(k); P(f"  {k}: d {d_un[j]:.4f} p {un['p'][j]:.4f} t {un['t'][j]:.3f}")
    P(f"depth (log10 median nCount) mdx23 vs mdx52: means {dz[g=='mdx23'].mean():.3f} vs {dz[g=='mdx52'].mean():.3f}, "
      f"Student t {depth_t.statistic:.3f}, p {depth_t.pvalue:.4f}")
    P(f"regulon AUC ~ depth across 12 animals (Spearman): median rho {np.median(rho12):.3f}; "
      f"A12 depth-slope nominal p<0.05 in {(slope['p'] < 0.05).sum()} of 192, min q {bh(slope['p']).min():.3f}")
    for k, r in res.items():
        nom = sorted(np.array(regs)[r["p"] < 0.05])
        P(f"{k}: df_resid {r['df_resid']}, d0 {r['d0']:.3f}, df.total {r['df_resid'] + r['d0']:.3f}; nominal {len(nom)}; "
          f"kept from 13 {len(set(nom) & set(nominal_orig))}; new {sorted(set(nom) - set(nominal_orig))}; "
          f"min q {bh(r['p']).min():.4f} ({regs[int(np.argmin(r['p']))]})")
        P(f"    nominal set: {', '.join(x.replace('(+)', '') for x in nom)}")
print(open(RES / "summary.txt").read())

# ---- 5. leverage check for A12: drop one animal at a time (11 animals, same model) ------------------------
rows = []
X12full = np.column_stack([pd.get_dummies(g).loc[:, ["WT", "mdx23", "mdx52"]].astype(float).values, dz.values])
for drop in [None] + animals:
    keep = np.ones(12, bool) if drop is None else (np.array(animals) != drop)
    r = limma_ebayes(Y12[:, keep], X12full[keep], np.array([0, 1.0, -1.0, 0]))
    q = bh(r["p"])
    for k in ("Hivep2(+)", "Zfp148(+)", "Smad1(+)"):
        j = regs.index(k)
        rows.append(dict(dropped=drop or "none", regulon=k, coef=r["coef"][j], effect=r["std_coef"][j],
                         p=r["p"][j], q=q[j], rank=rank(r["p"])[j], n_regulons_q_lt_005=int((q < 0.05).sum())))
loo = pd.DataFrame(rows)
loo.to_csv(RES / "A12_leave_one_animal_out.tsv", sep="\t", index=False, float_format="%.6g")
with open(RES / "summary.txt", "a") as f:
    for k in ("Hivep2(+)", "Zfp148(+)", "Smad1(+)"):
        s = loo[(loo.regulon == k) & (loo.dropped != "none")]
        print(f"A12 leave-one-out {k}: p range {s.p.min():.2g}-{s.p.max():.2g}, q range {s.q.min():.3f}-{s.q.max():.3f}, "
              f"q<0.05 in {(s.q < 0.05).sum()} of 12; coef range {s.coef.min():.4f}-{s.coef.max():.4f}; "
              f"max q when dropping {s.loc[s.q.idxmax(), 'dropped']}", file=f)
    j = regs.index("Hivep2(+)")
    print(f"Hivep2 A12 depth slope {slope['coef'][j]:.4f} per log10 unit (p {slope['p'][j]:.2g}); "
          f"A12 coef {res['A12']['coef'][j]:.4f} vs unadjusted {un['coef'][j]:.4f}; resid SD A12 {res['A12']['resid_sd'][j]:.4g} "
          f"vs unadjusted {un['resid_sd'][j]:.4g}", file=f)
print(open(RES / "summary.txt").read().split("A12 leave")[1:])
