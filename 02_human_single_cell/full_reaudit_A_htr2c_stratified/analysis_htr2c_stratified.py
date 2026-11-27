"""Does HTR2C add information about DP140 beyond cell-type identity?

The manuscript reports a whole-dataset hypergeometric enrichment of DP140+ among HTR2C+
cells (2.96-fold) and a Fisher test restricted to excitatory neurons (OR 2.01). Neither
separates the HTR2C effect from the fact that HTR2C is itself a deep-layer marker
(43.5% of Ex_Neuron_L56 against 4.6% overall). This script asks the stratified question.

Inputs follow DATA_CONTRACT C1: isoform membership from the barcode lists, cell type and
HTR2C status from 09_FCtx1_meta_full.csv.
"""
import os, sys
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.contingency_tables import StratifiedTable
import statsmodels.api as sm

ROOT = os.path.expanduser("~/Dropbox/Research/DMD-research/Analysis")
META = f"{ROOT}/2026-06-12_server_analysis/fctx_results/09_FCtx1_meta_full.csv"
BC = f"{ROOT}/2026-04-27_results_inventory/human_FCtx_longread"
OUT = os.path.dirname(os.path.abspath(__file__))

meta = pd.read_csv(META, index_col=0)
meta.index = meta.index.str.replace("-FCtx1", "", regex=False)
def load(iso):
    s = set(l.strip() for l in open(f"{BC}/barcodes_{iso}_FCtx1.txt") if l.strip())
    s = {x.replace("-FCtx1", "") for x in s}
    return s
for iso in ["Dp140", "Dp427", "Dp70", "DMD"]:
    meta[f"bc_{iso}"] = meta.index.isin(load(iso))
assert meta.bc_Dp140.sum() == 191 and meta.bc_Dp427.sum() == 1533 and meta.bc_Dp70.sum() == 64
meta["HTR2C_pos"] = meta["HTR2C_pos"].astype(bool)
meta["DP140"] = meta["bc_Dp140"].astype(int)
meta["HTR2C"] = meta["HTR2C_pos"].astype(int)

lines = []
def p(s=""):
    print(s); lines.append(s)

p("# HTR2C x DP140, stratified by cell type (FCtx1, 8,055 cells)\n")

# 1. whole-dataset, reproduce
k = int(((meta.DP140 == 1) & (meta.HTR2C == 1)).sum())
n_dp = int(meta.DP140.sum()); n_h = int(meta.HTR2C.sum()); N = len(meta)
fold = (k / n_dp) / (n_h / N)
p_hyp = stats.hypergeom.sf(k - 1, N, n_h, n_dp)
p(f"Whole dataset: k={k} of {n_dp} DP140+ are HTR2C+; HTR2C baseline {n_h/N:.3%}; "
  f"fold={fold:.2f}; hypergeometric p={p_hyp:.2e}")

# 2. per-cell-type 2x2 tables
rows = []
for ct, g in meta.groupby("celltype"):
    a = int(((g.HTR2C == 1) & (g.DP140 == 1)).sum()); b = int(((g.HTR2C == 1) & (g.DP140 == 0)).sum())
    c = int(((g.HTR2C == 0) & (g.DP140 == 1)).sum()); d = int(((g.HTR2C == 0) & (g.DP140 == 0)).sum())
    orr, pf = stats.fisher_exact([[a, b], [c, d]])
    rows.append(dict(celltype=ct, n=len(g), HTR2C_pos=a + b, DP140_pos=a + c,
                     DP140_in_HTR2Cpos=a, rate_HTR2Cpos=a / (a + b) if a + b else np.nan,
                     rate_HTR2Cneg=c / (c + d) if c + d else np.nan, OR=orr, fisher_p=pf))
tab = pd.DataFrame(rows).sort_values("DP140_pos", ascending=False)
tab.to_csv(f"{OUT}/per_celltype_2x2.csv", index=False)
p("\n## Per-cell-type 2x2 (DP140 rate among HTR2C+ vs HTR2C-)\n")
p(tab.to_string(index=False, float_format=lambda x: f"{x:.3g}"))

# 3. Cochran-Mantel-Haenszel over cell types (strata with any HTR2C+ and any DP140+)
tables = []
for ct, g in meta.groupby("celltype"):
    if g.HTR2C.sum() == 0 or g.DP140.sum() == 0:
        continue
    t = np.array([[((g.HTR2C == 1) & (g.DP140 == 1)).sum(), ((g.HTR2C == 1) & (g.DP140 == 0)).sum()],
                  [((g.HTR2C == 0) & (g.DP140 == 1)).sum(), ((g.HTR2C == 0) & (g.DP140 == 0)).sum()]])
    tables.append(t)
st = StratifiedTable(tables)
cmh = st.test_null_odds(correction=True)
p(f"\n## Cochran-Mantel-Haenszel across {len(tables)} informative cell types")
p(f"pooled OR (MH) = {st.oddsratio_pooled:.2f}  95% CI {st.oddsratio_pooled_confint()[0]:.2f}-{st.oddsratio_pooled_confint()[1]:.2f}")
p(f"CMH chi2 = {cmh.statistic:.2f}, p = {cmh.pvalue:.3g}")
bd = st.test_equal_odds()
p(f"Breslow-Day homogeneity of OR: chi2 = {bd.statistic:.2f}, p = {bd.pvalue:.3g}")

# 4. Excitatory neurons only: CMH over the three layer classes
ex = meta[meta.celltype.str.startswith("Ex_Neuron")]
tables_ex = []
for ct, g in ex.groupby("celltype"):
    tables_ex.append(np.array([[((g.HTR2C == 1) & (g.DP140 == 1)).sum(), ((g.HTR2C == 1) & (g.DP140 == 0)).sum()],
                               [((g.HTR2C == 0) & (g.DP140 == 1)).sum(), ((g.HTR2C == 0) & (g.DP140 == 0)).sum()]]))
st_ex = StratifiedTable(tables_ex)
p(f"\n## Excitatory neurons only, stratified by layer class (L2/3, L4, L5/6)")
p(f"pooled OR (MH) = {st_ex.oddsratio_pooled:.2f}  95% CI {st_ex.oddsratio_pooled_confint()[0]:.2f}-{st_ex.oddsratio_pooled_confint()[1]:.2f}; "
  f"CMH p = {st_ex.test_null_odds(correction=True).pvalue:.3g}")
a = ex[ex.celltype == "Ex_Neuron_L56"]
t56 = [[int(((a.HTR2C == 1) & (a.DP140 == 1)).sum()), int(((a.HTR2C == 1) & (a.DP140 == 0)).sum())],
       [int(((a.HTR2C == 0) & (a.DP140 == 1)).sum()), int(((a.HTR2C == 0) & (a.DP140 == 0)).sum())]]
orr, pf = stats.fisher_exact(t56)
p(f"Ex_Neuron_L56 alone: {t56}  DP140 rate HTR2C+ {t56[0][0]/sum(t56[0]):.1%} vs HTR2C- {t56[1][0]/sum(t56[1]):.1%}; "
  f"Fisher OR={orr:.2f}, p={pf:.3f}")
un_ex = stats.fisher_exact([[int(((ex.HTR2C == 1) & (ex.DP140 == 1)).sum()), int(((ex.HTR2C == 1) & (ex.DP140 == 0)).sum())],
                            [int(((ex.HTR2C == 0) & (ex.DP140 == 1)).sum()), int(((ex.HTR2C == 0) & (ex.DP140 == 0)).sum())]])
p(f"Excitatory unstratified (manuscript value): OR={un_ex[0]:.2f}, p={un_ex[1]:.3g}")

# 5. Logistic regression: DP140 ~ HTR2C + celltype (+ depth)
meta["log_nCount"] = np.log10(meta.nCount_RNA)
X = pd.get_dummies(meta[["HTR2C", "celltype"]], columns=["celltype"], drop_first=True, dtype=float)
X = sm.add_constant(X)
m1 = sm.Logit(meta.DP140, X).fit(disp=0)
X2 = sm.add_constant(pd.concat([X.drop(columns="const"), meta[["log_nCount"]]], axis=1))
m2 = sm.Logit(meta.DP140, X2).fit(disp=0)
p("\n## Logistic regression DP140 ~ HTR2C + cell type")
p(f"HTR2C OR = {np.exp(m1.params['HTR2C']):.2f} (95% CI {np.exp(m1.conf_int().loc['HTR2C',0]):.2f}-{np.exp(m1.conf_int().loc['HTR2C',1]):.2f}), p = {m1.pvalues['HTR2C']:.3g}")
p(f"+ log10(nCount): HTR2C OR = {np.exp(m2.params['HTR2C']):.2f}, p = {m2.pvalues['HTR2C']:.3g}; "
  f"log10(nCount) OR per decade = {np.exp(m2.params['log_nCount']):.2f}, p = {m2.pvalues['log_nCount']:.2g}")

# 6. Does HTR2C track the same gradient among HTR2C- cells? (layer effect independent of HTR2C)
p("\n## Layer gradient of DP140 among HTR2C-negative excitatory cells")
for ct in ["Ex_Neuron_L23", "Ex_Neuron_L4", "Ex_Neuron_L56"]:
    g = ex[(ex.celltype == ct) & (ex.HTR2C == 0)]
    p(f"  {ct:15s} HTR2C-: {int(g.DP140.sum())}/{len(g)} = {g.DP140.mean():.1%}")

open(f"{OUT}/RESULTS.md", "w").write("\n".join(lines) + "\n")
