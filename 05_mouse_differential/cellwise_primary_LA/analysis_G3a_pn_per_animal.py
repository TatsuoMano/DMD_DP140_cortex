#!/usr/bin/env python3
"""G3a: PN_L6_Htr2c per-animal module scores (CW Down-113, CW Up-23; PB Down-31 as a reproduction check).
Formula of K_pb_modules/analysis_pb_modules.py section 1: per-animal mean of the per-cell module (mean log-normalised
expression of the set), normalised to the WT animal mean; steps Dp427-only = WT - mdx23, Dp140-loss = mdx23 - mdx52.
Welch t on the normalised values, exact permutation over all 70 splits, Kruskal-Wallis over the three groups (4 animals each).
Added here: WT vs mdx52 Welch t. Input: K_pb_modules/data/per_animal_celltype_modules.csv; cross-checked against the
per-animal means recomputed from K_pb_modules/data/per_cell_modules_all_celltypes.csv.
Outputs: G3a_pn_per_animal_summary.tsv, G3a_pn_per_animal_values.tsv."""
import numpy as np, pandas as pd
from scipy import stats
from _la_common import *
check_genesets()
agg = pd.read_csv(f"{KD}/per_animal_celltype_modules.csv"); pn = agg[agg.celltype == "PN_L6_Htr2c"].copy()
cell = pd.read_csv(f"{KD}/per_cell_modules_all_celltypes.csv"); cell = cell[cell.celltype42 == "PN_L6_Htr2c"]
assert len(cell) == 3482 and pn.n_cells.sum() == 3482
chk = cell.groupby("Sample")[["CW_Down113", "CW_Up23", "PB_Down31"]].mean()
assert np.allclose(chk.loc[pn.Sample].values, pn[["CW_Down113", "CW_Up23", "PB_Down31"]].values, atol=1e-10)
rows, vals = [], []
for s in ["CW_Down113", "CW_Up23", "PB_Down31"]:
    g = {c: pn.loc[pn.Condition == c, s].values for c in GENOS}; k = g["WT"].mean(); n = {c: g[c] / k for c in GENOS}
    for c in GENOS:
        for smp, v in zip(pn.loc[pn.Condition == c, "Sample"], n[c]):
            vals.append(dict(set=s, Condition=c, Sample=smp, n_nuclei=int(pn.set_index("Sample").loc[smp, "n_cells"]), raw_mean=v * k, WT_normalised=v))
    rows.append(dict(set=s, n_animals_per_group="4/4/4",
                     WT_mean=n["WT"].mean(), WT_sd=n["WT"].std(ddof=1), mdx23_mean=n["mdx23"].mean(), mdx23_sd=n["mdx23"].std(ddof=1),
                     mdx52_mean=n["mdx52"].mean(), mdx52_sd=n["mdx52"].std(ddof=1),
                     step427_WT_minus_mdx23=n["WT"].mean() - n["mdx23"].mean(), step140_mdx23_minus_mdx52=n["mdx23"].mean() - n["mdx52"].mean(),
                     kruskal_H=stats.kruskal(*[g[c] for c in GENOS]).statistic, kruskal_p=stats.kruskal(*[g[c] for c in GENOS]).pvalue,
                     welch_t_23_vs_52=stats.ttest_ind(n["mdx23"], n["mdx52"], equal_var=False).statistic,
                     welch_p_23_vs_52=stats.ttest_ind(n["mdx23"], n["mdx52"], equal_var=False).pvalue,
                     exact_perm_p_23_vs_52=exact_p(g["mdx23"], g["mdx52"]),
                     welch_t_WT_vs_52=stats.ttest_ind(n["WT"], n["mdx52"], equal_var=False).statistic,
                     welch_p_WT_vs_52=stats.ttest_ind(n["WT"], n["mdx52"], equal_var=False).pvalue,
                     WT_raw_mean=k))
res = pd.DataFrame(rows)
# reproduction of the saved values (K_pb_modules/pn_per_animal_modules.csv)
old = pd.read_csv(f"{K}/pn_per_animal_modules.csv").set_index("set")
for s in ["CW_Down113", "CW_Up23", "PB_Down31"]:
    r = res.set_index("set").loc[s]
    for a, b in [("mdx23_mean", "mdx23"), ("mdx52_mean", "mdx52"), ("step140_mdx23_minus_mdx52", "step140"), ("welch_p_23_vs_52", "welch_p_23_vs_52"), ("exact_perm_p_23_vs_52", "exact_p_23_vs_52"), ("kruskal_p", "kruskal_p")]:
        assert abs(r[a] - old.loc[s, b]) < 1e-9, (s, a, r[a], old.loc[s, b])
res.to_csv(f"{OUT}/G3a_pn_per_animal_summary.tsv", sep="\t", index=False)
pd.DataFrame(vals).to_csv(f"{OUT}/G3a_pn_per_animal_values.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); print(res.T.to_string())
