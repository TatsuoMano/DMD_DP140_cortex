#!/usr/bin/env python3
"""Per-animal cell-type proportions by genotype in the mouse sci-RNA-seq3 cortex data (r3 PD-7).

Question: does the share of any cell type, PN_L6_Htr2c in particular, fall in mdx52 within animals
(which would raise survivor bias for the Dp140-loss step)? Units are animals (n=4 per genotype).
Input: Analysis/2026-09-03_full_reaudit/K_pb_modules/data/per_cell_modules_all_celltypes.csv
(83,364 nuclei with Sample, Condition, celltype42). Two denominators: all nuclei of the animal,
and the animal's excitatory projection neurons (celltype42 starting with "PN_").
Tests per cell type: Kruskal–Wallis across the three genotypes and Mann–Whitney mdx52 vs WT,
Benjamini–Hochberg over the cell types within each denominator.
"""
import os
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
HERE = os.path.dirname(os.path.abspath(__file__))
d = pd.read_csv(f"{HERE}/../2026-09-03_full_reaudit/K_pb_modules/data/per_cell_modules_all_celltypes.csv", usecols=["Sample", "Condition", "celltype42"])
geno = d.drop_duplicates("Sample").set_index("Sample")["Condition"]
counts = pd.crosstab(d.Sample, d.celltype42)
rows = []
for denom_name, denom in (("all nuclei", counts.sum(axis=1)), ("excitatory PN", counts[[c for c in counts.columns if c.startswith("PN_")]].sum(axis=1))):
    prop = counts.div(denom, axis=0) * 100
    for ct in counts.columns:
        if denom_name == "excitatory PN" and not ct.startswith("PN_"): continue
        v = {g: prop.loc[geno[geno == g].index, ct].values for g in ("WT", "mdx23", "mdx52")}
        kw = stats.kruskal(*v.values()).pvalue; mw = stats.mannwhitneyu(v["mdx52"], v["WT"], alternative="two-sided").pvalue
        rows.append(dict(denominator=denom_name, celltype=ct, WT=v["WT"].mean(), mdx23=v["mdx23"].mean(), mdx52=v["mdx52"].mean(),
                         WT_sd=v["WT"].std(ddof=1), mdx52_sd=v["mdx52"].std(ddof=1), KW_p=kw, MW_mdx52_vs_WT_p=mw))
r = pd.DataFrame(rows)
for dn in r.denominator.unique():
    m = r.denominator == dn
    r.loc[m, "KW_q"] = multipletests(r.loc[m, "KW_p"], method="fdr_bh")[1]
    r.loc[m, "MW_q"] = multipletests(r.loc[m, "MW_mdx52_vs_WT_p"], method="fdr_bh")[1]
r.to_csv(f"{HERE}/celltype_proportions_by_genotype.csv", index=False)
counts.assign(Condition=geno).to_csv(f"{HERE}/nuclei_counts_per_animal.csv")
lines = ["# Per-animal cell-type proportions by genotype (mean % per animal, n=4 per genotype)\n",
         f"Nuclei per animal: {counts.sum(axis=1).min()}–{counts.sum(axis=1).max()} (median {int(counts.sum(axis=1).median())}).\n"]
for dn in r.denominator.unique():
    sub = r[r.denominator == dn].sort_values("KW_p")
    lines += [f"## Denominator: {dn}\n", "| cell type | WT | mdx23 | mdx52 | KW p | KW q | MW mdx52 vs WT p | MW q |", "|---|---|---|---|---|---|---|---|"]
    lines += [f"| {x.celltype} | {x.WT:.2f} | {x.mdx23:.2f} | {x.mdx52:.2f} | {x.KW_p:.3f} | {x.KW_q:.2f} | {x.MW_mdx52_vs_WT_p:.3f} | {x.MW_q:.2f} |" for x in sub.itertuples()]
    lines.append("")
h = r[r.celltype == "PN_L6_Htr2c"]
lines.append("PN_L6_Htr2c: " + "; ".join(f"{x.denominator}: WT {x.WT:.2f} ± {x.WT_sd:.2f}, mdx23 {x.mdx23:.2f}, mdx52 {x.mdx52:.2f} ± {x.mdx52_sd:.2f} %, KW p={x.KW_p:.3f}, MW p={x.MW_mdx52_vs_WT_p:.3f}" for x in h.itertuples()))
open(f"{HERE}/RESULTS.md", "w").write("\n".join(lines) + "\n"); print("\n".join(lines))
