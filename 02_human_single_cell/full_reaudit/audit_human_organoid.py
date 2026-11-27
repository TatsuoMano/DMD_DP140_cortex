#!/usr/bin/env python3
"""Independent recalculation for manuscript Results 2.1--2.2.

This script deliberately uses only the frozen FCtx1 data-contract inputs, the
primary/current organoid result tables, and the raw local BrainSpan matrix.
It does not consume any prior review or audit output.
"""

from __future__ import annotations
import os  # code release: paths read from the environment (EDITS.md)

import csv
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, hypergeom, pearsonr, spearmanr, t
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.contingency_tables import StratifiedTable, Table2x2
from statsmodels.nonparametric.smoothers_lowess import lowess


ROOT = Path((os.environ["DMD_ROOT"]))
OUT = ROOT / "Analysis/2026-09-03_full_reaudit/audit/data"
META1 = ROOT / "Analysis/2026-06-12_server_analysis/fctx_results/09_FCtx1_meta_full.csv"
FROZEN1 = ROOT / "Analysis/2026-06-12_server_analysis/fctx_results/01_FCtx1_HTR2C_DP140_celltype_frozen.csv"
BCDIR = ROOT / "Analysis/2026-04-27_results_inventory/human_FCtx_longread"
F1DIR = ROOT / "Analysis/2026-04-27_results_inventory/F1_HTR2C_DP140_results"
F2DIR = ROOT / "Analysis/2026-04-27_results_inventory/F2_organoid_annotation"
BSDIR = ROOT / "Analysis/2026-06-19_additional_9_analyses/brainspan"


def read_dicts(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def write_dicts(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise ValueError(f"no rows for {path}")
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def truth(value: str) -> bool:
    return str(value).strip().upper() == "TRUE"


def wilson(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    p = k / n
    d = 1 + z * z / n
    center = (p + z * z / (2 * n)) / d
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return center - half, center + half


def load_barcodes(stem: str, sample: str) -> set[str]:
    path = BCDIR / f"barcodes_{stem}_{sample}.txt"
    return {line.strip() for line in path.open() if line.strip()}


def load_assignment(sample: str) -> dict[str, str]:
    path = BCDIR / f"{sample}_barcode_celltype_assignments.txt"
    out: dict[str, str] = {}
    with path.open() as handle:
        for line in handle:
            barcode, celltype = line.rstrip("\n").split("\t")
            if barcode in out:
                raise ValueError(f"duplicate {sample} barcode: {barcode}")
            out[barcode] = celltype
    return out


def coarse(celltype: str) -> str:
    if celltype.startswith("Ex_"):
        return "Excitatory"
    if celltype.startswith("In_"):
        return "Inhibitory"
    return celltype


def metric(section: str, item: str, value, numerator="", denominator="", detail="") -> dict:
    return {
        "section": section,
        "item": item,
        "value": value,
        "numerator": numerator,
        "denominator": denominator,
        "detail": detail,
    }


def audit_fctx() -> list[dict]:
    stats: list[dict] = []
    rows = read_dicts(META1)
    for row in rows:
        row["barcode"] = row[""].removesuffix("-FCtx1")
    by_barcode = {row["barcode"]: row for row in rows}
    if len(by_barcode) != len(rows):
        raise ValueError("FCtx1 metadata barcodes are not unique")

    calls = {
        "DMD": load_barcodes("DMD", "FCtx1"),
        "DP427": load_barcodes("Dp427", "FCtx1"),
        "DP140": load_barcodes("Dp140", "FCtx1"),
        "Dp71": load_barcodes("Dp70", "FCtx1"),
    }
    stats.append(metric("FCtx1", "metadata_cells", len(rows)))
    stats.append(metric("FCtx1", "metadata_unique_celltypes", len({r["celltype"] for r in rows})))
    for field, threshold in [("nFeature_RNA", 10000), ("mito_content", 5), ("ribo_content", 20)]:
        values = [float(r[field]) for r in rows]
        stats.append(metric("FCtx1", f"{field}_range", f"{min(values):.12g}--{max(values):.12g}"))
        stats.append(metric("FCtx1", f"{field}_at_or_above_QC_threshold", sum(v >= threshold for v in values)))
    for label, barcodes in calls.items():
        stats.append(metric("FCtx1", f"{label}_barcode_count", len(barcodes)))
        stats.append(metric("FCtx1", f"{label}_barcodes_in_metadata", len(barcodes & by_barcode.keys())))
        stats.append(metric("FCtx1", f"{label}_outside_DMD_anyread", len(barcodes - calls["DMD"])))
    for left, right in [("DP427", "DP140"), ("DP427", "Dp71"), ("DP140", "Dp71")]:
        stats.append(metric("FCtx1", f"overlap_{left}_{right}", len(calls[left] & calls[right])))

    celltypes = sorted({row["celltype"] for row in rows})
    recalc: list[dict] = []
    for ct in celltypes:
        cell_rows = [row for row in rows if row["celltype"] == ct]
        n = len(cell_rows)
        h = {r["barcode"] for r in cell_rows if truth(r["HTR2C_pos"])}
        dp140 = {r["barcode"] for r in cell_rows if r["barcode"] in calls["DP140"]}
        dp_h = dp140 & h
        record = {
            "celltype": ct,
            "n_total": n,
            "n_HTR2C_pos": len(h),
            "n_DP140": len(dp140),
            "n_DP140_HTR2C_pos": len(dp_h),
            "n_DP140_HTR2C_neg": len(dp140 - h),
            "pct_DP140": 100 * len(dp140) / n,
            "pct_HTR2C": 100 * len(h) / n,
            "n_DP427": sum(r["barcode"] in calls["DP427"] for r in cell_rows),
            "n_Dp71": sum(r["barcode"] in calls["Dp71"] for r in cell_rows),
            "n_DMD": sum(r["barcode"] in calls["DMD"] for r in cell_rows),
        }
        record["pct_DP427"] = 100 * record["n_DP427"] / n
        record["pct_Dp71"] = 100 * record["n_Dp71"] / n
        record["pct_DMD"] = 100 * record["n_DMD"] / n
        record["pct_DP140_in_HTR2Cpos"] = 100 * len(dp_h) / len(h) if h else math.nan
        record["pct_DP140_in_HTR2Cneg"] = 100 * len(dp140 - h) / (n - len(h)) if n > len(h) else math.nan
        record["pct_HTR2C_in_DP140pos"] = 100 * len(dp_h) / len(dp140) if dp140 else math.nan
        recalc.append(record)
    recalc.sort(key=lambda r: (-r["pct_DP140"], r["celltype"]))
    write_dicts(OUT / "human_fctx1_celltype_recalc.csv", recalc)

    frozen = {row["celltype"]: row for row in read_dicts(FROZEN1)}
    count_columns = ["n_total", "n_HTR2C_pos", "n_DP140", "n_DP140_HTR2C_pos",
                     "n_DP140_HTR2C_neg", "n_DP427", "n_Dp71", "n_DMD"]
    mismatches = []
    for record in recalc:
        for col in count_columns:
            if int(record[col]) != int(frozen[record["celltype"]][col]):
                mismatches.append(f"{record['celltype']}:{col}")
    stats.append(metric("FCtx1", "frozen_table_count_mismatches", len(mismatches), detail=";".join(mismatches)))

    n = len(rows)
    htr = {r["barcode"] for r in rows if truth(r["HTR2C_pos"])}
    dp = calls["DP140"]
    k = len(htr & dp)
    fold = (k / len(dp)) / (len(htr) / n)
    p_hg = hypergeom.sf(k - 1, n, len(htr), len(dp))
    lo_dp, hi_dp = wilson(k, len(dp))
    lo_bg, hi_bg = wilson(len(htr), n)
    stats += [
        metric("FCtx1", "HTR2C_positive", len(htr), len(htr), n, f"pct={100*len(htr)/n:.9f}"),
        metric("FCtx1", "DP140_and_HTR2C", k, k, len(dp), f"pct={100*k/len(dp):.9f}"),
        metric("FCtx1", "HTR2C_enrichment_fold", f"{fold:.12g}"),
        metric("FCtx1", "HTR2C_enrichment_hypergeom_one_sided_p", f"{p_hg:.12g}"),
        metric("FCtx1", "DP140_group_Wilson95_pct", f"{100*lo_dp:.9f}--{100*hi_dp:.9f}", k, len(dp)),
        metric("FCtx1", "background_Wilson95_pct", f"{100*lo_bg:.9f}--{100*hi_bg:.9f}", len(htr), n),
    ]

    ex_rows = [r for r in rows if r["celltype"] in {"Ex_Neuron_L23", "Ex_Neuron_L4", "Ex_Neuron_L56"}]
    ex_h = {r["barcode"] for r in ex_rows if truth(r["HTR2C_pos"])}
    ex_dp = {r["barcode"] for r in ex_rows if r["barcode"] in dp}
    ex_k = len(ex_h & ex_dp)
    table_ex = [[ex_k, len(ex_h) - ex_k], [len(ex_dp - ex_h), len(ex_rows) - len(ex_h) - len(ex_dp - ex_h)]]
    ex_or, ex_p = fisher_exact(table_ex, alternative="two-sided")
    stats += [
        metric("FCtx1", "excitatory_DP140_rate_HTR2Cpos_pct", f"{100*ex_k/len(ex_h):.12g}", ex_k, len(ex_h)),
        metric("FCtx1", "excitatory_DP140_rate_HTR2Cneg_pct", f"{100*len(ex_dp-ex_h)/(len(ex_rows)-len(ex_h)):.12g}", len(ex_dp-ex_h), len(ex_rows)-len(ex_h)),
        metric("FCtx1", "excitatory_Fisher_OR", f"{ex_or:.12g}", detail=str(table_ex)),
        metric("FCtx1", "excitatory_Fisher_two_sided_p", f"{ex_p:.12g}", detail=str(table_ex)),
    ]

    # The pooled excitatory comparison is potentially confounded by cortical layer.  Recalculate
    # within each layer and with a Cochran--Mantel--Haenszel adjustment across the three strata.
    layer_tables = []
    layer_out = []
    for layer in ["Ex_Neuron_L23", "Ex_Neuron_L4", "Ex_Neuron_L56"]:
        layer_rows = [r for r in rows if r["celltype"] == layer]
        lh = {r["barcode"] for r in layer_rows if truth(r["HTR2C_pos"])}
        ld = {r["barcode"] for r in layer_rows if r["barcode"] in dp}
        lk = len(lh & ld)
        tab = np.asarray([[lk, len(lh)-lk], [len(ld-lh), len(layer_rows)-len(lh)-len(ld-lh)]])
        odds, pval = fisher_exact(tab, alternative="two-sided")
        layer_tables.append(tab)
        layer_out.append({"layer": layer, "HTR2Cpos_DP140pos": int(tab[0,0]),
                          "HTR2Cpos_DP140neg": int(tab[0,1]), "HTR2Cneg_DP140pos": int(tab[1,0]),
                          "HTR2Cneg_DP140neg": int(tab[1,1]), "Fisher_OR": odds,
                          "Fisher_two_sided_p": pval})
    write_dicts(OUT / "human_fctx1_htr2c_by_layer_recalc.csv", layer_out)
    stratified = StratifiedTable(np.stack(layer_tables, axis=2))
    cmh_ci = stratified.oddsratio_pooled_confint()
    cmh_test = stratified.test_null_odds()
    stats += [
        metric("FCtx1", "HTR2C_DP140_layer_adjusted_CMH_OR", f"{stratified.oddsratio_pooled:.12g}",
               detail=f"95CI={cmh_ci[0]:.12g}--{cmh_ci[1]:.12g}"),
        metric("FCtx1", "HTR2C_DP140_layer_adjusted_CMH_p", f"{cmh_test.pvalue:.12g}"),
    ]

    # Recalculate every population-level contrast added to the current manuscript on
    # 2026-09-03.  The first two comparisons deliberately use different complements:
    # all Ex_Neuron_L56 versus all non-L56 nuclei, and HTR2C+ L56 versus every other
    # nucleus.  Keeping the 2x2 tables makes the denominators auditable.
    all_type_tables = []
    informative_types = []
    for record in recalc:
        if record["n_HTR2C_pos"] > 0 and record["n_DP140"] > 0:
            a = int(record["n_DP140_HTR2C_pos"])
            b = int(record["n_HTR2C_pos"] - a)
            c = int(record["n_DP140"] - a)
            d = int(record["n_total"] - a - b - c)
            all_type_tables.append(np.asarray([[a, b], [c, d]]))
            informative_types.append(record["celltype"])
    all_type_cmh = StratifiedTable(np.stack(all_type_tables, axis=2))
    all_type_cmh_ci = all_type_cmh.oddsratio_pooled_confint()
    stats += [
        metric("FCtx1", "HTR2C_DP140_all_celltype_CMH_n_informative", len(informative_types),
               detail=";".join(informative_types)),
        metric("FCtx1", "HTR2C_DP140_all_celltype_CMH_OR", f"{all_type_cmh.oddsratio_pooled:.12g}",
               detail=f"95CI={all_type_cmh_ci[0]:.12g}--{all_type_cmh_ci[1]:.12g}"),
        metric("FCtx1", "HTR2C_DP140_all_celltype_CMH_p", f"{all_type_cmh.test_null_odds().pvalue:.12g}"),
    ]

    l56 = next(record for record in recalc if record["celltype"] == "Ex_Neuron_L56")
    total_dp140 = len(dp)
    l56_table = np.asarray([
        [int(l56["n_DP140"]), int(l56["n_total"] - l56["n_DP140"])],
        [int(total_dp140 - l56["n_DP140"]), int(n - l56["n_total"] - (total_dp140 - l56["n_DP140"]))],
    ])
    l56_or, l56_p = fisher_exact(l56_table, alternative="two-sided")
    l56_fold = ((l56_table[0, 0] / l56_table[0].sum()) /
                (l56_table[1, 0] / l56_table[1].sum()))

    l56_h_pos = int(l56["n_HTR2C_pos"])
    l56_h_dp = int(l56["n_DP140_HTR2C_pos"])
    l56_h_table = np.asarray([
        [l56_h_dp, l56_h_pos - l56_h_dp],
        [total_dp140 - l56_h_dp, n - l56_h_pos - (total_dp140 - l56_h_dp)],
    ])
    l56_h_or, l56_h_p = fisher_exact(l56_h_table, alternative="two-sided")
    l56_h_fold = ((l56_h_table[0, 0] / l56_h_table[0].sum()) /
                  (l56_h_table[1, 0] / l56_h_table[1].sum()))

    contrast_rows = [
        {
            "contrast": "all_Ex_Neuron_L56_vs_all_non_L56_nuclei",
            "table_rows_case_then_complement": l56_table.tolist(),
            "case_rate": l56_table[0, 0] / l56_table[0].sum(),
            "complement_rate": l56_table[1, 0] / l56_table[1].sum(),
            "rate_fold": l56_fold,
            "Fisher_OR": l56_or,
            "Fisher_two_sided_p": l56_p,
        },
        {
            "contrast": "HTR2Cpos_Ex_Neuron_L56_vs_every_other_nucleus",
            "table_rows_case_then_complement": l56_h_table.tolist(),
            "case_rate": l56_h_table[0, 0] / l56_h_table[0].sum(),
            "complement_rate": l56_h_table[1, 0] / l56_h_table[1].sum(),
            "rate_fold": l56_h_fold,
            "Fisher_OR": l56_h_or,
            "Fisher_two_sided_p": l56_h_p,
        },
    ]
    write_dicts(OUT / "human_fctx1_population_contrasts_recalc.csv", contrast_rows)
    stats += [
        metric("FCtx1", "L56_vs_nonL56_DP140_rate_fold", f"{l56_fold:.12g}", detail=str(l56_table.tolist())),
        metric("FCtx1", "L56_vs_nonL56_DP140_Fisher_OR", f"{l56_or:.12g}"),
        metric("FCtx1", "L56_vs_nonL56_DP140_Fisher_two_sided_p", f"{l56_p:.12g}"),
        metric("FCtx1", "HTR2Cpos_L56_vs_every_other_DP140_rate_fold", f"{l56_h_fold:.12g}", detail=str(l56_h_table.tolist())),
        metric("FCtx1", "HTR2Cpos_L56_vs_every_other_DP140_Fisher_OR", f"{l56_h_or:.12g}"),
        metric("FCtx1", "HTR2Cpos_L56_vs_every_other_DP140_Fisher_two_sided_p", f"{l56_h_p:.12g}"),
    ]

    # Sensitivity to short-read library size (a proxy, not a substitute, for unavailable long-read
    # depth).  This is deliberately labelled post-hoc and does not create a population-level test.
    model_df = pd.DataFrame({
        "dp140": [int(r["barcode"] in dp) for r in rows],
        "htr2c": [int(truth(r["HTR2C_pos"])) for r in rows],
        "log_nCount_RNA": [math.log1p(float(r["nCount_RNA"])) for r in rows],
        "celltype": [r["celltype"] for r in rows],
    })
    adjusted_out = []
    for subset_name, model_data in [("all_celltypes", model_df),
                                    ("excitatory_only", model_df[model_df["celltype"].str.startswith("Ex_")])]:
        for model_name, formula in [
            ("celltype_adjusted", "dp140 ~ htr2c + C(celltype)"),
            ("celltype_and_shortread_depth_adjusted", "dp140 ~ htr2c + log_nCount_RNA + C(celltype)"),
        ]:
            fit = smf.glm(formula, model_data, family=sm.families.Binomial()).fit()
            ci = np.exp(fit.conf_int().loc["htr2c"])
            adjusted_out.append({"subset": subset_name, "model": model_name, "n_cells": len(model_data),
                                 "HTR2C_adjusted_OR": math.exp(fit.params["htr2c"]),
                                 "HTR2C_95CI_low": ci.iloc[0], "HTR2C_95CI_high": ci.iloc[1],
                                 "HTR2C_Wald_p": fit.pvalues["htr2c"],
                                 "shortread_depth_OR_per_log_unit": (math.exp(fit.params["log_nCount_RNA"])
                                                                      if "log_nCount_RNA" in fit.params else ""),
                                 "shortread_depth_Wald_p": (fit.pvalues["log_nCount_RNA"]
                                                             if "log_nCount_RNA" in fit.params else "")})
    write_dicts(OUT / "human_fctx1_htr2c_adjusted_sensitivity.csv", adjusted_out)

    # Match the manuscript's three-layer logistic regression: L2/3 is the reference,
    # and the raw short-read UMI count enters on a base-10 log scale.
    layer_depth = model_df.loc[
        model_df["celltype"].isin({"Ex_Neuron_L23", "Ex_Neuron_L4", "Ex_Neuron_L56"})
    ].copy()
    layer_depth["log10_nCount_RNA"] = np.log10(
        [float(r["nCount_RNA"]) for r in rows if r["celltype"] in
         {"Ex_Neuron_L23", "Ex_Neuron_L4", "Ex_Neuron_L56"}]
    )
    fit_layer_depth = smf.glm(
        'dp140 ~ C(celltype, Treatment(reference="Ex_Neuron_L23")) + log10_nCount_RNA',
        layer_depth,
        family=sm.families.Binomial(),
    ).fit()
    l56_term = 'C(celltype, Treatment(reference="Ex_Neuron_L23"))[T.Ex_Neuron_L56]'
    l56_ci = np.exp(fit_layer_depth.conf_int().loc[l56_term])
    layer_depth_out = [{
        "model": "three_excitatory_layers_DP140_logistic",
        "n_cells": len(layer_depth),
        "reference_layer": "Ex_Neuron_L23",
        "covariate": "log10_nCount_RNA_short_read_proxy",
        "L56_vs_L23_adjusted_OR": math.exp(fit_layer_depth.params[l56_term]),
        "L56_vs_L23_95CI_low": l56_ci.iloc[0],
        "L56_vs_L23_95CI_high": l56_ci.iloc[1],
        "L56_vs_L23_Wald_p": fit_layer_depth.pvalues[l56_term],
        "log10_UMI_OR": math.exp(fit_layer_depth.params["log10_nCount_RNA"]),
        "log10_UMI_Wald_p": fit_layer_depth.pvalues["log10_nCount_RNA"],
    }]
    write_dicts(OUT / "human_fctx1_layer_depth_logistic_recalc.csv", layer_depth_out)
    stats += [
        metric("FCtx1", "L56_vs_L23_log10_shortread_UMI_adjusted_OR",
               f"{math.exp(fit_layer_depth.params[l56_term]):.12g}",
               detail=f"95CI={l56_ci.iloc[0]:.12g}--{l56_ci.iloc[1]:.12g}"),
        metric("FCtx1", "L56_vs_L23_log10_shortread_UMI_adjusted_Wald_p",
               f"{fit_layer_depth.pvalues[l56_term]:.12g}"),
    ]

    astro = next(r for r in recalc if r["celltype"] == "Astrocyte")
    oligo = next(r for r in recalc if r["celltype"] == "Oligodendrocytes")
    table_d71 = [[astro["n_Dp71"], astro["n_total"] - astro["n_Dp71"]],
                 [oligo["n_Dp71"], oligo["n_total"] - oligo["n_Dp71"]]]
    d71_or, d71_p = fisher_exact(table_d71, alternative="two-sided")
    stats += [
        metric("FCtx1", "Dp71_astro_vs_oligo_Fisher_OR", f"{d71_or:.12g}", detail=str(table_d71)),
        metric("FCtx1", "Dp71_astro_vs_oligo_Fisher_two_sided_p", f"{d71_p:.12g}", detail=str(table_d71)),
    ]

    # Reproduce Figure S1D's mutually exclusive assignment exactly.
    assigned = calls["DP427"] | calls["DP140"] | calls["Dp71"]
    stats += [metric("FCtx1", "isoform_assigned_union", len(assigned)),
              metric("FCtx1", "DMD_anyread_without_isoform_assignment", len(calls["DMD"] - assigned))]
    composition: dict[str, Counter] = defaultdict(Counter)
    for row in rows:
        barcode = row["barcode"]
        if barcode not in assigned:
            continue
        group = coarse(row["celltype"])
        if barcode in calls["Dp71"]:
            category = "Dp71_first_exon"
        elif barcode in calls["DP140"]:
            category = "DP140_first_exon"
        else:
            category = "DP427_5prime_region_residual"
        composition[group][category] += 1
    comp_rows = []
    for group in sorted(composition):
        total = sum(composition[group].values())
        rec = {"group": group, "n_assigned": total}
        for category in ["Dp71_first_exon", "DP140_first_exon", "DP427_5prime_region_residual"]:
            rec[f"n_{category}"] = composition[group][category]
            rec[f"pct_{category}"] = 100 * composition[group][category] / total
        comp_rows.append(rec)
    write_dicts(OUT / "human_fctx1_isoform_composition_recalc.csv", comp_rows)

    # FCtx2 list-based quantities and the six-class DP427 comparison in Discussion.
    assign2 = load_assignment("FCtx2")
    calls2 = {label: load_barcodes(stem, "FCtx2") for label, stem in
              [("DMD", "DMD"), ("DP427", "Dp427"), ("DP140", "Dp140"), ("Dp71", "Dp70")]}
    stats += [metric("FCtx2", "assignment_cells", len(assign2)),
              metric("FCtx2", "assignment_celltypes", len(set(assign2.values())))]
    for label, barcodes in calls2.items():
        stats.append(metric("FCtx2", f"{label}_barcode_count", len(barcodes)))
        stats.append(metric("FCtx2", f"{label}_barcodes_in_assignment", len(barcodes & assign2.keys())))
    fctx2_recalc = []
    for celltype in sorted(set(assign2.values())):
        barcodes = {b for b, ct in assign2.items() if ct == celltype}
        fctx2_recalc.append({"celltype": celltype, "n_total": len(barcodes),
                            "n_DMD": len(barcodes & calls2["DMD"]),
                            "n_DP427": len(barcodes & calls2["DP427"]),
                            "n_DP140": len(barcodes & calls2["DP140"]),
                            "n_Dp71": len(barcodes & calls2["Dp71"]),
                            "pct_DP140": 100*len(barcodes & calls2["DP140"])/len(barcodes)})
    write_dicts(OUT / "human_fctx2_celltype_recalc.csv", fctx2_recalc)
    stats += [
        metric("FCtx2", "nuclei_relative_to_FCtx1_pct", f"{100*len(assign2)/len(rows):.12g}", len(assign2), len(rows)),
        metric("FCtx2", "DMD_anyread_relative_to_FCtx1_pct", f"{100*len(calls2['DMD'])/len(calls['DMD']):.12g}", len(calls2["DMD"]), len(calls["DMD"])),
    ]

    six = ["Excitatory", "Inhibitory", "Astrocyte", "Oligodendrocytes", "OPC", "Microglia"]
    assign1_current = {r["barcode"]: r["celltype"] for r in rows}
    cross_rows = []
    rates1, rates2 = [], []
    for group in six:
        b1 = {b for b, ct in assign1_current.items() if coarse(ct) == group}
        b2 = {b for b, ct in assign2.items() if coarse(ct) == group}
        rate1 = len(b1 & calls["DP427"]) / len(b1)
        rate2 = len(b2 & calls2["DP427"]) / len(b2)
        rates1.append(rate1)
        rates2.append(rate2)
        cross_rows.append({
            "class": group,
            "FCtx1_DP427_n": len(b1 & calls["DP427"]),
            "FCtx1_total": len(b1),
            "FCtx1_rate_pct": 100 * rate1,
            "FCtx2_DP427_n": len(b2 & calls2["DP427"]),
            "FCtx2_total": len(b2),
            "FCtx2_rate_pct": 100 * rate2,
            "FCtx2_over_FCtx1_rate_ratio": rate2 / rate1,
            "FCtx1_rank": 1 + sorted(rates1[:-1] + [rate1], reverse=True).index(rate1),
            "FCtx2_rank_placeholder": "replaced_below",
        })
    order1 = {group: rank + 1 for rank, group in enumerate([six[i] for i in np.argsort(-np.array(rates1))])}
    order2 = {group: rank + 1 for rank, group in enumerate([six[i] for i in np.argsort(-np.array(rates2))])}
    for row in cross_rows:
        row["FCtx1_rank"] = order1[row["class"]]
        row["FCtx2_rank"] = order2[row["class"]]
        del row["FCtx2_rank_placeholder"]
    write_dicts(OUT / "human_fctx_dp427_crosssample_recalc.csv", cross_rows)
    pr = pearsonr(rates1, rates2)
    sr = spearmanr(rates1, rates2)
    stats += [
        metric("FCtx1_FCtx2", "DP427_sixclass_Pearson_r", f"{pr.statistic:.12g}", detail=f"p={pr.pvalue:.12g}"),
        metric("FCtx1_FCtx2", "DP427_sixclass_Spearman_rho", f"{sr.statistic:.12g}", detail=f"p={sr.pvalue:.12g}"),
        metric("FCtx1_FCtx2", "DP427_sixclass_identical_rank_order", order1 == order2,
               detail=f"FCtx1={order1}; FCtx2={order2}"),
    ]

    sample_dp140_table = [[len(calls["DP140"]), len(rows)-len(calls["DP140"])],
                          [len(calls2["DP140"]), len(assign2)-len(calls2["DP140"])]]
    sample_dp140_or, sample_dp140_p = fisher_exact(sample_dp140_table, alternative="two-sided")
    dmd_fraction_table = [[len(calls["DP140"]), len(calls["DMD"])-len(calls["DP140"])],
                          [len(calls2["DP140"]), len(calls2["DMD"])-len(calls2["DP140"])]]
    dmd_fraction_or, dmd_fraction_p = fisher_exact(dmd_fraction_table, alternative="two-sided")
    stats += [
        metric("FCtx1_FCtx2", "DP140_detection_fraction_FCtx1_over_FCtx2_OR", f"{sample_dp140_or:.12g}",
               detail=f"p={sample_dp140_p:.12g}; table={sample_dp140_table}"),
        metric("FCtx1_FCtx2", "DP140_fraction_among_DMDpositive_FCtx1_over_FCtx2_OR", f"{dmd_fraction_or:.12g}",
               detail=f"p={dmd_fraction_p:.12g}; table={dmd_fraction_table}"),
        metric("FCtx2", "DP140_count_expected_under_DMD_depth_scaling", f"{len(calls['DP140'])*len(calls2['DMD'])/len(calls['DMD']):.12g}",
               detail=f"observed={len(calls2['DP140'])}"),
    ]

    # Coordinate arithmetic in Methods/Figure S1 (BED-style half-open lengths).
    dp140_window_bp = 32_155_474 - 32_155_365
    dp71_window_bp = 31_266_970 - 31_266_800
    dp427_proxy_bp = 33_341_388 - 32_155_500
    stats += [
        metric("Figure_S1", "DP140_diagnostic_window_bp_halfopen", dp140_window_bp),
        metric("Figure_S1", "Dp71_diagnostic_window_bp_halfopen", dp71_window_bp),
        metric("Figure_S1", "DP427_proxy_region_bp_halfopen", dp427_proxy_bp),
        metric("Figure_S1", "DP427_proxy_region_Mb_halfopen", f"{dp427_proxy_bp/1e6:.12g}"),
        metric("Figure_S1", "DP427_proxy_over_DP140_window_ratio", f"{dp427_proxy_bp/dp140_window_bp:.12g}"),
    ]

    # FCtx2 HTR2C was not locally archived per cell; recalculate only from its current aggregate table.
    fctx2_agg = read_dicts(F1DIR / "F1_FCtx2_celltype_HTR2C_DP140.csv")
    n2 = sum(int(r["n_total"]) for r in fctx2_agg)
    h2 = sum(int(r["n_HTR2C_pos"]) for r in fctx2_agg)
    d2 = sum(int(r["n_DP140_pos"]) for r in fctx2_agg)
    k2 = sum(int(r["n_HTR2C_DP140"]) for r in fctx2_agg)
    stats += [
        metric("FCtx2", "current_HTR2C_aggregate_unique_celltypes", len(fctx2_agg),
               detail="assignment file has 17 because it retains Lymphocyte (n=20); aggregate has 16 and adds them to Astrocyte"),
        metric("FCtx2", "HTR2C_positive_from_aggregate", h2, h2, n2, f"pct={100*h2/n2:.9f}"),
        metric("FCtx2", "DP140_and_HTR2C_from_aggregate", k2, k2, d2, f"pct={100*k2/d2:.9f}"),
        metric("FCtx2", "DP140_HTR2C_hypergeom_one_sided_p", f"{hypergeom.sf(k2-1,n2,h2,d2):.12g}"),
    ]
    return stats


def audit_organoid(stats: list[dict]) -> None:
    time_rows = read_dicts(F2DIR / "F2_DP140_by_timepoint.csv")
    ct_time = read_dicts(F2DIR / "F2_celltype_DP140_by_time.csv")
    final = read_dicts(F2DIR / "F2_final_annotation.csv")
    ann_log = read_dicts(F2DIR / "F2_annotation_log.csv")

    stats += [
        metric("Organoid", "all_cells", sum(int(r["n"]) for r in time_rows)),
        metric("Organoid", "isoform_measured_cells_excluding_D89", sum(int(r["n"]) for r in time_rows if int(r["days"]) != 89)),
        metric("Organoid", "DP140_positive_excluding_D89", sum(int(r["n_DP140"]) for r in time_rows if int(r["days"]) != 89)),
        metric("Organoid", "unique_final_labels", len({r["final_label"] for r in final})),
        metric("Organoid", "clusters", len(final)),
    ]
    measured_n = sum(int(r["n"]) for r in time_rows if int(r["days"]) != 89)
    measured_k = sum(int(r["n_DP140"]) for r in time_rows if int(r["days"]) != 89)
    stats.append(metric("Organoid", "overall_DP140_pct_measured", f"{100*measured_k/measured_n:.12g}", measured_k, measured_n))

    stage_out = []
    by_day = {int(r["days"]): r for r in time_rows}
    for day in [84, 137, 145]:
        r = by_day[day]
        k, n = int(r["n_DP140"]), int(r["n"])
        lo, hi = wilson(k, n)
        stage_out.append({"day": day, "n": n, "n_DP140": k, "pct_DP140": 100*k/n,
                          "Wilson95_low_pct": 100*lo, "Wilson95_high_pct": 100*hi})
    write_dicts(OUT / "human_organoid_stage_recalc.csv", stage_out)

    for a, b in [(137, 84), (145, 84), (137, 145)]:
        ka, na = int(by_day[a]["n_DP140"]), int(by_day[a]["n"])
        kb, nb = int(by_day[b]["n_DP140"]), int(by_day[b]["n"])
        table = [[ka, na-ka], [kb, nb-kb]]
        odds, pval = fisher_exact(table, alternative="two-sided")
        stats += [metric("Organoid", f"DP140_D{a}_vs_D{b}_Fisher_OR", f"{odds:.12g}", detail=str(table)),
                  metric("Organoid", f"DP140_D{a}_vs_D{b}_Fisher_two_sided_p", f"{pval:.12g}", detail=str(table))]

    # Validate each stage total by summing the complete cell-type table.
    for day, total in by_day.items():
        relevant = [r for r in ct_time if int(r["days"]) == day]
        stats.append(metric("Organoid", f"D{day}_celltype_sum_n", sum(int(r["n"]) for r in relevant)))
        stats.append(metric("Organoid", f"D{day}_celltype_sum_DP140", sum(int(r["n_DP140"]) for r in relevant)))
        stats.append(metric("Organoid", f"D{day}_celltype_sum_HTR2C", sum(int(r["n_HTR2C"]) for r in relevant)))

    focal = "NewbornN_DeepPN"
    focal_by_day = {int(r["days"]): r for r in ct_time if r["final_celltype"] == focal}
    focal_out = []
    for day in [84, 137, 145]:
        fr, tr = focal_by_day[day], by_day[day]
        fk, fn = int(fr["n_DP140"]), int(fr["n"])
        tk, tn = int(tr["n_DP140"]), int(tr["n"])
        ok, on = tk-fk, tn-fn
        odds, pval = fisher_exact([[fk, fn-fk], [ok, on-ok]], alternative="two-sided")
        focal_out.append({"day": day, "focal_n": fn, "focal_DP140": fk,
                          "focal_pct": 100*fk/fn, "other_n": on, "other_DP140": ok,
                          "other_pct": 100*ok/on, "Fisher_OR": odds, "Fisher_two_sided_p": pval})
        stats += [metric("Organoid", f"focal_DP140_D{day}_Fisher_OR", f"{odds:.12g}", detail=str([[fk,fn-fk],[ok,on-ok]])),
                  metric("Organoid", f"focal_DP140_D{day}_Fisher_two_sided_p", f"{pval:.12g}")]
    write_dicts(OUT / "human_organoid_focal_dp140_recalc.csv", focal_out)

    # HTR2C focal-vs-rest tests expose whether "comparable to background" is numerically true.
    htr_out = []
    for day in [84, 89, 137, 145]:
        fr, tr = focal_by_day[day], by_day[day]
        fk, fn = int(fr["n_HTR2C"]), int(fr["n"])
        tk, tn = int(tr["n_HTR2C"]), int(tr["n"])
        ok, on = tk-fk, tn-fn
        odds, pval = fisher_exact([[fk,fn-fk],[ok,on-ok]], alternative="two-sided")
        htr_out.append({"day": day, "focal_n": fn, "focal_HTR2C": fk,
                        "focal_pct": 100*fk/fn, "other_n": on, "other_HTR2C": ok,
                        "other_pct": 100*ok/on, "fold_rate": (fk/fn)/(ok/on),
                        "Fisher_OR": odds, "Fisher_two_sided_p": pval})
    write_dicts(OUT / "human_organoid_focal_htr2c_recalc.csv", htr_out)

    # Aggregate final labels with D89 removed from the isoform-call denominator.
    agg_out = []
    labels = sorted({r["final_celltype"] for r in ct_time})
    for label in labels:
        rel = [r for r in ct_time if r["final_celltype"] == label]
        measured = [r for r in rel if int(r["days"]) != 89]
        all_n = sum(int(r["n"]) for r in rel)
        measured_label_n = sum(int(r["n"]) for r in measured)
        k = sum(int(r["n_DP140"]) for r in measured)
        agg_out.append({"final_celltype": label, "all_cells_including_D89": all_n,
                        "D89_unmeasured_cells": sum(int(r["n"]) for r in rel if int(r["days"]) == 89),
                        "isoform_measured_cells": measured_label_n, "n_DP140": k,
                        "corrected_DP140_pct": 100*k/measured_label_n})
    agg_out.sort(key=lambda r: -r["corrected_DP140_pct"])
    write_dicts(OUT / "human_organoid_celltype_recalc.csv", agg_out)

    # Cluster/category bookkeeping, which reveals how cluster 0 is described in different places.
    ann_n = {int(r["cluster"]): int(r["n_cells"]) for r in ann_log}
    cluster_rows = []
    for r in final:
        cluster_rows.append({"cluster": int(r["cluster"]), "n_cells": ann_n[int(r["cluster"])],
                             "final_label": r["final_label"], "final_category": r["category"],
                             "rationale": r["rationale"]})
    write_dicts(OUT / "human_organoid_cluster_bookkeeping.csv", cluster_rows)

    final_category_counts = Counter()
    for r in cluster_rows:
        final_category_counts[r["final_category"]] += r["n_cells"]
    for category, n_cells in sorted(final_category_counts.items()):
        stats.append(metric("Organoid", f"final_annotation_category_{category}", n_cells))

    # Cluster 1 rank is among the curated marker rows, not an unbiased transcriptome-wide rank.
    avg_rows = read_dicts(F2DIR / "F2_avgexpr_per_cluster.csv")
    ranked = sorted(((r[""], float(r["1"])) for r in avg_rows), key=lambda x: -x[1])
    rank_rows = [{"rank_within_curated_marker_table": rank, "gene": gene, "cluster1_average": value,
                  "cluster_of_maximum_average": max(range(18), key=lambda c: float(next(r for r in avg_rows if r[""] == gene)[str(c)]))}
                 for rank, (gene, value) in enumerate(ranked, 1)]
    write_dicts(OUT / "human_organoid_cluster1_marker_ranks.csv", rank_rows)
    for gene in ["NEUROD6", "BCL11B", "PTPRZ1", "VIM"]:
        rr = next(r for r in rank_rows if r["gene"] == gene)
        stats.append(metric("Organoid", f"cluster1_{gene}_rank_among_curated_markers", rr["rank_within_curated_marker_table"],
                            detail=f"avg={rr['cluster1_average']}; max_cluster={rr['cluster_of_maximum_average']}"))

    # Post-hoc label sensitivity: focal cluster alone, plus the other marker-near NewbornN clusters.
    group_defs = {
        "C1_focal_only": {"NewbornN_DeepPN"},
        "C1_plus_C8_NewbornN": {"NewbornN_DeepPN", "NewbornN"},
        "C1_C2_C8_newborn_transition": {"NewbornN_DeepPN", "NewbornN", "NewbornN_RG_trans"},
    }
    sens_out = []
    for group_name, group_labels in group_defs.items():
        for day in [84, 137, 145]:
            rel = [r for r in ct_time if int(r["days"]) == day and r["final_celltype"] in group_labels]
            fn = sum(int(r["n"]) for r in rel)
            fk = sum(int(r["n_DP140"]) for r in rel)
            tn, tk = int(by_day[day]["n"]), int(by_day[day]["n_DP140"])
            on, ok = tn-fn, tk-fk
            odds, pval = fisher_exact([[fk,fn-fk],[ok,on-ok]], alternative="two-sided")
            sens_out.append({"group": group_name, "day": day, "group_n": fn, "group_DP140": fk,
                             "group_pct": 100*fk/fn, "other_n": on, "other_DP140": ok,
                             "other_pct": 100*ok/on, "Fisher_OR": odds,
                             "Fisher_two_sided_p": pval})
    write_dicts(OUT / "human_organoid_annotation_sensitivity.csv", sens_out)


def age_to_pcw(age: str) -> float:
    number, unit = age.split()
    number = float(number)
    if unit == "pcw":
        return number
    if unit == "mos":
        return 40 + number * 4.345
    if unit == "yrs":
        return 40 + number * 52.14
    raise ValueError(age)


PERIODS = [
    ("early_fetal_8_12pcw", 0, 12.5),
    ("mid_fetal_13_18pcw", 12.5, 18.5),
    ("late_fetal_19_37pcw", 18.5, 40),
    ("infancy_0_1yr", 40, 93),
    ("childhood_2_11yr", 93, 650),
    ("adolescence_13_19yr", 650, 1050),
    ("adult_21_40yr", 1050, 3000),
]


def audit_brainspan(stats: list[dict]) -> None:
    columns = read_dicts(BSDIR / "columns_metadata.csv")
    for index, row in enumerate(columns):
        row["index"] = index
        row["pcw"] = age_to_pcw(row["age"])
    rows_meta = read_dicts(BSDIR / "rows_metadata.csv")
    dmd_row = int(next(r["row_num"] for r in rows_meta if r["gene_symbol"] == "DMD"))
    dmd = None
    with (BSDIR / "expression_matrix.csv").open() as handle:
        for line in handle:
            parts = line.rstrip("\n").split(",")
            if int(parts[0]) == dmd_row:
                dmd = np.asarray(parts[1:], dtype=float)
                break
    if dmd is None or len(dmd) != len(columns):
        raise ValueError("DMD expression row not found/aligned")

    canonical = {"DFC", "VFC", "MFC", "OFC", "M1C", "S1C", "A1C", "V1C", "IPC", "ITC", "STC"}
    early_composite = {"Ocx", "M1C-S1C"}

    def calculate(structures: set[str], label: str) -> list[dict]:
        selected = [row for row in columns if row["structure_acronym"] in structures]
        vals = np.asarray([math.log2(dmd[row["index"]] + 1) for row in selected])
        pcw = np.asarray([row["pcw"] for row in selected])
        out = []
        for period, lo, hi in PERIODS:
            idx = np.flatnonzero((pcw >= lo) & (pcw < hi))
            period_rows = [selected[i] for i in idx]
            y = vals[idx]
            donor_values = []
            for donor in sorted({r["donor_id"] for r in period_rows}):
                donor_values.append(np.mean([vals[i] for i in idx if selected[i]["donor_id"] == donor]))
            donor_values = np.asarray(donor_values)
            sample_ci = 1.96 * np.std(y, ddof=1) / math.sqrt(len(y))
            if len(donor_values) > 1:
                donor_ci = t.ppf(0.975, len(donor_values)-1) * np.std(donor_values, ddof=1) / math.sqrt(len(donor_values))
            else:
                donor_ci = math.nan
            out.append({"selection": label, "period": period, "n_samples": len(y),
                        "n_donors": len(donor_values), "sample_mean_log2RPKM1": np.mean(y),
                        "sample_normal95_halfwidth": sample_ci,
                        "donor_equalweight_mean_log2RPKM1": np.mean(donor_values),
                        "donor_t95_halfwidth": donor_ci})
        return out

    primary = calculate(canonical, "manuscript_11_acronyms")
    sensitivity = calculate(canonical | early_composite, "plus_Ocx_and_M1C-S1C")
    write_dicts(OUT / "human_brainspan_period_recalc.csv", primary)
    write_dicts(OUT / "human_brainspan_selection_sensitivity.csv", primary + sensitivity)

    selected = [row for row in columns if row["structure_acronym"] in canonical]
    vals = np.asarray([math.log2(dmd[row["index"]] + 1) for row in selected])
    pcw = np.asarray([row["pcw"] for row in selected])
    curve = lowess(vals, np.log10(pcw), frac=0.4, return_sorted=True)
    peak_i = int(np.argmax(curve[:, 1]))
    age_counts = Counter(row["age"] for row in selected)
    post = [r["sample_mean_log2RPKM1"] for r in primary if r["period"].startswith(("infancy", "childhood", "adolescence", "adult"))]
    stats += [
        metric("BrainSpan", "canonical_neocortical_samples", len(selected)),
        metric("BrainSpan", "canonical_neocortical_unique_donors", len({r["donor_id"] for r in selected})),
        metric("BrainSpan", "age_sample_count_min", min(age_counts.values())),
        metric("BrainSpan", "age_sample_count_max", max(age_counts.values())),
        metric("BrainSpan", "LOWESS_peak_pcw", f"{10**curve[peak_i,0]:.12g}", detail=f"smoothed_log2RPKM1={curve[peak_i,1]:.12g}"),
        metric("BrainSpan", "postnatal_period_mean_range", f"{min(post):.12g}--{max(post):.12g}"),
        metric("BrainSpan", "omitted_plainly_neocortical_composite_samples", len([r for r in columns if r["structure_acronym"] in early_composite]),
               detail="Ocx and M1C-S1C"),
    ]
    for row in primary:
        stats.append(metric("BrainSpan", f"{row['period']}_sample_mean", f"{row['sample_mean_log2RPKM1']:.12g}",
                            row["n_samples"], row["n_donors"],
                            f"normal95_halfwidth={row['sample_normal95_halfwidth']:.12g}; "
                            f"donor_equalweight_mean={row['donor_equalweight_mean_log2RPKM1']:.12g}; "
                            f"donor_t95_halfwidth={row['donor_t95_halfwidth']:.12g}"))


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    stats = audit_fctx()
    audit_organoid(stats)
    audit_brainspan(stats)
    write_dicts(OUT / "human_audit_key_statistics.csv", stats)
    print(f"wrote {len(stats)} key statistics")
    for row in stats:
        if row["item"] in {
            "HTR2C_enrichment_fold", "HTR2C_enrichment_hypergeom_one_sided_p",
            "excitatory_Fisher_two_sided_p", "Dp71_astro_vs_oligo_Fisher_two_sided_p",
            "DP427_sixclass_Pearson_r", "DP427_sixclass_identical_rank_order",
            "overall_DP140_pct_measured", "canonical_neocortical_samples", "LOWESS_peak_pcw",
        }:
            print(row)


if __name__ == "__main__":
    main()
