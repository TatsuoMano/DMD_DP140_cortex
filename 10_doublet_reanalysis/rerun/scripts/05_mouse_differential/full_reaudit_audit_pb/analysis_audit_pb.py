#!/usr/bin/env python3
"""Independent pseudobulk-primary reanalysis for PN_L6_Htr2c.

All inputs are local summary tables.  No count matrix or Seurat object is used.
The script writes only under Analysis/2026-09-03_full_reaudit/audit_pb/data.

Direction convention
--------------------
The DESeq2 contrast is mdx23 / mdx52.  Positive log2FC/stat therefore means
higher expression in mdx23, i.e. lower expression after the DP140-loss step
(mdx52): ``DP140_loss_Down``.
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---

import argparse
import itertools
import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import (
    binomtest,
    hypergeom,
    mannwhitneyu,
    norm,
    pearsonr,
    spearmanr,
)


import os, drsets as DS   # retargeted (wave 2)
SCRIPT = Path(__file__).resolve()
ROOT = Path(os.environ["DMD_ROOT"])
OUT = Path(DR.out("2026-09-03_full_reaudit/audit_pb/data"))   # retargeted: outputs in the mirror


def _rel(p):
    """retargeted: label of an input = its path relative to the project as in the original run (the slot of the mirror
    stands for the same Analysis/ path)."""
    p = Path(p)
    try:
        return "Analysis/" + str(p.relative_to(DR.MIRROR))
    except ValueError:
        return str(p.relative_to(ROOT))

DIRECT_FILE = Path(DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"))
M23WT_FILE = Path(DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_WT.csv"))
M52WT_FILE = Path(DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx52_vs_WT.csv"))
EDGE_FILE = Path(DR.mirror("2026-06-19_additional_9_analyses/passA/A1_edgeR_QLF_mdx23_vs_mdx52.csv"))   # L04 (12 animals); replay mirror: the old 8-animal table
FGSEA_FILE = Path(DR.mirror("2026-06-19_additional_9_analyses/passA/A3_fgsea_GOBP_mouse.csv"))
MODULE_FILE = Path(DR.mirror("2026-06-19_additional_9_analyses/results/A5_per_mouse_modules.csv") if DS.replay() else DR.mirror("2026-09-03_full_reaudit/K_pb_modules/data/per_animal_celltype_modules.csv"))   # N1
L07_FILE = Path(DR.mirror("2026-09-03_full_reaudit/K_pb_modules/data/per_animal_celltype_modules.csv"))
CELLWISE_FILE = Path(DR.mirror("2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"))
LOMO_FILE = Path(DR.mirror("2026-04-27_results_inventory/F3_DP140_effect_genes/F3_leave_one_mouse_out.csv") if DS.replay() else DR.mirror("2026-09-29_cellwise_primary/results/server/cw_loo_by_mouse.csv"))   # N7
UNIVERSE_FILE = Path(DR.mirror("2026-09-03_full_reaudit/B_expressed_universe/expressed_universe_baseMean5.txt"))
REF_ROOT = Path(DR.orig("2026-04-27_results_inventory/public_gene_lists"))


def upper_set(values) -> set[str]:
    return {str(x).strip().upper() for x in values if pd.notna(x) and str(x).strip()}


def bh_adjust(pvalues) -> np.ndarray:
    """Benjamini-Hochberg adjustment, preserving NaNs."""
    p = np.asarray(pvalues, dtype=float)
    out = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    vals = p[ok]
    if not len(vals):
        return out
    order = np.argsort(vals)
    ranked = vals[order]
    q = ranked * len(ranked) / np.arange(1, len(ranked) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0, 1)
    restored = np.empty_like(q)
    restored[order] = q
    out[ok] = restored
    return out


def descendants(term: str, children: dict[str, list[str]], seen=None) -> set[str]:
    seen = set() if seen is None else seen
    if term in seen:
        return seen
    seen.add(term)
    for child in children.get(term, []):
        descendants(child, children, seen)
    return seen


def split_semicolons(values) -> set[str]:
    result = set()
    for value in values:
        if pd.isna(value):
            continue
        result.update(x.strip().upper() for x in str(value).split(";") if x.strip())
    return result


def build_reference_sets() -> tuple[dict[str, set[str]], dict[str, int]]:
    """Reproduce the rules in analysis_rebuild_enrichment_family.py."""
    sg = REF_ROOT / "SynGO_extracted"
    annotations = pd.read_excel(sg / "annotations.xlsx")
    ontologies = pd.read_excel(sg / "ontologies.xlsx")
    children: dict[str, list[str]] = {}
    for row in ontologies.itertuples(index=False):
        children.setdefault(row.parent_id, []).append(row.id)

    def syngo_term(go_id: str) -> set[str]:
        terms = descendants(go_id, children)
        return split_semicolons(annotations.loc[annotations["go_id"].isin(terms), "hgnc_symbol"])

    syngo_all = upper_set(pd.read_excel(sg / "genes.xlsx")["hgnc_symbol"])
    post = syngo_term("GO:0098794")
    pre = syngo_term("GO:0098793")
    post_only = post - pre

    sfari = pd.read_csv(REF_ROOT / "SFARI/sfari_gene_20260428.csv")
    score = pd.to_numeric(sfari["gene-score"], errors="coerce")
    sfari_s1s2 = upper_set(sfari.loc[score.isin([1, 2]), "gene-symbol"])

    gencc = pd.read_csv(REF_ROOT / "GENCC/gencc_submissions_20260428.csv", low_memory=False)
    pattern = "neurodevelopmental|intellectual|autism|developmental delay|epilep"
    gencc_ndd = upper_set(
        gencc.loc[gencc["disease_title"].str.contains(pattern, case=False, na=False), "gene_symbol"]
    )
    refs = {
        "SFARI_S1S2": sfari_s1s2,
        "SynGO_all": syngo_all,
        "SynGO_postsynaptic_only": post_only,
        "GENCC_NDD": gencc_ndd,
    }
    raw_sizes = {
        "SFARI_S1S2": len(sfari_s1s2),
        "SynGO_all": len(syngo_all),
        "SynGO_postsynaptic": len(post),
        "SynGO_presynaptic": len(pre),
        "SynGO_shared": len(post & pre),
        "SynGO_postsynaptic_only": len(post_only),
        "GENCC_NDD": len(gencc_ndd),
    }
    return refs, raw_sizes


def load_inputs():
    direct = pd.read_csv(DIRECT_FILE)
    m23wt = pd.read_csv(M23WT_FILE)
    m52wt = pd.read_csv(M52WT_FILE)
    edge = pd.read_csv(EDGE_FILE)
    cell = pd.read_csv(CELLWISE_FILE)
    cell = cell[cell["dp140_effect"] != "NS"].copy()
    modules = _modules()   # retargeted (N1)
    universe = upper_set(UNIVERSE_FILE.read_text().splitlines())

    for frame in (direct, m23wt, m52wt, edge, cell):
        frame["SYM"] = frame["gene"].astype(str).str.upper()
        if frame["SYM"].duplicated().any():
            raise ValueError("Upper-case symbol collision in an input table")
    if len(universe) != 7687 and DS.replay():   # retargeted: the old 7,687 in the replay mirrors only
        raise ValueError(f"Expected 7,687 expressed genes, found {len(universe)}")
    if not universe <= set(direct["SYM"]):
        raise ValueError("Expressed universe contains genes absent from direct DESeq2 table")
    return direct, m23wt, m52wt, edge, cell, modules, universe


def _modules():
    """retargeted (N1, RERUN_PLAN 6): Sample, Condition, DP140_Down, DP140_Up per animal of PN_L6_Htr2c. New-data mirrors: the
    PN_L6_Htr2c rows of the L07 per-animal table (DP140_Down = CW_Down, DP140_Up = CW_Up; the same per-animal means of the
    signature's Down and Up sets that A5_per_mouse_modules.csv held). Replay mirrors: the old A5 table, checked equal to the
    L07 rows (the old Down-113 / Up-23 sets), so that the replacement is verified on the old object."""
    l7 = pd.read_csv(L07_FILE)
    l7 = l7[l7["celltype"] == "PN_L6_Htr2c"].copy()
    dn, up = DS.mod("CW_Down113"), DS.mod("CW_Up23")
    order = {"WT": 0, "mdx23": 1, "mdx52": 2}
    l7 = l7.assign(_o=l7["Condition"].map(order)).sort_values(["_o", "Sample"]).reset_index(drop=True)
    new = pd.DataFrame({"Sample": l7["Sample"], "Condition": l7["Condition"], "n": l7["n_cells"],
                        "DP140_Down": l7[dn], "DP140_Up": l7[up]})
    if not DS.replay():
        return new
    old = pd.read_csv(MODULE_FILE)
    o = old.set_index("Sample").loc[new["Sample"]]
    assert (o["Condition"].values == new["Condition"].values).all() and (o["n"].values == new["n"].values).all()
    assert np.allclose(o["DP140_Down"].values, new["DP140_Down"].values, rtol=0, atol=1e-12) and \
        np.allclose(o["DP140_Up"].values, new["DP140_Up"].values, rtol=0, atol=1e-12), "A5 and the L07 PN_L6_Htr2c rows differ"
    print(f"[retarget] N1: A5_per_mouse_modules.csv equals the L07 PN_L6_Htr2c rows ({dn}, {up}) for all {len(new)} animals")
    return old


def audit_inputs(direct, m23wt, m52wt, edge, cell, modules, universe, refs, raw_ref_sizes):
    rows = []
    for label, path, frame in [
        ("DESeq2_direct", DIRECT_FILE, direct),
        ("DESeq2_mdx23_vs_WT", M23WT_FILE, m23wt),
        ("DESeq2_mdx52_vs_WT", M52WT_FILE, m52wt),
        ("edgeR_direct", EDGE_FILE, edge),
        ("cellwise_source", CELLWISE_FILE, pd.read_csv(CELLWISE_FILE)),
        ("per_mouse_modules", MODULE_FILE, modules),
    ]:
        rows.append(
            {
                "item": label,
                "source_file": _rel(path),
                "n_rows": len(frame),
                "n_unique_genes": frame["gene"].nunique() if "gene" in frame else np.nan,
                "note": "",
            }
        )
    rows.append(
        {
            "item": "expressed_universe",
            "source_file": _rel(UNIVERSE_FILE),
            "n_rows": len(universe),
            "n_unique_genes": len(universe),
            "note": "baseMean>=5 list supplied by user",
        }
    )
    for name, ref in refs.items():
        rows.append(
            {
                "item": name,
                "source_file": "Analysis/2026-04-27_results_inventory/public_gene_lists/",
                "n_rows": raw_ref_sizes[name],
                "n_unique_genes": len(ref),
                "note": f"{len(ref & universe)} genes after intersection with expressed universe",
            }
        )
    pd.DataFrame(rows).to_csv(OUT / "00_input_audit.csv", index=False)


def direction_from_lfc(values) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    return np.where(values > 0, "DP140_loss_Down", np.where(values < 0, "DP140_loss_Up", "zero"))


def hierarchy_and_enrichment(direct, edge, cell, universe, refs):
    pb = set(direct.loc[direct["padj"] < 0.05, "SYM"]) & universe
    cw = set(cell["SYM"]) & universe
    er = set(edge.loc[edge["FDR"] < 0.05, "SYM"]) & universe
    tiers = {
        "DESeq2_FDR_lt_0.05": pb,
        "DESeq2_and_cellwise136": pb & cw,
        "DESeq2_cellwise136_edgeR": pb & cw & er,
    }

    dmap = direct.set_index("SYM")
    cmap = cell.set_index("SYM")
    emap = edge.set_index("SYM")
    member = dmap.loc[sorted(universe), ["gene", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]].copy()
    member = member.rename(columns={c: f"DESeq2_{c}" for c in member.columns if c != "gene"})
    member["DESeq2_direction"] = direction_from_lfc(member["DESeq2_log2FoldChange"])
    member["in_cellwise136"] = member.index.isin(cw)
    member["cellwise_direction"] = cmap["dp140_effect"].reindex(member.index)
    member["cellwise_avg_log2FC"] = cmap["avg_log2FC"].reindex(member.index)
    member["edgeR_FDR"] = emap["FDR"].reindex(member.index)
    member["edgeR_log2FC_mdx23_vs_mdx52"] = emap["log2FC_mdx23_vs_mdx52"].reindex(member.index)
    member["in_edgeR_FDR_lt_0.05"] = member.index.isin(er)
    for name, genes in tiers.items():
        member[f"in_{name}"] = member.index.isin(genes)
    member.index.name = "symbol_upper"
    member.reset_index().to_csv(OUT / "01_gene_hierarchy_membership.csv", index=False)

    summaries = []
    for name, genes in {**tiers, "edgeR_FDR_lt_0.05_standalone": er, "cellwise136_standalone": cw}.items():
        sub = member.loc[member.index.isin(genes)]
        cw_comp = sub.dropna(subset=["cellwise_direction"])
        edge_comp = sub.dropna(subset=["edgeR_log2FC_mdx23_vs_mdx52"])
        summaries.append(
            {
                "set": name,
                "n": len(genes),
                "DP140_loss_Down_n_by_DESeq2": int((sub["DESeq2_log2FoldChange"] > 0).sum()),
                "DP140_loss_Up_n_by_DESeq2": int((sub["DESeq2_log2FoldChange"] < 0).sum()),
                "Down_fraction": float((sub["DESeq2_log2FoldChange"] > 0).mean()) if len(sub) else np.nan,
                "Down_vs_Up_exact_binomial_two_sided_p": (
                    binomtest(int((sub["DESeq2_log2FoldChange"] > 0).sum()), len(sub), 0.5).pvalue
                    if len(sub) else np.nan
                ),
                "overlap_cellwise136": len(genes & cw),
                "overlap_edgeR_FDR": len(genes & er),
                "cellwise_direction_agree_n": int(
                    (
                        direction_from_lfc(cw_comp["DESeq2_log2FoldChange"])
                        == cw_comp["cellwise_direction"].to_numpy()
                    ).sum()
                ),
                "cellwise_direction_compared_n": len(cw_comp),
                "edgeR_direction_agree_n": int(
                    (
                        np.sign(edge_comp["DESeq2_log2FoldChange"])
                        == np.sign(edge_comp["edgeR_log2FC_mdx23_vs_mdx52"])
                    ).sum()
                ),
                "edgeR_direction_compared_n": len(edge_comp),
                "genes": ";".join(sorted(genes)),
            }
        )
    pd.DataFrame(summaries).to_csv(OUT / "01_gene_hierarchy_summary.csv", index=False)

    overlap_metrics = pd.DataFrame(
        [
            {
                "set_a": "DESeq2_FDR50",
                "set_b": "cellwise136",
                "a_n": len(pb),
                "b_n": len(cw),
                "intersection_n": len(pb & cw),
                "fraction_of_a_in_b": len(pb & cw) / len(pb),
                "fraction_of_b_in_a": len(pb & cw) / len(cw),
                "jaccard": len(pb & cw) / len(pb | cw),
            },
            {
                "set_a": "DESeq2_FDR50",
                "set_b": "edgeR_FDR5",
                "a_n": len(pb),
                "b_n": len(er),
                "intersection_n": len(pb & er),
                "fraction_of_a_in_b": len(pb & er) / len(pb),
                "fraction_of_b_in_a": len(pb & er) / len(er),
                "jaccard": len(pb & er) / len(pb | er),
            },
            {
                "set_a": "cellwise136",
                "set_b": "edgeR_FDR5",
                "a_n": len(cw),
                "b_n": len(er),
                "intersection_n": len(cw & er),
                "fraction_of_a_in_b": len(cw & er) / len(cw),
                "fraction_of_b_in_a": len(cw & er) / len(er),
                "jaccard": len(cw & er) / len(cw | er),
            },
        ]
    )
    overlap_metrics.to_csv(OUT / "01_overlap_metrics.csv", index=False)

    N = len(universe)
    enrichment = []
    directional_enrichment = []
    for tier_name, query in tiers.items():
        for ref_name, ref_all in refs.items():
            ref = ref_all & universe
            hits = query & ref
            expected = len(query) * len(ref) / N
            enrichment.append(
                {
                    "tier": tier_name,
                    "universe_n": N,
                    "query_n": len(query),
                    "reference": ref_name,
                    "reference_n_in_universe": len(ref),
                    "hits": len(hits),
                    "expected_hits": expected,
                    "fold_enrichment": len(hits) / expected if expected else np.nan,
                    "hypergeom_p_one_sided": hypergeom.sf(len(hits) - 1, N, len(ref), len(query)) if hits else 1.0,
                    "hit_genes": ";".join(sorted(hits)),
                }
            )
        for direction, keep_positive in [("DP140_loss_Down", True), ("DP140_loss_Up", False)]:
            query_dir = {
                g for g in query if (float(dmap.loc[g, "log2FoldChange"]) > 0) == keep_positive
            }
            for ref_name, ref_all in refs.items():
                ref = ref_all & universe
                hits = query_dir & ref
                expected = len(query_dir) * len(ref) / N
                directional_enrichment.append(
                    {
                        "tier": tier_name,
                        "direction": direction,
                        "universe_n": N,
                        "query_n": len(query_dir),
                        "reference": ref_name,
                        "reference_n_in_universe": len(ref),
                        "hits": len(hits),
                        "expected_hits": expected,
                        "fold_enrichment": len(hits) / expected if expected else np.nan,
                        "hypergeom_p_one_sided": hypergeom.sf(len(hits) - 1, N, len(ref), len(query_dir)) if hits else 1.0,
                        "hit_genes": ";".join(sorted(hits)),
                    }
                )
    enrich_df = pd.DataFrame(enrichment)
    enrich_df["BH_q_across_12_hierarchy_tests"] = bh_adjust(enrich_df["hypergeom_p_one_sided"])
    enrich_df.to_csv(OUT / "02_hierarchy_enrichment.csv", index=False)
    denrich_df = pd.DataFrame(directional_enrichment)
    denrich_df["BH_q_across_24_directional_tests"] = bh_adjust(denrich_df["hypergeom_p_one_sided"])
    denrich_df.to_csv(OUT / "02_hierarchy_enrichment_directional.csv", index=False)
    return tiers, cw, er, member


def gsea_es(sorted_stats: np.ndarray, hit_positions: np.ndarray):
    """Weighted pre-ranked GSEA ES (weight=1) from zero-based hit positions."""
    N = len(sorted_stats)
    pos = np.sort(np.asarray(hit_positions, dtype=int))
    k = len(pos)
    if k == 0 or k == N:
        return np.nan, -1, np.array([], dtype=int)
    weights = np.abs(sorted_stats[pos])
    if weights.sum() == 0:
        weights = np.ones(k)
    cumulative_hit = np.cumsum(weights / weights.sum())
    missing_before = pos - np.arange(k)
    after_hit = cumulative_hit - missing_before / (N - k)
    before_hit = np.r_[0.0, cumulative_hit[:-1]] - missing_before / (N - k)
    max_i = int(np.argmax(after_hit))
    min_i = int(np.argmin(before_hit))
    if abs(after_hit[max_i]) >= abs(before_hit[min_i]):
        es = float(after_hit[max_i])
        peak_rank = int(pos[max_i])
        leading = pos[: max_i + 1]
    else:
        es = float(before_hit[min_i])
        peak_rank = int(pos[min_i])
        leading = pos[min_i:]
    return es, peak_rank, leading


def gsea_gene_label_null(sorted_stats: np.ndarray, set_size: int, nperm: int, rng) -> np.ndarray:
    N = len(sorted_stats)
    null = np.empty(nperm)
    for i in range(nperm):
        pos = np.sort(rng.choice(N, size=set_size, replace=False))
        null[i] = gsea_es(sorted_stats, pos)[0]
    return null


def matched_null_means(stats, bins, inset, nperm, rng, batch_size=250):
    """Random-set means matched to the query's baseMean ventile counts.

    Query genes are excluded from control pools. Sampling is without replacement
    within each bin and independent across permutations.
    """
    stats = np.asarray(stats, dtype=float)
    bins = np.asarray(bins, dtype=int)
    inset = np.asarray(inset, dtype=bool)
    counts = pd.Series(bins[inset]).value_counts().sort_index()
    pools = {b: stats[(bins == b) & ~inset] for b in counts.index}
    for b, k in counts.items():
        if k > len(pools[b]):
            raise ValueError(f"Insufficient expression-matched controls in bin {b}: need {k}, have {len(pools[b])}")
    result = np.empty(nperm)
    offset = 0
    while offset < nperm:
        size = min(batch_size, nperm - offset)
        total = np.zeros(size)
        for b, k_raw in counts.items():
            k = int(k_raw)
            pool = pools[b]
            if k == 0:
                continue
            if k == len(pool):
                total += pool.sum()
                continue
            random_matrix = rng.random((size, len(pool)))
            chosen = np.argpartition(random_matrix, kth=k - 1, axis=1)[:, :k]
            total += pool[chosen].sum(axis=1)
        result[offset : offset + size] = total / inset.sum()
        offset += size
    return result


def rank_tests(direct, cell, universe, refs, nperm):
    rank = direct[direct["SYM"].isin(universe)].copy()
    rank = rank[np.isfinite(rank["stat"])].sort_values("stat", ascending=False).reset_index(drop=True)
    if len(rank) != len(universe):
        raise ValueError(f"Rank contains {len(rank)} finite genes, expected {len(universe)}")
    symbols = rank["SYM"].to_numpy()
    stats = rank["stat"].to_numpy(dtype=float)
    symbol_to_position = {g: i for i, g in enumerate(symbols)}
    cw_full = set(cell["SYM"]) & universe
    cw_down = set(cell.loc[cell["dp140_effect"] == "DP140_loss_Down", "SYM"]) & universe
    cw_up = set(cell.loc[cell["dp140_effect"] == "DP140_loss_Up", "SYM"]) & universe
    gene_sets = {
        **{name: genes & universe for name, genes in refs.items()},
        "cellwise136_full": cw_full,
        "cellwise136_Down113": cw_down,
        "cellwise136_Up23": cw_up,
    }

    # Ventiles are assigned by baseMean within the declared 7,687-gene universe.
    expression_bins = pd.qcut(rank["baseMean"].rank(method="first"), 20, labels=False).to_numpy(dtype=int)
    rng_gsea = np.random.default_rng(20260903)
    rng_match = np.random.default_rng(20260904)
    rows = []
    for name, genes in gene_sets.items():
        inset = np.isin(symbols, list(genes))
        n_in = int(inset.sum())
        n_out = len(inset) - n_in
        if not n_in or not n_out:
            continue
        u = mannwhitneyu(stats[inset], stats[~inset], alternative="two-sided", method="asymptotic")
        auc = float(u.statistic / (n_in * n_out))
        positions = np.array(sorted(symbol_to_position[g] for g in genes), dtype=int)
        es, peak_rank, leading_pos = gsea_es(stats, positions)
        null_es = gsea_gene_label_null(stats, n_in, nperm, rng_gsea)
        p_gsea_two = (np.sum(np.abs(null_es) >= abs(es)) + 1) / (nperm + 1)
        if es >= 0:
            same = null_es[null_es >= 0]
            p_gsea_sign = (np.sum(same >= es) + 1) / (len(same) + 1)
            nes = es / np.mean(same)
        else:
            same = null_es[null_es < 0]
            p_gsea_sign = (np.sum(same <= es) + 1) / (len(same) + 1)
            nes = es / np.mean(np.abs(same))

        matched = matched_null_means(stats, expression_bins, inset, nperm, rng_match)
        obs_mean = float(stats[inset].mean())
        match_center = float(np.median(matched))
        p_match_two = (np.sum(np.abs(matched - match_center) >= abs(obs_mean - match_center)) + 1) / (nperm + 1)
        if obs_mean >= match_center:
            p_match_sign = (np.sum(matched >= obs_mean) + 1) / (nperm + 1)
        else:
            p_match_sign = (np.sum(matched <= obs_mean) + 1) / (nperm + 1)
        rows.append(
            {
                "gene_set": name,
                "set_n_in_universe": n_in,
                "mean_DESeq2_stat_in": obs_mean,
                "mean_DESeq2_stat_out": float(stats[~inset].mean()),
                "median_DESeq2_stat_in": float(np.median(stats[inset])),
                "wilcoxon_U": float(u.statistic),
                "wilcoxon_AUC": auc,
                "rank_biserial_2AUC_minus1": 2 * auc - 1,
                "wilcoxon_two_sided_p": float(u.pvalue),
                "GSEA_ES": es,
                "GSEA_NES": nes,
                "GSEA_peak_rank_1based": peak_rank + 1,
                "GSEA_two_sided_gene_label_perm_p": p_gsea_two,
                "GSEA_same_sign_perm_p": p_gsea_sign,
                "GSEA_leading_edge_n": len(leading_pos),
                "GSEA_leading_edge_genes": ";".join(symbols[leading_pos]),
                "matched_null_mean_of_mean_stat": float(matched.mean()),
                "matched_mean_stat_difference": obs_mean - float(matched.mean()),
                "matched_z": (obs_mean - float(matched.mean())) / float(matched.std(ddof=1)),
                "matched_two_sided_empirical_p": p_match_two,
                "matched_observed_sign_empirical_p": p_match_sign,
                "n_permutations": nperm,
            }
        )
    result = pd.DataFrame(rows)
    result["analysis_family"] = np.where(
        result["gene_set"].str.startswith("cellwise136"), "cellwise_validation_3", "curated_reference_4"
    )
    for pcol, qcol in [
        ("wilcoxon_two_sided_p", "wilcoxon_BH_q_across_7_sets"),
        ("GSEA_two_sided_gene_label_perm_p", "GSEA_BH_q_across_7_sets"),
        ("matched_two_sided_empirical_p", "matched_BH_q_across_7_sets"),
    ]:
        result[qcol] = bh_adjust(result[pcol])
        family_q = pd.Series(np.nan, index=result.index, dtype=float)
        for _, idx in result.groupby("analysis_family").groups.items():
            family_q.loc[idx] = bh_adjust(result.loc[idx, pcol])
        result[qcol.replace("across_7_sets", "within_analysis_family")] = family_q
    result.to_csv(OUT / "03_rank_competitive_tests.csv", index=False)

    # Sensitivity of the expression-matched result to bin granularity.  The
    # main specification above is 20 bins/20,000 draws; this table uses 10,000
    # draws at 5, 10, and 20 bins for the four external reference sets. Finer
    # bins are not feasible without replacement for broad, high-expression-
    # weighted sets such as SynGO (members can outnumber controls in a bin).
    sensitivity = []
    nperm_sens = min(nperm, 10000)
    for n_bins in [5, 10, 20]:
        bins_sens = pd.qcut(rank["baseMean"].rank(method="first"), n_bins, labels=False).to_numpy(dtype=int)
        rng_sens = np.random.default_rng(20261000 + n_bins)
        for name, genes in {k: v for k, v in gene_sets.items() if not k.startswith("cellwise136")}.items():
            inset = np.isin(symbols, list(genes))
            matched = matched_null_means(stats, bins_sens, inset, nperm_sens, rng_sens)
            observed = float(stats[inset].mean())
            center = float(np.median(matched))
            p_two = (np.sum(np.abs(matched - center) >= abs(observed - center)) + 1) / (nperm_sens + 1)
            sensitivity.append(
                {
                    "expression_bins": n_bins,
                    "gene_set": name,
                    "set_n_in_universe": int(inset.sum()),
                    "observed_mean_stat": observed,
                    "matched_null_mean": float(matched.mean()),
                    "matched_mean_stat_difference": observed - float(matched.mean()),
                    "matched_z": (observed - float(matched.mean())) / float(matched.std(ddof=1)),
                    "matched_two_sided_empirical_p": p_two,
                    "n_permutations": nperm_sens,
                }
            )
    sensitivity_df = pd.DataFrame(sensitivity)
    sensitivity_df["BH_q_within_4_sets_and_bin_specification"] = np.nan
    for _, idx in sensitivity_df.groupby("expression_bins").groups.items():
        sensitivity_df.loc[idx, "BH_q_within_4_sets_and_bin_specification"] = bh_adjust(
            sensitivity_df.loc[idx, "matched_two_sided_empirical_p"]
        )
    sensitivity_df.to_csv(OUT / "03_expression_match_bin_sensitivity.csv", index=False)

    # Descriptive tail concentration and sign agreement for the cell-wise set.
    N = len(rank)
    decile_n = int(math.ceil(0.10 * N))
    top = set(symbols[:decile_n])
    bottom = set(symbols[-decile_n:])
    concentration = []
    for set_name, genes, tail_name, tail in [
        ("cellwise136_full", cw_full, "top_positive_stat_decile", top),
        ("cellwise136_full", cw_full, "bottom_negative_stat_decile", bottom),
        ("cellwise136_Down113", cw_down, "top_positive_stat_decile", top),
        ("cellwise136_Up23", cw_up, "bottom_negative_stat_decile", bottom),
    ]:
        hits = genes & tail
        expected = len(genes) * len(tail) / N
        concentration.append(
            {
                "gene_set": set_name,
                "tail": tail_name,
                "universe_n": N,
                "set_n": len(genes),
                "tail_n": len(tail),
                "hits": len(hits),
                "expected_hits": expected,
                "fold_vs_random": len(hits) / expected,
                "hypergeom_p_one_sided": hypergeom.sf(len(hits) - 1, N, len(tail), len(genes)),
                "hit_genes": ";".join(sorted(hits)),
            }
        )
    conc = pd.DataFrame(concentration)
    conc["BH_q_across_4_tail_tests"] = bh_adjust(conc["hypergeom_p_one_sided"])
    conc.to_csv(OUT / "03_cellwise_rank_concentration.csv", index=False)

    expected_down = cell.set_index("SYM")["dp140_effect"].reindex(symbols)
    cw_mask = expected_down.notna().to_numpy()
    expected_positive = (expected_down[cw_mask].to_numpy() == "DP140_loss_Down")
    observed_positive = stats[cw_mask] > 0
    agree = int((expected_positive == observed_positive).sum())
    sign_summary = pd.DataFrame(
        [
            {
                "comparison": "cellwise direction vs DESeq2 stat sign",
                "agree_n": agree,
                "compared_n": int(cw_mask.sum()),
                "agreement_fraction": agree / cw_mask.sum(),
                "exact_binomial_two_sided_p_vs_0.5": binomtest(agree, int(cw_mask.sum()), 0.5).pvalue,
            }
        ]
    )
    sign_summary.to_csv(OUT / "03_cellwise_direction_concordance.csv", index=False)
    return result


def three_contrast_analysis(direct, m23wt, m52wt, edge, cell, universe, refs):
    def compact(frame, prefix):
        cols = ["SYM", "gene", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]
        x = frame[cols].copy()
        return x.rename(columns={c: f"{prefix}_{c}" for c in cols if c != "SYM"})

    merged = compact(direct, "direct").merge(compact(m23wt, "mdx23WT"), on="SYM").merge(
        compact(m52wt, "mdx52WT"), on="SYM"
    )
    merged = merged[merged["SYM"].isin(universe)].copy()
    d = merged["direct_log2FoldChange"]
    a = merged["mdx23WT_log2FoldChange"]
    b = merged["mdx52WT_log2FoldChange"]
    merged["contrast_identity_residual_direct_minus_mdx23WT_plus_mdx52WT"] = d - a + b
    merged["direct_FDR_lt_0.05"] = merged["direct_padj"] < 0.05
    merged["mdx23WT_FDR_lt_0.05"] = merged["mdx23WT_padj"] < 0.05
    merged["mdx52WT_FDR_lt_0.05"] = merged["mdx52WT_padj"] < 0.05
    merged["endpoint_direction_consistent"] = np.sign(d) == -np.sign(b)
    merged["mdx23_closer_to_WT_than_mdx52"] = np.abs(a) < np.abs(b)
    merged["mdx23WT_not_FDR_significant"] = ~merged["mdx23WT_FDR_lt_0.05"]
    merged["operational_DP140_step_candidate"] = (
        merged["direct_FDR_lt_0.05"]
        & merged["endpoint_direction_consistent"]
        & merged["mdx23_closer_to_WT_than_mdx52"]
        & merged["mdx23WT_not_FDR_significant"]
    )
    merged["three_contrast_FDR_supported_candidate"] = (
        merged["operational_DP140_step_candidate"] & merged["mdx52WT_FDR_lt_0.05"]
    )
    merged["mdx23WT_point_abs_LFC_lt_0.25"] = np.abs(a) < 0.25
    z90 = norm.ppf(0.95)
    merged["mdx23WT_CI90_low"] = a - z90 * merged["mdx23WT_lfcSE"]
    merged["mdx23WT_CI90_high"] = a + z90 * merged["mdx23WT_lfcSE"]
    merged["mdx23WT_equivalent_within_abs0.25"] = (
        (merged["mdx23WT_CI90_low"] > -0.25) & (merged["mdx23WT_CI90_high"] < 0.25)
    )
    merged["operational_plus_point_near_zero"] = (
        merged["operational_DP140_step_candidate"] & merged["mdx23WT_point_abs_LFC_lt_0.25"]
    )
    merged["equivalence_supported_DP140_step_candidate"] = (
        merged["operational_DP140_step_candidate"] & merged["mdx23WT_equivalent_within_abs0.25"]
    )
    merged["direct_direction"] = direction_from_lfc(d)
    merged = merged.sort_values(["direct_FDR_lt_0.05", "direct_padj"], ascending=[False, True])
    merged.to_csv(OUT / "04_three_contrast_gene_patterns.csv", index=False)

    # Refresh the contrast vectors after sorting so boolean scope masks and
    # effect vectors have identical row order in the concordance calculations.
    d = merged["direct_log2FoldChange"]
    a = merged["mdx23WT_log2FoldChange"]
    b = merged["mdx52WT_log2FoldChange"]

    definitions = [
        (
            "direct_DESeq2_FDR",
            "direct padj<0.05",
            merged["direct_FDR_lt_0.05"],
        ),
        (
            "operational_DP140_step_candidate",
            "direct padj<0.05; direct sign opposite mdx52-vs-WT; |mdx23-vs-WT|<|mdx52-vs-WT|; mdx23-vs-WT not FDR-significant",
            merged["operational_DP140_step_candidate"],
        ),
        (
            "three_contrast_FDR_supported_candidate",
            "operational definition plus mdx52-vs-WT padj<0.05",
            merged["three_contrast_FDR_supported_candidate"],
        ),
        (
            "operational_plus_point_near_zero",
            "operational definition plus |mdx23-vs-WT LFC|<0.25 (point estimate only)",
            merged["operational_plus_point_near_zero"],
        ),
        (
            "equivalence_supported_candidate",
            "operational definition plus mdx23-vs-WT 90% CI wholly within [-0.25,+0.25]",
            merged["equivalence_supported_DP140_step_candidate"],
        ),
    ]
    summary = []
    for name, definition, mask in definitions:
        genes = merged.loc[mask, "SYM"]
        summary.append(
            {
                "pattern": name,
                "definition": definition,
                "n": int(mask.sum()),
                "DP140_loss_Down_n": int((merged.loc[mask, "direct_log2FoldChange"] > 0).sum()),
                "DP140_loss_Up_n": int((merged.loc[mask, "direct_log2FoldChange"] < 0).sum()),
                "genes": ";".join(sorted(genes)),
            }
        )
    pd.DataFrame(summary).to_csv(OUT / "04_three_contrast_summary.csv", index=False)

    pattern_enrichment = []
    for pattern, mask in [
        ("operational_DP140_step_candidate", merged["operational_DP140_step_candidate"]),
        ("three_contrast_FDR_supported_candidate", merged["three_contrast_FDR_supported_candidate"]),
    ]:
        query = set(merged.loc[mask, "SYM"])
        for ref_name, ref_all in refs.items():
            ref = ref_all & universe
            hits = query & ref
            expected = len(query) * len(ref) / len(universe)
            pattern_enrichment.append(
                {
                    "pattern": pattern,
                    "universe_n": len(universe),
                    "query_n": len(query),
                    "reference": ref_name,
                    "reference_n_in_universe": len(ref),
                    "hits": len(hits),
                    "expected_hits": expected,
                    "fold_enrichment": len(hits) / expected if expected else np.nan,
                    "hypergeom_p_one_sided": hypergeom.sf(
                        len(hits) - 1, len(universe), len(ref), len(query)
                    ) if hits else 1.0,
                    "hit_genes": ";".join(sorted(hits)),
                }
            )
    pattern_enrichment = pd.DataFrame(pattern_enrichment)
    pattern_enrichment["BH_q_across_8_pattern_tests"] = bh_adjust(
        pattern_enrichment["hypergeom_p_one_sided"]
    )
    pattern_enrichment.to_csv(OUT / "04_three_contrast_enrichment.csv", index=False)

    # Correlations and direction agreement. These are descriptive; the contrast
    # identity direct=(mdx23-WT)-(mdx52-WT) makes them algebraically dependent.
    masks = {
        "expressed_universe": np.ones(len(merged), dtype=bool),
        "direct_DESeq2_FDR50": merged["direct_FDR_lt_0.05"].to_numpy(),
        "cellwise136": merged["SYM"].isin(set(cell["SYM"])).to_numpy(),
        "operational_DP140_step": merged["operational_DP140_step_candidate"].to_numpy(),
    }
    concordance = []

    def add_concordance(scope, comparison, x, y, mask):
        x = np.asarray(x, dtype=float)[mask]
        y = np.asarray(y, dtype=float)[mask]
        ok = np.isfinite(x) & np.isfinite(y) & (x != 0) & (y != 0)
        x, y = x[ok], y[ok]
        if len(x) < 3:
            pr = sr = np.nan
            pp = sp = np.nan
        else:
            pr, pp = pearsonr(x, y)
            sr, sp = spearmanr(x, y)
        concordance.append(
            {
                "scope": scope,
                "comparison": comparison,
                "n": len(x),
                "direction_agree_n": int((np.sign(x) == np.sign(y)).sum()),
                "direction_agree_fraction": float((np.sign(x) == np.sign(y)).mean()) if len(x) else np.nan,
                "pearson_r": pr,
                "pearson_p": pp,
                "spearman_rho": sr,
                "spearman_p": sp,
            }
        )

    for scope, mask in masks.items():
        add_concordance(scope, "direct vs negative(mdx52-vs-WT)", d, -b, mask)
        add_concordance(scope, "direct vs mdx23-vs-WT", d, a, mask)
        add_concordance(scope, "mdx23-vs-WT vs mdx52-vs-WT", a, b, mask)

    # Independent-method effect concordance on common genes.
    cell_merge = merged[["SYM", "direct_log2FoldChange"]].merge(
        cell[["SYM", "avg_log2FC"]], on="SYM"
    )
    add_concordance(
        "cellwise136",
        "DESeq2 direct LFC vs cellwise average LFC",
        cell_merge["direct_log2FoldChange"],
        cell_merge["avg_log2FC"],
        np.ones(len(cell_merge), dtype=bool),
    )
    edge_merge = merged[["SYM", "direct_log2FoldChange"]].merge(
        edge[["SYM", "log2FC_mdx23_vs_mdx52", "FDR"]], on="SYM"
    )
    add_concordance(
        "DESeq2-edgeR_common_expressed",
        "DESeq2 direct LFC vs edgeR direct LFC",
        edge_merge["direct_log2FoldChange"],
        edge_merge["log2FC_mdx23_vs_mdx52"],
        np.ones(len(edge_merge), dtype=bool),
    )
    sigmask = (edge_merge["FDR"] < 0.05).to_numpy()
    add_concordance(
        "edgeR_FDR5",
        "DESeq2 direct LFC vs edgeR direct LFC",
        edge_merge["direct_log2FoldChange"],
        edge_merge["log2FC_mdx23_vs_mdx52"],
        sigmask,
    )
    pd.DataFrame(concordance).to_csv(OUT / "04_lfc_concordance.csv", index=False)

    identity = {
        "max_abs_contrast_identity_residual": float(
            merged["contrast_identity_residual_direct_minus_mdx23WT_plus_mdx52WT"].abs().max()
        ),
        "median_abs_contrast_identity_residual": float(
            merged["contrast_identity_residual_direct_minus_mdx23WT_plus_mdx52WT"].abs().median()
        ),
    }
    return merged, summary, identity


def module_exact_permutations(modules):
    contrasts = [("mdx23", "mdx52"), ("WT", "mdx23"), ("WT", "mdx52")]
    rows = []
    for module in ["DP140_Down", "DP140_Up"]:
        for group_a, group_b in contrasts:
            sub = modules[modules["Condition"].isin([group_a, group_b])].copy()
            values = sub[module].to_numpy(dtype=float)
            labels = sub["Condition"].to_numpy()
            n_a = int((labels == group_a).sum())
            observed = values[labels == group_a].mean() - values[labels == group_b].mean()
            perm_stats = []
            for indices in itertools.combinations(range(len(values)), n_a):
                take = np.zeros(len(values), dtype=bool)
                take[list(indices)] = True
                perm_stats.append(values[take].mean() - values[~take].mean())
            perm_stats = np.asarray(perm_stats)
            tol = 1e-12
            p_two = np.mean(np.abs(perm_stats) >= abs(observed) - tol)
            if observed >= 0:
                p_one = np.mean(perm_stats >= observed - tol)
            else:
                p_one = np.mean(perm_stats <= observed + tol)
            va = values[labels == group_a]
            vb = values[labels == group_b]
            pooled_sd = math.sqrt(((len(va) - 1) * va.var(ddof=1) + (len(vb) - 1) * vb.var(ddof=1)) / (len(va) + len(vb) - 2))
            rows.append(
                {
                    "module": module,
                    "contrast": f"{group_a}_minus_{group_b}",
                    "group_a_mean": va.mean(),
                    "group_b_mean": vb.mean(),
                    "mean_difference": observed,
                    "cohens_d": observed / pooled_sd,
                    "n_per_group": n_a,
                    "n_unique_label_permutations": len(perm_stats),
                    "exact_one_sided_p_in_observed_direction": p_one,
                    "exact_two_sided_p": p_two,
                }
            )
    result = pd.DataFrame(rows)
    result.to_csv(OUT / "05_module_exact_permutation.csv", index=False)
    means = modules.groupby("Condition")[["DP140_Down", "DP140_Up"]].agg(["mean", "std"])
    means.to_csv(OUT / "05_module_group_summary.csv")
    return result


def power_projection(direct, cell, universe):
    d = direct[direct["SYM"].isin(universe)].copy()
    cw = set(cell["SYM"])
    d["in_cellwise136"] = d["SYM"].isin(cw)
    d["direct_FDR_lt_0.05"] = d["padj"] < 0.05
    tested_m = int(direct["padj"].notna().sum())
    current_k = int((direct["padj"] < 0.05).sum())
    bh_boundary_p = 0.05 * current_k / tested_m
    z_fdr = norm.isf(bh_boundary_p / 2)
    z_nominal = norm.isf(0.05 / 2)
    z_power = norm.ppf(0.80)

    abs_z4 = d["stat"].abs().to_numpy(dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        d["required_n_per_group_80pct_nominal_p0.05"] = np.ceil(4 * ((z_nominal + z_power) / abs_z4) ** 2)
        d["required_n_per_group_80pct_fixed_current_FDR_boundary"] = np.ceil(
            4 * ((z_fdr + z_power) / abs_z4) ** 2
        )
    keep = d["in_cellwise136"] | d["direct_FDR_lt_0.05"]
    d.loc[keep].sort_values("padj", na_position="last").to_csv(OUT / "06_required_n_by_gene.csv", index=False)

    groups = {
        "cellwise136_all": d["in_cellwise136"].to_numpy(),
        "cellwise136_not_DESeq2_FDR": (d["in_cellwise136"] & ~d["direct_FDR_lt_0.05"]).to_numpy(),
        "DESeq2_FDR50": d["direct_FDR_lt_0.05"].to_numpy(),
    }
    projections = []
    for group, mask in groups.items():
        z_obs = abs_z4[mask]
        for n in [4, 6, 8, 10, 12, 16, 20]:
            mu = z_obs * math.sqrt(n / 4)
            for threshold, zcrit in [("nominal_two_sided_0.05", z_nominal), ("fixed_current_FDR_boundary", z_fdr)]:
                power = norm.sf(zcrit - mu) + norm.cdf(-zcrit - mu)
                projections.append(
                    {
                        "gene_group": group,
                        "gene_n": len(z_obs),
                        "projected_n_per_group": n,
                        "threshold": threshold,
                        "critical_abs_z": zcrit,
                        "median_projected_power": float(np.median(power)),
                        "genes_with_projected_power_ge_0.80": int((power >= 0.80).sum()),
                        "fraction_with_projected_power_ge_0.80": float((power >= 0.80).mean()),
                        "sum_of_gene_level_power_expected_discoveries_if_effects_fixed": float(power.sum()),
                    }
                )
    projection_df = pd.DataFrame(projections)
    projection_df.to_csv(OUT / "06_power_projection.csv", index=False)

    n_summary = []
    for group, mask in groups.items():
        for col in ["required_n_per_group_80pct_nominal_p0.05", "required_n_per_group_80pct_fixed_current_FDR_boundary"]:
            vals = d.loc[mask, col].replace([np.inf, -np.inf], np.nan).dropna()
            n_summary.append(
                {
                    "gene_group": group,
                    "criterion": col,
                    "n_genes": len(vals),
                    "median_required_n_per_group": float(vals.median()),
                    "q25_required_n_per_group": float(vals.quantile(0.25)),
                    "q75_required_n_per_group": float(vals.quantile(0.75)),
                    "max_required_n_per_group": float(vals.max()),
                    "current_BH_tested_m": tested_m,
                    "current_BH_discovery_k": current_k,
                    "fixed_current_BH_raw_p_boundary": bh_boundary_p,
                }
            )
    pd.DataFrame(n_summary).to_csv(OUT / "06_required_n_summary.csv", index=False)
    return {
        "DESeq2_nonNA_padj_tests": tested_m,
        "DESeq2_FDR_discoveries": current_k,
        "current_BH_raw_p_boundary": bh_boundary_p,
        "current_BH_abs_z_boundary": z_fdr,
    }


def auxiliary_audits(direct, cell):
    fgsea = pd.read_csv(FGSEA_FILE)
    syn_mask = fgsea["pathway"].str.contains("SYNAP|POSTSYN|CELL_JUNCTION", case=False, na=False)
    summary = pd.DataFrame(
        [
            {
                "analysis": "edgeR-ranked GO-BP fgsea",
                "source_file": _rel(FGSEA_FILE),
                "n_gene_sets": len(fgsea),
                "n_BH_q_lt_0.05": int((fgsea["padj"] < 0.05).sum()),
                "minimum_BH_q": fgsea["padj"].min(),
                "minimum_q_pathway": fgsea.loc[fgsea["padj"].idxmin(), "pathway"],
                "n_synaptic_or_junction_named_sets": int(syn_mask.sum()),
                "minimum_BH_q_among_synaptic_or_junction": fgsea.loc[syn_mask, "padj"].min(),
                "best_synaptic_or_junction_pathway": fgsea.loc[fgsea.loc[syn_mask, "padj"].idxmin(), "pathway"],
            }
        ]
    )
    summary.to_csv(OUT / "07_fgsea_summary.csv", index=False)
    fgsea.loc[syn_mask].sort_values(["padj", "pval"]).head(30).to_csv(
        OUT / "07_fgsea_synaptic_top30.csv", index=False
    )

    # Genes explicitly named in current Results 2.3-2.4, used only to quantify
    # how many survive the pseudobulk-primary threshold.
    categories = {
        "Results_2.3_named_17": [
            "Camk2a", "Gria1", "Cacng2", "Dlgap2", "Nrgn", "Grin2b", "Gabrb3", "Ntrk3",
            "Clstn2", "Lrrtm3", "Kcnd3", "Adgrb1", "Sipa1l1", "Pde10a", "Maml3", "Gpc6", "Hivep2",
        ],
        "Results_2.4_named_postsynaptic_10": [
            "Dlgap2", "Nrgn", "Adgrb1", "Cacng2", "Clstn2", "Kcnd3", "Lrrtm3", "Ntrk3", "Sipa1l1", "Pde10a",
        ],
        "STRING_high_degree_core": ["Gria1", "Grin2b", "Camk2a"],
        "adhesion_arm": ["Lrrtm3", "Clstn2", "Tenm4"],
    }
    dmap = direct.assign(SYM=direct["gene"].str.upper()).set_index("SYM")
    rows = []
    for category, genes in categories.items():
        for gene in genes:
            symbol = gene.upper()
            row = dmap.loc[symbol]
            rows.append(
                {
                    "category": category,
                    "gene": gene,
                    "DESeq2_log2FC_mdx23_vs_mdx52": row["log2FoldChange"],
                    "DESeq2_stat": row["stat"],
                    "DESeq2_padj": row["padj"],
                    "DESeq2_FDR_lt_0.05": bool(row["padj"] < 0.05) if pd.notna(row["padj"]) else False,
                    "in_cellwise136": symbol in set(cell["SYM"]),
                }
            )
    pd.DataFrame(rows).to_csv(OUT / "07_named_claim_gene_retention.csv", index=False)

    lomo = pd.read_csv(LOMO_FILE)
    if DS.replay():   # the 2026-04 table (12 top genes, 12 one-animal-out subsets); old object only
        row = {
                "source_file": _rel(LOMO_FILE),
                "subsets": len(lomo),
                "min_consistent_of_12": int(lomo["n_consistent"].min()),
                "median_consistent_of_12": float(lomo["n_consistent"].median()),
                "max_consistent_of_12": int(lomo["n_consistent"].max()),
            }
    else:   # retargeted (N7): one-animal-out re-calls of the signature (L05a, mdx23 and mdx52 animals)
        n_sig = DS.signature()[1]["called"]
        row = {"source_file": _rel(LOMO_FILE), "subsets": len(lomo), "signature_n": n_sig,
               "min_kept_same_definition": int(lomo["kept_136_same_def"].min()),
               "median_kept_same_definition": float(lomo["kept_136_same_def"].median()),
               "max_kept_same_definition": int(lomo["kept_136_same_def"].max())}
    pd.DataFrame([row]).to_csv(OUT / "07_leave_one_mouse_out_summary.csv", index=False)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--nperm", type=int, default=20000, help="Gene-label/matched-set permutations")
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    direct, m23wt, m52wt, edge, cell, modules, universe = load_inputs()
    refs, raw_ref_sizes = build_reference_sets()
    audit_inputs(direct, m23wt, m52wt, edge, cell, modules, universe, refs, raw_ref_sizes)
    tiers, cw, er, membership = hierarchy_and_enrichment(direct, edge, cell, universe, refs)
    rank_result = rank_tests(direct, cell, universe, refs, args.nperm)
    merged, pattern_summary, identity = three_contrast_analysis(
        direct, m23wt, m52wt, edge, cell, universe, refs
    )
    module_result = module_exact_permutations(modules)
    power_meta = power_projection(direct, cell, universe)
    auxiliary_audits(direct, cell)

    summary = {
        "direction_convention": "positive direct DESeq2 log2FC/stat = higher in mdx23 = DP140_loss_Down",
        "universe_n": len(universe),
        "n_permutations_rank_tests": args.nperm,
        "hierarchy_sizes": {k: len(v) for k, v in tiers.items()},
        "cellwise136_n": len(cw),
        "edgeR_FDR_n": len(er),
        "contrast_identity": identity,
        "power_projection_metadata": power_meta,
        "input_files": [
            _rel(p)
            for p in [DIRECT_FILE, M23WT_FILE, M52WT_FILE, EDGE_FILE, FGSEA_FILE, MODULE_FILE, CELLWISE_FILE, LOMO_FILE, UNIVERSE_FILE]
        ],
        "limitations": [
            "No raw count matrix: DESeq2/edgeR models and LFC shrinkage cannot be refit.",
            "Gene-label and expression-matched permutations are competitive gene-set tests, not animal-label permutations.",
            "Power projections hold observed effects and standard errors fixed apart from sqrt(n) scaling and are optimistic illustrations, not prospective power analyses.",
        ],
    }
    if not DS.replay():   # retargeted: labels and keys without the old counts in new-data mirrors
        def _rk(o):
            return {DS.label_key(k): _rk(v) for k, v in o.items()} if isinstance(o, dict) else o
        summary = _rk(summary)
        for f in sorted(OUT.glob("*.csv")):
            if f.name != "05_module_group_summary.csv":   # two header rows and no labels
                DS.relabel_frame(pd.read_csv(f, low_memory=False)).to_csv(f, index=False)
    (OUT / "run_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
