#!/usr/bin/env python3
"""Recalculate the manuscript's BrainSpan 136-gene module panel (Figure S9).

This is an audit consumer: it reads the frozen current mouse gene set and the
local official BrainSpan gene-level matrix, and writes only into audit/data.
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---

import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


import os, drsets as DS   # retargeted (wave 2)
ROOT = Path(os.environ["DMD_ROOT"])
BS = Path(DR.orig("2026-06-19_additional_9_analyses/brainspan"))   # public BrainSpan matrices
GENES = Path(DR.mirror("2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"))
SAVED = DS.old_reference(DR.mirror("2026-06-19_additional_9_analyses/B2_BrainSpan_persample.csv", must_exist=False), "Figure S9 saved module table")
OUT = Path(DR.out("2026-09-03_full_reaudit/audit/data"))   # the four brainspan_136_module_* files in the mirror
OUT.mkdir(parents=True, exist_ok=True)

CORTEX = {"DFC", "VFC", "MFC", "OFC", "M1C", "S1C", "A1C", "V1C", "IPC", "ITC", "STC"}
BRAINSPAN_V10_ALIASES = {
    "ADGRB1": "BAI1",
    "GSE1": "KIAA0182",
    "LARGE1": "LARGE",
    "MRTFB": "MKL2",
    "TENM4": "ODZ4",
    "BRINP3": "FAM5C",
    "RSRP1": "C1ORF63",
}
PERIODS = [
    ("early fetal (8-12 pcw)", 0, 12.5),
    ("mid fetal (13-18 pcw)", 12.5, 18.5),
    ("late fetal (19-37 pcw)", 18.5, 40),
    ("infancy (0-1 yr)", 40, 93),
    ("childhood (2-11 yr)", 93, 650),
    ("adolescence (13-19 yr)", 650, 1050),
    ("adult (21-40 yr)", 1050, 3000),
]


def age_to_pcw(age: str) -> float:
    number, unit = age.split()
    value = float(number)
    if unit == "pcw":
        return value
    if unit == "mos":
        return 40 + value * 4.345
    if unit == "yrs":
        return 40 + value * 52.14
    raise ValueError(age)


def period_for(pcw: float) -> str:
    for label, low, high in PERIODS:
        if low <= pcw < high:
            return label
    raise ValueError(pcw)


def epoch_for(pcw: float) -> str:
    if pcw < 12.5:
        return "early_fetal"
    if pcw < 40:
        return "later_fetal"
    return "postnatal"


def zscore_rows(matrix: np.ndarray, columns: np.ndarray | None = None) -> np.ndarray:
    reference = matrix if columns is None else matrix[:, columns]
    means = reference.mean(axis=1, keepdims=True)
    sds = reference.std(axis=1, ddof=0, keepdims=True)
    sds[sds == 0] = 1
    return (matrix - means) / sds


def main() -> None:
    metadata = pd.read_csv(BS / "columns_metadata.csv")
    metadata["pcw"] = metadata["age"].map(age_to_pcw)
    metadata["is_cortex"] = metadata["structure_acronym"].isin(CORTEX)
    cortex_indices = np.flatnonzero(metadata["is_cortex"].to_numpy())

    gene_table = pd.read_csv(GENES)
    down_symbols = gene_table.loc[gene_table["dp140_effect"] == "DP140_loss_Down", "gene"].str.upper().tolist()
    up_symbols = gene_table.loc[gene_table["dp140_effect"] == "DP140_loss_Up", "gene"].str.upper().tolist()

    rows = pd.read_csv(BS / "rows_metadata.csv")
    symbol_to_row: dict[str, int] = {}
    for row in rows.itertuples(index=False):
        symbol_to_row.setdefault(str(row.gene_symbol).upper(), int(row.row_num))

    mapped_down = [gene for gene in down_symbols if gene in symbol_to_row]
    mapped_up = [gene for gene in up_symbols if gene in symbol_to_row]
    resolved_down = [
        (gene, gene if gene in symbol_to_row else BRAINSPAN_V10_ALIASES.get(gene, ""))
        for gene in down_symbols
    ]
    resolved_up = [
        (gene, gene if gene in symbol_to_row else BRAINSPAN_V10_ALIASES.get(gene, ""))
        for gene in up_symbols
    ]
    if not DS.replay():   # retargeted: genes of a new signature without a BrainSpan row (no alias known) are left out and listed
        _unres = [g for g, s in resolved_down + resolved_up if not s or s not in symbol_to_row]
        if _unres:
            print(f"[retarget] BrainSpan alias mapping: {len(_unres)} genes without a row, left out: {_unres}")
        resolved_down = [(g, s) for g, s in resolved_down if s and s in symbol_to_row]
        resolved_up = [(g, s) for g, s in resolved_up if s and s in symbol_to_row]
    if any(not symbol or symbol not in symbol_to_row for _, symbol in resolved_down + resolved_up):
        unresolved = [
            gene
            for gene, symbol in resolved_down + resolved_up
            if not symbol or symbol not in symbol_to_row
        ]
        raise RuntimeError(f"Alias-aware mapping remained incomplete: {unresolved}")

    needed_symbols = set(mapped_down + mapped_up)
    needed_symbols.update(symbol for _, symbol in resolved_down + resolved_up)
    needed_rows = {symbol_to_row[gene]: gene for gene in needed_symbols}
    needed_rows[symbol_to_row["DMD"]] = "DMD"

    row_values: dict[int, np.ndarray] = {}
    with (BS / "expression_matrix.csv").open() as handle:
        for line in handle:
            pieces = line.rstrip("\n").split(",")
            row_number = int(pieces[0])
            if row_number in needed_rows:
                row_values[row_number] = np.asarray(pieces[1:], dtype=float)

    def matrix_for(symbols: list[str]) -> np.ndarray:
        return np.vstack([row_values[symbol_to_row[symbol]] for symbol in symbols])

    def matrix_for_resolved(pairs: list[tuple[str, str]]) -> np.ndarray:
        return np.vstack([row_values[symbol_to_row[symbol]] for _, symbol in pairs])

    down_matrix = matrix_for(mapped_down)
    up_matrix = matrix_for(mapped_up)
    down_all_z = zscore_rows(down_matrix).mean(axis=0)
    up_all_z = zscore_rows(up_matrix).mean(axis=0)
    down_cortex_z = zscore_rows(down_matrix, cortex_indices).mean(axis=0)
    up_cortex_z = zscore_rows(up_matrix, cortex_indices).mean(axis=0)
    down_alias_matrix = matrix_for_resolved(resolved_down)
    up_alias_matrix = matrix_for_resolved(resolved_up)
    down_alias_all_z = zscore_rows(down_alias_matrix).mean(axis=0)
    up_alias_all_z = zscore_rows(up_alias_matrix).mean(axis=0)
    down_alias_cortex_z = zscore_rows(down_alias_matrix, cortex_indices).mean(axis=0)
    up_alias_cortex_z = zscore_rows(up_alias_matrix, cortex_indices).mean(axis=0)
    dmd = np.log2(row_values[symbol_to_row["DMD"]] + 1)

    out = metadata.loc[metadata["is_cortex"], ["donor_id", "age", "pcw", "structure_acronym"]].copy()
    out["period"] = out["pcw"].map(period_for)
    out["epoch"] = out["pcw"].map(epoch_for)
    out["DMD_log2RPKM1"] = dmd[cortex_indices]
    out["Down_module_all524_z"] = down_all_z[cortex_indices]
    out["Up_module_all524_z"] = up_all_z[cortex_indices]
    out["Down_module_cortex352_z"] = down_cortex_z[cortex_indices]
    out["Up_module_cortex352_z"] = up_cortex_z[cortex_indices]
    out["Down_module_alias113_all524_z"] = down_alias_all_z[cortex_indices]
    out["Up_module_alias23_all524_z"] = up_alias_all_z[cortex_indices]
    out["Down_module_alias113_cortex352_z"] = down_alias_cortex_z[cortex_indices]
    out["Up_module_alias23_cortex352_z"] = up_alias_cortex_z[cortex_indices]
    DS.relabel_frame(out).to_csv(OUT / "brainspan_136_module_samples_recalc.csv", index=False)

    mapping_rows = [
        {
            "current_symbol": gene,
            "brainspan_v10_symbol": symbol,
            "arm": arm,
            "matched_directly": gene == symbol,
        }
        for arm, pairs in (("Down", resolved_down), ("Up", resolved_up))
        for gene, symbol in pairs
    ]
    pd.DataFrame(mapping_rows).to_csv(
        OUT / "brainspan_136_module_symbol_mapping.csv", index=False
    )

    period_rows = []
    for label, _, _ in PERIODS:
        subset = out[out["period"] == label]
        donor = subset.groupby("donor_id", as_index=False).agg(
            Down_module_all524_z=("Down_module_all524_z", "mean"),
            Up_module_all524_z=("Up_module_all524_z", "mean"),
            Down_module_cortex352_z=("Down_module_cortex352_z", "mean"),
            Up_module_cortex352_z=("Up_module_cortex352_z", "mean"),
            Down_module_alias113_all524_z=("Down_module_alias113_all524_z", "mean"),
            Up_module_alias23_all524_z=("Up_module_alias23_all524_z", "mean"),
            Down_module_alias113_cortex352_z=("Down_module_alias113_cortex352_z", "mean"),
            Up_module_alias23_cortex352_z=("Up_module_alias23_cortex352_z", "mean"),
        )
        period_rows.append(
            {
                "period": label,
                "n_samples": len(subset),
                "n_donors": subset["donor_id"].nunique(),
                "Down_sample_mean_all524_z": subset["Down_module_all524_z"].mean(),
                "Up_sample_mean_all524_z": subset["Up_module_all524_z"].mean(),
                "Down_donor_equal_mean_all524_z": donor["Down_module_all524_z"].mean(),
                "Up_donor_equal_mean_all524_z": donor["Up_module_all524_z"].mean(),
                "Down_donor_equal_mean_cortex352_z": donor["Down_module_cortex352_z"].mean(),
                "Up_donor_equal_mean_cortex352_z": donor["Up_module_cortex352_z"].mean(),
                "Down_alias113_donor_equal_mean_all524_z": donor["Down_module_alias113_all524_z"].mean(),
                "Up_alias23_donor_equal_mean_all524_z": donor["Up_module_alias23_all524_z"].mean(),
                "Down_alias113_donor_equal_mean_cortex352_z": donor["Down_module_alias113_cortex352_z"].mean(),
                "Up_alias23_donor_equal_mean_cortex352_z": donor["Up_module_alias23_cortex352_z"].mean(),
            }
        )
    period = pd.DataFrame(period_rows)
    DS.relabel_frame(period).to_csv(OUT / "brainspan_136_module_period_recalc.csv", index=False)

    donor_epoch = out.groupby(["donor_id", "epoch"], as_index=False).agg(
        Down=("Down_module_all524_z", "mean"),
        Up=("Up_module_all524_z", "mean"),
        Down_alias113=("Down_module_alias113_all524_z", "mean"),
        Up_alias23=("Up_module_alias23_all524_z", "mean"),
    )
    down_groups = [donor_epoch.loc[donor_epoch["epoch"] == epoch, "Down"] for epoch in ("early_fetal", "later_fetal", "postnatal")]
    up_groups = [donor_epoch.loc[donor_epoch["epoch"] == epoch, "Up"] for epoch in ("early_fetal", "later_fetal", "postnatal")]
    down_alias_groups = [donor_epoch.loc[donor_epoch["epoch"] == epoch, "Down_alias113"] for epoch in ("early_fetal", "later_fetal", "postnatal")]
    up_alias_groups = [donor_epoch.loc[donor_epoch["epoch"] == epoch, "Up_alias23"] for epoch in ("early_fetal", "later_fetal", "postnatal")]

    saved = pd.read_csv(SAVED).rename(columns={"donor": "donor_id", "structure": "structure_acronym"}) if SAVED else None
    identifier_columns = ["donor_id", "age", "structure_acronym"]
    if saved is not None and len(saved) != len(out) or saved is not None and not all(
        np.array_equal(out[column].astype(str).to_numpy(), saved[column].astype(str).to_numpy())
        for column in identifier_columns
    ):
        raise RuntimeError("Saved Figure S9 table is not in the expected BrainSpan cortical-sample order")

    summary = {
        "source": {
            "brainspan_gene_matrix": str(BS / "expression_matrix.csv"),
            "n_all_samples": int(len(metadata)),
            "n_neocortical_samples": int(len(out)),
            "n_neocortical_donors": int(out["donor_id"].nunique()),
        },
        "mapping": {
            "requested_down": len(down_symbols),
            "mapped_down": len(mapped_down),
            "missing_down": sorted(set(down_symbols) - set(mapped_down)),
            "requested_up": len(up_symbols),
            "mapped_up": len(mapped_up),
            "missing_up": sorted(set(up_symbols) - set(mapped_up)),
            "alias_aware_mapped_down": len(resolved_down),
            "alias_aware_mapped_up": len(resolved_up),
            "aliases_used": {
                gene: symbol
                for gene, symbol in resolved_down + resolved_up
                if gene != symbol
            },
        },
        "saved_panel_reproduction": ({
            "matched_rows": int(len(saved)),
            "max_abs_difference_down_after_saved_4dp_rounding": float(np.max(np.abs(out["Down_module_all524_z"].to_numpy() - saved["Down_module_z"].to_numpy()))),
            "max_abs_difference_up_after_saved_4dp_rounding": float(np.max(np.abs(out["Up_module_all524_z"].to_numpy() - saved["Up_module_z"].to_numpy()))),
        } if saved is not None else "not compared: the saved Figure S9 table is of the old 136 genes"),
        "donor_level_three_epoch_tests": {
            "Down_kruskal_H": float(stats.kruskal(*down_groups).statistic),
            "Down_kruskal_p": float(stats.kruskal(*down_groups).pvalue),
            "Up_kruskal_H": float(stats.kruskal(*up_groups).statistic),
            "Up_kruskal_p": float(stats.kruskal(*up_groups).pvalue),
            "Down_alias113_kruskal_H": float(stats.kruskal(*down_alias_groups).statistic),
            "Down_alias113_kruskal_p": float(stats.kruskal(*down_alias_groups).pvalue),
            "Up_alias23_kruskal_H": float(stats.kruskal(*up_alias_groups).statistic),
            "Up_alias23_kruskal_p": float(stats.kruskal(*up_alias_groups).pvalue),
        },
        "sample_level_correlations": {
            "Down_vs_DMD_spearman_rho": float(stats.spearmanr(out["Down_module_all524_z"], out["DMD_log2RPKM1"]).statistic),
            "Down_vs_DMD_spearman_p": float(stats.spearmanr(out["Down_module_all524_z"], out["DMD_log2RPKM1"]).pvalue),
            "Up_vs_DMD_spearman_rho": float(stats.spearmanr(out["Up_module_all524_z"], out["DMD_log2RPKM1"]).statistic),
            "Up_vs_DMD_spearman_p": float(stats.spearmanr(out["Up_module_all524_z"], out["DMD_log2RPKM1"]).pvalue),
            "all524_vs_cortex352_Down_rho": float(stats.spearmanr(out["Down_module_all524_z"], out["Down_module_cortex352_z"]).statistic),
            "all524_vs_cortex352_Up_rho": float(stats.spearmanr(out["Up_module_all524_z"], out["Up_module_cortex352_z"]).statistic),
            "original108_vs_alias113_Down_rho": float(stats.spearmanr(out["Down_module_all524_z"], out["Down_module_alias113_all524_z"]).statistic),
            "original21_vs_alias23_Up_rho": float(stats.spearmanr(out["Up_module_all524_z"], out["Up_module_alias23_all524_z"]).statistic),
            "Down_alias113_vs_DMD_rho": float(stats.spearmanr(out["Down_module_alias113_all524_z"], out["DMD_log2RPKM1"]).statistic),
            "Up_alias23_vs_DMD_rho": float(stats.spearmanr(out["Up_module_alias23_all524_z"], out["DMD_log2RPKM1"]).statistic),
        },
        "interpretation_boundary": (
            "The panel is reproduced as a descriptive trajectory. Its genes were selected by a mouse genotype contrast, "
            "the plotted samples include repeated cortical regions per donor, and the module is not a DP140 isoform measurement."
        ),
    }
    if not DS.replay():   # retargeted: keys without the old counts
        def _rk(o):
            return {DS.label_key(k): _rk(v) for k, v in o.items()} if isinstance(o, dict) else o
        summary = _rk(summary)
    (OUT / "brainspan_136_module_summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
