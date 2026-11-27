#!/usr/bin/env python3
"""Depth check of the scDRS cell-type statistics for ASD, SCZ and BD, with and without the extended MHC region (2026-10-06).
Same check as ../2026-09-24_scdrs_magma_mgi/analysis_old_vs_new.py: Spearman rho of the per-cell-type median UMI count
(../2026-09-15_pt_ct_markers/results/median_umi_by_celltype.csv) against assoc_mcz, and each PN_* type against the non-PN type
nearest in median UMI. Also the PN_L6_IT Monte Carlo p and BH q, since its significance is the single-type claim of the text.
Input: results_noMHC/compare_celltype.tsv (from analysis_compare_noMHC.py). Output: results_noMHC/depth_by_trait.tsv
2026-10-06 (supplementary builders, F2): when the schizophrenia group table named in f2_sources.json is the European-ancestry run
(results_scz_eur/group_g500_c10000_SCZEUR_noMHC.tsv) and exists, its row is added as trait SCZ_EUR, MHC without, computed from the
group table in the same way (q by Benjamini-Hochberg over the 20 types). The rows of compare_celltype.tsv are unchanged."""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os
import json
import pandas as pd
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests
HERE = DR.mirror("2026-10-05_scdrs_scz_bd")   # folder of the T02/T03 tables of the variant (f2_sources.json paths are relative to it)
umi = pd.read_csv(DR.mirror("2026-09-15_pt_ct_markers/results/median_umi_by_celltype.csv")).set_index("cell_type")["median_umi"]   # L09
ct = pd.read_csv(DR.mirror("2026-10-05_scdrs_scz_bd/results_noMHC/compare_celltype.tsv"), sep="\t")   # M13a
_gp = DR.mirror("2026-10-05_scdrs_scz_bd/" + json.load(open(DR.orig("2026-10-05_scdrs_scz_bd/f2_sources.json")))["traits"]["SCZ"]["group"], must_exist=False)   # config of the figure builders (not mouse-dependent)
if "SCZEUR" in os.path.basename(_gp) and os.path.exists(_gp):
    _g = pd.read_csv(_gp, sep="\t", index_col=0)
    ct = pd.concat([ct, pd.DataFrame({"trait": "SCZ_EUR", "MHC": "without", "cell_type": _g.index, "n_cell": _g.n_cell.astype(int).values,
                                      "rank": _g.assoc_mcz.rank(ascending=False, method="first").astype(int).values, "mc_z": _g.assoc_mcz.values,
                                      "mc_p": _g.assoc_mcp.values, "q": multipletests(_g.assoc_mcp, method="fdr_bh")[1]})], ignore_index=True)
rows = []
for (t, m), g in ct.groupby(["trait", "MHC"], sort=False):
    g = g.set_index("cell_type")
    rho, p = spearmanr(umi.reindex(g.index), g.mc_z)
    pn = [c for c in g.index if c.startswith("PN_")]; ot = [c for c in g.index if not c.startswith("PN_")]
    above = sum(g.loc[c, "mc_z"] > g.loc[min(ot, key=lambda o: (abs(umi[o] - umi[c]), o)), "mc_z"] for c in pn)
    rows.append({"trait": t, "MHC": m, "spearman_rho_umi_vs_mcz": rho, "p": p, "PN_above_depth_partner": f"{above}/6",
                 "PN_L6_IT_mc_p": g.loc["PN_L6_IT", "mc_p"], "PN_L6_IT_q": g.loc["PN_L6_IT", "q"]})
out = pd.DataFrame(rows)
out.to_csv(os.path.join(DR.out("2026-10-05_scdrs_scz_bd/results_noMHC"), "depth_by_trait.tsv"), sep="\t", index=False, float_format="%.4g")
print(out.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
