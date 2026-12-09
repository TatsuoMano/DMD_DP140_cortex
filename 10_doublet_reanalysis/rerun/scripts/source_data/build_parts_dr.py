#!/usr/bin/env python3.13
"""Mouse Source Data parts of the v3 layout, rebuilt from a mirror of the doublet rerun (stage 3 B1, 2026-10-22).

The v4 Source Data builder (Manuscript/Reviews/nc_rebuild_2026-09-28/v4/build_source_data_v4.py) copies many blocks unchanged
from the v3 parts (candidate/source_data/parts/*.xlsx). Those v3 parts were written by v3/build_source_data_a.py (Fig. 1-7),
_b.py (Supplementary Fig. 1-9) and _c.py (Supplementary Fig. 10-18) from the OLD mouse outputs. This script recomputes every
mouse block that the v4 builder copies, with the code of those v3 builders (sections named below), from the inputs the
redrawn R17 panels read (their sidecars in Manuscript/Figures/composite_nc_trial_v4/panels/), and writes them in the v3
layout (one sheet per part; blocks side by side with one blank column; row 1 title, row 2 column names), so that the v4 copy
can copy them with its own machinery.

  part (v3 name)  blocks                              v3 code                       v4 sheet and panel (build key)
  Fig3            b, c, d, e (PB per animal)          build_source_data_a.py Fig 3  Supplementary Fig. 19A-D
  Fig4            a (markers per sub-cluster)         build_source_data_a.py Fig 4a Fig. 3C
  Fig5            a, b, c (PB class tests, PB set)    build_source_data_a.py Fig 5  Supplementary Fig. 20A-C
  Fig6            a, b, c (CellChat)                  build_source_data_a.py Fig 6  Fig. 6A-C
  Fig7            a, b, c (SCENIC)                    build_source_data_a.py Fig 7  Fig. 7B, Supplementary Fig. 21, Fig. 7D
  SuppFig7        d (human-mouse markers)             build_source_data_b.py S7 D   Fig. 3D
  SuppFig9        A, B (all-nuclei UMAP)              build_source_data_b.py S9     Supplementary Fig. 9
  SuppFig10       a (PN nuclei per animal)            build_source_data_c.py S10a   Supplementary Fig. 10A
  SuppFig11       a, b, c (edgeR, NEBULA, fgsea)      build_source_data_c.py S11    Supplementary Fig. 11A-C
  SuppFig14       a, b (enrichment)                   build_source_data_c.py S14    Supplementary Fig. 14A-B
  SuppFig16       single (Gandal concordance)         build_source_data_c.py S16    Supplementary Fig. 16
  SuppFig18       a, b (LR dot plots)                 build_source_data_c.py S18    Supplementary Fig. 18A-B

Differences from the v3 code, all forced by the new data or by the R17 panels: counts in titles and column names come from
the mirror (signature_summary.json, L06 gene sets, dr_manifest.json); module columns take the new names (DS.mod); the legend
checks of v3 (old values) are replaced by consistency checks between independent mirror tables (CHECKS, every one must pass);
Fig. 6c keeps the 12 source columns drawn by the R17 panel (sources with a scored Tenm-Adgrl interaction); Fig. 5c (S20C) reads
the LB2 STRING v12 query of the mirror (PB50_edges.tsv, api_reference.json) as the R17 panel, which has no channel scores;
Supplementary Fig. 9 gains the reinstated-nucleus flag drawn by the R17 panel (L01 per-nucleus metadata).

usage: python3.13 build_parts_dr.py --mirror main
Outputs (rewritten on each run, deterministic): candidate/source_data_v4/parts_DR/<part>.xlsx,
parts_DR/source_data_manifest_DR.json, parts_DR/report_parts_DR.md
"""
import sys
sys.dont_write_bytecode = True
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _drsd
DR, DS = _drsd.setup()
import re, ast, json, math, itertools, datetime, collections, csv
import numpy as np
import pandas as pd
import xlsxwriter
from scipy import stats
from statsmodels.stats.multitest import multipletests

M = DR.mirror
OUTD = _drsd.PARTS_DR
os.makedirs(OUTD, exist_ok=True)
THIS = os.path.abspath(__file__)

# ------------------------------------------------------------------ counts of the mirror (never typed)
SIG, NS = DS.signature()                     # cell-wise signature (L02w) and its Down/Up/called counts
PB_ALL, PB_DOWN, PB_UP = DS.pb_sets()        # PB query genes (L06 rule), checked against L06 PB_Down/PB_Up
NPB, NPBD, NPBU = len(PB_ALL), len(PB_DOWN), len(PB_UP)
NCW = NS["called"]
N_PN = DR.expected_n("PN_L6_Htr2c")
CW = set(SIG.gene)
print(f"mirror {DR.VARIANT}: cell-wise {NCW} ({NS['down']} down, {NS['up']} up); PB {NPB} ({NPBD} down, {NPBU} up); PN_L6_Htr2c {N_PN}")

# ------------------------------------------------------------------ bookkeeping
BLOCKS = collections.OrderedDict()   # part -> [dict(label, title, df, defs, style, fmts)]
SOURCES = collections.defaultdict(set)
CHECKS = []


def rel(p):
    p = os.path.realpath(p)
    for base, tag in ((os.path.realpath(DR.MIRROR), "mirror:"), (os.path.realpath(DR.ANALYSIS), "Analysis/")):
        if p.startswith(base + os.sep):
            return tag + os.path.relpath(p, base)
    return p


def block(part, label, title, df, defs, sources, style, fmts=None):
    assert list(df.columns) == list(defs), (part, label, [c for c in df.columns if c not in defs], [c for c in defs if c not in df.columns])
    assert len(set(df.columns)) == len(df.columns), (part, label)
    BLOCKS.setdefault(part, []).append(dict(label=label, title=title, df=df.reset_index(drop=True), defs=defs, style=style, fmts=fmts or {}))
    SOURCES[part].update(rel(s) for s in sources)


def check(part, panel, what, ok, detail=""):
    CHECKS.append(dict(part=part, panel=panel, what=what, ok=bool(ok), detail=str(detail)))
    if not ok:
        print("CHECK FAILED", part, panel, what, detail, flush=True)


def close(a, b, tol=1e-9):
    return abs(float(a) - float(b)) <= tol * max(1.0, abs(float(b)))


def cohend(a, b):
    s = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    return (a.mean() - b.mean()) / s if s > 0 else 0.0


def exact_perm_p(a, b):
    allv = np.concatenate([a, b]); obs = a.mean() - b.mean()
    perms = [allv[list(c)].mean() - np.delete(allv, list(c)).mean() for c in itertools.combinations(range(len(allv)), len(a))]
    return float(np.mean(np.abs(perms) >= abs(obs) - 1e-12))


def renamed(df, names):
    """Internal column names -> plain names (the X-09 names of v3/build_source_data_a.py)."""
    miss = [c for c in df.columns if c not in names]
    assert not miss, miss
    return df.rename(columns=names)


# ------------------------------------------------------------------ inputs (mirror; the panel sidecars name the same files)
PB = M("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")
F3 = M(DS.F3)
K = "2026-09-03_full_reaudit/K_pb_modules"
STEP = M(f"{K}/genesets/{DS.mod('PB_step17')}.txt")
TOP = M(f"{K}/genesets/{DS.mod('PB_top12_by_padj')}.txt")
CPM = M(f"{K}/data/PB_top12_per_mouse_cpm.csv")
TIERS = M("2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv")
MOD = M(f"{K}/data/per_animal_celltype_modules.csv")
CTSTEP = M(f"{K}/celltype_step_effects.csv")
EX = M(f"{K}/data/PN_L6_Htr2c_extra_genes.csv")
PM = M(f"{K}/data/PN_L6_Htr2c_subclusters_markers_modules.csv")
MFRAC = M(f"{K}/subcluster_marker_fractions.csv")
REFC = M("2026-09-15_pt_ct_markers/results/marker_detection_by_celltype.csv")
CT = M("2026-09-24_mgi_strict_orthology/results/class_tests_A_matched_draws20000.tsv")
LB2 = "2026-09-29_cellwise_primary/results/LB2"
PBEDGES, APIJ = M(f"{LB2}/PB50_edges.tsv"), M(f"{LB2}/api_reference.json")
CC = M("2026-04-27_results_inventory/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv")
F6 = "2026-04-27_results_inventory/F6_SCENIC"
AUC, LIM = M(f"{F6}/F6C_per_mouse_AUC.csv"), M(f"{F6}/F6_limma_dp140_regulon_stats.csv")
REG = _drsd.regulons_file()
RI_PUB = "2026-04-27_results_inventory/public_gene_lists"
SF_F, SY_F = DR.orig(f"{RI_PUB}/SFARI/sfari_gene_20260428.csv"), DR.orig(f"{RI_PUB}/SynGO_extracted/genes.xlsx")
GC_F, G2_F = DR.orig(f"{RI_PUB}/GENCC/gencc_submissions_20260428.csv"), DR.orig(f"{RI_PUB}/DDG2P/G2P_all_2026-04-28.csv")
SUBC = DR.orig("2026-09-03_full_reaudit/N_fctx_ont/data/subcluster/FCtx_L56_subclusters.csv")
UMAP_M = M("2026-09-03_full_reaudit/L_panel_data/data/mouse_umap.csv")
L01META = M("2026-04-27_results_inventory/S4_scCODA/L01_nuclei_metadata.csv.gz")
PERMOUSE = M("2026-04-27_results_inventory/S4_scCODA/S4_PN_L6_Htr2c_per_mouse_counts.csv")
PA = "2026-06-19_additional_9_analyses/passA"
A1, A2, A3 = M(f"{PA}/A1_edgeR_QLF_mdx23_vs_mdx52.csv"), M(f"{PA}/A2_NEBULA_mdx23_vs_mdx52.csv"), M(f"{PA}/A3_fgsea_GOBP_mouse.csv")
MGIR = "2026-09-24_mgi_strict_orthology/results"
HYPER, MNULL = M(f"{MGIR}/enrichment_hypergeom.tsv"), M(f"{MGIR}/s17b_matched_null.tsv")
ORTHO_MAP, GANDAL_TESTS = M(f"{MGIR}/orthology_map.tsv"), M(f"{MGIR}/gandal_tests.tsv")
HGNC_TXT = DR.orig("2026-09-24_mgi_strict_orthology/data/hgnc_complete_set.txt")
GANDAL = DR.orig("2026-06-19_additional_9_analyses/gandal_2022/Gandal2018_TableS1_Microarray_MetaAnalyses.csv")
LRA = M("2026-06-19_additional_9_analyses/results/results_S11/S11_LR_dotdata_PN_L6_Htr2c_by_genotype.csv")
LRB = M("2026-06-19_additional_9_analyses/results/results_S11/S11_ligand_dotdata_by_celltype.csv")
GSWT = M("2026-09-07_cellchat_rerun/data/matrices/groupsize_WT.csv")

pb = pd.read_csv(PB)
pbu = pb.drop_duplicates("gene"); s2g = {g.upper(): g for g in pbu.gene}
tr = pd.read_csv(TIERS)
check("Fig5", "b", "pb_tiers.csv genes equal the PB set of the mirror (L06 rule)", {s2g[g] for g in tr.gene} == PB_ALL, len(tr))

# ================================================================================================
# v3 Fig. 3 (b-e) -> Supplementary Fig. 19A-D (per-animal pseudo-bulk analyses)
# ================================================================================================
P_ = "Fig3"
step = {l.strip() for l in open(STEP) if l.strip()}
X = -pb.log2FoldChange; praw = pb.pvalue
sig = pb.padj < 0.05
check(P_, "b", "padj<0.05 genes equal the PB set (|log2FC|>0.25 adds nothing here, as the R17 panel asserts)", set(pb.gene[sig]) == PB_ALL, int(sig.sum()))
THR = float(praw[sig].max())
noadj = pb.padj.isna() & praw.notna() & (praw <= THR) & X.notna()
d3b = pd.DataFrame({"gene": pb.gene.astype(str), "baseMean": pb.baseMean, "log2FC_mdx52_vs_mdx23": X, "lfcSE": pb.lfcSE, "Wald_statistic_mdx52_vs_mdx23": -pb.stat,
                    "p_value": praw, "minus_log10_p": -np.log10(praw), "padj": pb.padj,
                    "significant_padj_below_0.05": sig.astype(int),
                    "direction_on_Dp140_loss": np.where(sig & (X < 0), "down", np.where(sig & (X > 0), "up", "")),
                    "Dp140_step_gene": (pb.gene.isin(step) & sig).astype(int),
                    "in_cellwise_signature": pb.gene.isin(CW).astype(int),
                    "no_padj_below_boundary": noadj.astype(int)})
assert ((np.sign(d3b["Wald_statistic_mdx52_vs_mdx23"]) == np.sign(d3b["log2FC_mdx52_vs_mdx23"])) | d3b["Wald_statistic_mdx52_vs_mdx23"].isna() | (d3b["log2FC_mdx52_vs_mdx23"] == 0)).all()
check(P_, "b", "down/up equal L06 PB_Down/PB_Up", (int((sig & (X < 0)).sum()), int((sig & (X > 0)).sum())) == (NPBD, NPBU))
PLAIN_A = {
    "gene": "Gene", "baseMean": "baseMean", "log2FC_mdx52_vs_mdx23": "log2 fold change, mdx52 against mdx23 (x)", "lfcSE": "Standard error of log2 fold change",
    "Wald_statistic_mdx52_vs_mdx23": "Wald statistic, mdx52 against mdx23", "p_value": "p value", "minus_log10_p": "−log10 p (y)", "padj": "Adjusted p value",
    "significant_padj_below_0.05": "Significant (padj<0.05)", "direction_on_Dp140_loss": "Direction on Dp140 loss", "Dp140_step_gene": "Dp140-step gene",
    "in_cellwise_signature": f"In {NCW}-gene cell-wise signature", "no_padj_below_boundary": "No padj, raw p within the padj<0.05 boundary",
    "animal": "Animal", "genotype": "Genotype", "nuclei_PN_L6_Htr2c": "PN_L6_Htr2c nuclei", "CPM": "CPM", "rank_by_padj": "Rank by padj",
    "mean_CPM_WT": "Mean CPM, WT", "mean_CPM_mdx23": "Mean CPM, mdx23", "mean_CPM_mdx52": "Mean CPM, mdx52", "genotype_order": "Genotype order",
    "PB_Down_module": f"PB Down-{NPBD} module", "PB_Down_module_WT_mean_1": f"PB Down-{NPBD} module, WT mean = 1 (y)", "row": "Row",
    "n_animals": "Animals", "mean_WT_mean_1": "Mean, WT mean = 1", "SD_WT_mean_1": "SD, WT mean = 1", "comparison": "Comparison", "test": "Test",
    "cell_type": "Cell type", "color_group": "Bar color group", "nuclei_total": "Nuclei, total", "min_nuclei_per_animal": "Minimum nuclei per animal",
    "WT_mean_module": "WT mean of the module", "Dp140_loss_step": "Dp140-loss step", "Dp140_loss_step_LOAO_min": "Dp140-loss step, leave-one-animal-out minimum",
    "Dp140_loss_step_LOAO_max": "Dp140-loss step, leave-one-animal-out maximum", "Dp427_only_step": "Dp427-only step",
    "Dp427_only_step_LOAO_min": "Dp427-only step, leave-one-animal-out minimum", "Dp427_only_step_LOAO_max": "Dp427-only step, leave-one-animal-out maximum",
    "LOAO_recomputations": "Leave-one-animal-out recomputations", "nuclei": "Nuclei", "n_first": "n, first group", "n_second": "n, second group",
    "statistic": "Test statistic", "degrees_of_freedom": "Degrees of freedom", "row_type": "Row", "marker": "Marker", "marker_class": "Marker class", "nuclei_with_count": "Nuclei with at least one count",
    "percent_with_count": "Nuclei with at least one count (%)", "subcluster": "Sub-cluster", "contrast": "Contrast", "gene_class": "Gene class",
    "universe_expressed_genes": "Expressed genes in the ranking", "class_genes_expressed": "Expressed genes of the class",
    "mean_Wald_statistic_in_class": "Mean Wald statistic, class", "mean_Wald_statistic_rest": "Mean Wald statistic, other genes",
    "unmatched_shift": "Shift against all other genes", "matched_shift": "Shift against expression-matched genes",
    "matched_one_sided_empirical_p": "One-sided empirical p value, matched", "rank_sum_p": "Rank-sum p value",
    "log2FC_mdx23_vs_mdx52": "log2 fold change, mdx23 vs mdx52", "SFARI_score_1_2": "SFARI Score 1 or 2", "SynGO": "SynGO",
    "GenCC_NDD": "GenCC neurodevelopmental disorder", "G2P": "Gene2Phenotype", "G2P_DD": "Gene2Phenotype DD panel", "resources": "Resources", "combination": "Resource combination",
    "genes": "Genes", "lower_in_mdx52": "Lower in mdx52", "higher_in_mdx52": "Higher in mdx52", "gene_A": "Gene A", "gene_B": "Gene B",
    "STRING_combined_score": "STRING combined score", "component": "Component", "component_size": "Component size", "degree": "Degree",
    "query_genes": "Query genes", "edges_observed": "Edges observed", "edges_expected": "Edges expected", "PPI_enrichment_p": "PPI enrichment p value",
    "genes_with_an_edge": "Genes with an edge", "components": "Components", "largest_component_genes": "Genes in the largest component",
    "genes_without_an_edge": "Genes without an edge",
    "ligand": "Ligand", "receptor": "Receptor", "source_cell_type": "Source cell type", "receiver_cell_type": "Receiver cell type", "pathway": "Pathway",
    "pathway_color_group": "Pathway color group", "prob_WT": "Communication probability, WT", "prob_mdx23": "Communication probability, mdx23",
    "delta_mdx23_vs_WT": "Delta, mdx23 minus WT (x)", "prob_mdx52": "Communication probability, mdx52", "delta_mdx52_vs_WT": "Delta, mdx52 minus WT (y)",
    "Dp140_specificity": "Dp140 specificity", "top15_rank": "Rank among the top 15", "interactions": "Interactions",
    "mean_delta_mdx52_vs_WT": "Mean delta, mdx52 minus WT", "mean_delta_mdx23_vs_WT": "Mean delta, mdx23 minus WT",
    "difference_mdx52_minus_mdx23": "Difference, mdx52 minus mdx23", "subset": "Subset", "rows_in_receiver_table": "Rows in the receiver table",
    "scored_mdx23": "Rows scored, mdx23", "scored_mdx52": "Rows scored, mdx52", "scored_in_both": "Rows scored in both",
    "Dp140_specificity_of_means": "Dp140 specificity of the means", "ligand_receptor_pairs": "Ligand-receptor pairs", "rank": "Rank",
    "interactions_scored_in_both": "Interactions scored in both contrasts", "ligand_in_signature": f"Ligand in {NCW}-gene signature",
    "receptor_in_signature": f"Receptor in {NCW}-gene signature", "rank_by_specificity": "Rank by Dp140 specificity",
    "signed_difference": "Signed difference", "distinct_ligands": "Distinct ligands", "distinct_receptors": "Distinct receptors",
    "rank_by_signed_difference": "Rank by signed difference", "ligand_receptor_pair": "Ligand-receptor pair", "pairs": "Pairs",
    "source_cell_types": "Source cell types", "interactions_in_table": "Interactions in the table", "color_scale_limit": "Color-scale limit",
    "regulon": "Regulon", "row_order": "Row order", "AUCell_activity": "AUCell activity", "row_z_score": "Row z score",
    "predicted_targets": "Predicted targets", "targets_in_PB_genes": f"Targets among the {NPB} genes", "mean_AUCell_WT": "Mean AUCell, WT",
    "mean_AUCell_mdx23": "Mean AUCell, mdx23", "mean_AUCell_mdx52": "Mean AUCell, mdx52", "Cohens_d_mdx23_vs_mdx52": "Cohen's d, mdx23 vs mdx52",
    "limma_logFC_mdx23_vs_mdx52": "limma logFC, mdx23 vs mdx52", "moderated_t": "Moderated t", "empirical_Bayes_p": "Empirical Bayes p value",
    "BH_q_192_regulons": "BH q value (192 regulons)", "direction_at_Dp140_loss": "Direction at Dp140 loss",
    "mdx52_lowest_group_mean": "mdx52 has the lowest group mean", "strict_WT_gt_mdx23_gt_mdx52": "Strict WT > mdx23 > mdx52",
    "transcription_factor": "Transcription factor", "TF_predicted_targets": "Predicted targets of the regulon, transcription factor counted", "target": "Target",
    "target_SFARI_score_1_2": "Target SFARI Score 1 or 2", "target_direction_on_Dp140_loss": "Target direction on Dp140 loss",
    "Hivep2_regulon_AUCell": "Hivep2 regulon AUCell", "group_mean_AUCell": "Group mean AUCell", "Cohens_d": "Cohen's d", "p_value_": "p value",
}


def ablock(part, label, title, df, defs, sources):
    """A block of the v3/build_source_data_a.py style: internal names, renamed to the plain names when written."""
    assert set(df.columns) == set(defs) and list(df.columns) == [c for c in df.columns], (part, label)
    defs = {c: defs[c] for c in df.columns}
    fmts = {}
    for c in df.columns:
        fmts[PLAIN_A[c]] = c   # the internal name sets the number format (v3 rule)
    block(part, label, title, renamed(df, PLAIN_A), {PLAIN_A[c]: d for c, d in defs.items()}, sources, "a", fmts)


ablock(P_, "b", "Fig. 3b. One row per gene: per-animal pseudo-bulk DESeq2 in PN_L6_Htr2c, log2 fold change and Wald statistic of mdx52 against mdx23 (x-axis direction; signs of the DESeq2 mdx23-vs-mdx52 contrast reversed)", d3b,
       {"gene": "mouse gene symbol", "baseMean": "DESeq2 mean normalized count", "log2FC_mdx52_vs_mdx23": "x-axis: log2 fold change of mdx52 against mdx23 (negated DESeq2 log2FoldChange of mdx23 vs mdx52)",
        "lfcSE": "standard error of the log2 fold change", "Wald_statistic_mdx52_vs_mdx23": "Wald statistic of mdx52 against mdx23 (negated DESeq2 stat of mdx23 vs mdx52; negative = lower in mdx52, as the log2 fold change)",
        "p_value": "DESeq2 Wald p", "minus_log10_p": "y-axis", "padj": "Benjamini–Hochberg adjusted p (empty: removed by independent filtering)",
        "significant_padj_below_0.05": "1 = padj < 0.05 (colored)", "direction_on_Dp140_loss": "down (orange) or up (green) in mdx52 for significant genes",
        "Dp140_step_gene": "1 = Dp140-step gene (significant in mdx52 vs WT and in the direct contrast, not in mdx23 vs WT; diamond)",
        "in_cellwise_signature": f"1 = in the {NCW}-gene cell-wise signature (darker gray when not significant here)",
        "no_padj_below_boundary": "1 = no padj and raw p at or below the padj < 0.05 boundary (open circle)"}, [PB, F3, STEP])
print(f"S19 volcano: {int(sig.sum())} at padj<0.05, step {int(d3b.Dp140_step_gene.sum())}, no padj {int(noadj.sum())}, cell-wise only "
      f"{int((~sig & pb.gene.isin(CW) & X.notna() & (-np.log10(praw)).notna()).sum())}")

cpm = pd.read_csv(CPM)
order12 = [g.strip() for g in open(TOP) if g.strip()]
tiers = tr.set_index("gene")
check(P_, "c", "12 genes, 12 animals each", len(order12) == 12 and set(cpm.gene) == set(order12) and (cpm.groupby("gene").size() == 12).all())
cpm["gi"] = cpm.gene.map({g: i for i, g in enumerate(order12)}); cpm["ci"] = cpm.Condition.map({"WT": 0, "mdx23": 1, "mdx52": 2})
cpm = cpm.sort_values(["gi", "ci", "Sample"])
d3c = pd.DataFrame({"gene": cpm.gene.astype(str), "animal": cpm.Sample, "genotype": cpm.Condition, "nuclei_PN_L6_Htr2c": cpm.n_cells, "CPM": cpm.cpm})
gm = cpm.groupby(["gene", "Condition"]).cpm.mean().unstack()
rows3c = []
for g in order12:
    m = gm.loc[g]
    pat = ("mdx23 below both" if m["mdx23"] < min(m["WT"], m["mdx52"]) else "mdx23 above both" if m["mdx23"] > max(m["WT"], m["mdx52"])
           else "WT > mdx23 > mdx52" if m["WT"] > m["mdx23"] > m["mdx52"] else "WT < mdx23 < mdx52" if m["WT"] < m["mdx23"] < m["mdx52"] else "other")
    rows3c.append(dict(gene=g, rank_by_padj=order12.index(g) + 1, padj=float(tiers.loc[g.upper(), "PB_padj"]),
                       Dp140_step_gene=int(g in step), mean_CPM_WT=m["WT"], mean_CPM_mdx23=m["mdx23"], mean_CPM_mdx52=m["mdx52"], genotype_order=pat))
g3c = pd.DataFrame(rows3c)
_pq = [float(tiers.loc[g.upper(), "PB_padj"]) for g in order12]
_thr = sorted(tr.PB_padj)[11]
check(P_, "c", "the 12 genes (L06 PB_top12, in file order) have the 12 smallest PB padj of pb_tiers.csv, in non-decreasing order (ties in padj keep the L06 order)",
      _pq == sorted(_pq) and max(_pq) <= _thr and int((tr.PB_padj < max(_pq)).sum()) < 12, _pq)
ablock(P_, "c", "Fig. 3c. One row per gene and animal: per-animal pseudo-bulk CPM in PN_L6_Htr2c (points)", d3c,   # R24 second pass (W-B-06): per-animal, as the legends
       {"gene": "gene (panel)", "animal": "animal id", "genotype": "WT, mdx23 or mdx52", "nuclei_PN_L6_Htr2c": "PN_L6_Htr2c nuclei of the animal",
        "CPM": "pseudo-bulk counts per million of the animal (point)"}, [CPM, TOP])
ablock(P_, "c", "Fig. 3c (continued). Group means (bars) and genotype order per gene", g3c,
       {"gene": "gene", "rank_by_padj": "rank by padj in the direct contrast", "padj": "DESeq2 padj, direct contrast", "Dp140_step_gene": "1 = Dp140-step gene",
        "mean_CPM_WT": "mean CPM, WT (bar)", "mean_CPM_mdx23": "mean CPM, mdx23 (bar)", "mean_CPM_mdx52": "mean CPM, mdx52 (bar)",
        "genotype_order": "ordering of the three group means"}, [CPM, TOP, TIERS, STEP])
print("S19 top-12:", order12)

PBD = DS.mod("PB_Down31")
agg = pd.read_csv(MOD)
pn = agg[agg.celltype == "PN_L6_Htr2c"].copy()
check(P_, "d", f"PN_L6_Htr2c nuclei over the 12 animals = {N_PN} (dr_manifest.json)", int(pn.n_cells.sum()) == N_PN and len(pn) == 12, int(pn.n_cells.sum()))
kWT = pn.loc[pn.Condition == "WT", PBD].mean()
pn["ci"] = pn.Condition.map({"WT": 0, "mdx23": 1, "mdx52": 2}); pn = pn.sort_values(["ci", "Sample"])
d3d = pd.DataFrame({"animal": pn.Sample, "genotype": pn.Condition, "nuclei_PN_L6_Htr2c": pn.n_cells, "PB_Down_module": pn[PBD], "PB_Down_module_WT_mean_1": pn[PBD] / kWT})
v = {c: pn.loc[pn.Condition == c, PBD].values for c in ["WT", "mdx23", "mdx52"]}
# R22 (2026-12-09, R-L6-06, R-L10-09): test statistic and degrees of freedom (Kruskal-Wallis H with groups minus one; Welch t with the
# Welch-Satterthwaite degrees of freedom) next to each p
_kw = stats.kruskal(v["WT"], v["mdx23"], v["mdx52"])
rows3d = [dict(row="group mean", genotype=c, n_animals=len(v[c]), mean_WT_mean_1=v[c].mean() / kWT, SD_WT_mean_1=v[c].std(ddof=1) / kWT,
               comparison="", test="", statistic=np.nan, degrees_of_freedom=np.nan, p_value=np.nan) for c in ["WT", "mdx23", "mdx52"]]
rows3d.append(dict(row="test", genotype="", n_animals=12, mean_WT_mean_1=np.nan, SD_WT_mean_1=np.nan, comparison="WT, mdx23, mdx52",
                   test="Kruskal–Wallis", statistic=float(_kw.statistic), degrees_of_freedom=2.0, p_value=float(_kw.pvalue)))
for a_, b_ in [("mdx23", "mdx52"), ("WT", "mdx52"), ("WT", "mdx23")]:
    _wt = stats.ttest_ind(v[a_], v[b_], equal_var=False)
    rows3d.append(dict(row="test", genotype="", n_animals=8, mean_WT_mean_1=np.nan, SD_WT_mean_1=np.nan, comparison=f"{a_} vs {b_}",
                       test="two-sided Welch t", statistic=float(_wt.statistic), degrees_of_freedom=float(_wt.df), p_value=float(_wt.pvalue)))
    rows3d.append(dict(row="test", genotype="", n_animals=8, mean_WT_mean_1=np.nan, SD_WT_mean_1=np.nan, comparison=f"{a_} vs {b_}",
                       test="exact permutation (all 70 relabelings, two-sided, difference of means)", statistic=np.nan, degrees_of_freedom=np.nan, p_value=exact_perm_p(v[a_], v[b_])))
s3d = pd.DataFrame(rows3d)
ce = pd.read_csv(CTSTEP).set_index("celltype")
check(P_, "d", "Welch p mdx23 vs mdx52 equals celltype_step_effects.csv (PN_L6_Htr2c)", close(s3d[(s3d.comparison == "mdx23 vs mdx52") & s3d.test.str.startswith("two-sided")].p_value.iloc[0], ce.loc["PN_L6_Htr2c", f"{PBD}_welch_p"], 1e-9))
ablock(P_, "d", f"Fig. 3d. One row per animal: PB Down-{NPBD} module in PN_L6_Htr2c (points)", d3d,
       {"animal": "animal id", "genotype": "genotype", "nuclei_PN_L6_Htr2c": "PN_L6_Htr2c nuclei of the animal",
        "PB_Down_module": f"animal mean of the module (mean log-normalized expression of the {NPBD} genes)", "PB_Down_module_WT_mean_1": "y-axis: module divided by the WT group mean"}, [MOD])
ablock(P_, "d", "Fig. 3d (continued). Group means (lines) and tests", s3d.rename(columns={"p_value": "p_value"}),
       {"row": "group mean or test", "genotype": "genotype of the group mean", "n_animals": "animals in the group or comparison",
        "mean_WT_mean_1": "group mean, WT mean = 1", "SD_WT_mean_1": "standard deviation, WT mean = 1", "comparison": "groups compared", "test": "test",
        "statistic": "Kruskal-Wallis H or Welch t (empty for the permutation test)", "degrees_of_freedom": "groups minus one (Kruskal-Wallis) or Welch-Satterthwaite (Welch t)", "p_value": "p"}, [MOD])
print("S19 C (Down per animal): " + ", ".join(f"{r.comparison} {r.test[:12]} p={r.p_value:.3g}" for r in s3d[s3d.row == "test"].itertuples()),
      "| mdx52 mean", round(float(s3d.loc[2, "mean_WT_mean_1"]), 3))

ok_ = agg.groupby("celltype").n_cells.min()
cts = [c for c in ok_.index if ok_[c] >= 20 and agg[agg.celltype == c].Sample.nunique() == 12]
rows3e, pa3e = [], []
for c in cts:
    s = agg[agg.celltype == c]; mm = s.groupby("Condition")[PBD].mean(); k_ = mm["WT"]
    st140 = (mm["mdx23"] - mm["mdx52"]) / k_; st427 = (mm["WT"] - mm["mdx23"]) / k_
    lo = []
    for a_ in s.Sample.unique():
        m_ = s[s.Sample != a_].groupby("Condition")[PBD].mean()
        lo.append(((m_["mdx23"] - m_["mdx52"]) / m_["WT"], (m_["WT"] - m_["mdx23"]) / m_["WT"]))
    lo = np.array(lo)
    grp = "PN_L6_Htr2c" if c == "PN_L6_Htr2c" else ("other excitatory projection neuron" if c.startswith("PN") else ("interneuron" if c.startswith("IN") else "glia and endothelium"))
    rows3e.append(dict(cell_type=c, color_group=grp, nuclei_total=int(s.n_cells.sum()), min_nuclei_per_animal=int(s.n_cells.min()), WT_mean_module=k_,
                       Dp140_loss_step=st140, Dp140_loss_step_LOAO_min=lo[:, 0].min(), Dp140_loss_step_LOAO_max=lo[:, 0].max(),
                       Dp427_only_step=st427, Dp427_only_step_LOAO_min=lo[:, 1].min(), Dp427_only_step_LOAO_max=lo[:, 1].max(), LOAO_recomputations=len(lo)))
    for r_ in s.itertuples():
        pa3e.append(dict(cell_type=c, animal=r_.Sample, genotype=r_.Condition, nuclei=int(r_.n_cells), PB_Down_module=getattr(r_, PBD), PB_Down_module_WT_mean_1=getattr(r_, PBD) / k_))
d3e = pd.DataFrame(rows3e).sort_values("Dp140_loss_step", ascending=False)
e3pa = pd.DataFrame(pa3e); e3pa["o"] = e3pa.cell_type.map({c: i for i, c in enumerate(d3e.cell_type)}); e3pa["g"] = e3pa.genotype.map({"WT": 0, "mdx23": 1, "mdx52": 2})
e3pa = e3pa.sort_values(["o", "g", "animal"]).drop(columns=["o", "g"])
exc = d3e[d3e.cell_type.str.startswith("PN")]; glia = d3e[d3e.cell_type.isin(["Astrocyte", "Microglia", "ODC", "OPC"])]
mw = stats.mannwhitneyu(exc.Dp140_loss_step, glia.Dp140_loss_step, alternative="two-sided")
t3e = pd.DataFrame([dict(comparison="Dp140-loss step, excitatory projection-neuron types vs glial types (Astrocyte, Microglia, ODC, OPC)",
                         test="two-sided Mann–Whitney U", n_first=len(exc), n_second=len(glia), statistic=float(mw.statistic), p_value=float(mw.pvalue))])
check(P_, "e", "steps equal celltype_step_effects.csv", np.allclose(d3e.set_index("cell_type").Dp140_loss_step, ce.loc[d3e.cell_type, f"{PBD}_step140"])
      and np.allclose(d3e.set_index("cell_type").Dp427_only_step, ce.loc[d3e.cell_type, f"{PBD}_step427"]))
ablock(P_, "e", f"Fig. 3e. One row per cell type: Dp140-loss and Dp427-only steps of the PB Down-{NPBD} module, with leave-one-animal-out ranges", d3e,
       {"cell_type": "mPFC cell type with ≥ 20 nuclei in every animal", "color_group": "bar color group", "nuclei_total": "nuclei over the 12 animals",
        "min_nuclei_per_animal": "smallest per-animal nucleus count", "WT_mean_module": "WT group mean of the per-animal module (normalizer)",
        "Dp140_loss_step": "filled bar: (mdx23 mean - mdx52 mean) / WT mean", "Dp140_loss_step_LOAO_min": "whisker: minimum over the leave-one-animal-out recomputations",
        "Dp140_loss_step_LOAO_max": "whisker: maximum over the leave-one-animal-out recomputations", "Dp427_only_step": "hatched bar: (WT mean - mdx23 mean) / WT mean",
        "Dp427_only_step_LOAO_min": "whisker minimum, Dp427-only step", "Dp427_only_step_LOAO_max": "whisker maximum, Dp427-only step",
        "LOAO_recomputations": "number of leave-one-animal-out recomputations"}, [MOD, CTSTEP])
e3pa = e3pa.rename(columns={"PB_Down_module": "PB_Down_module", "PB_Down_module_WT_mean_1": "PB_Down_module_WT_mean_1"})
ablock(P_, "e", "Fig. 3e (continued). Per-animal module means per cell type", e3pa,
       {"cell_type": "cell type", "animal": "animal id", "genotype": "genotype", "nuclei": "nuclei of the type in the animal",
        "PB_Down_module": "animal mean of the module in the type", "PB_Down_module_WT_mean_1": "module divided by the type's WT group mean"}, [MOD])
ablock(P_, "e", "Fig. 3e (continued). Test", t3e,
       {"comparison": "what is compared", "test": "test", "n_first": "excitatory types", "n_second": "glial types", "statistic": "U", "p_value": "p"}, [MOD])
print(f"S19 D: {len(d3e)} cell types; PN_L6_Htr2c step {d3e.set_index('cell_type').loc['PN_L6_Htr2c', 'Dp140_loss_step']:.3f}; MW p {mw.pvalue:.3g}")

# ================================================================================================
# v3 Fig. 4a -> Fig. 3C (marker detection per sub-cluster)
# ================================================================================================
P_ = "Fig4"
ex = pd.read_csv(EX); ref = pd.read_csv(REFC).set_index("cell_type")
SUBS = sorted(ex.subcluster.unique())
GEN4 = [("Htr2c", "Htr2c"), ("Tshz2", "NP"), ("Cpne7", "NP"), ("Etv1", "NP"), ("Rorb", "IT"), ("Satb2", "IT"), ("Fezf2", "ET/PT"), ("Bcl11b", "ET/PT"),
        ("Crym", "ET/PT"), ("Syt6", "CT"), ("Foxp2", "CT")]
check(P_, "a", f"PN_L6_Htr2c nuclei of the marker table = {N_PN}", len(ex) == N_PN, len(ex))
rows4a = []
for s in SUBS:
    e = ex[ex.subcluster == s]
    for g, c in GEN4:
        rows4a.append(dict(row=f"sc{s}", nuclei=len(e), marker=g, marker_class=c, nuclei_with_count=int((e[g] > 0).sum()), percent_with_count=100 * (e[g] > 0).mean()))
for g, c in GEN4:
    rows4a.append(dict(row="PN_L6_CT (whole dataset)", nuclei=int(ref.loc["PN_L6_CT", "n_cells"]), marker=g, marker_class=c,
                       nuclei_with_count=int(round(ref.loc["PN_L6_CT", g] * ref.loc["PN_L6_CT", "n_cells"])), percent_with_count=100 * ref.loc["PN_L6_CT", g]))
d4a = pd.DataFrame(rows4a)
check(P_, "a", "PN_L6_CT nuclei of the reference table equal dr_manifest.json", int(ref.loc["PN_L6_CT", "n_cells"]) == DR.expected_n("PN_L6_CT"))
pmk = pd.read_csv(PM)
lab = pmk.set_index("cell").subcluster
check(P_, "a", "sub-cluster labels of the marker table equal those of the markers-modules table (Fig. 3B)", (ex.set_index("cell").subcluster == lab.loc[ex.cell].values).all())
ablock(P_, "a", "Fig. 4a. Percentage of nuclei with at least one count of each marker, per PN_L6_Htr2c sub-cluster and in PN_L6_CT", d4a.rename(columns={"row": "row"}),
       {"row": "sub-cluster of PN_L6_Htr2c, or the PN_L6_CT reference row", "nuclei": "nuclei in the row (n in the row label)", "marker": "marker gene (column)",
        "marker_class": "reference subclass the marker stands for", "nuclei_with_count": "nuclei with at least one count", "percent_with_count": "cell value, 100 x fraction"}, [EX, REFC, PM])
A4 = d4a.set_index(["row", "marker"]).percent_with_count
print("Fig 3C: " + "; ".join(f"sc{s} n={int((ex.subcluster == s).sum())} Htr2c {A4[(f'sc{s}', 'Htr2c')]:.0f} Tshz2 {A4[(f'sc{s}', 'Tshz2')]:.0f} Rorb {A4[(f'sc{s}', 'Rorb')]:.0f}" for s in SUBS))

# ================================================================================================
# v3 Fig. 5 -> Supplementary Fig. 20A-C (per-animal pseudo-bulk class tests, PB-set membership and STRING)
# ================================================================================================
P_ = "Fig5"
ct5 = pd.read_csv(CT, sep="\t"); ct5 = ct5[ct5["mode"] == "strict_keepU"].copy()
SETLAB = {"SFARI": "SFARI Score 1+2", "SynGO": "SynGO", "SynGO_post_only": "SynGO postsynaptic-only", "GENCC": "GenCC neurodevelopmental disorder"}
CONLAB = {"mdx23_vs_WT (DP427 loss)": "mdx23 vs WT (Dp427 loss)", "mdx52_vs_WT (DP427+DP140 loss)": "mdx52 vs WT (Dp427 + Dp140 loss)",
          "mdx23_vs_mdx52 (DP140 step)": "mdx23 vs mdx52 (Dp140-loss step)"}
ct5 = ct5[ct5.set.isin(SETLAB)]
ct5["ci"] = ct5.contrast.map({k: i for i, k in enumerate(CONLAB)}); ct5["si"] = ct5.set.map({k: i for i, k in enumerate(SETLAB)})
ct5 = ct5.sort_values(["ci", "si"])
check(P_, "a", "12 rows (4 classes x 3 contrasts), universe equals the expressed universe of the mirror", len(ct5) == 12 and (ct5.universe == len(DS.universe5())).all(), ct5.universe.unique())
d5a = pd.DataFrame({"contrast": ct5.contrast.map(CONLAB), "gene_class": ct5.set.map(SETLAB), "universe_expressed_genes": ct5.universe,
                    "class_genes_expressed": ct5.n_in, "mean_Wald_statistic_in_class": ct5.mean_stat_in, "mean_Wald_statistic_rest": ct5.mean_stat_out,
                    "unmatched_shift": ct5.mean_stat_in - ct5.mean_stat_out, "matched_shift": ct5.matched_shift,
                    "matched_one_sided_empirical_p": ct5.matched_p, "rank_sum_p": ct5.ranksum_p})
ablock(P_, "a", "Fig. 5a. Class-level shift of curated gene classes on the per-animal pseudo-bulk rankings of the three contrasts", d5a,
       {"contrast": "genotype contrast (ranking)", "gene_class": "curated class", "universe_expressed_genes": "expressed genes in the ranking",
        "class_genes_expressed": "expressed genes of the class", "mean_Wald_statistic_in_class": "mean DESeq2 Wald statistic of the class (positive = lower in the genotype lacking more isoforms)",
        "mean_Wald_statistic_rest": "mean Wald statistic of the other expressed genes", "unmatched_shift": "right panel: class mean minus rest",
        "matched_shift": "left panel bar: class mean minus the mean of expression-matched random genes", "matched_one_sided_empirical_p": "label: one-sided empirical p (20,000 draws)",
        "rank_sum_p": "Wilcoxon rank-sum p of class against rest (not drawn)"}, [CT])

# stage 3 (2026-10-22, review record stage3_supp_data_final): membership as in the redrawn panel S20B and in Figure 5B, by the g9 rule
# of LB1 (analysis_g9_memberships.py): SFARI Score 1+2, SynGO, GenCC (neurodevelopmental titles) and the Gene2Phenotype
# developmental-disorder (DD) panel, matched on the HGNC ID of the MGI strict one-to-one human ortholog (orthology_map.tsv of the
# mirror, hgnc_sets() of the retargeted analysis_01_reference_sets.py). Was: uppercase symbols and Gene2Phenotype all panels.
sys.path.insert(0, DR.script_dir("06_gene_sets_genetics/mgi_strict_orthology"))
from analysis_01_reference_sets import hgnc_sets as _hgnc_sets   # noqa: E402
_HS = _hgnc_sets()
_om5 = pd.read_csv(ORTHO_MAP, sep="\t", dtype=str, keep_default_na=False).set_index("gene")
_hk5 = {G: (_om5.at[g, "strict_human_hgnc"] if g in _om5.index else "") for G, g in s2g.items()}
_mem5 = lambda key: {G for G, h in _hk5.items() if h and h in _HS[key]}
SFARI, SYNGO, GENCC, G2P, G2P_ALL = _mem5("SFARI"), _mem5("SynGO"), _mem5("GENCC"), _mem5("G2P_DD"), _mem5("G2P_all")
_g9 = pd.read_csv(M("2026-09-29_cellwise_primary/results/LB1/g9_membership_136.tsv"), sep="\t", dtype=str, keep_default_na=False).set_index("gene")
_sh5 = [s2g[G] for G in tr.gene if s2g[G] in _g9.index]
for _S, _c in ((SFARI, "SFARI"), (SYNGO, "SynGO"), (GENCC, "GENCC"), (G2P, "G2P_DD"), (G2P_ALL, "G2P_all")):
    check(P_, "b", f"{_c} membership of the PB genes shared with the cell-wise set = g9_membership_136.tsv", [g.upper() in _S for g in _sh5] == [_g9.at[g, _c] == "True" for g in _sh5], len(_sh5))
_cp5 = pd.read_csv(M(f"{MGIR}/composition_50.tsv"), sep="\t").set_index("mode").loc["strict_keepU"]
check(P_, "b", "PB-set counts of SFARI, SynGO, GenCC, G2P all panels = composition_50.tsv strict_keepU",
      [sum(G in _S for G in tr.gene) for _S in (SFARI, SYNGO, GENCC, G2P_ALL)] == [int(_cp5[c]) for c in ("SFARI_n", "SynGO_n", "GENCC_n", "G2P_all_n")])
rows5b = []
for r_ in tr.itertuples():
    G_ = r_.gene
    mem = [n for n, S_ in [("SFARI", SFARI), ("SynGO", SYNGO), ("GenCC", GENCC), ("G2P DD", G2P)] if G_ in S_]
    rows5b.append(dict(gene=s2g[G_], direction_on_Dp140_loss="lower in mdx52" if r_.PB_log2FC_mdx23_vs_mdx52 > 0 else "higher in mdx52",
                       log2FC_mdx23_vs_mdx52=r_.PB_log2FC_mdx23_vs_mdx52, padj=r_.PB_padj, SFARI_score_1_2=int("SFARI" in mem), SynGO=int("SynGO" in mem),
                       GenCC_NDD=int("GenCC" in mem), G2P_DD=int("G2P DD" in mem), resources=len(mem), combination=" + ".join(mem)))
d5b = pd.DataFrame(rows5b).sort_values(["resources", "combination", "gene"], ascending=[False, True, True])
combo = d5b[d5b.resources > 0].groupby("combination").agg(genes=("gene", "size"), lower_in_mdx52=("direction_on_Dp140_loss", lambda s: int((s == "lower in mdx52").sum())),
                                                           resources=("resources", "first")).reset_index()
combo["higher_in_mdx52"] = combo.genes - combo.lower_in_mdx52
combo = combo.sort_values(["resources", "genes"], ascending=[False, False])[["combination", "resources", "genes", "lower_in_mdx52", "higher_in_mdx52"]]
check(P_, "b", "lower/higher in mdx52 equal L06 PB_Down/PB_Up", ((d5b.direction_on_Dp140_loss == "lower in mdx52").sum(), (d5b.direction_on_Dp140_loss == "higher in mdx52").sum()) == (NPBD, NPBU))
_SRC5B = [TIERS, PB, ORTHO_MAP, HGNC_TXT, SF_F, SY_F, GC_F, G2_F]   # stage 3: the inputs of the redrawn panel S20B (its sidecar)
ablock(P_, "b", f"Fig. 5b. One row per pseudo-bulk gene ({NPB}): membership in SFARI Score 1+2, SynGO, GenCC and the Gene2Phenotype developmental-disorder (DD) panel (MGI strict one-to-one ortholog), and direction", d5b,
       {"gene": "mouse gene symbol", "direction_on_Dp140_loss": "lower (orange) or higher (green) in mdx52", "log2FC_mdx23_vs_mdx52": "DESeq2 log2 fold change, mdx23 vs mdx52 (positive = lower in mdx52)",
        "padj": "DESeq2 padj, direct contrast", "SFARI_score_1_2": "1 = SFARI gene score 1 or 2", "SynGO": "1 = SynGO gene", "GenCC_NDD": "1 = GenCC neurodevelopmental-disorder gene",
        "G2P_DD": "1 = gene of the Gene2Phenotype developmental-disorder (DD) panel", "resources": "number of resources holding the gene", "combination": "resource combination (column of the panel)"}, _SRC5B)
ablock(P_, "b", "Fig. 5b (continued). One row per resource combination (bars)", combo,
       {"combination": "resource combination (filled dots)", "resources": "number of resources", "genes": "bar height", "lower_in_mdx52": "orange part of the bar",
        "higher_in_mdx52": "green part of the bar"}, _SRC5B)
print(f"S20B: {int((d5b.resources > 0).sum())} of {NPB} annotated, {len(combo)} combinations; SFARI {d5b.SFARI_score_1_2.sum()} SynGO {d5b.SynGO.sum()} GenCC {d5b.GenCC_NDD.sum()} G2P DD {d5b.G2P_DD.sum()} (G2P all panels {sum(G in G2P_ALL for G in tr.gene)}); all four {' '.join(d5b[d5b.resources == 4].gene)}")

import networkx as nx
api = json.load(open(APIJ)); ppi = api["PB"]["ppi_enrichment"]
check(P_, "c", "STRING query of the mirror holds the PB set", api["PB"]["n_query"] == NPB and set(api["PB"]["mapping"]) == PB_ALL)
ed = pd.read_csv(PBEDGES, sep="\t")
Gn = nx.Graph(); erow = []
for e_ in ed.itertuples():
    if float(e_.combined_score) >= 0.4:
        Gn.add_edge(e_.gene_A, e_.gene_B)
        erow.append(dict(gene_A=e_.gene_A, gene_B=e_.gene_B, STRING_combined_score=float(e_.combined_score)))
d5c = pd.DataFrame(erow).sort_values(["STRING_combined_score", "gene_A"], ascending=[False, True])
comps = sorted(nx.connected_components(Gn), key=len, reverse=True)
dirmap = {r_["gene"]: r_["direction_on_Dp140_loss"] for r_ in rows5b}
n5c = pd.DataFrame([dict(gene=g, component=ci_, component_size=len(cset), degree=int(Gn.degree(g)), direction_on_Dp140_loss=dirmap.get(g, ""))
                    for ci_, cset in enumerate(comps, start=1) for g in sorted(cset)])
p5c = pd.DataFrame([dict(query_genes=int(api["PB"]["n_query"]), edges_observed=int(ppi["number_of_edges"]), edges_expected=float(ppi["expected_number_of_edges"]),
                         PPI_enrichment_p=float(ppi["p_value"]), genes_with_an_edge=Gn.number_of_nodes(), components=len(comps), largest_component_genes=len(comps[0]),
                         genes_without_an_edge=int(api["PB"]["n_query"]) - Gn.number_of_nodes())])
check(P_, "c", "edges at score >= 0.4 equal the STRING network edges of the query", len(d5c) == int(api["PB"]["n_edges_network"]) == int(ppi["number_of_edges"]), (len(d5c), api["PB"]["n_edges_network"], ppi["number_of_edges"]))
ablock(P_, "c", f"Fig. 5c. One row per STRING edge among the {NPB} pseudo-bulk genes (combined score ≥ 0.4)", d5c,
       {"gene_A": "first gene", "gene_B": "second gene", "STRING_combined_score": "STRING v12 combined score (the query of the mirror records no channel scores)"}, [PBEDGES, APIJ])
ablock(P_, "c", "Fig. 5c (continued). One row per drawn node", n5c,
       {"gene": "gene (node)", "component": "connected component, by size", "component_size": "genes in the component", "degree": "node degree (node size)",
        "direction_on_Dp140_loss": "node color"}, [PBEDGES, TIERS])
ablock(P_, "c", "Fig. 5c (continued). STRING PPI enrichment", p5c,
       {"query_genes": "genes queried", "edges_observed": "edges at combined score ≥ 0.4", "edges_expected": "expected edges on STRING's proteome background",
        "PPI_enrichment_p": "STRING PPI enrichment p", "genes_with_an_edge": "genes drawn", "components": "connected components", "largest_component_genes": "genes in the largest component",
        "genes_without_an_edge": "genes not drawn"}, [APIJ])
print(f"S20C: {len(d5c)} edges, expected {float(ppi['expected_number_of_edges']):.2g}, p {float(ppi['p_value']):.2g}, largest component {len(comps[0])}")

# ================================================================================================
# v3 Fig. 6 -> Fig. 6A-C (CellChat receiver table of the mirror, M11)
# ================================================================================================
P_ = "Fig6"
cc = pd.read_csv(CC)
check(P_, "a", "receiver of every row is PN_L6_Htr2c", (cc.target == "PN_L6_Htr2c").all())
jt = cc.dropna(subset=["delta52", "delta23"]).copy()
jt["spec"] = jt.delta52.abs() - jt.delta23.abs()
PATH6 = ["CADM", "GABA-B", "Glutamate", "CNTN", "ADGRL", "EPHA", "NCAM", "GABA-A"]   # colored pathways of the R17 panel copy (_F5A_cellchat_receiver.py)
d6a = pd.DataFrame({"ligand": jt.ligand, "receptor": jt.receptor, "source_cell_type": jt.source, "receiver_cell_type": jt.target, "pathway": jt.pathway_name,
                    "pathway_color_group": np.where(jt.pathway_name.isin(PATH6), jt.pathway_name, np.where(jt.pathway_name == "NRXN", "NRXN (star)", "other")),
                    "prob_WT": jt.x23_WT, "prob_mdx23": jt.x23_mdx23, "delta_mdx23_vs_WT": jt.delta23, "prob_mdx52": jt.x52_mdx52,
                    "delta_mdx52_vs_WT": jt.delta52, "Dp140_specificity": jt.spec})   # R22 (R-L2-15): the top-15 rank column of an earlier right-hand panel dropped (panel b ranks pairs)
check(P_, "a", "WT probability identical in the two contrasts", (jt.x23_WT.fillna(-1) == jt.x52_WT.fillna(-1)).all())
check(P_, "a", "deltas equal the probability differences", np.allclose(jt.x23_mdx23 - jt.x23_WT, jt.delta23) and np.allclose(jt.x52_mdx52 - jt.x52_WT, jt.delta52))
ablock(P_, "a", "Fig. 6a. One row per interaction onto PN_L6_Htr2c scored in both contrasts (scatter)", d6a,
       {"ligand": "ligand", "receptor": "receptor", "source_cell_type": "sending cell type", "receiver_cell_type": "receiving cell type",
        "pathway": "CellChatDB pathway", "pathway_color_group": "color and shape in the scatter (eight pathways, NRXN starred, other gray)",
        "prob_WT": "CellChat communication probability, WT", "prob_mdx23": "communication probability, mdx23", "delta_mdx23_vs_WT": "x-axis: mdx23 minus WT",
        "prob_mdx52": "communication probability, mdx52", "delta_mdx52_vs_WT": "y-axis: mdx52 minus WT",
        "Dp140_specificity": "|delta mdx52| - |delta mdx23| (not drawn)"}, [CC])
fl = jt[(jt.ligand == "Flrt2") & jt.receptor.str.startswith("Adgrl")]
d6fl = pd.DataFrame({"ligand": fl.ligand, "receptor": fl.receptor, "source_cell_type": fl.source, "pathway": fl.pathway_name,
                     "delta_mdx23_vs_WT": fl.delta23, "delta_mdx52_vs_WT": fl.delta52})
ablock(P_, "a", f"Fig. 6a (continued). The {len(fl)} Flrt2 → Adgrl interactions among the {len(jt)}", d6fl,
       {"ligand": "ligand", "receptor": "receptor", "source_cell_type": "sending cell type", "pathway": "CellChatDB pathway",
        "delta_mdx23_vs_WT": "mdx23 minus WT", "delta_mdx52_vs_WT": "mdx52 minus WT"}, [CC])
d6fs = pd.DataFrame([dict(interactions=len(fl), mean_delta_mdx52_vs_WT=fl.delta52.mean(), mean_delta_mdx23_vs_WT=fl.delta23.mean(),
                          difference_mdx52_minus_mdx23=fl.delta52.mean() - fl.delta23.mean())])
_um = lambda x: f"{x:.4f}".replace("-", "−")
ablock(P_, "a", f"Fig. 6a (continued). Flrt2 → Adgrl (pathway ADGRL): mean delta over the {len(fl)} interactions (mdx52 {_um(fl.delta52.mean())}, mdx23 {_um(fl.delta23.mean())}, difference {_um(fl.delta52.mean() - fl.delta23.mean())})", d6fs,
       {"interactions": "Flrt2 → Adgrl interactions scored in both contrasts", "mean_delta_mdx52_vs_WT": "mean delta, mdx52", "mean_delta_mdx23_vs_WT": "mean delta, mdx23",
        "difference_mdx52_minus_mdx23": "mean delta mdx52 minus mean delta mdx23"}, [CC])
subsets = [("NRXN pathway", cc.pathway_name == "NRXN"), ("PTPR pathway (Lrrtm4-Ptprs, Lrfn5-Ptprs)", cc.pathway_name == "PTPR"),
           ("Nrxn1/2 → Clstn2", cc.ligand.isin(["Nrxn1", "Nrxn2"]) & (cc.receptor == "Clstn2"))]
srow = []
for nm, msk in subsets:
    s = cc[msk]; j = s.dropna(subset=["delta52", "delta23"])
    srow.append(dict(subset=nm, rows_in_receiver_table=len(s), scored_mdx23=int(s.delta23.notna().sum()), scored_mdx52=int(s.delta52.notna().sum()),
                     scored_in_both=len(j), mean_delta_mdx23_vs_WT=j.delta23.mean() if len(j) else np.nan, mean_delta_mdx52_vs_WT=j.delta52.mean() if len(j) else np.nan,
                     Dp140_specificity_of_means=(abs(j.delta52.mean()) - abs(j.delta23.mean())) if len(j) else np.nan,
                     ligand_receptor_pairs=", ".join(sorted({f"{a}-{b}" for a, b in zip(s.ligand, s.receptor)}))))
ablock(P_, "a", "Fig. 6a (continued). Interaction subsets named in the text", pd.DataFrame(srow),
       {"subset": "subset", "rows_in_receiver_table": f"rows of the {len(cc)}-row receiver table", "scored_mdx23": "rows scored in mdx23", "scored_mdx52": "rows scored in mdx52",
        "scored_in_both": f"rows among the {len(jt)} points", "mean_delta_mdx23_vs_WT": "mean delta mdx23 over the jointly scored rows",
        "mean_delta_mdx52_vs_WT": "mean delta mdx52 over the jointly scored rows", "Dp140_specificity_of_means": "|mean delta mdx52| - |mean delta mdx23|",
        "ligand_receptor_pairs": "ligand-receptor pairs in the subset"}, [CC])
nrxn = jt[jt.pathway_name == "NRXN"]
print(f"Fig 6A: {len(jt)} interactions scored in both of {len(cc)} rows; NRXN {len(nrxn)}; Flrt2-Adgrl {len(fl)}; largest NRXN Delta52 "
      f"{nrxn.loc[nrxn.delta52.idxmin(), ['ligand', 'receptor', 'source', 'delta52']].tolist() if len(nrxn) else None}")

_CWL = {g.lower() for g in CW}


def in_set(name):
    """R22 (R-L2-13, as the redrawn Fig. 6b): a ligand or receptor is in the signature when any subunit of a CellChat complex is (split on '_' and '-', case-insensitive)."""
    return any(x.lower() in _CWL for x in str(name).replace("-", "_").split("_") if x)


pr = []
for (lg, rc), s in jt.groupby(["ligand", "receptor"], sort=False):
    pr.append(dict(ligand=lg, receptor=rc, pathway=s.pathway_name.iloc[0], interactions_scored_in_both=len(s), mean_delta_mdx23_vs_WT=s.delta23.mean(),
                   mean_delta_mdx52_vs_WT=s.delta52.mean(), Dp140_specificity=abs(s.delta52.mean()) - abs(s.delta23.mean()),
                   ligand_in_signature=int(in_set(lg)), receptor_in_signature=int(in_set(rc))))
pr = pd.DataFrame(pr)
top18 = pr[(pr.interactions_scored_in_both >= 3) & (pr.mean_delta_mdx52_vs_WT < 0)].sort_values("Dp140_specificity", ascending=False, kind="stable").head(18).copy()
top18.insert(0, "rank", np.arange(1, len(top18) + 1))
pw = []
for p_, s in jt.groupby("pathway_name"):
    allrows = cc[cc.pathway_name == p_]
    pw.append(dict(pathway=p_, interactions_scored_in_both=len(s), mean_delta_mdx23_vs_WT=s.delta23.mean(), mean_delta_mdx52_vs_WT=s.delta52.mean(),
                   Dp140_specificity=abs(s.delta52.mean()) - abs(s.delta23.mean()), signed_difference=s.delta52.mean() - s.delta23.mean(),
                   rows_in_receiver_table=len(allrows), distinct_ligands=int(allrows.ligand.nunique()), distinct_receptors=int(allrows.receptor.nunique())))
pw = pd.DataFrame(pw).sort_values("Dp140_specificity", ascending=False).reset_index(drop=True)
pw.insert(0, "rank_by_specificity", np.arange(1, len(pw) + 1))
pw["rank_by_signed_difference"] = pw.signed_difference.rank(method="first").astype(int)
ablock(P_, "b", "Fig. 6b. The 18 ligand-receptor pairs with the largest Dp140-specificity onto PN_L6_Htr2c", top18,
       {"rank": "row order in the panel", "ligand": "ligand", "receptor": "receptor", "pathway": "CellChatDB pathway", "interactions_scored_in_both": "source cell types scored in both contrasts (n in the label)",
        "mean_delta_mdx23_vs_WT": "hatched bar: mean delta mdx23 over the source cell types", "mean_delta_mdx52_vs_WT": "dark bar: mean delta mdx52 over the source cell types",
        "Dp140_specificity": "|mean delta mdx52| - |mean delta mdx23| (ordering)", "ligand_in_signature": f"1 = ligand, or a subunit of the ligand complex, in the {NCW}-gene cell-wise signature (asterisk)",
        "receptor_in_signature": f"1 = receptor, or a subunit of the receptor complex, in the {NCW}-gene cell-wise signature (asterisk)"}, [CC, F3])
ablock(P_, "b", "Fig. 6b (continued). Pathway-level aggregation over the interactions scored in both contrasts", pw,
       {"rank_by_specificity": "rank by |mean delta mdx52| - |mean delta mdx23|", "pathway": "CellChatDB pathway", "interactions_scored_in_both": "jointly scored interactions",
        "mean_delta_mdx23_vs_WT": "mean delta mdx23", "mean_delta_mdx52_vs_WT": "mean delta mdx52", "Dp140_specificity": "|mean delta mdx52| - |mean delta mdx23|",
        "signed_difference": "mean delta mdx52 - mean delta mdx23", "rows_in_receiver_table": f"rows of the pathway in the {len(cc)}-row receiver table",
        "distinct_ligands": "distinct ligand entries of the pathway in the receiver table", "distinct_receptors": "distinct receptor entries of the pathway in the receiver table",
        "rank_by_signed_difference": "rank by the signed difference (most negative first)"}, [CC])
print("Fig 6B top 18:", "; ".join(f"{r.rank} {r.ligand}→{r.receptor} n={r.interactions_scored_in_both}{'*' if (r.ligand_in_signature or r.receptor_in_signature) else ''}" for r in top18.itertuples()))
print("Fig 6B pathways top 5:", pw.head(5)[["pathway", "Dp140_specificity", "interactions_scored_in_both"]].values.tolist())

ADGRL = ["Adgrl1", "Adgrl2", "Adgrl3"]
tn = cc[cc.ligand.str.startswith("Tenm") & cc.receptor.isin(ADGRL)].copy()


def src_key(s):
    return (0, s) if s.startswith("IN_") else ((1, s) if s.startswith("PN_") else (2, s))


sources_all = sorted({r_ for r_ in cc[cc.receptor.isin(ADGRL)].source}, key=src_key)
kept = [s for s in sources_all if tn[(tn.source == s)][["delta23", "delta52"]].notna().any().any()]   # R17 panel: source columns with a scored Tenm-Adgrl tile
tn = tn[tn.source.isin(kept)].copy()
tn["pair"] = tn.ligand + "-" + tn.receptor
tn["si"] = tn.source.map({s: i for i, s in enumerate(kept)})
tn = tn.sort_values(["pair", "si"])
d6c = pd.DataFrame({"ligand_receptor_pair": tn.pair, "source_cell_type": tn.source, "delta_mdx23_vs_WT": tn.delta23, "delta_mdx52_vs_WT": tn.delta52,
                    "difference_mdx52_minus_mdx23": tn.delta52 - tn.delta23, "scored_mdx23": tn.delta23.notna().astype(int),
                    "scored_mdx52": tn.delta52.notna().astype(int)})
both6 = tn.dropna(subset=["delta23", "delta52"])
vmax = float(np.nanmax(np.abs(np.concatenate([d6c.delta_mdx23_vs_WT, d6c.delta_mdx52_vs_WT, d6c.difference_mdx52_minus_mdx23]))))
vmax_c = math.ceil(vmax * 1000) / 1000
s6c = pd.DataFrame([dict(pairs=int(tn.pair.nunique()), source_cell_types=len(kept), interactions_in_table=len(tn), interactions_scored_in_both=len(both6),
                         mean_delta_mdx23_vs_WT=both6.delta23.mean(), mean_delta_mdx52_vs_WT=both6.delta52.mean(),
                         difference_mdx52_minus_mdx23=both6.delta52.mean() - both6.delta23.mean(), color_scale_limit=vmax_c)])
check(P_, "c", "12 teneurin-latrophilin pairs", int(tn.pair.nunique()) == 12, int(tn.pair.nunique()))
ablock(P_, "c", f"Fig. 6c. One row per teneurin-latrophilin interaction and pre-synaptic source onto PN_L6_Htr2c (heatmap tiles; the {len(kept)} source columns with at least one scored interaction, as drawn)", d6c,
       {"ligand_receptor_pair": "row of the heatmaps", "source_cell_type": "column of the heatmaps (pre-synaptic source)", "delta_mdx23_vs_WT": "top heatmap: mdx23 minus WT",
        "delta_mdx52_vs_WT": "middle heatmap: mdx52 minus WT", "difference_mdx52_minus_mdx23": "bottom heatmap: delta mdx52 - delta mdx23 (empty unless scored in both)",
        "scored_mdx23": "1 = scored in mdx23", "scored_mdx52": "1 = scored in mdx52"}, [CC])
ablock(P_, "c", "Fig. 6c (continued). Summary over the interactions scored in both genotypes", s6c,
       {"pairs": "teneurin-latrophilin pairs (rows)", "source_cell_types": "pre-synaptic sources (columns drawn)", "interactions_in_table": "rows of the receiver table for these pairs and sources",
        "interactions_scored_in_both": "interactions scored in both contrasts", "mean_delta_mdx23_vs_WT": "mean delta mdx23", "mean_delta_mdx52_vs_WT": "mean delta mdx52",
        "difference_mdx52_minus_mdx23": "mean delta mdx52 - mean delta mdx23", "color_scale_limit": "symmetric color-scale limit"}, [CC])
print(f"Fig 6C: {len(kept)} sources {kept}; dropped {[s for s in sources_all if s not in kept]}; scored in both {len(both6)} of {len(tn)}; "
      f"mean d23 {both6.delta23.mean():.4f} d52 {both6.delta52.mean():.4f} diff {both6.delta52.mean() - both6.delta23.mean():.4f}")

# ================================================================================================
# v3 Fig. 7 -> Fig. 7B (a), Supplementary Fig. 21 (b), Fig. 7D (c)
# ================================================================================================
P_ = "Fig7"
auc = pd.read_csv(AUC); lim = pd.read_csv(LIM).set_index("regulon")
regc = [c for c in auc.columns if c not in ("Sample", "Condition")]
check(P_, "a", "192 regulons in the AUC and limma tables", len(regc) == 192 and set(regc) == set(lim.index))
cand = lim[lim["P.Value"] < 0.05].index.tolist()
M23 = auc[auc.Condition == "mdx23"]; M52 = auc[auc.Condition == "mdx52"]
dd = {r_: cohend(M23[r_].values, M52[r_].values) for r_ in cand}
order7 = sorted(cand, key=lambda r_: dd[r_])
mo = auc.sort_values("Condition").reset_index(drop=True)
rows7a = []
for r_ in order7:
    v_ = mo[r_].values; z = (v_ - v_.mean()) / (v_.std() + 1e-9)
    for a_, g_, val, zz in zip(mo.Sample, mo.Condition, v_, z):
        rows7a.append(dict(regulon=r_.replace("(+)", ""), row_order=order7.index(r_) + 1, animal=a_, genotype=g_, AUCell_activity=val, row_z_score=zz))
d7a = pd.DataFrame(rows7a)
raw = pd.read_csv(REG, skiprows=3, header=None)
raw.columns = ["TF", "Motif", "AUC", "NES", "MotifSimQ", "OrthID", "Annot", "Context", "TargetGenes", "RankAtMax"]


def parse_targets(s):
    try:
        return set(g for g, _ in ast.literal_eval(s))
    except Exception:
        return set(re.findall(r"'([A-Za-z0-9]+)'", str(s)))


tft = {}
for _, r_ in raw.iterrows():
    tft.setdefault(r_["TF"], set()).update(parse_targets(r_["TargetGenes"]))
st7 = []
for r_ in order7:
    tf = r_.replace("(+)", ""); m = {c: auc.loc[auc.Condition == c, r_].mean() for c in ["WT", "mdx23", "mdx52"]}
    st7.append(dict(regulon=tf, row_order=order7.index(r_) + 1, predicted_targets=len(tft.get(tf, set())), targets_in_PB_genes=len([g for g in tft.get(tf, set()) if g in PB_ALL]),
                    mean_AUCell_WT=m["WT"], mean_AUCell_mdx23=m["mdx23"], mean_AUCell_mdx52=m["mdx52"], Cohens_d_mdx23_vs_mdx52=dd[r_],
                    limma_logFC_mdx23_vs_mdx52=lim.loc[r_, "logFC"], moderated_t=lim.loc[r_, "t"], empirical_Bayes_p=lim.loc[r_, "P.Value"],
                    BH_q_192_regulons=lim.loc[r_, "adj.P.Val"], direction_at_Dp140_loss="decrease" if dd[r_] > 0 else "increase",
                    mdx52_lowest_group_mean=int(m["mdx52"] < min(m["WT"], m["mdx23"])), strict_WT_gt_mdx23_gt_mdx52=int(m["WT"] > m["mdx23"] > m["mdx52"])))
s7 = pd.DataFrame(st7)
check(P_, "a", "limma logFC equals the difference of the group means (mdx23 minus mdx52)", np.allclose(s7.limma_logFC_mdx23_vs_mdx52, s7.mean_AUCell_mdx23 - s7.mean_AUCell_mdx52, atol=1e-6))
ablock(P_, "a", f"Fig. 7a. Per-animal mean AUCell activity of the {len(cand)} candidate regulons (heatmap tiles)", d7a,   # R24 (R-L7-03): the wording of the legend and the panel
       {"regulon": "regulon (row)", "row_order": "row from the top", "animal": "animal id (column)", "genotype": "genotype (top color bar)",
        "AUCell_activity": "per-animal mean AUCell activity", "row_z_score": "tile color: (activity - regulon mean) / population SD over the 12 animals; colors saturate at +/-2"}, [AUC, LIM])
ablock(P_, "a", "Fig. 7a (continued). Per-regulon statistics, mdx23 vs mdx52", s7,
       {"regulon": "regulon", "row_order": "row from the top", "predicted_targets": "union of predicted targets over the regulon's motifs", "targets_in_PB_genes": f"targets among the {NPB} pseudo-bulk genes",
        "mean_AUCell_WT": "group mean, WT", "mean_AUCell_mdx23": "group mean, mdx23", "mean_AUCell_mdx52": "group mean, mdx52", "Cohens_d_mdx23_vs_mdx52": "Cohen's d (positive = lower in mdx52; ordering)",
        "limma_logFC_mdx23_vs_mdx52": "limma log fold change (difference of means, mdx23 minus mdx52)", "moderated_t": "empirical-Bayes moderated t", "empirical_Bayes_p": "two-sided p",
        "BH_q_192_regulons": "Benjamini–Hochberg q across the 192 regulons", "direction_at_Dp140_loss": "decrease or increase in mdx52",
        "mdx52_lowest_group_mean": "1 = mdx52 has the lowest group mean", "strict_WT_gt_mdx23_gt_mdx52": "1 = strict WT > mdx23 > mdx52 ordering"}, [AUC, LIM, REG, TIERS])
print(f"Fig 7B: {len(cand)} regulons (top to bottom): {[r.replace('(+)', '') for r in order7]}")

e7 = []
for r_ in order7:
    tf = r_.replace("(+)", "")
    for g in sorted(t for t in tft.get(tf, set()) if t in PB_ALL):
        e7.append(dict(transcription_factor=tf, TF_predicted_targets=len(tft[tf]), target=g, target_SFARI_score_1_2=int(g.upper() in SFARI),
                       target_direction_on_Dp140_loss=dirmap.get(g, "")))
d7b = pd.DataFrame(e7).sort_values(["TF_predicted_targets", "transcription_factor", "target"], ascending=[False, True, True])
ablock(P_, "b", f"Fig. 7b. One row per candidate-regulon-to-target edge among the {NPB} pseudo-bulk genes", d7b,
       {"transcription_factor": "TF of the regulon (square)", "TF_predicted_targets": "predicted targets of the regulon (union over motifs)", "target": f"target among the {NPB} genes",
        "target_SFARI_score_1_2": "1 = SFARI Score 1+2 (triangle)", "target_direction_on_Dp140_loss": "direction of the target in the direct contrast"}, [REG, TIERS, PB, SF_F, LIM])
cnt7 = d7b.groupby("transcription_factor").size()
print(f"S21: {len(cnt7)} TFs {cnt7.to_dict()}, {d7b.target.nunique()} targets, SFARI targets {sorted(d7b.target[d7b.target_SFARI_score_1_2 == 1].unique())}")

h = "Hivep2(+)"
check(P_, "c", "Hivep2 is a candidate regulon", h in cand)
hv = auc[["Sample", "Condition", h]].copy(); hv["g"] = hv.Condition.map({"WT": 0, "mdx23": 1, "mdx52": 2}); hv = hv.sort_values(["g", "Sample"])
d7c = pd.DataFrame({"animal": hv.Sample, "genotype": hv.Condition, "Hivep2_regulon_AUCell": hv[h]})
s7c = pd.DataFrame([dict(genotype=c, n_animals=int((auc.Condition == c).sum()), group_mean_AUCell=auc.loc[auc.Condition == c, h].mean()) for c in ["WT", "mdx23", "mdx52"]])
t7c = pd.DataFrame([dict(comparison="mdx23 vs mdx52", Cohens_d=cohend(M23[h].values, M52[h].values), moderated_t=lim.loc[h, "t"],
                         empirical_Bayes_p=lim.loc[h, "P.Value"], BH_q_192_regulons=lim.loc[h, "adj.P.Val"])])
ablock(P_, "c", "Fig. 7c. Per-animal mean AUCell activity of the Hivep2 regulon (points)", d7c,   # R24 (R-L7-03)
       {"animal": "animal id", "genotype": "genotype", "Hivep2_regulon_AUCell": "per-animal mean AUCell activity (point)"}, [AUC])
ablock(P_, "c", "Fig. 7c (continued). Group means (horizontal lines)", s7c,
       {"genotype": "genotype", "n_animals": "animals", "group_mean_AUCell": "group mean (line)"}, [AUC])
ablock(P_, "c", "Fig. 7c (continued). Test", t7c,
       {"comparison": "groups", "Cohens_d": "Cohen's d (pooled SD)", "moderated_t": "limma moderated t", "empirical_Bayes_p": "two-sided empirical-Bayes p",
        "BH_q_192_regulons": "Benjamini–Hochberg q across 192 regulons"}, [AUC, LIM])
print(f"Fig 7D: d={t7c.Cohens_d[0]:+.2f} p={t7c.empirical_Bayes_p[0]:.2g} q={t7c.BH_q_192_regulons[0]:.2f}")

# ================================================================================================
# v3 Supplementary Fig. 7d -> Fig. 3D (human rows unchanged; mouse rows from the table of Fig. 3C, as the R17 panel copy)
# ================================================================================================
P_ = "SuppFig7"
sub = list(csv.DictReader(open(SUBC)))
CL = sorted(set(r["seurat_clusters"] for r in sub), key=int)
NAME = {"0": "NP-like", "1": "CT-like", "2": "IT-like", "3": "other", "4": "ET-like"}
HG = ["TSHZ2", "HTR2C", "RORB", "SYT6", "FEZF2"]
MG = {"TSHZ2": "Tshz2", "HTR2C": "Htr2c", "RORB": "Rorb", "SYT6": "Syt6", "FEZF2": "Fezf2"}   # R22 (R-L2-10): the mouse Htr2c cells are drawn, as in the redrawn panel
mf = pd.read_csv(MFRAC).set_index("subcluster")
rows = []
for c in CL:
    cs = [r for r in sub if r["seurat_clusters"] == c]
    for g in HG:
        v_ = np.array([float(r[f"g_{g}"] or 0) for r in cs])
        rows.append({"species": "human", "sub-cluster": f"human {c} {NAME[c]}", "gene": g, "nuclei in sub-cluster": len(cs),
                     "nuclei expressing": int((v_ > 0).sum()), "nuclei expressing (%)": 100 * (v_ > 0).mean()})
for sc_ in [3, 2, 1, 0]:
    cs = ex[ex.subcluster == sc_]
    for g in HG:
        mg = MG[g]
        if mg is None:
            rows.append({"species": "mouse", "sub-cluster": f"mouse sc{sc_}", "gene": "Htr2c", "nuclei in sub-cluster": len(cs), "nuclei expressing": None, "nuclei expressing (%)": None})
            continue
        k_ = int((cs[mg] > 0).sum()); pct = 100 * k_ / len(cs)
        if f"g_{mg}" in pmk.columns:
            check(P_, "d", f"mouse sc{sc_} {mg}: equals subcluster_marker_fractions.csv and the markers-modules table",
                  abs(pct - 100 * mf.loc[sc_, f"g_{mg}"]) < 1e-9 and abs(pct - 100 * (pmk.loc[pmk.subcluster == sc_, f"g_{mg}"] > 0).mean()) < 1e-9, (pct, mf.loc[sc_, f"g_{mg}"]))
        else:   # R22: Htr2c is in the extra-genes table only; checked against the Htr2c block of Fig. 3C (same table)
            check(P_, "d", f"mouse sc{sc_} {mg}: nuclei expressing recounted from the extra-genes table", k_ == int((ex.loc[ex.subcluster == sc_, mg] > 0).sum()) and len(cs) > 0, (k_, len(cs)))
        rows.append({"species": "mouse", "sub-cluster": f"mouse sc{sc_}", "gene": mg, "nuclei in sub-cluster": len(cs), "nuclei expressing": k_, "nuclei expressing (%)": pct})
ddf = pd.DataFrame(rows)
ddf["nuclei expressing"] = ddf["nuclei expressing"].astype("Int64")
block(P_, "D", "Supplementary Fig. 7d. Marker correspondence between the human deep-layer sub-clusters and the mouse PN_L6_Htr2c sub-clusters", ddf,
      {"species": "human (FCtx1 and FCtx2 Ex_Neuron_L56 sub-clusters) or mouse (PN_L6_Htr2c sub-clusters)",
       "sub-cluster": "heat-map row", "gene": "heat-map column (mouse orthologue named for mouse rows)",
       "nuclei in sub-cluster": "nuclei of the sub-cluster", "nuclei expressing": "nuclei with at least one UMI",
       "nuclei expressing (%)": "cell value and color"}, [SUBC, EX, MFRAC, PM], "b", {"nuclei expressing (%)": "0.0"})
print("Fig 3D mouse rows:", [(r["sub-cluster"], r["gene"], round(r["nuclei expressing (%)"])) for r in rows if r["species"] == "mouse" and r["nuclei expressing (%)"] is not None])

# ================================================================================================
# v3 Supplementary Fig. 9 (all-nuclei UMAP; L01 of the mirror, with the reinstated-nucleus flag the R17 panel draws)
# ================================================================================================
P_ = "SuppFig9"
d = pd.read_csv(UMAP_M)
meta = pd.read_csv(L01META, usecols=["barcode", "UMAP_1", "UMAP_2", "umap_source", "cell_type"]).set_index("barcode")
check(P_, "A", f"nuclei = {DR.manifest()['nuclei']['all_total']} (dr_manifest.json all_total) and equal the L01 metadata",
      len(d) == len(meta) == DR.manifest()["nuclei"]["all_total"] and set(d.cell) == set(meta.index))
check(P_, "A", "UMAP coordinates equal the L01 metadata", np.allclose(meta.loc[d.cell, "UMAP_1"].values, d.UMAP_1.values) and np.allclose(meta.loc[d.cell, "UMAP_2"].values, d.UMAP_2.values))
reinst = (meta.loc[d.cell, "umap_source"].values == "transferred")
check(P_, "B", "cell types equal the L01 metadata (empty where the nucleus has no type)",
      (d.celltype.fillna("") == meta.loc[d.cell, "cell_type"].fillna("").values).all())
per_animal = d.Sample.value_counts().to_dict()
check(P_, "A", "nuclei per animal equal dr_manifest.json per_animal_all", per_animal == DR.manifest()["nuclei"]["per_animal_all"])
a = pd.DataFrame({"nucleus barcode": d["cell"], "animal": d["Sample"], "genotype": d["Condition"], "UMAP 1": d["UMAP_1"], "UMAP 2": d["UMAP_2"],
                  "nucleus labeled by transfer (black overlay)": reinst.astype(int)})  # wording pass 2026-10-22: was "reinstated nucleus (black overlay)"
block(P_, "A", "Supplementary Fig. 9a. One row per mPFC nucleus: integrated embedding coordinates and animal", a,
      {"nucleus barcode": "sci-RNA-seq3 nucleus identifier", "animal": "animal (color of panel a)", "genotype": "WT, mdx23 or mdx52",
       "UMAP 1": "first coordinate of the integrated UMAP", "UMAP 2": "second coordinate",
       "nucleus labeled by transfer (black overlay)": "1 = nucleus not in the annotation clustering, labeled by transfer and retained after the doublet calls, drawn at its transferred coordinates as a black point in both panels"},
      [UMAP_M, L01META], "b", {"UMAP 1": "0.0000", "UMAP 2": "0.0000"})
cats = sorted(d["celltype"].dropna().unique(), key=str.lower)
key = {t: i + 1 for i, t in enumerate(cats)}
b = pd.DataFrame({"nucleus barcode": d["cell"], "UMAP 1": d["UMAP_1"], "UMAP 2": d["UMAP_2"], "cell type": d["celltype"],
                  "key number": d["celltype"].map(key).astype("Int64"), "cluster": d["cluster"].astype(str),
                  "nucleus labeled by transfer (black overlay)": reinst.astype(int)})  # wording pass 2026-10-22: was "reinstated nucleus (black overlay)"
block(P_, "B", "Supplementary Fig. 9b. One row per mPFC nucleus: integrated embedding coordinates and cell type", b,
      {"nucleus barcode": "sci-RNA-seq3 nucleus identifier", "UMAP 1": "first UMAP coordinate", "UMAP 2": "second UMAP coordinate",
       "cell type": "cell-type annotation (color of panel b); empty for nuclei without a cell type, drawn in gray",
       "key number": "numeral of the cell type in the key and at the median position of the type (alphabetical, case-insensitive)",
       "cluster": "Seurat cluster id of the nucleus", "nucleus labeled by transfer (black overlay)": "1 = nucleus labeled by transfer (black point)"},
      [UMAP_M, L01META], "b", {"UMAP 1": "0.0000", "UMAP 2": "0.0000"})
print(f"S9: {len(d)} nuclei, {int(reinst.sum())} reinstated, {int(d.celltype.isna().sum())} without type, {len(cats)} types")

# ================================================================================================
# v3 Supplementary Fig. 10a (PN_L6_Htr2c nuclei per animal)
# ================================================================================================
P_ = "SuppFig10"
pmo = pd.read_csv(PERMOUSE)
pmo = pmo[pmo.Condition.isin(["WT", "mdx23", "mdx52"])].copy()
order = ["WT", "mdx23", "mdx52"]
pmo["Condition"] = pd.Categorical(pmo.Condition, order)
pmo = pmo.sort_values(["Condition", "Sample"])
groups = [pmo.loc[pmo.Condition == g, "n_cells"].values for g in order]
kw = stats.kruskal(*groups)
check(P_, "a", "PN_L6_Htr2c nuclei sum to dr_manifest.json", int(pmo.n_cells.sum()) == N_PN)
df = pd.DataFrame([dict(r="animal", Animal=s, Genotype=str(c), N=int(n)) for s, c, n in zip(pmo.Sample, pmo.Condition, pmo.n_cells)])
df.columns = ["Row type", "Animal", "Genotype", "PN_L6_Htr2c nuclei"]
df["Genotype total nuclei"] = np.nan
df["Genotype mean nuclei per animal (line)"] = np.nan
df["Test"] = None
df["Test statistic (H)"] = np.nan
df["Test p value"] = np.nan
for g, ys in zip(order, groups):
    df.loc[len(df)] = ["genotype summary", None, g, np.nan, int(ys.sum()), float(ys.mean()), None, np.nan, np.nan]
df.loc[len(df)] = ["test", None, "WT, mdx23, mdx52", np.nan, np.nan, np.nan, "Kruskal–Wallis, animals as units (n=4 per genotype)", float(kw.statistic), float(kw.pvalue)]
block(P_, "a", "Supplementary Fig. 10a. PN_L6_Htr2c nuclei per animal by genotype, with genotype totals and the Kruskal–Wallis test", df,
      {"Row type": "animal: one point of the panel; genotype summary: the number printed above each group and the black line; test: the test in the panel title",
       "Animal": "Animal identifier", "Genotype": "WT, mdx23 or mdx52", "PN_L6_Htr2c nuclei": "Number of PN_L6_Htr2c nuclei from this animal",
       "Genotype total nuclei": "Sum over the four animals of the genotype (number above the group)",
       "Genotype mean nuclei per animal (line)": "Mean over the four animals (black horizontal line)",
       "Test": "Statistical test", "Test statistic (H)": "Kruskal–Wallis H", "Test p value": "Kruskal–Wallis p value"}, [PERMOUSE], "c")
NGEN = {g: int(y.sum()) for g, y in zip(order, groups)}
print(f"S10A: {NGEN}, Kruskal–Wallis p {kw.pvalue:.2g}")

# ================================================================================================
# v3 Supplementary Fig. 11 (edgeR-QLF, NEBULA, fgsea; L04 passA of the mirror)
# ================================================================================================
P_ = "SuppFig11"
a1 = pd.read_csv(A1); a2 = pd.read_csv(A2); a3 = pd.read_csv(A3)
sigA = a1[a1.dp140_dir != "NS"]
insA = sigA[sigA.in_new_signature.astype(str).str.upper() == "TRUE"]
check(P_, "a", "in_new_signature equals the signature of the mirror", set(a1.gene[a1.in_new_signature.astype(str).str.upper() == "TRUE"]) == CW & set(a1.gene))
df = pd.DataFrame({"Bar": ["tested", "FDR<0.05 and |log2FC|>0.25", f"also in the {NCW}-gene set"], "Genes (bar height)": [len(a1), len(sigA), len(insA)],
                   "Gene symbols": [None, ", ".join(sigA.gene), ", ".join(insA.gene)]})
block(P_, "a", f"Supplementary Fig. 11a. edgeR-QLF on the per-animal pseudo-bulk matrix, mdx23 vs mdx52 in PN_L6_Htr2c: genes tested, significant, and significant within the {NCW}-gene signature",
      df, {"Bar": "Bar of the panel", "Genes (bar height)": "Number of genes (log-scale y axis)", "Gene symbols": "Genes in the bar (for the two small bars)"}, [A1], "c")
conv = collections.Counter(int(float(v_)) for v_ in a2.convergence)
codes = sorted(conv)
nfail = sum(conv[c] for c in codes if c < -10)
block(P_, "b", "Supplementary Fig. 11b. NEBULA nucleus-level mixed model (animal as subject), mdx23 vs mdx52 in PN_L6_Htr2c: number of genes per convergence code",
      pd.DataFrame({"NEBULA convergence code": codes, "Genes (bar height)": [conv[c] for c in codes],
                    "Class": ["converged (code >= -10)" if c >= -10 else "failed (code <= -20)" for c in codes]}),
      {"NEBULA convergence code": "Convergence code returned by NEBULA for the gene (x axis)", "Genes (bar height)": "Number of genes with the code (y axis)",
       "Class": "Converged (blue) or convergence failure (gray)"}, [A2], "c")
df = a3[["pathway", "size", "ES", "NES", "pval", "padj"]].copy()
df.columns = ["GO biological-process set", "Set size", "Enrichment score", "Normalized enrichment score", "p value", "Adjusted p value (histogram value)"]
block(P_, "c", "Supplementary Fig. 11c. One row per GO biological-process set: ranked-list GSEA (fgsea) on the edgeR-QLF ranking; the histogram shows the adjusted p values", df,
      {"GO biological-process set": "Mouse GO biological-process gene set (MSigDB m5)", "Set size": "Genes of the set in the ranking", "Enrichment score": "fgsea enrichment score",
       "Normalized enrichment score": "fgsea normalized enrichment score", "p value": "fgsea p value",
       "Adjusted p value (histogram value)": "fgsea Benjamini–Hochberg adjusted p value; the histogram (40 equal-width bins over the observed range) counts these values; dashed line at 0.05"}, [A3], "c")
padjA3 = pd.to_numeric(a3.padj, errors="coerce").dropna()
print(f"S11: edgeR {len(a1)} tested, {len(sigA)} significant, {len(insA)} in the signature; NEBULA {nfail}/{len(a2)} fail, codes {dict(conv)}; fgsea {len(padjA3)} sets, {int((padjA3 < 0.05).sum())} at padj<0.05, min {padjA3.min():.2f}")

# ================================================================================================
# v3 Supplementary Fig. 14a-b (enrichment of the cell-wise and PB sets; MGI strict, M07 of the mirror)
# ================================================================================================
P_ = "SuppFig14"
hh = pd.read_csv(HYPER, sep="\t")
QN = {DS.label("cellwise136"): f"{NCW}-gene cell-wise signature", DS.label("PB50"): f"{NPB}-gene pseudo-bulk set (padj<0.05)"}
RN = {"SFARI": "SFARI Score 1+2", "SynGO": "SynGO (all)", "GENCC": "GenCC NDD"}
hh = hh[(hh["mode"] == "strict_keepU") & hh["query"].isin(QN) & hh["reference"].isin(RN)].copy()
check(P_, "a", "6 rows; query sizes equal the mirror's sets; universe equals the expressed universe",
      len(hh) == 6 and set(zip(hh["query"], hh.n)) == {(DS.label("cellwise136"), NCW), (DS.label("PB50"), NPB)} and (hh.N == len(DS.universe5())).all())
hh["qo"] = hh["query"].map(list(QN).index); hh["ro"] = hh["reference"].map(list(RN).index)
hh = hh.sort_values(["ro", "qo"])
df = pd.DataFrame({"Reference set": hh.reference.map(RN).values, "Query set": hh["query"].map(QN).values,
                   "Query genes (n)": hh.n.astype(int).values, "Universe genes (N)": hh.N.astype(int).values,
                   "Reference genes in universe (K)": hh.K.astype(int).values, "Overlap (hits)": hh.hits.astype(int).values,
                   "Expected overlap": hh.expected.values, "Fold enrichment (label)": hh.fold.values,
                   "Hypergeometric p value": hh.p.values, "-log10 p (bar height)": -np.log10(hh.p.values), "Overlapping genes": hh.hit_genes.fillna("").values})
block(P_, "a", f"Supplementary Fig. 14a. SFARI, SynGO and GenCC overlaps of the {NCW}-gene cell-wise signature and the {NPB} pseudo-bulk genes in the {len(DS.universe5()):,}-gene expressed universe (hypergeometric)", df,
      {"Reference set": "Curated human gene set (x axis group)", "Query set": f"Bar: gray the {NCW}-gene cell-wise signature, red the {NPB} pseudo-bulk genes",
       "Query genes (n)": "Query genes", "Universe genes (N)": "Genes expressed in PN_L6_Htr2c (baseMean >= 5); genes without an MGI strict one-to-one ortholog stay as non-members",
       "Reference genes in universe (K)": "Reference genes reached through MGI strict one-to-one orthologs within the universe",
       "Overlap (hits)": "Query genes in the reference set", "Expected overlap": "K x n / N", "Fold enrichment (label)": "Observed over expected overlap (printed above the bar)",
       "Hypergeometric p value": "One-sided hypergeometric p value, unadjusted", "-log10 p (bar height)": "-log10 of the hypergeometric p (y axis); dashed line at p=0.05",
       "Overlapping genes": "Overlapping genes as listed in the source table"}, [HYPER], "c")
check(P_, "a", "hypergeometric p recomputed from N, K, n and hits", all(close(stats.hypergeom.sf(int(r.hits) - 1, int(r.N), int(r.K), int(r.n)), float(r.p), 1e-6) for r in hh.itertuples()))
print("S14A fold CW/PB:", {r.reference: round(float(r.fold), 2) for r in hh[hh["query"] == DS.label("cellwise136")].itertuples()},
      {r.reference: round(float(r.fold), 2) for r in hh[hh["query"] == DS.label("PB50")].itertuples()})
nl = pd.read_csv(MNULL, sep="\t")
BN = {"SFARI": "SFARI Score 1+2", "SynGO": "SynGO (all)", "SynGO_post_only": "SynGO postsynaptic-only", "GENCC": "GenCC NDD"}
nl = nl[(nl["mode"] == "strict_keepU") & (nl.universe_thr == 1) & nl.reference.isin(BN)].copy()
check(P_, "b", "4 rows, query = the signature of the mirror", len(nl) == 4 and (nl.n_query == NCW).all())
nl["o"] = nl.reference.map(list(BN).index); nl = nl.sort_values("o")
df = pd.DataFrame({"Reference set": nl.reference.map(BN).values, f"Observed genes of the {NCW} (dark bar)": nl.observed.astype(int).values,
                   "Mean over 10,000 expression-matched random sets (light bar)": nl.null_mean.values,
                   "Fold versus matched sets (label)": nl.fold.values, "Empirical p value (label)": nl.empirical_p.values,
                   "Genes random sets are drawn from": nl.universe_n.astype(int).values, "Query genes": nl.n_query.astype(int).values})
block(P_, "b", f"Supplementary Fig. 14b. Genes of the {NCW}-gene signature annotated to each resource against the mean of 10,000 expression-matched random {NCW}-gene sets, with fold and empirical p", df,
      {"Reference set": "Curated human gene set (x axis)", f"Observed genes of the {NCW} (dark bar)": f"Genes of the {NCW}-gene signature annotated to the resource",
       "Mean over 10,000 expression-matched random sets (light bar)": f"Mean annotated count over 10,000 random {NCW}-gene sets with the same distribution over 20 baseMean bins",
       "Fold versus matched sets (label)": "Observed over matched-set mean", "Empirical p value (label)": "Empirical p value against the 10,000 matched sets, unadjusted",
       "Genes random sets are drawn from": "Genes with baseMean >= 1 in PN_L6_Htr2c", "Query genes": "Signature genes"}, [MNULL], "c")
print("S14B fold/p:", {r.reference: (round(float(r.fold), 2), round(float(r.empirical_p), 2)) for r in nl.itertuples()})

# ================================================================================================
# v3 Supplementary Fig. 16 (Gandal 2018 concordance; the retargeted orthology copies of the mirror, as the R17 panel)
# ================================================================================================
P_ = "SuppFig16"
sys.path.insert(0, DR.script_dir("06_gene_sets_genetics/mgi_strict_orthology"))
from analysis_00_orthology_map import load_map          # noqa: E402  (retargeted copy: map of the mirror)
from analysis_01_reference_sets import hgnc_sets        # noqa: E402
MAP = load_map().set_index("gene")
HGT = pd.read_csv(HGNC_TXT, sep="\t", dtype=str, keep_default_na=False).set_index("hgnc_id")
SFARI_HGNC = set(hgnc_sets()["SFARI"])
f3 = SIG[["gene", "dp140_effect", "avg_log2FC"]].reset_index(drop=True)
f3["sign"] = f3.dp140_effect.map({"DP140_loss_Down": -1, "DP140_loss_Up": 1})
gd = pd.read_csv(GANDAL).reset_index(drop=True)
gd["_ent"] = gd["entrezgene"].map(lambda v_: str(int(v_)) if pd.notna(v_) else "")
gd["_sym"] = gd["hgnc_symbol"].fillna("").astype(str).str.upper()
DIS = ["ASD", "SCZ", "BD"]
recs = []
for gene in f3.gene:
    hid = MAP["strict_human_hgnc"].get(gene, ""); hid = "" if pd.isna(hid) else hid
    r, route = [], ("no strict ortholog" if not hid else "unmatched")
    if hid:
        ens = HGT["ensembl_gene_id"].get(hid, ""); ent = HGT["entrez_id"].get(hid, "")
        syms = [HGT["symbol"].get(hid, "").upper()] + [x.upper() for x in HGT["prev_symbol"].get(hid, "").split("|") if x]
        r = gd.index[gd["ensembl_gene_id"] == ens].tolist() if ens else []
        if r:
            route = "ensembl"
        else:
            r = gd.index[gd["_ent"] == ent].tolist() if ent else []
            if r:
                route = "entrez"
            else:
                r = gd.index[gd["_sym"].isin([x for x in syms if x])].tolist()
                if r:
                    route = "symbol"
    assert len(r) <= 1
    i = r[0] if r else None
    rec = {"hid": hid, "hs": HGT["symbol"].get(hid, "") if hid else "", "route": route, "sf": bool(hid) and hid in SFARI_HGNC}
    for dname in DIS:
        rec[f"{dname}_fc"] = float(gd.at[i, f"{dname}.beta_log2FC"]) if i is not None else np.nan
        rec[f"{dname}_fdr"] = float(gd.at[i, f"{dname}.FDR"]) if i is not None else np.nan
    recs.append(rec)
RR = pd.DataFrame(recs)
gene_df = pd.DataFrame({"Row type": "gene", "Mouse gene": f3.gene.values, "Dp140-loss direction": np.where(f3.sign < 0, "lower in mdx52 (Down)", "higher in mdx52 (Up)"),
                        "Mouse avg_log2FC, mdx23 vs mdx52": f3.avg_log2FC.values, "Human ortholog (HGNC)": RR.hs.values, "HGNC ID": RR.hid.values,
                        "Gandal table join route": RR.route.values, "SFARI Score 1+2 (by HGNC ID)": RR.sf.values})
for dname in DIS:
    fc = RR[f"{dname}_fc"]
    gene_df[f"{dname} log2FC (Gandal 2018)"] = fc.values
    gene_df[f"{dname} FDR (Gandal 2018)"] = RR[f"{dname}_fdr"].values
    gene_df[f"{dname} concordant"] = np.where(fc.isna() | (fc == 0), np.nan, (np.sign(f3.sign.values) == np.sign(fc)).astype(float))
bars = []


def cstats(mask, dname):
    c = gene_df.loc[mask, f"{dname} concordant"].dropna()
    n_, k_ = len(c), int(c.sum())
    return n_, k_, 100 * k_ / n_, stats.binomtest(k_, n_, 0.5).pvalue


FS_, SS_ = f"{NCW}-gene cell-wise signature", "SFARI Score 1+2 members of the signature"
full_mask = np.ones(len(gene_df), bool); sf_mask = gene_df["SFARI Score 1+2 (by HGNC ID)"].values
for setname, mask in [(FS_, full_mask), (SS_, sf_mask)]:
    for dname in DIS:
        n_, k_, pct, pbn = cstats(mask, dname)
        bars.append({"Set (subpanel)": setname, "Disorder": dname, "Genes with an estimate": n_, "Concordant genes": k_, "Percent concordant (bar height)": pct, "Binomial p value": pbn})
B = pd.DataFrame(bars); B["BH q value (6 comparisons)"] = multipletests(B["Binomial p value"].astype(float), method="fdr_bh")[1]
B["Expected percent under independence of sign margins (dotted segment)"] = np.nan
B["Fisher exact p value (sign association)"] = np.nan
EXPM = {}
for dname in DIS:   # R22 (2026-12-09, final check R-L2-33, author decision l): margin-expected value for the three full-set bars (was ASD only)
    v_ = gene_df.dropna(subset=[f"{dname} concordant"])
    qa = float((v_["Dp140-loss direction"].str.startswith("lower")).mean()); qh = float((v_[f"{dname} log2FC (Gandal 2018)"] < 0).mean())
    EXPM[dname] = 100 * (qa * qh + (1 - qa) * (1 - qh))
    fisher_p = float(stats.fisher_exact(pd.crosstab(v_["Dp140-loss direction"].str.startswith("lower"), v_[f"{dname} log2FC (Gandal 2018)"] < 0).values).pvalue)
    B.loc[(B["Set (subpanel)"] == FS_) & (B.Disorder == dname), "Expected percent under independence of sign margins (dotted segment)"] = EXPM[dname]
    B.loc[(B["Set (subpanel)"] == FS_) & (B.Disorder == dname), "Fisher exact p value (sign association)"] = fisher_p
EXP_ASD = EXPM["ASD"]
B.insert(0, "Row type", "bar")
# R22 (2026-12-09, R-L2-79): the two sub-plots are lettered panels a (full signature) and b (SFARI Score 1+2 members), as in the
# redrawn composite; block a holds the full-signature bars and the per-gene table, block b the bars of the SFARI subset
df = pd.concat([B[B["Set (subpanel)"] == FS_], gene_df], ignore_index=True)
df = df[list(B.columns) + [c for c in gene_df.columns if c not in B.columns]]
dfb = B[B["Set (subpanel)"] == SS_].drop(columns=["Expected percent under independence of sign margins (dotted segment)", "Fisher exact p value (sign association)"]).reset_index(drop=True)
defs = {"Row type": f"bar: one bar of the two subpanels; gene: one of the {NCW} signature genes (the data the bars are counted on)",
        "Set (subpanel)": f"Left subpanel: the {NCW}-gene signature; right subpanel: its SFARI Score 1+2 members",
        "Disorder": "ASD, schizophrenia (SCZ) or bipolar disorder (BD), bulk cortex microarray meta-analysis of Gandal 2018",
        "Genes with an estimate": "Signature genes whose ortholog has a nonzero log2FC for the disorder",
        "Concordant genes": "Genes whose disorder log2FC sign equals the Dp140-loss direction (Down: negative, Up: positive)",
        "Percent concordant (bar height)": "Concordant / genes with an estimate x 100 (dashed line at 50%)",
        "Binomial p value": "Two-sided binomial test against an even split of signs, unadjusted",
        "BH q value (6 comparisons)": "Benjamini–Hochberg q over the six disorder-by-set comparisons (legend value)",
        "Expected percent under independence of sign margins (dotted segment)": "Concordance expected from the two sign margins alone (the three bars of the full signature)",
        "Fisher exact p value (sign association)": "Two-sided Fisher exact test of mouse direction against the sign in the disorder (full signature)",
        "Mouse gene": "Mouse gene symbol", "Dp140-loss direction": "Direction in the cell-wise signature",
        "Mouse avg_log2FC, mdx23 vs mdx52": "Seurat FindMarkers avg_log2FC, mdx23 over mdx52",
        "Human ortholog (HGNC)": "MGI strict one-to-one human ortholog, HGNC approved symbol", "HGNC ID": "HGNC ID of the ortholog",
        "Gandal table join route": "How the ortholog was located in the Gandal table (Ensembl ID, else Entrez ID, else HGNC symbol)",
        "SFARI Score 1+2 (by HGNC ID)": "TRUE if the ortholog's HGNC ID is a SFARI Score 1 or 2 gene"}
for dname in DIS:
    defs[f"{dname} log2FC (Gandal 2018)"] = f"{dname} beta log2 fold change in Gandal 2018 Table S1"
    defs[f"{dname} FDR (Gandal 2018)"] = f"{dname} FDR in Gandal 2018 Table S1"
    defs[f"{dname} concordant"] = "1 concordant, 0 discordant, empty = no estimate"
block(P_, "a", f"Supplementary Fig. 16a. Directional concordance of the {NCW}-gene cell-wise signature with bulk-cortex differential expression in ASD, bipolar disorder and schizophrenia (Gandal 2018): bars and per-gene table",
      df, defs, [GANDAL, F3, SF_F, ORTHO_MAP, HGNC_TXT], "c")
block(P_, "b", "Supplementary Fig. 16b. The same concordance for the SFARI Score 1+2 members of the signature: bars (the genes are the rows of panel a with SFARI Score 1+2 TRUE)",
      dfb, {k: defs[k] for k in dfb.columns}, [GANDAL, F3, SF_F, ORTHO_MAP, HGNC_TXT], "c")
gt = pd.read_csv(GANDAL_TESTS, sep="\t"); gt = gt[(gt["mode"] == "strict") & (gt.route == "hybrid")]
for (setname, subn) in [(FS_, "full"), (SS_, "SFARI")]:
    for dname in DIS:
        a_ = B[(B["Set (subpanel)"] == setname) & (B.Disorder == dname)].iloc[0]; b_ = gt[(gt.subset == subn) & (gt.disorder == dname)].iloc[0]
        check(P_, "", f"{subn} {dname}: n and concordant equal gandal_tests.tsv (M07 of the mirror)", (a_["Genes with an estimate"], a_["Concordant genes"]) == (b_.n, b_.concordant), ((a_["Genes with an estimate"], a_["Concordant genes"]), (b_.n, b_.concordant)))
print("S16:", [(r["Set (subpanel)"][:5], r.Disorder, f"{int(r['Concordant genes'])}/{int(r['Genes with an estimate'])}", f"{r['Binomial p value']:.2g}") for _, r in B.iterrows()],
      "expected " + ", ".join(f"{k} {v:.1f}%" for k, v in EXPM.items()) + f", SFARI n={int(sf_mask.sum())}")

# ================================================================================================
# v3 Supplementary Fig. 18 (ligand/receptor dot plots; L10 of the mirror)
# ================================================================================================
P_ = "SuppFig18"
dA = pd.read_csv(LRA)
ngen = pmo.groupby("Condition", observed=True).n_cells.sum()
genes_A = list(dict.fromkeys(dA.gene))
dA = dA[dA.group.isin(["WT", "mdx23", "mdx52"])].copy()
dA["go"] = dA.group.map(["WT", "mdx23", "mdx52"].index); dA["ge"] = dA.gene.map(genes_A.index)
dA = dA.sort_values(["go", "ge"])
df = pd.DataFrame({"Genotype (x)": dA.group.values, "Gene (y)": dA.gene.values, "Percent of nuclei expressing (point size)": dA.pct.values,
                   "Mean expression (de-logged)": dA.avg.values, "Scaled expression (color)": dA.avg_scaled.values,
                   "PN_L6_Htr2c nuclei in genotype": dA.group.map(ngen).astype(int).values})
block(P_, "a", "Supplementary Fig. 18a. One row per gene and genotype: percentage of PN_L6_Htr2c nuclei expressing and scaled mean expression of the ligand and receptor genes of the top-ranked pathways", df,
      {"Genotype (x)": "Genotype, nuclei pooled over four animals", "Gene (y)": "Ligand or receptor gene of the top-ranked pathways",
       "Percent of nuclei expressing (point size)": "Percentage of PN_L6_Htr2c nuclei with at least one UMI of the gene",
       "Mean expression (de-logged)": "Mean of expm1(log-normalized expression) over the nuclei",
       "Scaled expression (color)": "z-score of log1p(mean expression) per gene across the three genotypes",
       "PN_L6_Htr2c nuclei in genotype": "Nuclei in the genotype (legend n; from the per-animal count table)"}, [LRA, PERMOUSE], "c")
gsw = pd.read_csv(GSWT).set_index("cell_type").n_cells
dB = pd.read_csv(LRB)
genes_B = list(dict.fromkeys(dB.gene))
ctsB = sorted(dB.group.unique(), key=lambda c: (0 if c.startswith("PN") else 1 if c.startswith("IN") else 2, c))
dB["co"] = dB.group.map(ctsB.index); dB["ge"] = dB.gene.map(genes_B.index)
dB = dB.sort_values(["co", "ge"])
check(P_, "b", "every cell type of the dot plot has a CellChat group size", set(ctsB) <= set(gsw.index), sorted(set(ctsB) - set(gsw.index)))
df = pd.DataFrame({"Cell type (x)": dB.group.values, "Gene (y)": dB.gene.values, "Percent of nuclei expressing (point size)": dB.pct.values,
                   "Mean expression (de-logged)": dB.avg.values, "Scaled expression (color)": dB.avg_scaled.values,
                   "Wild-type nuclei in cell type": dB.group.map(gsw).astype(int).values})
block(P_, "b", f"Supplementary Fig. 18b. One row per gene and cell type: percentage of wild-type nuclei expressing and scaled mean expression of the ligand genes across the {len(ctsB)} mPFC cell types", df,
      {"Cell type (x)": "mPFC cell type (x axis order: PN, IN, then others, alphabetical)", "Gene (y)": "Ligand gene",
       "Percent of nuclei expressing (point size)": "Percentage of the type's wild-type nuclei with at least one UMI of the gene",
       "Mean expression (de-logged)": "Mean of expm1(log-normalized expression) over the nuclei",
       "Scaled expression (color)": f"z-score of log1p(mean expression) per gene across the {len(ctsB)} cell types",
       "Wild-type nuclei in cell type": "Wild-type nuclei of the type (legend n; from the CellChat group sizes of the wild-type object)"}, [LRB, GSWT], "c")
print(f"S18: A {len(genes_A)} genes x 3 genotypes ({ngen.to_dict()}); B {len(genes_B)} genes x {len(ctsB)} types, WT nuclei {int(gsw.loc[ctsB].sum())}")

# ================================================================================================
# write the parts (v3 layout) and the manifest
# ================================================================================================
COUNT_COLS = re.compile(r"(^n_|nuclei|cells|rank|degrees|interactions|animals|samples|donors|recomputations|pairs|rows|genes|edges_observed|components|queries|query_genes|resources|targets|^key|order|days|column|cluster$)", re.I)
P_COLS = re.compile(r"(^|_)(p_value|p|padj|q|pvalue)$|_p$|_p_value$|^p_value|empirical_p|rank_sum_p|Wald_p|BH_q|empirical_Bayes_p|PPI_enrichment_p", re.I)
SCI_PAT = re.compile(r"(p value|q value)", re.I)
SHEET = lambda p: (f"Fig. {p[3:]}" if p.startswith("Fig") else f"Supplementary Fig. {p[7:]}")


def num(v):
    return isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, (bool, np.bool_))


def write_part(part, blocks):
    path = f"{OUTD}/{part}.xlsx"
    wb = xlsxwriter.Workbook(path, {"nan_inf_to_errors": False, "strings_to_numbers": False, "strings_to_formulas": False, "strings_to_urls": False})
    wb.set_properties({"title": f"Source Data {part} (DR {DR.VARIANT} mirror)", "author": "DMD-research", "created": datetime.datetime(2026, 10, 22, 0, 0, 0)})
    ws = wb.add_worksheet(part)
    bold = wb.add_format({"bold": True}); cache = {}

    def F(spec):
        if spec not in cache:
            cache[spec] = wb.add_format({"num_format": spec})
        return cache[spec]
    col = 0; layout = []
    for b_ in blocks:
        df_ = b_["df"]
        ws.write_string(0, col, b_["title"], bold)
        for j, c in enumerate(df_.columns):
            ws.write_string(1, col + j, c, bold)
            vals = df_[c].tolist()
            nn = [x for x in vals if num(x) and not (isinstance(x, float) and math.isnan(x))]
            if b_["style"] == "a":
                ic = b_["fmts"][c]
                isint = pd.api.types.is_integer_dtype(df_[c]) or (len(nn) > 0 and all(float(x).is_integer() for x in nn) and COUNT_COLS.search(ic) is not None)
                fmt = F("0") if isint else (F("0.00E+00") if P_COLS.search(ic) else F("0.0000"))
                ws.set_column(col + j, col + j, max(10, min(40, len(c) + 2)))
            elif b_["style"] == "c":
                fmt = F("0.00E+00") if SCI_PAT.search(c) else (F("0") if nn and all(float(x).is_integer() for x in nn) else F("0.0000"))
            else:
                spec = b_["fmts"].get(c) or ("0.000" if pd.api.types.is_float_dtype(df_[c]) else None)
                fmt = F(spec) if spec else None
            for i, x in enumerate(vals):
                if x is None or x is pd.NA or (isinstance(x, float) and math.isnan(x)):
                    continue
                if isinstance(x, (bool, np.bool_)):
                    if b_["style"] == "c":
                        ws.write_boolean(2 + i, col + j, bool(x))
                    else:
                        ws.write_number(2 + i, col + j, int(x), F("0") if b_["style"] == "a" else fmt)
                elif isinstance(x, (int, np.integer)):
                    ws.write_number(2 + i, col + j, int(x), fmt)
                elif isinstance(x, (float, np.floating)):
                    if np.isinf(x):
                        ws.write_string(2 + i, col + j, "inf" if x > 0 else "-inf")
                    else:
                        ws.write_number(2 + i, col + j, float(x), fmt)
                else:
                    ws.write_string(2 + i, col + j, str(x))
        layout.append(dict(label=b_["label"], title=b_["title"], start=col, end=col + len(df_.columns) - 1, n_rows=int(len(df_)),
                           columns=[{"name": c, "definition": b_["defs"][c]} for c in df_.columns]))
        col += len(df_.columns) + 1
    wb.close()
    return path, layout


man = {"generated_by": THIS, "variant": DR.VARIANT, "note": "Mouse parts of the v3 Source Data layout rebuilt from the mirror (stage 3 B1). "
       "'sheets' follows the format of v3/source_data_manifest.json (column definitions per v3 sheet and panel); 'parts' gives the block layout.",
       "counts": dict(cw_called=NCW, cw_down=NS["down"], cw_up=NS["up"], pb=NPB, pb_down=NPBD, pb_up=NPBU, pn=N_PN, universe5=len(DS.universe5())),
       "sheets": [], "parts": {}, "checks": CHECKS}
for part, blocks in BLOCKS.items():
    path, layout = write_part(part, blocks)
    panels = collections.OrderedDict()
    for L_ in layout:
        p_ = panels.setdefault(L_["label"], {"label": L_["label"], "columns": []})
        seen = {c["name"] for c in p_["columns"]}
        p_["columns"] += [c for c in L_["columns"] if c["name"] not in seen]
    man["sheets"].append({"sheet": SHEET(part), "panels": list(panels.values())})
    man["parts"][part] = {"file": path, "blocks": layout, "sources": sorted(SOURCES[part])}
    print(f"wrote {path}: " + ", ".join(f"{L_['label'] or '-'}:{L_['n_rows']}" for L_ in layout))
json.dump(man, open(f"{OUTD}/source_data_manifest_DR.json", "w"), indent=1, ensure_ascii=False, default=lambda o: o.item() if hasattr(o, "item") else str(o))
nf = sum(not c["ok"] for c in CHECKS)
L = [f"# Mouse Source Data parts rebuilt from the {DR.VARIANT} mirror (build_parts_dr.py)", "",
     f"Counts of the mirror: cell-wise {NCW} ({NS['down']} lower, {NS['up']} higher in mdx52); pseudo-bulk {NPB} ({NPBD}, {NPBU}); PN_L6_Htr2c {N_PN:,} nuclei; expressed universe {len(DS.universe5()):,}.", "",
     "| Part | Block | Columns | Rows | Title |", "|---|---|---|---:|---|"]
for part, info in man["parts"].items():
    for L_ in info["blocks"]:
        L.append(f"| {part} | {L_['label'] or 'single'} | {L_['start']}-{L_['end']} | {L_['n_rows']:,} | {L_['title'][:110]} |")
L += ["", f"## Consistency checks: {len(CHECKS)}, failed {nf}", ""] + [f"- {'ok' if c['ok'] else 'FAILED'}: {c['part']} {c['panel']} {c['what']}" + ("" if c["ok"] else f" ({c['detail']})") for c in CHECKS]
L += ["", "## Sources per part (mirror: = the mirror of the variant; Analysis/ = an input that does not depend on the mouse data)", ""]
L += [f"- {part}: " + "; ".join(info["sources"]) for part, info in man["parts"].items()]
open(f"{OUTD}/report_parts_DR.md", "w").write("\n".join(L) + "\n")
print(f"checks {len(CHECKS)} failed {nf}")
sys.exit(1 if nf else 0)
