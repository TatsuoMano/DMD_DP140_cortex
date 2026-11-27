#!/usr/bin/env python3.13
"""Source Data for Supplementary Figures S10-S18 (manuscript build), one xlsx per figure.

Every value is read from the primary output files the panel scripts read (listed per panel in
source_data_manifest_c.json). Nothing is typed in by hand except the legend values that are
checked against the blocks (LEGEND checks below; they are never written into a block).

Outputs
  candidate/source_data/parts/SuppFig10.xlsx ... SuppFig18.xlsx
  v3/source_data_manifest_c.json
  v3/report_D2c.md

Panel lettering: Figure S10 follows Figures/composite_nc_trial/FigureS10.yaml (new letters);
S11-S18 follow Figures/composite/FigureS1N.yaml.
Nothing under Analysis/, Doc/, Figures/ or Tables/ is written. Helper modules imported from
Analysis/2026-09-24_mgi_strict_orthology are used read-only (no bytecode is written).
"""
import sys
sys.dont_write_bytecode = True
import os, json, datetime, collections, re
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
import yaml
import xlsxwriter

ROOT = (os.environ["DMD_ROOT"])
AN = f"{ROOT}/Analysis"
FIG = f"{ROOT}/Manuscript/Figures"
FFF = f"{FIG}/figures_for_final"
REV = f"{ROOT}/Manuscript/Reviews/nc_rebuild_2026-09-28"
OUTDIR = f"{REV}/candidate/source_data/parts"
MANIFEST = f"{REV}/v3/source_data_manifest_c.json"
REPORT = f"{REV}/v3/report_D2c.md"
THIS = os.path.abspath(__file__)
os.makedirs(OUTDIR, exist_ok=True)

# ------------------------------------------------------------------ primary files
RES0612 = f"{AN}/2026-06-12_server_analysis/results"
PB52 = f"{RES0612}/01_DESeq2_PB_mdx52_vs_WT.csv"
PB23 = f"{RES0612}/01_DESeq2_PB_mdx23_vs_WT.csv"
PBD = f"{RES0612}/01_DESeq2_PB_mdx23_vs_mdx52.csv"
CTSPEC = f"{RES0612}/03_cell_type_specificity.csv"
RI = f"{AN}/2026-04-27_results_inventory"
PERMOUSE = f"{RI}/S4_scCODA/S4_PN_L6_Htr2c_per_mouse_counts.csv"
F3 = f"{RI}/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"
CW23 = f"{RI}/mouse_sciRNAseq3/PN_L6_Htr2c_mdx23_vs_WT_mdx23_vs_WT.csv"
CW52 = f"{RI}/mouse_sciRNAseq3/PN_L6_Htr2c_mdx52_vs_WT_mdx52_vs_WT.csv"
SFARI_CSV = f"{RI}/public_gene_lists/SFARI/sfari_gene_20260428.csv"
TOP12 = f"{AN}/2026-09-03_full_reaudit/K_pb_modules/data/PB_top12_per_mouse_cpm.csv"
PERCELL = f"{AN}/2026-09-03_full_reaudit/K_pb_modules/data/per_cell_modules_all_celltypes.csv"
PA = f"{AN}/2026-06-19_additional_9_analyses/passA"
A1 = f"{PA}/A1_edgeR_QLF_mdx23_vs_mdx52.csv"
A2 = f"{PA}/A2_NEBULA_mdx23_vs_mdx52.csv"
A3 = f"{PA}/A3_fgsea_GOBP_mouse.csv"
VEL = f"{RI}/public_gene_lists/Velmeshev_2019_ASD/velmeshev_2019_HTR2C_subcluster_significant.csv"
PBTIERS = f"{AN}/2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv"
EXPR = f"{AN}/2026-09-03_full_reaudit/B_expressed_universe/expressed_universe_baseMean5.txt"
VELMOD = f"{AN}/2026-09-03_full_reaudit/L_panel_data/data/velmeshev_L56_modules.csv"
MGI = f"{AN}/2026-09-24_mgi_strict_orthology"
HYPER = f"{MGI}/results/enrichment_hypergeom.tsv"
MNULL = f"{MGI}/results/s17b_matched_null.tsv"
ORTHO_MAP = f"{MGI}/results/orthology_map.tsv"
HGNC_TXT = f"{MGI}/data/hgnc_complete_set.txt"
GANDAL_GENE = f"{MGI}/results/gandal_gene_table.tsv"
GANDAL_TESTS = f"{MGI}/results/gandal_tests.tsv"
S13B_ORTH = f"{MGI}/results/s13b_down31_orthologs.tsv"
SCDRS = f"{AN}/2026-09-24_scdrs_magma_mgi/results/group_g500_c10000_mgi.tsv"
MAGMA = f"{AN}/2026-09-24_scdrs_magma_mgi/results/MAGMA_136_test_mgi.csv"
GANDAL = f"{AN}/2026-06-19_additional_9_analyses/gandal_2022/Gandal2018_TableS1_Microarray_MetaAnalyses.csv"
CC = f"{AN}/2026-09-07_cellchat_rerun/data"
LRA = f"{AN}/2026-06-19_additional_9_analyses/results/results_S11/S11_LR_dotdata_PN_L6_Htr2c_by_genotype.csv"
LRB = f"{AN}/2026-06-19_additional_9_analyses/results/results_S11/S11_ligand_dotdata_by_celltype.csv"

# ------------------------------------------------------------------ bookkeeping
FIGS = collections.OrderedDict()   # figure name -> list of block dicts
CHECKS = []                        # legend checks
MISSING = []


def add(fig, label, title, df, defs, sources, script, notes="", hard_coded=None):
    assert list(df.columns) == list(defs), (fig, label, list(df.columns), list(defs))
    FIGS.setdefault(fig, []).append(dict(label=label, title=title, df=df.reset_index(drop=True), defs=defs,
                                         sources=sources, script=script, notes=notes,
                                         hard_coded=hard_coded or [], schematic=False))


def sig(v, n):
    """Round to n significant digits."""
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return v
    if v == 0:
        return 0.0
    return float(f"{v:.{n}g}")


def chk(fig, panel, item, legend, computed, ok=None, digits=None):
    """Record one legend check. legend: the legend's value (number or text); computed: from the block."""
    if ok is None:
        if isinstance(legend, (int, float)) and not isinstance(legend, bool):
            if digits is None:
                ok = computed == legend
            else:
                ok = sig(float(computed), digits) == float(legend)
        else:
            ok = str(computed) == str(legend)
    if isinstance(computed, float):
        cs = f"{computed:.4g}"
    else:
        cs = str(computed)
    CHECKS.append(dict(figure=fig, panel=panel, item=item, legend=str(legend), computed=cs, match=bool(ok)))


def bh(p):
    return multipletests(np.asarray(p, float), method="fdr_bh")[1]


def fnum(s):
    return pd.to_numeric(s, errors="coerce")


def prov(path):
    j = json.load(open(path + ".prov.json"))
    s = j.get("script")
    return s.get("path") if isinstance(s, dict) else s


# =========================================================================================
# Figure S10 (composite_nc_trial letters: A counts, B Venn, C cell types, D volcanos, E scatter, F LOO)
# =========================================================================================
F = "SuppFig10"
S10P = f"{FIG}/composite_nc_trial/panels"
sc_a = prov(f"{S10P}/s10a_per_mouse_pn_counts.pdf")
sc_b = prov(f"{S10P}/s10b_3set_venn.pdf")
sc_c = prov(f"{S10P}/s10c_celltype_landscape.pdf")
sc_d = prov(f"{S10P}/s10d_vsWT_volcanos.pdf")
sc_e = prov(f"{FFF}/Fig03/fig3e_log2fc_scatter.pdf")
sc_f = prov(f"{S10P}/s10f_loo_reproducibility.pdf")

# ---- a: PN_L6_Htr2c nuclei per animal
pm = pd.read_csv(PERMOUSE)
pm = pm[pm.Condition.isin(["WT", "mdx23", "mdx52"])].copy()
order = ["WT", "mdx23", "mdx52"]
pm["Condition"] = pd.Categorical(pm.Condition, order)
pm = pm.sort_values(["Condition", "Sample"])
groups = [pm.loc[pm.Condition == g, "n_cells"].values for g in order]
kw = stats.kruskal(*groups)
rows = [dict(r="animal", Animal=s, Genotype=str(c), N=int(n)) for s, c, n in zip(pm.Sample, pm.Condition, pm.n_cells)]
df = pd.DataFrame(rows)
df.columns = ["Row type", "Animal", "Genotype", "PN_L6_Htr2c nuclei"]
df["Genotype total nuclei"] = np.nan
df["Genotype mean nuclei per animal (line)"] = np.nan
df["Test"] = None
df["Test statistic (H)"] = np.nan
df["Test p value"] = np.nan
for g, ys in zip(order, groups):
    df.loc[len(df)] = ["genotype summary", None, g, np.nan, int(ys.sum()), float(ys.mean()), None, np.nan, np.nan]
df.loc[len(df)] = ["test", None, "WT, mdx23, mdx52", np.nan, np.nan, np.nan,
                   "Kruskal–Wallis, animals as units (n=4 per genotype)", float(kw.statistic), float(kw.pvalue)]
defs = {"Row type": "animal: one point of the panel; genotype summary: the number printed above each group and the black line; test: the test in the panel title",
        "Animal": "Animal identifier", "Genotype": "WT, mdx23 or mdx52",
        "PN_L6_Htr2c nuclei": "Number of PN_L6_Htr2c nuclei from this animal",
        "Genotype total nuclei": "Sum over the four animals of the genotype (number above the group)",
        "Genotype mean nuclei per animal (line)": "Mean over the four animals (black horizontal line)",
        "Test": "Statistical test", "Test statistic (H)": "Kruskal–Wallis H", "Test p value": "Kruskal–Wallis p value"}
add(F, "a", "Supplementary Fig. 10a. PN_L6_Htr2c nuclei per animal by genotype, with genotype totals and the Kruskal–Wallis test",
    df, defs, [PERMOUSE], sc_a)
tot = {g: int(y.sum()) for g, y in zip(order, groups)}
chk(F, "a", "WT nuclei", 1481, tot["WT"]); chk(F, "a", "mdx23 nuclei", 1095, tot["mdx23"]); chk(F, "a", "mdx52 nuclei", 906, tot["mdx52"])
chk(F, "a", "Kruskal–Wallis p", 0.23, float(kw.pvalue), digits=2)

# ---- b: three-contrast Venn
cons = [("mdx52 vs WT", PB52), ("mdx23 vs WT", PB23), ("mdx23 vs mdx52", PBD)]
tabs, sets = {}, {}
for lab, p in cons:
    d = pd.read_csv(p)
    d["padj"] = fnum(d["padj"]); d["log2FoldChange"] = fnum(d["log2FoldChange"])
    tabs[lab] = d.set_index("gene")
    sets[lab] = set(d.loc[(d.padj < 0.05) & (d.log2FoldChange.abs() > 0.25), "gene"].astype(str))
union = sorted(set.union(*sets.values()))
REGION = {(1, 0, 0): "mdx52-vs-WT only", (0, 1, 0): "mdx23-vs-WT only", (0, 0, 1): "mdx23-vs-mdx52 only",
          (1, 1, 0): "mdx52-vs-WT and mdx23-vs-WT only", (1, 0, 1): "mdx52-vs-WT and mdx23-vs-mdx52 only",
          (0, 1, 1): "mdx23-vs-WT and mdx23-vs-mdx52 only", (1, 1, 1): "all three"}
rows = []
for g in union:
    key = tuple(int(g in sets[l]) for l, _ in cons)
    r = {"Gene": g}
    for (l, _), k in zip(cons, key):
        r[f"In {l} set"] = bool(k)
    r["Venn region"] = REGION[key]
    for l, _ in cons:
        r[f"{l} log2 fold change"] = float(tabs[l].at[g, "log2FoldChange"])
        r[f"{l} adjusted p value"] = float(tabs[l].at[g, "padj"])
    rows.append(r)
df = pd.DataFrame(rows)
defs = {"Gene": "Mouse gene symbol"}
for l, _ in cons:
    defs[f"In {l} set"] = f"TRUE if the gene reaches padj<0.05 and |log2FC|>0.25 in the per-mouse pseudo-bulk DESeq2 {l} contrast (PN_L6_Htr2c)"
defs["Venn region"] = "Region of the three-set diagram the gene falls in"
for l, _ in cons:
    defs[f"{l} log2 fold change"] = f"DESeq2 log2 fold change, {l} (first genotype over second)"
    defs[f"{l} adjusted p value"] = f"DESeq2 Benjamini–Hochberg adjusted p value, {l}; empty = not computed (independent filtering)"
add(F, "b", "Supplementary Fig. 10b. One row per gene in any of the three pseudo-bulk DESeq2 sets (padj<0.05, |log2FC|>0.25): set membership, diagram region, and the DESeq2 estimates",
    df, defs, [PB52, PB23, PBD], sc_b,
    notes="Region counts of the diagram = counts of the 'Venn region' column. Union of the three sets.")
chk(F, "b", "mdx52-vs-WT genes", 70, len(sets["mdx52 vs WT"]))
chk(F, "b", "mdx23-vs-WT genes", 7, len(sets["mdx23 vs WT"]))
chk(F, "b", "mdx23-vs-mdx52 genes", 50, len(sets["mdx23 vs mdx52"]))
g17 = sorted((sets["mdx23 vs mdx52"] & sets["mdx52 vs WT"]) - sets["mdx23 vs WT"])
L17 = sorted("Adam23, Cdyl2, Cntnap5b, Galnt9, Hivep1, Lrrk2, Maml3, Pamr1, Pde10a, Pdzd2, Pitpnm2, Ppm1e, Ptk2, Rock2, Sgsm1, Sipa1l1, Spred2".split(", "))
chk(F, "b", "17 genes in direct and mdx52-vs-WT, not mdx23-vs-WT (count)", 17, len(g17))
chk(F, "b", "the 17 gene names", ", ".join(L17), ", ".join(g17))

# ---- c: cell-wise DEGs per cell type
ct = pd.read_csv(CTSPEC)
ct = ct[ct.n_sig_DEG > 0].copy()
ct["is_pn"] = ct.cell_type.str.startswith("PN")
ct = ct.sort_values(["is_pn", "n_sig_DEG"], ascending=[False, False])
cls = np.where(ct.cell_type == "PN_L6_Htr2c", "PN_L6_Htr2c", np.where(ct.is_pn, "other excitatory PN", "non-PN"))
rho = stats.spearmanr(ct.n_cells, ct.n_sig_DEG)
df = pd.DataFrame({"Row type": "cell type", "Cell type": ct.cell_type.values, "Bar color class": cls,
                   "Nuclei in cell type": ct.n_cells.astype(int).values,
                   "Cell-wise DEGs (bar height)": ct.n_sig_DEG.astype(int).values,
                   "DEGs higher in mdx23 (lower in mdx52)": ct.n_up.astype(int).values,
                   "DEGs higher in mdx52": ct.n_down.astype(int).values,
                   "Rank by DEG count": ct.n_sig_DEG.rank(ascending=False, method="min").astype(int).values,
                   "Test": None, "Spearman rho": np.nan, "Test p value": np.nan, "Cell types in test": np.nan})
df.loc[len(df)] = ["test", None, None, np.nan, np.nan, np.nan, np.nan, np.nan,
                   "Spearman rank correlation, nuclei per type against DEG count", float(rho.statistic), float(rho.pvalue), len(ct)]
defs = {"Row type": "cell type: one bar; test: correlation of the bar heights with cell-type size (legend value, not drawn)",
        "Cell type": "mPFC cell type", "Bar color class": "Bar color: red PN_L6_Htr2c, pink other excitatory projection neurons, gray non-PN",
        "Nuclei in cell type": "Nuclei of the cell type across the 12 animals",
        "Cell-wise DEGs (bar height)": "Genes at Seurat Bonferroni-adjusted p<0.05 in the cell-wise mdx23-vs-mdx52 FindMarkers test (Wilcoxon, min.pct 0.1, logfc.threshold 0.25)",
        "DEGs higher in mdx23 (lower in mdx52)": "Of the DEGs, avg_log2FC>0 (mdx23 over mdx52)",
        "DEGs higher in mdx52": "Of the DEGs, avg_log2FC<0",
        "Rank by DEG count": "Rank among the 19 tested types (1 = most DEGs)",
        "Test": "Statistical test", "Spearman rho": "Spearman rank correlation coefficient",
        "Test p value": "Two-sided p value", "Cell types in test": "Number of cell types"}
add(F, "c", "Supplementary Fig. 10c. One row per cell type: number of cell-wise mdx23-vs-mdx52 DEGs (bar), nuclei per type, and the Spearman correlation between them",
    df, defs, [CTSPEC], sc_c,
    notes="Ependymal (90 nuclei) was not tested (types under 100 nuclei were skipped), so 19 of 20 types. The Spearman test is not saved in any output; it is computed here from the same table.")
ctr = ct.set_index("cell_type")
rk = ct.n_sig_DEG.rank(ascending=False, method="min").astype(int).values
rkd = dict(zip(ct.cell_type, rk))
for nm, v in [("PN_L6_IT", 323), ("PN_L23_IT", 230), ("Microglia", 224), ("PN_L6_Htr2c", 136), ("Astrocyte", 134)]:
    chk(F, "c", f"{nm} DEGs", v, int(ctr.at[nm, "n_sig_DEG"]))
chk(F, "c", "PN_L6_Htr2c rank (sixth)", 6, int(rkd["PN_L6_Htr2c"]))
chk(F, "c", "types tested", 19, len(ct))
chk(F, "c", "Spearman rho", 0.86, float(rho.statistic), digits=2)

# ---- d: vs-WT volcanos
f3 = pd.read_csv(F3)
eff = dict(zip(f3.gene, f3.dp140_effect))
rows = []
thr = {}
for lab, p in [("mdx23 vs WT", PB23), ("mdx52 vs WT", PB52)]:
    d = pd.read_csv(p)
    X = fnum(d.log2FoldChange); P = fnum(d.pvalue); Qv = fnum(d.padj)
    Y = np.where(P > 0, -np.log10(P.where(P > 0)), 0.0)
    T = float(np.nanmax(P[Qv < 0.05]))
    thr[lab] = T
    e = d.gene.map(eff).fillna("")
    sigcls = np.where(e == "DP140_loss_Down", "cell-wise signature, lower in mdx52 (Down)",
                      np.where(e == "DP140_loss_Up", "cell-wise signature, higher in mdx52 (Up)", "other gene"))
    keep = np.isfinite(X)
    part = pd.DataFrame({"Row type": "gene", "Contrast": lab, "Gene": d.gene.astype(str), "DESeq2 log2 fold change (x)": X,
                         "-log10 p (y)": Y, "p value": P, "Adjusted p value": Qv, "Point class": sigcls,
                         "Past padj<0.05 boundary without padj": (P <= T) & Qv.isna(),
                         "Boundary raw p (dotted line)": np.nan})[keep]
    rows.append(part)
    rows.append(pd.DataFrame([{"Row type": "boundary", "Contrast": lab, "Gene": None, "DESeq2 log2 fold change (x)": np.nan,
                               "-log10 p (y)": -np.log10(T), "p value": np.nan, "Adjusted p value": np.nan,
                               "Point class": None, "Past padj<0.05 boundary without padj": None,
                               "Boundary raw p (dotted line)": T}]))
df = pd.concat(rows, ignore_index=True)
defs = {"Row type": "gene: one point; boundary: the horizontal dotted line (largest raw p among the contrast's padj<0.05 genes). The vertical dotted lines are at log2FC=-0.25 and 0.25",
        "Contrast": "Per-mouse pseudo-bulk DESeq2 contrast in PN_L6_Htr2c (left panel mdx23 vs WT, right panel mdx52 vs WT)",
        "Gene": "Mouse gene symbol",
        "DESeq2 log2 fold change (x)": "DESeq2 log2 fold change, mutant over wild type (x axis)",
        "-log10 p (y)": "-log10 of the DESeq2 raw p value (y axis); 0 where p is missing or 0, as drawn",
        "p value": "DESeq2 raw p value; empty = not computed (outlier filtering)",
        "Adjusted p value": "DESeq2 Benjamini–Hochberg adjusted p value; empty = not computed (independent filtering or outlier)",
        "Point class": "Highlight: the 136-gene cell-wise signature, Down (113) orange, Up (23) green; other genes gray",
        "Past padj<0.05 boundary without padj": "TRUE if the raw p is at or below the boundary but the gene has no adjusted p",
        "Boundary raw p (dotted line)": "Largest raw p among genes with padj<0.05 (the dotted line)"}
add(F, "d", "Supplementary Fig. 10d. One row per gene and contrast: auxiliary mdx23-vs-WT and mdx52-vs-WT pseudo-bulk volcanos with the 136-gene cell-wise signature marked, and the padj<0.05 boundary of each contrast",
    df, defs, [PB23, PB52, F3], sc_d,
    notes="Genes without a log2 fold change (not drawn) are omitted.")
for lab in ["mdx23 vs WT", "mdx52 vs WT"]:
    sub = df[(df.Contrast == lab) & (df["Row type"] == "gene")]
    chk(F, "d", f"{lab}: Down highlighted", 113, int((sub["Point class"].str.contains("Down")).sum()))
    chk(F, "d", f"{lab}: Up highlighted", 23, int((sub["Point class"].str.contains("Up")).sum()))
chk(F, "d", "mdx23 vs WT boundary p", 2.8e-6, thr["mdx23 vs WT"], digits=2)
chk(F, "d", "mdx52 vs WT boundary p", 7.8e-4, thr["mdx52 vs WT"], digits=2)
sub = df[(df.Contrast == "mdx52 vs WT") & (df["Row type"] == "gene")]
chk(F, "d", "mdx52 vs WT: genes past boundary with no padj", 4, int(sub["Past padj<0.05 boundary without padj"].sum()))

# ---- e: log2FC scatter (cell-wise FindMarkers, vs WT)
d23 = pd.read_csv(CW23).drop_duplicates("gene").set_index("gene").avg_log2FC.astype(float)
d52 = pd.read_csv(CW52).drop_duplicates("gene").set_index("gene").avg_log2FC.astype(float)
SET136 = set(f3.loc[f3.dp140_effect != "NS", "gene"])
sf = pd.read_csv(SFARI_CSV, dtype=str)
SFARI_UP = set(sf.loc[sf["gene-score"].isin(["1", "2"]), "gene-symbol"].str.upper())
common = sorted(set(d23.index) & set(d52.index))
x = d23[common].values; y = d52[common].values
inset = np.array([g in SET136 for g in common]); issf = np.array([g in SET136 and g.upper() in SFARI_UP for g in common])
lab_idx = set(np.argsort(-np.abs(y - x) * issf)[:8])
df = pd.DataFrame({"Gene": common, "log2FC mdx23 vs WT (x)": x, "log2FC mdx52 vs WT (y)": y,
                   "In 136-gene cell-wise signature": inset, "SFARI Score 1 or 2 within the signature": issf,
                   "Labeled in panel": [i in lab_idx for i in range(len(common))],
                   "Point class": np.where(issf, "signature, SFARI Score 1+2 (yellow)", np.where(inset, "signature (red)", "other (gray)"))})
defs = {"Gene": "Mouse gene symbol",
        "log2FC mdx23 vs WT (x)": "Seurat FindMarkers avg_log2FC, mdx23 over WT, PN_L6_Htr2c nuclei (x axis)",
        "log2FC mdx52 vs WT (y)": "Seurat FindMarkers avg_log2FC, mdx52 over WT, PN_L6_Htr2c nuclei (y axis)",
        "In 136-gene cell-wise signature": "TRUE if the gene is in the 136-gene cell-wise mdx23-vs-mdx52 signature",
        "SFARI Score 1 or 2 within the signature": "TRUE if in the signature and the uppercased symbol is a SFARI Score 1 or 2 gene (release 2026-04-28)",
        "Labeled in panel": "TRUE for the eight SFARI genes farthest from the diagonal, which carry a text label",
        "Point class": "Point color class"}
add(F, "e", "Supplementary Fig. 10e. One row per gene tested in both vs-WT contrasts: cell-wise log2 fold change, mdx23 vs WT against mdx52 vs WT, with the 136-gene signature and its SFARI Score 1+2 members",
    df, defs, [CW23, CW52, F3, SFARI_CSV], sc_e,
    notes="The panel's dashed line is y = x. Genes are those present in both FindMarkers output tables.")
chk(F, "e", "genes tested in both contrasts", 2909, len(common))
chk(F, "e", "signature genes present in both", 132, int(inset.sum()))
chk(F, "e", "SFARI Score 1+2 genes highlighted", 30, int(issf.sum()))

# ---- f: leave-one-mouse-out
t12 = pd.read_csv(TOP12)
samples = sorted(t12.Sample.unique())


def ratio(sub):
    m = sub.groupby("Condition").cpm.mean()
    return np.log2((m["mdx23"] + 1) / (m["mdx52"] + 1))


full = t12.groupby("gene").apply(ratio, include_groups=False).sort_values()
loo = pd.DataFrame({s: t12[t12.Sample != s].groupby("gene").apply(ratio, include_groups=False) for s in samples}).loc[full.index]
kept = (np.sign(loo).eq(np.sign(full), axis=0)).all(axis=1)
rows = []
for g in full.index:
    rows.append(dict(g=g, s="none (all 12 animals)", t="all animals (red tick)", v=float(full[g]), k=bool(kept[g])))
    for s in samples:
        rows.append(dict(g=g, s=s, t="leave-one-mouse-out subset (gray point)", v=float(loo.at[g, s]), k=bool(kept[g])))
df = pd.DataFrame(rows)
df.columns = ["Gene", "Animal left out", "Point type", "log2 ratio of mean CPM plus one, mdx23 over mdx52", "Gene keeps direction in all 12 subsets"]
defs = {"Gene": "One of the 12 top genes of Figure 3C (y axis, ordered by the all-animal ratio)",
        "Animal left out": "Animal excluded from the subset; 'none' = all 12 animals",
        "Point type": "Red tick (all animals) or gray point (subset)",
        "log2 ratio of mean CPM plus one, mdx23 over mdx52": "log2((mean per-animal CPM in mdx23 + 1)/(mean per-animal CPM in mdx52 + 1)) over the animals in the subset (x axis)",
        "Gene keeps direction in all 12 subsets": "TRUE if the sign in every subset equals the all-animal sign"}
add(F, "f", "Supplementary Fig. 10f. One row per gene and subset: log2 ratio of mean per-animal CPM, mdx23 over mdx52, for the 12 top genes over all animals and in each leave-one-mouse-out subset",
    df, defs, [TOP12], sc_f,
    notes="Subsets that leave out a WT animal change neither mean and repeat the all-animal value.")
chk(F, "f", "genes keeping direction in all 12 subsets", 12, int(kept.sum()))
chk(F, "f", "subsets", 12, len(samples))

# =========================================================================================
# Figure S11 (edgeR-QLF, NEBULA, fgsea)
# =========================================================================================
F = "SuppFig11"
sc = prov(f"{FFF}/SupFig12/sfig12_de_A.pdf")
a1 = pd.read_csv(A1); a2 = pd.read_csv(A2); a3 = pd.read_csv(A3)
sigA = a1[a1.dp140_dir != "NS"]
insA = sigA[sigA.in_set136.astype(str).str.upper() == "TRUE"]
pbd = pd.read_csv(PBD); pbd["padj"] = fnum(pbd.padj)
pb50 = set(pbd.loc[pbd.padj < 0.05, "gene"])
df = pd.DataFrame({"Bar": ["tested", "FDR<0.05 and |log2FC|>0.25", "also in the 136-gene set"],
                   "Genes (bar height)": [len(a1), len(sigA), len(insA)],
                   "Gene symbols": [None, ", ".join(sigA.gene), ", ".join(insA.gene)]})
defs = {"Bar": "Bar of the panel", "Genes (bar height)": "Number of genes (log-scale y axis)",
        "Gene symbols": "Genes in the bar (for the two small bars)"}
add(F, "a", "Supplementary Fig. 11a. edgeR-QLF on the per-animal pseudo-bulk matrix, mdx23 vs mdx52 in PN_L6_Htr2c: genes tested, significant, and significant within the 136-gene signature",
    df, defs, [A1], sc,
    notes="Significance = edgeR FDR<0.05 with |log2FC|>0.25 (dp140_dir column not NS). The per-gene edgeR table (6,702 rows) is the source file.")
chk(F, "a", "genes tested", 6702, len(a1)); chk(F, "a", "significant genes", 5, len(sigA))
chk(F, "a", "significant gene names", ", ".join(sorted("Maml3, Nr4a1, Pamr1, Nr4a3, Rassf3".split(", "))), ", ".join(sorted(sigA.gene)))
chk(F, "a", "of which in the 136-gene signature", 4, len(insA))
chk(F, "a", "of which among the 50 pseudo-bulk DESeq2 genes", 3, len(set(sigA.gene) & pb50))
mm = a1.merge(pbd[["gene", "log2FoldChange"]], on="gene")
rho_e = stats.spearmanr(mm.log2FC_mdx23_vs_mdx52, fnum(mm.log2FoldChange), nan_policy="omit").statistic
chk(F, "a", "Spearman rho, edgeR vs DESeq2 effect sizes", 0.94, float(rho_e), digits=2)

conv = collections.Counter(int(float(v)) for v in a2.convergence)
codes = sorted(conv)
nfail = sum(conv[c] for c in codes if c < -10)
df = pd.DataFrame({"NEBULA convergence code": codes, "Genes (bar height)": [conv[c] for c in codes],
                   "Class": ["converged (code >= -10)" if c >= -10 else "failed (code <= -20)" for c in codes]})
defs = {"NEBULA convergence code": "Convergence code returned by NEBULA for the gene (x axis)",
        "Genes (bar height)": "Number of genes with the code (y axis)",
        "Class": "Converged (blue) or convergence failure (gray)"}
conv_ok = a2[a2.convergence.astype(float) >= -10]
q_conv = bh(conv_ok.p_mdx52)
add(F, "b", "Supplementary Fig. 11b. NEBULA nucleus-level mixed model (animal as subject), mdx23 vs mdx52 in PN_L6_Htr2c: number of genes per convergence code",
    df, defs, [A2], sc,
    notes=f"Among the converged genes, Benjamini–Hochberg over their p_mdx52 gives a minimum q of {q_conv.min():.3f} (legend value, not drawn).")
chk(F, "b", "genes", 9089, len(a2)); chk(F, "b", "genes failing", 4783, nfail)
chk(F, "b", "percent failing", 52.6, 100 * nfail / len(a2), digits=3)
chk(F, "b", "genes converging", 4306, len(conv_ok))
chk(F, "b", "minimum BH q over converged genes", 0.71, float(q_conv.min()), digits=2)

df = a3[["pathway", "size", "ES", "NES", "pval", "padj"]].copy()
df.columns = ["GO biological-process set", "Set size", "Enrichment score", "Normalized enrichment score", "p value", "Adjusted p value (histogram value)"]
defs = {"GO biological-process set": "Mouse GO biological-process gene set (MSigDB m5)",
        "Set size": "Genes of the set in the ranking", "Enrichment score": "fgsea enrichment score",
        "Normalized enrichment score": "fgsea normalized enrichment score",
        "p value": "fgsea p value", "Adjusted p value (histogram value)": "fgsea Benjamini–Hochberg adjusted p value; the histogram (40 equal-width bins over the observed range) counts these values; dashed line at 0.05"}
padj = fnum(a3.padj).dropna()
add(F, "c", "Supplementary Fig. 11c. One row per GO biological-process set: ranked-list GSEA (fgsea) on the edgeR-QLF ranking; the histogram shows the adjusted p values",
    df, defs, [A3], sc)
chk(F, "c", "sets tested", 2358, len(padj)); chk(F, "c", "sets at padj<0.05", 0, int((padj < 0.05).sum()))
chk(F, "c", "minimum padj", 0.63, float(padj.min()), digits=2)

# =========================================================================================
# Figure S12 (covariate sensitivity of PB Down-31)
# =========================================================================================
F = "SuppFig12"
sc = prov(f"{FFF}/Fig03/sfig_qc_A.pdf")
d = pd.read_csv(PERCELL)
d = d[d.celltype42 == "PN_L6_Htr2c"].copy()
d["log_nCount"] = np.log10(d.nCount_RNA)
d["Condition"] = pd.Categorical(d.Condition, ["mdx23", "WT", "mdx52"])
corr = d[["PB_Down31", "log_nCount", "percent.mt", "IEG"]].corr()
NM = {"PB_Down31": "PB Down-31 module score", "log_nCount": "log10 UMI count", "percent.mt": "mitochondrial percent", "IEG": "immediate-early-gene score"}
rows = []
for a in corr.index:
    for b in corr.columns:
        rows.append({"Row type": "correlation", "Variable (row)": NM[a], "Variable (column)": NM[b], "Pearson r": float(corr.at[a, b])})
cr = pd.DataFrame(rows)
nuc = pd.DataFrame({"Row type": "nucleus", "Nucleus barcode": d.cell.values, "Animal": d.Sample.values, "Genotype": d.Condition.astype(str).values,
                    "PB Down-31 module score": d.PB_Down31.values, "UMI count": d.nCount_RNA.values, "log10 UMI count": d.log_nCount.values,
                    "Mitochondrial percent": d["percent.mt"].values, "Immediate-early-gene score": d.IEG.values})
df = pd.concat([cr, nuc], ignore_index=True)
df = df[["Row type", "Variable (row)", "Variable (column)", "Pearson r", "Nucleus barcode", "Animal", "Genotype",
         "PB Down-31 module score", "UMI count", "log10 UMI count", "Mitochondrial percent", "Immediate-early-gene score"]]
defs = {"Row type": "correlation: one cell of the 4 x 4 matrix; nucleus: one PN_L6_Htr2c nucleus (the data the correlations are computed on, n=3,482)",
        "Variable (row)": "Matrix row", "Variable (column)": "Matrix column", "Pearson r": "Pearson correlation over the 3,482 nuclei (cell color and printed value)",
        "Nucleus barcode": "Nucleus identifier", "Animal": "Animal", "Genotype": "WT, mdx23 or mdx52",
        "PB Down-31 module score": "Per-nucleus score of the module of 31 pseudo-bulk genes lower in mdx52 than in mdx23",
        "UMI count": "UMI count of the nucleus", "log10 UMI count": "log10 of the UMI count",
        "Mitochondrial percent": "Percentage of UMIs from mitochondrial genes",
        "Immediate-early-gene score": "Per-nucleus score of Fos, Fosb, Jun, Junb, Egr1, Egr2, Egr3, Arc, Npas4, Nr4a1 and Ier2"}
add(F, "a", "Supplementary Fig. 12a. Per-nucleus Pearson correlations among the PB Down-31 module score, log10 UMI count, mitochondrial percent and the immediate-early-gene score, with the per-nucleus values (PN_L6_Htr2c, n=3,482)",
    df, defs, [PERCELL], sc)
chk(F, "a", "nuclei", 3482, len(d))
chk(F, "a", "r(module, log10 UMI)", 0.68, float(corr.at["PB_Down31", "log_nCount"]), digits=2)
chk(F, "a", "r(module, mito)", -0.03, float(corr.at["PB_Down31", "percent.mt"]), digits=1)
chk(F, "a", "r(module, IEG)", 0.09, float(corr.at["PB_Down31", "IEG"]), digits=1)

m0 = smf.ols("PB_Down31 ~ C(Condition, Treatment('mdx23'))", d).fit()
m1 = smf.ols("PB_Down31 ~ C(Condition, Treatment('mdx23')) + log_nCount + Q('percent.mt') + IEG", d).fit()
k52 = [c for c in m0.params.index if "mdx52" in c][0]
ag = d.groupby(["Sample", "Condition"], observed=True).agg(PB_Down31=("PB_Down31", "mean"), log_nCount=("log_nCount", "mean"),
                                                          mt=("percent.mt", "mean"), IEG=("IEG", "mean"), n=("PB_Down31", "size")).reset_index()
ag = ag[ag.Condition.isin(["mdx23", "mdx52"])].copy(); ag["is52"] = (ag.Condition == "mdx52").astype(float)
pa0 = sm.OLS(ag.PB_Down31, sm.add_constant(ag[["is52"]])).fit()
pa1 = sm.OLS(ag.PB_Down31, sm.add_constant(ag[["is52", "log_nCount", "mt", "IEG"]])).fit()
rows = []
for lvl, lab, mdl, key, hw, dfr, n in [
        ("per nucleus", "unadjusted", m0, k52, 1.96 * m0.bse[k52], m0.df_resid, int(m0.nobs)),
        ("per nucleus", "adjusted for log10 UMI, mitochondrial percent, IEG score", m1, k52, 1.96 * m1.bse[k52], m1.df_resid, int(m1.nobs)),
        ("per animal", "unadjusted", pa0, "is52", stats.t.isf(0.025, pa0.df_resid) * pa0.bse["is52"], pa0.df_resid, int(pa0.nobs)),
        ("per animal", "adjusted for log10 UMI, mitochondrial percent, IEG score", pa1, "is52", stats.t.isf(0.025, pa1.df_resid) * pa1.bse["is52"], pa1.df_resid, int(pa1.nobs))]:
    b = float(mdl.params[key]); se = float(mdl.bse[key])
    rows.append({"Row type": "model estimate (bar)", "Level": lvl, "Model": lab, "Beta, mdx52 vs mdx23": b,
                 "Reduction in mdx52 (-beta, bar height)": -b, "Standard error": se, "95% interval half-width": float(hw),
                 "Beta 95% interval lower": b - hw, "Beta 95% interval upper": b + hw, "p value": float(mdl.pvalues[key]),
                 "Residual degrees of freedom": float(dfr), "Units in model": n,
                 "Animal": None, "Genotype": None, "Nuclei": np.nan, "Mean PB Down-31 module score": np.nan,
                 "Mean log10 UMI count": np.nan, "Mean mitochondrial percent": np.nan, "Mean IEG score": np.nan})
for _, r in ag.sort_values(["Condition", "Sample"]).iterrows():
    rows.append({"Row type": "animal mean (per-animal model input)", "Level": "per animal", "Model": None, "Beta, mdx52 vs mdx23": np.nan,
                 "Reduction in mdx52 (-beta, bar height)": np.nan, "Standard error": np.nan, "95% interval half-width": np.nan,
                 "Beta 95% interval lower": np.nan, "Beta 95% interval upper": np.nan, "p value": np.nan,
                 "Residual degrees of freedom": np.nan, "Units in model": np.nan,
                 "Animal": r.Sample, "Genotype": str(r.Condition), "Nuclei": int(r.n), "Mean PB Down-31 module score": float(r.PB_Down31),
                 "Mean log10 UMI count": float(r.log_nCount), "Mean mitochondrial percent": float(r.mt), "Mean IEG score": float(r.IEG)})
df = pd.DataFrame(rows)
defs = {"Row type": "model estimate (bar): one bar; animal mean: one of the eight animals entering the per-animal models (per-nucleus inputs are in panel a)",
        "Level": "per nucleus (red bars, n=3,482 nuclei of all three genotypes, reference mdx23) or per animal (gray bars, eight mdx23 and mdx52 animals)",
        "Model": "Covariates in the linear model", "Beta, mdx52 vs mdx23": "OLS coefficient of mdx52 relative to mdx23",
        "Reduction in mdx52 (-beta, bar height)": "-beta, the bar height (positive = lower in mdx52)",
        "Standard error": "Standard error of beta",
        "95% interval half-width": "Error bar half-width: 1.96 x SE per nucleus; t(0.975, residual df) x SE per animal",
        "Beta 95% interval lower": "beta minus the half-width", "Beta 95% interval upper": "beta plus the half-width",
        "p value": "Two-sided t-test p value of beta (printed above the per-animal bars only)",
        "Residual degrees of freedom": "Residual degrees of freedom of the model", "Units in model": "Nuclei or animals in the model",
        "Animal": "Animal", "Genotype": "mdx23 or mdx52", "Nuclei": "PN_L6_Htr2c nuclei of the animal",
        "Mean PB Down-31 module score": "Mean module score over the animal's nuclei", "Mean log10 UMI count": "Mean log10 UMI count",
        "Mean mitochondrial percent": "Mean mitochondrial percent", "Mean IEG score": "Mean immediate-early-gene score"}
add(F, "b", "Supplementary Fig. 12b. Reduction of the PB Down-31 module in mdx52 relative to mdx23 (-beta) in unadjusted and covariate-adjusted linear models, per nucleus and per animal, with the per-animal inputs",
    df, defs, [PERCELL], sc,
    notes="Recomputed here with the panel script's models (_S4_qc_sensitivity_PB.py); that script also writes S4_covariate_sensitivity_PB.csv under Analysis/, which was not run or written.")
chk(F, "b", "per-nucleus beta unadjusted", -0.31, float(m0.params[k52]), digits=2)
chk(F, "b", "per-nucleus beta adjusted", -0.25, float(m1.params[k52]), digits=2)
chk(F, "b", "per-animal beta unadjusted", -0.34, float(pa0.params["is52"]), digits=2)
chk(F, "b", "per-animal p unadjusted", 0.0023, float(pa0.pvalues["is52"]), digits=2)
chk(F, "b", "per-animal residual df unadjusted", 6, int(pa0.df_resid))
chk(F, "b", "per-animal beta adjusted", -0.24, float(pa1.params["is52"]), digits=2)
chk(F, "b", "per-animal p adjusted", 0.0075, float(pa1.pvalues["is52"]), digits=2)
chk(F, "b", "per-animal residual df adjusted", 3, int(pa1.df_resid))
pr = df[df["Row type"].str.startswith("model") & (df.Level == "per animal")]
chk(F, "b", "per-animal 95% interval unadjusted", "-0.51 to -0.18", f"{pr.iloc[0]['Beta 95% interval lower']:.2f} to {pr.iloc[0]['Beta 95% interval upper']:.2f}")
chk(F, "b", "per-animal 95% interval adjusted", "-0.36 to -0.12", f"{pr.iloc[1]['Beta 95% interval lower']:.2f} to {pr.iloc[1]['Beta 95% interval upper']:.2f}")

# =========================================================================================
# Figure S13 (Velmeshev)
# =========================================================================================
F = "SuppFig13"
sc = prov(f"{FFF}/Fig04/sfig_velm_A.pdf")
velraw = [r.strip().upper() for r in pd.read_csv(VEL).iloc[:, 0].dropna().astype(str) if r.strip()]
vel_all = set(velraw)
g50_all = set(pd.read_csv(PBTIERS).gene.str.strip().str.upper())
EXPRESSED = set(l.strip() for l in open(EXPR) if l.strip())
vel = vel_all & EXPRESSED; g50 = g50_all & EXPRESSED
inter = sorted(vel & g50)
N = len(EXPRESSED); K = len(g50); n = len(vel); k = len(inter)
expv = K * n / N
ph = float(stats.hypergeom.sf(k - 1, N, K, n)) if k > 0 else 1.0
rows = [{"Row type": "bar", "Item": "observed overlap", "Genes": k, "Universe genes (N)": N, "50-gene set in universe (K)": K,
         "Velmeshev DEGs in universe (n)": n, "Hypergeometric p value": ph, "Gene": None, "In expressed universe": None,
         "In the 50-gene set": None, "In Velmeshev HTR2C+ DEGs": None},
        {"Row type": "bar", "Item": "expected by chance (K x n / N)", "Genes": expv, "Universe genes (N)": N, "50-gene set in universe (K)": K,
         "Velmeshev DEGs in universe (n)": n, "Hypergeometric p value": np.nan, "Gene": None, "In expressed universe": None,
         "In the 50-gene set": None, "In Velmeshev HTR2C+ DEGs": None}]
for g in sorted(vel_all | g50_all):
    rows.append({"Row type": "gene", "Item": None, "Genes": np.nan, "Universe genes (N)": np.nan, "50-gene set in universe (K)": np.nan,
                 "Velmeshev DEGs in universe (n)": np.nan, "Hypergeometric p value": np.nan, "Gene": g,
                 "In expressed universe": g in EXPRESSED, "In the 50-gene set": g in g50_all, "In Velmeshev HTR2C+ DEGs": g in vel_all})
df = pd.DataFrame(rows)
defs = {"Row type": "bar: one bar of the panel; gene: one gene of either input set (the data the overlap is counted on)",
        "Item": "Bar", "Genes": "Bar height: number of overlapping genes, or the number expected by chance",
        "Universe genes (N)": "Genes expressed in PN_L6_Htr2c (baseMean >= 5), uppercased mouse symbols",
        "50-gene set in universe (K)": "Pseudo-bulk mdx23-vs-mdx52 genes (padj<0.05) in the universe",
        "Velmeshev DEGs in universe (n)": "Velmeshev 2019 HTR2C+ sub-cluster ASD DEGs whose symbol is in the universe",
        "Hypergeometric p value": "One-sided hypergeometric p value of the observed overlap (1 when the overlap is 0)",
        "Gene": "Uppercased gene symbol", "In expressed universe": "TRUE if in the 7,687-gene expressed universe",
        "In the 50-gene set": "TRUE if among the 50 pseudo-bulk genes", "In Velmeshev HTR2C+ DEGs": "TRUE if among the 63 Velmeshev DEGs"}
add(F, "a", "Supplementary Fig. 13a. Overlap between the 50 pseudo-bulk Dp140-loss genes and the Velmeshev 2019 HTR2C+ sub-cluster ASD DEGs in the expressed-gene universe: observed, expected, hypergeometric p, and the gene lists",
    df, defs, [VEL, PBTIERS, EXPR], sc,
    notes="The panel's provenance sidecar lists no inputs; the sources are the files the script reads. Human symbols are matched to uppercased mouse symbols, as in the panel script.")
chk(F, "a", "Velmeshev DEGs", 63, len(vel_all)); chk(F, "a", "Velmeshev DEGs in universe", 51, n)
chk(F, "a", "overlap", 0, k); chk(F, "a", "expected overlap", 0.33, expv, digits=2); chk(F, "a", "hypergeometric p", 1, ph, digits=2)

v = pd.read_csv(VELMOD)
v = v[v.HTR2C > 0]
don = v.groupby(["individual", "diagnosis"]).agg(m=("PB_Down31", "mean"), n=("PB_Down31", "size")).reset_index()
c_ = don[don.diagnosis == "Control"].m.values; a_ = don[don.diagnosis == "ASD"].m.values
mw = stats.mannwhitneyu(c_, a_)
don["diagnosis"] = pd.Categorical(don.diagnosis, ["Control", "ASD"])
don = don.sort_values(["diagnosis", "individual"])
rows = [{"Row type": "donor", "Donor": str(r.individual), "Diagnosis": str(r.diagnosis), "HTR2C-expressing L5/6 nuclei": int(r.n),
         "Mean PB Down-31 module score": float(r.m), "Group mean (line)": np.nan, "Donors in group": np.nan, "Test": None,
         "Mann–Whitney U": np.nan, "Test p value": np.nan} for r in don.itertuples()]
for g, vals in [("Control", c_), ("ASD", a_)]:
    rows.append({"Row type": "group", "Donor": None, "Diagnosis": g, "HTR2C-expressing L5/6 nuclei": int(don.loc[don.diagnosis == g, "n"].sum()),
                 "Mean PB Down-31 module score": np.nan, "Group mean (line)": float(vals.mean()), "Donors in group": len(vals), "Test": None,
                 "Mann–Whitney U": np.nan, "Test p value": np.nan})
rows.append({"Row type": "test", "Donor": None, "Diagnosis": "Control vs ASD", "HTR2C-expressing L5/6 nuclei": np.nan,
             "Mean PB Down-31 module score": np.nan, "Group mean (line)": np.nan, "Donors in group": np.nan,
             "Test": "two-sided Mann–Whitney, donors as units", "Mann–Whitney U": float(mw.statistic), "Test p value": float(mw.pvalue)})
df = pd.DataFrame(rows)
defs = {"Row type": "donor: one point; group: the black line; test: the test in the panel title",
        "Donor": "Velmeshev 2019 donor identifier", "Diagnosis": "Control or ASD",
        "HTR2C-expressing L5/6 nuclei": "L5/6 excitatory nuclei with HTR2C > 0 from the donor (or group)",
        "Mean PB Down-31 module score": "Mean over the donor's nuclei of the PB Down-31 module score (MGI one-to-one human orthologs, log-normalized expression)",
        "Group mean (line)": "Mean of the donor means", "Donors in group": "Number of donors",
        "Test": "Statistical test", "Mann–Whitney U": "U statistic (Control first)", "Test p value": "Two-sided p value"}
add(F, "b", "Supplementary Fig. 13b. Per-donor mean PB Down-31 module score in HTR2C-expressing L5/6 neurons of the Velmeshev 2019 dataset, control against ASD, with the Mann–Whitney test",
    df, defs, [VELMOD], sc,
    notes="Module scores were computed on ncnp-trx40 from the Velmeshev L5/6 object (extract_panel_data.R); the per-nucleus scores are the source file. Ortholog membership of the module: Analysis/2026-09-24_mgi_strict_orthology/results/s13b_down31_orthologs.tsv.")
chk(F, "b", "control donors", 16, len(c_)); chk(F, "b", "ASD donors", 15, len(a_))
chk(F, "b", "control mean", 0.825, float(c_.mean()), digits=3); chk(F, "b", "ASD mean", 0.808, float(a_.mean()), digits=3)
chk(F, "b", "Mann–Whitney p", 0.31, float(mw.pvalue), digits=2)
o31 = pd.read_csv(S13B_ORTH, sep="\t")
chk(F, "b", "module genes with a strict one-to-one ortholog (of 31)", 31, int((o31.strict_human_symbol.fillna("") != "").sum()),
    ok=None)
CHECKS[-1]["item"] += " [legend: 30 of 31 scored because LARGE1 is LARGE in the dataset; the scoring itself is server-side]"

# =========================================================================================
# Figure S14 (enrichment sensitivity)
# =========================================================================================
F = "SuppFig14"
sc = prov(f"{FFF}/Fig04/sfig_enr_A.pdf")
h = pd.read_csv(HYPER, sep="\t")
QN = {"cellwise136": "136-gene cell-wise signature", "PB50": "50-gene pseudo-bulk set (padj<0.05)"}
RN = {"SFARI": "SFARI Score 1+2", "SynGO": "SynGO (all)", "GENCC": "GenCC NDD"}
h = h[(h["mode"] == "strict_keepU") & h["query"].isin(QN) & h["reference"].isin(RN)].copy()
assert len(h) == 6
h["qo"] = h["query"].map(list(QN).index); h["ro"] = h["reference"].map(list(RN).index)
h = h.sort_values(["ro", "qo"])
df = pd.DataFrame({"Reference set": h.reference.map(RN).values, "Query set": h["query"].map(QN).values,
                   "Query genes (n)": h.n.astype(int).values, "Universe genes (N)": h.N.astype(int).values,
                   "Reference genes in universe (K)": h.K.astype(int).values, "Overlap (hits)": h.hits.astype(int).values,
                   "Expected overlap": h.expected.values, "Fold enrichment (label)": h.fold.values,
                   "Hypergeometric p value": h.p.values, "-log10 p (bar height)": -np.log10(h.p.values),
                   "Overlapping genes": h.hit_genes.fillna("").values})
defs = {"Reference set": "Curated human gene set (x axis group)", "Query set": "Bar: gray the 136-gene cell-wise signature, red the 50 pseudo-bulk genes",
        "Query genes (n)": "Query genes", "Universe genes (N)": "Genes expressed in PN_L6_Htr2c (baseMean >= 5); genes without an MGI strict one-to-one ortholog stay as non-members",
        "Reference genes in universe (K)": "Reference genes reached through MGI strict one-to-one orthologs within the universe",
        "Overlap (hits)": "Query genes in the reference set", "Expected overlap": "K x n / N",
        "Fold enrichment (label)": "Observed over expected overlap (printed above the bar)",
        "Hypergeometric p value": "One-sided hypergeometric p value, unadjusted",
        "-log10 p (bar height)": "-log10 of the hypergeometric p (y axis); dashed line at p=0.05",
        "Overlapping genes": "Overlapping genes as listed in the source table"}
add(F, "a", "Supplementary Fig. 14a. SFARI, SynGO and GenCC overlaps of the 136-gene cell-wise signature and the 50 pseudo-bulk genes in the 7,687-gene expressed universe (hypergeometric)",
    df, defs, [HYPER], sc, notes="Mode strict_keepU of the 2026-09-24 MGI strict orthology run (the panel script's default).")
H = {(r.reference, r["query"]): r for _, r in h.iterrows()}
chk(F, "a", "universe", 7687, int(h.N.iloc[0]))
for ref, q, fo, p_ in [("SFARI", "cellwise136", 2.55, 1.2e-6), ("SFARI", "PB50", 1.85, 0.063), ("SynGO", "cellwise136", 2.64, 6.2e-14),
                       ("SynGO", "PB50", 1.95, 0.005), ("GENCC", "cellwise136", 1.82, 5.8e-4), ("GENCC", "PB50", 1.12, 0.44)]:
    chk(F, "a", f"{ref} {q} fold", fo, float(H[ref, q].fold), digits=3)
    chk(F, "a", f"{ref} {q} p", p_, float(H[ref, q].p), digits=(1 if p_ == 0.005 else 2))
chk(F, "a", "136 genes in universe", 136, int(H["SFARI", "cellwise136"].n))

nl = pd.read_csv(MNULL, sep="\t")
BN = {"SFARI": "SFARI Score 1+2", "SynGO": "SynGO (all)", "SynGO_post_only": "SynGO postsynaptic-only", "GENCC": "GenCC NDD"}
nl = nl[(nl["mode"] == "strict_keepU") & (nl.universe_thr == 1) & nl.reference.isin(BN)].copy()
assert len(nl) == 4 and (nl.n_query == 136).all()
nl["o"] = nl.reference.map(list(BN).index); nl = nl.sort_values("o")
df = pd.DataFrame({"Reference set": nl.reference.map(BN).values, "Observed genes of the 136 (dark bar)": nl.observed.astype(int).values,
                   "Mean over 10,000 expression-matched random sets (light bar)": nl.null_mean.values,
                   "Fold versus matched sets (label)": nl.fold.values, "Empirical p value (label)": nl.empirical_p.values,
                   "Genes random sets are drawn from": nl.universe_n.astype(int).values, "Query genes": nl.n_query.astype(int).values})
defs = {"Reference set": "Curated human gene set (x axis)", "Observed genes of the 136 (dark bar)": "Genes of the 136-gene signature annotated to the resource",
        "Mean over 10,000 expression-matched random sets (light bar)": "Mean annotated count over 10,000 random 136-gene sets with the same distribution over 20 baseMean bins",
        "Fold versus matched sets (label)": "Observed over matched-set mean", "Empirical p value (label)": "Empirical p value against the 10,000 matched sets, unadjusted",
        "Genes random sets are drawn from": "Genes with baseMean >= 1 in PN_L6_Htr2c", "Query genes": "Signature genes"}
add(F, "b", "Supplementary Fig. 14b. Genes of the 136-gene signature annotated to each resource against the mean of 10,000 expression-matched random 136-gene sets, with fold and empirical p",
    df, defs, [MNULL], sc, notes="Mode strict_keepU, random sets drawn from the 11,077 genes with baseMean >= 1 (the panel script's default --null-thr 1). The 10,000 individual draws are not saved in the source table.")
NB = nl.set_index("reference")
chk(F, "b", "matched-set universe", 11077, int(nl.universe_n.iloc[0]))
for ref, fo, p_, dg in [("SFARI", 0.91, 0.77, 2), ("SynGO", 1.21, 0.03, 1), ("SynGO_post_only", 1.07, 0.40, 2), ("GENCC", 0.90, 0.79, 2)]:
    chk(F, "b", f"{ref} fold", fo, float(NB.at[ref, "fold"]), digits=2 if fo < 1 else 3)
    chk(F, "b", f"{ref} empirical p", p_, float(NB.at[ref, "empirical_p"]), digits=dg)

# =========================================================================================
# Figure S15 (scDRS, MAGMA)
# =========================================================================================
F = "SuppFig15"
sc_a = prov(f"{FFF}/Fig04/fig4_scDRS_per_celltype.pdf")
sc_b = prov(f"{FFF}/Fig04/fig4_MAGMA_136gene.pdf")
g = pd.read_csv(SCDRS, sep="\t")
g["q"] = bh(g.assoc_mcp)
g["rank"] = g.assoc_mcz.rank(ascending=False, method="min").astype(int)
g["cls"] = np.where(g.group == "PN_L6_Htr2c", "PN_L6_Htr2c", np.where(g.group.str.startswith("PN_"), "other excitatory PN", "IN / glia / non-neuronal"))
g = g.sort_values("assoc_mcz", ascending=False)
pn = g[g.group.str.startswith("PN_")].assoc_mcz.values; ot = g[~g.group.str.startswith("PN_")].assoc_mcz.values
mwc = stats.mannwhitneyu(pn, ot, alternative="greater")
df = pd.DataFrame({"Row type": "cell type", "Cell type": g.group.values, "Bar color class": g.cls.values, "Nuclei scored": g.n_cell.astype(int).values,
                   "Control gene sets": g.n_ctrl.astype(int).values, "Monte Carlo z (bar length)": g.assoc_mcz.values,
                   "Monte Carlo p value": g.assoc_mcp.values, "BH q value (20 types)": g.q.values, "Rank by z": g["rank"].values,
                   "Asterisk (Monte Carlo p<0.05)": (g.assoc_mcp < 0.05).values,
                   "Test": None, "Mean z, projection-neuron types": np.nan, "Mean z, other types": np.nan, "Mann–Whitney U": np.nan, "Test p value": np.nan})
df.loc[len(df)] = ["test", None, None, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, None,
                   "one-sided Mann–Whitney, six PN types above the other 14, cell types as units", float(pn.mean()), float(ot.mean()),
                   float(mwc.statistic), float(mwc.pvalue)]
defs = {"Row type": "cell type: one bar; test: the class-level comparison in the legend (not drawn)",
        "Cell type": "mPFC cell type", "Bar color class": "Bar color: red PN_L6_Htr2c, pink other excitatory PN, gray the rest",
        "Nuclei scored": "Nuclei of the type scored by scDRS", "Control gene sets": "scDRS control gene sets",
        "Monte Carlo z (bar length)": "scDRS group-analysis association Monte Carlo z (assoc_mcz), x axis",
        "Monte Carlo p value": "scDRS association Monte Carlo p value (assoc_mcp)",
        "BH q value (20 types)": "Benjamini–Hochberg q over the 20 cell types", "Rank by z": "Rank of the type by z (1 = highest)",
        "Asterisk (Monte Carlo p<0.05)": "TRUE if the bar carries an asterisk",
        "Test": "Statistical test", "Mean z, projection-neuron types": "Mean z of the six PN types", "Mean z, other types": "Mean z of the other 14 types",
        "Mann–Whitney U": "U statistic (PN first)", "Test p value": "One-sided p value"}
add(F, "a", "Supplementary Fig. 15a. One row per cell type: scDRS ASD disease-relevance Monte Carlo z and p, BH q over the 20 types, and the class-level Mann–Whitney test",
    df, defs, [SCDRS], sc_a, notes="scDRS group analysis, 500 disease genes, 10,000 control sets, MGI strict one-to-one orthologs (2026-09-24 run). BH q and the class test are computed here from the same table.")
G = g.set_index("group")
chk(F, "a", "cell types", 20, len(g))
chk(F, "a", "mean z PN", 1.82, float(pn.mean()), digits=3); chk(F, "a", "mean z others", -0.82, float(ot.mean()), digits=2)
chk(F, "a", "class Mann–Whitney one-sided p", 5.2e-5, float(mwc.pvalue), digits=2)
top7 = list(g.group.iloc[:7])
chk(F, "a", "PN types among top seven", 6, sum(c.startswith("PN_") for c in top7))
chk(F, "a", "IN_Vip rank", 6, int(G.at["IN_Vip", "rank"]))
chk(F, "a", "PN_L6_Htr2c rank", 2, int(G.at["PN_L6_Htr2c", "rank"]))
chk(F, "a", "PN_L6_Htr2c Monte Carlo p", 0.035, float(G.at["PN_L6_Htr2c", "assoc_mcp"]), digits=2)
chk(F, "a", "PN_L6_IT BH q", 0.010, float(G.at["PN_L6_IT", "q"]), digits=2)
chk(F, "a", "PN_L6_Htr2c BH q", 0.28, float(G.at["PN_L6_Htr2c", "q"]), digits=2)
chk(F, "a", "types with BH q<0.05", "PN_L6_IT", ", ".join(g.group[g.q < 0.05]))

mg = pd.read_csv(MAGMA)
NICE = {"DP140_loss_136": "136-gene set", "DP140_Down_113": "Down arm (113)", "DP140_Up_23": "Up arm (23)"}
mg = mg[mg.VARIABLE.isin(NICE)].copy()
df = pd.DataFrame({"Gene set": mg.VARIABLE.map(NICE).values, "MAGMA variable": mg.VARIABLE.values, "Genes mapped": mg.NGENES.astype(int).values,
                   "Beta (point)": mg.BETA.values, "Standard error": mg.SE.values, "Beta minus SE (bar end)": (mg.BETA - mg.SE).values,
                   "Beta plus SE (bar end)": (mg.BETA + mg.SE).values, "Standardized beta": mg.BETA_STD.values, "p value (label)": mg.P.values})
defs = {"Gene set": "Gene set (y axis)", "MAGMA variable": "Variable name in the MAGMA output", "Genes mapped": "Genes of the set in the NCBI37.3 gene locations through MGI strict one-to-one orthologs",
        "Beta (point)": "MAGMA competitive gene-set beta (x axis)", "Standard error": "SE of beta",
        "Beta minus SE (bar end)": "Left end of the error bar", "Beta plus SE (bar end)": "Right end of the error bar",
        "Standardized beta": "MAGMA BETA_STD", "p value (label)": "MAGMA gene-set p value (printed)"}
add(F, "b", "Supplementary Fig. 15b. MAGMA competitive gene-set test (ASD GWAS) of the 136-gene signature and its Down and Up arms: beta, SE and p",
    df, defs, [MAGMA], sc_b)
M_ = mg.set_index("VARIABLE")
for vname, ng, p_, dg in [("DP140_loss_136", 134, 0.13, 2), ("DP140_Down_113", 111, 0.092, 2), ("DP140_Up_23", 23, 0.58, 2)]:
    chk(F, "b", f"{vname} genes mapped", ng, int(M_.at[vname, "NGENES"]))
    chk(F, "b", f"{vname} p", p_, float(M_.at[vname, "P"]), digits=dg)

# =========================================================================================
# Figure S16 (Gandal concordance)
# =========================================================================================
F = "SuppFig16"
sc = prov(f"{FFF}/Fig04/fig4_supp_Gandal_concordance.pdf")
sys.path.insert(0, MGI)
from analysis_00_orthology_map import load_map          # noqa: E402  (read-only; bytecode disabled)
from analysis_01_reference_sets import hgnc_sets        # noqa: E402
MAP = load_map().set_index("gene")
HG = pd.read_csv(HGNC_TXT, sep="\t", dtype=str, keep_default_na=False).set_index("hgnc_id")
SFARI_HGNC = set(hgnc_sets()["SFARI"])
f136 = f3[f3.dp140_effect != "NS"][["gene", "dp140_effect", "avg_log2FC"]].reset_index(drop=True)
f136["sign"] = f136.dp140_effect.map({"DP140_loss_Down": -1, "DP140_loss_Up": 1})
gd = pd.read_csv(GANDAL).reset_index(drop=True)
gd["_ent"] = gd["entrezgene"].map(lambda v: str(int(v)) if pd.notna(v) else "")
gd["_sym"] = gd["hgnc_symbol"].fillna("").astype(str).str.upper()
DIS = ["ASD", "SCZ", "BD"]
recs = []
for gene in f136.gene:
    hid = MAP["strict_human_hgnc"].get(gene, ""); hid = "" if pd.isna(hid) else hid
    r, route = [], ("no strict ortholog" if not hid else "unmatched")
    if hid:
        ens = HG["ensembl_gene_id"].get(hid, ""); ent = HG["entrez_id"].get(hid, "")
        syms = [HG["symbol"].get(hid, "").upper()] + [x.upper() for x in HG["prev_symbol"].get(hid, "").split("|") if x]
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
    rec = {"hid": hid, "hs": HG["symbol"].get(hid, "") if hid else "", "route": route, "sf": bool(hid) and hid in SFARI_HGNC,
           "grow": gd.at[i, "hgnc_symbol"] if i is not None else None}
    for dname in DIS:
        rec[f"{dname}_fc"] = float(gd.at[i, f"{dname}.beta_log2FC"]) if i is not None else np.nan
        rec[f"{dname}_fdr"] = float(gd.at[i, f"{dname}.FDR"]) if i is not None else np.nan
    recs.append(rec)
R = pd.DataFrame(recs)
gene_df = pd.DataFrame({"Row type": "gene", "Mouse gene": f136.gene.values, "Dp140-loss direction": np.where(f136.sign < 0, "lower in mdx52 (Down)", "higher in mdx52 (Up)"),
                        "Mouse avg_log2FC, mdx23 vs mdx52": f136.avg_log2FC.values, "Human ortholog (HGNC)": R.hs.values, "HGNC ID": R.hid.values,
                        "Gandal table join route": R.route.values, "SFARI Score 1+2 (by HGNC ID)": R.sf.values})
for dname in DIS:
    fc = R[f"{dname}_fc"]
    cc = np.where(fc.isna() | (fc == 0), np.nan, (np.sign(f136.sign.values) == np.sign(fc)).astype(float))
    gene_df[f"{dname} log2FC (Gandal 2018)"] = fc.values
    gene_df[f"{dname} FDR (Gandal 2018)"] = R[f"{dname}_fdr"].values
    gene_df[f"{dname} concordant"] = cc
# bar rows
bars = []
def cstats(mask, dname):
    c = gene_df.loc[mask, f"{dname} concordant"].dropna()
    n_, k_ = len(c), int(c.sum())
    return n_, k_, 100 * k_ / n_, stats.binomtest(k_, n_, 0.5).pvalue
full_mask = np.ones(len(gene_df), bool); sf_mask = gene_df["SFARI Score 1+2 (by HGNC ID)"].values
for setname, mask in [("136-gene cell-wise signature", full_mask), ("SFARI Score 1+2 members of the signature", sf_mask)]:
    for dname in DIS:
        n_, k_, pct, pb = cstats(mask, dname)
        bars.append({"Set (subpanel)": setname, "Disorder": dname, "Genes with an estimate": n_, "Concordant genes": k_,
                     "Percent concordant (bar height)": pct, "Binomial p value": pb})
B = pd.DataFrame(bars); B["BH q value (6 comparisons)"] = bh(B["Binomial p value"])
v_ = gene_df.dropna(subset=["ASD concordant"])
qa = float((v_["Dp140-loss direction"].str.startswith("lower")).mean()); qh = float((v_["ASD log2FC (Gandal 2018)"] < 0).mean())
EXP_ASD = 100 * (qa * qh + (1 - qa) * (1 - qh))
tab = pd.crosstab(v_["Dp140-loss direction"].str.startswith("lower"), v_["ASD log2FC (Gandal 2018)"] < 0)
fisher_p = float(stats.fisher_exact(tab.values).pvalue)
B["Expected percent under independence of sign margins (dotted segment)"] = np.nan
B["Fisher exact p value (sign association)"] = np.nan
B.loc[(B["Set (subpanel)"].str.startswith("136")) & (B.Disorder == "ASD"), "Expected percent under independence of sign margins (dotted segment)"] = EXP_ASD
B.loc[(B["Set (subpanel)"].str.startswith("136")) & (B.Disorder == "ASD"), "Fisher exact p value (sign association)"] = fisher_p
B.insert(0, "Row type", "bar")
df = pd.concat([B, gene_df], ignore_index=True)
cols = list(B.columns) + [c for c in gene_df.columns if c not in B.columns]
df = df[cols]
defs = {"Row type": "bar: one bar of the two subpanels; gene: one of the 136 signature genes (the data the bars are counted on)",
        "Set (subpanel)": "Left subpanel: the 136-gene signature; right subpanel: its SFARI Score 1+2 members",
        "Disorder": "ASD, schizophrenia (SCZ) or bipolar disorder (BD), bulk cortex microarray meta-analysis of Gandal 2018",
        "Genes with an estimate": "Signature genes whose ortholog has a nonzero log2FC for the disorder",
        "Concordant genes": "Genes whose disorder log2FC sign equals the Dp140-loss direction (Down: negative, Up: positive)",
        "Percent concordant (bar height)": "Concordant / genes with an estimate x 100 (dashed line at 50%)",
        "Binomial p value": "Two-sided binomial test against an even split of signs, unadjusted",
        "BH q value (6 comparisons)": "Benjamini–Hochberg q over the six disorder-by-set comparisons (legend value)",
        "Expected percent under independence of sign margins (dotted segment)": "Concordance expected from the two sign margins alone (full-set ASD bar only)",
        "Fisher exact p value (sign association)": "Two-sided Fisher exact test of mouse direction against ASD sign (full set, legend value)",
        "Mouse gene": "Mouse gene symbol", "Dp140-loss direction": "Direction in the cell-wise signature",
        "Mouse avg_log2FC, mdx23 vs mdx52": "Seurat FindMarkers avg_log2FC, mdx23 over mdx52",
        "Human ortholog (HGNC)": "MGI strict one-to-one human ortholog, HGNC approved symbol", "HGNC ID": "HGNC ID of the ortholog",
        "Gandal table join route": "How the ortholog was located in the Gandal table (Ensembl ID, else Entrez ID, else HGNC symbol)",
        "SFARI Score 1+2 (by HGNC ID)": "TRUE if the ortholog's HGNC ID is a SFARI Score 1 or 2 gene"}
for dname in DIS:
    defs[f"{dname} log2FC (Gandal 2018)"] = f"{dname} beta log2 fold change in Gandal 2018 Table S1"
    defs[f"{dname} FDR (Gandal 2018)"] = f"{dname} FDR in Gandal 2018 Table S1"
    defs[f"{dname} concordant"] = "1 concordant, 0 discordant, empty = no estimate"
add(F, "", "Supplementary Fig. 16. Directional concordance of the 136-gene cell-wise signature, and of its SFARI Score 1+2 members, with bulk-cortex differential expression in ASD, bipolar disorder and schizophrenia (Gandal 2018): bars and per-gene table",
    df, defs, [GANDAL, F3, SFARI_CSV, ORTHO_MAP, HGNC_TXT], sc,
    notes="Single-panel figure (no letter); the two subpanels are the 'Set (subpanel)' groups. The join repeats the panel script's (MGI strict one-to-one; Ensembl, else Entrez, else HGNC symbol); the panel script's A6_Gandal_cross_disorder.csv under Analysis/ was not rewritten.")
# cross-check with the saved tests of the orthology run
gt = pd.read_csv(GANDAL_TESTS, sep="\t"); gt = gt[(gt["mode"] == "strict") & (gt.route == "hybrid")]
for (setname, sub) in [("136-gene cell-wise signature", "full"), ("SFARI Score 1+2 members of the signature", "SFARI")]:
    for dname in DIS:
        a = B[(B["Set (subpanel)"] == setname) & (B.Disorder == dname)].iloc[0]; b = gt[(gt.subset == sub) & (gt.disorder == dname)].iloc[0]
        assert (a["Genes with an estimate"], a["Concordant genes"]) == (b.n, b.concordant), (setname, dname)
Bi = B.set_index(["Set (subpanel)", "Disorder"])
FS_, SS_ = "136-gene cell-wise signature", "SFARI Score 1+2 members of the signature"
for s_, dname, kk, nn, pct, p_, dq in [(FS_, "ASD", 84, 126, 66.7, 2.3e-4, 0.0013), (FS_, "BD", 75, 112, 67.0, 4.2e-4, 0.0013), (FS_, "SCZ", 68, 112, 60.7, 0.029, 0.059),
                                     (SS_, "ASD", 18, 28, 64.3, 0.18, 0.22), (SS_, "BD", 18, 25, 72.0, 0.043, 0.065), (SS_, "SCZ", 15, 25, 60.0, 0.42, 0.42)]:
    r_ = Bi.loc[(s_, dname)]
    tag = "full" if s_ == FS_ else "SFARI"
    chk(F, "", f"{tag} {dname} concordant/n", f"{kk}/{nn}", f"{int(r_['Concordant genes'])}/{int(r_['Genes with an estimate'])}")
    chk(F, "", f"{tag} {dname} percent", pct, float(r_["Percent concordant (bar height)"]), digits=3)
    chk(F, "", f"{tag} {dname} binomial p", p_, float(r_["Binomial p value"]), digits=2)
    chk(F, "", f"{tag} {dname} BH q", dq, float(r_["BH q value (6 comparisons)"]), digits=2)
for arm, kk, nn, pct in [("lower", 76, 103, 73.8), ("higher", 8, 23, 34.8)]:
    c = gene_df.loc[gene_df["Dp140-loss direction"].str.startswith(arm), "ASD concordant"].dropna()
    chk(F, "", f"ASD {arm} arm concordant/n", f"{kk}/{nn}", f"{int(c.sum())}/{len(c)}")
    chk(F, "", f"ASD {arm} arm percent", pct, 100 * c.mean(), digits=3)
chk(F, "", "expected ASD concordance under independence", 64.1, EXP_ASD, digits=3)
chk(F, "", "Fisher p", 0.44, fisher_p, digits=2)
asd = gene_df["ASD log2FC (Gandal 2018)"].dropna()
chk(F, "", "median |log2FC| ASD", 0.078, float(asd.abs().median()), digits=2)
chk(F, "", "ASD genes at FDR<0.05", 15, int((gene_df["ASD FDR (Gandal 2018)"] < 0.05).sum()))
chk(F, "", "genes with an ASD estimate", 126, len(asd))
chk(F, "", "genes with a SCZ estimate", 112, int(gene_df["SCZ concordant"].notna().sum()))
chk(F, "", "SFARI members of the signature", 30, int(sf_mask.sum()))

# =========================================================================================
# Figure S17 (CellChat differential circle plots)
# =========================================================================================
F = "SuppFig17"
sc = f"{AN}/2026-09-07_cellchat_rerun/server_scripts/render_diffcircle_panels.R"
NET = {(gt_, m): pd.read_csv(f"{CC}/matrices/net_{gt_}_{m}.csv", index_col=0) for gt_ in ["WT", "mdx23", "mdx52"] for m in ["count", "weight"]}
GS = {gt_: pd.read_csv(f"{CC}/matrices/groupsize_{gt_}.csv").set_index("cell_type").n_cells for gt_ in ["WT", "mdx23", "mdx52"]}
types = list(NET["WT", "count"].index)
node = {t: i + 1 for i, t in enumerate(types)}
LEG_MAX = {"count": {("mdx23", "WT"): 29, ("mdx52", "WT"): 39, ("mdx52", "mdx23"): 23},
           "weight": {("mdx23", "WT"): 3.30, ("mdx52", "WT"): 3.73, ("mdx52", "mdx23"): 1.96}}
JOBS = [("a", "mdx23", "WT", "count"), ("b", "mdx23", "WT", "weight"), ("c", "mdx52", "WT", "count"),
        ("d", "mdx52", "WT", "weight"), ("e", "mdx52", "mdx23", "count"), ("f", "mdx52", "mdx23", "weight")]
for lab, a, b, m in JOBS:
    A_, B_ = NET[a, m], NET[b, m]
    assert list(A_.index) == types and list(A_.columns) == types and list(B_.index) == types
    D = A_ - B_
    mx = float(D.abs().values.max())
    rows = []
    for s_ in types:
        for t_ in types:
            dv = float(D.at[s_, t_])
            rows.append({"Source node": node[s_], "Source cell type": s_, "Target node": node[t_], "Target cell type": t_,
                         f"{a} {m}": float(A_.at[s_, t_]), f"{b} {m}": float(B_.at[s_, t_]),
                         f"Difference, {a} minus {b} (edge)": dv,
                         "Edge color": "red (higher in first)" if dv > 0 else ("blue (lower in first)" if dv < 0 else "no edge"),
                         "Relative edge width (|difference| / panel maximum)": abs(dv) / mx})
    df = pd.DataFrame(rows)
    meas = "number of significant ligand-receptor interactions" if m == "count" else "sum of communication probabilities of the significant interactions"
    defs = {"Source node": "Node number of the sending cell type (anticlockwise from three o'clock, alphabetical)", "Source cell type": "Sending cell type",
            "Target node": "Node number of the receiving cell type", "Target cell type": "Receiving cell type",
            f"{a} {m}": f"CellChat {meas}, source to target, in {a}", f"{b} {m}": f"CellChat {meas}, source to target, in {b}",
            f"Difference, {a} minus {b} (edge)": "Drawn edge: first genotype minus second (0 = no edge; source equal to target is a self-loop)",
            "Edge color": "Red if higher in the first genotype, blue if lower",
            "Relative edge width (|difference| / panel maximum)": f"Edge width relative to the largest absolute difference in the panel ({mx:g})"}
    mname = "interaction count" if m == "count" else "interaction weight"
    add(F, lab, f"Supplementary Fig. 17{lab}. One row per source-target pair of the 20 cell types: CellChat {mname} in {a} and {b} and the difference ({a} minus {b}) drawn as edges",
        df, defs, [f"{CC}/matrices/net_{a}_{m}.csv", f"{CC}/matrices/net_{b}_{m}.csv"], sc,
        notes="Panels have no provenance sidecar; the six PDFs were rendered on ncnp-linux by render_diffcircle_panels.R from the CellChat objects, whose 20 x 20 matrices are exported to data/matrices (Analysis/2026-09-07_cellchat_rerun/README.md), and node numbers stamped by _S10C_stamp_node_numbers.py. netVisual_diffInteraction draws query minus reference (comparison = c(reference, query)). Node sizes are uniform.")
    chk(F, lab, f"largest |difference| ({a} vs {b}, {m})", LEG_MAX[m][a, b], mx, digits=(None if m == "count" else 3))
chk(F, "a-f", "cell types (nodes)", 20, len(types))
LEG_NODES = ("1 Astrocyte, 2 Endothelial, 3 Ependymal, 4 Fibroblast, 5 IN_Cck, 6 IN_Lamp5, 7 IN_Pvalb, 8 IN_Sst, 9 IN_Vip, 10 Meningeal, "
             "11 Microglia, 12 ODC, 13 OPC, 14 Pericyte, 15 PN_L23_IT, 16 PN_L4_IT, 17 PN_L5_IT, 18 PN_L6_CT, 19 PN_L6_Htr2c, 20 PN_L6_IT")
chk(F, "a-f", "node numbering key", LEG_NODES, ", ".join(f"{node[t]} {t}" for t in types))
COMM = {gt_: pd.read_csv(f"{CC}/tables/communication_{gt_}.csv") for gt_ in ["WT", "mdx52"]}
kc = ["source", "target", "interaction_name"]
jw = COMM["WT"][COMM["WT"].target == "PN_L6_Htr2c"].merge(COMM["mdx52"][COMM["mdx52"].target == "PN_L6_Htr2c"], on=kc, suffixes=("_wt", "_52"))
chk(F, "(legend text)", "interactions onto PN_L6_Htr2c scored in both WT and mdx52 / lower in mdx52", "386/417",
    f"{int((jw.prob_52 < jw.prob_wt).sum())}/{len(jw)}")
FIGS[F][0]["notes"] += f" Legend: 386 of 417 interactions onto PN_L6_Htr2c scored in both WT and mdx52 are lower in mdx52, recomputed from data/tables/communication_WT.csv and communication_mdx52.csv (not drawn)."

# =========================================================================================
# Figure S18 (ligand/receptor dot plots)
# =========================================================================================
F = "SuppFig18"
sc_a = prov(f"{FFF}/Fig07/sfig11_LR_dotplot_genotype.pdf")
sc_b = prov(f"{FFF}/SupFig11/S11_ligand_dotplot_by_celltype.pdf")
dA = pd.read_csv(LRA)
ngen = pm.groupby("Condition", observed=True).n_cells.sum()
genes_A = list(dict.fromkeys(dA.gene))
dA = dA[dA.group.isin(["WT", "mdx23", "mdx52"])].copy()
dA["go"] = dA.group.map(["WT", "mdx23", "mdx52"].index); dA["ge"] = dA.gene.map(genes_A.index)
dA = dA.sort_values(["go", "ge"])
df = pd.DataFrame({"Genotype (x)": dA.group.values, "Gene (y)": dA.gene.values, "Percent of nuclei expressing (point size)": dA.pct.values,
                   "Mean expression (de-logged)": dA.avg.values, "Scaled expression (color)": dA.avg_scaled.values,
                   "PN_L6_Htr2c nuclei in genotype": dA.group.map(ngen).astype(int).values})
defs = {"Genotype (x)": "Genotype, nuclei pooled over four animals", "Gene (y)": "Ligand or receptor gene of the top-ranked pathways",
        "Percent of nuclei expressing (point size)": "Percentage of PN_L6_Htr2c nuclei with at least one UMI of the gene",
        "Mean expression (de-logged)": "Mean of expm1(log-normalized expression) over the nuclei",
        "Scaled expression (color)": "z-score of log1p(mean expression) per gene across the three genotypes",
        "PN_L6_Htr2c nuclei in genotype": "Nuclei in the genotype (legend n; from the per-animal count table)"}
add(F, "a", "Supplementary Fig. 18a. One row per gene and genotype: percentage of PN_L6_Htr2c nuclei expressing and scaled mean expression of the ligand and receptor genes of the top-ranked pathways",
    df, defs, [LRA, PERMOUSE], sc_a,
    notes="Dot data written by _S11_cellchat_LR_dotplot.R on ncnp-linux (seurat_object_withCelltype.rds, NormalizeData). The nuclei column is taken from the per-animal count table of the same object.")
for gname, vv in [("WT", 1481), ("mdx23", 1095), ("mdx52", 906)]:
    chk(F, "a", f"{gname} nuclei", vv, int(ngen[gname]))

dB = pd.read_csv(LRB)
genes_B = list(dict.fromkeys(dB.gene))
cts = sorted(dB.group.unique(), key=lambda c: (0 if c.startswith("PN") else 1 if c.startswith("IN") else 2, c))
dB["co"] = dB.group.map(cts.index); dB["ge"] = dB.gene.map(genes_B.index)
dB = dB.sort_values(["co", "ge"])
df = pd.DataFrame({"Cell type (x)": dB.group.values, "Gene (y)": dB.gene.values, "Percent of nuclei expressing (point size)": dB.pct.values,
                   "Mean expression (de-logged)": dB.avg.values, "Scaled expression (color)": dB.avg_scaled.values,
                   "Wild-type nuclei in cell type": dB.group.map(GS["WT"]).astype(int).values})
defs = {"Cell type (x)": "mPFC cell type (x axis order: PN, IN, then others, alphabetical)", "Gene (y)": "Ligand gene",
        "Percent of nuclei expressing (point size)": "Percentage of the type's wild-type nuclei with at least one UMI of the gene",
        "Mean expression (de-logged)": "Mean of expm1(log-normalized expression) over the nuclei",
        "Scaled expression (color)": "z-score of log1p(mean expression) per gene across the 20 cell types",
        "Wild-type nuclei in cell type": "Wild-type nuclei of the type (legend n; from the CellChat group sizes of the wild-type object)"}
add(F, "b", "Supplementary Fig. 18b. One row per gene and cell type: percentage of wild-type nuclei expressing and scaled mean expression of the ligand genes across the 20 mPFC cell types",
    df, defs, [LRB, f"{CC}/matrices/groupsize_WT.csv"], sc_b,
    notes="Dot data written by _S11_cellchat_LR_dotplot.R (wild-type subset). The nuclei column comes from the CellChat group sizes (Analysis/2026-09-07_cellchat_rerun), built on the wild-type subset of the same object grouped by cell_type.")
nB = df.drop_duplicates("Cell type (x)")["Wild-type nuclei in cell type"]
chk(F, "b", "cell types", 20, len(cts)); chk(F, "b", "wild-type nuclei", 25614, int(nB.sum()))
chk(F, "b", "range of nuclei per type", "20 to 6,178", f"{int(nB.min())} to {int(nB.max()):,}")

# =========================================================================================
# composite coverage: every panel of the composite specs
# =========================================================================================
SPECS = {"SuppFig10": f"{FIG}/composite_nc_trial/FigureS10.yaml"}
for i in range(11, 19):
    SPECS[f"SuppFig{i}"] = f"{FIG}/composite/FigureS{i}.yaml"
spec_panels = {}
for fname, sp in SPECS.items():
    y = yaml.safe_load(open(sp))
    labs = []
    for row in y["rows"]:
        for cell in row:
            labs.append((str(cell.get("label", "")).lower(), os.path.normpath(os.path.join(os.path.dirname(sp), cell["file"]))))
    spec_panels[fname] = labs
    built = [b["label"] for b in FIGS[fname]]
    assert [l for l, _ in labs] == built, (fname, labs, built)

# =========================================================================================
# write workbooks
# =========================================================================================
SCI_PAT = re.compile(r"(p value|q value)", re.I)


def fmt_for(wb, col, series, cache):
    """Display format only; values are written unrounded."""
    vals = [float(z) for z in series.tolist()
            if isinstance(z, (int, float, np.integer, np.floating)) and not isinstance(z, (bool, np.bool_)) and np.isfinite(z)]
    if SCI_PAT.search(col):
        key, spec = "sci", "0.00E+00"
    elif vals and all(v.is_integer() for v in vals):
        key, spec = "int", "0"
    else:
        key, spec = "flt", "0.0000"
    if key not in cache:
        cache[key] = wb.add_format({"num_format": spec})
    return cache[key]


FIXED = datetime.datetime(2026, 9, 29, 0, 0, 0)
manifest = []
for fname, blocks in FIGS.items():
    path = f"{OUTDIR}/{fname}.xlsx"
    wb = xlsxwriter.Workbook(path, {"nan_inf_to_errors": False})
    wb.set_properties({"created": FIXED, "author": "build_source_data_c.py"})
    ws = wb.add_worksheet(fname)
    bold = wb.add_format({"bold": True}); cache = {}
    c0 = 0
    fig_entry = {"figure": fname.replace("SuppFig", "Supplementary Figure S"), "file": path, "panels": []}
    for b in blocks:
        df = b["df"]
        ws.write_string(0, c0, b["title"], bold)
        for j, col in enumerate(df.columns):
            ws.write_string(1, c0 + j, col, bold)
            s = df[col]
            f_ = fmt_for(wb, col, s, cache)
            for i, val in enumerate(s.tolist()):
                r = 2 + i
                if val is None or (isinstance(val, float) and np.isnan(val)):
                    continue
                if isinstance(val, (bool, np.bool_)):
                    ws.write_boolean(r, c0 + j, bool(val))
                elif isinstance(val, (int, np.integer)):
                    ws.write_number(r, c0 + j, int(val), f_)
                elif isinstance(val, (float, np.floating)):
                    if np.isinf(val):
                        ws.write_string(r, c0 + j, "inf" if val > 0 else "-inf")
                    else:
                        ws.write_number(r, c0 + j, float(val), f_)
                else:
                    ws.write_string(r, c0 + j, str(val))
        c0 += len(df.columns) + 1
        fig_entry["panels"].append({"label": b["label"], "title": b["title"], "n_rows": int(len(df)),
                                    "columns": [{"name": k, "definition": v} for k, v in b["defs"].items()],
                                    "sources": b["sources"], "script": b["script"], "hard_coded": b["hard_coded"],
                                    "schematic": b["schematic"], "notes": b["notes"],
                                    "composite_panel_file": dict(spec_panels[fname])[b["label"]] if b["label"] in dict(spec_panels[fname]) else None})
    wb.close()
    manifest.append(fig_entry)

man = {"builder": THIS, "composite_specs": SPECS, "figures": manifest, "missing": MISSING,
       "from_manuscript_text": [], "legend_checks": {"n": len(CHECKS), "n_mismatch": sum(not c["match"] for c in CHECKS)}}
json.dump(man, open(MANIFEST, "w"), indent=1, ensure_ascii=False)

# =========================================================================================
# report
# =========================================================================================
L = ["# Source Data S10-S18 (build_source_data_c.py)", "", "## (a) Rows and sources per panel", "",
     "| Figure | Panel | Rows | Sources | Panel script |", "|---|---|---|---|---|"]
for f_ in manifest:
    for p_ in f_["panels"]:
        L.append(f"| {f_['figure']} | {p_['label'] or '(single)'} | {p_['n_rows']} | {'<br>'.join(p_['sources'])} | {p_['script']} |")
L += ["", "## (b) Panels not built", "", "| Figure | Panel | Reason |", "|---|---|---|"]
if MISSING:
    for m in MISSING:
        L.append(f"| {m['figure']} | {m['panel']} | {m['reason']} |")
else:
    L.append("| (none) | | Every composite panel of S10-S18 has a block; no schematic panels |")
nm = [c for c in CHECKS if not c["match"]]
L += ["", f"## (c) Legend values against the blocks: {len(CHECKS)} checked, {len(nm)} mismatched", "",
      "| Figure | Panel | Item | Legend | Block | Match |", "|---|---|---|---|---|---|"]
for c in CHECKS:
    L.append(f"| {c['figure']} | {c['panel'] or '(single)'} | {c['item']} | {c['legend']} | {c['computed']} | {'yes' if c['match'] else 'NO'} |")
open(REPORT, "w").write("\n".join(L) + "\n")
print(f"figures {len(manifest)}; panels {sum(len(f_['panels']) for f_ in manifest)}; checks {len(CHECKS)}; mismatches {len(nm)}")
for c in nm:
    print("  MISMATCH", c)
