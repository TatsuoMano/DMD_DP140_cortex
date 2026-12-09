#!/usr/bin/env python3.13
"""Stage 3 B1 (2026-10-22): verification of the rebuilt Source Data against the R17 panels (read only).

1. Sidecar inputs against Source Data inputs, per mouse panel: for every panel of the v4 composites (yaml), the inputs recorded
   in its figprov sidecar (path and sha256) and the files the Source Data blocks of that panel are built from (SRC below, the
   files the builder code reads for the panel). A sidecar input "matches" when the Source Data reads the same file of the same
   mirror (same sha256); for the two server outputs read by the R17 copies from _fetched/ the placed mirror copy is compared by
   sha256. Files the builders opened are taken from the drpaths access logs of the last B1 run (rerun/_access_logs/).
2. Human sheets: Fig. 1, 2, Supplementary Fig. 1-7 and 8A-B equal the workbook before the rebuild (bak_before_DR), cell by cell.
3. Rows per sheet and panel (Contents) for the report, with the build letter -> final letter map of finalize_supp_files_v4.py.
4. Spot checks of panel values (R17_figures_report.md section 4) against cells of the workbook: SPOT below holds the quoted
   R17 text and the rounding it is printed with; the workbook value is read and rounded the same way.
Writes rerun/_run_logs/B1_verify_<variant>.json and prints the tables.
usage: python3.13 verify_sd.py --mirror main
"""
import sys, os, re, json, glob, hashlib, math, collections
sys.dont_write_bytecode = True
import yaml, openpyxl

V = sys.argv[sys.argv.index("--mirror") + 1] if "--mirror" in sys.argv else "main"
ROOT = (os.environ["DMD_ROOT"])
RERUN = f"{ROOT}/Analysis/2026-10-20_doublet_reanalysis/rerun"
MIR = RERUN if V == "main" else f"{ROOT}/Analysis/2026-10-20_doublet_reanalysis/rerun_{V}"
NC = f"{ROOT}/Manuscript/Reviews/nc_rebuild_2026-09-28"
WB = f"{NC}/candidate/source_data_v4/Source_Data.xlsx"
BAK = f"{NC}/candidate/source_data_v4.bak_before_DR/Source_Data.xlsx"
COMP = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4"
LET = json.load(open(f"{NC}/v4/relabel_map_v4_applied.json"))["map"]   # build letter -> final letter
INV = {k: {b: a for a, b in v.items()} for k, v in LET.items()}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


# ---------------------------------------------------------------- 1. sidecars against Source Data inputs
M = lambda r: f"{MIR}/{r}"
CW = "2026-09-29_cellwise_primary/results"
SIG = M("2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv")
PBT = M("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")
K = "2026-09-03_full_reaudit/K_pb_modules"
# (sheet, build letter) -> files the Source Data blocks of the panel are built from (the builder code; DR = build_parts_dr.py)
SRC = {
    ("Fig. 3", "B"): [M("2026-10-05_htr2c_subcluster_umap/data/PN_L6_Htr2c_subcluster_umap.csv"), M(f"{K}/data/PN_L6_Htr2c_subclusters_markers_modules.csv")],
    ("Fig. 3", "C"): [M(f"{K}/data/PN_L6_Htr2c_extra_genes.csv"), M("2026-09-15_pt_ct_markers/results/marker_detection_by_celltype.csv"), M(f"{K}/data/PN_L6_Htr2c_subclusters_markers_modules.csv")],
    ("Fig. 3", "D"): [f"{ROOT}/Analysis/2026-09-03_full_reaudit/N_fctx_ont/data/subcluster/FCtx_L56_subclusters.csv", M(f"{K}/data/PN_L6_Htr2c_extra_genes.csv")],
    ("Fig. 4", "A"): [M(f"{CW}/server/cw_full_mdx23_vs_mdx52.csv"), PBT, SIG],
    ("Fig. 4", "B"): [M(f"{CW}/server/cw_top12_per_mouse_cpm.csv")],
    ("Fig. 4", "C"): [M(f"{CW}/LA/G3a_pn_per_animal_values.tsv"), M(f"{CW}/LA/G3a_pn_per_animal_summary.tsv")],
    ("Fig. 4", "D"): [M(f"{CW}/LA/G4_celltype_steps.tsv")],
    ("Fig. 4", "E"): [M(f"{CW}/LA/G5_subcluster_steps.tsv")],
    ("Fig. 4", "F"): [M(f"{CW}/LA/G5_subcluster_per_animal.tsv")],
    ("Fig. 5", "A"): [M(f"{CW}/LD/G2_class_tests_main_summary.tsv"), M(f"{CW}/LD/G2_class_tests_all.tsv")],
    ("Fig. 5", "B"): [M(f"{CW}/LB1/g9_membership_136.tsv"), M(f"{CW}/LB1/g9_counts.tsv")],
    ("Fig. 6", "A"): [M("2026-04-27_results_inventory/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv")],
    ("Fig. 6", "B"): [SIG, M("2026-04-27_results_inventory/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv")],
    ("Fig. 6", "C"): [M("2026-04-27_results_inventory/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv")],
    ("Fig. 7", "A"): [M(f"{CW}/LC/G11a_regulon_cellwise_all.tsv")],
    ("Fig. 7", "B"): [f"{ROOT}/Analysis/2026-04-27_results_inventory/F6_SCENIC/mouse_regulons.csv", M("2026-04-27_results_inventory/F6_SCENIC/F6C_per_mouse_AUC.csv"),
                      M("2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv"), PBT, f"{ROOT}/Analysis/2026-04-27_results_inventory/public_gene_lists/SFARI/sfari_gene_20260428.csv"],
    ("Fig. 7", "C"): [M(f"{CW}/LC/G11b_target_overlap_candidates13.tsv"), M(f"{CW}/LC/G11b_overlap_genes_candidates13.tsv"), M(f"{CW}/LB1/g9_membership_136.tsv")],
    ("Fig. 7", "D"): [M("2026-04-27_results_inventory/F6_SCENIC/F6C_per_mouse_AUC.csv"), M("2026-04-27_results_inventory/F6_SCENIC/F6_limma_dp140_regulon_stats.csv")],
    ("Supplementary Fig. 8", "C"): [M(f"{CW}/LB1/g14_brainspan_samples.tsv"), M(f"{CW}/LB1/g14_brainspan_periods.tsv")],
    ("Supplementary Fig. 9", "A"): [M("2026-09-03_full_reaudit/L_panel_data/data/mouse_umap.csv"), M("2026-04-27_results_inventory/S4_scCODA/L01_nuclei_metadata.csv.gz")],
    ("Supplementary Fig. 9", "B"): [M("2026-09-03_full_reaudit/L_panel_data/data/mouse_umap.csv"), M("2026-04-27_results_inventory/S4_scCODA/L01_nuclei_metadata.csv.gz")],
    ("Supplementary Fig. 10", "A"): [M("2026-04-27_results_inventory/S4_scCODA/S4_PN_L6_Htr2c_per_mouse_counts.csv")],
    ("Supplementary Fig. 10", "B"): [M(f"{CW}/server/cw_by_celltype_overlap.csv")],
    ("Supplementary Fig. 10", "C"): [M(f"{CW}/server/cw_full_mdx23_vs_WT.csv"), M(f"{CW}/server/cw_full_mdx52_vs_WT.csv"), SIG],
    ("Supplementary Fig. 10", "D"): [M(f"{CW}/server/cw_full_mdx23_vs_mdx52.csv"), PBT, SIG],
    ("Supplementary Fig. 10", "E"): [M(f"{CW}/server/cw_full_mdx52_vs_WT.csv"), M(f"{CW}/server/cw_full_mdx23_vs_WT.csv"), M(f"{CW}/server/cw_full_mdx23_vs_mdx52.csv"), SIG],
    ("Supplementary Fig. 10", "F"): [M(f"{CW}/server/cw_loo_by_mouse.csv"), M(f"{CW}/server/cw_loo_by_mouse_long.csv")],
    ("Supplementary Fig. 11", "A"): [M("2026-06-19_additional_9_analyses/passA/A1_edgeR_QLF_mdx23_vs_mdx52.csv")],
    ("Supplementary Fig. 11", "B"): [M("2026-06-19_additional_9_analyses/passA/A2_NEBULA_mdx23_vs_mdx52.csv")],
    ("Supplementary Fig. 11", "C"): [M("2026-06-19_additional_9_analyses/passA/A3_fgsea_GOBP_mouse.csv")],
    ("Supplementary Fig. 11", "D"): [M(f"{CW}/server/cw136_mixed_model.csv"), M(f"{CW}/server/cw_full_mdx23_vs_mdx52.csv")],
    ("Supplementary Fig. 12", "A"): [M(f"{CW}/LA/G3b_cell_correlations.tsv")],
    ("Supplementary Fig. 12", "B"): [M(f"{CW}/LA/G3b_covariate_models.tsv")],
    ("Supplementary Fig. 13", "A"): [M(f"{CW}/LB1/vel_overlap.tsv"), M(f"{CW}/LB1/vel_overlap_genes.tsv")],
    ("Supplementary Fig. 13", "B"): [M(f"{CW}/LA/G6_velmeshev_donor_means.tsv"), M(f"{CW}/LA/G6_velmeshev_donor_tests.tsv")],
    ("Supplementary Fig. 14", "A"): [M("2026-09-24_mgi_strict_orthology/results/enrichment_hypergeom.tsv")],
    ("Supplementary Fig. 14", "B"): [M("2026-09-24_mgi_strict_orthology/results/s17b_matched_null.tsv")],
    ("Supplementary Fig. 14", "C"): [M(f"{CW}/LB2/S136_edges.tsv"), M(f"{CW}/LB2/S136_components.tsv"), M(f"{CW}/LB1/g9_membership_136.tsv")],
    ("Supplementary Fig. 15", "A"): [M("2026-10-05_scdrs_scz_bd/results_noMHC/group_g500_c10000_ASD_noMHC.tsv")],
    ("Supplementary Fig. 15", "B"): [M("2026-10-05_scdrs_scz_bd/results_scz_eur/group_g500_c10000_SCZEUR_noMHC.tsv")],
    ("Supplementary Fig. 15", "C"): [M("2026-10-05_scdrs_scz_bd/results_noMHC/group_g500_c10000_BD_noMHC.tsv")],
    ("Supplementary Fig. 15", "D"): [M(f"2026-10-05_scdrs_scz_bd/{x}") for x in ("results_noMHC/ASD_136set_mgi_noMHC.gsa.out", "results_noMHC/ASD_136dirs_mgi_noMHC.gsa.out",
                                     "results_scz_eur/SCZEUR_136set_mgi_noMHC.gsa.out", "results_scz_eur/SCZEUR_136dirs_mgi_noMHC.gsa.out",
                                     "results_noMHC/BD_136set_mgi_noMHC.gsa.out", "results_noMHC/BD_136dirs_mgi_noMHC.gsa.out")],
    ("Supplementary Fig. 15", "E"): [M(f"2026-10-05_scdrs_scz_bd/{x}") for x in ("ctrl_noMHC/ASD_random_136.gsa.out", "results_noMHC/ASD_136set_mgi_noMHC.gsa.out",
                                     "results_scz_eur/ctrl/SCZEUR_random_136.gsa.out", "results_scz_eur/SCZEUR_136set_mgi_noMHC.gsa.out",
                                     "ctrl_noMHC/BD_random_136.gsa.out", "results_noMHC/BD_136set_mgi_noMHC.gsa.out")],
    ("Supplementary Fig. 16", "A"): [f"{ROOT}/Analysis/2026-06-19_additional_9_analyses/gandal_2022/Gandal2018_TableS1_Microarray_MetaAnalyses.csv", SIG,
                                    f"{ROOT}/Analysis/2026-04-27_results_inventory/public_gene_lists/SFARI/sfari_gene_20260428.csv",
                                    M("2026-09-24_mgi_strict_orthology/results/orthology_map.tsv"), f"{ROOT}/Analysis/2026-09-24_mgi_strict_orthology/data/hgnc_complete_set.txt"],
    ("Supplementary Fig. 16", "B"): [f"{ROOT}/Analysis/2026-06-19_additional_9_analyses/gandal_2022/Gandal2018_TableS1_Microarray_MetaAnalyses.csv", SIG,
                                    f"{ROOT}/Analysis/2026-04-27_results_inventory/public_gene_lists/SFARI/sfari_gene_20260428.csv",
                                    M("2026-09-24_mgi_strict_orthology/results/orthology_map.tsv"), f"{ROOT}/Analysis/2026-09-24_mgi_strict_orthology/data/hgnc_complete_set.txt"],
    ("Supplementary Fig. 18", "A"): [M("2026-06-19_additional_9_analyses/results/results_S11/S11_LR_dotdata_PN_L6_Htr2c_by_genotype.csv")],
    ("Supplementary Fig. 18", "B"): [M("2026-06-19_additional_9_analyses/results/results_S11/S11_ligand_dotdata_by_celltype.csv")],
    ("Supplementary Fig. 19", "A"): [PBT, SIG, M(f"{K}/genesets/PB_step.txt")],
    ("Supplementary Fig. 19", "B"): [M(f"{K}/data/PB_top12_per_mouse_cpm.csv")],
    ("Supplementary Fig. 19", "C"): [M(f"{K}/data/per_animal_celltype_modules.csv")],
    ("Supplementary Fig. 19", "D"): [M(f"{K}/data/per_animal_celltype_modules.csv")],
    ("Supplementary Fig. 19", "E"): [M(f"{CW}/LA/G5_subcluster_steps.tsv")],
    ("Supplementary Fig. 19", "F"): [M(f"{CW}/LA/G5_subcluster_per_animal.tsv")],
    ("Supplementary Fig. 20", "A"): [M("2026-09-24_mgi_strict_orthology/results/class_tests_A_matched_draws20000.tsv")],
    ("Supplementary Fig. 20", "B"): [M("2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv"), PBT, M("2026-09-24_mgi_strict_orthology/results/orthology_map.tsv"),   # stage 3 (2026-10-22): the g9 rule of Fig. 5B (MGI strict, HGNC ID, G2P DD panel)
                                    f"{ROOT}/Analysis/2026-09-24_mgi_strict_orthology/data/hgnc_complete_set.txt"] + [f"{ROOT}/Analysis/2026-04-27_results_inventory/public_gene_lists/{x}" for x in
                                    ("SFARI/sfari_gene_20260428.csv", "SynGO_extracted/genes.xlsx", "GENCC/gencc_submissions_20260428.csv", "DDG2P/G2P_all_2026-04-28.csv")],
    ("Supplementary Fig. 20", "C"): [M("2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv"), M(f"{CW}/LB2/PB50_edges.tsv"), M(f"{CW}/LB2/api_reference.json")],
    ("Supplementary Fig. 21", ""): [f"{ROOT}/Analysis/2026-04-27_results_inventory/F6_SCENIC/mouse_regulons.csv", M("2026-04-27_results_inventory/F6_SCENIC/F6C_per_mouse_AUC.csv"),
                                    M("2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv"), PBT, f"{ROOT}/Analysis/2026-04-27_results_inventory/public_gene_lists/SFARI/sfari_gene_20260428.csv"],
    ("Supplementary Fig. 22", "*"): [M("2026-10-13_dp140_gradient_vs_decline/results/paired_points.tsv"), M("2026-10-13_dp140_gradient_vs_decline/results/correlations.tsv")],
}
for L_, a_, b_ in (("A", "count", "mdx23", ), ):
    pass
for L_, k_, a_, b_ in [("A", "count", "mdx23", "WT"), ("B", "count", "mdx52", "WT"), ("C", "count", "mdx52", "mdx23"), ("D", "weight", "mdx23", "WT"), ("E", "weight", "mdx52", "WT"), ("F", "weight", "mdx52", "mdx23")]:
    SRC[("Supplementary Fig. 17", L_)] = [M(f"2026-09-07_cellchat_rerun/data/matrices/net_{a_}_{k_}.csv"), M(f"2026-09-07_cellchat_rerun/data/matrices/net_{b_}_{k_}.csv")]
PLACED = {"_fetched/T03/magma/SCZEUR_random_all.gsa.out": "2026-10-05_scdrs_scz_bd/results_scz_eur/ctrl/SCZEUR_random_136.gsa.out",
          "_fetched/L01/L01_nuclei_metadata.csv.gz": "2026-04-27_results_inventory/S4_scCODA/L01_nuclei_metadata.csv.gz"}

# files opened by the last B1 run (access logs of build_parts_dr and of the main build_source_data_v4 process)
logs = sorted(glob.glob(f"{MIR}/_access_logs/*_build_parts_dr_*.tsv"))[-1:] + sorted(glob.glob(f"{MIR}/_access_logs/*_build_source_data_v4_*.tsv"))[-2:]
opened = set()
for lg in logs:
    for ln in open(lg).read().splitlines()[1:]:
        f = ln.split("\t")
        if f[2] == "read":
            opened.add(os.path.realpath(f[1]))


def walk(r):
    for x in r:
        if isinstance(x, list):
            yield from walk(x)
        elif isinstance(x, dict):
            yield x


panels = []
for n in list(range(3, 8)) + list(range(8, 23)):
    nm = f"Figure{n}" if n < 8 else f"FigureS{n}"
    if n == 8 and False:
        continue
    y = yaml.safe_load(open(f"{COMP}/{nm}.yaml"))
    for p in walk(y["rows"]):
        if "file" not in p:
            continue
        f = os.path.normpath(os.path.join(COMP, p["file"]))
        sheet = f"Fig. {n}" if n < 8 else f"Supplementary Fig. {n}"
        lab = str(p.get("label", ""))
        key = f"S{n}"
        blet = INV.get(key, {}).get(lab, lab) if n >= 8 else lab
        if nm == "FigureS17":
            blet = os.path.basename(f).split("_")[-1][0] if "cbar" not in f else "cbar"
        if sheet == "Supplementary Fig. 8" and lab in ("A", "B"):
            continue
        if sheet == "Fig. 3" and lab == "A":
            continue
        panels.append((sheet, lab, blet, f))
rows = []
for sheet, lab, blet, f in panels:
    if blet == "cbar":
        continue
    pj = f + ".prov.json" if f.endswith(".pdf") else f.rsplit(".", 1)[0] + ".pdf.prov.json"
    side = json.load(open(pj))
    ins = [(x.get("path") if isinstance(x, dict) else x, (x.get("sha256") if isinstance(x, dict) else None)) for x in side.get("inputs", [])]
    srcs = SRC.get((sheet, blet)) or SRC.get((sheet, "*"))
    res = []
    for p_, h_ in ins:
        rp = os.path.realpath(p_)
        rel = os.path.relpath(rp, os.path.realpath(MIR)) if rp.startswith(os.path.realpath(MIR)) else None
        cand = rp
        if rel in PLACED:
            cand = os.path.realpath(f"{MIR}/{PLACED[rel]}")
        in_src = cand in {os.path.realpath(s) for s in srcs}
        sib = (not in_src) and any(cand in {os.path.realpath(s) for s in v_} for (sh_, l_), v_ in SRC.items() if sh_ == sheet and l_ != blet)
        same = (h_ is None or (os.path.exists(cand) and sha(cand) == h_))
        read = cand in opened
        res.append(dict(input=re.sub(r".*/(rerun|Analysis)/", r"\1/", p_), placed=(PLACED.get(rel)), in_source=in_src, sibling_panel_input=sib, same_sha256=same, opened_by_B1=read))
    extra = [re.sub(r".*/(rerun|Analysis)/", r"\1/", s) for s in srcs if os.path.realpath(s) not in {os.path.realpath(x[0]) for x in ins} and
             os.path.realpath(s) not in {os.path.realpath(f"{MIR}/{PLACED[os.path.relpath(os.path.realpath(x[0]), os.path.realpath(MIR))]}") for x in ins
                                         if os.path.relpath(os.path.realpath(x[0]), os.path.realpath(MIR)) in PLACED}]
    rows.append(dict(sheet=sheet, final_label=lab, build_letter=blet, panel=os.path.basename(f), sidecar_time=side.get("timestamp", side.get("created", "")),
                     inputs=res, source_only=extra, ok=all((r["in_source"] or r["sibling_panel_input"]) and r["same_sha256"] and r["opened_by_B1"] for r in res)))

# ---------------------------------------------------------------- 2. human sheets unchanged
wn = openpyxl.load_workbook(WB, read_only=True); wo = openpyxl.load_workbook(BAK, read_only=True)
human = {}
for s in ["Fig. 1", "Fig. 2"] + [f"Supplementary Fig. {i}" for i in range(1, 8)]:
    a = [r for r in wn[s].iter_rows(values_only=True)]; b = [r for r in wo[s].iter_rows(values_only=True)]
    human[s] = a == b
a = [r[:26] for r in wn["Supplementary Fig. 8"].iter_rows(values_only=True)]; b = [r[:26] for r in wo["Supplementary Fig. 8"].iter_rows(values_only=True)]
human["Supplementary Fig. 8 (A, B)"] = a == b

# ---------------------------------------------------------------- 3. rows per panel (Contents)
ct = list(wn["Contents"].iter_rows(min_row=3, values_only=True))
toc = [dict(sheet=r[0], panel=r[1], rows=r[6]) for r in ct if r[0]]
cto = list(wo["Contents"].iter_rows(min_row=3, values_only=True))
toc_old = {(r[0], r[1]): r[6] for r in cto if r[0]}


# ---------------------------------------------------------------- 4. spot checks
def block_table(ws_name, title_prefix):
    """(header list, rows) of the block whose title starts with title_prefix."""
    ws = wn[ws_name]
    r1 = next(ws.iter_rows(min_row=1, max_row=1, values_only=True))
    starts = [j for j, v in enumerate(r1) if isinstance(v, str) and v.lower().startswith(title_prefix.lower())]
    assert len(starts) >= 1, (ws_name, title_prefix)
    j0 = starts[0]
    r2 = next(ws.iter_rows(min_row=2, max_row=2, values_only=True))
    j1 = j0
    while j1 + 1 < len(r2) and r2[j1 + 1] is not None:
        j1 += 1
    hdr = list(r2[j0:j1 + 1])
    out = []
    for r in ws.iter_rows(min_row=3, values_only=True):
        cells = r[j0:j1 + 1]
        if all(c is None for c in cells):
            continue
        out.append(dict(zip(hdr, cells)))
    return hdr, out


def g2(x):
    return float(f"{float(x):.2g}")


SPOT = []


def spot(item, r17, got, ok):
    SPOT.append(dict(item=item, R17=r17, source_data=got, match=bool(ok)))


_, r = block_table("Fig. 4", "Fig. 4C (continued). Tests")
t = {x["Test"]: x["p value"] for x in r}
spot("4c Welch p mdx23 vs mdx52", "Welch p=0.0085", g2(t["Welch t test, mdx23 against mdx52"]), g2(t["Welch t test, mdx23 against mdx52"]) == 0.0085)
spot("4c exact p", "exact p=0.029", g2(t["Exact permutation test, mdx23 against mdx52"]), g2(t["Exact permutation test, mdx23 against mdx52"]) == 0.029)
_, r = block_table("Fig. 4", "Fig. 4C (continued). Group means")
m = {x["Genotype"]: x["Mean, WT mean = 1 (horizontal line)"] for x in r}
spot("4c mdx52 mean (WT = 1)", "mdx52 0.678", round(m["mdx52"], 3), round(m["mdx52"], 3) == 0.678)
_, r = block_table("Fig. 4", "Fig. 4D. One row per cell type")
d = {x["Cell type"]: x["Dp140-loss step (filled bar)"] for x in r}
spot("4d cell types", "15 型", len(r), len(r) == 15)
spot("4d PN_L6_Htr2c step", "0.302", round(d["PN_L6_Htr2c"], 3), round(d["PN_L6_Htr2c"], 3) == 0.302)
spot("4d ODC step", "−0.105", round(d["ODC"], 3), round(d["ODC"], 3) == -0.105)
_, r = block_table("Fig. 4", "Fig. 4A (continued). Counts")
c = {x["Group"]: x["Genes"] for x in r}
spot("4a edged genes (PB padj<0.05)", "縁取り 30", c["Pseudo-bulk adjusted p value below 0.05"], c["Pseudo-bulk adjusted p value below 0.05"] == 30)
_, r = block_table("Fig. 5", "Fig. 5A. One row per gene class")
x = [y for y in r if y["Contrast"] == "Dp140-loss step (mdx23 vs mdx52)" and y["Gene class"] == "SynGO"][0]
spot("5a SynGO rank-sum p, Dp140-loss step", "3.0×10⁻⁸", g2(x["Wilcoxon rank-sum p value, two-sided (left panel)"]), g2(x["Wilcoxon rank-sum p value, two-sided (left panel)"]) == 3.0e-8)
spot("5a SynGO matched p, Dp140-loss step", "5.0×10⁻⁵", g2(x["One-sided empirical p value (right panel)"]), g2(x["One-sided empirical p value (right panel)"]) == 5.0e-5)
_, r = block_table("Fig. 5", "Fig. 5B (continued). Totals")
spot("5b genes in at least one resource", "75 遺伝子", r[0]["Genes"], r[0]["Genes"] == 75)
spot("5b genes in all four", "4 つすべて 7", r[1]["Genes"], r[1]["Genes"] == 7)
_, r = block_table("Fig. 6", "Fig. 6c (continued). Summary")
spot("6c scored in both", "n=48", r[0]["Interactions scored in both contrasts"], r[0]["Interactions scored in both contrasts"] == 48)
spot("6c source columns", "12 列", r[0]["Source cell types"], r[0]["Source cell types"] == 12)
spot("6c mean Δ52 − Δ23", "差 −0.0195", round(r[0]["Difference, mdx52 minus mdx23"], 4), round(r[0]["Difference, mdx52 minus mdx23"], 4) == -0.0195)
_, r = block_table("Fig. 6", "Fig. 6b. The 18")
spot("6b rank 1-3", "1 Tenm4→Adgrl3、2 Cadm1→Cadm1（n=7）、3 Tenm2→Adgrl3", [f"{y['Ligand']}→{y['Receptor']}" for y in r[:3]] + [r[1]["Interactions scored in both contrasts"]],
     [f"{y['Ligand']}→{y['Receptor']}" for y in r[:3]] == ["Tenm4→Adgrl3", "Cadm1→Cadm1", "Tenm2→Adgrl3"] and r[1]["Interactions scored in both contrasts"] == 7)
_, r = block_table("Fig. 7", "Fig. 7B. Per-animal mean")   # R24 (R-L7-03): block title
regs = list(dict.fromkeys(y["Regulon"] for y in r))
spot("7b regulons", "9 regulon（Elk4、Ascl1、Fos、Ebf2、Zkscan5、Hdac2、Thra、Klf7、Hivep2）", regs, regs == ["Elk4", "Ascl1", "Fos", "Ebf2", "Zkscan5", "Hdac2", "Thra", "Klf7", "Hivep2"])
_, r = block_table("Fig. 7", "Fig. 7D (continued). Test")
spot("7d Cohen's d, p, q", "d=+2.22、p=0.005、BH q=0.56", (round(r[0]["Cohen's d"], 2), g2(r[0]["Empirical Bayes p value"]), round(r[0]["BH q value (192 regulons)"], 2)),
     (round(r[0]["Cohen's d"], 2), round(r[0]["Empirical Bayes p value"], 3), round(r[0]["BH q value (192 regulons)"], 2)) == (2.22, 0.005, 0.56))
_, r = block_table("Fig. 7", "Fig. 7C. One row per link")
spot("7c links / targets / TFs", "11 標的・13 本、6 TF", (len(r), len({y["Target gene"] for y in r}), len({y["Regulon transcription factor"] for y in r})), (len(r), len({y["Target gene"] for y in r}), len({y["Regulon transcription factor"] for y in r})) == (13, 11, 6))
_, r = block_table("Fig. 7", "Fig. 7C (continued). One row per candidate")
spot("7c highlighted", "Hivep2 を強調", [y["Regulon transcription factor"] for y in r if y["Highlighted (red square)"]], [y["Regulon transcription factor"] for y in r if y["Highlighted (red square)"]] == ["Hivep2"])
_, r = block_table("Supplementary Fig. 10", "Supplementary Fig. 10a")
tot = {y["Genotype"]: y["Genotype total nuclei"] for y in r if y["Row type"] == "genotype summary"}
kwp = [y["Test p value"] for y in r if y["Row type"] == "test"][0]
spot("S10A nuclei per genotype, Kruskal–Wallis p", "1,408 / 1,026 / 864、p=0.31", (tot["WT"], tot["mdx23"], tot["mdx52"], g2(kwp)), (tot["WT"], tot["mdx23"], tot["mdx52"], g2(kwp)) == (1408, 1026, 864, 0.31))
_, r = block_table("Supplementary Fig. 10", "Supplementary Fig. 10E. One row per region")
spot("S10C (final) regions", "領域 141、30、41、56、62、12、10（和集合 352）", [y["Genes"] for y in r], [y["Genes"] for y in r] == [141, 30, 41, 56, 62, 12, 10])
_, r = block_table("Supplementary Fig. 11", "Supplementary Fig. 11a")
spot("S11B (final) edgeR tested / FDR<0.05 / in set", "6,051、36、22", [y["Genes (bar height)"] for y in r], [y["Genes (bar height)"] for y in r] == [6051, 36, 22])
_, r = block_table("Supplementary Fig. 11", "Supplementary Fig. 11D (continued). Counts")
q = {y["Quantity"]: y["Genes"] for y in r}
spot("S11A (final) q<0.05 Down / Up", "86/104、18/21", (q["Genes with q below 0.05, lower in mdx52"], q["Genes with q below 0.05, higher in mdx52"]), (q["Genes with q below 0.05, lower in mdx52"], q["Genes with q below 0.05, higher in mdx52"]) == (86, 18))
_, r = block_table("Supplementary Fig. 13", "Supplementary Fig. 13A. One row per query")
dr_ = [y for y in r if y["Drawn"]][0]
spot("S13A (final S16a) overlap, expected, p", "1（Tenm4）、期待 0.86、p=0.58", (dr_["Observed overlap (bar)"], dr_["Genes in the overlap"], round(dr_["Expected overlap (bar)"], 2), g2(dr_["Hypergeometric p value, upper tail"])),
     (dr_["Observed overlap (bar)"], dr_["Genes in the overlap"], round(dr_["Expected overlap (bar)"], 2), g2(dr_["Hypergeometric p value, upper tail"])) == (1, "Tenm4", 0.86, 0.58))
_, r = block_table("Supplementary Fig. 15", "Supplementary Fig. 15D")
p = {(y["GWAS"], y["Gene set"]): y["p value (label)"] for y in r}
spot("S15D BD p (125, Down, Up)", "5.1×10⁻⁴、0.0019、0.060", (g2(p[("Bipolar disorder", "125 genes")]), g2(p[("Bipolar disorder", "Down-104")]), g2(p[("Bipolar disorder", "Up-21")])),
     (g2(p[("Bipolar disorder", "125 genes")]), g2(p[("Bipolar disorder", "Down-104")]), g2(p[("Bipolar disorder", "Up-21")])) == (5.1e-4, 0.0019, 0.06))
_, r = block_table("Supplementary Fig. 15", "Supplementary Fig. 15E (continued)")
e = {y["GWAS"]: y["Empirical p (printed)"] for y in r}
spot("S15E empirical p ASD / SCZ / BD", "0.50 / 0.98 / 0.23", (round(e["ASD"], 2), round(e["Schizophrenia"], 2), round(e["Bipolar disorder"], 2)), (round(e["ASD"], 2), round(e["Schizophrenia"], 2), round(e["Bipolar disorder"], 2)) == (0.5, 0.98, 0.23))
_, r = block_table("Supplementary Fig. 16", "Supplementary Fig. 16A.")   # R22: panels a and b
b = {(y["Set (subpanel)"][:5], y["Disorder"]): (y["Concordant genes"], y["Genes with an estimate"]) for y in r if y["Row type"] == "bar"}
spot("S16 (final S19) ASD / SCZ / BD concordant", "ASD 76/114、SCZ 61/103、BD 71/103", (b[("125-g", "ASD")], b[("125-g", "SCZ")], b[("125-g", "BD")]), (b[("125-g", "ASD")], b[("125-g", "SCZ")], b[("125-g", "BD")]) == ((76, 114), (61, 103), (71, 103)))
_, r = block_table("Supplementary Fig. 19", "Supplementary Fig. 19C (continued)")
w = [y["p value"] for y in r if y["Comparison"] == "mdx23 vs mdx52" and y["Test"] == "two-sided Welch t"][0]
spot("S19C Down-23 Welch p", "Welch p=0.002", g2(w), g2(w) == 0.002)
_, r = block_table("Supplementary Fig. 20", "Supplementary Fig. 20C (continued). STRING PPI")
spot("S20C edges / expected / p", "15 辺 対 期待 2、p=4.6×10⁻⁸", (r[0]["Edges observed"], round(r[0]["Edges expected"]), g2(r[0]["PPI enrichment p value"])), (r[0]["Edges observed"], round(r[0]["Edges expected"]), g2(r[0]["PPI enrichment p value"])) == (15, 2, 4.6e-8))
# stage 3 (2026-10-22): S20B redrawn with the Gene2Phenotype DD panel by the g9 rule of Fig. 5B; the Source Data rows against the
# counts that the redrawn panel wrote into its sidecar note ("<annotated> annotated in <combinations> combinations")
_, r = block_table("Supplementary Fig. 20", "Supplementary Fig. 20B. One row per pseudo-bulk gene")
_nt = json.load(open(f"{COMP}/panels/v4_s20b_pb_membership.pdf.prov.json"))["note"]
_mt = re.search(r"(\d+) annotated in (\d+) combinations", _nt)
_s20b = (sum(1 for y in r if y["Resources"] > 0), len({y["Resource combination"] for y in r if y["Resources"] > 0}))
spot("S20B annotated genes / combinations (G2P DD panel)", "panel sidecar: " + (_mt.group(0) if _mt else "no count in the note"), _s20b,
     _mt is not None and _s20b == (int(_mt.group(1)), int(_mt.group(2))))
_, r = block_table("Supplementary Fig. 22", "Supplementary Fig. 22A (continued). Correlation rows")
spot("S22A rho / p (11 classes, 14 types)", "11 classes ρ=0.66 p=0.031；14 types ρ=0.70 p=0.0071", [(y["n"], round(y["Spearman rho"], 2), g2(y["Permutation p value"])) for y in r],
     [(y["n"], round(y["Spearman rho"], 2), g2(y["Permutation p value"])) for y in r] == [(11, 0.66, 0.031), (14, 0.7, 0.0071)])
_, r = block_table("Supplementary Fig. 9", "Supplementary Fig. 9A")
spot("S9 nuclei / reinstated", "73,336 核、戻した核 677", (len(r), sum(int(y["nucleus labeled by transfer (black overlay)"] or 0) for y in r)), (len(r), sum(int(y["nucleus labeled by transfer (black overlay)"] or 0) for y in r)) == (73336, 677))

out = dict(variant=V, access_logs=logs, panels=rows, human_sheets_unchanged=human, toc=toc, toc_before=[dict(sheet=k[0], panel=k[1], rows=v) for k, v in toc_old.items()], spot=SPOT)
json.dump(out, open(f"{MIR}/_run_logs/B1_verify_{V}.json", "w"), indent=1, ensure_ascii=False, default=str)
print("panels:", len(rows), "all inputs matched:", sum(r["ok"] for r in rows))
for r in rows:
    if not r["ok"]:
        print("  MISMATCH", r["sheet"], r["final_label"], r["panel"], [x for x in r["inputs"] if not ((x["in_source"] or x["sibling_panel_input"]) and x["same_sha256"] and x["opened_by_B1"])])
print("human sheets unchanged:", human)
print("spot checks:", sum(s["match"] for s in SPOT), "of", len(SPOT))
for s in SPOT:
    print(("  ok  " if s["match"] else "  NO  ") + f"{s['item']}: R17 {s['R17']} | Source Data {s['source_data']}")
