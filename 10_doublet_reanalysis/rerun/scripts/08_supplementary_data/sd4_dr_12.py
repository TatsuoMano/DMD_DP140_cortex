"""Build key 12 (final Supplementary Data 15, Parameters) rows and sheets of the doublet rerun (stage 3, B1; 2026-10-22).

Called from the sd4_e copy. Replaces the v3 rows that the v4 build carried with the counts of the 2026-09 data (edgeR-QLF,
NEBULA, ranked-list GSEA, hypergeometric overlap, expression-matched null, cross-disorder concordance, CellChat, SCENIC) by
rows computed from the mirror, adds the processing rows of the rerun (doublet calls, label transfer, relabeling of six types),
rewrites the second-Methods-pass rows on the clustering used for annotation, and adds one sheet:

  AUCell seeds            decision D1 (stage-3 plan) and preregistration addendum 7 (stage 3, 2026-10-22): one row per AUCell seed
                          (20261020-20261029; 20261020 is the fixed seed of the primary analysis) with, for the analyzed nuclei of
                          the rerun (until the wording pass also, as reference columns, for the 3,482 nuclei before doublet removal), the regulons at nominal limma p<0.05 and
                          at nucleus-level Wilcoxon q<0.05 and the limma logFC and p and the Wilcoxon q of Zfp148, Hivep2, Satb2,
                          Tcf4 and Pou3f2 (L11s of the mirror: F6_SCENIC/L11s/seeds_new_nuclei.json and .tsv, M12s); since
                          preregistration addendum 8 (2026-10-22) also, for the analyzed nuclei, the regulons at mixed-model Wald
                          q<0.05 and the Wald and 6-df t q of Elk4 (M12a run per seed by M12t: F6_SCENIC/L11s/lmm_seeds_summary.json,
                          lmm_seed<seed>.tsv)

Since the wording pass of 2026-10-22 (review record stage3_supp_data_tone: the paper and its supplement state the
final procedure and its results) the AUCell seeds sheet holds the 3,298 analyzed nuclei only, and the sheets Earlier 8-animal
design and Rerun comparison and the Parameters row of the superseded eight-animal runs are no longer written (the
correction of the DoubletFinder step is described in the repository README, section Doublet reanalysis). Workbook text names the procedure in
the order annotation clustering, doublet calls, re-clustering after doublet removal, in the terms of the final procedure.

Every number comes from a table of the mirror or of the doublet-reanalysis folder; Check counts the cross-checks."""
from sd4_common import *
import re, hashlib
from scipy import stats

DRD = os.path.join(DR.ANALYSIS, "2026-10-20_doublet_reanalysis")
S1 = f"{DRD}/stage1_results"; S1B = f"{DRD}/stage1b_results"
PASSA = f"{A}/2026-06-19_additional_9_analyses/passA"
OLD8 = f"{A}/2026-06-19_additional_9_analyses/passA_old8_tracking"
LB1 = f"{CP}/LB1"
CC = f"{A}/2026-09-07_cellchat_rerun/data"
F6 = f"{A}/2026-04-27_results_inventory/F6_SCENIC"
SEEDS = f"{DRD}/rerun_replay_w2/cellchat_aucell/_compare"
C1 = f"{DRD}/c1_comparison/runs/2026-10-21_main_all7"
L11S = f"{F6}/L11s"   # stage 3 (2026-10-22): AUCell over ten seeds on the analyzed nuclei (L11s, summarized by M12s; preregistration addendum 7)
CWCT = "2026-09-29_cellwise_primary/results/server/cw_by_celltype_overlap.csv"   # genes called per cell type (final Figure S10F, build S10B)
UMICT = "2026-09-15_pt_ct_markers/results/median_umi_by_celltype.csv"             # median UMI per cell type (L09)
FOCUS = ["Zfp148(+)", "Hivep2(+)", "Satb2(+)", "Tcf4(+)", "Pou3f2(+)"]
FOCUS_TSV = ["Fos(+)", "Hdac2(+)", "Klf7(+)"]   # R22 (2026-12-09, R-L1-49): per-seed values of the three regulons that the text names as nominal at every seed, from seeds_new_nuclei.tsv
HM = f"{A}/2026-10-13_dp140_gradient_vs_decline/results"
ORDER = ["Analysis", "Role", "Figure", "Unit", "Software call and parameters", "Input gene set or ranking", "Tested universe and counts", "Adjustment"]
NC = drsupp.counts()
f_ = drsupp.f
OLD = drsupp.old   # stage-3 audit (2026-10-22): a text about the earlier data, never rewritten by drtext


def old_counts():
    """Counts of the earlier (2026-09) cell-wise signature, from its frozen copy (rerun/inputs_frozen/, sha256-checked)."""
    o = pd.read_csv(DR.frozen("2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"))
    o = o[o.dp140_effect != "NS"]
    return dict(all=len(o), down=int((o.dp140_effect == "DP140_loss_Down").sum()), up=int((o.dp140_effect != "DP140_loss_Down").sum()))
NOTE_UNIVERSES = ""
INFO = {}
README_NOTES = []   # stage 3: (sheet, note) of the AUCell seeds and Rerun comparison sheets, written to the README by sd4_e (recipe)


def R(**kw):
    out = {c: kw.get(c, "Not applicable") for c in ORDER}
    return out


def _v3(old, name, col):
    r = old[old.Analysis == name]
    return r.iloc[0][col] if len(r) else None


def rows(ck, old):
    global NOTE_UNIVERSES
    M = DR.manifest(); out = {}
    # ---------------- edgeR, NEBULA, fgsea (12 animals, counts; L04)
    e = pd.read_csv(f"{PASSA}/A1_edgeR_QLF_mdx23_vs_mdx52.csv")
    sig = e[(e.FDR < 0.05) & (e.logFC.abs() > 0.25)]
    ck.eq("edgeR: genes unique", bool(e.gene.is_unique), True, src="passA/A1_edgeR_QLF_mdx23_vs_mdx52.csv")
    ck.eq("edgeR: FDR = BH over the tested genes", bool(np.allclose(bh(e.PValue.values), e.FDR.values, rtol=1e-6)), True, src="passA/A1_edgeR_QLF_mdx23_vs_mdx52.csv")
    sig_in = int(sig.in_new_signature.astype(str).str.upper().eq("TRUE").sum())
    out["edgeR-QLF"] = R(Analysis="edgeR-QLF", Role="Animal-level supporting analysis", Figure=_v3(old, "edgeR-QLF", "Figure"), Unit="Animal (per-animal pseudo-bulk matrix, 12 animals)",
        **{"Software call and parameters": "edgeR quasi-likelihood F-test (glmQLFit and glmQLFTest) on per-animal pseudo-bulk counts of PN_L6_Htr2c of all 12 animals, design ~ genotype with three levels, "
                                           "filterByExpr with the three groups, TMM normalization; the mdx23 vs mdx52 effect taken as a contrast (server_scripts/05_pseudobulk_edger_nebula_12animals.R, step L04)",
           "Tested universe and counts": f"{f_(len(e))} genes tested after filterByExpr (12 animals, four per genotype); {len(sig)} genes at FDR<0.05 with |log2FC|>0.25, {sig_in} of them among the {NC['cw']} cell-wise genes",
           "Adjustment": f"Benjamini–Hochberg FDR over the {f_(len(e))} tested genes; significance at FDR<0.05 with |log2FC|>0.25"})
    nb = pd.read_csv(f"{PASSA}/A2_NEBULA_mdx23_vs_mdx52.csv")
    conv = nb.convergence > -20; fail = int((~conv).sum()); nsig = int((nb.FDR_converged < 0.05).sum()); nsig_l = int(((nb.FDR_converged < 0.05) & (nb.log2FC_mdx23_vs_mdx52.abs() > 0.25)).sum())
    ck.eq("NEBULA: converged flag = code > -20", bool((nb.converged.astype(str).str.upper().eq("TRUE") == conv).all()), True, src="passA/A2_NEBULA_mdx23_vs_mdx52.csv")
    ck.eq("NEBULA: FDR_converged = BH over the converged genes", bool(np.allclose(bh(nb.p_mdx52[conv].values), nb.FDR_converged[conv].values, rtol=1e-6)), True, src="passA/A2_NEBULA_mdx23_vs_mdx52.csv")
    minc = int(math.ceil(0.01 * NC["pn"]))
    codes = "; ".join(f"code {int(k)}: {int(v):,}" for k, v in nb.convergence.value_counts().sort_index(ascending=False).items())
    out["NEBULA"] = R(Analysis="NEBULA (genome-wide, 12 animals)", Role="Animal-level supporting analysis", Figure=_v3(old, "NEBULA", "Figure"), Unit="Nucleus, with the animal as a subject random effect (12 animals)",
        **{"Software call and parameters": f"nebula 1.5.6, default call (method LN with the package's internal switches), on the counts of the PN_L6_Htr2c nuclei of all 12 animals, offset the total UMI count, three-level genotype with mdx23 as the reference; "
                                           f"genes detected in at least ceiling(0.01 × {f_(NC['pn'])}) = {minc} nuclei (1% of the nuclei); codes 1 and −10 counted as converged, −20 or lower as fitting failures",
           "Tested universe and counts": f"{f_(len(nb))} genes, {f_(NC['pn'])} nuclei, 12 animals; {fail} genes with a convergence code of −20 or lower ({codes}); {f_(int(conv.sum()))} converged genes; {nsig} at q<0.05 over the converged genes, {nsig_l} of them with |log2FC|>0.25",
           "Adjustment": "Benjamini–Hochberg over the converged genes"})
    fg = pd.read_csv(f"{PASSA}/A3_fgsea_GOBP_mouse.csv")
    out["Ranked-list GSEA"] = R(Analysis="Ranked-list GSEA", Role="Animal-level supporting analysis", Figure=_v3(old, "Ranked-list GSEA", "Figure"), Unit="Gene set",
        **{"Software call and parameters": "fgsea (minSize 15, maxSize 500, nPermSimple 10,000, seed 42)",
           "Input gene set or ranking": "12-animal edgeR-QLF ranking; mouse GO biological-process sets of 15 to 500 genes (MSigDB M5 release 2026.1.Mm, msigdbr 26.1.0)",
           "Tested universe and counts": f"{f_(len(fg))} GO biological-process sets tested; {int((fg.padj < 0.05).sum())} at padj<0.05 (smallest padj {fg.padj.min():.2f})", "Adjustment": "Benjamini–Hochberg"})
    NOTE_UNIVERSES = (f"The tested universes and adjustments of edgeR-QLF, NEBULA, ranked-list GSEA, the cross-disorder concordance and SCENIC were read from the output files of the analyses ({f_(len(e))} genes for edgeR-QLF, "
                      f"{f_(len(nb))} genes for NEBULA of which {f_(int(conv.sum()))} converged, {f_(len(fg))} gene sets for GSEA, {NC['cw']} signature genes for the concordance).")
    # ---------------- gene-set rows
    g9h = drsupp.oldkeys(pd.read_csv(f"{LB1}/g9_hypergeom.tsv", sep="\t"), "query"); h = g9h[g9h["query"] == "all136"].iloc[0]
    ck.eq("hypergeometric universe = expressed universe of the mirror", int(h.N), NC["univ"], src="LB1/g9_hypergeom.tsv")
    out["Hypergeometric overlap of the cell-wise signature"] = R(Analysis="Hypergeometric overlap of the cell-wise signature", Role="Downstream analysis of the primary signature",
        Figure=_v3(old, "Hypergeometric overlap of the cell-wise signature", "Figure"), Unit="Gene", **{"Software call and parameters": "Hypergeometric test (upper tail)",
        "Input gene set or ranking": f"{NC['cw']}-gene cell-wise signature", "Tested universe and counts": f"Universe of the {f_(h.N)} expressed genes; each reference set and the query set intersected with it; {int(h.n)} of the {NC['cw']} genes are in it", "Adjustment": "None"})
    g9n = drsupp.oldkeys(pd.read_csv(f"{LB1}/g9_matched_null.tsv", sep="\t"), "query"); n1 = g9n[(g9n["query"] == "all136") & (g9n.universe_thr == 1)].iloc[0]; n5 = g9n[(g9n["query"] == "all136") & (g9n.universe_thr == 5)].iloc[0]
    out["Expression-matched null of the cell-wise signature"] = R(Analysis="Expression-matched null of the cell-wise signature", Role="Downstream analysis of the primary signature",
        Figure=_v3(old, "Expression-matched null of the cell-wise signature", "Figure"), Unit="Gene set",
        **{"Software call and parameters": f"10,000 random gene sets of {int(n1.n_query)} genes with the same distribution over 20 baseMean bins; empirical p = (r+1)/(N+1); seed 20260903",
           "Input gene set or ranking": f"{NC['cw']}-gene cell-wise signature",
           "Tested universe and counts": f"Drawn from the {f_(n1.universe_n)} genes with baseMean ≥ 1 and, as a second universe, from the {f_(n5.universe_n)} expressed genes (baseMean ≥ 5)", "Adjustment": "None"})
    g19 = drsupp.oldkeys(pd.read_csv(f"{LB1}/g19_gandal_tests.tsv", sep="\t"), "gene_set"); g = g19[g19.gene_set == "cellwise136"].set_index(["subset", "disorder"])
    fq = {d: g.loc[("full", d)] for d in ("ASD", "SCZ", "BD")}; sq = {d: g.loc[("SFARI", d)] for d in ("ASD", "SCZ", "BD")}
    qtxt = "; ".join(f"{lab} {d}: q={float(r.BH_q_6):.2g}" for lab, rr in (("full set", fq), ("SFARI subset", sq)) for d, r in rr.items())
    out["Cross-disorder directional concordance"] = R(Analysis="Cross-disorder directional concordance", Role="Downstream analysis of the primary signature", Figure=_v3(old, "Cross-disorder directional concordance", "Figure"), Unit="Gene",
        **{"Software call and parameters": "Two-sided exact binomial test; two-sided Fisher exact test against the sign margins", "Input gene set or ranking": f"{NC['cw']}-gene cell-wise signature",
           "Tested universe and counts": f"{NC['cw']} signature genes, of which {int(fq['ASD'].n)} have an ASD estimate, {int(fq['SCZ'].n)} a schizophrenia estimate and {int(fq['BD'].n)} a bipolar disorder estimate in the cross-disorder table; SFARI Score 1+2 subset {int(sq['ASD'].n_set)} genes ({int(sq['ASD'].n)}, {int(sq['SCZ'].n)} and {int(sq['BD'].n)} with an estimate)",
           "Adjustment": f"Binomial p unadjusted; Benjamini–Hochberg across the six disorder-by-set comparisons (three disorders by full set and SFARI subset): {qtxt}"})
    L10 = json.load(open(f"{CC}/L10_run.json")); M11 = json.load(open(f"{CC}/M11_receiver_delta_summary.json")); nI = L10["n_interactions"]
    out["CellChat"] = R(Analysis="CellChat", Role="Downstream analysis of the primary signature", Figure=_v3(old, "CellChat", "Figure"), Unit="Genotype (pooled nuclei)",
        **{"Software call and parameters": f"CellChat {L10['cellchat_version']} ({L10['db']}); package defaults for over-expressed genes and interactions; computeCommunProb at its defaults (100 permutations, {L10['seed']}); filterCommunication(min.cells = {L10['min_cells']}); one fit per genotype on the nuclei of the analysis object",
           "Tested universe and counts": f"{len(L10['allowed_cell_types'])} cell types as groups; {f_(nI['WT'])}, {f_(nI['mdx23'])}, and {f_(nI['mdx52'])} interactions in wild type, mdx23, and mdx52; {M11['n_joint']} interactions onto PN_L6_Htr2c scored in both mutant contrasts",
           "Adjustment": "None (descriptive)"})
    L11 = json.load(open(f"{F6}/L11_aucell_run.json"))
    ck.eq("AUCell nuclei = PN_L6_Htr2c of the mirror", int(L11["n_nuclei"]), NC["pn"], src="L11_aucell_run.json")
    SJ = json.load(open(f"{L11S}/seeds_new_nuclei.json"))   # stage 3: the ten seeds of the sweep on the analyzed nuclei
    LJ = json.load(open(f"{L11S}/lmm_seeds_summary.json"))   # stage 3, addendum 8: the mixed model of M12a per seed (M12t)
    ck.eq("mixed-model seed sweep: the seeds of the AUCell sweep", [int(x) for x in LJ["seeds"]], [int(x) for x in SJ["seeds"]], src="L11s/lmm_seeds_summary.json")
    ck.eq("seed sweep: ten consecutive seeds starting at the fixed seed of L11", (SJ["seeds"], int(SJ["preregistered_seed"])), (list(range(int(L11["seed"]), int(L11["seed"]) + 10)), int(L11["seed"])), src="L11s/seeds_new_nuclei.json")
    out["SCENIC"] = R(Analysis="SCENIC", Role="Downstream analysis of the primary signature", Figure="Figure 7B, Figure 7D", Unit="Nucleus for AUCell; animal or donor for the tests",
        **{"Software call and parameters": f"{L11['regulons']['n']} mouse regulons inferred with pyscenic grn (GRNBoost2) and ctx (v10 ranking databases) on the 3,482 PN_L6_Htr2c nuclei before doublet removal; "
                                           f"AUCell with pySCENIC {L11['packages']['pyscenic']} aucell on the {f_(L11['n_nuclei'])} PN_L6_Htr2c nuclei retained after doublet removal with the fixed seed {L11['seed']} (primary analysis); "
                                           f"AUCell repeated with ten seeds ({', '.join(str(x) for x in SJ['seeds'])}) on the same nuclei, regulons and features, with the animal-level limma test, the nucleus-level Wilcoxon test and the nucleus-level linear mixed model repeated for each seed (sheet AUCell seeds)",
           "Input gene set or ranking": "5,000 most variable genes plus all expressed transcription factors (feature list of the regulon inference)",
           "Tested universe and counts": f"{f_(L11['features']['n'])} features; {L11['regulons']['n']} regulons; {f_(L11['n_nuclei'])} PN_L6_Htr2c nuclei",
           "Adjustment": "Benjamini–Hochberg across the 192 regulons in each model; Storey q as an alternative; within-family adjustment for the prespecified transcription factors"})
    # ---------------- rows of the doublet rerun
    d = pd.read_csv(f"{S1}/01_doublet_calls_per_animal.tsv", sep="\t"); rules = pd.read_csv(f"{S1}/04_rules.tsv", sep="\t")
    kap = rules[rules.rule == "3-1d"].iloc[0].value; inside = int((~d.edge_for_rule.astype(bool)).sum())
    frac = d.scDbl_calls / d.n; kw = stats.kruskal(*[frac[d.genotype == gg].values for gg in ("WT", "mdx23", "mdx52")])
    ck.eq("doublets = dr_manifest", int(d.scDbl_calls.sum()), int(M["doublets"]["flagged"]), src="dr_manifest.json")
    # review record R17j (2026-10-26): the collision-only rate that the Methods cite, from the barcode design and the loading in PREREGISTRATION.md section 2
    _pre = open(os.path.join(DRD, "PREREGISTRATION.md"), encoding="utf-8").read()
    _m = re.search(r"(\d+) RT × (\d+) ligation = ([\d,]+)/PCR well）と分注（約 ([\d,]+) 核/PCR well）では、衝突だけで約 ([\d.]+)%", _pre)
    assert _m, "PREREGISTRATION.md section 2: barcode design and loading not found"
    n_rt, n_lig, n_comb, n_well, coll_txt = int(_m.group(1)), int(_m.group(2)), int(_m.group(3).replace(",", "")), int(_m.group(4).replace(",", "")), _m.group(5)
    ck.eq("barcode combinations per PCR well = RT x ligation", n_rt * n_lig, n_comb, src="PREREGISTRATION.md section 2")
    _lam = n_well / n_comb; coll = 100 * (1 - math.exp(-_lam) - _lam * math.exp(-_lam)) / (1 - math.exp(-_lam))
    ck.eq("collision-only rate, Poisson P(>=2)/P(>=1), rounded as in PREREGISTRATION.md", f"{coll:.1f}", coll_txt, src="PREREGISTRATION.md section 2")
    gall = M["nuclei"]["per_genotype_all"]; pa_all = M["nuclei"]["per_animal_all"]
    ck.eq("retained nuclei by genotype sum to the total", sum(int(v) for v in gall.values()), int(M["nuclei"]["all_total"]), src="dr_manifest.json")
    new = [R(Analysis="Doublet calls on the quality-control-passed nuclei", Role="Processing step", Figure="Figure S9A", Unit="Nucleus (per animal)",
        **{"Software call and parameters": f"scDblFinder 1.16.0 per animal (the animal as the sample, expected doublet rate dbr 0.10); RNGkind L'Ecuyer-CMRG, one seed per animal ({int(d.seed.min())}–{int(d.seed.max())}). "
                                           f"Sensitivity call sets: DoubletFinder 2.0.3 per animal with the same seeds (pN 0.25, PCs 1–50, pK at the maximum of the mean-variance-normalized bimodality coefficient (BCmvn) over 0.005–0.30, "
                                           f"expected rates of 5% and 15% after the homotypic adjustment with modelHomotypic on the cell-type labels of the annotation clustering); DoubletFinder at 10% for the agreement with scDblFinder. "
                                           f"Expected doublet rate 10%, close to the overall rate of 10.3% estimated for sci-RNA-seq3 (Cao et al. 2019) and above the approximately {coll:.1f}% expected from barcode collisions alone in this library. "
                                           f"Approximately {f_(n_well)} nuclei per PCR well were distributed over the {f_(n_comb)} combinations of {n_rt} reverse-transcription and {n_lig} ligation barcodes, and under a Poisson model {coll:.1f}% of the occupied barcodes carry two or more nuclei",
           "Tested universe and counts": f"{f_(d.n.sum())} quality-control-passed nuclei of 12 animals; {f_(d.scDbl_calls.sum())} doublets "
                                         f"({100 * d.scDbl_calls.sum() / d.n.sum():.1f}%; {f_(d.scDbl_calls.min())} to {f_(d.scDbl_calls.max())} per animal), removed; Cohen's kappa of DoubletFinder 10% against scDblFinder {kap}; "
                                         f"per-animal doublet fraction by genotype (12 animals, three genotypes), Kruskal–Wallis p={kw.pvalue:.2f}; {f_(M['nuclei']['all_total'])} nuclei retained ({f_(gall['WT'])} wild-type, {f_(gall['mdx23'])} mdx23, and {f_(gall['mdx52'])} mdx52; "
                                         f"{f_(min(pa_all.values()))} to {f_(max(pa_all.values()))} per animal), including the nuclei labeled by transfer",
           "Adjustment": "Not applicable"})]
    lt = pd.read_csv(f"{S1}/02_label_transfer_793.tsv", sep="\t"); nuc = pd.read_csv(f"{S1}/01_doublet_calls_per_nucleus.tsv", sep="\t", usecols=["barcode", "scDbl_class"])
    lt = lt.merge(nuc, on="barcode", how="left"); asg = lt.assigned.astype(str).str.upper() == "TRUE"; rein = asg & (lt.scDbl_class == "singlet")
    excl = (~asg) & (lt.scDbl_class == "singlet")   # R17k (2026-10-26): non-doublet nuclei without a transferred label, excluded (the Methods no longer give this count)
    ck.eq("non-doublets among the transferred nuclei = retained + excluded", int((lt.scDbl_class == "singlet").sum()), int(rein.sum()) + int(excl.sum()), src="02_label_transfer_793.tsv; 01_doublet_calls_per_nucleus.tsv")
    ck.eq("labeled by transfer and retained = dr_manifest reinstated", int(rein.sum()), int(M["reinstated"]["in_all"]), src="dr_manifest.json")
    INFO["pn_reinstated"] = int((rein & (lt.cell_type == "PN_L6_Htr2c")).sum())
    new.append(R(Analysis=f"Label transfer to the {len(lt)} quality-control-passed nuclei not in the annotation clustering", Role="Processing step", Figure="Figure S9A", Unit="Nucleus",
        **{"Software call and parameters": "Seurat 4.3.0.1 FindTransferAnchors and TransferData with the 83,364 nuclei of the annotation clustering as the reference (cell type, annotation cluster, and for PN_L6_Htr2c the sub-cluster); a label kept at a prediction score of at least 0.5",
           "Tested universe and counts": f"{len(lt)} nuclei; {int(asg.sum())} received a cell type, and the {int(rein.sum())} of them not called as doublets were retained ({INFO['pn_reinstated']} in PN_L6_Htr2c), and the {int(excl.sum())} nuclei not called as doublets but without a label were excluded", "Adjustment": "Not applicable"}))
    a = pd.read_csv(f"{S1B}/06_accounting_by_type.tsv", sep="\t"); mk = pd.read_csv(f"{S1B}/06_marker_check_by_cluster.tsv", sep="\t"); an = pd.read_csv(f"{S1B}/06_new_cluster_annotation.tsv", sep="\t")
    A6 = sorted(a.cell_type[a.design == "A"]); unas = int((a.unassigned_majority_14type + a.unassigned_marker_inconsistent + a.unassigned_no_annotation + a.unassigned_unevaluated).sum())
    ck.eq("unassigned = dr_manifest", unas, int(sum(M["unassigned"]["per_animal_unassigned"].values())), src="dr_manifest.json")
    # review record R17j (2026-10-26): unassigned share overall and by genotype, nuclei with a cell type per animal
    den = pd.read_csv(f"{S1B}/06_denominators_by_animal.tsv", sep="\t"); dg = den.groupby("genotype")[["n_S", "n_unassigned"]].sum()
    ck.eq("unassigned in the denominators = accounting", int(den.n_unassigned.sum()), unas, src="06_denominators_by_animal.tsv")
    ck.eq("retained in the denominators = dr_manifest", int(den.n_S.sum()), int(M["nuclei"]["all_total"]), src="06_denominators_by_animal.tsv")
    pun = {g: 100 * dg.loc[g, "n_unassigned"] / dg.loc[g, "n_S"] for g in ("WT", "mdx23", "mdx52")}
    pa_an = M["nuclei"]["per_animal_analysis"]
    new.append(R(Analysis="Re-clustering after doublet removal: annotation kept for 14 types and six types relabeled", Role="Processing step", Figure="Figure S9B", Unit="Cluster and nucleus",
        **{"Software call and parameters": "Retained nuclei re-clustered with the procedure of the annotation clustering (log-normalization, Harmony across the 12 animals, resolution 1.5). The annotation of a type was kept when the type met three criteria (doublet fraction of its clusters, "
                                           "share of its nuclei removed as doublets, agreement of the re-clustering with the annotation clusters). For the other types each new cluster was annotated with the type of the majority of its nuclei, and a nucleus of these types received the type "
                                           "of its new cluster when the cluster detected the markers of the type at no less than half the rate of the reference nuclei and did not detect markers of the other lineage at both more than twice the rate of the reference nuclei and more than five percentage points above it",
           "Tested universe and counts": f"{len(a) - len(A6)} types kept their labels; relabeled: {', '.join(A6)}; {len(an)} new clusters, {int(an.annotation_design.eq('A').sum())} annotated with a relabeled type, {int(mk.status.eq('consistent').sum())} passed the marker check; "
                                         f"the relabeled types kept {100 * a[a.design == 'A'].retention.min():.0f}% to {100 * a[a.design == 'A'].retention.max():.0f}% of their nuclei; {f_(unas)} nuclei received no cell type ({100 * unas / int(M['nuclei']['all_total']):.1f}% of the retained nuclei; {pun['WT']:.1f}% of the wild-type, {pun['mdx23']:.1f}% of the mdx23, and {pun['mdx52']:.1f}% of the mdx52 nuclei); "
                                         f"{f_(M['nuclei']['analysis_total'])} nuclei with a cell type ({f_(min(pa_an.values()))} to {f_(max(pa_an.values()))} per animal)",
           "Adjustment": "Not applicable"}))
    out["_new"] = new
    return out


def cc2_rows(rows, ck):
    """Rows of the second Methods pass (v4/supp_additions_CC2.json): the two rows on the annotation clustering of the mouse data
    rewritten with the doublet calls, the other mouse rows through drtext (at write time), the software row with scDblFinder.
    Since the wording pass (2026-10-22) the integration row states the final procedure: the 83,364 nuclei of the annotation clustering
    and the label transfer of the other 793 quality-control-passed nuclei (the DoubletFinder step of the pooled run is not described)."""
    M = DR.manifest(); out = []
    pnsub = M["PN_L6_Htr2c"]["subclusters"]
    for r in rows:
        r = dict(r)
        if r["Analysis"].startswith("Mouse mPFC sci-RNA-seq3 integration and clustering"):
            assert "83,364 analyzed" in r["Tested universe and counts"], r["Tested universe and counts"]
            r["Unit"] = "Nucleus (83,364 nuclei of 12 animals in the annotation clustering)"
            s = r["Software call and parameters"]
            a_ = "principal-component analysis (150 components). First Harmony integration"
            b_ = "was run again on the 83,364 retained nuclei, followed by"
            assert s.count(a_) == 1 and s.count(b_) == 1, s
            i_ = s.index(" First Harmony integration"); j_ = s.index(b_) + len(b_)
            n_lt = int(M["doublets"]["qc_nuclei"]) - 83364
            ck.eq("nuclei not in the annotation clustering = 84,157 - 83,364 = label transfer rows", n_lt, len(pd.read_csv(f"{S1}/02_label_transfer_793.tsv", sep="\t")), src="02_label_transfer_793.tsv; dr_manifest.json")
            harm = s[s.index("Harmony (RunHarmony"):s.index(" was run again")]
            r["Software call and parameters"] = (s[:i_] + f" The annotation clustering used 83,364 of the {f_(M['doublets']['qc_nuclei'])} quality-control-passed nuclei, with {harm} across the 12 animals, followed by" + s[j_:]
                                                 + f". The other {n_lt} quality-control-passed nuclei received labels by label transfer (row Label transfer)")
            r["Tested universe and counts"] = r["Tested universe and counts"].replace("83,364 analyzed; 42 clusters assigned to 20 cell types",
                f"83,364 in the annotation clustering (42 clusters assigned to 20 cell types); after doublet removal {f_(M['nuclei']['all_total'])} retained and {f_(M['nuclei']['analysis_total'])} with a cell type (rows Doublet calls and Re-clustering after doublet removal)")
            r["_keep"] = True
        elif r["Analysis"].startswith("Sub-clustering of PN_L6_Htr2c"):
            r["Analysis"] = "Sub-clustering of PN_L6_Htr2c"
            r["Unit"] = f"Nucleus (3,482 PN_L6_Htr2c nuclei before doublet removal; {f_(NC['pn'])} analyzed)"
            r["Tested universe and counts"] = (f"3,482 nuclei clustered; {f_(NC['pn'])} after doublet removal ({', '.join(f'{k} {f_(v)}' for k, v in pnsub.items())}), "
                                               f"{INFO.get('pn_reinstated', 0)} of them labeled by transfer")
            r["_keep"] = True
        elif r["Analysis"] == "Comparison of human DP140 detection with the Down-113 Dp140-loss step across cell types":
            c = pd.read_csv(f"{HM}/correlations.tsv", sep="\t")
            prim = c[(c.role == "primary") & (c.mouse_step == "step140") & (c.method == "spearman")].iloc[0]
            g4 = pd.read_csv(f"{CP}/LA/G4_celltype_steps.tsv", sep="\t"); nm = g4[g4.set == DS.mod("CW_Down113")].celltype.nunique()   # mouse types with a step (Figure 4D)
            # R17m (2026-10-26, R17m-B08): the Methods no longer give the pairs, so this row is the place that states the analysis set.
            # The v3 text described the 2026-09 mouse types (IN_Cck paired with In_Neuron_ID2, 16 types, 12 and 15 pairs); after doublet
            # removal IN_Cck has no step in Figure 4D, and the endothelial type has no human counterpart (human endothelial cells excluded)
            cm = pd.read_csv(f"{HM}/class_mapping.tsv", sep="\t"); ex = pd.read_csv(f"{HM}/excluded_classes.tsv", sep="\t"); pp = pd.read_csv(f"{HM}/paired_points.tsv", sep="\t")
            inc = cm[cm.included.astype(str) == "True"]
            ppp = pp[pp.set == prim.set]
            n_col = int((ppp.version == "collapsed").sum()); n_m2o = int((ppp.version == "many-to-one").sum())
            ck.eq("collapsed pairs = human classes of the primary correlation = included human classes", (n_col, int(prim.n_human_classes)), (inc.human_class.nunique(), inc.human_class.nunique()), src="paired_points.tsv; correlations.tsv; class_mapping.tsv")
            ck.eq("many-to-one pairs = included mouse types", n_m2o, len(inc), src="paired_points.tsv; class_mapping.tsv")
            ck.eq("included mouse types are mouse types with a step in Figure 4D", set(inc.mouse_type) <= set(g4[g4.set == DS.mod("CW_Down113")].celltype), True, src="class_mapping.tsv; LA/G4_celltype_steps.tsv")
            unpaired = sorted(set(g4[g4.set == DS.mod("CW_Down113")].celltype) - set(inc.mouse_type))
            ck.eq("the mouse type with a step but no pair is the endothelial type (human endothelial cells excluded)", (unpaired, sorted(cm[cm.included.astype(str) != "True"].mouse_type)), (["Endothelial"], ["Endothelial"]), src="class_mapping.tsv")
            nomap = ex[ex.reason == "no mapped mouse type"].celltype.tolist()
            NAMES = {"Fibroblast": "fibroblasts", "Mural": "mural cells", "Pericyte": "pericytes", "In_Neuron_ID2": "In_Neuron_ID2"}
            ck.eq("human classes without a mouse counterpart", sorted(nomap), sorted(NAMES), src="excluded_classes.tsv")
            ck.eq("IN_Cck not paired", "IN_Cck" in set(inc.mouse_type), False, src="class_mapping.tsv")
            s = r["Software call and parameters"]
            for a, b in (("; IN_Cck to the residual In_Neuron_ID2 class)", ")"),
                         ("(27 nuclei in FCtx1); human classes without a counterpart among the 16 mouse types (fibroblasts, mural cells, and pericytes) not used",
                          f"(27 nuclei in FCtx1) and left the mouse endothelial type unpaired; human classes without a counterpart among the {nm} mouse types of Figure 4D "
                          f"({', '.join(NAMES[x] for x in ['Fibroblast', 'Mural', 'Pericyte'])}, and the residual In_Neuron_ID2 interneuron class) not used"),
                         ("(12 pairs)", f"({n_col} pairs)"), ("(15 pairs)", f"({n_m2o} pairs)")):
                assert s.count(a) == 1, (a, s)
                s = s.replace(a, b)
            r["Software call and parameters"] = s
            r["Tested universe and counts"] = f"{int(prim.n_human_classes)} human classes and {len(inc)} mouse types ({n_col} pairs collapsed, {n_m2o} many-to-one); {nm} mouse types have a step in Figure 4D"
        elif r["Analysis"].startswith("GO biological-process over-representation of the 136, 113, and 23 genes"):
            # the seven terms of the matched null (TERMS7 of analysis_g13_go.py) were selected from the results for the lower genes
            # before doublet removal; wording pass (2026-10-22): the wording of Methods, without the count of that gene set
            oc = old_counts(); s = r["Software call and parameters"]
            a7 = "Seven terms selected from the results for the 113 lower genes compared with"
            assert s.count(a7) == 1 and oc["down"] == 113, (s, oc)
            r["Software call and parameters"] = s.replace(a7, "Seven terms, selected from the results for the lower genes before doublet removal, compared with")
        elif r["Analysis"] == "Software environments and random seeds":
            s = r["Software call and parameters"]
            if "scDblFinder" not in s:
                r["Software call and parameters"] = s.replace("DoubletFinder 2.0.3,", "DoubletFinder 2.0.3, scDblFinder 1.16.0,", 1)
                ck.eq("software row names scDblFinder", "scDblFinder 1.16.0" in r["Software call and parameters"], True, src="supp_additions_CC2.json")
        out.append(r)
    keep = [x.pop("_keep", None) for x in out]
    return out


def extra_sheets(ck):
    sh = []
    README_NOTES.clear()
    # ---------------- AUCell seeds (D1; stage 3, 2026-10-22: preregistration addendum 7)
    # One row per seed on the 3,298 analyzed nuclei (L11s of the mirror, summarized by M12s into seeds_new_nuclei.json and .tsv).
    # Wording pass (2026-10-22): the reference columns of the 3,482 nuclei before doublet removal (old_3482) are no longer written,
    # and the column names carry no nucleus-set prefix (one set; the definitions name it).
    sj = json.load(open(f"{L11S}/seeds_new_nuclei.json")); stl = pd.read_csv(f"{L11S}/seeds_new_nuclei.tsv", sep="\t")
    L11 = json.load(open(f"{F6}/L11_aucell_run.json")); NREG = int(L11["regulons"]["n"]); S0 = int(L11["seed"])
    seeds = [int(x) for x in sj["seeds"]]
    ck.eq("seeds: ten consecutive seeds from the fixed seed of L11", (seeds, int(sj["preregistered_seed"])), (list(range(S0, S0 + 10)), S0), src="L11s/seeds_new_nuclei.json")
    ck.eq("analyzed nuclei = PN_L6_Htr2c of the mirror = L11", (int(sj["new_3298"]["n_nuclei"]), int(L11["n_nuclei"])), (NC["pn"], NC["pn"]), src="seeds_new_nuclei.json; L11_aucell_run.json")
    rp = sj["reproduction"]
    ck.eq("seed sweep: the fixed seed reproduces L11 (nucleus AUC, animal means, limma table)", (bool(rp["ok"]), float(rp["per_nucleus_vs_L11"]), bool(rp["per_animal_md5_equal_L11"]), bool(rp["limma_md5_equal_L11"])), (True, 0.0, True, True), src="seeds_new_nuclei.json reproduction")
    ck.eq("TSV rows = regulons x seeds x two nucleus sets", (len(stl), sorted(stl.nuclei_set.unique()), sorted(stl.seed.unique().tolist())), (NREG * 10 * 2, ["new_3298", "old_3482"], seeds), src="seeds_new_nuclei.tsv")
    SETS = [("new_3298", None, f"the {f_(sj['new_3298']['n_nuclei'])} PN_L6_Htr2c nuclei retained after doublet removal")]
    C_ = lambda lab, x: x[:1].upper() + x[1:]   # column name (no nucleus-set prefix since the wording pass)
    for key, _, _ in SETS:
        X = sj[key]
        for sd in seeds:
            t = stl[(stl.nuclei_set == key) & (stl.seed == sd)].set_index("regulon"); ps = X["per_seed"][str(sd)]
            ck.eq(f"{key} seed {sd}: nominal count = TSV limma p<0.05; Wilcoxon count = TSV q<0.05", (int(ps["nominal_n"]), int(ps["wilcox_q05_mdx52"])), (int((t.limma_p < 0.05).sum()), int((t.wilcox_q_mdx52 < 0.05).sum())), src="seeds_new_nuclei.tsv")
            for r in FOCUS:
                fv = X["focus"][r]["per_seed"][str(sd)]
                ck.eq(f"{key} seed {sd} {r}: JSON = TSV", all(math.isclose(float(fv[a_]), float(t.loc[r, b_]), rel_tol=1e-9, abs_tol=1e-300) for a_, b_ in (("limma_logFC", "limma_logFC"), ("limma_p", "limma_p"), ("wilcox_q_mdx52", "wilcox_q_mdx52"))), True, src="seeds_new_nuclei.tsv")
    lim = pd.read_csv(f"{F6}/F6_limma_dp140_regulon_stats.csv").set_index("regulon")
    g11 = pd.read_csv(f"{CP}/LC/G11a_regulon_cellwise_all.tsv", sep="\t"); g11 = g11[g11.contrast == "mdx23_vs_mdx52"].set_index("regulon")
    # stage 3, preregistration addendum 8 (2026-10-22): the nucleus-level mixed model of M12a run on each seed by M12t
    lj = json.load(open(f"{L11S}/lmm_seeds_summary.json")); C52 = "mdx23_vs_mdx52"; ELK = "Elk4(+)"
    ck.eq("mixed model per seed: seeds and fixed seed = the AUCell sweep", ([int(x) for x in lj["seeds"]], int(lj["fixed_seed"])), (seeds, S0), src="L11s/lmm_seeds_summary.json")
    ck.eq("mixed model per seed: the fixed seed reproduces the main G11a outputs of M12a byte for byte", bool(lj["reproduction_fixed_seed"]["ok"]), True, src="lmm_seeds_summary.json reproduction_fixed_seed")
    ck.eq("mixed model per seed: Wilcoxon, mean difference and limma p of M12a = M12s, every seed", all(v["ok"] for d_ in lj["m12s_crosscheck"].values() for v in d_.values()), True, src="lmm_seeds_summary.json m12s_crosscheck")
    lmt = {}
    for sd in seeds:
        t_ = pd.read_csv(f"{L11S}/lmm_seed{sd}.tsv", sep="\t"); t_ = t_[t_.contrast == C52].set_index("regulon"); lmt[sd] = t_
        ps_ = lj["per_seed"][str(sd)][C52]
        ck.eq(f"mixed model seed {sd}: regulons at Wald q<0.05 and t q<0.05 (JSON = table)", (int(ps_["lmm_wald_q05_n"]), int(ps_["lmm_t6_q05_n"])), (int((t_.lmm_q_wald < 0.05).sum()), int((t_.lmm_q_t6 < 0.05).sum())), src=f"L11s/lmm_seed{sd}.tsv")
        ck.eq(f"mixed model seed {sd}: Elk4 Wald q and t q (JSON = table)", (float(ps_["focus"][ELK]["lmm_q_wald"]), float(ps_["focus"][ELK]["lmm_q_t6"])), (float(t_.loc[ELK, "lmm_q_wald"]), float(t_.loc[ELK, "lmm_q_t6"])), src=f"L11s/lmm_seed{sd}.tsv")
        ck.eq(f"mixed model seed {sd}: Wilcoxon q of the five factors (M12a table = M12s table)", all(math.isclose(float(t_.loc[r, "wilcox_q"]), float(stl[(stl.nuclei_set == "new_3298") & (stl.seed == sd)].set_index("regulon").loc[r, "wilcox_q_mdx52"]), rel_tol=5e-6) for r in FOCUS), True, src="lmm_seed<seed>.tsv; seeds_new_nuclei.tsv")
    ck.series("fixed seed, analyzed nuclei: mixed-model Wald and t q of all regulons = G11a", np.r_[lmt[S0].loc[g11.index, "lmm_q_wald"].values, lmt[S0].loc[g11.index, "lmm_q_t6"].values], np.r_[g11.lmm_q_wald.values, g11.lmm_q_t6.values], src="LC/G11a_regulon_cellwise_all.tsv")
    t0 = stl[(stl.nuclei_set == "new_3298") & (stl.seed == S0)].set_index("regulon")
    ck.eq("fixed seed, analyzed nuclei: nominal count = F6_limma_dp140_regulon_stats.csv", int(sj["new_3298"]["per_seed"][str(S0)]["nominal_n"]), int((lim["P.Value"] < 0.05).sum()), src="F6_limma_dp140_regulon_stats.csv")
    ck.series("fixed seed, analyzed nuclei: limma p of all regulons = F6_limma_dp140_regulon_stats.csv", np.isclose(t0.loc[lim.index, "limma_p"].values, lim["P.Value"].values, rtol=1e-9, atol=0), np.ones(len(lim), bool), src="F6_limma_dp140_regulon_stats.csv")
    ck.series("fixed seed, analyzed nuclei: Wilcoxon q of all regulons = G11a (six significant digits)", np.isclose(t0.loc[g11.index, "wilcox_q_mdx52"].values, g11.wilcox_q.values, rtol=1e-5, atol=0), np.ones(len(g11), bool), src="LC/G11a_regulon_cellwise_all.tsv")
    short = lambda r: r.replace("(+)", "")
    rows_ = []
    for sd in seeds:
        d = {"AUCell seed": sd, "Fixed seed of the primary analysis": yn(sd == S0)}
        for key, lab, _ in SETS:
            X = sj[key]; ps = X["per_seed"][str(sd)]
            d[C_(lab, f"regulons at limma p<0.05 (n)")] = int(ps["nominal_n"])
            d[C_(lab, f"regulons at nucleus-level Wilcoxon q<0.05 (n)")] = int(ps["wilcox_q05_mdx52"])
            if key == "new_3298":   # addendum 8: the mixed model per seed (analyzed nuclei only)
                d[C_(lab, f"regulons at mixed-model Wald q<0.05 (n)")] = int(lj["per_seed"][str(sd)][C52]["lmm_wald_q05_n"])
            for r in FOCUS:
                fv = X["focus"][r]["per_seed"][str(sd)]
                d[C_(lab, f"{short(r)} limma logFC")] = float(fv["limma_logFC"]); d[C_(lab, f"{short(r)} limma p")] = float(fv["limma_p"]); d[C_(lab, f"{short(r)} Wilcoxon q")] = float(fv["wilcox_q_mdx52"])
            tt = stl[(stl.nuclei_set == key) & (stl.seed == sd)].set_index("regulon")
            for r in FOCUS_TSV:
                d[C_(lab, f"{short(r)} limma logFC")] = float(tt.loc[r, "limma_logFC"]); d[C_(lab, f"{short(r)} limma p")] = float(tt.loc[r, "limma_p"]); d[C_(lab, f"{short(r)} Wilcoxon q")] = float(tt.loc[r, "wilcox_q_mdx52"])
            if key == "new_3298":
                ef = lj["per_seed"][str(sd)][C52]["focus"][ELK]
                d[C_(lab, f"Elk4 mixed-model Wald q")] = float(ef["lmm_q_wald"]); d[C_(lab, f"Elk4 mixed-model t q (6 df)")] = float(ef["lmm_q_t6"])
        rows_.append(d)
    df = pd.DataFrame(rows_)
    cols = [("AUCell seed", "Seed of pySCENIC aucell; AUCell breaks ties in each nucleus's gene ranking at random"),
            ("Fixed seed of the primary analysis", f"Yes for seed {S0}, the fixed seed of the primary analysis; with it the analyzed nuclei give the values of the regulon tests in the paper")]
    nf = {}
    for key, lab, desc in SETS:
        cols += [(C_(lab, f"regulons at limma p<0.05 (n)"), f"Number of the {NREG} regulons at nominal p<0.05 in the limma test of the animal means, mdx23 vs mdx52 (four animals each), with this seed, on {desc}"),
                 (C_(lab, f"regulons at nucleus-level Wilcoxon q<0.05 (n)"), f"Number of the {NREG} regulons at Benjamini–Hochberg q<0.05 in the two-sided Wilcoxon rank-sum test of the nuclei, mdx23 vs mdx52, with this seed, on {desc} (nuclei treated as independent)")]
        if key == "new_3298":
            cols += [(C_(lab, f"regulons at mixed-model Wald q<0.05 (n)"), f"Number of the {NREG} regulons at Benjamini–Hochberg q<0.05 by the Wald z test of the genotype term in a linear mixed model of the nucleus AUC with a random intercept for the animal (REML; mdx23 vs mdx52, eight animals; the model of the fixed-seed analysis), with this seed, on {desc}")]
        for r in FOCUS:
            cols += [(C_(lab, f"{short(r)} limma logFC"), f"limma (lmFit, eBayes) logFC of the animal-mean AUC of the {short(r)} regulon, mdx23 minus mdx52, on {desc}"),
                     (C_(lab, f"{short(r)} limma p"), f"Moderated t p of the {short(r)} regulon (animal means), on {desc}"),
                     (C_(lab, f"{short(r)} Wilcoxon q"), f"Benjamini–Hochberg q (over the {NREG} regulons) of the two-sided Wilcoxon rank-sum test of the {short(r)} regulon AUC, nuclei of mdx23 vs mdx52, on {desc}")]
            nf.update({C_(lab, f"{short(r)} limma logFC"): "0.0000", C_(lab, f"{short(r)} limma p"): "0.0000", C_(lab, f"{short(r)} Wilcoxon q"): "0.00E+00"})
        for r in FOCUS_TSV:
            cols += [(C_(lab, f"{short(r)} limma logFC"), f"limma (lmFit, eBayes) logFC of the animal-mean AUC of the {short(r)} regulon, mdx23 minus mdx52, on {desc}"),
                     (C_(lab, f"{short(r)} limma p"), f"Moderated t p of the {short(r)} regulon (animal means), on {desc}"),
                     (C_(lab, f"{short(r)} Wilcoxon q"), f"Benjamini–Hochberg q (over the {NREG} regulons) of the two-sided Wilcoxon rank-sum test of the {short(r)} regulon AUC, nuclei of mdx23 vs mdx52, on {desc}")]
            nf.update({C_(lab, f"{short(r)} limma logFC"): "0.0000", C_(lab, f"{short(r)} limma p"): "0.0000", C_(lab, f"{short(r)} Wilcoxon q"): "0.00E+00"})
        if key == "new_3298":
            cols += [(C_(lab, f"Elk4 mixed-model Wald q"), f"Benjamini–Hochberg q (over the {NREG} regulons) of the Wald z test of the Elk4 regulon in the linear mixed model of the nucleus AUC with a random intercept for the animal, mdx23 vs mdx52, on {desc}"),
                     (C_(lab, f"Elk4 mixed-model t q (6 df)"), f"Benjamini–Hochberg q (over the {NREG} regulons) of the same mixed-model statistic of the Elk4 regulon referred to a t distribution with 6 degrees of freedom (eight animals minus two), on {desc}")]
            nf.update({C_(lab, f"Elk4 mixed-model Wald q"): "0.0000", C_(lab, f"Elk4 mixed-model t q (6 df)"): "0.0000"})
    ck.eq("AUCell seeds sheet: columns as defined", list(df.columns), [c for c, _ in cols], src="this sheet")
    N_ = sj["new_3298"]
    rng = lambda X, k: (min(int(v[k]) for v in X["per_seed"].values()), max(int(v[k]) for v in X["per_seed"].values()))
    g = lambda x: f"{float(x):#.2g}"
    pr = lambda X, r: f"{short(r)} {g(X['focus'][r]['limma_p_range'][0])}–{g(X['focus'][r]['limma_p_range'][1])} (below 0.05 with {int(X['focus'][r]['limma_p_below_005_seeds'])} of 10 seeds)"
    for X in (N_,):
        for r in FOCUS:
            v = [float(X["focus"][r]["per_seed"][str(sd)]["limma_p"]) for sd in seeds]; q = [float(X["focus"][r]["per_seed"][str(sd)]["wilcox_q_mdx52"]) for sd in seeds]
            ck.eq(f"{r}: ranges and counts of the JSON = per-seed values", (min(v), max(v), sum(x < 0.05 for x in v), sum(x < 0.05 for x in q)), (float(X["focus"][r]["limma_p_range"][0]), float(X["focus"][r]["limma_p_range"][1]), int(X["focus"][r]["limma_p_below_005_seeds"]), int(X["focus"][r]["wilcox_q_mdx52_below_005_seeds"])), src="seeds_new_nuclei.json")
        ck.eq("nominal range of the JSON = per-seed counts", tuple(int(x) for x in X["nominal_n_range"]), rng(X, "nominal_n"), src="seeds_new_nuclei.json")
    LA_ = lj["across_seeds"][C52]; LE = LA_["focus"][ELK]
    wn = [int(lj["per_seed"][str(sd)][C52]["lmm_wald_q05_n"]) for sd in seeds]
    ck.eq("mixed model: Wald q<0.05 count range of the JSON = per-seed counts", tuple(int(x) for x in LA_["lmm_wald_q05_n_range"]), (min(wn), max(wn)), src="lmm_seeds_summary.json")
    ck.eq("mixed model: Elk4 ranges of the JSON = per-seed values", (float(LE["lmm_q_wald_range"][0]), float(LE["lmm_q_wald_range"][1]), float(LE["lmm_q_t6_range"][0]), float(LE["lmm_q_t6_range"][1])),
          (min(float(df_v) for df_v in df[C_(None, "Elk4 mixed-model Wald q")]), max(float(df_v) for df_v in df[C_(None, "Elk4 mixed-model Wald q")]), min(float(df_v) for df_v in df[C_(None, "Elk4 mixed-model t q (6 df)")]), max(float(df_v) for df_v in df[C_(None, "Elk4 mixed-model t q (6 df)")])), src="this sheet")
    hit = sorted(LA_["regulons_lmm_wald_q05_seed_count"].items(), key=lambda kv: (-int(kv[1]), kv[0]))
    hits_txt = "; ".join(f"{k} with {int(v)} of 10" for k, v in hit) if hit else "none"
    elk_seeds = [int(x) for x in LE["seeds_lmm_q_wald_below_005"]]
    elk_where = ("only with the fixed seed" if elk_seeds == [S0] else f"with {len(elk_seeds)} of 10 seeds")
    lmm_note = (f"Mixed model over the ten seeds on the analyzed nuclei: {min(wn)} to {max(wn)} regulons reached Wald q<0.05 per seed "
                f"({wn[0]} with the fixed seed), and " + ("none reached q<0.05 by the t test with 6 degrees of freedom with any seed. " if int(LA_['lmm_t6_q05_n_range'][1]) == 0 else f"{int(LA_['lmm_t6_q05_n_range'][0])} to {int(LA_['lmm_t6_q05_n_range'][1])} reached q<0.05 by the t test with 6 degrees of freedom. ") +
                f"Regulons at Wald q<0.05 with any seed: {hits_txt}. Elk4 had Wald q {g(LE['lmm_q_wald_range'][0])}–{g(LE['lmm_q_wald_range'][1])}, below 0.05 {elk_where}, "
                f"and t q {g(LE['lmm_q_t6_range'][0])}–{g(LE['lmm_q_t6_range'][1])}; the sign of its estimate was the same with every seed"
                + ("" if LE["lmm_beta_same_sign_all"] else " (it was not)") + ". "
                f"All fits of this contrast converged with every seed ({int(LA_['lmm_converged_n_range'][0])} of {NREG}).")
    assert LE["lmm_beta_same_sign_all"] and int(LA_["lmm_converged_n_range"][0]) == NREG and not LA_["lmm_no_fit"], "mixed-model note: the wording assumes one sign and all fits converged"
    same = [short(r) for r in FOCUS if N_["focus"][r]["limma_logFC_same_sign_all"]]; flip = [short(r) for r in FOCUS if not N_["focus"][r]["limma_logFC_same_sign_all"]]
    same_cw = [short(r) for r in FOCUS if N_["focus"][r]["cw_mean_diff_mdx52_same_sign_all"]]; flip_cw = [short(r) for r in FOCUS if not N_["focus"][r]["cw_mean_diff_mdx52_same_sign_all"]]
    lst = lambda xs: ", ".join(xs[:-1]) + (" and " if len(xs) > 1 else "") + xs[-1] if xs else "none"
    wq = "; ".join(f"{short(r)} with {int(N_['focus'][r]['wilcox_q_mdx52_below_005_seeds'])} of 10" for r in FOCUS)
    notes = [f"Seed {S0} is the fixed seed of the primary analysis. With it the sweep reproduced the primary run exactly (largest difference of the nucleus AUC {float(rp['per_nucleus_vs_L11']):g}; animal means and limma table identical; Wilcoxon q within {float(rp['wilcox_vs_G11a_mdx52']['max_abs_dq']):.1g} of the primary table, written to six significant digits), so the first row gives the values of the regulon tests in the paper.",
             f"Over the ten seeds on the analyzed nuclei, {rng(N_, 'nominal_n')[0]} to {rng(N_, 'nominal_n')[1]} regulons reached nominal limma p<0.05 and {rng(N_, 'wilcox_q05_mdx52')[0]} to {rng(N_, 'wilcox_q05_mdx52')[1]} differed across nuclei at Wilcoxon q<0.05; {lst([short(x) for x in N_['nominal_in_all_seeds']])} reached nominal p<0.05 with every seed.",
             "limma p over the ten seeds on the analyzed nuclei: " + "; ".join(pr(N_, r) for r in FOCUS) + ".",
             f"Wilcoxon q<0.05 over the ten seeds on the analyzed nuclei: {wq}.",
             f"The sign of the limma logFC was the same with every seed for {lst(same)}" + (f", and changed with the seed for {lst(flip)}" if flip else "") + f"; the sign of the nucleus-level mean difference was the same with every seed for {lst(same_cw)}" + (f", and changed for {lst(flip_cw)}" if flip_cw else "") + ".",
             f"Tests: limma on the animal means of the AUC (the model of the primary regulon test), mdx23 vs mdx52 with four animals each, nominal p<0.05; two-sided Wilcoxon rank-sum test of the nucleus AUC, mdx23 vs mdx52, Benjamini–Hochberg over the {NREG} regulons within each seed, with nuclei treated as independent; on the analyzed nuclei also the linear mixed model of the fixed-seed analysis (nucleus AUC with a random intercept for the animal, REML), with the Wald z test and the t test with 6 degrees of freedom, Benjamini–Hochberg over the {NREG} regulons within each seed.",
             lmm_note]
    sh.append(dict(name="AUCell seeds", df=df.astype(object).where(df.notna(), None), columns=cols, numfmt=nf,
                   description=f"One row per AUCell seed ({seeds[0]} to {seeds[-1]}; {S0} is the fixed seed of the primary analysis), on the {f_(N_['n_nuclei'])} PN_L6_Htr2c nuclei retained after doublet removal: the regulons at nominal limma p<0.05 per animal, at nucleus-level Wilcoxon q<0.05 and at Wald q<0.05 in the nucleus-level linear mixed model, the limma logFC and p and the Wilcoxon q of Zfp148, Hivep2, Satb2, Tcf4, Pou3f2, Fos, Hdac2 and Klf7, and the mixed-model Wald and 6-df t q of Elk4.",
                   unit="Animal for limma (four per genotype; animal means of the nucleus AUC); nucleus for the Wilcoxon test (nuclei treated as independent); nucleus with a random intercept for the animal for the mixed model",
                   tests=["limma moderated t test of the animal-mean AUC, mdx23 vs mdx52, nominal p<0.05", f"Two-sided Wilcoxon rank-sum test of the nucleus AUC, mdx23 vs mdx52, Benjamini–Hochberg over {NREG} regulons",
                          f"Linear mixed model of the nucleus AUC with a random intercept for the animal (REML), Wald z test and t test with 6 degrees of freedom, mdx23 vs mdx52, Benjamini–Hochberg over {NREG} regulons"],
                   sources=[f"{L11S}/seeds_new_nuclei.json", f"{L11S}/seeds_new_nuclei.tsv", f"{L11S}/lmm_seeds_summary.json"] + [f"{L11S}/lmm_seed{sd}.tsv" for sd in seeds] + [f"{F6}/L11_aucell_run.json", f"{F6}/F6_limma_dp140_regulon_stats.csv", f"{CP}/LC/G11a_regulon_cellwise_all.tsv"],
                   notes=notes))
    README_NOTES.extend(("AUCell seeds", x) for x in notes)
    return sh
