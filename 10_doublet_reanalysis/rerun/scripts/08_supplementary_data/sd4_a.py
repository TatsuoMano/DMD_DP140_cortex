"""Supplementary Data v4, part A: byte-identical copies (keys 1,2,3,4,8,10,13), key 14 and key 15.
Keys 7 and 11 were copies until 2026-10-06; they are now rebuilt by sd4_f2 (three GWAS, author decisions F2 and A-a)."""
# --- stage-3 B1 copy (2026-10-22) of Manuscript/Reviews/nc_rebuild_2026-09-28/v4/sd4_a.py: mouse-dependent inputs from the mirror of $DR_VARIANT (rerun/dr_paths.tsv,
# rerun/lib/drpaths.py guard), counts from the mirror, outputs to candidate/supplementary_data_v4/ (drsupp.py); edits in SUPP_EDITS.tsv ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.dirname(_o.path.abspath(__file__)))
import drsupp; DR, DS = drsupp.setup()
# --- end of preamble ---
from sd4_common import *
import shutil, hashlib, copy
import sd4_g

SV = f"{CP}/server"; LD = f"{CP}/LD"
UNCHANGED = [1, 2, 10]   # stage-3 B1: human-only files; keys 3, 4, 8 are built by sd4_dr_3/4/8, key 13 by sd4_dr_13 (expressed-universe counts)
NC = drsupp.counts(); LBL = drsupp.labels()   # stage-3 B1: counts and module labels of the mirror



def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def copy_unchanged():
    for n in UNCHANGED:
        src = f"{V3DIR}/Supplementary_Data_{n}.xlsx"; dst = f"{OUTDIR}/Supplementary_Data_{n}.xlsx"
        shutil.copyfile(src, dst)
        assert sha(src) == sha(dst), n
        e = copy.deepcopy(v3_manifest_entry(n))
        e["key"] = n; e["file"] = dst
        e["status"] = "carried over from v3, byte-identical (sha256 checked at copy)"
        e["sha256"] = sha(dst)
        add = extra_readme_notes(n)   # part I (2026-09-29): README notes written by the second Methods pass (CC2)
        if add:
            wb = openpyxl.load_workbook(dst)
            ws = wb["README"]
            rows = list(ws.iter_rows(values_only=True))
            nums = [int(r[1]) for r in rows if r and r[0] == "Note" and str(r[1]).isdigit()]
            k = max(nums) if nums else 0
            for t in add:
                k += 1
                ws.append(["Note", str(k), t])
            wb.save(dst)
            e["status"] = "carried over from v3 (data sheets identical); README notes appended in v4 for settings moved out of Methods"
            e["sha256_v3_source"] = sha(src); e["sha256"] = sha(dst); e["v4_cc2_readme_notes"] = add
        e["asserts_v3"] = e.get("asserts")
        e["check_failures"] = 0
        MAN["files"].append(e)
        print(f"Supplementary_Data_{n}.xlsx: copied, sha256 {e['sha256'][:12]}")


def build14():
    ck = Check("SD14")
    NB = 21823
    SVN = json.load(open(f"{SV}/sv_report_numbers.json"))   # stage-3 B1: per-contrast counts of the mirror (analysis_sv_report_numbers.py)
    nd = lambda k: int(SVN[k]["def_hi_id1"]) + int(SVN[k]["def_lo_id1"])
    specs = [("mdx23_vs_mdx52", "mdx23 vs mdx52", "mdx23", "mdx52", nd("mdx23_vs_mdx52"), "canonical"),
             ("mdx23_vs_WT", "mdx23 vs wild type", "mdx23", "WT", nd("mdx23_vs_WT"), ""),
             ("mdx52_vs_WT", "mdx52 vs wild type", "mdx52", "WT", nd("mdx52_vs_WT"), "")]
    assert specs[0][4] == NC["cw"], (specs[0][4], NC["cw"])
    rep = pd.read_csv(f"{SV}/sv1_repro_summary.csv")
    sheets = []
    ncell = {"mdx23": NC["pn_mdx23"], "mdx52": NC["pn_mdx52"], "WT": NC["pn_WT"]}
    for key, sname, i1, i2, ndef, _ in specs:
        d = pd.read_csv(f"{SV}/cw_full_{key}.csv")
        ck.eq(f"{key} rows", len(d), NB, src="server/cw_full_*.csv (21,823 features of the object)")
        ck.eq(f"{key} unique genes", d.gene.nunique(), NB)
        ck.eq(f"{key} ident.1", set(d["ident.1"]), {i1}); ck.eq(f"{key} ident.2", set(d["ident.2"]), {i2})
        ck.eq(f"{key} n1", set(d["n_ident.1"]), {ncell[i1]}, src="dr_manifest.json PN_L6_Htr2c per genotype")
        ck.eq(f"{key} n2", set(d["n_ident.2"]), {ncell[i2]}, src="dr_manifest.json PN_L6_Htr2c per genotype")
        # Bonferroni factor check against the stored padj (all genes)
        padj_re = np.minimum(1.0, d.p_val * NB)
        ck.eq(f"{key} max |Bonferroni recomputed - stored|", float(np.max(np.abs(padj_re - d.p_val_adj))), 0.0, tol=1e-12, src="same table (p x 21,823)")
        meet = (d.p_val_adj < 0.05) & (d["avg_log2FC"].abs() > 0.25) & (d[["pct.1", "pct.2"]].max(axis=1) >= 0.1)
        ck.eq(f"{key} genes meeting the definition", int(meet.sum()), ndef, src="sv_report_numbers.json")
        if key == "mdx23_vs_mdx52":
            ck.eq("new_down", int((meet & (d.avg_log2FC > 0)).sum()), int(rep.new_down[0]), src="sv1_repro_summary.csv")
            ck.eq("new_up", int((meet & (d.avg_log2FC < 0)).sum()), int(rep.new_up[0]), src="sv1_repro_summary.csv")
            ck.eq("n_genes_returned", len(d), int(rep.n_genes_returned[0]), src="sv1_repro_summary.csv")
        else:
            up = int((meet & (d.avg_log2FC > 0)).sum()); dn = int((meet & (d.avg_log2FC < 0)).sum())
            ck.eq(f"{key} higher+lower = definition", up + dn, ndef)
        out = pd.DataFrame({
            "Gene": d.gene,
            f"avg log2FC {sname}": d["avg_log2FC"],
            "p (Wilcoxon rank-sum)": d.p_val,
            "Bonferroni-adjusted p": d.p_val_adj,
            f"Fraction of nuclei expressing, {i1}": d["pct.1"],
            f"Fraction of nuclei expressing, {i2}": d["pct.2"],
            "Meets the cell-wise definition": meet.map(lambda b: "yes" if b else "no"),
            "Direction where the definition is met": np.where(~meet, "", np.where(d.avg_log2FC > 0, f"Higher in {i1}", f"Lower in {i1}")),
        })
        out = out.sort_values(["Bonferroni-adjusted p", "Gene"], kind="stable").reset_index(drop=True) if False else out
        lab = {"mdx23": "mdx23", "mdx52": "mdx52", "WT": "wild-type"}
        cols = [
            ("Gene", "Mouse gene symbol; all 21,823 features of the Seurat object, in the row order of the Seurat output (ascending p)"),
            (f"avg log2FC {sname}", f"Seurat FindMarkers average log2 fold change, {lab[i1]} minus {lab[i2]} (pseudocount 1, log2(mean(expm1(data))+1) difference); positive means higher in {lab[i1]}"),
            ("p (Wilcoxon rank-sum)", "Two-sided Wilcoxon rank-sum p with nuclei as observations. It treats nuclei as independent"),
            ("Bonferroni-adjusted p", "p x 21,823 (all features in the object, independent of min.pct), capped at 1"),
            (f"Fraction of nuclei expressing, {i1}", f"Fraction (0-1) of {lab[i1]} PN_L6_Htr2c nuclei with at least one count (Seurat pct.1)"),
            (f"Fraction of nuclei expressing, {i2}", f"Fraction (0-1) of {lab[i2]} PN_L6_Htr2c nuclei with at least one count (Seurat pct.2)"),
            ("Meets the cell-wise definition", f"yes if Bonferroni-adjusted p < 0.05, |avg log2FC| > 0.25 and the larger of the two fractions >= 0.1 (the definition that gives the {NC['cw']} genes in the mdx23 vs mdx52 contrast)"),
            ("Direction where the definition is met", f"Higher or Lower in {lab[i1]} than in {lab[i2]}; empty where the definition is not met"),
        ]
        nfm = {c: "0.0000" for c, _ in cols[1:2]}
        nfm.update({"p (Wilcoxon rank-sum)": "0.00E+00", "Bonferroni-adjusted p": "0.00E+00",
                    f"Fraction of nuclei expressing, {i1}": "0.000", f"Fraction of nuclei expressing, {i2}": "0.000"})
        nn = {"mdx23_vs_mdx52": (NC["pn_mdx23"], NC["pn_mdx52"]), "mdx23_vs_WT": (NC["pn_mdx23"], NC["pn_WT"]), "mdx52_vs_WT": (NC["pn_mdx52"], NC["pn_WT"])}[key]
        sheets.append(dict(
            name=sname, df=out, columns=cols, numfmt=nfm, widths={"Gene": 14},
            description=f"Cell-wise test of every gene of the object in PN_L6_Htr2c, {lab[i1]} ({nn[0]:,} nuclei) against {lab[i2]} ({nn[1]:,} nuclei).",
            unit="Nucleus (12 animals, 4 per genotype; the nuclei are the observations)",
            tests=["Seurat 4.3 FindMarkers, two-sided Wilcoxon rank-sum test (min.pct 0, logfc.threshold 0), Bonferroni over all 21,823 features"],
            sources=[f"{SV}/cw_full_{key}.csv", f"{SV}/sv1_repro_summary.csv", f"{SV}/REPORT.md (SV1)"],
            notes=["The cell-wise p treats nuclei as independent, so it does not account for variation between animals; the animal-level estimates are in Supplementary Data 5 and the mixed-model estimates in Supplementary Data 6.",
                   f"{ndef} genes meet the definition in this contrast."]))
    # By cell type
    ov = pd.read_csv(f"{SV}/cw_by_celltype_overlap.csv")
    de = pd.read_csv(f"{SV}/cw_by_celltype_DE_genes.csv")
    scope = pd.read_csv(f"{SV}/cw_by_celltype_scope.csv")   # stage-3 B1: tested types of the mirror (allowed types, at least 20 nuclei in mdx23 and in mdx52)
    ck.eq("scope types = allowed types of dr_manifest", sorted(scope.cell_type), sorted(DS.allowed_types()), src="cw_by_celltype_scope.csv")
    ck.eq("cell types tested = scope", sorted(ov.cell_type), sorted(scope.cell_type[scope.tested]), src="cw_by_celltype_scope.csv")
    skipped = scope[~scope.tested]; ck.eq("types skipped have fewer than 20 nuclei in mdx23 or mdx52", bool(((skipped.n_mdx23 < 20) | (skipped.n_mdx52 < 20)).all()), True, src="cw_by_celltype_scope.csv")
    g = de.groupby("cell_type")
    ck.series("n_DE = rows of the per-gene table", ov.set_index("cell_type").n_DE.loc[ov.cell_type].values, g.size().reindex(ov.cell_type, fill_value=0).values, src="cw_by_celltype_DE_genes.csv")
    ck.series("n_down = Down calls", ov.n_down_lower_in_mdx52.values, g.apply(lambda x: int((x.def136 == "DP140_loss_Down").sum())).reindex(ov.cell_type, fill_value=0).values, src="cw_by_celltype_DE_genes.csv")
    ck.series("n_up = Up calls", ov.n_up_higher_in_mdx52.values, g.apply(lambda x: int((x.def136 == "DP140_loss_Up").sum())).reindex(ov.cell_type, fill_value=0).values, src="cw_by_celltype_DE_genes.csv")
    ck.series("overlap136_same_dir", ov.overlap136_same_dir.values, g.in136_same_dir.sum().reindex(ov.cell_type, fill_value=0).values.astype(int), src="cw_by_celltype_DE_genes.csv")
    ck.series("PN_L6_Htr2c overlaps the signature fully", [int(ov.set_index("cell_type").overlap136_same_dir["PN_L6_Htr2c"])], [NC["cw"]], src="cw_by_celltype_overlap.csv")
    ck.series("n_total = WT+mdx23+mdx52", ov.n_total.values, (ov.n_WT + ov.n_mdx23 + ov.n_mdx52).values, src="cw_by_celltype_overlap.csv")
    ck.eq("PN_L6_Htr2c nuclei", int(ov.set_index("cell_type").n_total["PN_L6_Htr2c"]), NC["pn"], src="dr_manifest.json")
    ov2 = ov.rename(columns={
        "cell_type": "Cell type", "n_total": "Nuclei, all genotypes", "n_WT": "Nuclei, wild-type", "n_mdx23": "Nuclei, mdx23", "n_mdx52": "Nuclei, mdx52",
        "n_tested_genes": "Genes with an mdx23 vs mdx52 test result", "n_DE": "Genes meeting the definition",
        "n_down_lower_in_mdx52": "Lower in mdx52", "n_up_higher_in_mdx52": "Higher in mdx52",
        "overlap136_same_dir": f"Overlap with the {NC['cw']}, same direction", "overlap_down113_same_dir": f"Overlap with the {NC['cw_down']} lower in mdx52, same direction",
        "overlap_up23_same_dir": f"Overlap with the {NC['cw_up']} higher in mdx52, same direction", "overlap136_opposite_dir": f"Overlap with the {NC['cw']}, opposite direction"})
    ov_cols = [
        ("Cell type", "Cell type label of the Seurat object (cell_type)"),
        ("Nuclei, all genotypes", "Nuclei of the cell type in the 12 animals"),
        ("Nuclei, wild-type", "Wild-type nuclei"), ("Nuclei, mdx23", "mdx23 nuclei"), ("Nuclei, mdx52", "mdx52 nuclei"),
        ("Genes with an mdx23 vs mdx52 test result", "Genes returned by FindMarkers in the cell type after the min.pct 0.1 and logfc.threshold 0.25 filters (the Bonferroni correction is still over all 21,823 features)"),
        ("Genes meeting the definition", "Genes with Bonferroni-adjusted p < 0.05, |avg log2FC| > 0.25 and the larger fraction >= 0.1 in the cell type"),
        ("Lower in mdx52", "Genes meeting the definition with avg log2FC (mdx23 minus mdx52) > 0"),
        ("Higher in mdx52", "Genes meeting the definition with avg log2FC (mdx23 minus mdx52) < 0"),
        (f"Overlap with the {NC['cw']}, same direction", f"Genes meeting the definition that are among the {NC['cw']} genes of PN_L6_Htr2c with the same direction"),
        (f"Overlap with the {NC['cw_down']} lower in mdx52, same direction", f"Same, restricted to the {NC['cw_down']} genes lower in mdx52 in PN_L6_Htr2c"),
        (f"Overlap with the {NC['cw_up']} higher in mdx52, same direction", f"Same, restricted to the {NC['cw_up']} genes higher in mdx52 in PN_L6_Htr2c"),
        (f"Overlap with the {NC['cw']}, opposite direction", f"Genes meeting the definition that are among the {NC['cw']} genes with the opposite direction"),
    ]
    sheets.append(dict(name="By cell type", df=ov2[[c for c, _ in ov_cols]], columns=ov_cols, numfmt={}, widths={"Cell type": 16},
        description=f"Cell-wise mdx23 vs mdx52 test in each cell type with at least 20 nuclei in both genotypes ({len(ov)} types), the number of genes meeting the definition and their overlap with the {NC['cw']} genes of PN_L6_Htr2c.",
        unit="Nucleus (cell-wise; one row per cell type)",
        tests=["Seurat 4.3 FindMarkers, two-sided Wilcoxon rank-sum test (min.pct 0.1, logfc.threshold 0.25) per cell type; then the cell-wise definition"],
        sources=[f"{SV}/cw_by_celltype_overlap.csv", f"{SV}/cw_by_celltype_DE_genes.csv", f"{SV}/REPORT.md (SV4)"],
        notes=["; ".join(f"{r.cell_type} was skipped ({r.reason}: {r.n_mdx23} mdx23 and {r.n_mdx52} mdx52 nuclei)" for r in skipped.itertuples()) + ".",
               "The cell-wise p treats nuclei as independent; the per-gene rows behind these counts are in the next sheet."]))
    de2 = pd.DataFrame({
        "Cell type": de.cell_type, "Gene": de.gene,
        "avg log2FC mdx23 vs mdx52": de.avg_log2FC, "p (Wilcoxon rank-sum)": de.p_val, "Bonferroni-adjusted p": de.p_val_adj,
        "Fraction of nuclei expressing, mdx23": de["pct.1"], "Fraction of nuclei expressing, mdx52": de["pct.2"],
        "Nuclei, mdx23": de["n_ident.1"], "Nuclei, mdx52": de["n_ident.2"],
        "Direction": de.def136.map({"DP140_loss_Down": "Lower in mdx52", "DP140_loss_Up": "Higher in mdx52"}),
        f"Among the {NC['cw']} with the same direction": de.in136_same_dir.map(lambda b: "yes" if bool(b) else "no"),
    })
    ck.eq("per-gene rows = sum of the genes meeting the definition", len(de2), int(ov.n_DE.sum()), src="cw_by_celltype_DE_genes.csv")
    ck.eq("per-gene direction not missing", int(de2.Direction.isna().sum()), 0)
    de_cols = [
        ("Cell type", "Cell type label"), ("Gene", "Mouse gene symbol"),
        ("avg log2FC mdx23 vs mdx52", "Seurat average log2 fold change, mdx23 minus mdx52; positive means lower in mdx52"),
        ("p (Wilcoxon rank-sum)", "Two-sided Wilcoxon rank-sum p with nuclei as observations. It treats nuclei as independent"),
        ("Bonferroni-adjusted p", "p x 21,823"),
        ("Fraction of nuclei expressing, mdx23", "Seurat pct.1"), ("Fraction of nuclei expressing, mdx52", "Seurat pct.2"),
        ("Nuclei, mdx23", "mdx23 nuclei of the cell type"), ("Nuclei, mdx52", "mdx52 nuclei of the cell type"),
        ("Direction", "Lower or Higher in mdx52 than in mdx23"),
        (f"Among the {NC['cw']} with the same direction", f"yes if the gene is one of the {NC['cw']} genes of PN_L6_Htr2c with the same direction"),
    ]
    sheets.append(dict(name="By cell type genes", df=de2, columns=de_cols,
        numfmt={"avg log2FC mdx23 vs mdx52": "0.0000", "p (Wilcoxon rank-sum)": "0.00E+00", "Bonferroni-adjusted p": "0.00E+00", "Fraction of nuclei expressing, mdx23": "0.000", "Fraction of nuclei expressing, mdx52": "0.000"},
        widths={"Cell type": 16, "Gene": 14},
        description=f"The genes meeting the cell-wise definition in each cell type ({len(de2):,} rows), behind the counts of the previous sheet.",
        unit="Nucleus (cell-wise; one row per cell type and gene)",
        tests=["Seurat 4.3 FindMarkers, two-sided Wilcoxon rank-sum test per cell type; then the cell-wise definition"],
        sources=[f"{SV}/cw_by_celltype_DE_genes.csv"],
        notes=["The cell-wise p treats nuclei as independent."]))
    title = "Cell-wise tests of all genes in PN_L6_Htr2c for the three genotype contrasts, and cell-wise gene counts by cell type"
    unit = {"Nucleus": "Every sheet is a cell-wise test with nuclei as the observations (12 animals, 4 per genotype). The cell-wise p treats nuclei as independent."}
    tests = [("Seurat FindMarkers", "Two-sided Wilcoxon rank-sum test (Seurat 4.3.0.1), Bonferroni over the 21,823 features of the object"),
             ("Cell-wise definition", "Bonferroni-adjusted p < 0.05, |avg log2FC| > 0.25 and the larger fraction of expressing nuclei >= 0.1")]
    pts = ["Sheets 1-3 give every gene of the object (21,823 rows each) for the three contrasts among mdx23, mdx52 and wild type in PN_L6_Htr2c.",
           f"The mdx23 vs mdx52 sheet reproduces the {NC['cw']} genes ({NC['cw_down']} lower and {NC['cw_up']} higher in mdx52).",
           f"By cell type gives the number of genes meeting the definition in each of {len(ov)} cell types and the overlap with the {NC['cw']}."]
    finish(14, title, sheets, unit, tests, "log2FC, log2 fold change; mdx23, Dmd mutant lacking Dp427 (exon 23 nonsense); mdx52, Dmd mutant lacking Dp427 and Dp140 (exon 52 deletion); PN_L6_Htr2c, layer 6 projection neuron cluster expressing Htr2c.",
           ["The cell-wise p treats nuclei as independent, so it does not account for variation between animals.",
            "The Bonferroni correction is over all 21,823 features of the object, independent of min.pct.",
            "log2FC sign: ident.1 minus ident.2. In the mdx23 vs mdx52 sheet, positive means lower expression in mdx52."], ck, pts)


def build15():
    ck = Check("SD15")
    main = pd.read_csv(f"{LD}/G2_class_tests_main_summary.tsv", sep="\t")
    al = pd.read_csv(f"{LD}/G2_class_tests_all.tsv", sep="\t")
    rp = pd.read_csv(f"{LD}/G2_reproduction_pb.tsv", sep="\t")
    ck.eq("main rows", len(main), 15, src="G2_class_tests_main_summary.tsv"); ck.eq("all rows", len(al), 165); ck.eq("repro rows", len(rp), 27)
    ck.eq("contrasts", set(main.contrast), {"Dp140-loss step (mdx23 vs mdx52)", "Dp427-only step (mdx23 vs WT)", "mdx52 vs WT"})
    ck.eq("classes", set(main.set), {"SFARI", "SynGO", "SynGO_post_only", "GENCC", "G2P_DD"})
    ck.eq("universe", set(main.universe), {NC["univ"]})
    # main summary against the main setting of the all table
    am = al[al.setting == "main"].reset_index(drop=True)
    ck.eq("main setting rows", len(am), 15)
    mm = main.merge(am, on=["contrast", "set"], suffixes=("", "_all"), validate="1:1")
    for c in ["n_in", "matched_shift", "matched_p_one_sided", "BH_q_5classes", "ranksum_p_two_sided"]:
        ck.series(f"main vs all: {c}", mm[c].values, mm[c + "_all"].values, tol=0.0, src="G2_class_tests_all.tsv main setting")
    # BH over the five classes within contrast x setting
    for (s, c), g in al.groupby(["setting", "contrast"]):
        ck.series(f"BH {s}/{c}", g.BH_q_5classes.values, bh(g.matched_p_one_sided.values), tol=1e-9, src="recomputed BH over 5 classes")
    ck.eq("settings", al.setting.nunique(), 11, src="G2_class_tests_all.tsv")
    ck.eq("reproduction |shift - existing|", float(np.max(np.abs(rp.matched_shift - rp.existing_matched_shift))), 0.0, tol=1e-9, src="G2_reproduction_pb.tsv")
    ck.eq("R1 rows", int(rp.run.str.startswith("R1").sum()), 12); ck.eq("R2 rows", int(rp.run.str.startswith("R2").sum()), 15)
    m2 = main.rename(columns={"contrast": "Contrast", "set": "Class", "universe": "Universe genes", "n_in": "Genes in class", "matched_shift": "Matched shift (z)",
                              "matched_p_one_sided": "Matched p (one-sided)", "BH_q_5classes": "BH q over 5 classes", "ranksum_p_two_sided": "Rank-sum p (two-sided, unmatched)"})
    mcols = [("Contrast", "Genotype contrast. Dp140-loss step: mdx23 vs mdx52; Dp427-only step: mdx23 vs wild type; mdx52 vs wild type is the total effect"),
             ("Class", "Resource class: SFARI, SynGO, SynGO post-synaptic only, GenCC, or G2P developmental disorders (strict 1:1 human-mouse orthology)"),
             ("Universe genes", "Genes with pseudo-bulk baseMean >= 5 in PN_L6_Htr2c (the tested universe)"),
             ("Genes in class", "Universe genes belonging to the class"),
             ("Matched shift (z)", "Mean cell-wise z (from the Wilcoxon p, signed) of the class genes minus the mean of an expression-matched random gene set, in z units (20 detection bins, 20,000 draws)"),
             ("Matched p (one-sided)", "Fraction of draws with a shift at least as large as observed, (count + 1)/(20,000 + 1); floor 5e-5"),
             ("BH q over 5 classes", "Benjamini-Hochberg q over the 5 classes within the contrast"),
             ("Rank-sum p (two-sided, unmatched)", "Two-sided Wilcoxon rank-sum p of the statistic in the class genes against all other universe genes, without expression matching")]
    a2 = al.rename(columns={"setting": "Setting", "description": "Setting description", "mode": "Orthology mode", "statistic": "Statistic", "matching": "Matching",
        "contrast": "Contrast", "set": "Class", "universe": "Universe genes", "n_in": "Genes in class", "mean_stat_in": "Mean statistic, class", "mean_stat_out": "Mean statistic, other genes",
        "matched_shift": "Matched shift", "matched_p_one_sided": "Matched p (one-sided)", "ranksum_p_two_sided": "Rank-sum p (two-sided, unmatched)",
        "capped_bins": "Capped bins", "draws": "Draws", "seed": "Seed", "BH_q_5classes": "BH q over 5 classes"})
    a2["Setting description"] = a2["Setting description"].astype(str).str.replace("PB baseMean", "pseudo-bulk baseMean", regex=False)   # 2026-09-29 (author): no PB abbreviation
    acols = [("Setting", "Setting key (main plus ten sensitivity settings)"), ("Setting description", "What was varied"),
             ("Orthology mode", "Orthology mapping used for the class membership (strict_keepU is the main one)"),
             ("Statistic", "z: signed z from the Wilcoxon p (positive = lower in mdx52 for the Dp140-loss step and mdx52 vs wild type, lower in mdx23 for the Dp427-only step); lfc: avg log2FC oriented the same way"),
             ("Matching", "Matching of the random sets: det20/det10/det40, 20/10/40 bins of the fraction of nuclei expressing; bm20, 20 bins of pseudo-bulk baseMean; grid5, 5 x 5 grid of detection by baseMean"),
             ("Contrast", "Genotype contrast"), ("Class", "Resource class"), ("Universe genes", f"Genes in the tested universe of the setting ({NC['univ']:,} genes with pseudo-bulk baseMean >= 5 unless the setting changes it; in setting d_pct0.1 the universe is restricted to genes with the larger fraction of nuclei expressing >= 0.1 in the contrast, so it differs by contrast)"),
             ("Genes in class", "Universe genes belonging to the class"),
             ("Mean statistic, class", "Mean statistic of the class genes"), ("Mean statistic, other genes", "Mean statistic of the remaining universe genes"),
             ("Matched shift", "Class mean minus the mean of an expression-matched random set (z units for cell-wise settings)"),
             ("Matched p (one-sided)", "(count of draws with shift >= observed + 1)/(draws + 1)"),
             ("Rank-sum p (two-sided, unmatched)", "Two-sided Wilcoxon rank-sum p of the class against the other universe genes"),
             ("Capped bins", "Number of matching bins in which the class had more genes than the pool allowed (draws were capped)"),
             ("Draws", "Number of random matched sets"), ("Seed", "numpy default_rng seed sequence [20260929, setting, contrast, class]"),
             ("BH q over 5 classes", "Benjamini-Hochberg q over the 5 classes within contrast and setting")]
    r2 = rp.rename(columns={"run": "Run", "contrast": "Contrast", "set": "Class", "n_in": "Genes in class", "universe": "Universe genes", "matched_shift": "Matched shift (Wald z)",
        "matched_p": "Matched p (one-sided)", "existing_matched_shift": "Reference script matched shift", "existing_matched_p": "Reference script matched p"})
    rcols = [("Run", "R1: exact port of the animal-level class-test script (seed 5); R2: the vectorized sampler used for the cell-wise tests"),
             ("Contrast", "Animal-level contrast (pseudo-bulk DESeq2, 4 vs 4 animals)"), ("Class", "Resource class"),
             ("Genes in class", "Universe genes belonging to the class"), ("Universe genes", "Genes with pseudo-bulk baseMean >= 5"),
             ("Matched shift (Wald z)", "Class mean of the animal-level Wald statistic minus an expression-matched random set, in Wald units"),
             ("Matched p (one-sided)", "One-sided empirical p"), ("Reference script matched shift", "Value written by the animal-level class-test script (reproduction target)"),
             ("Reference script matched p", "Value written by the animal-level class-test script (reproduction target)")]
    nf = {"Matched shift (z)": "0.0000", "Matched p (one-sided)": "0.0000", "BH q over 5 classes": "0.0000", "Rank-sum p (two-sided, unmatched)": "0.00E+00"}
    src = [f"{LD}/G2_class_tests_main_summary.tsv", f"{LD}/G2_class_tests_all.tsv", f"{LD}/G2_reproduction_pb.tsv", f"{LD}/REPORT.md", f"{LD}/analysis_G2_cellwise_class_tests.py"]
    sheets = [
        dict(name="Main", df=m2[[c for c, _ in mcols]], columns=mcols, numfmt=nf,
             description="Cell-wise class tests in the main setting, three contrasts by five resource classes. The primary test is the two-sided Wilcoxon rank-sum of the class against all other expressed genes. The comparison with expression-matched random gene sets is a sensitivity check that accounts for expression level.",
             unit="Gene (the class test ranks genes by a nucleus-level statistic; the statistic treats nuclei as independent)",
             tests=["Primary: two-sided Wilcoxon rank-sum of the signed cell-wise z, class genes against all other expressed genes", "Sensitivity: class mean of the signed cell-wise z against 20,000 expression-matched random gene sets (one-sided); BH over 5 classes"], sources=src[:1] + src[3:],
             notes=["Shifts are in z units of the cell-wise Wilcoxon statistic, which treats nuclei as independent. Compare p values, not shift sizes, with the animal-level sheet (Wald units)."]),
        dict(name="Sensitivity", df=a2[[c for c, _ in acols]], columns=acols, numfmt={"Matched p (one-sided)": "0.0000", "Matched shift": "0.0000", "Mean statistic, class": "0.0000", "Mean statistic, other genes": "0.0000", "BH q over 5 classes": "0.0000", "Rank-sum p (two-sided, unmatched)": "0.00E+00"},
             description="All 11 settings (main plus 10 sensitivity settings) by 3 contrasts by 5 classes (165 rows).",
             unit="Gene (class test)", tests=["As in Main"], sources=src[1:2] + src[3:],
             notes=["Settings vary the universe, the matching (detection or baseMean bins, bin number), the statistic (z, log2FC, class-level), the orthology mode and the gene-name key."]),
        dict(name="Animal-level ranking", df=r2[[c for c, _ in rcols]], columns=rcols, numfmt={"Matched shift (Wald z)": "0.0000", "Matched p (one-sided)": "0.0000", "Reference script matched shift": "0.0000", "Reference script matched p": "0.0000"},
             description="The expression-matched class test (sensitivity check) applied to the animal-level (pseudo-bulk) ranking, with the values written by the class-test script for reproduction. The two-sided rank-sum against all expressed genes on this ranking is in Supplementary Table 2.",
             unit="Animal (pseudo-bulk DESeq2, 4 vs 4 animals; the statistic is the Wald statistic)", tests=["Sensitivity: class mean of the pseudo-bulk Wald statistic against expression-matched random sets (one-sided)"], sources=src[2:3] + src[3:],
             notes=["The shift is in Wald units, not comparable in size to the cell-wise z shifts."]),
    ]
    unit = {"Gene": "Each row is a class test over genes. In the cell-wise sheets the ranking statistic comes from nuclei treated as independent; in the animal-level sheet it comes from a 4 vs 4 animal pseudo-bulk model."}
    # R6 2026-10-13 (author decision on the expressed-gene universe): the rank-sum against all expressed genes is the primary
    # test, the expression-matched comparison a sensitivity check (was: "Class test | One-sided expression-matched ...", then "Rank-sum").
    tests = [("Rank-sum (primary)", "Two-sided Wilcoxon rank-sum p of the class genes against all other expressed genes of the universe, without expression matching. The direction is the class mean minus the mean of the other genes"),
             ("Matched class test (sensitivity)", "To account for expression level, one-sided comparison with expression-matched random gene sets (20,000 draws, 20 bins, seed default_rng([20260929, setting, contrast, class])); BH over 5 classes within contrast and setting")]
    sd4_g.patch15(sheets[2], ck)
    finish(15, "Class-level tests of resource sets in the cell-wise and animal-level rankings", sheets, unit, tests,
           "BH, Benjamini-Hochberg; SFARI, SFARI Gene; SynGO, synaptic gene ontology; GenCC, Gene Curation Coalition; G2P, Gene2Phenotype developmental disorders; DD, developmental disorders.",
           ["The cell-wise statistics treat nuclei as independent and do not account for variation between animals.",
            "The 5 classes are SFARI, SynGO, SynGO post-synaptic only, GenCC and G2P developmental disorders; membership by strict 1:1 human-mouse orthology (MGI HGNC key)."],
           ck, ["Main gives the three contrasts by five classes in the main setting.", "Sensitivity gives all 165 rows of the 11 settings.", "Animal-level ranking gives the pseudo-bulk version and its reproduction of the earlier values."] + sd4_g.POINTS15)
