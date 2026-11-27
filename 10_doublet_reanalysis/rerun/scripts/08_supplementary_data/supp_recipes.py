"""Replacement lists of the Supplementary Data part copies (stage 3, B1; used by make_supp_copies.py).

Each entry: (old, new, count, reason). Kinds of change:
  * old fixed counts (136, 113, 23, 50, 31, 19, 3,482, 1,095, 906, 1,481, 7,687 ...) in asserts replaced by the counts of the
    mirror (drsupp.counts(): signature_summary.json, the L06 rule on the DESeq2 table, dr_manifest.json, the M06 universe) or by
    the value of a second file of the same mirror (sv_report_numbers.json, the mixed-model summary, ...);
  * the same counts in written text (sheet names, column definitions, descriptions, notes) made from those counts;
  * asserts against REPORT.md texts or v2/v3 manuscript values of the old data, which the mirror does not have, dropped or
    replaced by a check against a table of the mirror (reason given per row);
  * script-text reads pointed at the retargeted copies (rerun/scripts/...) or at the doublet-rerun server scripts.
"""

NCDEF = "NC = drsupp.counts(); LBL = drsupp.labels()   # stage-3 B1: counts and module labels of the mirror\n"


def add_recipes(RECIPES, V4, HERE, LB1IMP):
    # ------------------------------------------------------------------ sd4_a: keys 14 and 15 (UNCHANGED narrowed to the human and resource files)
    RECIPES["sd4_a.py"] = (f"{V4}/sd4_a.py", [
        # wording pass (2026-10-22): the reproduction target of key 15 is the class-test script, not an earlier analysis
        ('"existing_matched_shift": "Earlier matched shift", "existing_matched_p": "Earlier matched p"', '"existing_matched_shift": "Reference script matched shift", "existing_matched_p": "Reference script matched p"', 1, "wording pass: no 'earlier' (the values are those of the animal-level class-test script on the same data)"),
        ('"R1: exact port of the earlier animal-level test (seed 5);', '"R1: exact port of the animal-level class-test script (seed 5);', 1, "wording pass"),
        ('("Earlier matched shift", "Value of the earlier animal-level analysis (reproduction target)"),', '("Reference script matched shift", "Value written by the animal-level class-test script (reproduction target)"),', 1, "wording pass"),
        ('("Earlier matched p", "Value of the earlier animal-level analysis (reproduction target)")', '("Reference script matched p", "Value written by the animal-level class-test script (reproduction target)")', 1, "wording pass"),
        ('"Earlier matched shift": "0.0000", "Earlier matched p": "0.0000"', '"Reference script matched shift": "0.0000", "Reference script matched p": "0.0000"', 1, "wording pass"),
        ('with the values of the earlier analysis for reproduction.', 'with the values written by the class-test script for reproduction.', 1, "wording pass"),
        ('UNCHANGED = [1, 2, 3, 4, 8, 10, 13]   # 7 and 11 rebuilt by sd4_f2 since 2026-10-06',
         'UNCHANGED = [1, 2, 10]   # stage-3 B1: human-only files; keys 3, 4, 8 are built by sd4_dr_3/4/8, key 13 by sd4_dr_13 (expressed-universe counts)\n' + NCDEF,
         1, "keys 3, 4, 8, 13 depend on the mouse data and are rebuilt from the mirror"),
        ('    NB = 21823\n    specs = [("mdx23_vs_mdx52", "mdx23 vs mdx52", "mdx23", "mdx52", 136, "canonical"),\n             ("mdx23_vs_WT", "mdx23 vs wild type", "mdx23", "WT", 122, ""),\n             ("mdx52_vs_WT", "mdx52 vs wild type", "mdx52", "WT", 270, "")]',
         '    NB = 21823\n    SVN = json.load(open(f"{SV}/sv_report_numbers.json"))   # stage-3 B1: per-contrast counts of the mirror (analysis_sv_report_numbers.py)\n'
         '    nd = lambda k: int(SVN[k]["def_hi_id1"]) + int(SVN[k]["def_lo_id1"])\n'
         '    specs = [("mdx23_vs_mdx52", "mdx23 vs mdx52", "mdx23", "mdx52", nd("mdx23_vs_mdx52"), "canonical"),\n             ("mdx23_vs_WT", "mdx23 vs wild type", "mdx23", "WT", nd("mdx23_vs_WT"), ""),\n             ("mdx52_vs_WT", "mdx52 vs wild type", "mdx52", "WT", nd("mdx52_vs_WT"), "")]\n'
         '    assert specs[0][4] == NC["cw"], (specs[0][4], NC["cw"])',
         1, "genes meeting the definition per contrast from sv_report_numbers.json of the mirror (was 136, 122, 270)"),
        ('    ncell = {"mdx23": 1095, "mdx52": 906, "WT": 1481}', '    ncell = {"mdx23": NC["pn_mdx23"], "mdx52": NC["pn_mdx52"], "WT": NC["pn_WT"]}',
         1, "PN_L6_Htr2c nuclei per genotype from dr_manifest.json"),
        ('src="server/REPORT.md SV1-a (21,823 features)"', 'src="server/cw_full_*.csv (21,823 features of the object)"', 1, "source label: the mirror has no REPORT.md"),
        ('src="server/REPORT.md SV1-a nuclei counts"', 'src="dr_manifest.json PN_L6_Htr2c per genotype"', 2, "source label"),
        ('src="server/REPORT.md SV1-b/SV1-c and sv1_repro_summary.csv"', 'src="sv_report_numbers.json"', 1, "source label"),
        ('("Meets the cell-wise definition", "yes if Bonferroni-adjusted p < 0.05, |avg log2FC| > 0.25 and the larger of the two fractions >= 0.1 (the definition that gives the 136 genes in the mdx23 vs mdx52 contrast)")',
         '("Meets the cell-wise definition", f"yes if Bonferroni-adjusted p < 0.05, |avg log2FC| > 0.25 and the larger of the two fractions >= 0.1 (the definition that gives the {NC[\'cw\']} genes in the mdx23 vs mdx52 contrast)")',
         1, "count in text from the mirror"),
        ('nn = {"mdx23_vs_mdx52": (1095, 906), "mdx23_vs_WT": (1095, 1481), "mdx52_vs_WT": (906, 1481)}[key]',
         'nn = {"mdx23_vs_mdx52": (NC["pn_mdx23"], NC["pn_mdx52"]), "mdx23_vs_WT": (NC["pn_mdx23"], NC["pn_WT"]), "mdx52_vs_WT": (NC["pn_mdx52"], NC["pn_WT"])}[key]',
         1, "nuclei per genotype from dr_manifest.json"),
        ('    ck.eq("cell types", len(ov), 19, src="server/REPORT.md SV4")\n    ck.eq("Ependymal skipped", int((ov.cell_type == "Ependymal").sum()), 0, src="server/REPORT.md SV4")',
         '    scope = pd.read_csv(f"{SV}/cw_by_celltype_scope.csv")   # stage-3 B1: tested types of the mirror (allowed types, at least 20 nuclei in mdx23 and in mdx52)\n'
         '    ck.eq("scope types = allowed types of dr_manifest", sorted(scope.cell_type), sorted(DS.allowed_types()), src="cw_by_celltype_scope.csv")\n'
         '    ck.eq("cell types tested = scope", sorted(ov.cell_type), sorted(scope.cell_type[scope.tested]), src="cw_by_celltype_scope.csv")\n'
         '    skipped = scope[~scope.tested]; ck.eq("types skipped have fewer than 20 nuclei in mdx23 or mdx52", bool(((skipped.n_mdx23 < 20) | (skipped.n_mdx52 < 20)).all()), True, src="cw_by_celltype_scope.csv")',
         1, "tested types from the scope table of the mirror (was 19 types, Ependymal skipped)"),
        ('    ck.series("overlap136 + opposite <= 136 and PN_L6_Htr2c = 136", [int(ov.set_index("cell_type").overlap136_same_dir["PN_L6_Htr2c"])], [136], src="server/REPORT.md SV4")',
         '    ck.series("PN_L6_Htr2c overlaps the signature fully", [int(ov.set_index("cell_type").overlap136_same_dir["PN_L6_Htr2c"])], [NC["cw"]], src="cw_by_celltype_overlap.csv")',
         1, "signature size of the mirror"),
        ('    ck.eq("PN_L6_Htr2c nuclei", int(ov.set_index("cell_type").n_total["PN_L6_Htr2c"]), 3482, src="server/REPORT.md")',
         '    ck.eq("PN_L6_Htr2c nuclei", int(ov.set_index("cell_type").n_total["PN_L6_Htr2c"]), NC["pn"], src="dr_manifest.json")', 1, "nuclei from dr_manifest.json"),
        ('"overlap136_same_dir": "Overlap with the 136, same direction", "overlap_down113_same_dir": "Overlap with the 113 lower in mdx52, same direction",\n        "overlap_up23_same_dir": "Overlap with the 23 higher in mdx52, same direction", "overlap136_opposite_dir": "Overlap with the 136, opposite direction"})',
         '"overlap136_same_dir": f"Overlap with the {NC[\'cw\']}, same direction", "overlap_down113_same_dir": f"Overlap with the {NC[\'cw_down\']} lower in mdx52, same direction",\n        "overlap_up23_same_dir": f"Overlap with the {NC[\'cw_up\']} higher in mdx52, same direction", "overlap136_opposite_dir": f"Overlap with the {NC[\'cw\']}, opposite direction"})',
         1, "column names from the mirror counts"),
        ('        ("Overlap with the 136, same direction", "Genes meeting the definition that are among the 136 genes of PN_L6_Htr2c with the same direction"),\n'
         '        ("Overlap with the 113 lower in mdx52, same direction", "Same, restricted to the 113 genes lower in mdx52 in PN_L6_Htr2c"),\n'
         '        ("Overlap with the 23 higher in mdx52, same direction", "Same, restricted to the 23 genes higher in mdx52 in PN_L6_Htr2c"),\n'
         '        ("Overlap with the 136, opposite direction", "Genes meeting the definition that are among the 136 genes with the opposite direction"),',
         '        (f"Overlap with the {NC[\'cw\']}, same direction", f"Genes meeting the definition that are among the {NC[\'cw\']} genes of PN_L6_Htr2c with the same direction"),\n'
         '        (f"Overlap with the {NC[\'cw_down\']} lower in mdx52, same direction", f"Same, restricted to the {NC[\'cw_down\']} genes lower in mdx52 in PN_L6_Htr2c"),\n'
         '        (f"Overlap with the {NC[\'cw_up\']} higher in mdx52, same direction", f"Same, restricted to the {NC[\'cw_up\']} genes higher in mdx52 in PN_L6_Htr2c"),\n'
         '        (f"Overlap with the {NC[\'cw\']}, opposite direction", f"Genes meeting the definition that are among the {NC[\'cw\']} genes with the opposite direction"),',
         1, "column definitions from the mirror counts"),
        ('description="Cell-wise mdx23 vs mdx52 test in each cell type with at least 20 nuclei in both genotypes, the number of genes meeting the definition and their overlap with the 136 genes of PN_L6_Htr2c.",',
         'description=f"Cell-wise mdx23 vs mdx52 test in each cell type with at least 20 nuclei in both genotypes ({len(ov)} types), the number of genes meeting the definition and their overlap with the {NC[\'cw\']} genes of PN_L6_Htr2c.",',
         1, "count in text"),
        ('notes=["Ependymal was skipped because it has 19 mdx23 nuclei (fewer than 20).",',
         'notes=["; ".join(f"{r.cell_type} was skipped ({r.reason}: {r.n_mdx23} mdx23 and {r.n_mdx52} mdx52 nuclei)" for r in skipped.itertuples()) + ".",',
         1, "skipped types from the scope table of the mirror"),
        ('        "Among the 136 with the same direction": de.in136_same_dir.map(lambda b: "yes" if bool(b) else "no"),',
         f'        f"Among the {{NC[\'cw\']}} with the same direction": de.in136_same_dir.map(lambda b: "yes" if bool(b) else "no"),', 1, "column name"),
        ('    ck.eq("per-gene rows", len(de2), 1814, src="cw_by_celltype_DE_genes.csv")',
         '    ck.eq("per-gene rows = sum of the genes meeting the definition", len(de2), int(ov.n_DE.sum()), src="cw_by_celltype_DE_genes.csv")', 1, "row count from the overlap table of the mirror (was 1,814)"),
        ('        ("Among the 136 with the same direction", "yes if the gene is one of the 136 genes of PN_L6_Htr2c with the same direction"),',
         '        (f"Among the {NC[\'cw\']} with the same direction", f"yes if the gene is one of the {NC[\'cw\']} genes of PN_L6_Htr2c with the same direction"),', 1, "column definition"),
        ('description="The genes meeting the cell-wise definition in each cell type (1,814 rows), behind the counts of the previous sheet.",',
         'description=f"The genes meeting the cell-wise definition in each cell type ({len(de2):,} rows), behind the counts of the previous sheet.",', 1, "row count in text"),
        ('    pts = ["Sheets 1-3 give every gene of the object (21,823 rows each) for the three contrasts among mdx23, mdx52 and wild type in PN_L6_Htr2c.",\n           "The mdx23 vs mdx52 sheet reproduces the 136 genes (113 lower and 23 higher in mdx52).",\n           "By cell type gives the number of genes meeting the definition in each of 19 cell types and the overlap with the 136."]',
         '    pts = ["Sheets 1-3 give every gene of the object (21,823 rows each) for the three contrasts among mdx23, mdx52 and wild type in PN_L6_Htr2c.",\n           f"The mdx23 vs mdx52 sheet reproduces the {NC[\'cw\']} genes ({NC[\'cw_down\']} lower and {NC[\'cw_up\']} higher in mdx52).",\n           f"By cell type gives the number of genes meeting the definition in each of {len(ov)} cell types and the overlap with the {NC[\'cw\']}."]',
         1, "counts in text"),
        # build15
        ('    ck.eq("main rows", len(main), 15, src="LD/REPORT.md"); ck.eq("all rows", len(al), 165); ck.eq("repro rows", len(rp), 27)',
         '    ck.eq("main rows", len(main), 15, src="G2_class_tests_main_summary.tsv"); ck.eq("all rows", len(al), 165); ck.eq("repro rows", len(rp), 27)', 1, "source label"),
        ('    ck.eq("universe", set(main.universe), {7687})', '    ck.eq("universe", set(main.universe), {NC["univ"]})', 1, "expressed universe of the mirror (M06)"),
        ('    ck.eq("settings", al.setting.nunique(), 11, src="LD/REPORT.md")', '    ck.eq("settings", al.setting.nunique(), 11, src="G2_class_tests_all.tsv")', 1, "source label"),
        ('    ck.eq("main SynGO post-only step shift", round(float(main[(main.contrast.str.startswith("Dp140")) & (main.set == "SynGO_post_only")].matched_shift.iloc[0]), 3), 0.290, src="LD/REPORT.md main result")\n',
         '', 1, "assert against the old REPORT.md value dropped (the mirror has no REPORT.md); the value is written from the table"),
        ('("Universe genes", "Genes in the tested universe of the setting (7,687 genes with pseudo-bulk baseMean >= 5 unless',
         '("Universe genes", f"Genes in the tested universe of the setting ({NC[\'univ\']:,} genes with pseudo-bulk baseMean >= 5 unless', 1, "universe in text"),
        ('g.size().loc[ov.cell_type]', 'g.size().reindex(ov.cell_type, fill_value=0)', 1, "a tested type with no gene meeting the definition has no row in the per-gene table (IN_Cck in the main mirror)"),
        ('g.apply(lambda x: int((x.def136 == "DP140_loss_Down").sum())).loc[ov.cell_type]', 'g.apply(lambda x: int((x.def136 == "DP140_loss_Down").sum())).reindex(ov.cell_type, fill_value=0)', 1, "as above"),
        ('g.apply(lambda x: int((x.def136 == "DP140_loss_Up").sum())).loc[ov.cell_type]', 'g.apply(lambda x: int((x.def136 == "DP140_loss_Up").sum())).reindex(ov.cell_type, fill_value=0)', 1, "as above"),
        ('g.in136_same_dir.sum().loc[ov.cell_type]', 'g.in136_same_dir.sum().reindex(ov.cell_type, fill_value=0)', 1, "as above"),
    ], f"{HERE}/sd4_a.py", "supp")

    # ------------------------------------------------------------------ sd4_g: second additions (keys 6, 9, 12, 15)
    RECIPES["sd4_g.py"] = (f"{V4}/sd4_g.py", G_REPS(LB1IMP), f"{HERE}/sd4_g.py", "supp")
    RECIPES["sd4_f.py"] = (f"{V4}/sd4_f.py", F_REPS(LB1IMP), f"{HERE}/sd4_f.py", "supp")
    RECIPES["sd4_c.py"] = (f"{V4}/sd4_c.py", C_REPS(LB1IMP), f"{HERE}/sd4_c.py", "supp")
    RECIPES["sd4_b.py"] = (f"{V4}/sd4_b.py", B_REPS(LB1IMP), f"{HERE}/sd4_b.py", "supp")
    RECIPES["sd4_d.py"] = (f"{V4}/sd4_d.py", D_REPS(LB1IMP), f"{HERE}/sd4_d.py", "supp")
    RECIPES["sd4_e.py"] = (f"{V4}/sd4_e.py", E_REPS(), f"{HERE}/sd4_e.py", "supp")
    RECIPES["sd4_h.py"] = (f"{V4}/sd4_h.py", [], f"{HERE}/sd4_h.py", "supp")
    RECIPES["sd4_f2.py"] = (f"{V4}/sd4_f2.py", F2_REPS(), f"{HERE}/sd4_f2.py", "supp")
    RECIPES["f2_inputs.py"] = (f"{V4}/f2_inputs.py", FI_REPS(), f"{HERE}/f2_inputs.py", "supp")


def G_REPS(LB1IMP):
    return [LB1IMP] + __import__("recipes_g").reps() + [
        ('INDEP = "The cell-wise p treats nuclei as independent."\nSVN', 'INDEP = "The cell-wise p treats nuclei as independent."\n' + NCDEF.rstrip("\n") + "\nSVN", 1, "counts and labels of the mirror"),
        # patch15 (key 15, Animal-level ranking)
        ('        ck.eq(f"R1 Dp140-loss step, {s}: q equals bh5_main strict_keepU BH_q_5classes", float(q[i]), float(b.loc[s, "BH_q_5classes"]), tol=1e-6, src="2026-09-27_r4_recompute/results/bh5_main.tsv")',
         '        _dep = s in ("GENCC", "G2P_DD")   # stage-3 B1: these q take the G2P_DD p, which comes from R2 here and from the GSEA run in bh5_main (Monte Carlo difference)\n'
         '        ck.eq(f"R1 Dp140-loss step, {s}: q equals bh5_main strict_keepU BH_q_5classes" + (" (within the Monte Carlo difference of the two G2P_DD runs)" if _dep else ""), float(q[i]), float(b.loc[s, "BH_q_5classes"]),\n'
         '              tol=(abs(float(rp.loc[(rp.run.str.startswith("R2")) & rp.contrast.str.contains("DP140 step") & (rp.set == "G2P_DD"), "matched_p"].iloc[0]) - float(b.loc["G2P_DD", "p_one_sided"])) + 1e-9) if _dep else 1e-6, src="2026-09-27_r4_recompute/results/bh5_main.tsv")',
         1, "GenCC q of the R1 rows depends on the G2P_DD p of the fifth class, which differs between R2 and the bh5_main GSEA run by Monte Carlo error in the new data"),
        ('        f"BH q over 5 classes: for the Dp140-loss step of SFARI q = {e3:.3f} (R1 p 0.0155).',
         '        f"BH q over 5 classes: for the Dp140-loss step of SFARI q = {e3:.3f} (R1 p {float(rp[r1 & rp.contrast.str.contains(\'DP140 step\') & (rp.set == \'SFARI\')].matched_p.iloc[0]):.4f}).',
         1, "R1 p of the mirror (was the literal 0.0155)"),
        ('        "The R1 rows have no G2P_DD result, so the fifth p of the R1 adjustment is the R2 G2P_DD p of the same contrast (its q does not depend on the exact value while it stays above the GenCC p)."]',
         '        "The R1 rows have no G2P_DD result, so the fifth p of the R1 adjustment is the R2 G2P_DD p of the same contrast. When the G2P_DD p is the largest of the five, the GenCC q equals it, so the GenCC q of the R1 rows depends on which run supplies that p (R2 here; the GSEA run in the class-level recomputation differs by Monte Carlo error)."]',
         1, "the earlier statement no longer holds in the new data"),
        ('POINTS15 = ["Sheet \'Animal-level ranking\': column \'BH q over 5 classes\' added (Benjamini-Hochberg over the five resource classes within each contrast; for the Dp140-loss step of SFARI q = 0.026)."]',
         'POINTS15 = ["Sheet \'Animal-level ranking\': column \'BH q over 5 classes\' added (Benjamini-Hochberg over the five resource classes within each contrast; the SFARI value of the Dp140-loss step is given in the sheet notes)."]',
         1, "the literal q of the old data removed from the description point"),
    ]


def F_REPS(LB1IMP):
    return [LB1IMP,
        ('EXTRA = {}          # key -> list of dicts describing what part F added (written to the manifest by annotate())',
         'EXTRA = {}          # key -> list of dicts describing what part F added (written to the manifest by annotate())\n' + NCDEF.rstrip("\n"), 1, "counts and labels of the mirror"),
        # gandal (key 16)
        ('    ck.eq("136 gene table rows (strict/hybrid)", len(G), 136, src="2026-09-24_mgi_strict_orthology/results/gandal_gene_table.tsv")',
         '    ck.eq("cell-wise gene table rows (strict/hybrid)", len(G), NC["cw"], src="2026-09-24_mgi_strict_orthology/results/gandal_gene_table.tsv")', 1, "signature size of the mirror"),
        ('    ck.eq("50 gene table rows", len(P), 50, src="LB1/g19_gandal_gene_table.tsv")', '    ck.eq("PB gene table rows", len(P), NC["pb"], src="LB1/g19_gandal_gene_table.tsv")', 1, "PB set size of the mirror"),
        ('    ck.eq("40 genes in both sets", len(g50 & g136), 40, src="F3_v5_DP140_effect_136.csv; 01_DESeq2_PB_mdx23_vs_mdx52.csv")',
         '    ck.eq("genes in both sets = intersection of the signature and the PB set", len(g50 & g136), len(set(cellwise136().gene) & set(pb50().gene)), src="F3_v5_DP140_effect_136.csv; 01_DESeq2_PB_mdx23_vs_mdx52.csv")', 1, "overlap recomputed from the two sets of the mirror (was 40)"),
        ('    ck.eq("gene rows 136 + 50", len(gd), 186, src="gandal_gene_table.tsv; LB1/g19_gandal_gene_table.tsv")', '    ck.eq("gene rows = signature + PB set", len(gd), NC["cw"] + NC["pb"], src="gandal_gene_table.tsv; LB1/g19_gandal_gene_table.tsv")', 1, "row count from the mirror"),
        ('    g19 = pd.read_csv(f"{LB1}/g19_gandal_tests.tsv", sep="\\t")', '    g19 = drsupp.oldkeys(pd.read_csv(f"{LB1}/g19_gandal_tests.tsv", sep="\\t"), "gene_set")', 1, "labels of the mirror (cellwise, PB) mapped back"),
        ('from _lb1_common import cellwise136, pb50, pb_direct, MGI  # noqa: E402', 'from _lb1_common import cellwise136, pb50, pb_direct  # noqa: E402\nMGI = f"{A}/2026-09-24_mgi_strict_orthology"   # stage-3 B1: the analysis folder in the mirror (MGI of the retargeted _lb1_common is the script folder)', 1, "results of the MGI analysis read from the mirror"),
        ('P.in_cellwise136.astype(bool).values', 'P[drsets_col(P, "in_cellwise136")].astype(bool).values', 1, "column renamed without the count by the retargeted LB1 script (in_cellwise)"),
        ('def _obj(df):', 'def drsets_col(df, c):\n    """Column of a mirror table: the 2026-09 name or its count-free form (drsets.label_key)."""\n    return c if c in df.columns else DS.label_key(c)\n\n\ndef _obj(df):', 1, "helper for renamed columns"),
    ] + __import__("recipes_f").reps() + [
        ('    gcols = [("Gene set", "The 136 cell-wise genes or the 50 pseudo-bulk genes; 40 genes are in both"),',
         '    gcols = [("Gene set", f"The 136 cell-wise genes or the 50 pseudo-bulk genes; {len(both)} genes are in both"),', 1,
         "stage-3 audit: the overlap of the two sets is the count of the mirror (30), not the 2026-09 count (40) typed in the definition"),
        ('"The 136 rows are those of the 2026-09-24 analysis (strict MGI one-to-one orthology, hybrid join); the recomputation for this table gives identical counts and p values."',
         '"The 136 rows are those of the strict-orthology concordance analysis rerun on the doublet-rerun data (folder 2026-09-24_mgi_strict_orthology of the mirror; strict MGI one-to-one orthology, hybrid join); the recomputation for this table gives identical counts and p values."', 1,
         "stage-3 audit: the rows come from the rerun of that analysis in the mirror; the date alone read as the 2026-09 data"),
    ]


def C_REPS(LB1IMP):
    import recipes_c
    return recipes_c.reps(LB1IMP, NCDEF)


def B_REPS(LB1IMP):
    return [LB1IMP,
        # wording pass (2026-10-22): the seven GO terms are named by how they were selected (the wording of Methods), not as "of the earlier analysis"
        ('"Seven terms of the earlier analysis"', '"Seven terms selected before doublet removal"', 1, "wording pass: no 'earlier'; Methods: seven terms selected from the results for the lower genes before doublet removal"),
        ('"Seven terms carried over from the earlier expressed-universe analysis, plus the ten terms', '"Seven terms selected from the results for the lower genes before doublet removal, plus the ten terms', 1, "wording pass: as Methods"),
        ('"Terms are the seven of the earlier analysis plus the ten smallest-p terms', '"Terms are the seven selected from the results for the lower genes before doublet removal plus the ten smallest-p terms', 1, "wording pass: as Methods"),
        ('from _lb1_common import cellwise136, pb_direct, pb50, ortho, hgnc_sets, MGI  # noqa: E402', 'from _lb1_common import cellwise136, pb_direct, pb50, ortho, hgnc_sets  # noqa: E402\nMGI = f"{A}/2026-09-24_mgi_strict_orthology"   # stage-3 B1: the analysis folder in the mirror', 1, "results of the MGI analysis read from the mirror"),
        ('CACHE = f"{V4}/cache_pb50"', 'CACHE = os.path.join(DR.MIRROR, "_run_logs", "supp_data_cache_pb50")   # stage-3 B1: cache of the ported PB computations of this mirror (v4/cache_pb50 holds the 2026-09 values)\n' + NCDEF.rstrip("\n"),
         1, "the cache of the 2026-09 data must not be reused"),
        ('SETNAME = {"all136": "136 genes (cell-wise)", "Down113": "113 lower in mdx52 (cell-wise)", "Up23": "23 higher in mdx52 (cell-wise)",\n           "PB50": "50 pseudo-bulk genes", "PB50_Down31": "31 lower in mdx52 (pseudo-bulk)", "PB50_Up19": "19 higher in mdx52 (pseudo-bulk)"}',
         'SETNAME = {"all136": f"{NC[\'cw\']} genes (cell-wise)", "Down113": f"{NC[\'cw_down\']} lower in mdx52 (cell-wise)", "Up23": f"{NC[\'cw_up\']} higher in mdx52 (cell-wise)",\n           "PB50": f"{NC[\'pb\']} pseudo-bulk genes", "PB50_Down31": f"{NC[\'pb_down\']} lower in mdx52 (pseudo-bulk)", "PB50_Up19": f"{NC[\'pb_up\']} higher in mdx52 (pseudo-bulk)"}',
         1, "gene-set labels from the counts of the mirror (internal keys unchanged)"),
        ('GMT = f"{A}/2026-09-03_full_reaudit/B_expressed_universe/m5.go.bp.v2023.2.Mm.symbols.gmt"', 'GMT = f"{ORIG}/2026-09-03_full_reaudit/B_expressed_universe/m5.go.bp.v2023.2.Mm.symbols.gmt"   # MSigDB file: not mouse-dependent',
         1, "public GO file from the original folder"),
        ('f"{A}/2026-09-03_full_reaudit/B_expressed_universe/m5.go.bp.v2023.2.Mm.symbols.gmt", f"{V4}/sd4_b.py"]', 'GMT, f"{V4}/sd4_b.py"]', 1, "source path of the GO file"),
        ('    ck.eq("PB50 in universe baseMean>=5", int(HY[(HY["query"] == "PB50")].n.iloc[0]), 50, src="enrichment_hypergeom.tsv (n = 50)")',
         '    ck.eq("PB set in universe baseMean>=5", int(HY[(HY["query"] == "PB50")].n.iloc[0]), NC["pb"], src="PB set of the mirror")', 1, "PB set size of the mirror"),
        ('    ck.eq("g13 rows", len(g13), 39051); ck.eq("g13 null rows", len(g13n), 42)',
         '    ck.eq("g13 null rows: 3 gene sets x (7 source terms + top-10 terms not among them)", len(g13n), sum(7 + len([t for t in g13[(g13["query"] == q) & (g13.universe == "expressed_baseMean>=5")].sort_values("p", kind="stable").head(10).term if t not in TERMS7]) for q in ["all136", "Down113", "Up23"]))', 1, "row count of the GO table depends on the gene sets (was 39,051); the table is compared row by row below"),
        ('    ck.eq("PB50 genes in expressed baseMean>=5 universe", int(ALL[(ALL["query"] == "PB50") & (ALL.universe == "expressed_baseMean>=5")].n_query_in_universe.iloc[0]), 50, src="pseudo-bulk table")',
         '    ck.eq("PB genes in expressed baseMean>=5 universe", int(ALL[(ALL["query"] == "PB50") & (ALL.universe == "expressed_baseMean>=5")].n_query_in_universe.iloc[0]), NC["pb"], src="pseudo-bulk table")', 1, "PB set size of the mirror"),
        ('    ck.eq("136 edges (REPORT LB2-A1)", len(ed["all136"]), 148, src="LB2/REPORT.md"); ck.eq("PB50 edges (REPORT LB2-A3)", len(ed["PB50"]), 13, src="LB2/REPORT.md")\n', '',
         1, "edge counts are asserted against null_summary.tsv of the mirror above; the REPORT.md values of the 2026-09 data are not used"),
        ('("Universe genes", "Genes with baseMean >= 1 that map to a STRING protein (11,050)")', '("Universe genes", f"Genes with baseMean >= 1 that map to a STRING protein ({int(ns.n_universe.iloc[0]):,})")', 1, "STRING universe from the mirror table"),
        ('description="STRING v12.0 edges (combined score >= 0.4) among the 136 cell-wise genes (148 edges) and among the 50 pseudo-bulk genes (13 edges).",',
         'description=f"STRING v12.0 edges (combined score >= 0.4) among the {NC[\'cw\']} cell-wise genes ({len(ed[\'all136\'])} edges) and among the {NC[\'pb\']} pseudo-bulk genes ({len(ed[\'PB50\'])} edges).",',
         1, "edge counts from the mirror"),
        ('"Cross-disorder concordance (added): sign concordance of the 136 and the 50 genes with the ASD, schizophrenia and bipolar disorder cortical estimates (24 rows), and the gene-level rows behind it (186 rows)."]',
         'f"Cross-disorder concordance (added): sign concordance of the {NC[\'cw\']} and the {NC[\'pb\']} genes with the ASD, schizophrenia and bipolar disorder cortical estimates (24 rows), and the gene-level rows behind it ({NC[\'cw\'] + NC[\'pb\']} rows)."]',
         1, "row count from the mirror"),
        ('g9h = pd.read_csv(f"{LB1}/g9_hypergeom.tsv", sep="\\t"); g9n = pd.read_csv(f"{LB1}/g9_matched_null.tsv", sep="\\t")',
         'g9h = drsupp.oldkeys(pd.read_csv(f"{LB1}/g9_hypergeom.tsv", sep="\\t"), "query"); g9n = drsupp.oldkeys(pd.read_csv(f"{LB1}/g9_matched_null.tsv", sep="\\t"), "query")',
         1, "the LB1 tables of the mirror carry count-free labels (all, Down, Up); mapped back to the internal keys"),
        ('E = pd.read_csv(f"{MGI}/results/enrichment_hypergeom.tsv", sep="\\t"); E = E[E["mode"] == "strict_keepU"]',
         'E = drsupp.oldkeys(pd.read_csv(f"{MGI}/results/enrichment_hypergeom.tsv", sep="\\t"), "query"); E = E[E["mode"] == "strict_keepU"]', 1, "labels of the mirror mapped back"),
        ('g9c = pd.read_csv(f"{LB1}/g9_counts.tsv", sep="\\t").set_index("subset")', 'g9c = drsupp.oldkeys(pd.read_csv(f"{LB1}/g9_counts.tsv", sep="\\t"), "subset").set_index("subset")', 1, "labels of the mirror mapped back"),
        ('g13 = pd.read_csv(f"{LB1}/g13_GO_BP_by_universe.tsv", sep="\\t", keep_default_na=False, na_values=[""])', 'g13 = drsupp.oldkeys(pd.read_csv(f"{LB1}/g13_GO_BP_by_universe.tsv", sep="\\t", keep_default_na=False, na_values=[""]), "query")', 1, "labels of the mirror mapped back"),
        ('g13n = pd.read_csv(f"{LB1}/g13_GO_BP_matched_null.tsv", sep="\\t")', 'g13n = drsupp.oldkeys(pd.read_csv(f"{LB1}/g13_GO_BP_matched_null.tsv", sep="\\t"), "query")', 1, "labels of the mirror mapped back"),
        ('ns = pd.read_csv(f"{LB2}/null_summary.tsv", sep="\\t")\n    ck.eq("null_summary rows", len(ns), 24, src="LB2/REPORT.md")', 'ns = drsupp.oldkeys(pd.read_csv(f"{LB2}/null_summary.tsv", sep="\\t"), "set")\n    ck.eq("null_summary rows", len(ns), 24, src="LB2/null_summary.tsv")', 1, "labels of the mirror mapped back"),
        ('    ck.eq("reproduced GO null rows", len(gm), 42)', '    ck.eq("reproduced GO null rows", len(gm), len(g13n))', 1, "row count of the mirror table (was 42)"),
        ('"The overlap and GO computations for the 136, 113 and 23 gene sets reproduce the written tables of the earlier cell-wise analysis exactly; the 50 pseudo-bulk gene sets use the same code."',
         '"The overlap and GO computations for the 136, 113 and 23 gene sets reproduce the written tables of the cell-wise analysis exactly; the 50 pseudo-bulk gene sets use the same code."', 1,
         "stage-3 audit: the tables reproduced are those of the mirror; 'earlier' read as the 2026-09 analysis"),
        ('    ck.eq("GO null rows", len(gnu2), 42 + int((GN["query"] == "PB50").sum()))', '    ck.eq("GO null rows", len(gnu2), len(g13n) + int((GN["query"] == "PB50").sum()))', 1, "row count of the mirror table"),
        ('    # Down113 vs the earlier expressed-universe analysis\n    BEU = f"{A}/2026-09-03_full_reaudit/B_expressed_universe"\n    old = pd.read_csv(f"{BEU}/GO_BP_by_universe.csv")\n    for lab in ["all_GO_annotated", "expressed_baseMean>=1", "expressed_baseMean>=5"]:\n        o = old[old.universe == lab].set_index("term"); m = b[(b["query"] == "Down113") & (b.universe == lab)].set_index("term").loc[o.index]\n        ck.series(f"Down113 GO hits vs B_expressed_universe {lab}", m.hits.values, o.hits.values, src="Analysis/2026-09-03_full_reaudit/B_expressed_universe/GO_BP_by_universe.csv")\n        ck.series(f"Down113 GO p vs B_expressed_universe {lab}", m.p.values, o.p.values, tol=1e-9, src="Analysis/2026-09-03_full_reaudit/B_expressed_universe/GO_BP_by_universe.csv")\n    oldn = pd.read_csv(f"{BEU}/GO_BP_expression_matched_null.csv").set_index("term")\n    mn = GN[(GN["query"] == "Down113") & GN.term.isin(oldn.index)].set_index("term").loc[oldn.index]\n    ck.series("Down113 GO null observed vs B_expressed_universe", mn.observed.values, oldn.observed.values, src="B_expressed_universe/GO_BP_expression_matched_null.csv")\n    ck.series("Down113 GO null p vs B_expressed_universe", mn.empirical_p.values, oldn.empirical_p.values, tol=1e-12, src="B_expressed_universe/GO_BP_expression_matched_null.csv")\n',
         '    # stage-3 B1: the cross-check with the 2026-09-03 expressed-universe GO tables is not run (the mirror has no rerun of those tables; the LB1 tables of the mirror are reproduced above)\n', 1, "cross-check against tables the mirror does not have"),
    ]


def D_REPS(LB1IMP):
    return [(LB1IMP[0], LB1IMP[1], 1, LB1IMP[3])]


def E_REPS():
    return __import__("recipes_e").reps()


def F2_REPS():
    return []


def FI_REPS():
    return []
