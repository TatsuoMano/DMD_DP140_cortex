"""Replacements of sd4_f.py (key 5 sheet 'Contrasts against wild type'; key 6 power column, 'Modules per animal', 'Covariate models';
key 16 cross-disorder sheets) for the stage-3 B1 copy. Imported by supp_recipes.F_REPS."""


def reps():
    return [
        # ---- contrasts against wild type (key 5)
        ('    ck.eq("136 and 50 gene sets", (len(g136), len(g50)), (136, 50), src="F3_v5_DP140_effect_136.csv; 01_DESeq2_PB_mdx23_vs_mdx52.csv")',
         '    ck.eq("signature and PB set sizes of the mirror", (len(g136), len(g50)), (NC["cw"], NC["pb"]), src="F3_v5_DP140_effect_136.csv; 01_DESeq2_PB_mdx23_vs_mdx52.csv")', 1, "counts of the mirror"),
        ('    for k, lab, n_exp, mut in [("mdx23_vs_WT", "mdx23 vs wild type", 7, "mdx23"), ("mdx52_vs_WT", "mdx52 vs wild type", 70, "mdx52")]:',
         '    NWT = {k: int((pd.to_numeric(pd.read_csv(f"{PBD}/01_DESeq2_PB_{k}.csv").padj, errors="coerce") < 0.05).sum()) for k in ("mdx23_vs_WT", "mdx52_vs_WT")}   # stage-3 B1: counts of the mirror (were 7 and 70)\n'
         '    for k, lab, n_exp, mut in [("mdx23_vs_WT", "mdx23 vs wild type", NWT["mdx23_vs_WT"], "mdx23"), ("mdx52_vs_WT", "mdx52 vs wild type", NWT["mdx52_vs_WT"], "mdx52")]:',
         1, "number of genes at padj < 0.05 from the DESeq2 tables of the mirror"),
        ('    ck.eq("rows 7 + 70", len(df), 77, src="01_DESeq2_PB_*_vs_WT.csv")', '    ck.eq("rows = sum of the two contrasts", len(df), sum(NWT.values()), src="01_DESeq2_PB_*_vs_WT.csv")', 1, "count of the mirror"),
        ('    ck.series("50 membership = padj < 0.05 in mdx23 vs mdx52", [yn(bool(dpa.get(g, np.nan) < 0.05)) for g in df.Gene], df["Among the 50 pseudo-bulk genes"].values, src="01_DESeq2_PB_mdx23_vs_mdx52.csv")',
         '    ck.series("PB membership = the PB rule of the mirror", [yn(g in g50) for g in df.Gene], df["Among the 50 pseudo-bulk genes"].values, src="01_DESeq2_PB_mdx23_vs_mdx52.csv")', 1, "PB rule of the mirror"),
        ('    note(5, sheet="Contrasts against wild type", rows=77, counts={"mdx23 vs wild type": 7, "mdx52 vs wild type": 70}, higher_lower=n, in_136=n136, in_50=n50)',
         '    note(5, sheet="Contrasts against wild type", rows=len(df), counts={"mdx23 vs wild type": NWT["mdx23_vs_WT"], "mdx52 vs wild type": NWT["mdx52_vs_WT"]}, higher_lower=n, in_136=n136, in_50=n50)', 1, "counts of the mirror"),
        ('in PN_L6_Htr2c (mdx23 vs wild type, 7 genes; mdx52 vs wild type, 70 genes), with the DESeq2 statistics,',
         'in PN_L6_Htr2c (mdx23 vs wild type, " + f"{NWT[\'mdx23_vs_WT\']} genes; mdx52 vs wild type, {NWT[\'mdx52_vs_WT\']} genes), with the DESeq2 statistics,', 1, "counts of the mirror"),
        ('              notes=["The list is the set at padj < 0.05 without a fold-change threshold; 7 genes in mdx23 vs wild type and 70 in mdx52 vs wild type.",',
         '              notes=[f"The list is the set at padj < 0.05 without a fold-change threshold; {NWT[\'mdx23_vs_WT\']} genes in mdx23 vs wild type and {NWT[\'mdx52_vs_WT\']} in mdx52 vs wild type.",', 1, "counts of the mirror"),
        # ---- power column (key 6)
        ('POWER_DEF = ("Animals per genotype group needed for 80% power to reach the current pseudo-bulk false-discovery boundary in the mdx23 vs mdx52 contrast: "\n'
         '             "n = ceil(4 x ((z_boundary + z_0.80) / |Wald statistic|)^2), where 4 is the present number of animals per group, |Wald statistic| is the gene\'s present DESeq2 statistic taken as the true effect with its standard error shrinking as sqrt(4/n), "\n'
         '             "z_boundary = 3.264 is the two-sided normal quantile of the fixed Benjamini-Hochberg raw-p boundary (0.05 x 50 discoveries / 2,276 tested genes = 0.0011), and z_0.80 = 0.842. "\n'
         '             "An optimistic projection that ignores estimation error of the effect size")',
         '_d0 = pd.read_csv(f"{PBD}/01_DESeq2_PB_mdx23_vs_mdx52.csv").drop_duplicates("gene"); _m0, _k0 = int(_d0.padj.notna().sum()), int((_d0.padj < 0.05).sum())\n'
         '_pb0 = 0.05 * _k0 / _m0; _zf0 = float(stats.norm.isf(_pb0 / 2))   # stage-3 B1: boundary of the mirror\'s DESeq2 table\n'
         'POWER_DEF = ("Animals per genotype group needed for 80% power to reach the current pseudo-bulk false-discovery boundary in the mdx23 vs mdx52 contrast: "\n'
         '             "n = ceil(4 x ((z_boundary + z_0.80) / |Wald statistic|)^2), where 4 is the present number of animals per group, |Wald statistic| is the gene\'s present DESeq2 statistic taken as the true effect with its standard error shrinking as sqrt(4/n), "\n'
         '             f"z_boundary = {_zf0:.3f} is the two-sided normal quantile of the fixed Benjamini-Hochberg raw-p boundary (0.05 x {_k0} discoveries / {_m0:,} tested genes = {_pb0:.2g}), and z_0.80 = 0.842. "\n'
         '             "An optimistic projection that ignores estimation error of the effect size")',
         1, "boundary computed from the DESeq2 table of the mirror (was 3.264, 50 and 2,276)"),
        ('    ck.eq("06_required_n_by_gene rows and gene uniqueness", (len(f), bool(f.gene.is_unique)), (146, True), src="audit_pb/data/06_required_n_by_gene.csv")',
         '    IC = "in_cellwise136" if "in_cellwise136" in f.columns else "in_cellwise"   # count-free name in the mirror\n'
         '    ck.eq("06_required_n_by_gene rows = signature plus the PB genes outside it, unique genes", (len(f), bool(f.gene.is_unique)), (len(set(cellwise136().gene) | set(pb50().gene)), True), src="audit_pb/data/06_required_n_by_gene.csv")',
         1, "row count of the mirror (was 146)"),
        ('    flag = s.loc[genes, "in_cellwise136"]', '    flag = s.loc[genes, IC]', 1, "renamed column"),
        ('    ck.eq("in_cellwise136 marks exactly 136 rows", int(f.in_cellwise136.sum()), 136, src="audit_pb/data/06_required_n_by_gene.csv")',
         '    ck.eq("in_cellwise marks exactly the signature", int(f[IC].sum()), NC["cw"], src="audit_pb/data/06_required_n_by_gene.csv")', 1, "signature size"),
        ('    ck.eq("boundary inputs: 2,276 tested, 50 discoveries", (m, k), (2276, 50), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")',
         '    ck.eq("boundary inputs: discoveries = PB set of the mirror", k, NC["pb"], src="01_DESeq2_PB_mdx23_vs_mdx52.csv")', 1, "counts of the mirror"),
        ('    ck.eq("z boundary 3.264", round(float(zf), 3), 3.264, src="recomputed from 01_DESeq2_PB_mdx23_vs_mdx52.csv")', '    ck.eq("z boundary = the value in the column definition", round(float(zf), 3), round(_zf0, 3), src="recomputed from 01_DESeq2_PB_mdx23_vs_mdx52.csv")', 1, "boundary of the mirror"),
        ('.loc[("cellwise136_all", "required_n_per_group_80pct_fixed_current_FDR_boundary")]', '.loc[(DS.label("cellwise136_all") if not DS.replay() else "cellwise136_all", "required_n_per_group_80pct_fixed_current_FDR_boundary")]', 1, "count-free group label of the mirror"),
        ('    ck.eq("summary: n genes", int(S.n_genes), 136, src="audit_pb/data/06_required_n_summary.csv")', '    ck.eq("summary: n genes", int(S.n_genes), NC["cw"], src="audit_pb/data/06_required_n_summary.csv")', 1, "signature size"),
        ('    ck.eq("median 9, quartiles 6 and 13", (float(v.median()), float(v.quantile(0.25)), float(v.quantile(0.75))), (9.0, 6.0, 13.0), src="audit_pb/data/06_required_n_summary.csv")\n', '',
         1, "literal of the 2026-09 data dropped (the column is checked against the summary table above)"),
        # ---- modules per animal and covariates (key 6)
        ('MODS = ["CW_Down113", "CW_Up23", "PB_Down31"]\nMODLAB = {"CW_Down113": "Down-113", "CW_Up23": "Up-23", "PB_Down31": "Down-31 (animal-level)"}',
         'MODS = [DS.mod(m) for m in ["CW_Down113", "CW_Up23", "PB_Down31"]]   # stage-3 B1: module columns of the mirror (new sets; the frozen _old sets are not reported)\n'
         'MODLAB = dict(zip(MODS, ["Down-113", "Up-23", "Down-31 (animal-level)"]))', 1, "module names of the mirror; labels rewritten to the counts at write time"),
        ('    for f, exp in [("CW_Down113", set(cw.gene[cw.direction == "Down"])), ("CW_Up23", set(cw.gene[cw.direction == "Up"])), ("PB_Down31", set(p.gene[p.direction == "Down"]))]:',
         '    for f, exp in [(MODS[0], set(cw.gene[cw.direction == "Down"])), (MODS[1], set(cw.gene[cw.direction == "Up"])), (MODS[2], set(p.gene[p.direction == "Down"]))]:', 1, "gene-set files of the mirror"),
        ('    vals = pd.read_csv(f"{LA}/G3a_pn_per_animal_values.tsv", sep="\\t"); summ = pd.read_csv(f"{LA}/G3a_pn_per_animal_summary.tsv", sep="\\t").set_index("set")\n'
         '    ck.eq("values rows 36", len(vals), 36, src="LA/G3a_pn_per_animal_values.tsv")\n'
         '    ck.eq("summary rows 3", len(summ), 3, src="LA/G3a_pn_per_animal_summary.tsv")',
         '    vals = pd.read_csv(f"{LA}/G3a_pn_per_animal_values.tsv", sep="\\t"); summ = pd.read_csv(f"{LA}/G3a_pn_per_animal_summary.tsv", sep="\\t").set_index("set")\n'
         '    vals = vals[vals.set.isin(MODS)]; summ = summ.loc[MODS]   # stage-3 B1: the new sets only (the mirror tables also carry the frozen _old sets)\n'
         '    ck.eq("values rows 36", len(vals), 36, src="LA/G3a_pn_per_animal_values.tsv")\n'
         '    ck.eq("summary rows 3", len(summ), 3, src="LA/G3a_pn_per_animal_summary.tsv")', 1, "new sets of the mirror"),
        ('        ck.eq(f"{s}: 3,482 nuclei", int(v.n_nuclei.sum()), 3482, src="LA/G3a_pn_per_animal_values.tsv")', '        ck.eq(f"{s}: PN_L6_Htr2c nuclei of the mirror", int(v.n_nuclei.sum()), NC["pn"], src="dr_manifest.json")', 1, "nuclei of the mirror"),
        ('    mod = pd.read_csv(f"{LA}/G3b_covariate_models.tsv", sep="\\t"); cor = pd.read_csv(f"{LA}/G3b_cell_correlations.tsv", sep="\\t")',
         '    mod = pd.read_csv(f"{LA}/G3b_covariate_models.tsv", sep="\\t"); cor = pd.read_csv(f"{LA}/G3b_cell_correlations.tsv", sep="\\t")\n'
         '    mod = mod[mod.set.isin(MODS)]; cor = cor[cor.set.isin(MODS)]   # stage-3 B1: new sets only', 1, "new sets of the mirror"),
        ('    ck.eq("3,482 nuclei", len(d), 3482, src="K_pb_modules/data/per_cell_modules_all_celltypes.csv")', '    ck.eq("PN_L6_Htr2c nuclei", len(d), NC["pn"], src="K_pb_modules/data/per_cell_modules_all_celltypes.csv")', 1, "nuclei of the mirror"),
        ('    ck.eq("nuclei per genotype WT / mdx23 / mdx52", (int(pn_n["WT"]), int(pn_n["mdx23"]), int(pn_n["mdx52"])), (1481, 1095, 906), src="K_pb_modules/data/per_cell_modules_all_celltypes.csv")',
         '    ck.eq("nuclei per genotype WT / mdx23 / mdx52", (int(pn_n["WT"]), int(pn_n["mdx23"]), int(pn_n["mdx52"])), (NC["pn_WT"], NC["pn_mdx23"], NC["pn_mdx52"]), src="dr_manifest.json")', 1, "nuclei of the mirror"),
        ('            ck.eq(f"{s} {x.level} {x.model}: n", int(x.n), 3482 if x.level == "cell" else 8, src="LA/G3b_covariate_models.tsv")', '            ck.eq(f"{s} {x.level} {x.model}: n", int(x.n), NC["pn"] if x.level == "cell" else 8, src="LA/G3b_covariate_models.tsv")', 1, "nuclei of the mirror"),
        ('                         "Nuclei (n)": 3482 if x.level == "cell" else int(pn_n["mdx23"] + pn_n["mdx52"]), "Animals (n)": 12 if x.level == "cell" else 8,',
         '                         "Nuclei (n)": NC["pn"] if x.level == "cell" else int(pn_n["mdx23"] + pn_n["mdx52"]), "Animals (n)": 12 if x.level == "cell" else 8,', 1, "nuclei of the mirror"),
        ('                ck.eq(f"{s} {x.covariate}: n", int(x.n_cells), 3482, src="LA/G3b_cell_correlations.tsv")', '                ck.eq(f"{s} {x.covariate}: n", int(x.n_cells), NC["pn"], src="LA/G3b_cell_correlations.tsv")', 1, "nuclei of the mirror"),
        ('"Model or covariate": CN, "Nuclei (n)": 3482, "Animals (n)": 12,', '"Model or covariate": CN, "Nuclei (n)": NC["pn"], "Animals (n)": 12,', 1, "nuclei of the mirror"),
        ('            ("Residual df", "Residual degrees of freedom of the model (3,479 or 3,476 at the nucleus level; 6, 5 or 3 at the animal level)"),',
         '            ("Residual df", f"Residual degrees of freedom of the model ({NC[\'pn\'] - 3:,} or {NC[\'pn\'] - 6:,} at the nucleus level; 6, 5 or 3 at the animal level)"),', 1, "nuclei of the mirror"),
        ('("Record type", "Model coefficient (genotype coefficient of a linear model of the module score), Correlation with nucleus module score (across the 3,482 nuclei of the three genotypes), or Genotype mean of a covariate"),',
         '("Record type", f"Model coefficient (genotype coefficient of a linear model of the module score), Correlation with nucleus module score (across the {NC[\'pn\']:,} nuclei of the three genotypes), or Genotype mean of a covariate"),', 1, "nuclei of the mirror"),
        ('("Nuclei (n)", "Nuclei in the model or correlation (3,482 for the nucleus-level models; 2,001 mdx23 and mdx52 nuclei for the animal-level models)"),',
         '("Nuclei (n)", f"Nuclei in the model or correlation ({NC[\'pn\']:,} for the nucleus-level models; {NC[\'pn_23_52\']:,} mdx23 and mdx52 nuclei for the animal-level models)"),', 1, "nuclei of the mirror"),
        ('("Pearson r", "Pearson correlation of the nucleus module score with the covariate (3,482 nuclei)"),', '("Pearson r", f"Pearson correlation of the nucleus module score with the covariate ({NC[\'pn\']:,} nuclei)"),', 1, "nuclei of the mirror"),
        ('("Nuclei (n)", "PN_L6_Htr2c nuclei of the animal (Animal rows) or of the four animals of the genotype (Group rows); 3,482 nuclei in total"),',
         '("Nuclei (n)", f"PN_L6_Htr2c nuclei of the animal (Animal rows) or of the four animals of the genotype (Group rows); {NC[\'pn\']:,} nuclei in total"),', 1, "nuclei of the mirror"),
        ('f"{KPB}/genesets/CW_Down113.txt", f"{KPB}/genesets/CW_Up23.txt", f"{KPB}/genesets/PB_Down31.txt", f"{V4}/sd4_f.py"]', '*[f"{KPB}/genesets/{m}.txt" for m in MODS], f"{V4}/sd4_f.py"]', 1, "gene-set files of the mirror"),
    ]
