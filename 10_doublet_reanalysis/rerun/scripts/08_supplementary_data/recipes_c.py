"""Replacements of sd4_c.py (keys 5 and 6) for the stage-3 B1 copy. Imported by supp_recipes.C_REPS."""
SVN = 'json.load(open(f"{SV}/sv_report_numbers.json"))'


def reps(LB1IMP, NCDEF):
    return [LB1IMP,
        ('PBD = f"{A}/2026-06-12_server_analysis/results"', 'PBD = f"{A}/2026-06-12_server_analysis/results"\n' + NCDEF.rstrip("\n") + '\nimport sd4_dr_56   # base sheets of keys 5 and 6 computed from the mirror\nSVN = ' + SVN,
         1, "counts, labels and the per-contrast numbers of the mirror"),
        # ---------------- build6
        ('    v3 = read_v3(6); base = v3["sheets"]["136 genes"]["df"].copy(); nf3 = v3["sheets"]["136 genes"]["numfmt"]; wd3 = v3["sheets"]["136 genes"]["widths"]',
         '    v3 = read_v3(6); base = sd4_dr_56.base6(); nf3 = v3["sheets"]["136 genes"]["numfmt"]; wd3 = v3["sheets"]["136 genes"]["widths"]   # stage-3 B1: values from the mirror; v3 only for formats and definitions',
         1, "base sheet computed from the mirror (the v3 sheet holds the 2026-09 genes)"),
        ('    genes = list(base.Gene); ck.eq("v3 rows", len(base), 136)', '    genes = list(base.Gene); ck.eq("base rows = signature of the mirror", len(base), NC["cw"])', 1, "signature size of the mirror"),
        ('    ck.eq("113 lower and 23 higher", (int((d.loc[genes, "avg_log2FC"] > 0).sum()), int((d.loc[genes, "avg_log2FC"] < 0).sum())), (113, 23), src="server/cw_full_mdx23_vs_mdx52.csv")',
         '    ck.eq("lower and higher = signature_summary.json", (int((d.loc[genes, "avg_log2FC"] > 0).sum()), int((d.loc[genes, "avg_log2FC"] < 0).sum())), (NC["cw_down"], NC["cw_up"]), src="server/cw_full_mdx23_vs_mdx52.csv")',
         1, "counts of the mirror"),
        ('np.full(136, 21823.0)', 'np.full(len(genes), 21823.0)', 1, "length of the signature"),
        ('    ck.eq("sign agreement with pseudo-bulk (136)", int((np.sign(base["avg log2FC mdx23 vs mdx52 (cell-wise)"].astype(float).values) == np.sign(pbl)).sum()), 136, src="server/cw_full + DESeq2 table")',
         '    n_same = int((np.sign(base["avg log2FC mdx23 vs mdx52 (cell-wise)"].astype(float).values) == np.sign(pbl)).sum())\n'
         '    cc_ = pd.read_csv(f"{A}/2026-09-03_full_reaudit/audit_pb/data/03_cellwise_direction_concordance.csv").iloc[0]\n'
         '    ck.eq("sign agreement with pseudo-bulk = concordance file of the mirror", n_same, int(cc_.agree_n), src="audit_pb/data/03_cellwise_direction_concordance.csv")',
         1, "sign agreement checked against the concordance table of the mirror (was the literal 136)"),
        ('    top5 = int(sum(_r[g] <= 0.05 * len(_u) for g in _low)); ck.eq("113 lower genes in the top 5% of the Wald ranking (96%)", (top5, round(100 * top5 / 113)), (109, 96), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")',
         '    top5 = int(sum(_r[g] <= 0.05 * len(_u) for g in _low)); ck.eq("lower genes counted for the top-5% statement", len(_low), NC["cw_down"], src="01_DESeq2_PB_mdx23_vs_mdx52.csv")',
         1, "the top-5% count is computed and written (the 2026-09 literal 109 of 113 dropped)"),
        ('    ck.eq("Spearman rho cell-wise vs pseudo-bulk (0.76)", round(rho, 2), 0.76, src="server/cw_full + DESeq2 table")\n', '', 1, "literal of the 2026-09 data dropped; rho is computed and written"),
        ('    ck.eq("40 of the 50 pseudo-bulk genes among the 136", n50, 40, src="DESeq2 table")',
         '    ck.eq("PB genes among the signature = intersection of the two sets", n50, len(set(genes) & set(DS.pb_sets()[0])), src="DESeq2 table")', 1, "overlap of the two sets of the mirror (was 40)"),
        ('    pb50set = set(pbt.index[pd.to_numeric(pbt.padj, errors="coerce") < 0.05])', '    pb50set = set(DS.pb_sets()[0])   # stage-3 B1: the PB rule of the mirror (padj < 0.05 and |log2FC| > 0.25)', 1, "PB rule of the mirror"),
        ('    v5 = read_v3(5)["sheets"]["50 genes"]["df"].set_index("Gene")\n    shared = [g for g in genes if g in v5.index]\n    ck.eq("genes shared with the 50-gene table", len(shared), 40)',
         '    v5 = sd4_dr_56.base5()[0].set_index("Gene")   # stage-3 B1: the PB table of the mirror\n    shared = [g for g in genes if g in v5.index]\n    ck.eq("genes shared with the PB table", len(shared), n50)',
         1, "membership columns compared with the PB table of the mirror"),
        ('    ck.eq("mixed model rows", len(mmod), 136, src="server/cw136_mixed_model.csv")', '    ck.eq("mixed model rows", len(mmod), NC["cw"], src="server/cw136_mixed_model.csv")', 1, "signature size"),
        ('(int(mmod.n_ident_1.iloc[0]) if "n_ident_1" in mmod else int(mmod["n_ident.1"].iloc[0]), int(mmod.n_reference.iloc[0])), (1095, 906), src="server/cw136_mixed_model.csv")',
         '(int(mmod.n_ident_1.iloc[0]) if "n_ident_1" in mmod else int(mmod["n_ident.1"].iloc[0]), int(mmod.n_reference.iloc[0])), (NC["pn_mdx23"], NC["pn_mdx52"]), src="dr_manifest.json")', 1, "nuclei of the mirror"),
        ('    ck.eq("glmer.nb non-converged genes", sorted(mmod.index[~mmod.glmm_converged.astype(bool)]), sorted(["Baiap2", "Hivep1", "Hunk", "Pid1", "Stxbp5l", "Tmem63c"]), src="server/REPORT.md SV3-a")\n'
         '    ck.eq("NEBULA q<0.05 Down", int(((mmod.nebula_q_BH136 < 0.05) & (mmod.canon_dir == "DP140_loss_Down")).sum()), 95, src="server/REPORT.md SV3-b")\n'
         '    ck.eq("NEBULA q<0.05 Up", int(((mmod.nebula_q_BH136 < 0.05) & (mmod.canon_dir == "DP140_loss_Up")).sum()), 22, src="server/REPORT.md SV3-b")\n'
         '    ck.eq("NEBULA non-converged", sorted(mmod.index[mmod.nebula_convergence != 1]), ["Herc1"], src="server/REPORT.md SV3-b")',
         '    MX = SVN["mixed"]["mdx23_vs_mdx52"]   # stage-3 B1: numbers of the mirror (analysis_sv_report_numbers.py)\n'
         '    NONC_G = sorted(x for x in MX["glmm_nonconv_genes"].split(";") if x); NONC_N = sorted(x for x in MX["nebula_nonconv_genes"].split(";") if x)\n'
         '    ck.eq("glmer.nb non-converged genes", sorted(mmod.index[~mmod.glmm_converged.astype(bool)]), NONC_G, src="server/sv_report_numbers.json")\n'
         '    ck.eq("NEBULA q<0.05 Down", int(((mmod.nebula_q_BH136 < 0.05) & (mmod.canon_dir == "DP140_loss_Down")).sum()), int(MX["nebula_q05_down"]), src="server/sv_report_numbers.json")\n'
         '    ck.eq("NEBULA q<0.05 Up", int(((mmod.nebula_q_BH136 < 0.05) & (mmod.canon_dir == "DP140_loss_Up")).sum()), int(MX["nebula_q05_up"]), src="server/sv_report_numbers.json")\n'
         '    ck.eq("NEBULA non-converged", sorted(mmod.index[mmod.nebula_convergence != 1]), NONC_N, src="server/sv_report_numbers.json")',
         1, "mixed-model counts and non-converged genes of the mirror (were the 2026-09 REPORT values)"),
        ('    ck.eq("leave-one-mouse-out rows", len(lo), 1088, src="server/cw_loo_by_mouse_long.csv")', '    ck.eq("leave-one-mouse-out rows", len(lo), 8 * NC["cw"], src="server/cw_loo_by_mouse_long.csv")', 1, "8 runs x signature"),
        ('    ck.eq("genes kept per run", sorted(kept_run.tolist()), sorted([66, 110, 107, 105, 81, 112, 89, 101]), src="server/REPORT.md SV2")',
         '    ck.eq("genes kept per run = run table of the mirror", sorted(kept_run.tolist()), sorted(pd.read_csv(f"{SV}/cw_loo_by_mouse.csv").kept_136_same_def.tolist()), src="server/cw_loo_by_mouse.csv")', 1, "run table of the mirror"),
        ('    ck.eq("genes kept in all 8 runs", int((cnt == 8).sum()), 33, src="server/cw_loo_by_mouse_long.csv"); ck.eq("Ap2b1 kept in 0 runs", int(cnt["Ap2b1"]), 0, src="server/cw_loo_by_mouse_long.csv")',
         '    ck.eq("genes kept in all 8 runs and in none = sv_report_numbers", (int((cnt == 8).sum()), int((cnt == 0).sum())), (int(SVN["loo"]["genes_kept_all8"]), int(SVN["loo"]["genes_kept_0of8"])), src="server/sv_report_numbers.json")',
         1, "counts of the mirror (were 33 and Ap2b1)"),
        ('    ck.eq("mdx23 vs WT meets definition (24 of 136)", int(e23.loc[genes].sum()), 24, src="LD/REPORT.md")\n    ck.eq("mdx52 vs WT meets definition (76 of 136)", int(e52.loc[genes].sum()), 76, src="LD/REPORT.md")\n',
         '', 1, "literal counts of the 2026-09 REPORT dropped (the per-gene flags are checked against G16 above)"),
        ('    pbfull = pb_direct(); univ = set(pbfull.gene[pbfull.baseMean >= 5]); ck.eq("pattern universe (7,687)", len(univ), 7687, src="01_DESeq2_PB_mdx23_vs_mdx52.csv")',
         '    pbfull = pb_direct(); univ = set(pbfull.gene[pbfull.baseMean >= 5]); ck.eq("pattern universe = expressed universe of the mirror", len(univ), NC["univ"], src="01_DESeq2_PB_mdx23_vs_mdx52.csv")', 1, "universe of the mirror"),
        ('    ck.eq("pattern genes (67) vs G16_pattern_genes.tsv", ";".join(patg), ref.genes, src="LD/G16_pattern_genes.tsv"); ck.eq("pattern count", len(patg), 67, src="LD/G16_pattern_genes.tsv")',
         '    ck.eq("pattern genes vs G16_pattern_genes.tsv", ";".join(patg), ref.genes, src="LD/G16_pattern_genes.tsv"); ck.eq("pattern count", len(patg), len(ref.genes.split(";")), src="LD/G16_pattern_genes.tsv")', 1, "pattern genes of the mirror"),
        ('    ck.eq("pattern genes: 60 lower and 7 higher", (sum(canon.at[g, "dp140_effect"] == "DP140_loss_Down" for g in patg), sum(canon.at[g, "dp140_effect"] == "DP140_loss_Up" for g in patg)), (60, 7), src="LD/REPORT.md")\n', '',
         1, "literal of the 2026-09 REPORT dropped"),
        ('    pb17 = {"Adam23", "Cdyl2", "Cntnap5b", "Galnt9", "Hivep1", "Lrrk2", "Maml3", "Pamr1", "Pde10a", "Pdzd2", "Pitpnm2", "Ppm1e", "Ptk2", "Rock2", "Sgsm1", "Sipa1l1", "Spred2"}\n'
         '    ck.eq("overlap with the animal-level 17 (14)", len(set(patg) & pb17), 14, src="LD/G16_pattern_genes.tsv")',
         '    _pat04 = pd.read_csv(f"{A}/2026-09-03_full_reaudit/audit_pb/data/04_three_contrast_gene_patterns.csv")\n'
         '    pb17 = set(_pat04.direct_gene[_pat04.three_contrast_FDR_supported_candidate.astype(bool)])   # stage-3 B1: animal-level step genes of the mirror (was a literal list of 17)\n'
         '    ck.eq("overlap with the animal-level step genes", len(set(patg) & pb17), int(ref[DS.label_key("overlap_with_PB17")]), src="LD/G16_pattern_genes.tsv")',
         1, "animal-level step genes from the mirror"),
        ('    ck.eq("overlap column of G16 file", int(ref.overlap_with_PB17), 14, src="LD/G16_pattern_genes.tsv")\n', '', 1, "literal dropped (checked in the line above)"),
        ('    ck.eq("rows", len(out), 136)', '    ck.eq("rows", len(out), NC["cw"])', 1, "signature size"),
        ('        "glmer.nb converged": "Yes if the glmer.nb fit converged (6 of 136 did not: Baiap2, Hivep1, Hunk, Pid1, Stxbp5l, Tmem63c)",',
         '        "glmer.nb converged": f"Yes if the glmer.nb fit converged ({len(NONC_G)} of {NC[\'cw\']} did not: {\', \'.join(NONC_G) or \'none\'})",', 1, "non-converged fits of the mirror"),
        ('"glmer.nb q within the 136": "Benjamini-Hochberg q over the converged fits among these 136 genes; empty for the 6 non-converged fits.',
         '"glmer.nb q within the 136": f"Benjamini-Hochberg q over the converged fits among these 136 genes; empty for the {len(NONC_G)} non-converged fits.', 1, "count of the mirror"),
        ('        "NEBULA convergence code": "NEBULA convergence code (1 = converged; -10 = not converged, Herc1)",',
         '        "NEBULA convergence code": "NEBULA convergence code (1 = converged; other codes are fits that did not converge" + (f": {\', \'.join(NONC_N)})" if NONC_N else "; none in this table)"),', 1, "non-converged fits of the mirror"),
        ('"Yes if Bonferroni-adjusted p < 0.05, |avg log2FC| > 0.25 and the larger fraction of expressing nuclei >= 0.1 (24 of 136)"',
         'f"Yes if Bonferroni-adjusted p < 0.05, |avg log2FC| > 0.25 and the larger fraction of expressing nuclei >= 0.1 ({int(e23.loc[genes].sum())} of {NC[\'cw\']})"', 1, "count of the mirror"),
        ('"Same definition applied to mdx52 vs wild type (76 of 136)"', 'f"Same definition applied to mdx52 vs wild type ({int(e52.loc[genes].sum())} of {NC[\'cw\']})"', 1, "count of the mirror"),
        ('evaluated among the 7,687 genes with pseudo-bulk baseMean >= 5 (67 genes, all among the 136); Not evaluated for genes below that baseMean"',
         'evaluated among the 7,687 genes with pseudo-bulk baseMean >= 5 (" + f"{len(patg)} genes, all among the 136); Not evaluated for genes below that baseMean"', 1, "count of the mirror"),
        ('tests=["Seurat FindMarkers two-sided Wilcoxon rank-sum test on the 2,001 mdx23 and mdx52 PN_L6_Htr2c nuclei', 'tests=[f"Seurat FindMarkers two-sided Wilcoxon rank-sum test on the {NC[\'pn_23_52\']:,} mdx23 and mdx52 PN_L6_Htr2c nuclei', 1, "nuclei of the mirror"),
        ('                          "The glmer.nb estimates of the 6 non-converged fits are listed for completeness and should not be interpreted; their q is empty.",',
         '                          f"The glmer.nb estimates of the {len(NONC_G)} non-converged fits are listed for completeness and should not be interpreted; their q is empty.",', 1, "count of the mirror"),
        ('                          f"Of the 113 genes lower in mdx52, {top5} of 113 (96%) rank in the top 5% of the pseudo-bulk ranking by Wald statistic over the 7,687 genes with baseMean >= 5.",\n'
         '                          "Pseudo-bulk padj is empty for 8 genes removed by DESeq2 independent filtering."])]',
         '                          f"Of the {NC[\'cw_down\']} genes lower in mdx52, {top5} ({round(100 * top5 / NC[\'cw_down\'])}%) rank in the top 5% of the pseudo-bulk ranking by Wald statistic over the {NC[\'univ\']:,} genes with baseMean >= 5.",\n'
         '                          f"Pseudo-bulk padj is empty for {int(base[\'Pseudo-bulk padj mdx23 vs mdx52\'].isna().sum())} genes removed by DESeq2 independent filtering."])]',
         1, "values of the mirror"),
        ('"Columns: the primary cell-wise statistics; the pseudo-bulk log2FC and padj; resource membership; glmer.nb and NEBULA mixed-model estimates with BH q within the 136 and convergence; the number of leave-one-mouse-out runs (of 8) that keep the call; cell-wise log2FC, Bonferroni p and definition flags for mdx23 vs wild type and mdx52 vs wild type; the Dp140-step pattern (67 genes) and the mdx23-only type.",',
         'f"Columns: the primary cell-wise statistics; the pseudo-bulk log2FC and padj; resource membership; glmer.nb and NEBULA mixed-model estimates with BH q within the 136 and convergence; the number of leave-one-mouse-out runs (of 8) that keep the call; cell-wise log2FC, Bonferroni p and definition flags for mdx23 vs wild type and mdx52 vs wild type; the Dp140-step pattern ({len(patg)} genes) and the mdx23-only type.",',
         1, "count of the mirror"),
        ('"Added: the column Animals per group for 80% power (from the pseudo-bulk power projection; median 9, IQR 6 to 13), and two sheets,',
         'f"Added: the column Animals per group for 80% power (from the pseudo-bulk power projection; median {np.median(out[sd4_f.POWER_COL]):g}, IQR {np.percentile(out[sd4_f.POWER_COL], 25):g} to {np.percentile(out[sd4_f.POWER_COL], 75):g}), and two sheets,', 1, "values of the mirror"),
        ('    mm["Resources of the four (n)"] = [int(mem.at[g, "n_of_four"]) for g in genes]',
         '    mm["Resources of the four (n)"] = [int(mem.at[g, "n_of_four"]) for g in genes]   # stage-3 audit (2026-10-22): the four resources of Figure 5B (SFARI, SynGO, GenCC, Gene2Phenotype DD panel), as g9_membership_136.tsv counts them\n'
         '    ck.eq("four resources = SFARI, SynGO, GenCC and the G2P DD panel (Figure 5B)", list(mm["Resources of the four (n)"]), [sum(mem.at[g, c] == "True" for c in ("SFARI", "SynGO", "GENCC", "G2P_DD")) for g in genes], src="LB1/g9_membership_136.tsv")',
         1, "stage-3 audit: the count of the four resources follows Figure 5B (G2P developmental-disorder panel, the n_of_four of g9_membership_136.tsv that the figure was drawn from); B1 had counted G2P all panels, which differs for Lama4 and Prkag2 of the new set"),
        ('        "Resources of the four (n)": "Number of SynGO, SFARI Score 1+2, GenCC, and Gene2Phenotype (all panels) containing the ortholog (0-4)",',
         '        "Resources of the four (n)": "Number of SynGO, SFARI Score 1+2, GenCC, and the Gene2Phenotype developmental-disorder (DD) panel containing the ortholog (0-4)",',
         1, "stage-3 audit: definition of the count as computed (G2P DD panel, as in Figure 5B)"),
        # stage 3 (2026-10-22, stage3_supp_data_final.md): the audit replacement that compared the key-6 count with a DD count recomputed
        # from the key-5 columns is withdrawn: key 5 now counts the G2P DD panel as well (Figure S20B redrawn), so the original loop,
        # which compares the count column of the two tables gene by gene, applies unchanged
        # ---------------- build5
        ('    v3 = read_v3(5); e3 = v3_manifest_entry(5)\n    P = v3["sheets"]["50 genes"]["df"].copy(); O = v3["sheets"]["Genes outside the 50"]["df"].copy()',
         '    v3 = read_v3(5); e3 = v3_manifest_entry(5)\n    P, O = sd4_dr_56.base5()   # stage-3 B1: values from the mirror; v3 only for formats and definitions\n    sd4_dr_56.named_check(ck)   # stage-3 audit: sheet 2 lists the genes named in the current text', 1, "base sheets computed from the mirror; sheet 2 checked against the current text (stage-3 audit)"),
        ('    ck.eq("rows 50", len(P), 50); ck.eq("rows outside", len(O), 12)', '    ck.eq("rows = PB set of the mirror", len(P), NC["pb"]); ck.eq("rows outside = named genes outside the PB set", len(O), len(sd4_dr_56.NAMED) - len(sd4_dr_56.INFO["named_inside"]))', 1, "counts of the mirror"),
        ('    ck.eq("50 genes at padj<0.05", sorted(padj.index[padj < 0.05]), sorted(P.Gene), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")',
         '    ck.eq("PB genes = padj<0.05 and |log2FC|>0.25", sorted(set(DS.pb_sets()[0])), sorted(P.Gene), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")\n    ck.eq("the |log2FC| > 0.25 rule removes no gene at padj < 0.05", sorted(padj.index[padj < 0.05]), sorted(P.Gene), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")', 1, "PB rule of the mirror"),
        ('    ck.eq("31 lower and 19 higher", (int((P["Direction in mdx52"] == "Lower").sum()), int((P["Direction in mdx52"] == "Higher").sum())), (31, 19), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")',
         '    ck.eq("lower and higher = L06 sets of the mirror", (int((P["Direction in mdx52"] == "Lower").sum()), int((P["Direction in mdx52"] == "Higher").sum())), (NC["pb_down"], NC["pb_up"]), src="K_pb_modules/genesets")', 1, "counts of the mirror"),
        ('    ck.eq("outside genes have padj >= 0.05 or missing", int((~(padj.loc[list(O.Gene)] < 0.05)).sum()), 12, src="01_DESeq2_PB_mdx23_vs_mdx52.csv")',
         '    ck.eq("outside genes have padj >= 0.05 or missing", int((~(padj.loc[list(O.Gene)] < 0.05)).sum()), len(O), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")', 1, "count of the mirror"),
        ('    ck.eq("smallest |log2FC| among the 50 is 0.4435 (Cttnbp2)", (round(float(P["log2FC mdx23 vs mdx52"].astype(float).abs().min()), 4), P.loc[P["log2FC mdx23 vs mdx52"].astype(float).abs().idxmin(), "Gene"]), (0.4435, "Cttnbp2"), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")\n'
         '    ck.eq("Dp140-step pattern genes (17)", int((P["Dp140-step pattern"] == "Yes").sum()), 17, src="audit_pb/data/04_three_contrast_gene_patterns.csv")',
         '    MINL = float(P["log2FC mdx23 vs mdx52"].astype(float).abs().min()); MING = P.loc[P["log2FC mdx23 vs mdx52"].astype(float).abs().idxmin(), "Gene"]\n'
         '    ck.eq("smallest |log2FC| among the PB genes is above 0.25", MINL > 0.25, True, src="01_DESeq2_PB_mdx23_vs_mdx52.csv")',
         1, "values of the mirror (were 0.4435, Cttnbp2 and 17)"),
        ('    for c, n in [("SynGO", 16), ("SFARI Score 1+2", 8), ("GenCC (neurodevelopmental)", 7), ("Gene2Phenotype (all panels)", 11), ("SynGO postsynaptic-only", 8)]:\n'
         '        ck.eq(f"members of {c}", int((P[c] == "Yes").sum()), n, src="Analysis/2026-09-24_mgi_strict_orthology/results/composition_50.tsv")\n'
         '    comp = pd.read_csv(f"{A}/2026-09-24_mgi_strict_orthology/results/composition_50.tsv", sep="\\t").set_index("mode").loc["strict_keepU"]',
         '    comp = pd.read_csv(f"{A}/2026-09-24_mgi_strict_orthology/results/composition_50.tsv", sep="\\t").set_index("mode").loc["strict_keepU"]\n'
         '    for c, k in [("SynGO", "SynGO_n"), ("SFARI Score 1+2", "SFARI_n"), ("GenCC (neurodevelopmental)", "GENCC_n"), ("Gene2Phenotype (all panels)", "G2P_all_n"), ("SynGO postsynaptic-only", "SynGO_post_only_n")]:\n'
         '        ck.eq(f"members of {c}", int((P[c] == "Yes").sum()), int(comp[k]), src="2026-09-24_mgi_strict_orthology/results/composition_50.tsv (mirror)")',
         1, "membership counts against the composition table of the mirror (were literals)"),
        ('    ck.eq("at least one of the four", int((P["Resources of the four (n)"].astype(int) > 0).sum()), int(comp.any_of_4), src="composition_50.tsv")\n'
         '    ck.eq("all four", ";".join(P.Gene[P["Resources of the four (n)"].astype(int) == 4]), comp.all_4, src="composition_50.tsv")',
         '    _all4 = (P[["SynGO", "SFARI Score 1+2", "GenCC (neurodevelopmental)", "Gene2Phenotype (all panels)"]] == "Yes").sum(axis=1)   # composition_50.tsv counts G2P all panels\n'
         '    ck.eq("at least one of the four with G2P all panels = composition_50.tsv", int((_all4 > 0).sum()), int(comp.any_of_4), src="composition_50.tsv")\n'
         '    ck.eq("all four with G2P all panels = composition_50.tsv", ";".join(sorted(P.Gene[_all4 == 4])), ";".join(sorted(x for x in str(comp.all_4).split(";") if x and x != "nan")), src="composition_50.tsv")\n'
         '    _dd4 = (P[["SynGO", "SFARI Score 1+2", "GenCC (neurodevelopmental)", "Gene2Phenotype (DD panel)"]] == "Yes").sum(axis=1)\n'
         '    ck.eq("Resources of the four (n) = SynGO, SFARI, GenCC and the G2P DD panel (Figure S20B, Figure 5B)", [int(x) for x in P["Resources of the four (n)"]], [int(x) for x in _dd4], src="membership columns of this sheet")',
         1, "stage 3 (2026-10-22): key 5 counts the four resources with the G2P DD panel, as the redrawn Figure S20B and Figure 5B (sd4_dr_56); composition_50.tsv (G2P all panels) is compared with the counts made from the all-panel column, and the count column with the DD columns (was: order-free comparison of the count column with composition_50.tsv)"),
        ('    ck.eq("40 of the 50 are among the 136", int((P["Among the 136 cell-wise genes"] == "Yes").sum()), 40, src="F3_v5_DP140_effect_136.csv")',
         '    N_IN = int((P["Among the 136 cell-wise genes"] == "Yes").sum()); ck.eq("PB genes among the signature = intersection", N_IN, len(set(P.Gene) & cw), src="F3_v5_DP140_effect_136.csv")', 1, "overlap of the mirror"),
        ('    notes = ["The primary analysis of the genotype comparison is cell-wise (nuclei as the unit, the table of the 136 genes); this table is the animal-level supporting analysis, in which the unit is the animal (four per genotype) and no nucleus-level independence is assumed.",\n'
         '             "Genes were called at padj<0.05 with |log2FC|>0.25. The smallest |log2FC| among the 50 genes is 0.44 (0.4435, Cttnbp2), so the |log2FC|>0.25 threshold excludes no gene at padj<0.05.",\n'
         '             "Resource membership is that of the MGI one-to-one human ortholog joined on the HGNC identifier; within the 50 genes it equals the uppercase-symbol join. Cntnap5b, one of three mouse paralogs of CNTNAP5, has no one-to-one human ortholog and is in none of the resources.",\n'
         '             "The functional group column is the authors\' classification and not an analysis output. Every gene of the postsynaptic and synapse-organization group is a SynGO gene lower in mdx52, and the ASD-risk group is the set of SFARI Score 1+2 genes lower in mdx52.",\n'
         '             "The Gene2Phenotype all-panel and DD-panel sets contain the same 11 of the 50 genes.",\n'
         '             "The 19 genes higher in mdx52 include Homer1, Nectin3, Dcx, Nr4a1, Egr3, and Cttnbp2.",\n'
         '             "Forty of the 50 genes are among the 136 cell-wise genes (column Among the 136 cell-wise genes)."]',
         '    g2a, g2d = int((P["Gene2Phenotype (all panels)"] == "Yes").sum()), int((P["Gene2Phenotype (DD panel)"] == "Yes").sum())\n'
         '    notes = ["The primary analysis of the genotype comparison is cell-wise (nuclei as the unit, the table of the 136 genes); this table is the animal-level supporting analysis, in which the unit is the animal (four per genotype) and no nucleus-level independence is assumed.",\n'
         '             f"Genes were called at padj<0.05 with |log2FC|>0.25. The smallest |log2FC| among the 50 genes is {MINL:.2f} ({MINL:.4f}, {MING}), so the |log2FC|>0.25 threshold excludes no gene at padj<0.05.",\n'
         '             "Resource membership is that of the MGI one-to-one human ortholog joined on the HGNC identifier.",\n'
         '             (f"The Gene2Phenotype all-panel and DD-panel sets contain the same {g2a} of the 50 genes." if (P["Gene2Phenotype (all panels)"] == P["Gene2Phenotype (DD panel)"]).all() else f"The Gene2Phenotype all-panel set contains {g2a} and the DD-panel set {g2d} of the 50 genes."),\n'
         '             "The column Resources of the four (n) counts SynGO, SFARI Score 1+2, GenCC, and the Gene2Phenotype developmental-disorder (DD) panel, the four resources drawn in Figure S20B and Figure 5B.",\n'
         '             f"{N_IN} of the 50 genes are among the 136 cell-wise genes (column Among the 136 cell-wise genes).",\n'
         '             f"The sheet Genes outside the 50 lists the {len(O)} genes named in the Results and the Discussion that are not among the 50, in the order of first mention (cell-type markers and the names of regulons and ligand-receptor pathways are not listed)."]',
         1, "notes of the mirror; the functional-group note and the gene lists of the 2026-09 set dropped (column not ported, sd4_dr_56); stage-3 audit: the note on sheet 2 states its rule (current text) instead of the v3 list"),
        ('resource membership, and functional group."', 'and resource membership."', 1, "stage-3 audit: the functional-group column is not carried over (sd4_dr_56), so the sheet description no longer names it"),
        ('"Two sheets: 50 genes (50 rows) and Genes outside the 50 (12 rows, genes named in the text with padj >= 0.05).",',
         'f"Two sheets: 50 genes ({len(P)} rows) and Genes outside the 50 ({len(O)} rows, genes named in the text with padj >= 0.05).",', 1, "row counts of the mirror"),
        ('"Values are unchanged from the earlier version; one column is added (membership in the 136 cell-wise genes; 40 of the 50 are among them).",',
         'f"Values recomputed from the mirror of the doublet rerun; the column of the authors\' functional groups is not carried over; one column gives membership in the 136 cell-wise genes ({N_IN} of the 50 are among them).",', 1, "description of the rerun"),
        ('"Added: a sheet Contrasts against wild type (genes at padj < 0.05 in mdx23 vs wild type, 7 genes, and mdx52 vs wild type, 70 genes; 77 rows)."]',
         'f"Added: a sheet Contrasts against wild type (genes at padj < 0.05 in mdx23 vs wild type and mdx52 vs wild type; {len(sheets[-1][\'df\'])} rows)."]', 1, "row count of the mirror"),
        ('    nfP = v3["sheets"]["50 genes"]["numfmt"]; nfO = v3["sheets"]["Genes outside the 50"]["numfmt"]; wP = v3["sheets"]["50 genes"]["widths"]; wO = v3["sheets"]["Genes outside the 50"]["widths"]',
         '    nfP = v3["sheets"]["50 genes"]["numfmt"]; nfO = v3["sheets"]["Genes outside the 50"]["numfmt"]; wP = v3["sheets"]["50 genes"]["widths"]; wO = v3["sheets"]["Genes outside the 50"]["widths"]\n'
         '    nfP = {k: v for k, v in nfP.items() if k in P.columns}; wP = {k: v for k, v in wP.items() if k in P.columns}', 1, "the functional-group column is not ported"),
        ('    P["Resources of the four (n)"] = P["Resources of the four (n)"].astype(int)', '    P["Resources of the four (n)"] = P["Resources of the four (n)"].astype(int)\n    O = O.astype(object).where(O.notna(), None)', 1, "empty cells for missing values"),
        ('    defs["Gene2Phenotype (all panels)"] = "Ortholog in Gene2Phenotype, all panels"',
         '    defs["Gene2Phenotype (all panels)"] = "Ortholog in Gene2Phenotype, all panels"\n'
         '    defs["Resources of the four (n)"] = "Number of SynGO, SFARI Score 1+2, GenCC, and the Gene2Phenotype developmental-disorder (DD) panel containing the ortholog (0-4)"   # stage 3: as key 6',
         1, "stage 3 (2026-10-22): definition of the count as computed (G2P DD panel, as Figure S20B, Figure 5B and key 6); the v3 definition named Gene2Phenotype all panels"),
        ('                   unit="Animal (per-mouse pseudo-bulk)", tests=["As in the 50 genes sheet"], notes=["All 12 genes have padj >= 0.05 in the direct contrast; Zfp148 is listed as the transcription factor of a candidate regulon."])]',
         '                   unit="Animal (per-mouse pseudo-bulk)", tests=["As in the 50 genes sheet"], notes=[f"All {len(O)} genes have padj >= 0.05 in the direct contrast; Zfp148 is listed as the transcription factor of a regulon."])]', 1, "count of the mirror"),
    ]
