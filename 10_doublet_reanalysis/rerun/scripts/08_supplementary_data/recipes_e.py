"""Replacements of sd4_e.py (key 12, Parameters) for the stage-3 B1 copy. Imported by supp_recipes.E_REPS.
The carried v3 rows that hold counts of the 2026-09 data (edgeR-QLF, NEBULA, ranked-list GSEA, hypergeometric overlap,
expression-matched null, cross-disorder concordance, CellChat, SCENIC) are replaced by rows built from the mirror in
sd4_dr_12.py, which also adds the doublet-rerun rows and the two sheets of decisions D1 and D2."""


def reps():
    return [
        ('SS = f"{AN}/server_scripts"', 'SS = os.path.join(DR.DR_DIR, "server_scripts", "downstream", "cellwise")   # stage-3 B1: the cell-wise server scripts of the doublet rerun\n'
         + 'NC = drsupp.counts()\nSVN = json.load(open(f"{SV}/sv_report_numbers.json"))\nimport sd4_dr_12', 1, "scripts of the rerun; counts and numbers of the mirror"),
        ('    ck.eq("v3 rows", len(old), 11, src="v3 Supplementary_Data_12.xlsx")', '    ck.eq("v3 rows (used for the definitions of the carried rows only)", len(old), 11, src="v3 Supplementary_Data_12.xlsx")', 1, "label"),
        ('    for nm, t, (a, b) in [("mdx23 vs mdx52", d1, (1095, 906)), ("mdx23 vs WT", d2, (1095, 1481)), ("mdx52 vs WT", d3, (906, 1481))]:',
         '    for nm, t, (a, b) in [("mdx23 vs mdx52", d1, (NC["pn_mdx23"], NC["pn_mdx52"])), ("mdx23 vs WT", d2, (NC["pn_mdx23"], NC["pn_WT"])), ("mdx52 vs WT", d3, (NC["pn_mdx52"], NC["pn_WT"]))]:', 1, "nuclei of the mirror"),
        ('    ck.eq("136 = 113 lower + 23 higher in mdx52", (len(lower52), len(higher52)), (113, 23), src="server/cw_full_mdx23_vs_mdx52.csv; server/REPORT.md SV1-b")',
         '    ck.eq("signature = lower + higher in mdx52 (signature_summary.json)", (len(lower52), len(higher52)), (NC["cw_down"], NC["cw_up"]), src="signature_summary.json")', 1, "counts of the mirror"),
        ('    ck.eq("canonical table has 321 rows", len(can), 321, src=os.path.basename(F3))\n', '', 1, "row count of the 2026-09 table dropped (the equality with the two gates is asserted next)"),
        ('    ck.eq("nuclei in PN_L6_Htr2c", int(d1["n_ident.1"].iloc[0] + d1["n_ident.2"].iloc[0] + d2["n_ident.2"].iloc[0]), 3482, src="server/cw_full_*.csv; server/REPORT.md")',
         '    ck.eq("nuclei in PN_L6_Htr2c", int(d1["n_ident.1"].iloc[0] + d1["n_ident.2"].iloc[0] + d2["n_ident.2"].iloc[0]), NC["pn"], src="dr_manifest.json")', 1, "nuclei of the mirror"),
        ('    ck.eq("genome-wide calls, mdx23 vs WT (higher, lower in mdx23)", n_others["d23"], (32, 90), src="server/REPORT.md SV1-c")\n'
         '    ck.eq("genome-wide calls, mdx52 vs WT (higher, lower in mdx52)", n_others["d52"], (34, 236), src="server/REPORT.md SV1-c")',
         '    ck.eq("genome-wide calls, mdx23 vs WT (higher, lower in mdx23)", n_others["d23"], (int(SVN["mdx23_vs_WT"]["def_hi_id1"]), int(SVN["mdx23_vs_WT"]["def_lo_id1"])), src="server/sv_report_numbers.json")\n'
         '    ck.eq("genome-wide calls, mdx52 vs WT (higher, lower in mdx52)", n_others["d52"], (int(SVN["mdx52_vs_WT"]["def_hi_id1"]), int(SVN["mdx52_vs_WT"]["def_lo_id1"])), src="server/sv_report_numbers.json")', 1, "numbers of the mirror"),
        ('    rep = open(f"{SV}/REPORT.md").read()\n    ck.eq("Seurat version and LogNormalize data slot in REPORT", all(x in rep for x in ["Seurat 4.3.0.1", "RNA `data` slot is LogNormalize"]), True, src="server/REPORT.md")',
         '    ck.eq("FindMarkers mean function: LogNormalize mean passed explicitly in the rerun", "mean.fxn" in cm or "LogNormalize" in cm, True, src="server_scripts/downstream/cellwise/_common.R")',
         1, "the mirror has no REPORT.md; the server script of the rerun is checked instead"),
        ('Unit="Nucleus (PN_L6_Htr2c: 1,095 mdx23, 906 mdx52, and 1,481 wild-type nuclei; 4 animals per genotype)",',
         'Unit=f"Nucleus (PN_L6_Htr2c: {NC[\'pn_mdx23\']:,} mdx23, {NC[\'pn_mdx52\']:,} mdx52, and {NC[\'pn_WT\']:,} wild-type nuclei; 4 animals per genotype)",', 1, "nuclei of the mirror"),
        ('"Tested universe and counts": f"All 21,823 genes per contrast. mdx23 vs mdx52: {n_(gate_n)} genes pass the two gates (detection and |avg_log2FC|); 136 genes called (113 lower and 23 higher in mdx52), identical to the earlier table for all 321 genes. "',
         '"Tested universe and counts": f"All 21,823 genes per contrast. mdx23 vs mdx52: {n_(gate_n)} genes pass the two gates (detection and |avg_log2FC|); {NC[\'cw\']} genes called ({NC[\'cw_down\']} lower and {NC[\'cw_up\']} higher in mdx52), identical to the signature table for all {n_(gate_n)} genes. "',
         1, "counts of the mirror"),
        # mixed models
        ('    ck.eq("136 genes in each contrast", (len(mmA), len(mmB)), (136, 136), src="server/cw136_mixed_model.csv")', '    ck.eq("signature genes in each contrast", (len(mmA), len(mmB)), (NC["cw"], NC["cw"]), src="server/cw136_mixed_model.csv")', 1, "signature size"),
        ('(int(mmA["n_ident.1"].iloc[0]), int(mmA["n_reference"].iloc[0]), int(mmB["n_reference"].iloc[0])), (1095, 906, 1481), src="server/cw136_mixed_model.csv")',
         '(int(mmA["n_ident.1"].iloc[0]), int(mmA["n_reference"].iloc[0]), int(mmB["n_reference"].iloc[0])), (NC["pn_mdx23"], NC["pn_mdx52"], NC["pn_WT"]), src="dr_manifest.json")', 1, "nuclei of the mirror"),
        ('        ck.series("NEBULA q = BH over the 136", cl_(q_n.values, bh(t.nebula_p.values)), np.ones(136, bool), src="server/cw136_mixed_model.csv")',
         '        ck.series("NEBULA q = BH over the signature", cl_(q_n.values, bh(t.nebula_p.values)), np.ones(len(t), bool), src="server/cw136_mixed_model.csv")', 1, "signature size"),
        ('    ck.eq("glmer.nb non-converged, mdx23 vs mdx52", ra["nonconv"], ["Baiap2", "Hivep1", "Hunk", "Pid1", "Stxbp5l", "Tmem63c"], src="server/REPORT.md SV3-a")\n'
         '    ck.eq("glmer.nb non-converged, mdx23 vs WT", rb["nonconv"], ["Bcl2"], src="server/REPORT.md SV3-a")\n'
         '    ck.eq("NEBULA non-converged, mdx23 vs mdx52", ra["nebnon"], {"Herc1": -10}, src="server/REPORT.md SV3-b")\n'
         '    ck.eq("NEBULA non-converged, mdx23 vs WT", rb["nebnon"], {}, src="server/REPORT.md SV3-b")\n'
         '    ck.eq("HL refits", (ra["hl"], rb["hl"]), (3, 0), src="server/REPORT.md SV3-b")\n'
         '    ck.eq("glmer.nb q<0.05 (lower, higher), mdx23 vs mdx52", (ra["g_dn"], ra["g_up"]), (90, 21), src="server/REPORT.md SV3-a")\n'
         '    ck.eq("glmer.nb q<0.05 (lower, higher), mdx23 vs WT", (rb["g_dn"], rb["g_up"]), (25, 10), src="server/REPORT.md SV3-a")\n'
         '    ck.eq("NEBULA q<0.05 (lower, higher), mdx23 vs mdx52", (ra["n_dn"], ra["n_up"]), (95, 22), src="server/REPORT.md SV3-b")\n'
         '    ck.eq("NEBULA q<0.05 (lower, higher), mdx23 vs WT", (rb["n_dn"], rb["n_up"]), (26, 11), src="server/REPORT.md SV3-b")\n'
         '    ck.eq("singular fits", (ra["g_sing"], rb["g_sing"]), (29, 23), src="server/REPORT.md SV3-a")\n'
         '    ck.eq("median animal variance (3 digits)", (round(ra["g_avar"], 3), round(rb["g_avar"], 4)), (0.011, 0.0073), src="server/REPORT.md SV3-a")\n'
         '    ck.eq("Spearman glmer.nb vs NEBULA (3 digits)", (round(ra["rho"], 3), round(rb["rho"], 3)), (0.995, 0.997), src="server/REPORT.md SV3-b")\n'
         '    ck.eq("expected sign, converged fits", (ra["sgn"], ra["nconv"], rb["nconv"]), (130, 130, 135), src="server/REPORT.md SV3-a")',
         '    for _c, _r in (("mdx23_vs_mdx52", ra), ("mdx23_vs_WT", rb)):   # stage-3 B1: against sv_report_numbers.json of the mirror (were the 2026-09 REPORT values)\n'
         '        X = SVN["mixed"][_c]\n'
         '        ck.eq(f"glmer.nb non-converged, {_c}", _r["nonconv"], sorted(x for x in X["glmm_nonconv_genes"].split(";") if x), src="server/sv_report_numbers.json")\n'
         '        ck.eq(f"NEBULA non-converged, {_c}", sorted(_r["nebnon"]), sorted(x for x in X["nebula_nonconv_genes"].split(";") if x), src="server/sv_report_numbers.json")\n'
         '        ck.eq(f"HL refits, {_c}", _r["hl"], int(X["nebula_HL_refit"]), src="server/sv_report_numbers.json")\n'
         '        ck.eq(f"glmer.nb and NEBULA q<0.05 (lower, higher), {_c}", (_r["g_dn"], _r["g_up"], _r["n_dn"], _r["n_up"]), (int(X["glmm_q05_down"]), int(X["glmm_q05_up"]), int(X["nebula_q05_down"]), int(X["nebula_q05_up"])), src="server/sv_report_numbers.json")\n'
         '        ck.eq(f"singular fits, {_c}", _r["g_sing"], int(X["glmm_singular"]), src="server/sv_report_numbers.json")\n'
         '        ck.eq(f"median animal variance (converged), {_c}", round(_r["g_avar"], 9), round(float(X["glmm_animal_var_median_converged"]), 9), src="server/sv_report_numbers.json")\n'
         '        ck.eq(f"Spearman glmer.nb vs NEBULA, {_c}", round(_r["rho"], 9), round(float(X["glmm_vs_nebula_log2FC_spearman_converged"]), 9), src="server/sv_report_numbers.json")',
         1, "mixed-model numbers of the mirror"),
        ('    ck.eq("package versions in REPORT", all(s in rep for s in ["lme4 1.1.37", "nebula 1.5.6"]), True, src="server/REPORT.md")\n', '', 1, "the mirror has no REPORT.md (versions are in the software-environment row)"),
        ('        Analysis="Nucleus-level negative-binomial mixed models of the 136 genes (NEBULA and glmer.nb)",', '        Analysis=f"Nucleus-level negative-binomial mixed models of the {NC[\'cw\']} genes (NEBULA and glmer.nb)",', 1, "signature size"),
        # wording pass (2026-10-22): the sentence on addendum 6 of the preregistration is no longer added (the row states the
        # procedure: LN with the HL refit, as the v4 text already says)
        ('           "Input gene set or ranking": "136-gene cell-wise signature (113 lower and 23 higher in mdx52)",\n           "Tested universe and counts": f"136 genes in two contrasts. mdx23 vs mdx52 (1,095 vs 906 nuclei):',
         '           "Input gene set or ranking": f"{NC[\'cw\']}-gene cell-wise signature ({NC[\'cw_down\']} lower and {NC[\'cw_up\']} higher in mdx52)",\n           "Tested universe and counts": f"{NC[\'cw\']} genes in two contrasts. mdx23 vs mdx52 ({NC[\'pn_mdx23\']:,} vs {NC[\'pn_mdx52\']:,} nuclei):', 1, "counts of the mirror"),
        ('NEBULA HL refit for {ra[\'hl\']} genes, code −10 remaining for Herc1);', 'NEBULA HL refit for {ra[\'hl\']} genes, {len(ra[\'nebnon\'])} not converged);', 1, "non-converged count of the mirror"),
        ('f"mdx23 vs wild type (1,095 vs 1,481 nuclei): glmer.nb did not converge for {len(rb[\'nonconv\'])} gene ({\', \'.join(rb[\'nonconv\'])}); at q<0.05, glmer.nb {rb[\'g_dn\']} of the 113 and {rb[\'g_up\']} of the 23,',
         'f"mdx23 vs wild type ({NC[\'pn_mdx23\']:,} vs {NC[\'pn_WT\']:,} nuclei): glmer.nb did not converge for {len(rb[\'nonconv\'])} gene(s) ({\', \'.join(rb[\'nonconv\']) or \'none\'}); at q<0.05, glmer.nb {rb[\'g_dn\']} of the {NC[\'cw_down\']} and {rb[\'g_up\']} of the {NC[\'cw_up\']},', 1, "counts of the mirror"),
        ('"Adjustment": "Benjamini–Hochberg within the 136 genes (over the converged fits for glmer.nb). The q values are not a discovery FDR because the 136 genes were selected on the same nuclei"})',
         '"Adjustment": f"Benjamini–Hochberg within the {NC[\'cw\']} genes (over the converged fits for glmer.nb). The q values are not a discovery FDR because the {NC[\'cw\']} genes were selected on the same nuclei"})', 1, "signature size"),
        # loo
        ('    ck.eq("8 runs", len(lo), 8, src="server/cw_loo_by_mouse.csv"); ck.eq("long table rows", len(ll), 8 * 136, src="server/cw_loo_by_mouse_long.csv")',
         '    ck.eq("8 runs", len(lo), 8, src="server/cw_loo_by_mouse.csv"); ck.eq("long table rows", len(ll), 8 * NC["cw"], src="server/cw_loo_by_mouse_long.csv")', 1, "signature size"),
        ('    ck.eq("genes kept in 8 of 8 runs", n8, 33, src="server/REPORT.md SV2"); ck.eq("genes kept in 0 of 8 runs", n0, ["Ap2b1"], src="server/REPORT.md SV2")\n'
         '    rng = lambda c: (int(lo[c].min()), int(lo[c].max()))\n'
         '    ck.eq("kept range", (rng("kept_136_same_def"), rng("kept_down113"), rng("kept_up23")), ((66, 112), (46, 103), (9, 22)), src="server/REPORT.md SV2")\n'
         '    ck.eq("top 5% range", rng("down113_in_top5"), (109, 113), src="server/REPORT.md SV2")\n'
         '    ck.eq("sign preserved in every run", int(lo.sign_preserved_136.min()), 136, src="server/REPORT.md SV2")\n'
         '    ck.eq("lowest runs", (lo_i.kept_136_same_def.idxmin(), int(lo_i.kept_136_same_def.min()), int(lo_i.loc["mdx52_1", "kept_136_same_def"])), ("mdx23_1", 66, 81), src="server/REPORT.md SV2")',
         '    L = SVN["loo"]   # stage-3 B1: numbers of the mirror\n'
         '    ck.eq("genes kept in 8 of 8 runs and in none", (n8, len(n0)), (int(L["genes_kept_all8"]), int(L["genes_kept_0of8"])), src="server/sv_report_numbers.json")\n'
         '    rng = lambda c: (int(lo[c].min()), int(lo[c].max()))\n'
         '    ck.eq("kept range", (rng("kept_136_same_def"), rng("kept_down113"), rng("kept_up23")), (tuple(L["kept_same_def"]), tuple(L["kept_down"]), tuple(L["kept_up"])), src="server/sv_report_numbers.json")\n'
         '    ck.eq("top 5% range", rng("down113_in_top5"), tuple(L["down_in_top5"]), src="server/sv_report_numbers.json")\n'
         '    ck.eq("sign preserved range", rng("sign_preserved_136"), tuple(L["sign_preserved"]), src="server/sv_report_numbers.json")\n'
         '    LOWEST = lo_i.kept_136_same_def.sort_values(kind="stable").index[:2].tolist()',
         1, "leave-one-animal-out numbers of the mirror"),
        ('           "Input gene set or ranking": "136-gene cell-wise signature (113 lower and 23 higher in mdx52)",\n           "Tested universe and counts": f"8 runs. Genes kept per run {rng(\'kept_136_same_def\')[0]}–{rng(\'kept_136_same_def\')[1]} of 136 ({rng(\'kept_down113\')[0]}–{rng(\'kept_down113\')[1]} of the 113 lower, {rng(\'kept_up23\')[0]}–{rng(\'kept_up23\')[1]} of the 23 higher), lowest when mdx23_1 ({int(lo_i.loc[\'mdx23_1\', \'kept_136_same_def\'])}) or mdx52_1 ({int(lo_i.loc[\'mdx52_1\', \'kept_136_same_def\'])}) is removed. "\n'
         '                                         f"The sign of the log2 fold change is preserved for 136 of 136 genes in every run. {n8} genes are kept in all 8 runs and {n0[0]} in none. "\n'
         '                                         f"The 113 lower genes lie in the top 5% of the signed ranking',
         '           "Input gene set or ranking": f"{NC[\'cw\']}-gene cell-wise signature ({NC[\'cw_down\']} lower and {NC[\'cw_up\']} higher in mdx52)",\n           "Tested universe and counts": f"8 runs. Genes kept per run {rng(\'kept_136_same_def\')[0]}–{rng(\'kept_136_same_def\')[1]} of {NC[\'cw\']} ({rng(\'kept_down113\')[0]}–{rng(\'kept_down113\')[1]} of the {NC[\'cw_down\']} lower, {rng(\'kept_up23\')[0]}–{rng(\'kept_up23\')[1]} of the {NC[\'cw_up\']} higher), lowest when {LOWEST[0]} ({int(lo_i.loc[LOWEST[0], \'kept_136_same_def\'])}) or {LOWEST[1]} ({int(lo_i.loc[LOWEST[1], \'kept_136_same_def\'])}) is removed. "\n'
         '                                         f"The sign of the log2 fold change is preserved for {rng(\'sign_preserved_136\')[0]} to {rng(\'sign_preserved_136\')[1]} of {NC[\'cw\']} genes per run. {n8} genes are kept in all 8 runs and {\', \'.join(n0) or \'none\'} in none. "\n'
         '                                         f"The {NC[\'cw_down\']} lower genes lie in the top 5% of the signed ranking',
         1, "values of the mirror"),
        ('    ck.eq("full-data universe of genes detected in either group", len(u), 14815, src="server/REPORT.md SV1-d")', '    ck.eq("full-data universe of genes detected in either group = sv1_repro_summary", len(u), int(pd.read_csv(f"{SV}/sv1_repro_summary.csv").n_universe_detected.iloc[0]), src="server/sv1_repro_summary.csv")', 1, "value of the mirror"),
        # class tests
        ('    ck.eq("class sizes in the universe", {r.set: int(r.n_in) for r in main[main.contrast.str.startswith("Dp140")].itertuples()}, {"SFARI": 664, "SynGO": 1261, "SynGO_post_only": 476, "GENCC": 964, "G2P_DD": 1470}, src="LD/REPORT.md")\n'
         '    ck.eq("universe", sorted(main.universe.unique()), [7687], src="LD/G2_class_tests_all.tsv")',
         '    CSZ = {r.set: int(r.n_in) for r in main[main.contrast.str.startswith("Dp140")].itertuples()}   # stage-3 B1: class sizes of the mirror\n'
         '    ck.eq("universe", sorted(main.universe.unique()), [NC["univ"]], src="LD/G2_class_tests_all.tsv")', 1, "values of the mirror"),
        ('    expr5 = set(PBd.query("baseMean >= 5").gene); ck.eq("universe of baseMean >= 5", len(expr5), 7687, src="01_DESeq2_PB_mdx23_vs_mdx52.csv")', '    expr5 = set(PBd.query("baseMean >= 5").gene); ck.eq("universe of baseMean >= 5", len(expr5), NC["univ"], src="01_DESeq2_PB_mdx23_vs_mdx52.csv")', 1, "universe"),
        ('        tt = t[t.index.isin(expr5)]; ck.eq(f"{lab}: all 7,687 genes are in the cell-wise table", len(tt), 7687, src="server/cw_full_*.csv")', '        tt = t[t.index.isin(expr5)]; ck.eq(f"{lab}: all universe genes are in the cell-wise table", len(tt), NC["univ"], src="server/cw_full_*.csv")', 1, "universe"),
        ('            tot = (r.n_in * r.mean_stat_in + (7687 - r.n_in) * r.mean_stat_out) / 7687', '            tot = (r.n_in * r.mean_stat_in + (NC["univ"] - r.n_in) * r.mean_stat_out) / NC["univ"]', 1, "universe"),
        ('    ck.eq("classes at q<0.05 (Dp140-loss step, Dp427-only step, mdx52 vs WT)", (nsig["Dp140"], nsig["Dp427"], nsig["mdx52"]), (2, 0, 1), src="LD/REPORT.md")\n'
         '    q = lambda c, s: main[(main.contrast.str.startswith(c)) & (main.set == s)].iloc[0]\n'
         '    ck.eq("Dp140 step SynGO and post-only q", (round(q("Dp140", "SynGO").BH_q_5classes, 4), round(q("Dp140", "SynGO_post_only").BH_q_5classes, 4)), (0.0005, 0.001), src="LD/REPORT.md")\n'
         '    ck.eq("mdx52 vs WT post-only q", abs(q("mdx52", "SynGO_post_only").BH_q_5classes - 0.0058) < 1e-4, True, src="LD/REPORT.md")\n'
         '    ck.eq("Dp140 step SFARI q", round(q("Dp140", "SFARI").BH_q_5classes, 3), 0.055, src="LD/REPORT.md")\n'
         '    uni_d = sorted(G[G.setting == "d_pct0.1"].groupby("contrast").universe.first().tolist())\n'
         '    ck.eq("universe under max(pct) >= 0.1", uni_d, [2725, 2922, 2979], src="LD/REPORT.md")\n'
         '    ck.eq("universe under the ortholog modes", {s: int(G[G.setting == s].universe.iloc[0]) for s in ["f_class", "f_class_keepU", "f_strict", "f_uppercase"]}, {"f_class": 7447, "f_class_keepU": 7687, "f_strict": 7376, "f_uppercase": 7687}, src="LD/REPORT.md")',
         '    q = lambda c, s: main[(main.contrast.str.startswith(c)) & (main.set == s)].iloc[0]\n'
         '    SIGN = {c: ", ".join(r.set.replace("SynGO_post_only", "SynGO post-synaptic") for r in main[main.contrast.str.startswith(c) & (main.BH_q_5classes < 0.05)].itertuples()) for c in ["Dp140", "Dp427", "mdx52"]}   # stage-3 B1: values of the mirror; the 2026-09 REPORT checks are dropped\n'
         '    uni_d = sorted(G[G.setting == "d_pct0.1"].groupby("contrast").universe.first().tolist())',
         1, "class-test checks against the 2026-09 REPORT dropped; the values written are read from the mirror table"),
        ('    g2s = open(f"{CP}/LD/analysis_G2_cellwise_class_tests.py").read()', '    g2s = open(DR.script("06_gene_sets_genetics/cellwise_primary_LD/analysis_G2_cellwise_class_tests.py")).read()', 1, "script text from the retargeted copy"),
        ('f"Universe of the 7,687 expressed genes (pseudo-bulk baseMean ≥ 5), all present in the cell-wise table; class sizes in the universe SFARI 664, SynGO 1,261, SynGO post-synaptic 476, GenCC 964, G2P 1,470. Main setting, classes at q<0.05: {nsig[\'Dp140\']} of 5 for the Dp140-loss step (SynGO and SynGO post-synaptic), {nsig[\'Dp427\']} of 5 for the Dp427-only step, {nsig[\'mdx52\']} of 5 for mdx52 vs wild type (SynGO post-synaptic). 15 class-by-contrast tests per setting, 11 settings including the main one. "',
         'f"Universe of the {NC[\'univ\']:,} expressed genes (pseudo-bulk baseMean ≥ 5), all present in the cell-wise table; class sizes in the universe SFARI {CSZ[\'SFARI\']:,}, SynGO {CSZ[\'SynGO\']:,}, SynGO post-synaptic {CSZ[\'SynGO_post_only\']:,}, GenCC {CSZ[\'GENCC\']:,}, G2P {CSZ[\'G2P_DD\']:,}. Main setting, classes at matched q<0.05: {nsig[\'Dp140\']} of 5 for the Dp140-loss step ({SIGN[\'Dp140\'] or \'none\'}), {nsig[\'Dp427\']} of 5 for the Dp427-only step ({SIGN[\'Dp427\'] or \'none\'}), {nsig[\'mdx52\']} of 5 for mdx52 vs wild type ({SIGN[\'mdx52\'] or \'none\'}). 15 class-by-contrast tests per setting, 11 settings including the main one; the universe is {\', \'.join(f\'{x:,}\' for x in uni_d)} genes under max(pct) ≥ 0.10. "',
         1, "values of the mirror"),
        # STRING
        ('    ns = pd.read_csv(f"{LB2}/null_summary.tsv", sep="\\t")', '    ns = drsupp.oldkeys(pd.read_csv(f"{LB2}/null_summary.tsv", sep="\\t"), "set")', 1, "labels of the mirror mapped back"),
        ('    ck.eq("STRING edges of the 136 and the 50", (len(e136), len(e50)), (148, 13), src="LB2/S136_edges.tsv; LB2/PB50_edges.tsv")', '    ck.eq("STRING edges = null_summary observed", (len(e136), len(e50)), (int(ns[(ns.set == "S136") & (ns.setting == "baseMean_20bins") & (ns.metric == "edges")].observed.iloc[0]), int(ns[(ns.set == "PB50") & (ns.setting == "baseMean_20bins") & (ns.metric == "edges")].observed.iloc[0])), src="LB2/null_summary.tsv")', 1, "edge counts of the mirror"),
        ('(len(ns), sorted(ns.n_universe.unique()), sorted(ns.n_draws.unique()), sorted(ns.setting.unique())), (24, [11050], [2000],', '(len(ns), len(ns.n_universe.unique()), sorted(ns.n_draws.unique()), sorted(ns.setting.unique())), (24, 1, [2000],', 1, "universe size of the mirror (one value)"),
        ('    for (s, m, obs, mean, p) in [("S136", "edges", 148, 111.6, 0.073), ("S136", "genes_with_edge", 75, 78.8, 0.73), ("S136", "largest_cc", 66, 60.8, 0.37),\n'
         '                                 ("PB50", "edges", 13, 13.2, 0.50), ("PB50", "genes_with_edge", 14, 16.5, 0.74), ("PB50", "largest_cc", 9, 7.5, 0.33)]:\n'
         '        r = nv(s, "baseMean_20bins", m)\n'
         '        ck.eq(f"{s} {m}: observed", int(r.observed), obs, src="LB2/REPORT.md"); ck.eq(f"{s} {m}: null mean", round(r.null_mean, 1), mean, src="LB2/REPORT.md"); ck.eq(f"{s} {m}: empirical p", round(r.p_empirical, 2 if p >= 0.1 else 3), p, src="LB2/REPORT.md")\n'
         '    pe = ns[(ns.set == "S136") & (ns.metric == "edges")].set_index("setting").p_empirical\n'
         '    ck.eq("136 edges p in the four settings", {k: round(v, 3) for k, v in pe.items()}, {"baseMean_20bins": 0.073, "baseMean_10bins": 0.026, "baseMean_40bins": 0.078, "cellwise_detection_20bins": 0.056}, src="LB2/REPORT.md")\n'
         '    pe5 = ns[(ns.set == "PB50") & (ns.metric == "edges")].set_index("setting").p_empirical\n'
         '    ck.eq("50 edges p in the four settings", {k: round(v, 2) for k, v in pe5.items()}, {"baseMean_20bins": 0.50, "baseMean_10bins": 0.46, "baseMean_40bins": 0.50, "cellwise_detection_20bins": 0.45}, src="LB2/REPORT.md")\n'
         '    others = ns[(ns.metric != "edges") & (ns.set == "S136")]\n'
         '    ck.eq("136 genes-with-edge and largest-component p >= 0.26 in every setting", round(float(others.p_empirical.min()), 2), 0.26, src="LB2/REPORT.md")',
         '    pe = ns[(ns.set == "S136") & (ns.metric == "edges")].set_index("setting").p_empirical   # stage-3 B1: the 2026-09 REPORT values are not asserted\n'
         '    others = ns[(ns.metric != "edges") & (ns.set == "S136")]',
         1, "STRING checks against the 2026-09 REPORT dropped; the values are read from null_summary.tsv of the mirror"),
        ('    sc = open(f"{LB2}/analysis_lb2_02_local_network_null.py").read()', '    sc = open(DR.script("06_gene_sets_genetics/cellwise_primary_LB2/analysis_lb2_02_local_network_null.py")).read()', 1, "script text from the retargeted copy"),
        ('    ck.eq("STRING v12.0, species 10090 in the REPORT", all(s in open(f"{LB2}/REPORT.md").read() for s in ["STRING v12.0", "species 10090", "required_score 400", "combined_score >= 400"]), True, src="LB2/REPORT.md")\n', '', 1, "the mirror has no REPORT.md (API settings are checked in api_reference.json)"),
        ('        Analysis="STRING protein network of the 136 genes and of the 50 pseudo-bulk genes, expression-matched null",', '        Analysis=f"STRING protein network of the {NC[\'cw\']} genes and of the {NC[\'pb\']} pseudo-bulk genes, expression-matched null",', 1, "counts"),
        ('the STRING API with required_score 400 returned the same edge sets, 148 edges for the 136 genes and 13 for the 50 genes).', 'the STRING API with required_score 400 returned the same edge sets, " + f"{len(e136)} edges for the {NC[\'cw\']} genes and {len(e50)} for the {NC[\'pb\']} genes).', 1, "edge counts of the mirror"),
        ('           "Input gene set or ranking": "136-gene cell-wise signature; 50-gene animal-level set (DESeq2 padj<0.05, mdx23 vs mdx52)",', '           "Input gene set or ranking": f"{NC[\'cw\']}-gene cell-wise signature; {NC[\'pb\']}-gene animal-level set (DESeq2 padj<0.05 and |log2FC|>0.25, mdx23 vs mdx52)",', 1, "counts"),
        ('"Tested universe and counts": f"Universe of 11,050 genes (pseudo-bulk baseMean ≥ 1 with a STRING protein; two genes that share a protein dropped); all 136 and all 50 genes are in it. 136 genes, main setting: 148 edges observed against a null mean of',
         '"Tested universe and counts": f"Universe of {int(ns.n_universe.iloc[0]):,} genes (pseudo-bulk baseMean ≥ 1 with a STRING protein); {int(nv(\'S136\',\'baseMean_20bins\',\'edges\').n_query_matched)} of the {NC[\'cw\']} and {int(nv(\'PB50\',\'baseMean_20bins\',\'edges\').n_query_matched)} of the {NC[\'pb\']} genes are in it. {NC[\'cw\']} genes, main setting: {len(e136)} edges observed against a null mean of',
         1, "values of the mirror"),
        ('f"75 genes with an edge against {nv(\'S136\',\'baseMean_20bins\',\'genes_with_edge\').null_mean:.1f},', 'f"{int(nv(\'S136\',\'baseMean_20bins\',\'genes_with_edge\').observed)} genes with an edge against {nv(\'S136\',\'baseMean_20bins\',\'genes_with_edge\').null_mean:.1f},', 1, "observed of the mirror"),
        ('largest component 66 genes against {nv(\'S136\',\'baseMean_20bins\',\'largest_cc\').null_mean:.1f},', 'largest component {int(nv(\'S136\',\'baseMean_20bins\',\'largest_cc\').observed)} genes against {nv(\'S136\',\'baseMean_20bins\',\'largest_cc\').null_mean:.1f},', 1, "observed of the mirror"),
        ('and p ≥ {others.p_empirical.min():.2f} for the other two statistics. 50 genes: 13 edges against', 'and p ≥ {others.p_empirical.min():.2f} for the other two statistics. {NC[\'pb\']} genes: {len(e50)} edges against', 1, "values of the mirror"),
        # regulons
        ('    exp = dict(A=dict(wq=50, mq=1, tq=0, lq=0, wn=77, mn=19, ln=13), B=dict(wq=59, mq=5, tq=0, lq=0, wn=77, mn=28, ln=20))\n'
         '    for k, g in [("A", gA), ("B", gB)]:\n'
         '        got = dict(wq=cnt(g, "wilcox_q"), mq=cnt(g, "lmm_q_wald"), tq=cnt(g, "lmm_q_t6"), lq=cnt(g, "limma_q"), wn=cnt(g, "wilcox_p"), mn=cnt(g, "lmm_p_wald"), ln=cnt(g, "limma_p"))\n'
         '        ck.eq(f"regulon counts, contrast {k}", got, exp[k], src="LC/REPORT.md LC-a1..a9")',
         '    exp = {}\n'
         '    for k, g in [("A", gA), ("B", gB)]:   # stage-3 B1: counts of the mirror table (the 2026-09 REPORT values are not asserted)\n'
         '        exp[k] = dict(wq=cnt(g, "wilcox_q"), mq=cnt(g, "lmm_q_wald"), tq=cnt(g, "lmm_q_t6"), lq=cnt(g, "limma_q"), wn=cnt(g, "wilcox_p"), mn=cnt(g, "lmm_p_wald"), ln=cnt(g, "limma_p"))\n'
         '        ck.eq(f"regulon q recomputed, contrast {k}", bool(np.allclose(bh(g.wilcox_p.values), g.wilcox_q.values, rtol=1e-4)), True, src="LC/G11a_regulon_cellwise_all.tsv")',
         1, "regulon counts of the mirror"),
        ('    av = tuple(int((g.lmm_var_animal < 1e-6 * g.lmm_var_resid).sum()) for g in (gA, gB)); ck.eq("regulons with animal variance near 0", av, (22, 24), src="LC/REPORT.md")',
         '    av = tuple(int((g.lmm_var_animal < 1e-6 * g.lmm_var_resid).sum()) for g in (gA, gB))', 1, "count of the mirror"),
        ('(int(gA.n_nuclei_mdx23.iloc[0]), int(gA.n_nuclei_comp.iloc[0]), int(gB.n_nuclei_comp.iloc[0])), (1095, 906, 1481), src="LC/G11a_regulon_cellwise_all.tsv")', '(int(gA.n_nuclei_mdx23.iloc[0]), int(gA.n_nuclei_comp.iloc[0]), int(gB.n_nuclei_comp.iloc[0])), (NC["pn_mdx23"], NC["pn_mdx52"], NC["pn_WT"]), src="dr_manifest.json")', 1, "nuclei of the mirror"),
        ('    lc_s = open(f"{LC}/analysis_lc_regulon_cellwise.py").read()', '    lc_s = open(DR.script("07_communication_regulons/cellwise_primary_LC/analysis_lc_regulon_cellwise.py")).read()', 1, "script text from the retargeted copy"),
        ('    lcrep = open(f"{LC}/REPORT.md").read()\n    ck.eq("limma re-implementation check and optimizer statement in REPORT", all(x in lcrep for x in ["max abs diff logFC 1.2e-16, p 7.3e-15", "lbfgs, Powell and Nelder-Mead"]), True, src="LC/REPORT.md")',
         '    LIMD = float(np.max(np.abs(gA.limma_p - gA.limma_stored_p)))   # stage-3 B1: re-implementation check on the mirror table (the mirror has no REPORT.md)',
         1, "re-implementation check computed from the table"),
        ('"AUCell values of the 192 regulons in the 3,482 PN_L6_Htr2c nuclei (4 animals per genotype),', '"AUCell values of the 192 regulons in the " + f"{NC[\'pn\']:,} PN_L6_Htr2c nuclei (4 animals per genotype; AUCell with seed 20261020 on the nuclei retained after doublet removal),', 1, "nuclei of the mirror"),
        ('as a Python re-implementation (for mdx23 vs mdx52 it reproduces the stored limma output, largest absolute difference in p 7.3e-15)",', 'as a Python re-implementation (for mdx23 vs mdx52 it reproduces the stored limma output, largest absolute difference in p " + f"{LIMD:.1e})",', 1, "value of the mirror"),
        ('mixed model Wald {exp[\'A\'][\'mq\']} (Elk3),', 'mixed model Wald {exp[\'A\'][\'mq\']} ({\', \'.join(r[:-3] for r in gA.regulon[gA.lmm_q_wald < 0.05]) or \'none\'}),', 1, "regulon of the mirror"),
        ('    ck.eq("candidate13 flags", int(ov.candidate13.sum()), 13, src="LC/G11b_target_overlap_all192.tsv")', '    NCAND = int(ov.candidate13.sum()); ck.eq("candidate flags = limma p<0.05 regulons of the mirror", NCAND, int((gA.limma_p < 0.05).sum()), src="LC/G11b_target_overlap_all192.tsv")', 1, "candidates of the mirror"),
        ('    ck.eq("regulons with at least one target in the 136", (int((ov.overlap_136 > 0).sum()), int((cnd.overlap_136 > 0).sum())), (57, 9), src="LC/REPORT.md LC-b8")\n'
         '    ck.eq("q192<0.05, population A", sorted(ov.TF[ov.popA_q192 < 0.05]), ["Thrb"], src="LC/REPORT.md LC-b9")\n'
         '    ck.eq("q192<0.05, population B", sorted(ov.TF[ov.popB_q192 < 0.05]), ["Klf7", "Thrb", "Zfp148"], src="LC/REPORT.md LC-b9")\n'
         '    ck.eq("q13<0.05 among the candidates (A and B)", (sorted(cnd.TF[cnd.popA_q13 < 0.05]), sorted(cnd.TF[cnd.popB_q13 < 0.05])), (["Hivep2", "Klf7", "Zfp148"], ["Hivep2", "Klf7", "Zfp148"]), src="LC/REPORT.md LC-b8")\n'
         '    th = ov[ov.TF == "Thrb"].iloc[0]\n'
         '    ck.eq("Thrb overlap", (int(th.popA_k), int(th.popA_K), round(th.popA_p, 9)), (30, 689, round(8.0e-8, 9)) if False else (30, 689, round(th.popA_p, 9)), src="LC/REPORT.md LC-b9")\n'
         '    ck.eq("Thrb p (2 digits)", float(f"{th.popA_p:.1e}"), 8.0e-8, src="LC/REPORT.md LC-b9")\n'
         '    ck.eq("TFs in the 136", sorted(ov.TF[ov.tf_in_136]), ["Egr3", "Hivep2", "Mllt10", "Smad3", "Thrb"], src="LC/REPORT.md LC-b1")',
         '    LOGB = open(f"{LC}/G11b_log.txt").read()   # stage-3 B1: the log of the mirror run (M12b) instead of the 2026-09 REPORT\n'
         '    QA = sorted(ov.TF[ov.popA_q192 < 0.05]); QB = sorted(ov.TF[ov.popB_q192 < 0.05]); QA13 = sorted(cnd.TF[cnd.popA_q13 < 0.05]); QB13 = sorted(cnd.TF[cnd.popB_q13 < 0.05])\n'
         '    ck.eq("q192<0.05 lists equal the G11b log", (f"q192<0.05 n={len(QA)} ({\', \'.join(QA)})" in LOGB, f"q192<0.05 n={len(QB)} ({\', \'.join(QB)})" in LOGB), (True, True), src="LC/G11b_log.txt")\n'
         '    TOPA = ov.sort_values("popA_p").iloc[0]\n'
         '    TFIN = sorted(ov.TF[ov.tf_in_136])',
         1, "regulon overlap values of the mirror"),
        ('    ck.eq("size of the two populations in the REPORT text", all(s in lcrep for s in ["3,176 (136 genes inside: 56)", "7,687 (136 inside: 136"]), True, src="LC/REPORT.md")\n', '', 1, "the mirror has no REPORT.md"),
        ('    lo_s = open(f"{LC}/analysis_lc_target_overlap.py").read()', '    lo_s = open(DR.script("figures/M12b_analysis_lc_target_overlap.py")).read()', 1, "script text of the mirror step M12b"),
        ('        Analysis="Overlap of SCENIC regulon targets with the 136-gene signature (TF gene removed)",', '        Analysis=f"Overlap of SCENIC regulon targets with the {NC[\'cw\']}-gene signature (TF gene removed)",', 1, "signature size"),
        ('"Population A: the 3,176 genes targeted by any of the 192 regulons (56 of the 136 genes inside). Population B: the 7,687 expressed genes (pseudo-bulk baseMean ≥ 5; all 136 genes inside)",',
         'f"Population A: the {int(ov.popA_N.max()):,} genes targeted by any of the 192 regulons. Population B: the {int(ov.popB_N.max()):,} expressed genes (pseudo-bulk baseMean ≥ 5)",', 1, "populations of the mirror"),
        ('           "Input gene set or ranking": "136-gene cell-wise signature (113 lower and 23 higher in mdx52); regulons of the 192, with the 13 nominal candidates of the animal-level limma marked",',
         '           "Input gene set or ranking": f"{NC[\'cw\']}-gene cell-wise signature ({NC[\'cw_down\']} lower and {NC[\'cw_up\']} higher in mdx52); regulons of the 192, with the {NCAND} nominal candidates of the animal-level limma marked",', 1, "values of the mirror"),
        ('           "Tested universe and counts": f"192 regulons in each population; {int((ov.overlap_136 > 0).sum())} regulons have at least one target in the 136, including {int((cnd.overlap_136 > 0).sum())} of the 13 candidates. Transcription factors that are themselves among the 136: Egr3, Hivep2, Mllt10, Smad3, and Thrb. "\n'
         '                                         "q<0.05 over the 192 regulons: Thrb in population A (30 of 689 targets); Thrb, Klf7, and Zfp148 in population B. q<0.05 within the 13 candidates: Klf7, Hivep2, and Zfp148 in both populations. The 13 candidates were selected on the same animals, so the p values are post hoc",',
         '           "Tested universe and counts": f"192 regulons in each population; {int((ov.overlap_136 > 0).sum())} regulons have at least one target in the {NC[\'cw\']}, including {int((cnd.overlap_136 > 0).sum())} of the {NCAND} candidates. Transcription factors that are themselves among the {NC[\'cw\']}: {\', \'.join(TFIN) or \'none\'}. "\n'
         '                                         f"q<0.05 over the 192 regulons: {\', \'.join(QA) or \'none\'} in population A; {\', \'.join(QB) or \'none\'} in population B. q<0.05 within the {NCAND} candidates: {\', \'.join(QA13) or \'none\'} (population A) and {\', \'.join(QB13) or \'none\'} (population B). The candidates were selected on the same animals, so the p values are post hoc",',
         1, "values of the mirror"),
        ('import sd4_f2   # 2026-10-06 (F2, A-a): rows MAGMA and scDRS over three GWAS', 'import sd4_dr_7   # stage-3 B1: MAGMA and scDRS rows from the rerun steps T02 and T03 (sd4_f2 reads the 2026-10-05 runs)', 1, "polygenic rows of the rerun"),
        ('    F2ROWS = sd4_f2.row12(ck, old)', '    F2ROWS = sd4_dr_7.row12(ck)', 1, "polygenic rows of the rerun"),
        ('    src += [sd4_f2.F.SRC_JSON, sd4_f2.F.CTRL_SUMMARY, sd4_f2.F.MHC_LIST, sd4_f2.S_CTRLB, sd4_f2.S_RES]', '    src += [os.path.join(DR.MIRROR, "_fetched", "T03", "T03_summary.json"), os.path.join(DR.MIRROR, "_fetched", "T02", "T02_summary.json")]', 1, "sources of the rerun"),
        ('    TITLE12 = sd4_f2.dry_title(TITLE12)', '    pass', 1, "no dry-run mode in the rerun"),
        ('"Adjustment": "Benjamini–Hochberg over all 192 regulons (q192) and over the 13 candidates (q13), separately for each population"})',
         '"Adjustment": f"Benjamini–Hochberg over all 192 regulons (q192) and over the {NCAND} candidates (q13), separately for each population"})', 1, "candidates of the mirror"),
        # carried rows: replaced by sd4_dr_12
        ('    S_EDG = f"{A}/2026-06-19_additional_9_analyses/passA/A1_edgeR_QLF_mdx23_vs_mdx52.csv"', '    S_EDG = f"{A}/2026-06-19_additional_9_analyses/passA/A1_edgeR_QLF_mdx23_vs_mdx52.csv"   # 12 animals, counts (L04 of the rerun)', 1, "comment"),
        ('    e = pd.read_csv(S_EDG); sig = e[(e.FDR < 0.05) & (e.logFC.abs() > 0.25)]\n'
         '    nb = pd.read_csv(S_NEB); conv = nb[nb.convergence > -20]; fg = pd.read_csv(S_FGS)\n'
         '    r_e = V["edgeR-QLF"]; r_n = V["NEBULA"]; r_g = V["Ranked-list GSEA"]\n'
         '    ck.eq("edgeR: genes tested and significant", (len(e), sorted(sig.gene)), (6702, ["Maml3", "Nr4a1", "Nr4a3", "Pamr1", "Rassf3"]), src="passA/A1_edgeR_QLF_mdx23_vs_mdx52.csv")\n'
         '    ck.eq("edgeR: counts in the carried text", getattr(r_e, "_5").startswith("6,702 genes tested") and "5 genes at FDR<0.05" in getattr(r_e, "_5"), True, src="passA/A1_edgeR_QLF_mdx23_vs_mdx52.csv")\n'
         '    ck.eq("NEBULA: genes, failed, converged, minimum q", (len(nb), int((nb.convergence <= -20).sum()), len(conv), round(float(bh(conv.p_mdx52.values).min()), 2)), (9089, 4783, 4306, 0.71), src="passA/A2_NEBULA_mdx23_vs_mdx52.csv")\n'
         '    ck.eq("NEBULA: counts in the carried text", all(s in getattr(r_n, "_5") for s in ["9,089 genes", "4,783 genes (52.6%)", "4,306 converged", "minimum q 0.71"]), True, src="passA/A2_NEBULA_mdx23_vs_mdx52.csv")\n'
         '    ck.eq("fgsea: sets, significant, smallest padj", (len(fg), int((fg.padj < 0.05).sum()), round(float(fg.padj.min()), 2)), (2358, 0, 0.63), src="passA/A3_fgsea_GOBP_mouse.csv")\n'
         '    ck.eq("fgsea: counts in the carried text", all(s in getattr(r_g, "_5") for s in ["2,358", "smallest padj 0.63"]), True, src="passA/A3_fgsea_GOBP_mouse.csv")',
         '    DRR = sd4_dr_12.rows(ck, old)   # stage-3 B1: rows built from the mirror (12-animal edgeR, NEBULA and fgsea; downstream rows; doublet-rerun rows)',
         1, "the carried v3 rows hold the 2026-09 values; their replacements are built from the mirror in sd4_dr_12"),
        ('    rows = [row_cw, row_mm, row_lo,\n'
         '            carried("edgeR-QLF", ROLE_A), carried("NEBULA", ROLE_R), carried("Ranked-list GSEA", ROLE_A),\n'
         '            row_ct,\n'
         '            carried("Hypergeometric overlap of the cell-wise signature", ROLE_D), carried("Expression-matched null of the cell-wise signature", ROLE_D),\n'
         '            row_st,\n'
         '            carried("Cross-disorder directional concordance", ROLE_D), {**F2ROWS["MAGMA competitive gene-set test"], "Role": ROLE_D}, {**F2ROWS["scDRS"], "Role": ROLE_D}, carried("CellChat", ROLE_D), carried("SCENIC", ROLE_D, fig="Figure 7B, Figure 7D"),\n'
         '            row_rn, row_ro, sd4_g.row_deseq2(ck)]',
         '    rows = [row_cw, row_mm, row_lo,\n'
         '            DRR["edgeR-QLF"], DRR["NEBULA"], DRR["Ranked-list GSEA"],\n'
         '            row_ct,\n'
         '            DRR["Hypergeometric overlap of the cell-wise signature"], DRR["Expression-matched null of the cell-wise signature"],\n'
         '            row_st,\n'
         '            DRR["Cross-disorder directional concordance"], {**F2ROWS["MAGMA competitive gene-set test"], "Role": ROLE_D}, {**F2ROWS["scDRS"], "Role": ROLE_D}, DRR["CellChat"], DRR["SCENIC"],\n'
         '            row_rn, row_ro, sd4_g.row_deseq2(ck)] + DRR["_new"]',
         1, "rows of the mirror and the doublet-rerun rows"),
        ('    OVERRIDES = {("SCENIC", "Figure"), ("NEBULA", "Tested universe and counts")}\n'
         '    for r in rows:\n'
         '        if r["Analysis"] == "NEBULA":\n'
         '            assert r["Tested universe and counts"].startswith("9,089 genes, 2,001 nuclei"), r["Tested universe and counts"][:60]\n'
         '            r["Tested universe and counts"] = r["Tested universe and counts"].replace("9,089 genes, 2,001 nuclei", "9,089 genes (those detected in at least 1% of the nuclei), 2,001 nuclei", 1)\n'
         '    rows += extra_parameter_rows()',
         '    rows += sd4_dr_12.cc2_rows(extra_parameter_rows(), ck)   # CC2 rows; the rows on the earlier object rewritten for the rerun',
         1, "the NEBULA override of the 2026-09 row is obsolete; CC2 rows pass through the rerun overrides"),
        ('    ck.eq("18 base rows", n_base, 18, src="this table")\n'
         '    # carried rows are the v3 cells (except Role, and the Figure/other cells that were not touched)\n'
         '    for name in ["edgeR-QLF", "NEBULA", "Ranked-list GSEA", "Hypergeometric overlap of the cell-wise signature", "Expression-matched null of the cell-wise signature", "Cross-disorder directional concordance",\n'
         '                 "CellChat", "SCENIC"]:   # MAGMA and scDRS are rewritten since 2026-10-06 (sd4_f2.row12 checks them)\n'
         '        for c in cols3[1:]:\n'
         '            if (name, c) in OVERRIDES:\n'
         '                continue\n'
         '            ck.eq(f"carried v3 cell {name} / {c}", df[df.Analysis == name].iloc[0][c], old[old.Analysis == name].iloc[0][c], src="v3 Supplementary_Data_12.xlsx")',
         '    ck.eq("18 base rows plus the doublet-rerun rows", n_base, 18 + len(DRR["_new"]), src="this table")',
         1, "carried v3 cells are no longer copied"),
        ('    ck.eq("cell-wise independence statement in each cell-wise row", [("treat nuclei as independent" in df.iloc[i]["Tested universe and counts"]) for i in (0, 2, 6, 15)], [True] * 4, src="this table")',
         '    ck.eq("cell-wise independence statement in each cell-wise row", [("treat nuclei as independent" in df[df.Analysis.str.startswith(a)].iloc[0]["Tested universe and counts"]) for a in ("Cell-wise Wilcoxon", "Leave-one-animal-out", "Class-level test on the cell-wise", "Nucleus-level test of SCENIC")], [True] * 4, src="this table")',
         1, "rows found by name (row positions changed)"),
        ('    sheet = dict(name="Parameters", df=df,', '    sheet = dict(name="Parameters", df=df,', 1, "unchanged anchor"),
        ('    ent = finish(12, TITLE12, [sheet],', '    ent = finish(12, TITLE12, [sheet] + sd4_dr_12.extra_sheets(ck),', 1, "sheet AUCell seeds (decision D1; since the wording pass of 2026-10-22 the only extra sheet)"),
        ('"The tested universes and adjustments of edgeR-QLF, NEBULA, ranked-list GSEA, the cross-disorder concordance and SCENIC were read from the output files of those analyses (6,702 genes for edgeR-QLF, 9,089 genes for NEBULA of which 4,306 converged, 2,358 gene sets for GSEA, 136 signature genes for the concordance).",',
         'sd4_dr_12.NOTE_UNIVERSES,', 1, "note with the values of the mirror"),
        ('"The rows added in this version (mixed models, leave-one-animal-out, class-level test, STRING null, and the two regulon rows) take their conditions from the scripts and reports of the cell-wise analysis and were checked against its output tables. The animal-level pseudo-bulk DESeq2 row takes its design from the Methods text and its counts from the three DESeq2 tables; the script that wrote those tables is not in the project."]',
         '"The rows of the cell-wise analysis (mixed models, leave-one-animal-out, class-level test, STRING null, and the two regulon rows) take their conditions from the analysis scripts and were checked against their output tables. The animal-level pseudo-bulk DESeq2 row takes its counts from the three DESeq2 tables."]', 1, "notes of the mirror (wording pass 2026-10-22: no rerun wording, no note on the superseded eight-animal runs)"),
        # stage 3 (2026-10-22, stage3_supp_data_final.md): the notes of the sheets AUCell seeds and Rerun comparison (seed ranges, the
        # source of the earlier values) went only to the manifest (finish() writes the global notes to the README); sd4_dr_12 collects
        # them in README_NOTES while extra_sheets() runs, which is before the notes argument is evaluated
        ('                 notes, ck, pts, extra=dict(from_manuscript_text=from_ms, legend_values_replaced=e3.get("legend_values_replaced", [])))',
         '                 notes + sd4_dr_12.README_NOTES, ck, pts, extra=dict(from_manuscript_text=from_ms, legend_values_replaced=e3.get("legend_values_replaced", [])))',
         1, "stage 3: the notes of the AUCell seeds and Rerun comparison sheets in the README (named by sheet), not only in the manifest"),
    ]
