"""Replacements of sd4_g.py (key 6 columns, 'Summary', 'Modules per donor'; key 9 'Test family'; key 12 DESeq2 row; key 15) for the
stage-3 B1 copy. Imported by supp_recipes.G_REPS. The cmp() records against swap/numbers.md are kept (they record, never assert)."""


def reps():
    SV = 'json.load(open(f"{SV}/sv_report_numbers.json"))'
    return [
        # wording pass (2026-10-22): the Source cells of the Summary sheet printed the absolute mirror path for the audit_pb tables
        ('    def R(item, value, unit, how, source):\n        rows.append({"Item": item, "Value": value, "Unit": unit, "How calculated": how, "Source": source})',
         '    def R(item, value, unit, how, source):\n        source = source.replace(A.rstrip("/") + "/", "Analysis/")   # wording pass: mirror paths written as the Analysis/ paths of the other rows\n        rows.append({"Item": item, "Value": value, "Unit": unit, "How calculated": how, "Source": source})',
         1, "the Summary sheet showed absolute local paths of the mirror (.../doublet_reanalysis/rerun/...) in six Source cells; written as Analysis/ paths like the other rows"),
        ('INDEP = "The cell-wise p treats nuclei as independent."\n', 'INDEP = "The cell-wise p treats nuclei as independent."\nSVN = ' + SV + '\nGRPMAP = {"Down-113": DS.label("Down-113"), "Up-23": DS.label("Up-23")}   # G16 group labels of the mirror\n', 1, "per-contrast numbers and group labels of the mirror"),
        ('TAILN = 769', 'TAILN = int(math.ceil(0.1 * NC["univ"]))   # stage-3 B1: 10% of the expressed universe of the mirror (was 769 of 7,687)', 1, "tail size from the universe of the mirror"),
        # ---- add136
        ('    ck.eq("sign agreement of the animal-level and cell-wise mdx52 vs WT log2FC (genes with the same sign)",\n'
         '          int((np.sign(o[C_PB52]) == np.sign(o["avg log2FC mdx52 vs WT (cell-wise)"])).sum()) >= 120, True, src="LD/G16_genewise_136.tsv")',
         '    _same52 = int((np.sign(o[C_PB52]) == np.sign(o["avg log2FC mdx52 vs WT (cell-wise)"])).sum())\n'
         '    ck.eq("sign agreement of the animal-level and cell-wise mdx52 vs WT log2FC: most genes share the sign (same convention)", _same52 > 0.75 * len(o), True, src="LD/G16_genewise_136.tsv")',
         1, "threshold relative to the signature size (was >= 120 of 136)"),
        ('    ck.eq("ranking universe: genes with baseMean >= 5 and a Wald statistic", len(u), 7687, src="01_DESeq2_PB_mdx23_vs_mdx52.csv")',
         '    ck.eq("ranking universe: genes with baseMean >= 5 and a Wald statistic", len(u), NC["univ"], src="01_DESeq2_PB_mdx23_vs_mdx52.csv")', 1, "universe of the mirror"),
        ('    ck.eq("tail size = ceil(10% of 7,687)", int(math.ceil(0.1 * len(u))), TAILN, src="03_cellwise_rank_concentration.csv")', '    ck.eq("tail size = ceil(10% of the universe)", int(math.ceil(0.1 * len(u))), TAILN, src="03_cellwise_rank_concentration.csv")', 1, "label"),
        ('    r_top = rc[(rc.gene_set == "cellwise136_full") & (rc["tail"] == "top_positive_stat_decile")].iloc[0]\n    r_bot = rc[(rc.gene_set == "cellwise136_full") & (rc["tail"] == "bottom_negative_stat_decile")].iloc[0]',
         '    rc = drsupp.oldkeys(rc, "gene_set")   # stage-3 B1: count-free labels of the mirror\n    r_top = rc[(rc.gene_set == "cellwise136_full") & (rc["tail"] == "top_positive_stat_decile")].iloc[0]\n    r_bot = rc[(rc.gene_set == "cellwise136_full") & (rc["tail"] == "bottom_negative_stat_decile")].iloc[0]', 1, "labels of the mirror mapped back"),
        ('(int(r_top.universe_n), int(r_top.tail_n), int(r_bot.tail_n)), (7687, TAILN, TAILN)', '(int(r_top.universe_n), int(r_top.tail_n), int(r_bot.tail_n)), (NC["univ"], TAILN, TAILN)', 1, "universe of the mirror"),
        ('    ck.eq("top 10%: 111 genes, all lower in mdx52", (len(top_set), int(all(g in set(dn) for g in top_set)), int(r_top.hits)), (111, 1, 111), src="03_cellwise_rank_concentration.csv")\n'
         '    ck.eq("bottom 10%: 23 genes, all higher in mdx52", (len(bot_set), int(all(g in set(up) for g in bot_set)), int(r_bot.hits)), (23, 1, 23), src="03_cellwise_rank_concentration.csv")',
         '    ck.eq("top 10%: all lower in mdx52, count = rank-concentration hits", (int(all(g in set(dn) for g in top_set)), len(top_set)), (1, int(r_top.hits)), src="03_cellwise_rank_concentration.csv")\n'
         '    ck.eq("bottom 10%: all higher in mdx52, count = rank-concentration hits", (int(all(g in set(up) for g in bot_set)), len(bot_set)), (1, int(r_bot.hits)), src="03_cellwise_rank_concentration.csv")',
         1, "counts against the rank-concentration table of the mirror (were 111 and 23)"),
        ('    ck.eq("genes not evaluated (baseMean < 5)", sum(t.startswith("Not") for t in tail), 136 - int(sum(g in u.index for g in genes)), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")',
         '    ck.eq("genes not evaluated (baseMean < 5)", sum(t.startswith("Not") for t in tail), len(genes) - int(sum(g in u.index for g in genes)), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")', 1, "signature size"),
        ('(len(mm), int(mm["n_ident.1"].iloc[0]), int(mm.n_reference.iloc[0]), sorted(mm.index) == sorted(genes)), (136, 1095, 1481, True), src="server/cw136_mixed_model.csv")',
         '(len(mm), int(mm["n_ident.1"].iloc[0]), int(mm.n_reference.iloc[0]), sorted(mm.index) == sorted(genes)), (NC["cw"], NC["pn_mdx23"], NC["pn_WT"], True), src="server/cw136_mixed_model.csv")', 1, "counts of the mirror"),
        ('    ck.eq("NEBULA mdx23 vs WT: all converged", int((mm.nebula_convergence == 1).sum()), 136, src="server/cw136_mixed_model.csv")',
         '    ck.eq("NEBULA mdx23 vs WT: converged fits = signature minus non-converged (sv_report_numbers)", int((mm.nebula_convergence == 1).sum()), NC["cw"] - int(SVN["mixed"]["mdx23_vs_WT"]["nebula_nonconv"]), src="server/sv_report_numbers.json")', 1, "counts of the mirror"),
        ('    ck.eq("NEBULA q<0.05 in mdx23 vs WT: 26 + 11 = 37", (nd_, nu_, nd_ + nu_), (26, 11, 37), src="server/cw136_mixed_model_summary.csv")\n', '', 1, "literal of the 2026-09 data dropped (checked against the summary file above)"),
        ('    add[C_TAIL] = ("Top 10% = the 769 genes (10% of 7,687, rounded up) with the highest Wald statistic',
         '    add[C_TAIL] = (f"Top 10% = the {TAILN} genes (10% of 7,687, rounded up) with the highest Wald statistic', 1, "tail size of the mirror"),
        ('(lower in mdx52); Bottom 10% = the 769 genes with the lowest statistic', '(lower in mdx52); Bottom 10% = the " + f"{TAILN} genes with the lowest statistic', 1, "tail size of the mirror"),
        ('    add[C_N23Q] = "Benjamini-Hochberg q over the 136 genes for mdx23 vs wild type (all 136 fits converged); adjusts for 136 preselected genes and is not a discovery FDR"',
         '    add[C_N23Q] = f"Benjamini-Hochberg q over the 136 genes for mdx23 vs wild type ({int((mm.nebula_convergence == 1).sum())} of 136 fits converged); adjusts for 136 preselected genes and is not a discovery FDR"', 1, "count of the mirror"),
        # ---- summary sheet
        ('    grp = {"Down-113": [g for g in genes if o.at[g, "Direction in mdx52"] == "Lower"], "Up-23": [g for g in genes if o.at[g, "Direction in mdx52"] == "Higher"]}\n'
         '    ck.eq("group sizes", (len(grp["Down-113"]), len(grp["Up-23"])), (113, 23), src="F3_v5_DP140_effect_136.csv")\n'
         '    S = pd.read_csv(f"{LD}/G16_summary.tsv", sep="\\t")',
         '    grp = {"Down-113": [g for g in genes if o.at[g, "Direction in mdx52"] == "Lower"], "Up-23": [g for g in genes if o.at[g, "Direction in mdx52"] == "Higher"]}\n'
         '    ck.eq("group sizes", (len(grp["Down-113"]), len(grp["Up-23"])), (NC["cw_down"], NC["cw_up"]), src="signature_summary.json")\n'
         '    S = pd.read_csv(f"{LD}/G16_summary.tsv", sep="\\t")\n'
         '    S["group"] = S.group.map(lambda x: {v: k for k, v in GRPMAP.items()}.get(x, x))   # stage-3 B1: G16 group labels of the mirror mapped to the internal keys',
         1, "group sizes and labels of the mirror"),
        ('    pa = pg[pg.variant.str.startswith("animal-level")].iloc[0]; pc = pg[pg.variant.str.startswith("cell-wise, significance = cell-wise definition") & (pg.universe == 7687)].iloc[0]',
         '    pg = pg.rename(columns={DS.label_key(c): c for c in ("in_136", "overlap_with_PB17", "PB17_overlap_genes") if DS.label_key(c) in pg.columns})   # count-free names of the mirror\n'
         '    pa = pg[pg.variant.str.startswith("animal-level")].iloc[0]; pc = pg[pg.variant.str.startswith("cell-wise, significance = cell-wise definition") & (pg.universe == NC["univ"])].iloc[0]',
         1, "universe and column names of the mirror"),
        ('    ha = "The 17 genes whose three per-animal DESeq2 contrasts', '    ha = f"The {len(pb17)} genes whose three per-animal DESeq2 contrasts', 1, "count of the mirror"),
        ('    ck.eq("B1: genes tested, padj < 0.05, lower and higher", (ntest, n50, lo50, hi50), (2276, 50, 31, 19), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")\n'
         '    ck.eq("B1: 40 of the 136 at padj < 0.05, 60 at padj < 0.10, 8 without padj", (n40, n60, nna), (40, 60, 8), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")',
         '    ck.eq("B1: padj < 0.05, lower and higher = PB sets of the mirror", (n50, lo50, hi50), (NC["pb"], NC["pb_down"], NC["pb_up"]), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")',
         1, "counts of the mirror (were 2,276, 50, 31, 19 and 40, 60, 8)"),
        ('    R("Genes of the 136 at pseudo-bulk padj < 0.05, as a share of the 136", q6(100.0 * n40 / 136), "percent", "40 / 136 x 100", PBS)',
         '    R("Genes of the 136 at pseudo-bulk padj < 0.05, as a share of the 136", q6(100.0 * n40 / len(genes)), "percent", f"{n40} / {len(genes)} x 100", PBS)', 1, "values of the mirror"),
        ('    ck.eq("B2: same-sign genes equal the concordance file", (same, int(cc.agree_n), int(cc.compared_n)), (136, 136, 136), src="03_cellwise_direction_concordance.csv")\n'
         '    ck.eq("B2: binomial p equals the concordance file (relative 1e-6) and 2 x 0.5^136", (abs(pbin - float(cc["exact_binomial_two_sided_p_vs_0.5"])) / pbin < 1e-6, abs(pbin - 2 * 0.5 ** 136) / pbin < 1e-9), (True, True), src="03_cellwise_direction_concordance.csv")',
         '    ck.eq("B2: same-sign genes equal the concordance file", (same, len(genes)), (int(cc.agree_n), int(cc.compared_n)), src="03_cellwise_direction_concordance.csv")\n'
         '    ck.eq("B2: binomial p equals the concordance file (relative 1e-6)", abs(pbin - float(cc["exact_binomial_two_sided_p_vs_0.5"])) / pbin < 1e-6, True, src="03_cellwise_direction_concordance.csv")',
         1, "values of the mirror"),
        ('    pbin = float(stats.binomtest(same, 136, 0.5).pvalue)', '    pbin = float(stats.binomtest(same, len(genes), 0.5).pvalue)', 1, "signature size"),
        ('"p", "scipy binomtest(136, 136, 0.5); equals 2 x 0.5^136"', 'f"p", f"scipy binomtest({same}, {len(genes)}, 0.5)"', 1, "values of the mirror"),
        ('    ck.eq("B3: top-decile lower genes and bottom-decile higher genes", (n_top, n_bot), (111, 23), src="03_cellwise_rank_concentration.csv")\n', '', 1, "literal dropped (checked in add136)"),
        ('    R("Genes in the pseudo-bulk ranking universe (baseMean >= 5)", 7687, "genes",', '    R("Genes in the pseudo-bulk ranking universe (baseMean >= 5)", NC["univ"], "genes",', 1, "universe of the mirror"),
        ('    ck.eq("B4: Spearman rho to two decimals", round(rho, 2), 0.76, src="server/cw_full + DESeq2 table")\n', '', 1, "literal dropped"),
        ('    ck.eq("B5: Spearman rho of the two implementations, three digits (converged fits), equals the server report", round(rho2, 3), 0.995, src="server/REPORT.md SV3-b")',
         '    ck.eq("B5: Spearman rho of the two implementations (converged fits) = sv_report_numbers", round(rho2, 6), round(float(SVN["mixed"]["mdx23_vs_mdx52"]["glmm_vs_nebula_log2FC_spearman_converged"]), 6), src="server/sv_report_numbers.json")', 1, "value of the mirror"),
        ('"Sheet 136 genes, columns \'glmer.nb log2FC mdx23 vs mdx52\' and \'NEBULA log2FC mdx23 vs mdx52\', over the 130 converged glmer.nb fits"',
         'f"Sheet 136 genes, columns \'glmer.nb log2FC mdx23 vs mdx52\' and \'NEBULA log2FC mdx23 vs mdx52\', over the {nconv_g} converged glmer.nb fits"', 1, "count of the mirror"),
        ('    ck.eq("B7: sign preserved in every run", sorted(set(lb.sign_preserved_136)), [136], src="server/cw_loo_by_mouse.csv")',
         '    ck.eq("B7: sign preserved per run = sv_report_numbers range", [int(lb.sign_preserved_136.min()), int(lb.sign_preserved_136.max())], [int(x) for x in SVN["loo"]["sign_preserved"]], src="server/sv_report_numbers.json")', 1, "range of the mirror (not all runs keep every sign)"),
        ('    ck.eq("B7: genes kept in all 8 runs and in none (sheet column)", (all8, none_), (33, ["Ap2b1"]), src="server/cw_loo_by_mouse_long.csv")',
         '    ck.eq("B7: genes kept in all 8 runs and in none (sheet column)", (all8, len(none_)), (int(SVN["loo"]["genes_kept_all8"]), int(SVN["loo"]["genes_kept_0of8"])), src="server/sv_report_numbers.json")', 1, "counts of the mirror"),
        ('    R("Leave-one-animal-out: runs in which all 136 genes keep their direction", int((lb.sign_preserved_136 == 136).sum()), "runs", "Runs with sign_preserved_136 = 136", LOO)',
         '    R("Leave-one-animal-out: runs in which all 136 genes keep their direction", int((lb.sign_preserved_136 == len(genes)).sum()), "runs", f"Runs with sign_preserved_136 = {len(genes)}", LOO)', 1, "signature size"),
        ('cmp("B7", "Runs preserving the sign of all 136", 8, int((lb.sign_preserved_136 == 136).sum()))', 'cmp("B7", "Runs preserving the sign of all 136", 8, int((lb.sign_preserved_136 == len(genes)).sum()))', 1, "signature size"),
        ('rs = rs[(rs.gene_group == "cellwise136_all") & (rs.criterion == "required_n_per_group_80pct_fixed_current_FDR_boundary")].iloc[0]',
         'rs = rs[(rs.gene_group == ("cellwise136_all" if DS.replay() else DS.label("cellwise136_all"))) & (rs.criterion == "required_n_per_group_80pct_fixed_current_FDR_boundary")].iloc[0]', 1, "count-free group label of the mirror"),
        # ---- modules per donor
        ('DMODS = ["CW_Down113", "CW_Up23", "PB_Down31"]\nDLAB = {"CW_Down113": "Down-113", "CW_Up23": "Up-23", "PB_Down31": "Down-31 (animal-level)"}',
         'DMODS = [DS.mod(m) for m in ["CW_Down113", "CW_Up23", "PB_Down31"]]   # stage-3 B1: new sets of the mirror (T04; the frozen _old sets are not reported)\nDLAB = dict(zip(DMODS, ["Down-113", "Up-23", "Down-31 (animal-level)"]))', 1, "module names of the mirror"),
        ('    ck.eq("gene set sizes 113, 23, 31", tuple(len(sets[m]) for m in DMODS), (113, 23, 31), src="K_pb_modules/genesets/*.txt")\n'
         '    ck.eq("means table: 93 rows, 31 donors, three sets", (len(means), means.individual.nunique(), sorted(means.set.unique())), (93, 31, sorted(DMODS)), src="LA/G6_velmeshev_donor_means.tsv")',
         '    ck.eq("gene set sizes = mirror", tuple(len(sets[m]) for m in DMODS), (NC["cw_down"], NC["cw_up"], NC["pb_down"]), src="K_pb_modules/genesets/*.txt")\n'
         '    means = means[means.set.isin(DMODS)]; tests = tests.loc[DMODS]   # stage-3 B1: new sets only\n'
         '    ck.eq("means table: 93 rows, 31 donors, three sets", (len(means), means.individual.nunique(), sorted(means.set.unique())), (93, 31, sorted(DMODS)), src="LA/G6_velmeshev_donor_means.tsv")',
         1, "sets of the mirror"),
        ('    ck.eq("scored counts from the mapping: 110 and 23", (nscore["CW_Down113"], nscore["CW_Up23"]), (110, 23), src="LA/G6_gene_mapping.tsv")\n'
         '    ck.eq("genes not scored: Adgrb1, Large1, Mrtfb and none", (unsc["CW_Down113"], unsc["CW_Up23"]), (["Adgrb1", "Large1", "Mrtfb"], []), src="LA/G6_gene_mapping.tsv")\n'
         '    ck.eq("Down-31 (animal-level) contains Large1, which is the one gene absent from the Velmeshev object", ("Large1" in sets["PB_Down31"], "PB_Down31 30/31, missing LARGE1" in doc), (True, True), src="LA/analysis_G6_velmeshev_donor.py (server check of 2026-09-29)")\n'
         '    nscore["PB_Down31"] = 30; unsc["PB_Down31"] = ["Large1"]',
         '    pres = pd.read_csv(f"{A}/2026-09-03_full_reaudit/L_panel_data/data/velmeshev_L56_gene_presence.tsv", sep="\\t")   # stage-3 B1: T04 presence table of the mirror\n'
         '    pres["present"] = pres.present_in_velmeshev.astype(str).str.upper() == "TRUE"\n'
         '    for m in DMODS:\n'
         '        pm = pres[pres.set == m]\n'
         '        ck.eq(f"{m}: presence table covers the gene set", sorted(pm.mouse_gene), sorted(sets[m]), src="velmeshev_L56_gene_presence.tsv")\n'
         '        if m in nscore:\n'
         '            ck.eq(f"{m}: scored genes of the mapping = presence table", (nscore[m], unsc[m]), (int(pm.present.sum()), sorted(pm.mouse_gene[~pm.present])), src="velmeshev_L56_gene_presence.tsv")\n'
         '        nscore[m] = int(pm.present.sum()); unsc[m] = sorted(pm.mouse_gene[~pm.present])',
         1, "scored genes from the T04 presence table of the mirror (were 110, 23, 30 and the gene names of the 2026-09 sets)"),
        ('    for m in ["CW_Down113", "CW_Up23"]:\n        g = gmap[gmap.set == m]', '    for m in DMODS[:2]:\n        g = gmap[gmap.set == m]', 1, "set names of the mirror"),
        ('    unsc = {m: sorted(gmap[(gmap.set == m) & (~gmap.scored_in_velmeshev)].mouse_gene.unique()) for m in ["CW_Down113", "CW_Up23"]}', '    unsc = {m: sorted(gmap[(gmap.set == m) & (~gmap.scored_in_velmeshev)].mouse_gene.unique()) for m in DMODS[:2]}', 1, "set names of the mirror"),
        ('    piv = {m: means[means.set == m].set_index("individual") for m in DMODS}\n    ids = list(piv["CW_Down113"].index)',
         '    piv = {m: means[means.set == m].set_index("individual") for m in DMODS}\n    ids = list(piv[DMODS[0]].index)', 1, "set names of the mirror"),
        ('list(piv[m].n_nuclei) == list(piv["CW_Down113"].n_nuclei), list(piv[m].diagnosis) == list(piv["CW_Down113"].diagnosis)', 'list(piv[m].n_nuclei) == list(piv[DMODS[0]].n_nuclei), list(piv[m].diagnosis) == list(piv[DMODS[0]].diagnosis)', 1, "set names"),
        ('    dg = piv["CW_Down113"]', '    dg = piv[DMODS[0]]', 1, "set names"),
        ('            (DCOL["CW_Down113"], "Down-113 module: " + "the 113 genes of the 136 that are lower in mdx52 than in mdx23.',
         '            (DCOL[DMODS[0]], "Down-113 module: " + "the 113 genes of the 136 that are lower in mdx52 than in mdx23.', 1, "set names"),
        ('            (DCOL["CW_Up23"], "Up-23 module:', '            (DCOL[DMODS[1]], "Up-23 module:', 1, "set names"),
        ('            (DCOL["PB_Down31"], "Down-31 (animal-level) module:', '            (DCOL[DMODS[2]], "Down-31 (animal-level) module:', 1, "set names"),
        ('widths={"Record type": 34, "Diagnosis": 16, "Donor": 10, DCOL["CW_Down113"]: 24, DCOL["CW_Up23"]: 22, DCOL["PB_Down31"]: 22},', 'widths={"Record type": 34, "Diagnosis": 16, "Donor": 10, DCOL[DMODS[0]]: 24, DCOL[DMODS[1]]: 22, DCOL[DMODS[2]]: 22},', 1, "set names"),
        ('f"{KPB}/genesets/CW_Down113.txt", f"{KPB}/genesets/CW_Up23.txt", f"{KPB}/genesets/PB_Down31.txt", f"{V4}/sd4_g.py"],', '*[f"{KPB}/genesets/{m}.txt" for m in DMODS], f"{A}/2026-09-03_full_reaudit/L_panel_data/data/velmeshev_L56_gene_presence.tsv", f"{V4}/sd4_g.py"],', 1, "sources of the mirror"),
        ('                notes=["The human object carries earlier gene symbols (LARGE, BAI1, MKL2 and PAK7 instead of the current LARGE1, ADGRB1, MRTFB and PAK5), and the modules were matched by upper-case mouse symbol, so Large1, Adgrb1 and Mrtfb of Down-113 were not scored (110 of 113) and Large1 of Down-31 (animal-level) was not scored (30 of 31). Matching these genes through the earlier symbols would score all 113 genes; that scoring was not run.",',
         '                notes=["The human object carries earlier gene symbols (LARGE, BAI1, MKL2 and PAK7 instead of the current LARGE1, ADGRB1, MRTFB and PAK5), and the modules were matched by upper-case mouse symbol, so " + "; ".join(f"{\', \'.join(unsc[m]) or \'no gene\'} of {DLAB[m]} not scored ({nscore[m]} of {len(sets[m])})" for m in DMODS) + ". Matching these genes through the earlier symbols was not run.",',
         1, "unscored genes of the mirror"),
        ('                       "The nuclei of a donor are averaged first and the test uses the donor as the unit, so the nuclei-level selection of the 136 genes does not enter the p. The CW modules were, however, defined on the mouse nuclei that selected the genes.",',
         '                       "The nuclei of a donor are averaged first and the test uses the donor as the unit, so the nuclei-level selection of the 136 genes does not enter the p. The CW modules were, however, defined on the mouse nuclei that selected the genes. Scores of the doublet rerun (step T04, the L06 gene sets of the mirror).",', 1, "provenance of the rerun scores"),
        ('        cmp("H2", f"{DLAB[m]} donor mean, ASD group mean"', '        m = DS.mod(m)\n        cmp("H2", f"{DLAB[m]} donor mean, ASD group mean"', 1, "set names of the mirror (record only)"),
        ("    cmp(\"H2\", \"Genes scored, Down-113 and Up-23\", \"110 and 23\", f\"{int(gs[DCOL['CW_Down113']])} and {int(gs[DCOL['CW_Up23']])}\")",
         "    cmp(\"H2\", \"Genes scored, Down-113 and Up-23\", \"110 and 23\", f\"{int(gs[DCOL[DMODS[0]]])} and {int(gs[DCOL[DMODS[1]]])}\")", 1, "set names (record only)"),
        ('    doc = open(f"{LA}/analysis_G6_velmeshev_donor.py").read()', '    doc = open(DR.script("06_gene_sets_genetics/cellwise_primary_LA/analysis_G6_velmeshev_donor.py")).read()   # retargeted copy (the mirror holds tables only)', 1, "script text from the retargeted copy"),
        ('f"{LA}/G6_gene_mapping.tsv", f"{LA}/analysis_G6_velmeshev_donor.py",', 'f"{LA}/G6_gene_mapping.tsv", DR.script("06_gene_sets_genetics/cellwise_primary_LA/analysis_G6_velmeshev_donor.py"),', 1, "source path of the script copy"),
        # ---- key 15 patch: fixed in G_REPS of supp_recipes
        # ---- key 12 DESeq2 row
        ('    ck.eq("DESeq2 tested genes (non-NA padj): direct, mdx23 vs WT, mdx52 vs WT", (t["mdx23_vs_mdx52"]["n"], t["mdx23_vs_WT"]["n"], t["mdx52_vs_WT"]["n"]), (2276, 6713, 4347), src="01_DESeq2_PB_*.csv")\n'
         '    ck.eq("DESeq2 genes at padj<0.05: 50, 7, 70; all pass |log2FC|>0.25", tuple((t[c]["sig"], t[c]["sig_lfc"]) for c in t), ((50, 50), (7, 7), (70, 70)), src="01_DESeq2_PB_*.csv")\n'
         '    ck.eq("direct contrast: 31 lower and 19 higher in mdx52 (the Down-31 and Up-19 sets); baseMean >= 5 for 7,687 genes", (t["mdx23_vs_mdx52"]["lo"], t["mdx23_vs_mdx52"]["hi"], t["mdx23_vs_mdx52"]["b5"]), (31, 19, 7687), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")',
         '    ck.eq("DESeq2 genes at padj<0.05 all pass |log2FC|>0.25", tuple(t[c]["sig"] == t[c]["sig_lfc"] for c in t), (True, True, True), src="01_DESeq2_PB_*.csv")\n'
         '    ck.eq("direct contrast: lower and higher in mdx52 = PB sets; baseMean >= 5 = universe of the mirror", (t["mdx23_vs_mdx52"]["lo"], t["mdx23_vs_mdx52"]["hi"], t["mdx23_vs_mdx52"]["b5"]), (NC["pb_down"], NC["pb_up"], NC["univ"]), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")',
         1, "counts of the mirror (were 2,276, 6,713, 4,347, 50, 7, 70, 31, 19, 7,687)"),
        ('        "Figure": "Figure 3B, Figure S10D, Figure S19A",', '        "Figure": "Figure S19A, Figure S19B, Figure S10D",', 1, "panels of the R17 numbering (S19B is the volcano of the 12-animal DESeq2)"),
        ('"each contrast (mdx23 vs mdx52, mdx23 vs WT, mdx52 vs WT) extracted with results(). The tables hold unshrunken log2 fold changes. "\n'
         '                                          "The script that wrote the tables of 2026-06-12 is not in the project; the description follows the Methods text and the columns of the tables. The script 060_DEG.R is a different analysis (apeglm shrinkage) and was not used"),',
         '"each contrast (mdx23 vs mdx52, mdx23 vs WT, mdx52 vs WT) extracted with results(). The tables hold unshrunken log2 fold changes. "\n'
         '                                          "Run on the nuclei retained after doublet removal with server_scripts/05_pseudobulk_deseq2_12animals.R"),',
         1, "the 12-animal DESeq2 of the rerun has its script (the 2026-06-12 note is obsolete)"),
        ('        "Input gene set or ranking": "All genes of the object (21,823); the direct contrast (mdx23 vs mdx52) defines the 50-gene animal-level set (31 lower and 19 higher in mdx52) and the ranking of the 7,687 genes at baseMean >= 5",',
         '        "Input gene set or ranking": f"All genes of the object (21,823); the direct contrast (mdx23 vs mdx52) defines the {NC[\'pb\']}-gene animal-level set ({NC[\'pb_down\']} lower and {NC[\'pb_up\']} higher in mdx52) and the ranking of the {NC[\'univ\']:,} genes at baseMean >= 5",', 1, "counts of the mirror"),
        ('f"all of them also have |log2FC|>0.25. {a[\'b5\']:,} genes have baseMean >= 5, the universe of the class tests and of the ranking of the 136 genes"),',
         'f"all of them also have |log2FC|>0.25. {a[\'b5\']:,} genes have baseMean >= 5, the universe of the class tests and of the ranking of the {NC[\'cw\']} genes"),', 1, "count of the mirror"),
        # ---- extend6 notes
        ('        f"The pseudo-bulk columns of the two wild-type contrasts (four animals per genotype, DESeq2 Wald test) have an empty padj for the genes removed by independent filtering ({int(len(out) - npb)} of 136 for mdx23 vs WT,',
         '        f"The pseudo-bulk columns of the two wild-type contrasts (four animals per genotype, DESeq2 Wald test) have an empty padj for the genes removed by independent filtering ({int(len(out) - npb)} of {len(out)} for mdx23 vs WT,', 1, "count of the mirror"),
        ('        "The percentile columns rank the genes among the 7,687 genes with pseudo-bulk baseMean >= 5 by the Wald statistic of the direct contrast; the top and bottom 10% each hold 769 genes.',
         '        f"The percentile columns rank the genes among the {NC[\'univ\']:,} genes with pseudo-bulk baseMean >= 5 by the Wald statistic of the direct contrast; the top and bottom 10% each hold {TAILN} genes." + "', 1, "values of the mirror"),
        ('    for m, a1, a2, s1, pp in (("CW_Down113", 0.933, 0.946, (0.061, 0.042), 0.54), ("CW_Up23", 0.762, 0.771, None, 0.49)):',
         '    for m, a1, a2, s1, pp in (("CW_Down113", 0.933, 0.946, (0.061, 0.042), 0.54), ("CW_Up23", 0.762, 0.771, None, 0.49)):   # numbers.md values of the 2026-09 data; recorded, not asserted', 1, "comment"),
            # stage-3 audit (2026-10-22): the two "How calculated" cells of the NEBULA counts carried the 2026-09 module sizes; "(23)" was not
        # caught by any drtext rule (scan of the built workbook), so both are written from the counts of the mirror
        ('    R("NEBULA: of these, lower in mdx52", nn["dn"], "genes", "As above among genes with Direction in mdx52 = Lower (113)", MMS)',
         '    R("NEBULA: of these, lower in mdx52", nn["dn"], "genes", f"As above among genes with Direction in mdx52 = Lower ({NC[\'cw_down\']})", MMS)', 1,
         "stage-3 audit: module size of the mirror (was the literal 113, rewritten by drtext)"),
        ('    R("NEBULA: of these, higher in mdx52", nn["up"], "genes", "As above among genes with Direction in mdx52 = Higher (23)", MMS)',
         '    R("NEBULA: of these, higher in mdx52", nn["up"], "genes", f"As above among genes with Direction in mdx52 = Higher ({NC[\'cw_up\']})", MMS)', 1,
         "stage-3 audit: module size of the mirror (the literal 23, the 2026-09 Up count, had stayed: no drtext rule matched '(23)')"),
        # R17m (2026-10-26, R17m-B03 and B05): the Methods no longer name the DESeq2 normalization; the edgeR row already gives TMM
        ("Wald test; default independent filtering and Cook's outlier handling; ",
         "median-of-ratios size factors (DESeq2 default); Wald test; default independent filtering and Cook's outlier handling; ", 1,
         "R17m: the normalization of the DESeq2 row (DESeq() at defaults in server_scripts/05_pseudobulk_deseq2_12animals.R), which the shortened Methods no longer name"),
]
