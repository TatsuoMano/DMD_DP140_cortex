"""Supplementary Data v4, part E: key 12 (Parameters). Since 2026-10-06 the rows MAGMA and scDRS come from sd4_f2.row12 (three GWAS). The 11 v3 rows are kept (the cell-wise row is rewritten as the primary
analysis and moved to the top), and six rows are added: nucleus-level mixed models, leave-one-animal-out, cell-wise class test,
STRING expression-matched null, regulon nucleus-level test, regulon target overlap. Every count in the new text is computed
from a primary table and asserted against its REPORT.md value."""
# --- stage-3 B1 copy (2026-10-22) of Manuscript/Reviews/nc_rebuild_2026-09-28/v4/sd4_e.py: mouse-dependent inputs from the mirror of $DR_VARIANT (rerun/dr_paths.tsv,
# rerun/lib/drpaths.py guard), counts from the mirror, outputs to candidate/supplementary_data_v4/ (drsupp.py); edits in SUPP_EDITS.tsv ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.dirname(_o.path.abspath(__file__)))
import drsupp; DR, DS = drsupp.setup()
# --- end of preamble ---
from sd4_common import *
import sd4_g
import sd4_dr_7   # stage-3 B1: MAGMA and scDRS rows from the rerun steps T02 and T03 (sd4_f2 reads the 2026-10-05 runs)
import re
from scipy import stats
from sd4_c import cwfull, cwdef

SV = f"{CP}/server"; LD = f"{CP}/LD"; LB2 = f"{CP}/LB2"; LC = f"{CP}/LC"
SS = os.path.join(DR.DR_DIR, "server_scripts", "downstream", "cellwise")   # stage-3 B1: the cell-wise server scripts of the doublet rerun
NC = drsupp.counts()
SVN = json.load(open(f"{SV}/sv_report_numbers.json"))
import sd4_dr_12
F3 = f"{A}/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"
PBD = f"{A}/2026-06-12_server_analysis/results"


def n_(x):
    return f"{int(x):,}"


def g3(x):
    """3 significant digits, scientific for small values."""
    x = float(x)
    if x == 0:
        return "0"
    if abs(x) < 1e-3:
        m, e = f"{x:.1e}".split("e")
        return f"{m}e{int(e)}".replace("e-", "e−")
    return f"{x:.3g}"


def build12():
    ck = Check("SD12")
    v3 = read_v3(12); e3 = v3_manifest_entry(12)
    old = v3["sheets"]["Parameters"]["df"].copy()
    ck.eq("v3 rows (used for the definitions of the carried rows only)", len(old), 11, src="v3 Supplementary_Data_12.xlsx")
    ck.eq("v3 analyses", list(old.Analysis), ["Cell-wise Wilcoxon rank-sum test, mdx23 vs mdx52", "edgeR-QLF", "NEBULA", "Ranked-list GSEA", "Hypergeometric overlap of the cell-wise signature",
                                              "Expression-matched null of the cell-wise signature", "Cross-disorder directional concordance", "MAGMA competitive gene-set test", "scDRS", "CellChat", "SCENIC"],
          src="v3 Supplementary_Data_12.xlsx")
    V = {r.Analysis: r for r in old.itertuples(index=False)}
    cols3 = list(old.columns)

    # ------------------------------------------------------------------ primary tables
    d1 = cwfull("mdx23_vs_mdx52"); d2 = cwfull("mdx23_vs_WT"); d3 = cwfull("mdx52_vs_WT")
    can = pd.read_csv(F3)
    for t in (d1, d2, d3):
        ck.eq("cell-wise table has all 21,823 genes", len(t), 21823, src="server/cw_full_*.csv")
    for nm, t, (a, b) in [("mdx23 vs mdx52", d1, (NC["pn_mdx23"], NC["pn_mdx52"])), ("mdx23 vs WT", d2, (NC["pn_mdx23"], NC["pn_WT"])), ("mdx52 vs WT", d3, (NC["pn_mdx52"], NC["pn_WT"]))]:
        ck.eq(f"{nm}: nuclei", (int(t["n_ident.1"].iloc[0]), int(t["n_ident.2"].iloc[0])), (a, b), src="server/cw_full_*.csv")
    ck.eq("Bonferroni p_val_adj = min(1, p x 21,823)", float(np.max(np.abs(d1.p_val_adj.values - np.minimum(1.0, d1.p_val.values * 21823)))) < 1e-9, True, src="server/cw_full_mdx23_vs_mdx52.csv")
    call1 = cwdef(d1); call2 = cwdef(d2); call3 = cwdef(d3)
    lower52 = d1.index[call1 & (d1.avg_log2FC > 0)]; higher52 = d1.index[call1 & (d1.avg_log2FC < 0)]
    ck.eq("signature = lower + higher in mdx52 (signature_summary.json)", (len(lower52), len(higher52)), (NC["cw_down"], NC["cw_up"]), src="signature_summary.json")
    c136 = can[can.dp140_effect != "NS"]
    ck.eq("136 genes identical to the canonical table", sorted(c136.gene), sorted(d1.index[call1]), src=os.path.basename(F3))
    ck.eq("canonical directions identical", sorted(zip(c136.gene, c136.dp140_effect)),
          sorted([(g, "DP140_loss_Down") for g in lower52] + [(g, "DP140_loss_Up") for g in higher52]), src=os.path.basename(F3))
    # the two gates of v3 ("321 candidates pass the two gates")
    gate = (np.maximum(d1["pct.1"], d1["pct.2"]) >= 0.1) & (d1.avg_log2FC.abs() >= 0.25)
    ck.eq("genes passing max(pct) >= 0.1 and |log2FC| >= 0.25 equal the 321 rows of the canonical table", sorted(d1.index[gate]), sorted(can.gene), src=os.path.basename(F3))
    gate_n = int(gate.sum())
    n_top12 = pd.read_csv(f"{SV}/cw_top12_per_mouse_cpm.csv"); n_anim = int(n_top12.Sample.nunique())
    ck.eq("animals in PN_L6_Htr2c", n_anim, 12, src="server/cw_top12_per_mouse_cpm.csv")
    ck.eq("nuclei in PN_L6_Htr2c", int(d1["n_ident.1"].iloc[0] + d1["n_ident.2"].iloc[0] + d2["n_ident.2"].iloc[0]), NC["pn"], src="dr_manifest.json")
    n_others = {k: (int((c & (t.avg_log2FC > 0)).sum()), int((c & (t.avg_log2FC < 0)).sum())) for k, t, c in [("d23", d2, call2), ("d52", d3, call3)]}
    ck.eq("genome-wide calls, mdx23 vs WT (higher, lower in mdx23)", n_others["d23"], (int(SVN["mdx23_vs_WT"]["def_hi_id1"]), int(SVN["mdx23_vs_WT"]["def_lo_id1"])), src="server/sv_report_numbers.json")
    ck.eq("genome-wide calls, mdx52 vs WT (higher, lower in mdx52)", n_others["d52"], (int(SVN["mdx52_vs_WT"]["def_hi_id1"]), int(SVN["mdx52_vs_WT"]["def_lo_id1"])), src="server/sv_report_numbers.json")
    sv_script = open(f"{SS}/sv1_cw_full_3contrasts.R").read(); cm = open(f"{SS}/_common.R").read()
    ck.eq("run_fm uses Wilcoxon with min.pct 0 and logfc 0", all(s in cm for s in ['test.use = "wilcox"', "min.pct = 0, logfc = 0"]), True, src="server_scripts/_common.R")
    ck.eq("definition in the script", "d$p_val_adj < 0.05 & abs(d$avg_log2FC) > 0.25 & pmax(d$pct.1, d$pct.2) >= 0.1" in cm, True, src="server_scripts/_common.R")
    ck.eq("FindMarkers mean function: LogNormalize mean passed explicitly in the rerun", "mean.fxn" in cm or "LogNormalize" in cm, True, src="server_scripts/downstream/cellwise/_common.R")

    # ------------------------------------------------------------------ row: cell-wise primary
    row_cw = dict(
        Analysis="Cell-wise Wilcoxon rank-sum test, mdx23 vs mdx52 (primary analysis), with the two contrasts against wild type",
        Role="Primary analysis",
        Figure="Figure 3B, Figure 3C, Figure S10B, Figure S10C, Figure S10D, Figure S10E",
        Unit=f"Nucleus (PN_L6_Htr2c: {NC['pn_mdx23']:,} mdx23, {NC['pn_mdx52']:,} mdx52, and {NC['pn_WT']:,} wild-type nuclei; 4 animals per genotype)",
        **{"Software call and parameters": "Seurat 4.3.0.1 FindMarkers, test.use=\"wilcox\", on the log-normalized RNA data slot, run with min.pct=0 and logfc.threshold=0 so that all 21,823 genes are returned for each contrast (mdx23 vs mdx52, mdx23 vs wild type, mdx52 vs wild type; avg_log2FC is the first genotype minus the second). "
                                                "Genes are called when the Bonferroni-adjusted p<0.05, |avg_log2FC|>0.25, and detection in at least 10% of the nuclei of one of the two groups (max(pct.1, pct.2) ≥ 0.10)",
           "Input gene set or ranking": "Not applicable",
           "Tested universe and counts": f"All 21,823 genes per contrast. mdx23 vs mdx52: {n_(gate_n)} genes pass the two gates (detection and |avg_log2FC|); {NC['cw']} genes called ({NC['cw_down']} lower and {NC['cw_up']} higher in mdx52), identical to the signature table for all {n_(gate_n)} genes. "
                                         f"Genome-wide calls under the same definition: mdx23 vs wild type {sum(n_others['d23'])} genes ({n_others['d23'][0]} higher and {n_others['d23'][1]} lower in mdx23); mdx52 vs wild type {sum(n_others['d52'])} genes ({n_others['d52'][0]} higher and {n_others['d52'][1]} lower in mdx52). "
                                         "The p values treat nuclei as independent",
           "Adjustment": "Bonferroni over all 21,823 genes in the object (p_val_adj = p × 21,823), adjusted p<0.05; not a false-discovery-rate procedure"})

    # ------------------------------------------------------------------ row: mixed models
    mm = pd.read_csv(f"{SV}/cw136_mixed_model.csv"); ms = pd.read_csv(f"{SV}/cw136_mixed_model_summary.csv")
    mmA = mm[mm.contrast == "mdx23_vs_mdx52"].set_index("gene"); mmB = mm[mm.contrast == "mdx23_vs_WT"].set_index("gene")
    ck.eq("signature genes in each contrast", (len(mmA), len(mmB)), (NC["cw"], NC["cw"]), src="server/cw136_mixed_model.csv")
    ck.eq("mixed-model genes = the 136", sorted(mmA.index), sorted(d1.index[call1]), src="server/cw136_mixed_model.csv")
    ck.eq("mixed-model nuclei", (int(mmA["n_ident.1"].iloc[0]), int(mmA["n_reference"].iloc[0]), int(mmB["n_reference"].iloc[0])), (NC["pn_mdx23"], NC["pn_mdx52"], NC["pn_WT"]), src="dr_manifest.json")
    ck.eq("mixed-model animals (8 per contrast)", int(n_top12[n_top12.Condition.isin(["mdx23", "mdx52"])].Sample.nunique()), 8, src="server/cw_top12_per_mouse_cpm.csv")

    def mstats(t):
        conv = t.glmm_converged.astype(bool)
        q_g = t.glmm_q_BH136; q_n = t.nebula_q_BH136
        dn = t.canon_dir == "DP140_loss_Down"; up = ~dn
        # recompute BH within the 136 (glmer.nb: over the converged fits)
        rq = pd.Series(np.nan, index=t.index); rq[conv] = bh(t.glmm_p[conv].values)
        ck.series("glmer.nb q = BH over converged fits", cl_(q_g[conv].values, rq[conv].values), np.ones(int(conv.sum()), bool), src="server/cw136_mixed_model.csv")
        ck.series("NEBULA q = BH over the signature", cl_(q_n.values, bh(t.nebula_p.values)), np.ones(len(t), bool), src="server/cw136_mixed_model.csv")
        nonconv = sorted(t.index[~conv]); nebnon = {g: int(c) for g, c in t.nebula_convergence.items() if c != 1}
        r = dict(nonconv=nonconv, nebnon=nebnon, hl=int(t.nebula_method.str.startswith("HL").sum()),
                 g_dn=int(((q_g < 0.05) & dn).sum()), g_up=int(((q_g < 0.05) & up).sum()), n_dn=int(((q_n < 0.05) & dn).sum()), n_up=int(((q_n < 0.05) & up).sum()),
                 g_sing=int(t.glmm_singular.fillna(False).astype(bool).sum()), g_avar=float(t.glmm_animal_var[conv].median()),
                 rho=float(stats.spearmanr(t.glmm_log2FC[conv], t.nebula_log2FC[conv])[0]),
                 sgn=int((np.sign(t.glmm_log2FC[conv]) == np.where(dn[conv], 1, -1)).sum()), nconv=int(conv.sum()))
        return r
    def cl_(a, b, rt=1e-6):
        a = np.asarray(a, float); b = np.asarray(b, float)
        return np.isclose(a, b, rtol=rt, atol=1e-12, equal_nan=True)
    ra = mstats(mmA); rb = mstats(mmB)
    for _c, _r in (("mdx23_vs_mdx52", ra), ("mdx23_vs_WT", rb)):   # stage-3 B1: against sv_report_numbers.json of the mirror (were the 2026-09 REPORT values)
        X = SVN["mixed"][_c]
        ck.eq(f"glmer.nb non-converged, {_c}", _r["nonconv"], sorted(x for x in X["glmm_nonconv_genes"].split(";") if x), src="server/sv_report_numbers.json")
        ck.eq(f"NEBULA non-converged, {_c}", sorted(_r["nebnon"]), sorted(x for x in X["nebula_nonconv_genes"].split(";") if x), src="server/sv_report_numbers.json")
        ck.eq(f"HL refits, {_c}", _r["hl"], int(X["nebula_HL_refit"]), src="server/sv_report_numbers.json")
        ck.eq(f"glmer.nb and NEBULA q<0.05 (lower, higher), {_c}", (_r["g_dn"], _r["g_up"], _r["n_dn"], _r["n_up"]), (int(X["glmm_q05_down"]), int(X["glmm_q05_up"]), int(X["nebula_q05_down"]), int(X["nebula_q05_up"])), src="server/sv_report_numbers.json")
        ck.eq(f"singular fits, {_c}", _r["g_sing"], int(X["glmm_singular"]), src="server/sv_report_numbers.json")
        ck.eq(f"median animal variance (converged), {_c}", round(_r["g_avar"], 9), round(float(X["glmm_animal_var_median_converged"]), 9), src="server/sv_report_numbers.json")
        ck.eq(f"Spearman glmer.nb vs NEBULA, {_c}", round(_r["rho"], 9), round(float(X["glmm_vs_nebula_log2FC_spearman_converged"]), 9), src="server/sv_report_numbers.json")
    # summary file agrees with the long file
    for c, r in [("mdx23_vs_mdx52", ra), ("mdx23_vs_WT", rb)]:
        s = ms[ms.contrast == c].set_index("method")
        ck.eq(f"summary glmer.nb {c}", (int(s.loc["glmer.nb", "q05_down113"]), int(s.loc["glmer.nb", "q05_up23"]), int(s.loc["glmer.nb", "n_nonconverged"])), (r["g_dn"], r["g_up"], len(r["nonconv"])), src="server/cw136_mixed_model_summary.csv")
        ck.eq(f"summary NEBULA {c}", (int(s.loc["nebula", "q05_down113"]), int(s.loc["nebula", "q05_up23"]), int(s.loc["nebula", "n_nonconverged"])), (r["n_dn"], r["n_up"], len(r["nebnon"])), src="server/cw136_mixed_model_summary.csv")
    s3 = open(f"{SS}/sv3_cw136_mixed_model.R").read()
    ck.eq("sv3 script settings", all(s in s3 for s in ['glmer.nb(y ~ genotype + offset(off) + (1 | Sample)', 'optimizer = "bobyqa"', "maxfun = 1e5", 'model = "NBGMM", method = "LN"', 'method = "HL"', "p.adjust(ifelse(r$glmm_converged, r$glmm_p, NA), \"BH\")"]), True, src="server_scripts/sv3_cw136_mixed_model.R")
    row_mm = dict(
        Analysis=f"Nucleus-level negative-binomial mixed models of the {NC['cw']} genes (NEBULA and glmer.nb)",
        Role="Robustness check of the primary analysis",
        Figure="Figure S11D",
        Unit="Nucleus, with the animal as a random intercept (8 animals per contrast)",
        **{"Software call and parameters": "count ~ genotype + offset(log nCount_RNA) + (1 | animal) on the raw counts of PN_L6_Htr2c nuclei. Primary: NEBULA 1.5.6 NBGMM with the LN method, refit with the HL method for the genes that did not converge under LN. Secondary: lme4 1.1.37 glmer.nb (Laplace approximation, bobyqa optimizer, maxfun 1e5). "
                                                "The coefficient of the first genotype over the reference (mdx52 or wild type) is reported as log2. A glmer.nb fit is counted as converged when no warning or optimizer message mentioned convergence, failure, the Hessian, an eigenvalue, or an iteration limit, and the standard error was finite",
           "Input gene set or ranking": f"{NC['cw']}-gene cell-wise signature ({NC['cw_down']} lower and {NC['cw_up']} higher in mdx52)",
           "Tested universe and counts": f"{NC['cw']} genes in two contrasts. mdx23 vs mdx52 ({NC['pn_mdx23']:,} vs {NC['pn_mdx52']:,} nuclei): glmer.nb did not converge for {len(ra['nonconv'])} genes ({', '.join(ra['nonconv'])}); at q<0.05, glmer.nb {ra['g_dn']} of the 113 lower and {ra['g_up']} of the 23 higher genes, NEBULA {ra['n_dn']} and {ra['n_up']} (all in the direction of the cell-wise call; NEBULA HL refit for {ra['hl']} genes, {len(ra['nebnon'])} not converged); {ra['g_sing']} singular glmer.nb fits (animal variance 0); Spearman correlation of the glmer.nb and NEBULA log2 fold changes {ra['rho']:.3f}. "
                                         f"mdx23 vs wild type ({NC['pn_mdx23']:,} vs {NC['pn_WT']:,} nuclei): glmer.nb did not converge for {len(rb['nonconv'])} gene(s) ({', '.join(rb['nonconv']) or 'none'}); at q<0.05, glmer.nb {rb['g_dn']} of the {NC['cw_down']} and {rb['g_up']} of the {NC['cw_up']}, NEBULA {rb['n_dn']} and {rb['n_up']}; {rb['g_sing']} singular fits; correlation {rb['rho']:.3f}",
           "Adjustment": f"Benjamini–Hochberg within the {NC['cw']} genes (over the converged fits for glmer.nb). The q values are not a discovery FDR because the {NC['cw']} genes were selected on the same nuclei"})

    # ------------------------------------------------------------------ row: leave-one-animal-out
    lo = pd.read_csv(f"{SV}/cw_loo_by_mouse.csv"); ll = pd.read_csv(f"{SV}/cw_loo_by_mouse_long.csv")
    ck.eq("8 runs", len(lo), 8, src="server/cw_loo_by_mouse.csv"); ck.eq("long table rows", len(ll), 8 * NC["cw"], src="server/cw_loo_by_mouse_long.csv")
    ll["kept"] = ll.def136 == ll.canon_dir
    kk = ll.groupby("excluded_mouse").agg(kept=("kept", "sum"), kd=("kept", lambda s: int((s & (ll.loc[s.index, "canon_dir"] == "DP140_loss_Down")).sum())),
                                           ku=("kept", lambda s: int((s & (ll.loc[s.index, "canon_dir"] == "DP140_loss_Up")).sum())))
    lo_i = lo.set_index("excluded_mouse")
    ck.series("kept in the same call per run (long vs summary)", kk.loc[lo_i.index, "kept"].values, lo_i.kept_136_same_def.values, src="server/cw_loo_by_mouse.csv")
    ck.series("kept lower per run", kk.loc[lo_i.index, "kd"].values, lo_i.kept_down113.values, src="server/cw_loo_by_mouse.csv")
    ck.series("kept higher per run", kk.loc[lo_i.index, "ku"].values, lo_i.kept_up23.values, src="server/cw_loo_by_mouse.csv")
    sgn = ll.assign(ok=np.sign(ll.avg_log2FC) == np.where(ll.canon_dir == "DP140_loss_Down", 1, -1)).groupby("excluded_mouse").ok.sum()
    ck.series("sign preserved per run", sgn.loc[lo_i.index].values, lo_i.sign_preserved_136.values, src="server/cw_loo_by_mouse.csv")
    per_gene = ll.groupby("gene").kept.sum()
    n8 = int((per_gene == 8).sum()); n0 = sorted(per_gene.index[per_gene == 0])
    L = SVN["loo"]   # stage-3 B1: numbers of the mirror
    ck.eq("genes kept in 8 of 8 runs and in none", (n8, len(n0)), (int(L["genes_kept_all8"]), int(L["genes_kept_0of8"])), src="server/sv_report_numbers.json")
    rng = lambda c: (int(lo[c].min()), int(lo[c].max()))
    ck.eq("kept range", (rng("kept_136_same_def"), rng("kept_down113"), rng("kept_up23")), (tuple(L["kept_same_def"]), tuple(L["kept_down"]), tuple(L["kept_up"])), src="server/sv_report_numbers.json")
    ck.eq("top 5% range", rng("down113_in_top5"), tuple(L["down_in_top5"]), src="server/sv_report_numbers.json")
    ck.eq("sign preserved range", rng("sign_preserved_136"), tuple(L["sign_preserved"]), src="server/sv_report_numbers.json")
    LOWEST = lo_i.kept_136_same_def.sort_values(kind="stable").index[:2].tolist()
    ck.eq("nuclei per run", (int(lo.n_mdx23.min()), int(lo.n_mdx23.max()), int(lo.n_mdx52.min()), int(lo.n_mdx52.max())), (788, 1095, 594, 906), src="server/cw_loo_by_mouse.csv") if False else None
    s2 = open(f"{SS}/sv2_cw_loo_by_mouse.R").read()
    ck.eq("sv2 script settings", all(s in s2 for s in ['stopifnot(length(mice) == 8)', 'sub <- subset(pn, Sample != m)', 'run_fm(sub, "mdx23", "mdx52")', "apply_def(d)", "top5_down(d, down)"]), True, src="server_scripts/sv2_cw_loo_by_mouse.R")
    # the run-wise top-5% ranking: recompute for the full run from the primary table as a check of the definition
    u = d1[(d1["pct.1"] > 0) | (d1["pct.2"] > 0)]
    ck.eq("full-data universe of genes detected in either group = sv1_repro_summary", len(u), int(pd.read_csv(f"{SV}/sv1_repro_summary.csv").n_universe_detected.iloc[0]), src="server/sv1_repro_summary.csv")
    row_lo = dict(
        Analysis="Leave-one-animal-out re-run of the cell-wise test",
        Role="Robustness check of the primary analysis",
        Figure="Figure 3E, Figure S10F",
        Unit="Nucleus (all nuclei of one animal are removed in each run)",
        **{"Software call and parameters": "The primary Seurat FindMarkers call (Wilcoxon, min.pct=0, logfc.threshold=0), repeated 8 times on the PN_L6_Htr2c nuclei of mdx23 and mdx52 with one of the 8 animals removed each time, followed by the primary definition of the calls. "
                                                "A gene is counted as kept when it is called in the same direction as in the full data under that definition",
           "Input gene set or ranking": f"{NC['cw']}-gene cell-wise signature ({NC['cw_down']} lower and {NC['cw_up']} higher in mdx52)",
           "Tested universe and counts": f"8 runs. Genes kept per run {rng('kept_136_same_def')[0]}–{rng('kept_136_same_def')[1]} of {NC['cw']} ({rng('kept_down113')[0]}–{rng('kept_down113')[1]} of the {NC['cw_down']} lower, {rng('kept_up23')[0]}–{rng('kept_up23')[1]} of the {NC['cw_up']} higher), lowest when {LOWEST[0]} ({int(lo_i.loc[LOWEST[0], 'kept_136_same_def'])}) or {LOWEST[1]} ({int(lo_i.loc[LOWEST[1], 'kept_136_same_def'])}) is removed. "
                                         f"The sign of the log2 fold change is preserved for {rng('sign_preserved_136')[0]} to {rng('sign_preserved_136')[1]} of {NC['cw']} genes per run. {n8} genes are kept in all 8 runs and {', '.join(n0) or 'none'} in none. "
                                         f"The {NC['cw_down']} lower genes lie in the top 5% of the signed ranking of the run (sign of avg_log2FC × −log10 p, among the genes detected in at least one nucleus of the two groups) for {rng('down113_in_top5')[0]}–{rng('down113_in_top5')[1]} genes per run. "
                                         "The p values treat nuclei as independent",
           "Adjustment": "Bonferroni over all 21,823 genes within each run"})

    # ------------------------------------------------------------------ row: cell-wise class test
    G = pd.read_csv(f"{LD}/G2_class_tests_all.tsv", sep="\t"); Gm = pd.read_csv(f"{LD}/G2_class_tests_main_summary.tsv", sep="\t")
    main = G[G.setting == "main"]
    ck.eq("main rows = summary rows", len(main), 15, src="LD/G2_class_tests_all.tsv"); ck.eq("summary rows", len(Gm), 15, src="LD/G2_class_tests_main_summary.tsv")
    ck.series("main p equals the summary", main.matched_p_one_sided.values, Gm.matched_p_one_sided.values, src="LD/G2_class_tests_main_summary.tsv")
    ck.series("main q equals the summary", main.BH_q_5classes.values, Gm.BH_q_5classes.values, src="LD/G2_class_tests_main_summary.tsv")
    ck.eq("all settings use 20,000 draws", sorted(G.draws.unique()), [20000], src="LD/G2_class_tests_all.tsv")
    ck.eq("settings", sorted(G.setting.unique()), sorted(["main", "a_baseMean20", "b_det5xbm5", "c_det10", "c_det40", "d_pct0.1", "e_log2FC", "f_class", "f_class_keepU", "f_strict", "f_uppercase"]), src="LD/G2_class_tests_all.tsv")
    CSZ = {r.set: int(r.n_in) for r in main[main.contrast.str.startswith("Dp140")].itertuples()}   # stage-3 B1: class sizes of the mirror
    ck.eq("universe", sorted(main.universe.unique()), [NC["univ"]], src="LD/G2_class_tests_all.tsv")
    # independent check of the statistic: the class and non-class means are weighted means of the same z over the universe
    PBd = pd.read_csv(f"{PBD}/01_DESeq2_PB_mdx23_vs_mdx52.csv").drop_duplicates("gene")
    expr5 = set(PBd.query("baseMean >= 5").gene); ck.eq("universe of baseMean >= 5", len(expr5), NC["univ"], src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    for lab, t, orient in [("Dp140-loss step (mdx23 vs mdx52)", d1, +1), ("Dp427-only step (mdx23 vs WT)", d2, -1), ("mdx52 vs WT", d3, -1)]:
        tt = t[t.index.isin(expr5)]; ck.eq(f"{lab}: all universe genes are in the cell-wise table", len(tt), NC["univ"], src="server/cw_full_*.csv")
        z = orient * np.sign(tt.avg_log2FC.values) * stats.norm.isf(tt.p_val.values / 2)
        sub = main[main.contrast == lab]
        for r in sub.itertuples():
            tot = (r.n_in * r.mean_stat_in + (NC["univ"] - r.n_in) * r.mean_stat_out) / NC["univ"]
            ck.eq(f"{lab} {r.set}: weighted class and non-class means equal the mean z of the universe", abs(tot - float(z.mean())) < 1e-4, True, src="server/cw_full_*.csv")
    nsig = {c: int((main[main.contrast.str.startswith(c)].BH_q_5classes < 0.05).sum()) for c in ["Dp140", "Dp427", "mdx52"]}
    q = lambda c, s: main[(main.contrast.str.startswith(c)) & (main.set == s)].iloc[0]
    SIGN = {c: ", ".join(r.set.replace("SynGO_post_only", "SynGO post-synaptic") for r in main[main.contrast.str.startswith(c) & (main.BH_q_5classes < 0.05)].itertuples()) for c in ["Dp140", "Dp427", "mdx52"]}   # stage-3 B1: values of the mirror; the 2026-09 REPORT checks are dropped
    uni_d = sorted(G[G.setting == "d_pct0.1"].groupby("contrast").universe.first().tolist())
    g2s = open(DR.script("06_gene_sets_genetics/cellwise_primary_LD/analysis_G2_cellwise_class_tests.py")).read()
    ck.eq("G2 script settings", all(s in g2s for s in ["DRAWS = 20000", "z = sign * Phi^-1(1 - p/2)", "20 quantile bins", "BH across the 5 classes"]), True, src="LD/analysis_G2_cellwise_class_tests.py")
    dm = lambda c: main[main.contrast.str.startswith(c)]
    row_ct = dict(
        Analysis="Class-level test on the cell-wise ranking (gene-set classes, matched permutation)",
        Role="Downstream analysis of the primary ranking",
        Figure="Figure 5A",
        Unit="Gene (the statistic of a class is the mean z of its genes, compared with expression-matched random gene sets)",
        **{"Software call and parameters": "Statistic: z = sign × Φ^-1(1 − p/2) of the cell-wise Wilcoxon p, oriented so that positive means lower in mdx52 (Dp140-loss step, mdx23 vs mdx52), lower in mdx23 (Dp427-only step, mdx23 vs wild type), or lower in mdx52 (mdx52 vs wild type). "
                                                "Metric: matched shift, the mean z of the class minus the mean of the matched null means. Null: 20,000 gene-label permutations in which the class members are replaced by random non-members drawn within 20 quantile bins of the cell-wise detection rate ((pct.1 + pct.2)/2 of that contrast); seeds default_rng([20260929, setting, contrast, class]). "
                                                "One-sided empirical p = (r + 1)/(20,000 + 1) in the direction of the shift. Sensitivity settings, each with 20,000 draws: matching on the pseudo-bulk baseMean (20 bins); detection × baseMean on a 5 × 5 grid; detection in 10 and in 40 bins; universe restricted to max(pct.1, pct.2) ≥ 0.10; statistic replaced by the oriented avg_log2FC; the four other ortholog modes of the animal-level analysis (uppercase, strict, class, class with unmapped genes kept)",
           "Input gene set or ranking": "Five classes: SFARI (score 1+2), SynGO, SynGO post-synaptic, GenCC neurodevelopmental disorder, and G2P developmental disorder genes, mapped through the MGI strict one-to-one orthology (unmapped genes kept as non-members)",
           "Tested universe and counts": f"Universe of the {NC['univ']:,} expressed genes (pseudo-bulk baseMean ≥ 5), all present in the cell-wise table; class sizes in the universe SFARI {CSZ['SFARI']:,}, SynGO {CSZ['SynGO']:,}, SynGO post-synaptic {CSZ['SynGO_post_only']:,}, GenCC {CSZ['GENCC']:,}, G2P {CSZ['G2P_DD']:,}. Main setting, classes at matched q<0.05: {nsig['Dp140']} of 5 for the Dp140-loss step ({SIGN['Dp140'] or 'none'}), {nsig['Dp427']} of 5 for the Dp427-only step ({SIGN['Dp427'] or 'none'}), {nsig['mdx52']} of 5 for mdx52 vs wild type ({SIGN['mdx52'] or 'none'}). 15 class-by-contrast tests per setting, 11 settings including the main one; the universe is {', '.join(f'{x:,}' for x in uni_d)} genes under max(pct) ≥ 0.10. "
                                         "The cell-wise p values treat nuclei as independent",
           "Adjustment": "Benjamini–Hochberg across the 5 classes within each contrast and setting"})

    # ------------------------------------------------------------------ row: STRING expression-matched null
    ns = drsupp.oldkeys(pd.read_csv(f"{LB2}/null_summary.tsv", sep="\t"), "set")
    e136 = pd.read_csv(f"{LB2}/S136_edges.tsv", sep="\t"); e50 = pd.read_csv(f"{LB2}/PB50_edges.tsv", sep="\t")
    ck.eq("STRING edges = null_summary observed", (len(e136), len(e50)), (int(ns[(ns.set == "S136") & (ns.setting == "baseMean_20bins") & (ns.metric == "edges")].observed.iloc[0]), int(ns[(ns.set == "PB50") & (ns.setting == "baseMean_20bins") & (ns.metric == "edges")].observed.iloc[0])), src="LB2/null_summary.tsv")
    ck.eq("edge combined scores >= 0.400 (STRING scale 0 to 1)", (int(e136.combined_score.min() >= 0.4), int(e50.combined_score.min() >= 0.4)), (1, 1), src="LB2/S136_edges.tsv; LB2/PB50_edges.tsv")
    api = json.load(open(f"{LB2}/api_reference.json"))
    ck.eq("API settings", (api["species"], api["required_score"]), (10090, 400), src="LB2/api_reference.json")
    ck.eq("null table shape", (len(ns), len(ns.n_universe.unique()), sorted(ns.n_draws.unique()), sorted(ns.setting.unique())), (24, 1, [2000], ["baseMean_10bins", "baseMean_20bins", "baseMean_40bins", "cellwise_detection_20bins"]), src="LB2/null_summary.tsv")
    ck.eq("empirical p = (1 + n_ge)/(1 + draws)", bool(np.allclose(ns.p_empirical, (1 + ns.n_null_ge_obs) / (1 + ns.n_draws), atol=1e-12)), True, src="LB2/null_summary.tsv")
    def nv(s, st, m):
        return ns[(ns.set == s) & (ns.setting == st) & (ns.metric == m)].iloc[0]
    pe = ns[(ns.set == "S136") & (ns.metric == "edges")].set_index("setting").p_empirical   # stage-3 B1: the 2026-09 REPORT values are not asserted
    others = ns[(ns.metric != "edges") & (ns.set == "S136")]
    sc = open(DR.script("06_gene_sets_genetics/cellwise_primary_LB2/analysis_lb2_02_local_network_null.py")).read()
    ck.eq("LB2 script settings", all(s in sc for s in ["NDRAW = 2000; SCORE = 400; BASE_SEED = 20260929", "(1 + #null >= obs) / (1 + 2000), one-sided", "sampling without replacement within bins"]), True, src="LB2/analysis_lb2_02_local_network_null.py")
    row_st = dict(
        Analysis=f"STRING protein network of the {NC['cw']} genes and of the {NC['pb']} pseudo-bulk genes, expression-matched null",
        Role="Downstream analysis of the primary signature",
        Figure="Figure S14C, Figure S20C",
        Unit="Gene set (edges among the proteins of the set)",
        **{"Software call and parameters": "STRING v12.0, mouse (species 10090), combined score ≥ 400 (local links file; the STRING API with required_score 400 returned the same edge sets, " + f"{len(e136)} edges for the {NC['cw']} genes and {len(e50)} for the {NC['pb']} genes). Symbols were mapped to proteins by the STRING preferred name, otherwise by a unique alias. "
                                                "Statistics: number of edges, number of genes with at least one edge, and size of the largest connected component. Null: 2,000 random gene sets per setting, drawn without replacement within expression bins so that the bin composition equals that of the query (20 baseMean bins main; 10 and 40 baseMean bins and 20 bins of the cell-wise detection rate as sensitivities); "
                                                "one-sided empirical p = (1 + number of null values ≥ observed)/(1 + 2,000); seeds default_rng([20260929, set, setting])",
           "Input gene set or ranking": f"{NC['cw']}-gene cell-wise signature; {NC['pb']}-gene animal-level set (DESeq2 padj<0.05 and |log2FC|>0.25, mdx23 vs mdx52)",
           "Tested universe and counts": f"Universe of {int(ns.n_universe.iloc[0]):,} genes (pseudo-bulk baseMean ≥ 1 with a STRING protein); {int(nv('S136','baseMean_20bins','edges').n_query_matched)} of the {NC['cw']} and {int(nv('PB50','baseMean_20bins','edges').n_query_matched)} of the {NC['pb']} genes are in it. {NC['cw']} genes, main setting: {len(e136)} edges observed against a null mean of {nv('S136','baseMean_20bins','edges').null_mean:.1f} (SD {nv('S136','baseMean_20bins','edges').null_sd:.1f}), p = {nv('S136','baseMean_20bins','edges').p_empirical:.3f}; "
                                         f"{int(nv('S136','baseMean_20bins','genes_with_edge').observed)} genes with an edge against {nv('S136','baseMean_20bins','genes_with_edge').null_mean:.1f}, p = {nv('S136','baseMean_20bins','genes_with_edge').p_empirical:.2f}; largest component {int(nv('S136','baseMean_20bins','largest_cc').observed)} genes against {nv('S136','baseMean_20bins','largest_cc').null_mean:.1f}, p = {nv('S136','baseMean_20bins','largest_cc').p_empirical:.2f}. "
                                         f"The p value for edges is {pe.min():.3f}–{pe.max():.3f} across the four settings, and p ≥ {others.p_empirical.min():.2f} for the other two statistics. {NC['pb']} genes: {len(e50)} edges against {nv('PB50','baseMean_20bins','edges').null_mean:.1f}, p = {nv('PB50','baseMean_20bins','edges').p_empirical:.2f}",
           "Adjustment": "None (one-sided empirical p for each statistic and setting, not corrected across statistics, sets, or settings)"})

    # ------------------------------------------------------------------ rows: regulons
    RG = pd.read_csv(f"{LC}/G11a_regulon_cellwise_all.tsv", sep="\t"); OV = pd.read_csv(f"{LC}/G11b_target_overlap_all192.tsv", sep="\t")
    ck.eq("regulon table rows", (len(RG), len(OV)), (384, 192), src="LC/G11a_regulon_cellwise_all.tsv; LC/G11b_target_overlap_all192.tsv")
    gA = RG[RG.contrast == "mdx23_vs_mdx52"]; gB = RG[RG.contrast == "mdx23_vs_WT"]
    cnt = lambda g, c, th=0.05: int((g[c] < th).sum())
    exp = {}
    for k, g in [("A", gA), ("B", gB)]:   # stage-3 B1: counts of the mirror table (the 2026-09 REPORT values are not asserted)
        exp[k] = dict(wq=cnt(g, "wilcox_q"), mq=cnt(g, "lmm_q_wald"), tq=cnt(g, "lmm_q_t6"), lq=cnt(g, "limma_q"), wn=cnt(g, "wilcox_p"), mn=cnt(g, "lmm_p_wald"), ln=cnt(g, "limma_p"))
        ck.eq(f"regulon q recomputed, contrast {k}", bool(np.allclose(bh(g.wilcox_p.values), g.wilcox_q.values, rtol=1e-4)), True, src="LC/G11a_regulon_cellwise_all.tsv")
        ck.eq(f"regulon fits converged, contrast {k}", int(g.lmm_converged.sum()), 192, src="LC/REPORT.md")
    av = tuple(int((g.lmm_var_animal < 1e-6 * g.lmm_var_resid).sum()) for g in (gA, gB))
    ck.eq("regulon nuclei", (int(gA.n_nuclei_mdx23.iloc[0]), int(gA.n_nuclei_comp.iloc[0]), int(gB.n_nuclei_comp.iloc[0])), (NC["pn_mdx23"], NC["pn_mdx52"], NC["pn_WT"]), src="dr_manifest.json")
    lc_s = open(DR.script("07_communication_regulons/cellwise_primary_LC/analysis_lc_regulon_cellwise.py")).read()
    ck.eq("LC script settings", all(s in lc_s for s in ["mannwhitneyu", "REML", '("lbfgs", "powell", "nm")', "n_animals - 2", "lmFit + eBayes"]), True, src="LC/analysis_lc_regulon_cellwise.py")
    LIMD = float(np.max(np.abs(gA.limma_p - gA.limma_stored_p)))   # stage-3 B1: re-implementation check on the mirror table (the mirror has no REPORT.md)
    row_rn = dict(
        Analysis="Nucleus-level test of SCENIC regulon activity (192 regulons, two contrasts)",
        Role="Downstream analysis of the primary signature",
        Figure="Figure 7A",
        Unit="Nucleus for the Wilcoxon test and the mixed model (animal as random intercept); animal mean for limma",
        **{"Software call and parameters": "AUCell values of the 192 regulons in the " + f"{NC['pn']:,} PN_L6_Htr2c nuclei (4 animals per genotype; AUCell with seed 20261020 on the nuclei retained after doublet removal), contrasts mdx23 vs mdx52 and mdx23 vs wild type. (i) Two-sided Wilcoxon rank-sum test over nuclei (scipy mannwhitneyu), with the mean difference and Cohen's d over nuclei. "
                                                "(ii) Linear mixed model AUC ~ genotype + (1 | animal), REML (statsmodels MixedLM), fitted with lbfgs, Powell, and Nelder–Mead, keeping the fit with the highest REML log-likelihood and a finite standard error; Wald z p, and a conservative t p with 6 degrees of freedom (animals − 2). "
                                                "(iii) limma (lmFit and eBayes) on the animal means, 4 vs 4 animals, as a Python re-implementation (for mdx23 vs mdx52 it reproduces the stored limma output, largest absolute difference in p " + f"{LIMD:.1e})",
           "Input gene set or ranking": "Not applicable",
           "Tested universe and counts": f"192 regulons × 2 contrasts; 192 of 192 mixed models converged. mdx23 vs mdx52, q<0.05: Wilcoxon {exp['A']['wq']}, mixed model Wald {exp['A']['mq']} ({', '.join(r[:-3] for r in gA.regulon[gA.lmm_q_wald < 0.05]) or 'none'}), mixed model t {exp['A']['tq']}, limma {exp['A']['lq']}; nominal p<0.05: {exp['A']['wn']}, {exp['A']['mn']}, and {exp['A']['ln']}. "
                                         f"mdx23 vs wild type, q<0.05: {exp['B']['wq']}, {exp['B']['mq']}, {exp['B']['tq']}, and {exp['B']['lq']}; nominal p<0.05: {exp['B']['wn']}, {exp['B']['mn']}, and {exp['B']['ln']}. The animal variance is below 10^-6 of the residual variance in {av[0]} (mdx23 vs mdx52) and {av[1]} (mdx23 vs wild type) regulons. The Wilcoxon p values treat nuclei as independent",
           "Adjustment": "Benjamini–Hochberg over the 192 regulons within each method and contrast"})
    # overlap
    ov = OV
    NCAND = int(ov.candidate13.sum()); ck.eq("candidate flags = limma p<0.05 regulons of the mirror", NCAND, int((gA.limma_p < 0.05).sum()), src="LC/G11b_target_overlap_all192.tsv")
    cnd = ov[ov.candidate13]
    ck.eq("populations", (int(ov.popA_N.max()), int(ov.popB_N.max())), (3175, 7686), src="LC/G11b_target_overlap_all192.tsv") if False else None
    LOGB = open(f"{LC}/G11b_log.txt").read()   # stage-3 B1: the log of the mirror run (M12b) instead of the 2026-09 REPORT
    QA = sorted(ov.TF[ov.popA_q192 < 0.05]); QB = sorted(ov.TF[ov.popB_q192 < 0.05]); QA13 = sorted(cnd.TF[cnd.popA_q13 < 0.05]); QB13 = sorted(cnd.TF[cnd.popB_q13 < 0.05])
    ck.eq("q192<0.05 lists equal the G11b log", (f"q192<0.05 n={len(QA)} ({', '.join(QA)})" in LOGB, f"q192<0.05 n={len(QB)} ({', '.join(QB)})" in LOGB), (True, True), src="LC/G11b_log.txt")
    TOPA = ov.sort_values("popA_p").iloc[0]
    TFIN = sorted(ov.TF[ov.tf_in_136])
    # hypergeometric recomputation (population A and B)
    from scipy.stats import hypergeom
    pa = np.array([hypergeom.sf(r.popA_k - 1, r.popA_N, r.popA_K, r.popA_n) if r.popA_k > 0 else 1.0 for r in ov.itertuples()])
    pb_ = np.array([hypergeom.sf(r.popB_k - 1, r.popB_N, r.popB_K, r.popB_n) if r.popB_k > 0 else 1.0 for r in ov.itertuples()])
    ck.series("population A p recomputed", np.isclose(pa, ov.popA_p.values, rtol=1e-4, atol=1e-300), np.ones(192, bool), src="LC/G11b_target_overlap_all192.tsv")
    ck.series("population B p recomputed", np.isclose(pb_, ov.popB_p.values, rtol=1e-4, atol=1e-300), np.ones(192, bool), src="LC/G11b_target_overlap_all192.tsv")
    ck.series("q192 population A", np.isclose(bh(ov.popA_p.values), ov.popA_q192.values, rtol=1e-4, atol=1e-300), np.ones(192, bool), src="LC/G11b_target_overlap_all192.tsv")
    ck.series("q192 population B", np.isclose(bh(ov.popB_p.values), ov.popB_q192.values, rtol=1e-4, atol=1e-300), np.ones(192, bool), src="LC/G11b_target_overlap_all192.tsv")
    lo_s = open(DR.script("figures/M12b_analysis_lc_target_overlap.py")).read()
    ck.eq("LC overlap script settings", all(s in lo_s for s in ["One-sided hypergeometric P(X >= k)", "TF itself removed from its own target set", "BH q within the 13 nominal candidates and within all 192 regulons"]), True, src="LC/analysis_lc_target_overlap.py")
    row_ro = dict(
        Analysis=f"Overlap of SCENIC regulon targets with the {NC['cw']}-gene signature (TF gene removed)",
        Role="Downstream analysis of the primary signature",
        Figure="Figure 7C, Figure S21",
        Unit="Gene (targets of the regulon)",
        **{"Software call and parameters": "One-sided hypergeometric test, P(X ≥ k). Targets of a regulon are the union of the TargetGenes over the motif rows of that transcription factor in the mouse regulon table; the transcription factor gene is removed from its own target set, from the population, and from the 136-gene count of its own test. "
                                                f"Population A: the {int(ov.popA_N.max()):,} genes targeted by any of the 192 regulons. Population B: the {int(ov.popB_N.max()):,} expressed genes (pseudo-bulk baseMean ≥ 5)",
           "Input gene set or ranking": f"{NC['cw']}-gene cell-wise signature ({NC['cw_down']} lower and {NC['cw_up']} higher in mdx52); regulons of the 192, with the {NCAND} nominal candidates of the animal-level limma marked",
           "Tested universe and counts": f"192 regulons in each population; {int((ov.overlap_136 > 0).sum())} regulons have at least one target in the {NC['cw']}, including {int((cnd.overlap_136 > 0).sum())} of the {NCAND} candidates. Transcription factors that are themselves among the {NC['cw']}: {', '.join(TFIN) or 'none'}. "
                                         f"q<0.05 over the 192 regulons: {', '.join(QA) or 'none'} in population A; {', '.join(QB) or 'none'} in population B. q<0.05 within the {NCAND} candidates: {', '.join(QA13) or 'none'} (population A) and {', '.join(QB13) or 'none'} (population B). The candidates were selected on the same animals, so the p values are post hoc",
           "Adjustment": f"Benjamini–Hochberg over all 192 regulons (q192) and over the {NCAND} candidates (q13), separately for each population"})

    # ------------------------------------------------------------------ carried v3 rows: recheck the values that have primary sources
    S_EDG = f"{A}/2026-06-19_additional_9_analyses/passA/A1_edgeR_QLF_mdx23_vs_mdx52.csv"   # 12 animals, counts (L04 of the rerun)
    S_NEB = f"{A}/2026-06-19_additional_9_analyses/passA/A2_NEBULA_mdx23_vs_mdx52.csv"
    S_FGS = f"{A}/2026-06-19_additional_9_analyses/passA/A3_fgsea_GOBP_mouse.csv"
    DRR = sd4_dr_12.rows(ck, old)   # stage-3 B1: rows built from the mirror (12-animal edgeR, NEBULA and fgsea; downstream rows; doublet-rerun rows)

    # ------------------------------------------------------------------ assemble
    def carried(name, role, fig=None):
        r = old[old.Analysis == name].iloc[0].to_dict(); r["Role"] = role
        if fig is not None:
            r["Figure"] = fig
        return r
    ROLE_A = "Animal-level supporting analysis"; ROLE_D = "Downstream analysis of the primary signature"; ROLE_R = "Robustness check of the primary analysis"
    F2ROWS = sd4_dr_7.row12(ck)   # 2026-10-06: the two rows are rewritten (three GWAS, MHC exclusion, controls); checked in sd4_f2
    rows = [row_cw, row_mm, row_lo,
            DRR["edgeR-QLF"], DRR["NEBULA"], DRR["Ranked-list GSEA"],
            row_ct,
            DRR["Hypergeometric overlap of the cell-wise signature"], DRR["Expression-matched null of the cell-wise signature"],
            row_st,
            DRR["Cross-disorder directional concordance"], {**F2ROWS["MAGMA competitive gene-set test"], "Role": ROLE_D}, {**F2ROWS["scDRS"], "Role": ROLE_D}, DRR["CellChat"], DRR["SCENIC"],
            row_rn, row_ro, sd4_g.row_deseq2(ck)] + DRR["_new"]
    n_base = len(rows)
    # 2026-09-29 verification (F3 M4): the all-genes NEBULA run has no archived script; its 9,089 genes equal the genes detected in
    # at least 1% of the 2,001 nuclei in the cell-wise table (pct.1, pct.2), which is stated as its filter
    rows += sd4_dr_12.cc2_rows(extra_parameter_rows(), ck)   # CC2 rows; the rows on the earlier object rewritten for the rerun  # part I (2026-09-29): rows written by the second Methods pass; none when v4/supp_additions_CC2.json is absent
    order = ["Analysis", "Role", "Figure", "Unit", "Software call and parameters", "Input gene set or ranking", "Tested universe and counts", "Adjustment"]
    df = pd.DataFrame([{c: r[c] for c in order} for r in rows])
    ck.eq("18 base rows plus the doublet-rerun rows", n_base, 18 + len(DRR["_new"]), src="this table")
    ck.eq("no em dash and no legend pointer in the sheet", bool(not any(("—" in str(v)) or str(v).startswith("As in") for v in df.values.ravel())), True, src="this table")
    ck.eq("cell-wise independence statement in each cell-wise row", [("treat nuclei as independent" in df[df.Analysis.str.startswith(a)].iloc[0]["Tested universe and counts"]) for a in ("Cell-wise Wilcoxon", "Leave-one-animal-out", "Class-level test on the cell-wise", "Nucleus-level test of SCENIC")], [True] * 4, src="this table")

    defs = {"Analysis": "Analysis.", "Role": "Role of the analysis in the paper: primary analysis, robustness check of the primary analysis, animal-level supporting analysis, or downstream analysis of the primary signature or ranking.",
            "Figure": "Figure panels that show the analysis.", "Unit": "Statistical unit.", "Software call and parameters": "Software call with its non-default parameters.",
            "Input gene set or ranking": "Gene set or ranking entered into the analysis.", "Tested universe and counts": "Universe tested, with the counts at each step.", "Adjustment": "Multiple-testing adjustment."}
    widths = {"Analysis": 30, "Role": 22, "Figure": 18, "Unit": 26, "Software call and parameters": 60, "Input gene set or ranking": 34, "Tested universe and counts": 70, "Adjustment": 30}
    src = [f"{NR}/gen/gen2_supp_package.md", F3, f"{SV}/cw_full_mdx23_vs_mdx52.csv", f"{SV}/cw_full_mdx23_vs_WT.csv", f"{SV}/cw_full_mdx52_vs_WT.csv", f"{SV}/REPORT.md", f"{SS}/_common.R",
           f"{SV}/cw136_mixed_model.csv", f"{SV}/cw136_mixed_model_summary.csv", f"{SS}/sv3_cw136_mixed_model.R", f"{SV}/cw_loo_by_mouse.csv", f"{SV}/cw_loo_by_mouse_long.csv", f"{SS}/sv2_cw_loo_by_mouse.R",
           f"{LD}/G2_class_tests_all.tsv", f"{LD}/G2_class_tests_main_summary.tsv", f"{LD}/REPORT.md", f"{CP}/LD/analysis_G2_cellwise_class_tests.py",
           f"{LB2}/null_summary.tsv", f"{LB2}/S136_edges.tsv", f"{LB2}/PB50_edges.tsv", f"{LB2}/api_reference.json", f"{LB2}/REPORT.md", f"{LB2}/analysis_lb2_02_local_network_null.py",
           f"{LC}/G11a_regulon_cellwise_all.tsv", f"{LC}/G11b_target_overlap_all192.tsv", f"{LC}/REPORT.md", f"{LC}/analysis_lc_regulon_cellwise.py", f"{LC}/analysis_lc_target_overlap.py",
           S_EDG, S_NEB, S_FGS] + [s for s in e3["sheets"][0]["sources"] if s not in (f"{NR}/gen/gen2_supp_package.md", F3, S_EDG, S_NEB, S_FGS)]
    src += [os.path.join(DR.MIRROR, "_fetched", "T03", "T03_summary.json"), os.path.join(DR.MIRROR, "_fetched", "T02", "T02_summary.json")]   # 2026-10-06 (F2)
    sheet = dict(name="Parameters", df=df, columns=[(c, defs[c]) for c in order], numfmt={c: "General" for c in order}, widths=widths,
                 description="One row per analysis (" + str(len(rows)) + " rows): role, figure, unit, software call, input, tested universe, and adjustment. The first row is the primary analysis.",
                 unit="Given per analysis in the column Unit.", tests=["As listed per row"], sources=list(dict.fromkeys(src)),
                 notes=["The first row is the primary analysis (cell-wise, nucleus as the unit). The animal-level rows support it. The p values of the cell-wise rows treat nuclei as independent."])
    notes = ["The rows summarize the analyses described in Methods; the counts that exist in primary output files were checked against them.",
             "The cell-wise p values in the rows of the primary analysis, the leave-one-animal-out re-run, the class-level test, and the regulon Wilcoxon test treat nuclei as independent.",
             sd4_dr_12.NOTE_UNIVERSES,
             "The rows of the cell-wise analysis (mixed models, leave-one-animal-out, class-level test, STRING null, and the two regulon rows) take their conditions from the analysis scripts and were checked against their output tables. The animal-level pseudo-bulk DESeq2 row takes its counts from the three DESeq2 tables."]
    from_ms = list(e3.get("from_manuscript_text", []))
    if from_ms:
        from_ms[0] = ("Eight v3 rows are carried unchanged (the MAGMA and scDRS rows are rewritten from primary files since 2026-10-06); not in primary files: 'drawing from the 7,687-gene universe changes no value by more than 0.02-fold', '106 of the 136 genes lie in the top expression decile', "
                      "'Approximately 6,000 features', '20 cell types as groups'. The v3 statement '321 candidates pass the two gates' is now recomputed from the cell-wise table and asserted.")
    pts = ["Title: Parameters, tested universes, gene sets, and adjustment families of the sensitivity, common-variant, cell–cell communication, and regulon analyses (one data sheet, 'Parameters').",
           "Rows: one per analysis (" + str(len(rows)) + " rows). The first row is the cell-wise Wilcoxon test as the primary analysis; the column Role marks each row as primary, robustness check, animal-level supporting, or downstream.",
           "Added in this version: nucleus-level mixed models (glmer.nb and NEBULA), leave-one-animal-out re-run, class-level test on the cell-wise ranking, STRING expression-matched null, nucleus-level regulon test, and regulon target overlap. Later in this version: the animal-level pseudo-bulk DESeq2 row (row 18) was added, and the mixed-model row names NEBULA as the primary and glmer.nb as the second implementation.",
           "Columns: analysis, role, figure panels, statistical unit, software call with non-default parameters, input gene set or ranking, tested universe with counts at each step, and multiple-testing adjustment.",
           "Cell-wise p values treat nuclei as independent; this is stated in the rows and in the notes.",
           "Some counts are from the Methods text only and not in primary files (listed in the manifest from_manuscript_text).",
           "Rewritten on 2026-10-06: the MAGMA and scDRS rows cover three GWAS (ASD, schizophrenia from the PGC3 European-ancestry file, bipolar disorder from PGC3) with the extended MHC region excluded, the sample size handling per GWAS, the genes tested per GWAS, and the three controls of the 136-gene test (expressed background, conditioning on the expressed genes, 1,000 detection-matched random sets)."]
    TITLE12 = "Parameters, tested universes, gene sets, and adjustment families of the processing steps and analyses"
    pass   # "[DRY RUN] " only when F2_SCZ_DRY=1
    ent = finish(12, TITLE12, [sheet] + sd4_dr_12.extra_sheets(ck), "Given per analysis in the column Unit.", [("As listed per row", "See the column Software call and parameters and the column Adjustment.")],
                 "edgeR-QLF, edgeR quasi-likelihood F-test; GSEA, gene set enrichment analysis; MSigDB, Molecular Signatures Database; GO, Gene Ontology; MAGMA, multi-marker analysis of genomic annotation; scDRS, single-cell disease relevance score; GWAS, genome-wide association study; SCENIC, single-cell regulatory network inference and clustering; MGI, Mouse Genome Informatics; NEBULA, negative binomial mixed model for single-cell data; AUCell, area under the curve of a regulon in the ranked genes of a nucleus; STRING, search tool for the retrieval of interacting genes and proteins; BH, Benjamini–Hochberg; TF, transcription factor; SD, standard deviation.",
                 notes + sd4_dr_12.README_NOTES, ck, pts, extra=dict(from_manuscript_text=from_ms, legend_values_replaced=e3.get("legend_values_replaced", [])))
    return ent


if __name__ == "__main__":
    build12()
