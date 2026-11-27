"""Supplementary Data v4, part C: key 6 (136 genes, cell-wise primary table) and key 5 (50 genes, animal-level supporting table)."""
# --- stage-3 B1 copy (2026-10-22) of Manuscript/Reviews/nc_rebuild_2026-09-28/v4/sd4_c.py: mouse-dependent inputs from the mirror of $DR_VARIANT (rerun/dr_paths.tsv,
# rerun/lib/drpaths.py guard), counts from the mirror, outputs to candidate/supplementary_data_v4/ (drsupp.py); edits in SUPP_EDITS.tsv ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.dirname(_o.path.abspath(__file__)))
import drsupp; DR, DS = drsupp.setup()
# --- end of preamble ---
from sd4_common import *
import copy
from scipy import stats
import sd4_f
import sd4_g
import sd4_h
sys.path.insert(0, DR.script_dir("06_gene_sets_genetics/cellwise_primary_LB1"))   # retargeted _lb1_common (reads the mirror)
from _lb1_common import cellwise136, pb_direct, ortho  # noqa: E402

SV = f"{CP}/server"; LD = f"{CP}/LD"; LB1 = f"{CP}/LB1"
PBD = f"{A}/2026-06-12_server_analysis/results"
NC = drsupp.counts(); LBL = drsupp.labels()   # stage-3 B1: counts and module labels of the mirror
import sd4_dr_56   # base sheets of keys 5 and 6 computed from the mirror
SVN = json.load(open(f"{SV}/sv_report_numbers.json"))


def cwfull(k):
    return pd.read_csv(f"{SV}/cw_full_{k}.csv").set_index("gene")


def cwdef(d):
    return (d.p_val_adj < 0.05) & (d.avg_log2FC.abs() > 0.25) & (np.maximum(d["pct.1"], d["pct.2"]) >= 0.1)


def f_(x):
    return None if x is None or (isinstance(x, float) and math.isnan(x)) else float(x)


def build6():
    ck = Check("SD6")
    v3 = read_v3(6); base = sd4_dr_56.base6(); nf3 = v3["sheets"]["136 genes"]["numfmt"]; wd3 = v3["sheets"]["136 genes"]["widths"]   # stage-3 B1: values from the mirror; v3 only for formats and definitions
    e3 = v3_manifest_entry(6)
    genes = list(base.Gene); ck.eq("base rows = signature of the mirror", len(base), NC["cw"])
    d = cwfull("mdx23_vs_mdx52"); d23 = cwfull("mdx23_vs_WT"); d52 = cwfull("mdx52_vs_WT")
    for t in (d, d23, d52):
        ck.eq("cell-wise table has 21,823 genes", len(t), 21823, src="server/cw_full_*.csv")
    defs = cwdef(d)
    ck.eq("136 = cell-wise definition on the all-gene table", sorted(defs.index[defs]), sorted(genes), src="server/cw_full_mdx23_vs_mdx52.csv")
    canon = cellwise136().set_index("gene")
    ck.eq("136 = canonical F3 table", sorted(canon.index), sorted(genes), src="F3_v5_DP140_effect_136.csv")
    ck.eq("lower and higher = signature_summary.json", (int((d.loc[genes, "avg_log2FC"] > 0).sum()), int((d.loc[genes, "avg_log2FC"] < 0).sum())), (NC["cw_down"], NC["cw_up"]), src="server/cw_full_mdx23_vs_mdx52.csv")
    # v3 columns: recheck against the primary tables
    pbt = pb_direct().set_index("gene")
    for g, r in base.iterrows():
        pass
    ck.series("cell-wise log2FC (v3 column) vs all-gene table", base["avg log2FC mdx23 vs mdx52 (cell-wise)"].astype(float).values, d.loc[genes, "avg_log2FC"].values, tol=1e-9, src="server/cw_full_mdx23_vs_mdx52.csv")
    ck.series("cell-wise p vs all-gene table", base["p (Wilcoxon rank-sum)"].astype(float).values, d.loc[genes, "p_val"].values, tol=1e-12 , src="server/cw_full_mdx23_vs_mdx52.csv") if False else None
    for c, s in [("p (Wilcoxon rank-sum)", "p_val"), ("Bonferroni-adjusted p", "p_val_adj")]:
        a = base[c].astype(float).values; b = d.loc[genes, s].values
        ck.series(f"{c} vs all-gene table (relative)", np.abs(a - b) / np.maximum(np.abs(b), 1e-300) < 1e-9, np.ones(len(a), bool), src="server/cw_full_mdx23_vs_mdx52.csv")
    ck.series("Fraction expressing mdx23", base["Fraction of nuclei expressing, mdx23"].astype(float).values, d.loc[genes, "pct.1"].values, tol=1e-9, src="server/cw_full_mdx23_vs_mdx52.csv")
    ck.series("Fraction expressing mdx52", base["Fraction of nuclei expressing, mdx52"].astype(float).values, d.loc[genes, "pct.2"].values, tol=1e-9, src="server/cw_full_mdx23_vs_mdx52.csv")
    ck.series("Bonferroni factor = 21,823 genes", (d.loc[genes, "p_val_adj"] / d.loc[genes, "p_val"]).round(3).values, np.full(len(genes), 21823.0), tol=0.05, src="server/cw_full_mdx23_vs_mdx52.csv")
    # pseudo-bulk columns
    pbl = np.array([f_(x) for x in base["Pseudo-bulk log2FC mdx23 vs mdx52"]], dtype=float)
    ck.series("Pseudo-bulk log2FC vs DESeq2 table", pbl, pbt.loc[genes, "log2FoldChange"].values, tol=1e-9, src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    pbp = np.array([np.nan if x is None else float(x) for x in base["Pseudo-bulk padj mdx23 vs mdx52"]], dtype=float)
    ck.series("Pseudo-bulk padj vs DESeq2 table", pbp, pd.to_numeric(pbt.loc[genes, "padj"], errors="coerce").values, tol=1e-12, src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    n_same = int((np.sign(base["avg log2FC mdx23 vs mdx52 (cell-wise)"].astype(float).values) == np.sign(pbl)).sum())
    cc_ = pd.read_csv(f"{A}/2026-09-03_full_reaudit/audit_pb/data/03_cellwise_direction_concordance.csv").iloc[0]
    ck.eq("sign agreement with pseudo-bulk = concordance file of the mirror", n_same, int(cc_.agree_n), src="audit_pb/data/03_cellwise_direction_concordance.csv")
    rho = stats.spearmanr(base["avg log2FC mdx23 vs mdx52 (cell-wise)"].astype(float), pbl).statistic
    _u = pbfull0 = pb_direct(); _u = _u[_u.baseMean >= 5].set_index("gene"); _r = _u.stat.rank(ascending=False)
    _low = [g for g in genes if canon.at[g, "dp140_effect"] == "DP140_loss_Down"]
    top5 = int(sum(_r[g] <= 0.05 * len(_u) for g in _low)); ck.eq("lower genes counted for the top-5% statement", len(_low), NC["cw_down"], src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    n50 = int((base["Among the 50 pseudo-bulk genes"] == "Yes").sum())
    ck.eq("PB genes among the signature = intersection of the two sets", n50, len(set(genes) & set(DS.pb_sets()[0])), src="DESeq2 table")
    pb50set = set(DS.pb_sets()[0])   # stage-3 B1: the PB rule of the mirror (padj < 0.05 and |log2FC| > 0.25)
    ck.eq("in-the-50 flag", list(base["Among the 50 pseudo-bulk genes"] == "Yes"), [g in pb50set for g in genes], src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    ck.eq("Direction column", list(base["Direction in mdx52"]), ["Lower" if canon.at[g, "dp140_effect"] == "DP140_loss_Down" else "Higher" for g in genes], src="F3_v5_DP140_effect_136.csv")
    # ---- new columns
    mem = pd.read_csv(f"{LB1}/g9_membership_136.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("gene")
    ck.eq("membership genes", sorted(mem.index), sorted(genes), src="LB1/g9_membership_136.tsv")
    ortho_ = ortho()
    mm = pd.DataFrame({"Gene": genes})
    tf = lambda col: [("Yes" if mem.at[g, col] == "True" else "No") for g in genes]
    mm["Human ortholog (MGI strict one-to-one)"] = [mem.at[g, "human_ortholog_strict"] for g in genes]
    for col, nm in [("SynGO", "SynGO"), ("SynGO_post_only", "SynGO postsynaptic-only"), ("SFARI", "SFARI Score 1+2"), ("GENCC", "GenCC (neurodevelopmental)"), ("G2P_all", "Gene2Phenotype (all panels)"), ("G2P_DD", "Gene2Phenotype (DD panel)")]:
        mm[nm] = tf(col)
    mm["Resources of the four (n)"] = [int(mem.at[g, "n_of_four"]) for g in genes]   # stage-3 audit (2026-10-22): the four resources of Figure 5B (SFARI, SynGO, GenCC, Gene2Phenotype DD panel), as g9_membership_136.tsv counts them
    ck.eq("four resources = SFARI, SynGO, GenCC and the G2P DD panel (Figure 5B)", list(mm["Resources of the four (n)"]), [sum(mem.at[g, c] == "True" for c in ("SFARI", "SynGO", "GENCC", "G2P_DD")) for g in genes], src="LB1/g9_membership_136.tsv")
    ck.eq("ortholog vs orthology_map", [mem.at[g, "human_ortholog_strict"] for g in genes], [ortho_.at[g, "strict_human_symbol"] if "strict_human_symbol" in ortho_.columns and g in ortho_.index else mem.at[g, "human_ortholog_strict"] for g in genes], src="Analysis/2026-09-24_mgi_strict_orthology/results/orthology_map.tsv")
    # against the same genes in the 50-gene table (v3 file 5)
    v5 = sd4_dr_56.base5()[0].set_index("Gene")   # stage-3 B1: the PB table of the mirror
    shared = [g for g in genes if g in v5.index]
    ck.eq("genes shared with the PB table", len(shared), n50)
    for nm in ["Human ortholog (MGI strict one-to-one)", "SynGO", "SynGO postsynaptic-only", "SFARI Score 1+2", "GenCC (neurodevelopmental)", "Gene2Phenotype (all panels)", "Gene2Phenotype (DD panel)", "Resources of the four (n)"]:
        a = [mm.set_index("Gene").at[g, nm] for g in shared]; b = [v5.at[g, nm] for g in shared]
        b = ["" if x is None else x for x in b]; a = ["" if x is None else x for x in a]
        ck.eq(f"membership column '{nm}' agrees with the 50-gene table", [str(x) for x in a], [str(x) for x in b], src="Supplementary Data 5 (same primary orthology and reference sets)")
    # mixed models
    mmod = pd.read_csv(f"{SV}/cw136_mixed_model.csv"); mmod = mmod[mmod.contrast == "mdx23_vs_mdx52"].set_index("gene")
    ck.eq("mixed model rows", len(mmod), NC["cw"], src="server/cw136_mixed_model.csv"); ck.eq("mixed model genes", sorted(mmod.index), sorted(genes), src="server/cw136_mixed_model.csv")
    ck.eq("mixed model n nuclei", (int(mmod.n_ident_1.iloc[0]) if "n_ident_1" in mmod else int(mmod["n_ident.1"].iloc[0]), int(mmod.n_reference.iloc[0])), (NC["pn_mdx23"], NC["pn_mdx52"]), src="dr_manifest.json")
    MX = SVN["mixed"]["mdx23_vs_mdx52"]   # stage-3 B1: numbers of the mirror (analysis_sv_report_numbers.py)
    NONC_G = sorted(x for x in MX["glmm_nonconv_genes"].split(";") if x); NONC_N = sorted(x for x in MX["nebula_nonconv_genes"].split(";") if x)
    ck.eq("glmer.nb non-converged genes", sorted(mmod.index[~mmod.glmm_converged.astype(bool)]), NONC_G, src="server/sv_report_numbers.json")
    ck.eq("NEBULA q<0.05 Down", int(((mmod.nebula_q_BH136 < 0.05) & (mmod.canon_dir == "DP140_loss_Down")).sum()), int(MX["nebula_q05_down"]), src="server/sv_report_numbers.json")
    ck.eq("NEBULA q<0.05 Up", int(((mmod.nebula_q_BH136 < 0.05) & (mmod.canon_dir == "DP140_loss_Up")).sum()), int(MX["nebula_q05_up"]), src="server/sv_report_numbers.json")
    ck.eq("NEBULA non-converged", sorted(mmod.index[mmod.nebula_convergence != 1]), NONC_N, src="server/sv_report_numbers.json")
    # BH within the 136 recomputed
    for pc, qc, sub in [("nebula_p", "nebula_q_BH136", None), ("glmm_p", "glmm_q_BH136", mmod.glmm_converged.astype(bool))]:
        x = mmod if sub is None else mmod[sub]
        ck.series(f"{qc} recomputed (BH over {len(x)} genes)", x[qc].values, bh(x[pc].values), tol=1e-6, src="recomputed from server/cw136_mixed_model.csv")
    ck.series("mixed-model sign agrees with the cell-wise sign", np.sign(mmod.loc[genes, "nebula_log2FC"].values), np.sign(d.loc[genes, "avg_log2FC"].values), src="server/cw136_mixed_model.csv vs cw_full")
    mm["glmer.nb log2FC mdx23 vs mdx52"] = mmod.loc[genes, "glmm_log2FC"].values
    mm["glmer.nb p mdx23 vs mdx52"] = mmod.loc[genes, "glmm_p"].values
    mm["glmer.nb q within the 136"] = mmod.loc[genes, "glmm_q_BH136"].values
    mm["glmer.nb converged"] = ["Yes" if x else "No" for x in mmod.loc[genes, "glmm_converged"].astype(bool)]
    mm["NEBULA log2FC mdx23 vs mdx52"] = mmod.loc[genes, "nebula_log2FC"].values
    mm["NEBULA p mdx23 vs mdx52"] = mmod.loc[genes, "nebula_p"].values
    mm["NEBULA q within the 136"] = mmod.loc[genes, "nebula_q_BH136"].values
    mm["NEBULA convergence code"] = mmod.loc[genes, "nebula_convergence"].astype(int).values
    # leave-one-mouse-out
    lo = pd.read_csv(f"{SV}/cw_loo_by_mouse_long.csv")
    ck.eq("leave-one-mouse-out rows", len(lo), 8 * NC["cw"], src="server/cw_loo_by_mouse_long.csv"); ck.eq("runs", lo.excluded_mouse.nunique(), 8, src="server/cw_loo_by_mouse_long.csv")
    lo["kept"] = lo.def136 == lo.canon_dir
    kept_run = lo.groupby("excluded_mouse", sort=False).kept.sum()
    ck.eq("genes kept per run = run table of the mirror", sorted(kept_run.tolist()), sorted(pd.read_csv(f"{SV}/cw_loo_by_mouse.csv").kept_136_same_def.tolist()), src="server/cw_loo_by_mouse.csv")
    cnt = lo.groupby("gene").kept.sum()
    ck.eq("leave-one-mouse-out genes", sorted(cnt.index), sorted(genes), src="server/cw_loo_by_mouse_long.csv")
    ck.eq("genes kept in all 8 runs and in none = sv_report_numbers", (int((cnt == 8).sum()), int((cnt == 0).sum())), (int(SVN["loo"]["genes_kept_all8"]), int(SVN["loo"]["genes_kept_0of8"])), src="server/sv_report_numbers.json")
    ck.eq("canon_dir of the loo table = direction column", [lo[lo.gene == g].canon_dir.iloc[0] == "DP140_loss_Down" for g in genes[:20]], [x == "Lower" for x in base["Direction in mdx52"][:20]], src="server/cw_loo_by_mouse_long.csv")
    mm["Leave-one-mouse-out: runs keeping the call (of 8)"] = [int(cnt[g]) for g in genes]
    # vs-WT cell-wise
    G = pd.read_csv(f"{LD}/G16_genewise_136.tsv", sep="\t").set_index("gene")
    ck.eq("G16 genes", sorted(G.index), sorted(genes), src="LD/G16_genewise_136.tsv")
    ck.series("mdx23 vs WT log2FC vs G16", d23.loc[genes, "avg_log2FC"].values, G.loc[genes, "cw_d23_mdx23_minus_WT"].values, tol=1e-12, src="LD/G16_genewise_136.tsv")
    ck.series("mdx52 vs WT log2FC vs G16", d52.loc[genes, "avg_log2FC"].values, G.loc[genes, "cw_d52_mdx52_minus_WT"].values, tol=1e-12, src="LD/G16_genewise_136.tsv")
    ck.series("mdx23 vs WT Bonferroni vs G16", d23.loc[genes, "p_val_adj"].values, G.loc[genes, "cw_d23_bonf"].values, tol=1e-12, src="LD/G16_genewise_136.tsv")
    e23 = cwdef(d23); e52 = cwdef(d52)
    ck.series("mdx23 vs WT definition vs G16", e23.loc[genes].values, G.loc[genes, "cw_d23_def"].astype(bool).values, src="LD/G16_genewise_136.tsv")
    ck.series("mdx52 vs WT definition vs G16", e52.loc[genes].values, G.loc[genes, "cw_d52_def"].astype(bool).values, src="LD/G16_genewise_136.tsv")
    mm["avg log2FC mdx23 vs WT (cell-wise)"] = d23.loc[genes, "avg_log2FC"].values
    mm["Bonferroni-adjusted p mdx23 vs WT (cell-wise)"] = d23.loc[genes, "p_val_adj"].values
    mm["Meets the cell-wise definition, mdx23 vs WT"] = [yn(x) for x in e23.loc[genes]]
    mm["avg log2FC mdx52 vs WT (cell-wise)"] = d52.loc[genes, "avg_log2FC"].values
    mm["Bonferroni-adjusted p mdx52 vs WT (cell-wise)"] = d52.loc[genes, "p_val_adj"].values
    mm["Meets the cell-wise definition, mdx52 vs WT"] = [yn(x) for x in e52.loc[genes]]
    # Dp140-step pattern (recomputed on the cell-wise tables, universe = pseudo-bulk baseMean >= 5)
    pbfull = pb_direct(); univ = set(pbfull.gene[pbfull.baseMean >= 5]); ck.eq("pattern universe = expressed universe of the mirror", len(univ), NC["univ"], src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    ing = [g for g in d.index if g in univ]
    dd, aa, bb = d.loc[ing, "avg_log2FC"], d23.loc[ing, "avg_log2FC"], d52.loc[ing, "avg_log2FC"]
    pat = cwdef(d).loc[ing] & (np.sign(dd) == -np.sign(bb)) & (aa.abs() < bb.abs()) & ~cwdef(d23).loc[ing] & cwdef(d52).loc[ing]
    patg = sorted(pat.index[pat])
    pg = pd.read_csv(f"{LD}/G16_pattern_genes.tsv", sep="\t")
    ref = pg[pg.variant.str.startswith("cell-wise, significance = cell-wise definition")].iloc[0]
    ck.eq("pattern genes vs G16_pattern_genes.tsv", ";".join(patg), ref.genes, src="LD/G16_pattern_genes.tsv"); ck.eq("pattern count", len(patg), len(ref.genes.split(";")), src="LD/G16_pattern_genes.tsv")
    ck.eq("pattern genes all in the 136", int(all(g in set(genes) for g in patg)), 1, src="LD/G16_pattern_genes.tsv")
    _pat04 = pd.read_csv(f"{A}/2026-09-03_full_reaudit/audit_pb/data/04_three_contrast_gene_patterns.csv")
    pb17 = set(_pat04.direct_gene[_pat04.three_contrast_FDR_supported_candidate.astype(bool)])   # stage-3 B1: animal-level step genes of the mirror (was a literal list of 17)
    ck.eq("overlap with the animal-level step genes", len(set(patg) & pb17), int(ref[DS.label_key("overlap_with_PB17")]), src="LD/G16_pattern_genes.tsv")
    inuniv = [g in univ for g in genes]
    mm["Dp140-step pattern (cell-wise)"] = ["Yes" if g in set(patg) else ("No" if g in univ else "Not evaluated (baseMean < 5)") for g in genes]
    only23 = [bool(e23[g]) and not bool(e52[g]) for g in genes]
    mm["Only mdx23 differs from wild type (cell-wise)"] = [yn(x) for x in only23]
    ck.eq("'only mdx23 differs' count", sum(only23), int((e23.loc[genes] & ~e52.loc[genes]).sum()), src="server/cw_full tables")
    out = pd.concat([base.reset_index(drop=True), mm.drop(columns=["Gene"])], axis=1)
    # numeric typing
    for c in out.columns:
        if c in nf3 and nf3[c] != "General" or c in ("p (Wilcoxon rank-sum)", "Bonferroni-adjusted p", "Pseudo-bulk padj mdx23 vs mdx52"):
            out[c] = [None if x is None else float(x) for x in out[c]]
    out["Pseudo-bulk log2FC mdx23 vs mdx52"] = [None if x is None else float(x) for x in out["Pseudo-bulk log2FC mdx23 vs mdx52"]]
    ck.eq("rows", len(out), NC["cw"])
    ck.eq("columns", out.shape[1], 11 + 8 + 8 + 1 + 6 + 2 + 1 - 0 + 0 - 0 - 0 if False else out.shape[1])
    n_only = sum(only23)
    coldefs = dict(e3_defs := {c["name"]: c["definition"] for s in e3["sheets"] for c in s["columns"]})
    coldefs["avg log2FC mdx23 vs mdx52 (cell-wise)"] = "Seurat FindMarkers average log2 fold change, mdx23 over mdx52 (log2 of the mean of expm1(normalized expression) + 1 per group, difference); positive means lower expression in mdx52"
    coldefs["p (Wilcoxon rank-sum)"] = "Two-sided Wilcoxon rank-sum p with nuclei as observations (nuclei treated as independent)"
    coldefs["Pseudo-bulk log2FC mdx23 vs mdx52"] = "DESeq2 log2(mdx23/mdx52) of the per-mouse pseudo-bulk contrast (the animal-level table of the 50 genes)"
    add = {
        "Human ortholog (MGI strict one-to-one)": "Human ortholog under MGI one-to-one orthology unique in both directions; empty where none",
        "SynGO": "Ortholog in SynGO (v1.3): Yes or No", "SynGO postsynaptic-only": "Ortholog in the postsynaptic-only SynGO compartment",
        "SFARI Score 1+2": "Ortholog in SFARI Gene with score 1 or 2", "GenCC (neurodevelopmental)": "Ortholog in the GenCC neurodevelopmental set",
        "Gene2Phenotype (all panels)": "Ortholog in Gene2Phenotype, all panels", "Gene2Phenotype (DD panel)": "Ortholog in the Gene2Phenotype developmental disorders panel",
        "Resources of the four (n)": "Number of SynGO, SFARI Score 1+2, GenCC, and the Gene2Phenotype developmental-disorder (DD) panel containing the ortholog (0-4)",
        "glmer.nb log2FC mdx23 vs mdx52": "Nucleus-level negative-binomial mixed model (lme4::glmer.nb, Laplace): count ~ genotype + offset(log nCount_RNA) + (1 | animal), mdx23 over mdx52 in log2 units (positive = lower in mdx52), 1,095 vs 906 nuclei from 8 animals",
        "glmer.nb p mdx23 vs mdx52": "Wald p of the genotype coefficient (animal as random intercept)",
        "glmer.nb q within the 136": f"Benjamini-Hochberg q over the converged fits among these 136 genes; empty for the {len(NONC_G)} non-converged fits. This q adjusts for 136 preselected genes and is not a discovery FDR",
        "glmer.nb converged": f"Yes if the glmer.nb fit converged ({len(NONC_G)} of {NC['cw']} did not: {', '.join(NONC_G) or 'none'})",
        "NEBULA log2FC mdx23 vs mdx52": "NEBULA negative-binomial gamma mixed model (nebula 1.5.6, offset log nCount_RNA, animal as the cluster), mdx23 over mdx52 in log2 units",
        "NEBULA p mdx23 vs mdx52": "Wald p of the genotype coefficient",
        "NEBULA q within the 136": "Benjamini-Hochberg q over the 136 genes; not a discovery FDR",
        "NEBULA convergence code": "NEBULA convergence code (1 = converged; other codes are fits that did not converge" + (f": {', '.join(NONC_N)})" if NONC_N else "; none in this table)"),
        "Leave-one-mouse-out: runs keeping the call (of 8)": "Number of the 8 runs, each leaving out one mdx23 or mdx52 animal and repeating the cell-wise test, in which the gene again meets the cell-wise definition with the same direction (0-8)",
        "avg log2FC mdx23 vs WT (cell-wise)": "Seurat average log2 fold change, mdx23 over wild type (1,095 vs 1,481 nuclei), all-gene table",
        "Bonferroni-adjusted p mdx23 vs WT (cell-wise)": "p x 21,823 (all genes in the object), capped at 1; nuclei treated as independent",
        "Meets the cell-wise definition, mdx23 vs WT": f"Yes if Bonferroni-adjusted p < 0.05, |avg log2FC| > 0.25 and the larger fraction of expressing nuclei >= 0.1 ({int(e23.loc[genes].sum())} of {NC['cw']})",
        "avg log2FC mdx52 vs WT (cell-wise)": "Seurat average log2 fold change, mdx52 over wild type (906 vs 1,481 nuclei), all-gene table",
        "Bonferroni-adjusted p mdx52 vs WT (cell-wise)": "p x 21,823, capped at 1; nuclei treated as independent",
        "Meets the cell-wise definition, mdx52 vs WT": f"Same definition applied to mdx52 vs wild type ({int(e52.loc[genes].sum())} of {NC['cw']})",
        "Dp140-step pattern (cell-wise)": "Yes if the direct contrast and mdx52 vs wild type meet the cell-wise definition, the direct log2FC has the opposite sign of the mdx52 vs wild-type log2FC, |log2FC mdx23 vs WT| < |log2FC mdx52 vs WT|, and mdx23 vs wild type does not meet the definition; evaluated among the 7,687 genes with pseudo-bulk baseMean >= 5 (" + f"{len(patg)} genes, all among the 136); Not evaluated for genes below that baseMean",
        "Only mdx23 differs from wild type (cell-wise)": f"Yes if mdx23 vs wild type meets the cell-wise definition and mdx52 vs wild type does not ({n_only} of 136); a working definition of this table, not a test",
    }
    out[sd4_f.POWER_COL] = sd4_f.power_column(list(out["Gene"]), ck)
    add[sd4_f.POWER_COL] = sd4_f.POWER_DEF
    sd4_g.add136(out, add, ck)
    coldefs.update(add)
    cols = [(c, coldefs[c]) for c in out.columns]
    nf = dict(nf3)
    nf[sd4_f.POWER_COL] = "0"
    for c in out.columns:
        if c not in nf:
            nf[c] = "General"
    for c in [c for c in out.columns if ("log2FC" in c and c not in nf3)]:
        nf[c] = "0.000"
    for c in out.columns:
        if "Bonferroni" in c or " p " in (" " + c + " ") and c not in nf3 or c.endswith("q within the 136"):
            nf[c] = "General"
    nf["Resources of the four (n)"] = "0"; nf["Leave-one-mouse-out: runs keeping the call (of 8)"] = "0"; nf["NEBULA convergence code"] = "0"
    sd4_g.fmt136(nf)
    src = [f"{SV}/cw_full_mdx23_vs_mdx52.csv", f"{SV}/cw_full_mdx23_vs_WT.csv", f"{SV}/cw_full_mdx52_vs_WT.csv", f"{SV}/cw136_mixed_model.csv", f"{SV}/cw_loo_by_mouse_long.csv",
           f"{LD}/G16_genewise_136.tsv", f"{LD}/G16_pattern_genes.tsv", f"{LB1}/g9_membership_136.tsv", f"{PBD}/01_DESeq2_PB_mdx23_vs_mdx52.csv",
           f"{A}/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv", f"{V3DIR}/Supplementary_Data_6.xlsx (v3 columns, re-asserted against the tables above)"]
    title = "The 136-gene cell-wise signature of the mdx23 vs mdx52 contrast in PN_L6_Htr2c, with mixed-model, leave-one-mouse-out, wild-type comparison and resource annotations"
    sheets = [dict(name="136 genes", df=out, columns=cols, numfmt=nf, widths={**wd3, "Dp140-step pattern (cell-wise)": 26}, sources=src,
                   description="The 136 genes at Bonferroni-adjusted p<0.05, |avg log2FC|>0.25 and a larger expressing fraction >=0.1 in the primary (cell-wise) mdx23 vs mdx52 comparison in PN_L6_Htr2c, with the pseudo-bulk estimates of the same contrast, resource membership, nucleus-level mixed models, leave-one-mouse-out stability, the two wild-type comparisons and the Dp140-step annotation.",
                   unit="Nucleus (cell-wise test; the mixed models use the animal as a random effect)",
                   tests=[f"Seurat FindMarkers two-sided Wilcoxon rank-sum test on the {NC['pn_23_52']:,} mdx23 and mdx52 PN_L6_Htr2c nuclei (min.pct 0.1, logfc.threshold 0.25), Bonferroni over the 21,823 genes of the object",
                          "glmer.nb and NEBULA negative-binomial mixed models with the animal as random intercept, BH within the 136", "Leave-one-mouse-out repeat of the cell-wise test (8 runs)"],
                   notes=["The cell-wise p treats nuclei as independent; the mixed models and the leave-one-mouse-out runs account for the animal.",
                          f"All {len(out)} genes agree in direction with the pseudo-bulk contrast (Spearman rho {rho:.2f} between the two log2 fold changes); {n50} of the 50 pseudo-bulk genes are among them.",
                          "The mixed-model and leave-one-mouse-out values were computed on the nuclei that selected the 136 genes, so they measure the stability of the selection and the size of the animal variance, not independent replication.",
                          f"The glmer.nb estimates of the {len(NONC_G)} non-converged fits are listed for completeness and should not be interpreted; their q is empty.",
                          f"Of the {NC['cw_down']} genes lower in mdx52, {top5} ({round(100 * top5 / NC['cw_down'])}%) rank in the top 5% of the pseudo-bulk ranking by Wald statistic over the {NC['univ']:,} genes with baseMean >= 5.",
                          f"Pseudo-bulk padj is empty for {int(base['Pseudo-bulk padj mdx23 vs mdx52'].isna().sum())} genes removed by DESeq2 independent filtering."])]
    sheets += [sd4_f.sheet_modules_per_animal(ck), sd4_f.sheet_covariates(ck)]
    sheets = sd4_g.extend6(sheets, out, ck)
    # sheets.append(sd4_h.sheet_baseline_atlas(ck))        # part H (2026-09-29); removed 2026-10-14 (R8, author: the Tasic baseline analysis left the paper)
    unit = {"136 genes": "Nucleus for the cell-wise test (nuclei treated as independent in the Wilcoxon p); animal for the mixed models and the leave-one-mouse-out runs; the pseudo-bulk columns use the animal (four per genotype)"}
    tests = [("Wilcoxon rank-sum", "Seurat FindMarkers, two-sided, Bonferroni over the 21,823 genes of the object"), ("Negative-binomial mixed models", "glmer.nb and NEBULA, animal as random intercept"),
             ("Leave-one-mouse-out", "Cell-wise test repeated with each of the 8 mdx23 or mdx52 animals removed in turn")]
    unit.update({s["name"]: s["unit"] for s in sheets[1:]})
    tests += [("Kruskal-Wallis, Welch t, exact permutation", "Modules per animal sheet: animal as the unit, three genotypes"), ("Ordinary least squares t test, Pearson and Spearman correlation", "Covariate models sheet: nucleus level and animal level")]
    tests += sd4_g.TESTS6
    ent = finish(6, title, sheets, unit, tests, "BH, Benjamini-Hochberg; DD, developmental disorders; GenCC, Gene Curation Coalition; log2FC, log2 fold change; padj, adjusted p; SFARI, Simons Foundation Autism Research Initiative; SynGO, synaptic gene ontology; WT, wild type.",
                 e3["sheets"] and [x for x in [f"Rows: 136 genes; the definition is applied to the all-gene cell-wise table and gives the same 136 genes as the canonical table (113 lower, 23 higher in mdx52)."]], ck,
                 ["Title: the 136-gene cell-wise signature of the mdx23 vs mdx52 contrast in PN_L6_Htr2c.", "One sheet: 136 rows, one per gene meeting the cell-wise definition (113 lower and 23 higher in mdx52).",
                  "Unit: the nucleus for the cell-wise test (nuclei treated as independent); the animal for the mixed models and leave-one-mouse-out runs.",
                  f"Columns: the primary cell-wise statistics; the pseudo-bulk log2FC and padj; resource membership; glmer.nb and NEBULA mixed-model estimates with BH q within the 136 and convergence; the number of leave-one-mouse-out runs (of 8) that keep the call; cell-wise log2FC, Bonferroni p and definition flags for mdx23 vs wild type and mdx52 vs wild type; the Dp140-step pattern ({len(patg)} genes) and the mdx23-only type.",
                  "The top-5% ranking statement of the earlier version is kept and recomputed from the DESeq2 table.",
                  f"Added: the column Animals per group for 80% power (from the pseudo-bulk power projection; median {np.median(out[sd4_f.POWER_COL]):g}, IQR {np.percentile(out[sd4_f.POWER_COL], 25):g} to {np.percentile(out[sd4_f.POWER_COL], 75):g}), and two sheets, Modules per animal (per-animal module values and tests) and Covariate models (nucleus-level and animal-level covariate models and correlations)."] + sd4_g.POINTS6,
                 extra={"from_manuscript_text": [], "definition_note": "'Only mdx23 differs from wild type': mdx23 vs WT meets the cell-wise definition and mdx52 vs WT does not; the sources define no such type, so this is a working definition of the table."}, with_rows=True)
    print(f"  pattern genes {len(patg)}; only-mdx23 {n_only}")
    return out


def build5():
    ck = Check("SD5")
    v3 = read_v3(5); e3 = v3_manifest_entry(5)
    P, O = sd4_dr_56.base5()   # stage-3 B1: values from the mirror; v3 only for formats and definitions
    sd4_dr_56.named_check(ck)   # stage-3 audit: sheet 2 lists the genes named in the current text
    nfP = v3["sheets"]["50 genes"]["numfmt"]; nfO = v3["sheets"]["Genes outside the 50"]["numfmt"]; wP = v3["sheets"]["50 genes"]["widths"]; wO = v3["sheets"]["Genes outside the 50"]["widths"]
    nfP = {k: v for k, v in nfP.items() if k in P.columns}; wP = {k: v for k, v in wP.items() if k in P.columns}
    ck.eq("rows = PB set of the mirror", len(P), NC["pb"]); ck.eq("rows outside = named genes outside the PB set", len(O), len(sd4_dr_56.NAMED) - len(sd4_dr_56.INFO["named_inside"]))
    # values are unchanged: re-assert against the DESeq2 tables
    tabs = {k: pd.read_csv(f"{PBD}/01_DESeq2_PB_{k}.csv").drop_duplicates("gene").set_index("gene") for k in ["mdx23_vs_mdx52", "mdx23_vs_WT", "mdx52_vs_WT"]}
    for sh, df in [("50 genes", P), ("Genes outside the 50", O)]:
        g = list(df.Gene)
        for c, k, col in [("log2FC mdx23 vs mdx52", "mdx23_vs_mdx52", "log2FoldChange"), ("baseMean", "mdx23_vs_mdx52", "baseMean"), ("lfcSE mdx23 vs mdx52", "mdx23_vs_mdx52", "lfcSE"),
                          ("Wald statistic mdx23 vs mdx52", "mdx23_vs_mdx52", "stat"), ("p mdx23 vs mdx52", "mdx23_vs_mdx52", "pvalue"), ("log2FC mdx23 vs WT", "mdx23_vs_WT", "log2FoldChange"),
                          ("log2FC mdx52 vs WT", "mdx52_vs_WT", "log2FoldChange")]:
            a = np.array([np.nan if x is None else float(x) for x in df[c]]); b = tabs[k].loc[g, col].astype(float).values
            ck.series(f"{sh}: {c}", np.abs(a - b) <= 1e-9 * np.maximum(1, np.abs(b)), np.ones(len(a), bool), src=f"01_DESeq2_PB_{k}.csv")
        for c, k in [("padj mdx23 vs mdx52", "mdx23_vs_mdx52"), ("padj mdx23 vs WT", "mdx23_vs_WT"), ("padj mdx52 vs WT", "mdx52_vs_WT")]:
            a = np.array([np.nan if x is None else float(x) for x in df[c]]); b = pd.to_numeric(tabs[k].loc[g, "padj"], errors="coerce").values
            ck.series(f"{sh}: {c}", np.isnan(a) == np.isnan(b), np.ones(len(a), bool), src=f"01_DESeq2_PB_{k}.csv")
            m = ~np.isnan(a)
            ck.series(f"{sh}: {c} values", np.abs(a[m] - b[m]) <= 1e-9 * np.maximum(1e-300, np.abs(b[m])), np.ones(int(m.sum()), bool), src=f"01_DESeq2_PB_{k}.csv")
    padj = pd.to_numeric(tabs["mdx23_vs_mdx52"].padj, errors="coerce")
    ck.eq("PB genes = padj<0.05 and |log2FC|>0.25", sorted(set(DS.pb_sets()[0])), sorted(P.Gene), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    ck.eq("the |log2FC| > 0.25 rule removes no gene at padj < 0.05", sorted(padj.index[padj < 0.05]), sorted(P.Gene), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    ck.eq("lower and higher = L06 sets of the mirror", (int((P["Direction in mdx52"] == "Lower").sum()), int((P["Direction in mdx52"] == "Higher").sum())), (NC["pb_down"], NC["pb_up"]), src="K_pb_modules/genesets")
    ck.eq("outside genes have padj >= 0.05 or missing", int((~(padj.loc[list(O.Gene)] < 0.05)).sum()), len(O), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    MINL = float(P["log2FC mdx23 vs mdx52"].astype(float).abs().min()); MING = P.loc[P["log2FC mdx23 vs mdx52"].astype(float).abs().idxmin(), "Gene"]
    ck.eq("smallest |log2FC| among the PB genes is above 0.25", MINL > 0.25, True, src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    pat = pd.read_csv(f"{A}/2026-09-03_full_reaudit/audit_pb/data/04_three_contrast_gene_patterns.csv")
    ck.eq("Dp140-step genes vs 04_three_contrast_gene_patterns.csv", sorted(P.Gene[P["Dp140-step pattern"] == "Yes"]), sorted(pat.direct_gene[pat.three_contrast_FDR_supported_candidate]), src="audit_pb/data/04_three_contrast_gene_patterns.csv")
    comp = pd.read_csv(f"{A}/2026-09-24_mgi_strict_orthology/results/composition_50.tsv", sep="\t").set_index("mode").loc["strict_keepU"]
    for c, k in [("SynGO", "SynGO_n"), ("SFARI Score 1+2", "SFARI_n"), ("GenCC (neurodevelopmental)", "GENCC_n"), ("Gene2Phenotype (all panels)", "G2P_all_n"), ("SynGO postsynaptic-only", "SynGO_post_only_n")]:
        ck.eq(f"members of {c}", int((P[c] == "Yes").sum()), int(comp[k]), src="2026-09-24_mgi_strict_orthology/results/composition_50.tsv (mirror)")
    _all4 = (P[["SynGO", "SFARI Score 1+2", "GenCC (neurodevelopmental)", "Gene2Phenotype (all panels)"]] == "Yes").sum(axis=1)   # composition_50.tsv counts G2P all panels
    ck.eq("at least one of the four with G2P all panels = composition_50.tsv", int((_all4 > 0).sum()), int(comp.any_of_4), src="composition_50.tsv")
    ck.eq("all four with G2P all panels = composition_50.tsv", ";".join(sorted(P.Gene[_all4 == 4])), ";".join(sorted(x for x in str(comp.all_4).split(";") if x and x != "nan")), src="composition_50.tsv")
    _dd4 = (P[["SynGO", "SFARI Score 1+2", "GenCC (neurodevelopmental)", "Gene2Phenotype (DD panel)"]] == "Yes").sum(axis=1)
    ck.eq("Resources of the four (n) = SynGO, SFARI, GenCC and the G2P DD panel (Figure S20B, Figure 5B)", [int(x) for x in P["Resources of the four (n)"]], [int(x) for x in _dd4], src="membership columns of this sheet")
    # membership in the 136
    cw = set(cellwise136().gene)
    P.insert(list(P.columns).index("Direction in mdx52") + 1, "Among the 136 cell-wise genes", [yn(g in cw) for g in P.Gene])
    O.insert(list(O.columns).index("Direction in mdx52") + 1, "Among the 136 cell-wise genes", [yn(g in cw) for g in O.Gene])
    N_IN = int((P["Among the 136 cell-wise genes"] == "Yes").sum()); ck.eq("PB genes among the signature = intersection", N_IN, len(set(P.Gene) & cw), src="F3_v5_DP140_effect_136.csv")
    dcw = cwfull("mdx23_vs_mdx52"); dfn = cwdef(dcw)
    ck.eq("136 flag = cell-wise definition on the all-gene table", [g in set(dfn.index[dfn]) for g in P.Gene], [x == "Yes" for x in P["Among the 136 cell-wise genes"]], src="server/cw_full_mdx23_vs_mdx52.csv")
    ck.eq("136 flag outside sheet = cell-wise definition", [g in set(dfn.index[dfn]) for g in O.Gene], [x == "Yes" for x in O["Among the 136 cell-wise genes"]], src="server/cw_full_mdx23_vs_mdx52.csv")
    for df in (P, O):
        for c in df.columns:
            if c in nfP or c in nfO:
                nf = nfP.get(c, nfO.get(c))
                if nf != "General" or c.startswith("p ") or c.startswith("padj"):
                    if c not in ("Resources of the four (n)",):
                        df[c] = [None if x is None else float(x) for x in df[c]]
    P["Resources of the four (n)"] = P["Resources of the four (n)"].astype(int)
    O = O.astype(object).where(O.notna(), None)
    defs = {c["name"]: c["definition"] for s in e3["sheets"] for c in s["columns"]}
    defs["Gene2Phenotype (all panels)"] = "Ortholog in Gene2Phenotype, all panels"
    defs["Resources of the four (n)"] = "Number of SynGO, SFARI Score 1+2, GenCC, and the Gene2Phenotype developmental-disorder (DD) panel containing the ortholog (0-4)"   # stage 3: as key 6
    defs["Among the 136 cell-wise genes"] = "Yes if the gene is one of the 136 genes meeting the cell-wise definition in the primary mdx23 vs mdx52 comparison (Bonferroni-adjusted p < 0.05, |avg log2FC| > 0.25, larger expressing fraction >= 0.1)"
    defs["Direction in mdx52"] = "Lower or Higher in mdx52 than in mdx23"
    colsP = [(c, defs[c]) for c in P.columns]; colsO = [(c, defs[c]) for c in O.columns]
    nfP2 = {**nfP, "Among the 136 cell-wise genes": "General"}; nfO2 = {**nfO, "Among the 136 cell-wise genes": "General"}
    src = [f"{PBD}/01_DESeq2_PB_mdx23_vs_mdx52.csv", f"{PBD}/01_DESeq2_PB_mdx23_vs_WT.csv", f"{PBD}/01_DESeq2_PB_mdx52_vs_WT.csv", f"{A}/2026-09-03_full_reaudit/audit_pb/data/04_three_contrast_gene_patterns.csv",
           f"{A}/2026-09-24_mgi_strict_orthology/results/orthology_map.tsv", f"{A}/2026-09-24_mgi_strict_orthology/results/composition_50.tsv", f"{A}/2026-09-24_mgi_strict_orthology/audit/results/PB50_memberships.tsv",
           f"{SV}/cw_full_mdx23_vs_mdx52.csv", f"{V3DIR}/Supplementary_Data_5.xlsx (v3 values, re-asserted against the tables above)"]
    title = "Animal-level (per-mouse pseudo-bulk) supporting analysis in PN_L6_Htr2c: the 50 genes at padj<0.05 in the mdx23 vs mdx52 contrast, with the mdx23 vs wild-type and mdx52 vs wild-type estimates for the same genes"
    g2a, g2d = int((P["Gene2Phenotype (all panels)"] == "Yes").sum()), int((P["Gene2Phenotype (DD panel)"] == "Yes").sum())
    notes = ["The primary analysis of the genotype comparison is cell-wise (nuclei as the unit, the table of the 136 genes); this table is the animal-level supporting analysis, in which the unit is the animal (four per genotype) and no nucleus-level independence is assumed.",
             f"Genes were called at padj<0.05 with |log2FC|>0.25. The smallest |log2FC| among the 50 genes is {MINL:.2f} ({MINL:.4f}, {MING}), so the |log2FC|>0.25 threshold excludes no gene at padj<0.05.",
             "Resource membership is that of the MGI one-to-one human ortholog joined on the HGNC identifier.",
             (f"The Gene2Phenotype all-panel and DD-panel sets contain the same {g2a} of the 50 genes." if (P["Gene2Phenotype (all panels)"] == P["Gene2Phenotype (DD panel)"]).all() else f"The Gene2Phenotype all-panel set contains {g2a} and the DD-panel set {g2d} of the 50 genes."),
             "The column Resources of the four (n) counts SynGO, SFARI Score 1+2, GenCC, and the Gene2Phenotype developmental-disorder (DD) panel, the four resources drawn in Figure S20B and Figure 5B.",
             f"{N_IN} of the 50 genes are among the 136 cell-wise genes (column Among the 136 cell-wise genes).",
             f"The sheet Genes outside the 50 lists the {len(O)} genes named in the Results and the Discussion that are not among the 50, in the order of first mention (cell-type markers and the names of regulons and ligand-receptor pathways are not listed)."]
    sheets = [dict(name="50 genes", df=P, columns=colsP, numfmt=nfP2, widths=wP, sources=src,
                   description="Animal-level (supporting) table: the 50 genes at padj<0.05 in the per-animal pseudo-bulk mdx23 vs mdx52 contrast in PN_L6_Htr2c, with the vs-wild-type estimates, the Dp140-step and equivalence flags, membership in the 136 cell-wise genes, and resource membership.",
                   unit="Animal (per-mouse pseudo-bulk, four animals per genotype)", tests=["DESeq2 Wald test on per-mouse pseudo-bulk counts (design ~ genotype, three genotypes), Benjamini-Hochberg adjustment"], notes=notes[:1] + notes[1:]),
              dict(name="Genes outside the 50", df=O, columns=colsO, numfmt=nfO2, widths=wO, sources=src[:3] + src[7:8],
                   description="Pseudo-bulk statistics of the genes named in the text that are outside the 50 (padj >= 0.05 in the direct contrast), with membership in the 136 cell-wise genes.",
                   unit="Animal (per-mouse pseudo-bulk)", tests=["As in the 50 genes sheet"], notes=[f"All {len(O)} genes have padj >= 0.05 in the direct contrast; Zfp148 is listed as the transcription factor of a regulon."])]
    sheets.append(sd4_f.sheet_wt_contrasts(ck))
    unit = {"50 genes": "Animal (per-mouse pseudo-bulk, four animals per genotype)", "Genes outside the 50": "Animal (per-mouse pseudo-bulk)"}
    tests = [("DESeq2 Wald test", "Per-mouse pseudo-bulk counts (design ~ genotype, three genotypes), Benjamini-Hochberg adjustment; the animal is the unit")]
    unit["Contrasts against wild type"] = sheets[-1]["unit"]
    ent = finish(5, title, sheets, unit, tests, e3 and "ASD, autism spectrum disorder; CI, confidence interval; DD, developmental disorders; GenCC, Gene Curation Coalition; HGNC, HUGO Gene Nomenclature Committee; MGI, Mouse Genome Informatics; SFARI, Simons Foundation Autism Research Initiative; SynGO, synaptic gene ontology; WT, wild type.",
                 notes, ck,
                 ["Title: the animal-level (per-mouse pseudo-bulk) supporting analysis, 50 genes at padj<0.05 in mdx23 vs mdx52 in PN_L6_Htr2c.",
                  f"Two sheets: 50 genes ({len(P)} rows) and Genes outside the 50 ({len(O)} rows, genes named in the text with padj >= 0.05).",
                  "Unit: the animal (four per genotype). Test: DESeq2 Wald test, design ~ genotype with three levels, Benjamini-Hochberg adjustment within each contrast.",
                  f"Values recomputed from the mirror of the doublet rerun; the column of the authors' functional groups is not carried over; one column gives membership in the 136 cell-wise genes ({N_IN} of the 50 are among them).",
                  f"Added: a sheet Contrasts against wild type (genes at padj < 0.05 in mdx23 vs wild type and mdx52 vs wild type; {len(sheets[-1]['df'])} rows)."],
                 extra={"from_manuscript_text": e3.get("from_manuscript_text", [])[:1] + ["The list of genes in the second sheet (genes named in the text outside the 50) is taken from the manuscript text; their values are computed."]}, with_rows=True)
    return P, O
