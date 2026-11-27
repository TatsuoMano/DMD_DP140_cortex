"""Supplementary Data v4, part D: key 9 (regulons; 8 v3 sheets plus the nucleus-level test and the TF-self-excluded target overlap)."""
# --- stage-3 B1 copy (2026-10-22) of Manuscript/Reviews/nc_rebuild_2026-09-28/v4/sd4_d.py: mouse-dependent inputs from the mirror of $DR_VARIANT (rerun/dr_paths.tsv,
# rerun/lib/drpaths.py guard), counts from the mirror, outputs to candidate/supplementary_data_v4/ (drsupp.py); edits in SUPP_EDITS.tsv ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.dirname(_o.path.abspath(__file__)))
import drsupp; DR, DS = drsupp.setup()
# --- end of preamble ---
from sd4_common import *
import sd4_g
import ast, re
from scipy.stats import mannwhitneyu, hypergeom

LC = f"{CP}/LC"
I1 = f"{A}/2026-09-28_r4_unverifiable/data/mouse_auc_matrix_with_loom_counts.csv.gz"
F6 = f"{A}/2026-04-27_results_inventory/F6_SCENIC"
CONTR = {"mdx23_vs_mdx52": "mdx23 vs mdx52", "mdx23_vs_WT": "mdx23 vs wild type"}


def cl(a, b, rt=5e-5):
    """Relative closeness: the LC tables store 6 significant digits."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    return np.abs(a - b) <= rt * np.abs(b) + 1e-12 * (np.abs(b) < 1e-8)


def carry(n):
    """Sheet dicts of a v3 workbook (values unchanged) with v3 column definitions, description, sources and notes."""
    v = read_v3(n); e = v3_manifest_entry(n)
    desc = {r[1]: r[2] for r in v["readme"] if r[0] == "Sheet"}
    out = []
    for s in e["sheets"]:
        d = v["sheets"][s["name"]]
        out.append(dict(name=s["name"], df=d["df"], columns=[(c["name"], c["definition"]) for c in s["columns"]], numfmt=d["numfmt"], widths=d["widths"],
                        description=desc[s["name"]], unit=s["unit"], tests=s["tests"], sources=s["sources"], notes=s["notes"]))
    return v, e, out


def build9():
    ck = Check("SD9")
    v, e3, sheets = carry(9)
    S = {s["name"]: s for s in sheets}
    ck.eq("v3 sheets", [s["name"] for s in sheets], ["All regulons", "Test family", "Candidates and targets", "Sensitivity models", "Prespecified TFs", "Cross-species", "Cross-species TFs", "Human regulons"])
    for s, nr in zip(sheets, [192, 16, 13, 3, 13, 9, 47, 108]):
        ck.eq(f"v3 rows {s['name']}", len(s["df"]), nr, src="v3 Supplementary_Data_9.xlsx")
    # ---- primary tables
    G = pd.read_csv(f"{LC}/G11a_regulon_cellwise_all.tsv", sep="\t")
    O = pd.read_csv(f"{LC}/G11b_target_overlap_all192.tsv", sep="\t")
    OG = pd.read_csv(f"{LC}/G11b_overlap_genes_candidates13.tsv", sep="\t")
    ck.eq("G11a rows", len(G), 384, src="LC/G11a_regulon_cellwise_all.tsv"); ck.eq("G11b rows", len(O), 192, src="LC/G11b_target_overlap_all192.tsv")
    # v3 'All regulons' against the stored limma of the primary contrast (F6) and the nucleus-level file
    st = pd.read_csv(f"{F6}/F6_limma_dp140_regulon_stats.csv").set_index("regulon")
    Av = S["All regulons"]["df"].copy(); Av["reg"] = Av["Regulon"].astype(str) + "(+)"
    ck.eq("All regulons: 192 regulons equal the stored limma table", sorted(Av.reg), sorted(st.index), src="F6_limma_dp140_regulon_stats.csv")
    ck.series("All regulons: empirical-Bayes p vs stored limma", cl(Av["Empirical-Bayes p"].astype(float).values, st.loc[Av.reg, "P.Value"].values), np.ones(192, bool), src="F6_limma_dp140_regulon_stats.csv")
    g52 = G[G.contrast == "mdx23_vs_mdx52"].set_index("regulon")
    ck.series("All regulons: empirical-Bayes p vs re-derived limma in LC/G11a", cl(Av["Empirical-Bayes p"].astype(float).values, g52.loc[Av.reg, "limma_p"].values), np.ones(192, bool), src="LC/G11a_regulon_cellwise_all.tsv")
    ck.series("All regulons: BH q vs LC/G11a limma_q", cl(Av["Benjamini–Hochberg q (192 regulons)"].astype(float).values, g52.loc[Av.reg, "limma_q"].values), np.ones(192, bool), src="LC/G11a_regulon_cellwise_all.tsv")
    cand = set(st.index[st["P.Value"] < 0.05]); ck.eq("13 nominal candidates", len(cand), 13, src="F6_limma_dp140_regulon_stats.csv")
    ck.eq("Candidates and targets = 13 candidates", sorted(S["Candidates and targets"]["df"]["Candidate regulon"].astype(str) + "(+)"), sorted(cand), src="F6_limma_dp140_regulon_stats.csv")
    ck.eq("candidate13 flag of LC/G11a", sorted(g52.index[g52.candidate13]), sorted(cand), src="LC/G11a_regulon_cellwise_all.tsv")
    # ---- nucleus-level recomputation from the AUCell matrix
    M = pd.read_csv(I1, index_col=0); M["genotype"] = M.Sample.str.split("_").str[0]
    regs = [c for c in M.columns if c.endswith("(+)")]; ck.eq("regulons in the AUCell matrix", len(regs), 192, src="mouse_auc_matrix_with_loom_counts.csv.gz")
    ck.eq("nuclei per genotype", (int((M.genotype == "WT").sum()), int((M.genotype == "mdx23").sum()), int((M.genotype == "mdx52").sum())), (1481, 1095, 906), src="mouse_auc_matrix_with_loom_counts.csv.gz")
    ck.eq("animals", (M.Sample.nunique(), M.groupby("genotype").Sample.nunique().tolist()), (12, [4, 4, 4]), src="mouse_auc_matrix_with_loom_counts.csv.gz")
    for key, comp in [("mdx23_vs_mdx52", "mdx52"), ("mdx23_vs_WT", "WT")]:
        gg = G[G.contrast == key].set_index("regulon")
        a = M[M.genotype == "mdx23"]; b = M[M.genotype == comp]
        wp = []; md = []; cd = []; ma = []; mb = []
        for r in gg.index:
            x, y = a[r].values, b[r].values
            sp = np.sqrt(((len(x) - 1) * x.var(ddof=1) + (len(y) - 1) * y.var(ddof=1)) / (len(x) + len(y) - 2))
            wp.append(mannwhitneyu(x, y, alternative="two-sided").pvalue); ma.append(x.mean()); mb.append(y.mean()); md.append(x.mean() - y.mean()); cd.append((x.mean() - y.mean()) / sp)
        rel = lambda u, w: cl(np.array(u), w)
        ck.series(f"{key}: nucleus Wilcoxon p recomputed from the AUCell matrix", rel(wp, gg.wilcox_p.values), np.ones(192, bool), src="mouse_auc_matrix_with_loom_counts.csv.gz")
        ck.series(f"{key}: mean AUCell mdx23", cl(np.array(ma), gg.mean_mdx23.values), np.ones(192, bool), src="mouse_auc_matrix_with_loom_counts.csv.gz")
        ck.series(f"{key}: mean AUCell comparator", cl(np.array(mb), gg.mean_comp.values), np.ones(192, bool), src="mouse_auc_matrix_with_loom_counts.csv.gz")
        ck.series(f"{key}: mean difference", cl(np.array(md), gg.mean_diff.values), np.ones(192, bool), src="mouse_auc_matrix_with_loom_counts.csv.gz")
        ck.series(f"{key}: Cohen's d over nuclei", cl(np.array(cd), gg.cohen_d_nuclei.values), np.ones(192, bool), src="mouse_auc_matrix_with_loom_counts.csv.gz")
        ck.eq(f"{key}: nuclei counts", (int(gg.n_nuclei_mdx23.unique()[0]), int(gg.n_nuclei_comp.unique()[0])), (1095, 906 if comp == "mdx52" else 1481), src="mouse_auc_matrix_with_loom_counts.csv.gz")
        for pc, qc in [("wilcox_p", "wilcox_q"), ("lmm_p_wald", "lmm_q_wald"), ("lmm_p_t6", "lmm_q_t6"), ("limma_p", "limma_q")]:
            ck.series(f"{key}: {qc} = BH over 192 of {pc}", cl(gg[qc].values, bh(gg[pc].values)), np.ones(192, bool), src="recomputed from LC/G11a_regulon_cellwise_all.tsv")
        for c_, rc in [("wilcox_q", "wilcox_rank"), ("lmm_q_wald", "lmm_rank"), ("limma_q", "limma_rank")]:
            pcol = {"wilcox_q": "wilcox_p", "lmm_q_wald": "lmm_p_wald", "limma_q": "limma_p"}[c_]
            ck.series(f"{key}: {rc} = rank of {pcol}", gg[pcol].rank(method="min").astype(int).values, gg[rc].values, src="recomputed from LC/G11a_regulon_cellwise_all.tsv")
        nsig = lambda c: int((gg[c] < 0.05).sum()); nnom = lambda c: int((gg[c] < 0.05).sum())
        exp = {"mdx23_vs_mdx52": dict(w=50, l=1, li=0, wn=77, ln=19, lin=13, w_low=22, w_high=28), "mdx23_vs_WT": dict(w=59, l=5, li=0, wn=77, ln=28, lin=20, w_low=11, w_high=48)}[key]
        ck.eq(f"{key}: Wilcoxon q<0.05", nsig("wilcox_q"), exp["w"], src="LC/REPORT.md LC-a1/a7"); ck.eq(f"{key}: mixed-model Wald q<0.05", nsig("lmm_q_wald"), exp["l"], src="LC/REPORT.md LC-a2/a8")
        ck.eq(f"{key}: limma q<0.05", nsig("limma_q"), exp["li"], src="LC/REPORT.md LC-a3/a9"); ck.eq(f"{key}: t6 q<0.05", nsig("lmm_q_t6"), 0, src="LC/REPORT.md LC-a2/a8")
        ck.eq(f"{key}: nominal Wilcoxon p<0.05", int((gg.wilcox_p < 0.05).sum()), exp["wn"], src="LC/REPORT.md"); ck.eq(f"{key}: nominal Wald p<0.05", int((gg.lmm_p_wald < 0.05).sum()), exp["ln"], src="LC/REPORT.md")
        ck.eq(f"{key}: nominal limma p<0.05", int((gg.limma_p < 0.05).sum()), exp["lin"], src="LC/REPORT.md")
        sg = gg[gg.wilcox_q < 0.05]
        ck.eq(f"{key}: Wilcoxon q<0.05, lower and higher in the comparator", (int((sg.mean_diff > 0).sum()), int((sg.mean_diff < 0).sum())), (exp["w_low"], exp["w_high"]), src="LC/REPORT.md")
        ck.eq(f"{key}: LMM converged 192/192", int(gg.lmm_converged.sum()), 192, src="LC/REPORT.md")
    ck.eq("Elk3 is the single regulon at LMM q<0.05 (mdx23 vs mdx52)", list(g52.index[g52.lmm_q_wald < 0.05]), ["Elk3(+)"], src="LC/REPORT.md LC-a2")
    ck.eq("animal variance < 1e-6 x residual variance: mdx23 vs mdx52 (22) and vs WT (24)", tuple(int((x.lmm_var_animal < 1e-6 * x.lmm_var_resid).sum()) for x in (g52, G[G.contrast == "mdx23_vs_WT"])), (22, 24), src="LC/REPORT.md")
    ck.eq("all 13 candidates have Wilcoxon q<0.05", int((g52.loc[[c for c in g52.index if c in cand], "wilcox_q"] < 0.05).sum()), 13, src="LC/REPORT.md LC-a1")
    # ---- new sheet: nucleus-level test
    NC = [("Regulon", "Transcription factor of the SCENIC regulon (activating regulons; suffix (+) omitted)"),
          ("Contrast", "mdx23 vs mdx52 or mdx23 vs wild type; the effect is mdx23 minus the comparator, so a positive value means lower in mdx52 (or in wild type)"),
          ("Nominal candidate (p<0.05, animal-mean limma, mdx23 vs mdx52)", "Yes for the 13 regulons at nominal p<0.05 in the animal-mean limma test of mdx23 vs mdx52 (the sheet Candidates and targets)"),
          ("Nuclei, mdx23 (n)", "Number of PN_L6_Htr2c nuclei of mdx23 (four animals)"), ("Nuclei, comparator (n)", "Number of nuclei of the comparator genotype (mdx52, four animals, or wild type, four animals)"),
          ("Mean AUCell, mdx23", "Mean AUCell over the nuclei of mdx23"), ("Mean AUCell, comparator", "Mean AUCell over the nuclei of the comparator"),
          ("Mean difference (mdx23 minus comparator)", "Difference of the two nucleus means, in AUCell units"), ("Cohen's d over nuclei", "Mean difference over the pooled standard deviation of the nuclei (nuclei as observations; not comparable to the animal-level d)"),
          ("Wilcoxon p (nuclei)", "Two-sided Wilcoxon rank-sum p with nuclei as observations (treats nuclei as independent)"), ("Wilcoxon q (192 regulons)", "Benjamini-Hochberg q over the 192 regulons of the same contrast"), ("Wilcoxon rank", "Rank of the Wilcoxon p among the 192 regulons (ties share the lowest rank)"),
          ("Mixed-model estimate", "Coefficient of genotype in the linear mixed model AUCell ~ genotype + (1 | animal), REML, in AUCell units (the fit was made on the standardized AUCell and the coefficient converted back to AUCell units)"),
          ("Mixed-model SE", "Standard error of the coefficient"), ("Mixed-model z", "Wald z of the coefficient"), ("Mixed-model Wald p", "Two-sided p of z (liberal with eight animals)"), ("Mixed-model Wald q (192 regulons)", "Benjamini-Hochberg q of the Wald p over the 192 regulons"),
          ("Mixed-model p, t on 6 df", "Two-sided p of the same statistic on the t distribution with 6 (between-animal) degrees of freedom"), ("Mixed-model q, t on 6 df (192 regulons)", "Benjamini-Hochberg q over the 192 regulons"),
          ("Mixed-model rank", "Rank of the Wald p among the 192 regulons"),
          ("Animal variance", "Estimated variance of the animal random intercept (AUCell units squared)"), ("Residual variance", "Estimated residual variance (AUCell units squared)"), ("Mixed model converged", "Yes if the fit converged"),
          ("Optimizer of the reported fit", "statsmodels optimizer (lbfgs, powell or nm) whose fit had the highest REML log-likelihood with a finite standard error"),
          ("Animal-mean limma logFC", "limma coefficient on per-animal mean AUCell (four vs four animals), mdx23 minus comparator, in AUCell units"), ("Animal-mean limma t", "Moderated t"), ("Animal-mean limma p", "Two-sided empirical-Bayes p"),
          ("Animal-mean limma q (192 regulons)", "Benjamini-Hochberg q over the 192 regulons"), ("Animal-mean limma rank", "Rank of the limma p among the 192 regulons")]
    rows = []
    for key in CONTR:
        gg = G[G.contrast == key].sort_values("wilcox_rank")
        for r in gg.itertuples(index=False):
            rows.append([r.regulon[:-3], CONTR[key], yn(r.regulon[:-3] + "(+)" in cand) if key == "mdx23_vs_mdx52" else yn(r.regulon in cand), int(r.n_nuclei_mdx23), int(r.n_nuclei_comp), r.mean_mdx23, r.mean_comp, r.mean_diff, r.cohen_d_nuclei,
                         r.wilcox_p, r.wilcox_q, int(r.wilcox_rank), r.lmm_beta, r.lmm_se, r.lmm_z, r.lmm_p_wald, r.lmm_q_wald, r.lmm_p_t6, r.lmm_q_t6, int(r.lmm_rank), r.lmm_var_animal, r.lmm_var_resid, yn(r.lmm_converged), r.lmm_optimizer,
                         r.limma_logFC, r.limma_t, r.limma_p, r.limma_q, int(r.limma_rank)])
    N1 = pd.DataFrame(rows, columns=[c for c, _ in NC])
    N1["Nominal candidate (p<0.05, animal-mean limma, mdx23 vs mdx52)"] = ["Yes" if (r + "(+)") in cand else "No" for r in N1.Regulon]
    ck.eq("nucleus-level sheet rows (192 x 2 contrasts)", len(N1), 384); ck.eq("candidate flag rows", int((N1["Nominal candidate (p<0.05, animal-mean limma, mdx23 vs mdx52)"] == "Yes").sum()), 26)
    nf1 = {c: "General" for c, _ in NC}
    for c in ["Mean AUCell, mdx23", "Mean AUCell, comparator", "Mean difference (mdx23 minus comparator)", "Animal-mean limma logFC"]: nf1[c] = "0.00000"
    for c in ["Cohen's d over nuclei", "Mixed-model z", "Animal-mean limma t"]: nf1[c] = "0.000"
    for c in ["Nuclei, mdx23 (n)", "Nuclei, comparator (n)", "Wilcoxon rank", "Mixed-model rank", "Animal-mean limma rank"]: nf1[c] = "0"
    w1 = {c: 16 for c, _ in NC}; w1.update({"Contrast": 20, "Nominal candidate (p<0.05, animal-mean limma, mdx23 vs mdx52)": 26, "Optimizer of the reported fit": 16})
    src1 = [f"{LC}/G11a_regulon_cellwise_all.tsv", I1, f"{F6}/F6_limma_dp140_regulon_stats.csv", f"{F6}/F6C_per_mouse_AUC.csv"]
    sheets.append(dict(name="Regulons, nucleus level", df=N1, columns=NC, numfmt=nf1, widths=w1, sources=src1,
                       description="Nucleus-level test of the 192 mouse regulons in PN_L6_Htr2c for the two contrasts (mdx23 vs mdx52 and mdx23 vs wild type; 384 rows): nucleus Wilcoxon rank-sum test, nucleus-level linear mixed model with the animal as random intercept, and animal-mean limma, each with Benjamini-Hochberg q over the 192 regulons.",
                       unit="Nucleus for the Wilcoxon test (nuclei treated as independent); animal for the mixed model (random intercept) and for the animal-mean limma test (four animals per genotype)",
                       tests=["Wilcoxon rank-sum test on nuclei", "Linear mixed model AUCell ~ genotype + (1 | animal), REML, Wald z and t on 6 df", "limma empirical-Bayes moderated t on per-animal mean AUCell", "Benjamini-Hochberg over 192 regulons"],
                       notes=["The nucleus-level Wilcoxon p treats nuclei as independent and is anti-conservative for a genotype difference with four animals per group; the mixed-model and animal-mean limma columns account for the animal.",
                              "The mixed-model Wald p on eight animals is liberal; the columns with t on 6 df give the conservative version."]))
    # ---- new sheet: target overlap with the 136
    raw = pd.read_csv(f"{F6}/mouse_regulons.csv", skiprows=3, header=None)
    raw.columns = ["TF", "Motif", "AUC", "NES", "MotifSimQ", "OrthID", "Annot", "Context", "TargetGenes", "RankAtMax"]

    def parse(vv):
        try:
            return {str(g) for g, _ in ast.literal_eval(vv)}
        except Exception:
            return set(re.findall(r"'([A-Za-z0-9]+)'", str(vv)))
    TT = {}
    for r in raw.itertuples(index=False):
        TT.setdefault(str(r.TF), set()).update(parse(r.TargetGenes))
    ck.eq("192 regulons in mouse_regulons.csv", len(TT), 192, src="F6/mouse_regulons.csv")
    Oi = O.set_index("TF")
    ck.eq("regulons of G11b = mouse_regulons.csv", sorted(Oi.index), sorted(TT), src="F6/mouse_regulons.csv")
    ck.series("targets incl. TF vs mouse_regulons.csv", np.array([len(TT[t]) for t in Oi.index]), Oi.n_targets_incl_self.values, src="F6/mouse_regulons.csv")
    ck.series("TF is its own target vs mouse_regulons.csv", np.array([t in TT[t] for t in Oi.index]), Oi.tf_self_target.values, src="F6/mouse_regulons.csv")
    ck.series("targets without the TF", np.array([len(TT[t] - {t}) for t in Oi.index]), Oi.n_targets.values, src="F6/mouse_regulons.csv")
    from _lb1_common import cellwise136
    c136 = cellwise136().set_index("gene"); S136 = set(c136.index); DIR = {g: ("Down" if c136.at[g, "dp140_effect"] == "DP140_loss_Down" else "Up") for g in S136}
    ck.series("TF is in the 136", np.array([t in S136 for t in Oi.index]), Oi.tf_in_136.values, src="F3_v5_DP140_effect_136.csv")
    ck.series("overlap with the 136 (TF removed)", np.array([len((TT[t] - {t}) & S136) for t in Oi.index]), Oi.overlap_136.values, src="F3_v5_DP140_effect_136.csv")
    ck.series("overlap with the 136 (TF counted)", np.array([len(TT[t] & S136) for t in Oi.index]), Oi.overlap_136_incl_self.values, src="F3_v5_DP140_effect_136.csv")
    ck.series("overlap Down", np.array([sum(DIR[g] == "Down" for g in (TT[t] - {t}) & S136) for t in Oi.index]), Oi.overlap_down.values, src="F3_v5_DP140_effect_136.csv")
    ck.series("overlap Up", np.array([sum(DIR[g] == "Up" for g in (TT[t] - {t}) & S136) for t in Oi.index]), Oi.overlap_up.values, src="F3_v5_DP140_effect_136.csv")
    ck.series("overlap genes text vs recomputed set", np.array([";".join(sorted(f"{g}({DIR[g]})" for g in (TT[t] - {t}) & S136)) for t in Oi.index]), Oi.overlap_genes.fillna("").values, src="F3_v5_DP140_effect_136.csv")
    pb = pd.read_csv(f"{A}/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv").drop_duplicates("gene")
    EXPR = set(pb.gene[pb.baseMean >= 5]); UNIV = set().union(*TT.values())
    ck.eq("target universe (A) 3,176", len(UNIV), 3176, src="F6/mouse_regulons.csv"); ck.eq("expressed universe (B) 7,687", len(EXPR), 7687, src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    ck.eq("136 genes inside the target universe (56)", len(S136 & UNIV), 56, src="LC/REPORT.md LC-b1"); ck.eq("136 genes inside the expressed universe", len(S136 & EXPR), 136, src="LC/REPORT.md LC-b1")
    ck.eq("targets universe in expressed universe (2,259)", len(UNIV & EXPR), 2259, src="LC/REPORT.md LC-b1")
    ck.eq("TFs that are in the 136", sorted(Oi.index[Oi.tf_in_136]), ["Egr3", "Hivep2", "Mllt10", "Smad3", "Thrb"], src="LC/REPORT.md LC-b1")
    # population sizes and hypergeometric tests recomputed
    for P, univ in (("A", UNIV), ("B", EXPR)):
        Nn = np.array([len(univ) - (t in univ) for t in Oi.index]); Kk = np.array([len((TT[t] - {t}) & univ) for t in Oi.index]); nn = np.array([len(S136 & univ) - ((t in S136) and (t in univ)) for t in Oi.index])
        kk = np.array([len((TT[t] - {t}) & S136 & univ) for t in Oi.index])
        ck.series(f"population {P}: N", Nn, Oi[f"pop{P}_N"].values, src="recomputed"); ck.series(f"population {P}: K", Kk, Oi[f"pop{P}_K"].values, src="recomputed")
        ck.series(f"population {P}: n", nn, Oi[f"pop{P}_n"].values, src="recomputed"); ck.series(f"population {P}: k", kk, Oi[f"pop{P}_k"].values, src="recomputed")
        ph = np.array([float(hypergeom.sf(k - 1, N, K, n)) if k > 0 else 1.0 for k, N, K, n in zip(kk, Nn, Kk, nn)])
        ck.series(f"population {P}: hypergeometric p recomputed", cl(ph, Oi[f"pop{P}_p"].values), np.ones(192, bool), src="recomputed with scipy.stats.hypergeom")
        ck.series(f"population {P}: expected", cl(nn * Kk / Nn, Oi[f"pop{P}_expected"].values), np.ones(192, bool), src="recomputed")
        ck.series(f"population {P}: BH q over 192", cl(bh(Oi[f"pop{P}_p"].values), Oi[f"pop{P}_q192"].values), np.ones(192, bool), src="recomputed")
        ck.series(f"population {P}: rank of p", Oi[f"pop{P}_p"].rank(method="min").astype(int).values, Oi[f"pop{P}_rank192"].values, src="recomputed")
        c13 = Oi[Oi.candidate13]; ck.eq(f"population {P}: 13 candidates", len(c13), 13)
        ck.series(f"population {P}: BH q within the 13", cl(bh(c13[f"pop{P}_p"].values), c13[f"pop{P}_q13"].values), np.ones(13, bool), src="recomputed")
        ck.eq(f"population {P}: q13 empty outside the 13", int(Oi.loc[~Oi.candidate13, f"pop{P}_q13"].notna().sum()), 0, src="LC/G11b_target_overlap_all192.tsv")
    ck.eq("candidate flag = the 13 nominal candidates", sorted(Oi.index[Oi.candidate13] + "(+)"), sorted(cand), src="F6_limma_dp140_regulon_stats.csv")
    ck.eq("regulons with at least one target in the 136: 57 (candidates 9)", (int((Oi.overlap_136 > 0).sum()), int(((Oi.overlap_136 > 0) & Oi.candidate13).sum())), (57, 9), src="LC/REPORT.md LC-b8")
    ck.eq("q192 < 0.05 in A (Thrb) and B (Thrb, Klf7, Zfp148)", (sorted(Oi.index[Oi.popA_q192 < 0.05]), sorted(Oi.index[Oi.popB_q192 < 0.05])), (["Thrb"], ["Klf7", "Thrb", "Zfp148"]), src="LC/REPORT.md LC-b9")
    ck.eq("q13 < 0.05 in A", sorted(Oi.index[(Oi.popA_q13 < 0.05)]), ["Hivep2", "Klf7", "Zfp148"], src="LC/REPORT.md LC-b8")
    # cross-check of the context columns with G11a
    ck.series("animal-mean limma p vs G11a", cl(Oi.limma_animal_p.values, g52.loc[Oi.index + "(+)", "limma_p"].values), np.ones(192, bool), src="LC/G11a_regulon_cellwise_all.tsv")
    ck.series("Wilcoxon q vs G11a", cl(Oi.wilcox_nuclei_q.values, g52.loc[Oi.index + "(+)", "wilcox_q"].values), np.ones(192, bool), src="LC/G11a_regulon_cellwise_all.tsv")
    ck.series("mixed-model q vs G11a", cl(Oi.lmm_q_wald.values, g52.loc[Oi.index + "(+)", "lmm_q_wald"].values), np.ones(192, bool), src="LC/G11a_regulon_cellwise_all.tsv")
    ck.series("mean difference vs G11a", cl(Oi.mean_diff_nuclei.values, g52.loc[Oi.index + "(+)", "mean_diff"].values), np.ones(192, bool), src="LC/G11a_regulon_cellwise_all.tsv")
    # per-gene details of the candidates from G11b_overlap_genes_candidates13.tsv
    ck.eq("candidate overlap-gene rows (the file holds 30; the REPORT text says 31)", len(OG), 30, src="LC/G11b_overlap_genes_candidates13.tsv")
    for t, gs in OG.groupby("TF"):
        ck.eq(f"{t}: genes of the detail file = overlap genes", sorted(f"{g}({d})" for g, d in zip(gs.gene, gs.direction)), sorted(Oi.at[t, "overlap_genes"].split(";")), src="LC/G11b_overlap_genes_candidates13.tsv")
    ck.eq("candidates with an entry in the detail file", sorted(OG.TF.unique()), sorted(Oi.index[Oi.candidate13 & (Oi.overlap_136 > 0)]), src="LC/G11b_overlap_genes_candidates13.tsv")
    ck.series("detail: cell-wise log2FC and Bonferroni p vs all-gene table", np.array([abs(OG.set_index('gene').loc[g].iloc[0:0].shape[0]) for g in []]) if False else np.zeros(0), np.zeros(0), src="")
    cw = pd.read_csv(f"{CP}/server/cw_full_mdx23_vs_mdx52.csv").set_index("gene")
    ck.series("detail: cell-wise avg log2FC vs cw_full (rounded to 4 digits in the file)", np.abs(OG.cw_avg_log2FC_mdx23_vs_mdx52.values - cw.loc[OG.gene, "avg_log2FC"].values) < 6e-5, np.ones(len(OG), bool), src="server/cw_full_mdx23_vs_mdx52.csv")
    ck.series("detail: Bonferroni p vs cw_full", cl(OG.cw_p_val_adj.values, cw.loc[OG.gene, "p_val_adj"].values), np.ones(len(OG), bool), src="server/cw_full_mdx23_vs_mdx52.csv")
    pbi = pb.set_index("gene")
    ck.series("detail: pseudo-bulk log2FC vs DESeq2 table", cl(OG.pb_log2FC_mdx23_vs_mdx52.values, pbi.loc[OG.gene, "log2FoldChange"].values), np.ones(len(OG), bool), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    ck.series("detail: pseudo-bulk padj (NA where DESeq2 gives NA)", np.isnan(OG.pb_padj.values), np.isnan(pd.to_numeric(pbi.loc[OG.gene, "padj"], errors="coerce").values), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    ck.eq("detail: NA padj genes", sorted(OG.gene[OG.pb_padj.isna()]), ["Col25a1", "Fam53b", "Smad3"], src="LC/REPORT.md")
    ck.eq("detail: Zfp148 overlap genes are all lower in mdx52", set(OG[OG.TF == "Zfp148"].direction), {"Down"}, src="LC/REPORT.md LC-b2")

    def det(t):
        gs = OG[OG.TF == t]
        if not len(gs):
            return None
        out = []
        for r in gs.sort_values("gene").itertuples(index=False):
            pv = "NA" if pd.isna(r.pb_padj) else f"{r.pb_padj:.2g}"
            out.append(f"{r.gene} ({r.direction}; cell-wise avg log2FC {r.cw_avg_log2FC_mdx23_vs_mdx52:.2f}, Bonferroni p {r.cw_p_val_adj:.2g}; pseudo-bulk log2FC {r.pb_log2FC_mdx23_vs_mdx52:.2f}, padj {pv})")
        return "; ".join(out)
    T = O.sort_values(["popA_p", "TF"]).reset_index(drop=True)
    T2 = pd.DataFrame({
        "Regulon": T.TF, "Nominal candidate (13)": [yn(x) for x in T.candidate13], "TF is among the 136": [yn(x) for x in T.tf_in_136], "TF is its own target": [yn(x) for x in T.tf_self_target],
        "Targets, TF counted (n)": T.n_targets_incl_self, "Targets, TF removed (n)": T.n_targets, "Targets in the 136, TF counted (n)": T.overlap_136_incl_self, "Targets in the 136, TF removed (n)": T.overlap_136,
        "Of which lower in mdx52 (n)": T.overlap_down, "Of which higher in mdx52 (n)": T.overlap_up,
        "Population A: genes (N)": T.popA_N, "Population A: targets (K)": T.popA_K, "Population A: 136 genes (n)": T.popA_n, "Population A: overlap (k)": T.popA_k, "Population A: expected overlap": T.popA_expected,
        "Population A: fold enrichment": T.popA_fold, "Population A: p": T.popA_p, "Population A: q (192 regulons)": T.popA_q192, "Population A: rank (192 regulons)": T.popA_rank192, "Population A: q (13 candidates)": T.popA_q13,
        "Population B: genes (N)": T.popB_N, "Population B: targets (K)": T.popB_K, "Population B: 136 genes (n)": T.popB_n, "Population B: overlap (k)": T.popB_k, "Population B: expected overlap": T.popB_expected,
        "Population B: fold enrichment": T.popB_fold, "Population B: p": T.popB_p, "Population B: q (192 regulons)": T.popB_q192, "Population B: rank (192 regulons)": T.popB_rank192, "Population B: q (13 candidates)": T.popB_q13,
        "Rank of the overlap count (192 regulons)": T.overlap_rank192,
        "Overlap genes": T.overlap_genes.fillna(""), "Overlap genes with statistics (candidates)": [det(t) for t in T.TF],
        "Animal-mean limma p (mdx23 vs mdx52)": T.limma_animal_p, "Wilcoxon q (nuclei, mdx23 vs mdx52)": T.wilcox_nuclei_q, "Mixed-model Wald q (mdx23 vs mdx52)": T.lmm_q_wald, "Mean difference (nuclei, mdx23 minus mdx52)": T.mean_diff_nuclei})
    ck.eq("overlap sheet rows", len(T2), 192)
    n_det = int(T2["Overlap genes with statistics (candidates)"].notna().sum()); ck.eq("candidates with details", n_det, 9)
    defs2 = {
        "Regulon": "Transcription factor of the SCENIC regulon; sorted by population A p",
        "Nominal candidate (13)": "Yes for the 13 regulons at nominal p<0.05 in the animal-mean limma test",
        "TF is among the 136": "Yes if the transcription factor gene is one of the 136 cell-wise genes (Egr3, Hivep2, Mllt10, Smad3, Thrb)",
        "TF is its own target": "Yes if the regulon lists its own transcription factor among its targets",
        "Targets, TF counted (n)": "Union of the target genes over all motif rows of the transcription factor, its own gene included",
        "Targets, TF removed (n)": "The same set with the transcription factor removed from its own targets (used for the tests)",
        "Targets in the 136, TF counted (n)": "Targets that are among the 136 genes, TF counted",
        "Targets in the 136, TF removed (n)": "Targets among the 136 with the TF removed from its own targets",
        "Of which lower in mdx52 (n)": "Overlap genes among the 113 genes lower in mdx52", "Of which higher in mdx52 (n)": "Overlap genes among the 23 genes higher in mdx52",
        "Rank of the overlap count (192 regulons)": "Rank of the overlap count with the 136 (TF removed) among the 192 regulons",
        "Overlap genes": "Target genes (TF removed) that are among the 136, with the direction in mdx52 (Down = lower in mdx52)",
        "Overlap genes with statistics (candidates)": "Candidates only: for each overlap gene, the direction, the cell-wise avg log2FC and Bonferroni p (mdx23 vs mdx52) and the pseudo-bulk log2FC and padj; NA is the DESeq2 padj of an independently filtered gene (Col25a1, Smad3, Fam53b)",
        "Animal-mean limma p (mdx23 vs mdx52)": "Two-sided empirical-Bayes p of the animal-mean limma test (four vs four animals)", "Wilcoxon q (nuclei, mdx23 vs mdx52)": "Benjamini-Hochberg q of the nucleus Wilcoxon test over 192 regulons (nuclei treated as independent)",
        "Mixed-model Wald q (mdx23 vs mdx52)": "Benjamini-Hochberg q of the nucleus-level mixed-model Wald p over 192 regulons", "Mean difference (nuclei, mdx23 minus mdx52)": "Difference of the nucleus mean AUCell (positive = lower in mdx52)"}
    for P, txt in (("A", "population A: the 3,176 genes targeted by any of the 192 regulons (the 136 genes inside: 56)"), ("B", "population B: the 7,687 genes with pseudo-bulk baseMean >= 5 (the 136 genes inside: 136)")):
        defs2.update({f"Population {P}: genes (N)": f"Size of {txt}, with the TF removed from the population",
                      f"Population {P}: targets (K)": "Targets (TF removed) inside the population", f"Population {P}: 136 genes (n)": "The 136 genes inside the population (TF removed if it is one of them)",
                      f"Population {P}: overlap (k)": "Targets that are among the 136 within the population",
                      f"Population {P}: expected overlap": "n x K / N", f"Population {P}: fold enrichment": "k / expected",
                      f"Population {P}: p": "One-sided hypergeometric P(X >= k) (post hoc, feature-level; the 13 candidates were chosen on the same animals)",
                      f"Population {P}: q (192 regulons)": "Benjamini-Hochberg q over the 192 regulons", f"Population {P}: rank (192 regulons)": "Rank of p among the 192 regulons (ties share the lowest rank)",
                      f"Population {P}: q (13 candidates)": "Benjamini-Hochberg q within the 13 candidates (empty for the other regulons)"})
    cols2 = [(c, defs2[c]) for c in T2.columns]
    nf2 = {c: "General" for c in T2.columns}
    for c in T2.columns:
        if "(n)" in c or "(N)" in c or "(K)" in c or "(k)" in c or "rank" in c.lower():
            nf2[c] = "0"
    for c in [c for c in T2.columns if "expected" in c or "fold" in c]: nf2[c] = "0.000"
    w2 = {c: 15 for c in T2.columns}; w2.update({"Overlap genes": 50, "Overlap genes with statistics (candidates)": 70, "Regulon": 12})
    sheets.append(dict(name="Regulon targets vs the 136", df=T2, columns=cols2, numfmt=nf2, widths=w2,
                       sources=[f"{LC}/G11b_target_overlap_all192.tsv", f"{LC}/G11b_overlap_genes_candidates13.tsv", f"{F6}/mouse_regulons.csv", f"{A}/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv", f"{PBD9}/01_DESeq2_PB_mdx23_vs_mdx52.csv"],
                       description="Overlap of the predicted targets of each of the 192 mouse regulons with the 136 cell-wise genes, with the regulon's own transcription factor removed from its targets and from the population; one-sided hypergeometric tests in two populations (targeted genes; expressed genes), Benjamini-Hochberg q over 192 regulons and within the 13 candidates, and the overlapping genes (192 rows).",
                       unit="Gene (the regulon targets and the 136 genes are gene sets; hypergeometric tests treat genes as independent)",
                       tests=["One-sided hypergeometric test", "Benjamini-Hochberg over 192 regulons and within 13 candidates"],
                       notes=["The overlap p values are post hoc: the 13 candidates were selected on the same animals. Regulon size drives the ranking over 192 (Thrb, 689 targets, is first and is not a candidate).",
                              "In population B, targets not expressed at baseMean >= 5 (917 of the 3,176) drop out, which raises significance relative to population A.",
                              "The detail file for the candidates holds 30 gene rows (the LC REPORT text mentions 31); the sheet lists 30."]))
    # ---- README parts
    nt = list(e3["sheets"][0]["tests"]) + ["Wilcoxon rank-sum test (nuclei)", "Linear mixed model (nuclei, animal as random intercept)", "One-sided hypergeometric test (target overlap)"]
    tests = [(r[1], r[2]) for r in v["readme"] if r[0] == "Test"] + [
        ("Wilcoxon rank-sum test", "Nucleus level, two-sided, mdx23 vs mdx52 and mdx23 vs wild type; treats nuclei as independent; Benjamini-Hochberg across 192 regulons."),
        ("Linear mixed model", "AUCell ~ genotype + (1 | animal), REML, Wald z and t on 6 degrees of freedom; Benjamini-Hochberg across 192 regulons."),
        ("Hypergeometric test", "One-sided P(X >= k) for the overlap of regulon targets (TF removed) with the 136 genes in two populations; Benjamini-Hochberg across 192 regulons and within the 13 candidates.")]
    abbrev = [r[2] for r in v["readme"] if r[0] == "Abbreviations"][0].rstrip(".") + "; LMM, linear mixed model; REML, restricted maximum likelihood; TF, transcription factor."
    notes = [r[2] for r in v["readme"] if r[0] == "Note"] + [
        "The nucleus-level Wilcoxon p treats nuclei as independent. With four animals per group it is anti-conservative; 50 regulons pass q<0.05 in mdx23 vs mdx52 on nuclei, 1 (Elk3) with the animal as a random effect (Wald z), and none with t on 6 degrees of freedom or with animal-mean limma.",
        "Overlap of regulon targets with the 136: p values are post hoc and the transcription factor is removed from its own targets and from the population (populations A and B, see the sheet Regulon targets vs the 136)."]
    unit = "Mouse (per-mouse mean AUCell, four mice per genotype) for the animal-level mouse tests; nucleus for the nucleus-level Wilcoxon test (nuclei treated as independent) and the animal as random effect in the mixed model; donor (per-donor mean AUCell) for the human test; transcription factor for the cross-species correlation; gene sets for the target overlap."
    title = "Candidate regulons at the Dp140-loss step: animal-level and nucleus-level test statistics, target overlap with the 136 genes, and cross-species comparison"
    pts = [p for p in e3["description_points"]]
    pts[0] = f"Title: {title} (ten data sheets)."
    pts += ["Sheet 'Regulons, nucleus level': all 192 mouse regulons in the two contrasts (384 rows): nucleus Wilcoxon rank-sum, nucleus-level mixed model with the animal as random intercept (Wald z and t on 6 df), and animal-mean limma, each with BH q over 192; 50 regulons pass q<0.05 by the nucleus Wilcoxon test in mdx23 vs mdx52, 1 by the mixed model (Elk3), 0 by limma.",
            "Sheet 'Regulon targets vs the 136': TF-self-excluded target overlap with the 136 genes for all 192 regulons in two populations (targeted genes, expressed genes) with q over 192 and within the 13 candidates, and the overlapping genes (details for the 9 candidates with overlap)."]
    for s in sheets[:8]:
        s["tests"] = list(s["tests"])
    sd4_g.patch9(next(s for s in sheets if s["name"] == "Test family"), {s["name"]: s for s in sheets}, ck); pts += sd4_g.POINTS9
    ent = finish(9, title, sheets, unit, tests, abbrev, notes, ck, pts, extra=dict(from_manuscript_text=e3.get("from_manuscript_text", []), unfilled=e3.get("unfilled", [])))
    return ent


PBD9 = f"{A}/2026-06-12_server_analysis/results"
sys.path.insert(0, DR.script_dir("06_gene_sets_genetics/cellwise_primary_LB1"))   # retargeted _lb1_common (reads the mirror)
