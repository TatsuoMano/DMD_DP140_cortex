"""Supplementary Data build key 9 (final Supplementary Data 13): candidate regulons at the Dp140-loss step, from the main mirror
(stage 3, task F; 2026-10-22).

Port of sd9() of v3/build_supp_data_B.py (the eight animal-level, cross-species and human sheets, which the v4 part sd4_d copied
from the v3 workbook) and of the two sheets that sd4_d.build9 and sd4_g.patch9 added (nucleus-level tests; target overlap with
the cell-wise genes). Inputs are the tables of the mirror: L11 (F6 limma, per-nucleus AUCell), M12a (LC/G11a), M12b (LC/G11b),
M12c (scenic_power), M12d (regulon_depth), M12e1 (C2) and M12e2 (crossspecies_mgi). The regulons are the frozen 192 (D3; read
through drsupp.regulons_file(), md5 equal to L11_aucell_run.json); the human SCENIC table is the frozen C3 (rerun/inputs_frozen).

The 2026-09 assertions (13 candidates, Elk3, 50/22/28, 57/9, Zfp148 targets, the v2 text strings) are replaced by agreement
between independent outputs of the mirror: values recomputed here from the primary tables are asserted against the summary
files and logs that the steps wrote (regulon_depth/summary.txt, scenic_power/S3, crossspecies_mgi/summary.txt, LC/G11a_log.txt,
LC/G11b_log.txt). Counts in the text are written from the computed values (no typed counts)."""
from sd4_common import *
import sd4_g
import ast, re, csv, collections
from scipy import stats
from scipy.stats import mannwhitneyu, hypergeom
sys.path.insert(0, DR.script_dir("06_gene_sets_genetics/cellwise_primary_LB1"))   # retargeted _lb1_common (reads the mirror)
from _lb1_common import cellwise136  # noqa: E402

RI = f"{A}/2026-04-27_results_inventory"
F6 = f"{RI}/F6_SCENIC"
LC = f"{CP}/LC"
RD = f"{A}/2026-09-28_regulon_depth/results"
SP = f"{A}/2026-09-01_scenic_power/results"
XS = f"{A}/2026-09-01_crossspecies_mgi/results"
PBD = f"{A}/2026-06-12_server_analysis/results"
I1 = f"{A}/2026-09-28_r4_unverifiable/data/mouse_auc_matrix_with_loom_counts.csv.gz"
CONTR = {"mdx23_vs_mdx52": "mdx23 vs mdx52", "mdx23_vs_WT": "mdx23 vs wild type"}
MINUS = "−"
NC = drsupp.counts()
f_ = drsupp.f
INFO = {}   # values for the driver's report and the stage-3 report


def m(x, fmt):
    return format(x, fmt).replace("-", MINUS)


def cl(a, b, rt=5e-5):
    """Relative closeness: the LC and regulon_depth tables store 6 significant digits."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    return np.abs(a - b) <= rt * np.abs(b) + 1e-12 * (np.abs(b) < 1e-8)


def names(xs):
    xs = list(xs)
    return ", ".join(xs[:-1]) + (", and " if len(xs) > 2 else " and ") + xs[-1] if len(xs) > 1 else (xs[0] if xs else "none")


def bib_short(key):
    """'First-author et al., year, journal' from Manuscript/References/refs.bib (as v3 X-03)."""
    bib = open(f"{R}/Manuscript/References/refs.bib", encoding="utf-8").read()
    ent = re.search(r"@\w+\{" + re.escape(key) + r",(.*?)\n\}", bib, re.S).group(1)
    fld = lambda k: re.search(r"\b" + k + r"\s*=\s*\{(.*?)\},?\s*\n", ent, re.S).group(1)
    first = fld("author").split(" and ")[0].split(",")[0].strip()
    return f"{first} et al., {fld('year')}, {fld('journal')}"


def parse_depth_summary(txt):
    """Model lines of regulon_depth/summary.txt: nominal n, kept from the primary candidates, new, min q and its regulon."""
    out = {}
    for mm in re.finditer(r"^(U12|A8|A12|R12|R8|A8_meanlog|A12_meanlog): df_resid (\d+), d0 ([\d.]+), df.total ([\d.]+); nominal (\d+); kept from \d+ (\d+); new \[(.*?)\]; min q ([\d.]+) \((\S+)\)", txt, re.M):
        new = re.findall(r"'([^']+)\(\+\)'", mm.group(7))
        out[mm.group(1)] = dict(nominal=int(mm.group(5)), kept=int(mm.group(6)), new=sorted(new), minq=float(mm.group(8)), minq_reg=mm.group(9).replace("(+)", ""))
    return out


def parse_g11a_log(txt):
    out = {}
    for key, low in (("mdx23_vs_mdx52", "mdx52"), ("mdx23_vs_WT", "WT")):
        d = {}
        for t in ("wilcox", "lmm_wald", "lmm_t6", "limma"):
            mm = re.search(rf"^{key} {t}: q<0.05 n=(\d+) \((\d+) lower in {low}, (\d+) higher\); names: (.*)$", txt, re.M)
            d[t] = dict(n=int(mm.group(1)), lower=int(mm.group(2)), higher=int(mm.group(3)), names=[x for x in mm.group(4).strip().split(", ") if x])
        mm = re.search(rf"^{key} lmm: converged (\d+)/(\d+); animal variance 0 \(boundary\) in (\d+) .*nominal p<0.05 wilcox (\d+), lmm (\d+), limma (\d+)$", txt, re.M)
        d.update(converged=int(mm.group(1)), boundary=int(mm.group(3)), nom_w=int(mm.group(4)), nom_l=int(mm.group(5)), nom_li=int(mm.group(6)))
        out[key] = d
    return out


def parse_g11b_log(txt):
    mm = re.search(r"target universe (\d+); \d+ in target universe (\d+); \d+ in expressed universe (\d+); target universe in expressed universe (\d+); TFs that are themselves in the \d+: (.*)$", txt, re.M)
    out = dict(univA=int(mm.group(1)), s_in_A=int(mm.group(2)), s_in_B=int(mm.group(3)), A_in_B=int(mm.group(4)), tf_in_sig=[x.strip() for x in mm.group(5).split(",") if x.strip()])
    for P in ("A", "B"):
        mm = re.search(rf"^pop{P}: q192<0.05 n=(\d+) \((.*?)\); q13<0.05 n=(\d+) \((.*?)\)", txt, re.M)
        out[P] = dict(q192=[x.strip() for x in mm.group(2).split(",") if x.strip()], q13=[x.strip() for x in mm.group(4).split(",") if x.strip()])
        assert len(out[P]["q192"]) == int(mm.group(1)) and len(out[P]["q13"]) == int(mm.group(3))
    mm = re.search(r"candidates with >=1 target in \d+ \(TF removed\): (\d+)/(\d+); all 192: (\d+)/192", txt)
    out.update(cand_with=int(mm.group(1)), n_cand=int(mm.group(2)), all_with=int(mm.group(3)))
    return out


def build9():
    ck = Check("SD9")
    c, cd, cu, p_, pd_, pu = NC["cw"], NC["cw_down"], NC["cw_up"], NC["pb"], NC["pb_down"], NC["pb_up"]
    S_ALL, S_LOO, S_DEP, S_RSUM = f"{RD}/regulon_depth_all.tsv", f"{RD}/A12_leave_one_animal_out.tsv", f"{RD}/animal_depth.tsv", f"{RD}/summary.txt"
    S_LIM = f"{F6}/F6_limma_dp140_regulon_stats.csv"
    S_REG = drsupp.regulons_file()
    S_S2, S_S3 = f"{SP}/S2_prespecified_TF_test.csv", f"{SP}/S3_detection_limit.csv"
    S_C4, S_C1, S_XSUM = f"{XS}/C4_TF_overlap_concordance.csv", f"{XS}/C1_tf_orthology_mgi.csv", f"{XS}/summary.txt"
    S_C3 = DR.frozen("2026-04-27_results_inventory/F6_SCENIC/C3_human_diff.csv")
    S_C2 = f"{F6}/C2_mouse_diff_regulon_perm.csv"
    S_HOM = DR.orig("2026-04-27_results_inventory/public_gene_lists/MGI/HOM_MouseHumanSequence.rpt")
    S_TIERS = f"{A}/2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv"
    S_PB = f"{PBD}/01_DESeq2_PB_mdx23_vs_mdx52.csv"
    S_136 = f"{RI}/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"
    S_SF = DR.orig("2026-04-27_results_inventory/public_gene_lists/SFARI/sfari_gene_20260428.csv")
    S_VEL = f"{A}/2026-09-03_full_reaudit/L_panel_data/data/velmeshev_L56_modules.csv"
    BIB_TIAN = bib_short("tian2022klf7")
    ck.eq("refs.bib entry tian2022klf7", BIB_TIAN, "Tian et al., 2022, Int J Mol Sci", src="Manuscript/References/refs.bib")

    # ================================================================ animal-level tests (port of v3 sd9)
    st = pd.read_csv(S_ALL, sep="\t"); lim = pd.read_csv(S_LIM).set_index("regulon")
    n = len(st); ck.eq("regulons in regulon_depth_all = rows of the stored limma", n, len(lim), src=S_LIM)
    st = st.set_index("regulon"); L = lim.reindex(st.index)
    ck.eq("regulon sets identical", bool(L["P.Value"].notna().all()), True, src=S_LIM)
    for a_, b_ in [("un_p", "P.Value"), ("un_q", "adj.P.Val"), ("un_t", "t"), ("un_logFC", "logFC")]:
        ck.eq(f"limma {b_} reproduced in regulon_depth_all", bool(((st[a_] - L[b_]).abs() <= 1e-5 * L[b_].abs().clip(lower=1e-3)).all()), True, src=S_ALL)
        st[a_] = L[b_].values   # full precision
    raw = pd.read_csv(S_REG, skiprows=3, header=None)
    raw.columns = ["TF", "Motif", "AUC", "NES", "MotifSimQ", "OrthID", "Annot", "Context", "TargetGenes", "RankAtMax"]
    tt = {}
    for _, r in raw.iterrows():
        tt.setdefault(str(r["TF"]), set()).update(str(g) for g, _ in ast.literal_eval(r["TargetGenes"]))
    ck.eq("regulons in mouse_regulons.csv", len(tt), n, src="mouse_regulons.csv (frozen, md5 of L11)")
    pb = pd.read_csv(S_PB).drop_duplicates("gene"); pbi = pb.set_index("gene")
    PB, PBdn, PBup = DS.pb_sets(pb)
    tiers = pd.read_csv(S_TIERS); s2g = {g.upper(): g for g in pb.gene}
    ck.eq("pb_tiers.csv genes = the pseudo-bulk set of the mirror (L06 rule)", sorted(s2g[g] for g in tiers.gene), sorted(PB), src=S_TIERS)
    ck.eq("pseudo-bulk set size = counts of the mirror", (len(PB), len(PBdn), len(PBup)), (p_, pd_, pu), src="drsupp.counts")
    c136 = cellwise136().set_index("gene"); S136 = set(c136.index)
    DIR = {g: ("Down" if c136.at[g, "dp140_effect"] == "DP140_loss_Down" else "Up") for g in S136}
    f3 = pd.read_csv(S_136); ck.eq("cell-wise genes = F3 table of the mirror", sorted(S136), sorted(f3.gene[f3.dp140_effect.isin(["DP140_loss_Down", "DP140_loss_Up"])]), src=S_136)
    ck.eq("cell-wise counts", (len(S136), sum(v == "Down" for v in DIR.values()), sum(v == "Up" for v in DIR.values())), (c, cd, cu), src="signature_summary.json")
    sf = pd.read_csv(S_SF); SF = {x.upper() for x in sf.loc[sf["gene-score"].isin([1, 2]), "gene-symbol"].dropna()}
    SF1 = {x.upper() for x in sf.loc[sf["gene-score"].isin([1]), "gene-symbol"].dropna()}
    tfname = lambda r: r.replace("(+)", "")
    ck.eq("every regulon has targets", all(tfname(r) in tt for r in st.index), True, src="mouse_regulons.csv")

    # test family
    s3 = dict(csv.reader(open(S_S3)))
    p = st.un_p.values
    nom = st[st.un_p < 0.05]; ncand = len(nom)
    ck.eq("nominal p<0.05 = scenic_power S3", ncand, int(s3["nominal_p_lt_0.05"]), src=S_S3)
    ck.eq("expected under the null = S3", f"{0.05 * n:.1f}", s3["expected_under_null"], src=S_S3)
    ks = stats.kstest(p, "uniform")
    ck.eq("KS vs S3", (f"{ks.statistic:.3f}", f"{ks.pvalue:.3f}"), (s3["KS_uniformity_D"], s3["KS_uniformity_p"]), src=S_S3)
    qmin = float(st.un_q.min()); ck.eq("minimum BH q vs S3", f"{qmin:.3f}", s3["min_BH_q"], src=S_S3)
    pi0 = min(1.0, (p > 0.5).sum() / (n * 0.5)); storey = pi0 * st.un_q
    ck.eq("pi0 vs S3", f"{pi0:.3f}", s3["storey_pi0_lambda0.5"], src=S_S3); ck.eq("Storey min q vs S3", f"{storey.min():.3f}", s3["storey_min_q_lambda0.5"], src=S_S3)
    summ = open(S_RSUM).read()
    mm = re.search(r"unadjusted: d0 ([\d.]+), s0\^2 [\deE.+-]+, df.total ([\d.]+); nominal p<0.05 (\d+) .*?; min q ([\d.]+)", summ)
    d0, dftot = float(mm.group(1)), float(mm.group(2))
    ck.eq("nominal count vs regulon_depth summary", ncand, int(mm.group(3)), src=S_RSUM); ck.eq("min q vs regulon_depth summary", round(qmin, 4), float(mm.group(4)), tol=6e-5, src=S_RSUM)
    tcrit = stats.t.ppf(1 - 0.05 / (2 * n), dftot)
    tmax = float(st.un_t.abs().max()); tmax_reg = tfname(st.un_t.abs().idxmax())
    ck.eq("largest t vs S3", f"{tmax:.2f} ({tmax_reg})", s3["largest_observed_t"], src=S_S3)
    se = (st.un_logFC / st.un_t).abs()
    ck.eq("median |logFC| vs S3", f"{st.un_logFC.abs().median():.5f}", s3["median_abs_logFC"], src=S_S3)
    ck.eq("median SE vs S3", f"{se.median():.5f}", s3["median_SE"], src=S_S3)
    n_req = next(k for k in range(4, 50) if tmax * math.sqrt(k / 4) >= stats.t.ppf(1 - 0.05 / (2 * n), 2 * k - 2 + d0))
    n_req_s3 = next(k for k in range(4, 61) if tmax * math.sqrt(k / 4) >= stats.t.ppf(1 - 0.05 / (2 * n), 2 * k - 2))   # S3 uses 2n - 2 without the prior df
    ck.eq("mice per genotype for Bonferroni, S3 definition (df 2n - 2) reproduced", n_req_s3, int(s3["n_per_group_required_bonferroni"]), src=S_S3)
    INFO.update(n_req=n_req, n_req_s3=n_req_s3)
    family = pd.DataFrame([
        ("Regulons tested", n, "", "mdx23 vs mdx52, four mice per genotype"),
        ("Residual degrees of freedom", 6, "", "Two groups of four mice"),
        ("Prior degrees of freedom of the empirical-Bayes fit", d0, "", ""),
        ("Moderated degrees of freedom of the empirical-Bayes fit", dftot, "", "Residual plus prior degrees of freedom"),
        ("Moderated t required for Bonferroni significance across the regulons", tcrit, "", f"Two-sided, α=0.05/{n}"),
        ("Largest observed absolute moderated t", tmax, tmax_reg, ""),
        ("Regulons at nominal p<0.05", ncand, "", ""),
        ("Regulons expected at p<0.05 under the null", 0.05 * n, "", f"0.05 × {n}"),
        ("Kolmogorov–Smirnov D of the p values against uniformity", ks.statistic, "", ""),
        ("Kolmogorov–Smirnov p", ks.pvalue, "", ""),
        ("Storey estimate of the null proportion (λ=0.5)", pi0, "", f"Number of p>0.5 divided by 0.5 × {n}"),
        ("Minimum Benjamini–Hochberg q", qmin, tfname(st.un_q.idxmin()), ""),
        ("Minimum Storey q", float(storey.min()), tfname(storey.idxmin()), "Storey null proportion × Benjamini–Hochberg q"),
        ("Median absolute logFC (AUCell units)", float(st.un_logFC.abs().median()), "", ""),
        ("Median standard error of the logFC (AUCell units)", float(se.median()), "", "|logFC| / |moderated t|"),
        ("Mice per genotype at which the largest t would clear Bonferroni correction if t scaled with the square root of sample size", n_req, "", "Illustration, not a power calculation; degrees of freedom 2n − 2 plus the prior degrees of freedom"),
    ], columns=["Quantity", "Value", "Regulon", "Definition"])
    allr = pd.DataFrame({
        "Regulon": [tfname(r) for r in st.index], "Predicted targets (n)": [len(tt[tfname(r)]) for r in st.index],
        "Mean AUCell, wild type": st.mean_WT.values, "Mean AUCell, mdx23": st.mean_mdx23.values, "Mean AUCell, mdx52": st.mean_mdx52.values,
        "logFC (mdx23 minus mdx52)": st.un_logFC.values, "Cohen's d (mdx23 against mdx52)": st.un_d.values,
        "Moderated t": st.un_t.values, "Empirical-Bayes p": st.un_p.values,
        f"Benjamini–Hochberg q ({n} regulons)": st.un_q.values, "Storey q": storey.values, "Nominal candidate (p<0.05)": (st.un_p < 0.05).values,
        "Depth-adjusted effect, 8 mice": st.A8_coef.values, "Depth-adjusted p, 8 mice": st.A8_p.values, "Depth-adjusted q, 8 mice": st.A8_q.values,
        "Depth-adjusted effect, 12 mice": st.A12_coef.values, "Depth-adjusted p, 12 mice": st.A12_p.values, "Depth-adjusted q, 12 mice": st.A12_q.values,
    }).sort_values(["Empirical-Bayes p", "Regulon"]).reset_index(drop=True)

    # candidates
    hv_padj = float(pbi.loc["Hivep2", "padj"])
    rows = []; ordering = []
    for r, x in nom.sort_values("un_p").iterrows():
        tf = tfname(r); tg = tt[tf]
        a = sorted(tg & PB); b = sorted(tg & S136)
        strict = x.mean_WT > x.mean_mdx23 > x.mean_mdx52
        if strict:
            ordering.append(tf)
        note = ""
        if tf == "Klf7":
            note = f"Krüppel-like factor 7, an ASD-associated gene ({BIB_TIAN})."
        if tf == "Hivep2":
            extra = [g for g in ("Hivep2", "Thrb") if g in tg]
            note = (f"All {len(tg)} predicted targets: " + ", ".join(sorted(tg)) + "." +
                    (" The target set includes Hivep2 itself (a predicted self-target edge, not measured auto-regulation)" + (" and Thrb." if "Thrb" in tg else ".") if "Hivep2" in tg else "") +
                    (" Hivep2 is a SFARI Score 1 gene;" if "HIVEP2" in SF1 else "") + f" its transcript padj in the pseudo-bulk mdx23 vs mdx52 contrast is {hv_padj:.3f}.")
            ck.eq("Hivep2: SFARI Score 1", "HIVEP2" in SF1, True, src=S_SF)
        rows.append({"Candidate regulon": tf, "Cohen's d (mdx23 against mdx52)": x.un_d, "Empirical-Bayes p": x.un_p,
                     "Benjamini–Hochberg q": x.un_q, "Mean AUCell, wild type": x.mean_WT, "Mean AUCell, mdx23": x.mean_mdx23,
                     "Mean AUCell, mdx52": x.mean_mdx52, "Strict wild type > mdx23 > mdx52 ordering": bool(strict),
                     "Predicted targets (n)": len(tg), f"Targets among the {p_} pseudo-bulk genes (n)": len(a),
                     f"Targets among the {p_} pseudo-bulk genes": ", ".join(a),
                     f"SFARI Score 1+2 targets among the {p_}": ", ".join(g for g in a if g.upper() in SF),
                     f"Targets in the {c}-gene cell-wise signature (n)": len(b),
                     f"Targets in the {c}-gene cell-wise signature": ", ".join(b), "Note": note})
    cand = pd.DataFrame(rows)
    dec = int((nom.un_d > 0).sum()); inc = int((nom.un_d < 0).sum())
    with_pb = [r["Candidate regulon"] for r in rows if r[f"Targets among the {p_} pseudo-bulk genes (n)"] > 0]
    dep = pd.read_csv(S_DEP, sep="\t")
    ck.eq("nuclei in animal_depth = PN_L6_Htr2c nuclei of the mirror", int(dep.n_nuclei.sum()), NC["pn"], src="dr_manifest.json")
    INFO.update(n_cand=ncand, candidates=[r["Candidate regulon"] for r in rows], dec=dec, inc=inc, strict=sorted(ordering), with_pb=with_pb, hv_padj=hv_padj)

    # sensitivity models
    dsum = parse_depth_summary(summ)
    def model_row(label, mice, terms, pre):
        pc, qc = f"{pre}_p", f"{pre}_q"
        nomm = set(st.index[st[pc] < 0.05]); kept = nomm & set(nom.index); new = sorted(tfname(r) for r in nomm - set(nom.index))
        if pre != "un":
            s = dsum[pre]
            ck.eq(f"{pre}: nominal, kept, new, min q regulon vs regulon_depth summary", (len(nomm), len(kept), new, tfname(st[qc].idxmin())), (s["nominal"], s["kept"], s["new"], s["minq_reg"]), src=S_RSUM)
            ck.eq(f"{pre}: min q vs regulon_depth summary", round(float(st[qc].min()), 4), s["minq"], tol=6e-5, src=S_RSUM)
        eff = "un_logFC" if pre == "un" else f"{pre}_coef"
        return {"Model": label, "Mice (n)": mice, "Model terms": terms,
                "Regulons at nominal p<0.05 (n)": len(nomm), f"Primary candidates still at nominal p<0.05 (n of {ncand})": len(kept),
                "Primary candidates no longer at nominal p<0.05": ", ".join(sorted(tfname(r) for r in set(nom.index) - nomm)),
                "Regulons newly at nominal p<0.05": ", ".join(new),
                "Minimum Benjamini–Hochberg q": float(st[qc].min()), "Regulon with the minimum q": tfname(st[qc].idxmin()),
                "Regulons at q<0.05": ", ".join(sorted(tfname(r) for r in st.index[st[qc] < 0.05])),
                "Hivep2 effect (AUCell units)": abs(float(st.loc["Hivep2(+)", eff])), "Hivep2 p": float(st.loc["Hivep2(+)", pc]),
                "Hivep2 q": float(st.loc["Hivep2(+)", qc]), "Zfp148 p": float(st.loc["Zfp148(+)", pc])}
    sens = pd.DataFrame([
        model_row("Primary: mdx23 vs mdx52", 8, "Genotype", "un"),
        model_row("Per-animal sequencing depth as a covariate", 8, "Genotype + log10 median UMI count per nucleus", "A8"),
        model_row("Wild-type mice added to the depth-adjusted model", 12, "Genotype (three levels) + log10 median UMI count per nucleus; mdx23 vs mdx52 coefficient", "A12"),
    ])
    loo = pd.read_csv(S_LOO, sep="\t"); loo = loo[loo.dropped != "none"]
    a12q = [tfname(r) for r in st.index[st.A12_q < 0.05]]
    loo_txt = []
    for reg in a12q:
        hl = loo[loo.regulon == f"{reg}(+)"]
        if len(hl):
            k = int((hl.q < 0.05).sum())
            mm = re.search(rf"A12 leave-one-out {reg}\(\+\): .*q<0.05 in (\d+) of (\d+)", summ)
            ck.eq(f"A12 leave-one-out {reg} vs regulon_depth summary", (k, len(hl)), (int(mm.group(1)), int(mm.group(2))), src=S_RSUM)
            loo_txt.append((reg, k, len(hl)))
    LOO_COL = f"Leave-one-animal-out refits with q<0.05 ({'; '.join(r for r, _, _ in loo_txt)})"
    sens[LOO_COL] = ["", "", "; ".join(f"{k} of {N}" for _, k, N in loo_txt)]
    S_ = sens.set_index("Model"); a8 = S_.loc["Per-animal sequencing depth as a covariate"]; a12 = S_.loc["Wild-type mice added to the depth-adjusted model"]
    INFO.update(a8_hivep2_p=float(a8["Hivep2 p"]), a8_minq=float(a8["Minimum Benjamini–Hochberg q"]), a8_minq_reg=a8["Regulon with the minimum q"], a8_kept=int(a8[f"Primary candidates still at nominal p<0.05 (n of {ncand})"]),
                a12_q05=a12q, a12_hivep2_q=float(a12["Hivep2 q"]), loo=loo_txt, zfp148_a8_p=float(a8["Zfp148 p"]))

    # prespecified TFs
    s2 = pd.read_csv(S_S2)
    nfam = int(s2.regulon_constructed.eq("yes").sum())
    s2["Bonferroni-adjusted p within the family"] = [min(1.0, x * nfam) if x == x else np.nan for x in s2["P.Value"]]
    pre_df = pd.DataFrame({"Transcription factor": s2.TF, "Exists as a regulon after cisTarget motif filtering": s2.regulon_constructed.eq("yes"),
                           "logFC (mdx23 minus mdx52)": s2.logFC, "Empirical-Bayes p": s2["P.Value"],
                           "Benjamini–Hochberg q within the family": s2.BH_q_within_prespecified_family,
                           "Bonferroni-adjusted p within the family": s2["Bonferroni-adjusted p within the family"]})
    fam = s2[s2.regulon_constructed.eq("yes")]
    for tf in fam.TF:
        ck.eq(f"prespecified {tf}: p = primary", float(fam.set_index("TF").loc[tf, "P.Value"]), float(st.loc[f"{tf}(+)", "un_p"]), 5e-4, src=S_ALL)
        ck.eq(f"prespecified {tf}: logFC = primary", float(fam.set_index("TF").loc[tf, "logFC"]), float(st.loc[f"{tf}(+)", "un_logFC"]), 5e-5, src=S_ALL)
    ck.series("prespecified: BH within the family recomputed from the primary p", np.abs(bh([float(st.loc[f"{t}(+)", "un_p"]) for t in fam.TF]) - fam.BH_q_within_prespecified_family.values) <= 1e-3, np.ones(nfam, bool), src=S_S2)
    pmin = fam.loc[fam["P.Value"].idxmin()]
    INFO.update(pre_n=len(s2), pre_fam=list(fam.TF), pre_min=(pmin.TF, float(pmin["P.Value"]), float(pmin.BH_q_within_prespecified_family)))

    # cross-species
    c4 = pd.read_csv(S_C4); c1 = pd.read_csv(S_C1); c3 = pd.read_csv(S_C3)
    rho_c = stats.spearmanr(c4.d_mouse_DP140_loss_step, c4.d_human_ASD_vs_Ctrl)
    xsum = open(S_XSUM).read()
    mm = re.search(r"MGI curated common universe: (\d+); Spearman rho=([-\d.]+), p=([\d.]+)", xsum)
    ck.eq("C4 rows = curated common universe of the summary", len(c4), int(mm.group(1)), src=S_XSUM)
    ck.eq("C4 rho, p = summary", (round(rho_c.statistic, 4), round(rho_c.pvalue, 4)), (float(mm.group(2)), float(mm.group(3))), src=S_XSUM)
    one2one = collections.defaultdict(lambda: {"mouse": [], "human": []})
    with open(S_HOM, encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            sym = (r["Symbol"] or "").strip()
            if sym:
                k = "mouse" if r["Common Organism Name"].startswith("mouse") else ("human" if r["Common Organism Name"].startswith("human") else None)
                if k:
                    one2one[r["DB Class Key"]][k].append(sym)
    o2o = {v["mouse"][0]: v["human"][0] for v in one2one.values() if len(v["mouse"]) == 1 and len(v["human"]) == 1}
    human = dict(zip(c3.TF, c3.d_ASD_vs_Ctrl))
    mouse = {tfname(r): -float(x) for r, x in lim.logFC.items()}
    mvwt = {tfname(r): float(x) for r, x in pd.read_csv(S_C2).set_index("TF").d_mdx52_vs_WT.items()}
    ck.eq("C2 regulons = the 192", sorted(mvwt), sorted(tt), src=S_C2)

    def uni(src, mapfn):
        prs = [(k, mapfn(k), v, human[mapfn(k)]) for k, v in src.items() if mapfn(k) and mapfn(k) in human]
        return prs, stats.spearmanr([x[2] for x in prs], [x[3] for x in prs])
    cur, rc = uni(mouse, lambda k: o2o.get(k)); up, ru = uni(mouse, lambda k: k.upper())
    wc, rw_c = uni(mvwt, lambda k: o2o.get(k)); wu, rw_u = uni(mvwt, lambda k: k.upper())
    ck.eq("recomputed curated rho = C4", round(rc.statistic, 6), round(rho_c.statistic, 6), src=S_C4)
    ck.eq("recomputed curated pairs = C4", sorted(k for k, *_ in cur), sorted(c4.mouse_TF), src=S_C4)
    mm = re.search(r"uppercase common universe: (\d+); Spearman rho=([-\d.]+), p=([\d.]+)", xsum)
    ck.eq("uppercase join vs summary", (len(up), round(ru.statistic, 4), round(ru.pvalue, 4)), (int(mm.group(1)), float(mm.group(2)), float(mm.group(3))), src=S_XSUM)
    mapped = c1[c1.mgi_curated_human.notna() & (c1.mgi_curated_human != "")]
    dis = mapped[mapped.agrees == 0]
    mm = re.search(r"mouse regulons with a curated ortholog: (\d+); uppercase disagrees for (\d+)", xsum)
    ck.eq("mapped and disagreeing vs summary", (len(mapped), len(dis)), (int(mm.group(1)), int(mm.group(2))), src=S_XSUM)
    ck.eq("Zfp148 -> ZNF148", c1.set_index("mouse_TF").loc["Zfp148", "mgi_curated_human"], "ZNF148", src=S_C1)
    sig_h = c3[c3.p_mwu < 0.05]
    mm = re.search(r"mouse regulons: (\d+); human regulons: (\d+)", xsum)
    ck.eq("regulon counts vs summary", (len(tt), len(c3)), (int(mm.group(1)), int(mm.group(2))), src=S_XSUM)
    vel = pd.read_csv(S_VEL, usecols=["seurat_clusters", "individual"]); c1v = vel[vel.seurat_clusters.astype(str) == "1"]
    n_asd, n_ctl = int(c3.n_ASD.iloc[0]), int(c3.n_Ctrl.iloc[0])
    ck.eq("donors of the sub-cluster = ASD + control donors of C3", int(c1v.individual.nunique()), n_asd + n_ctl, src=S_VEL)
    hs = list(sig_h.TF); in_cand = [h for h in hs if h.capitalize() in set(INFO["candidates"]) or o2o.get(h.capitalize()) == h]
    cand_h = {o2o.get(x) for x in INFO["candidates"]}
    hs_note = (", ".join(hs) + ("; not among the " if not (set(hs) & cand_h) else "; among the ") + f"{ncand} mouse candidates") if hs else ""
    cross = pd.DataFrame([
        ("Human de novo analysis: HTR2C-positive L5/6 sub-cluster (cluster 1) nuclei", len(c1v), np.nan, np.nan, ""),
        ("Human de novo analysis: donors (ASD; control)", int(c1v.individual.nunique()), np.nan, np.nan, f"{n_asd} with ASD; {n_ctl} controls"),
        ("Human regulons", len(c3), np.nan, np.nan, ""),
        ("Human regulons at nominal p<0.05 (per-donor mean AUCell, two-sided Mann–Whitney)", len(sig_h), np.nan, float(sig_h.p_mwu.min()) if len(sig_h) else np.nan, hs_note),
        ("Transcription factors with regulons in both species, MGI one-to-one orthologs", len(c4), float(rc.statistic), float(rc.pvalue), f"Mouse Dp140-loss-step effect against human ASD effect; same direction in {int(c4.same_direction.sum())} of {len(c4)}"),
        ("Transcription factors with regulons in both species, uppercase symbol join", len(up), float(ru.statistic), float(ru.pvalue), "Sensitivity"),
        ("Mouse mdx52 vs wild type against human ASD effect, MGI one-to-one orthologs", len(wc), float(rw_c.statistic), float(rw_c.pvalue), ""),
        ("Mouse mdx52 vs wild type against human ASD effect, uppercase symbol join", len(wu), float(rw_u.statistic), float(rw_u.pvalue), ""),
        ("Mouse regulons with an MGI one-to-one ortholog", len(mapped), np.nan, np.nan, f"Uppercase conversion disagrees with the curated ortholog for {len(dis)}, across the Zfp-to-ZNF family (for example Zfp148 maps to ZNF148, not ZFP148)"),
    ], columns=["Comparison", "n", "Spearman rho", "p", "Note"])
    xtf = pd.DataFrame({"Mouse transcription factor": c4.mouse_TF, "Human ortholog (MGI one-to-one)": c4.human_TF,
                        "Mouse Dp140-loss-step effect (AUCell logFC, mdx52 minus mdx23)": c4.d_mouse_DP140_loss_step,
                        "Human effect (Cohen's d, ASD against control)": c4.d_human_ASD_vs_Ctrl, "Same direction": c4.same_direction.astype(bool)})
    hum = pd.DataFrame({"Human regulon": c3.TF, "Mean AUCell, ASD donors": c3.mean_ASD, "Mean AUCell, control donors": c3.mean_Ctrl,
                        "ASD donors (n)": c3.n_ASD.astype(int), "Control donors (n)": c3.n_Ctrl.astype(int),
                        "Cohen's d (ASD against control)": c3.d_ASD_vs_Ctrl, "Mann–Whitney p": c3.p_mwu}).sort_values(["Mann–Whitney p", "Human regulon"]).reset_index(drop=True)
    INFO.update(rho=(float(rc.statistic), float(rc.pvalue), len(c4), int(c4.same_direction.sum())), rho_upper=(float(ru.statistic), float(ru.pvalue), len(up)),
                rho_wt=(float(rw_c.statistic), float(rw_u.statistic)), human_sig=hs, human_n=len(c3))

    SRC_T = [S_REG, S_TIERS, S_PB, S_136, S_SF]
    ULIM = "Mouse (per-mouse mean AUCell, four mice per genotype)"
    TLIM = ["limma empirical-Bayes moderated t test (two-sided)", "Benjamini–Hochberg over the regulons"]
    sheets = [
        dict(name="All regulons", df=allr, description=f"One row per mouse regulon of PN_L6_Htr2c ({n} rows), sorted by the primary p: per-mouse AUCell means, the primary mdx23 vs mdx52 test, and the two depth-adjusted models.",
             columns=[("Regulon", "Transcription factor of the SCENIC regulon (activating regulons, suffix (+) omitted)."),
                      ("Predicted targets (n)", "Union of the target genes over all motif rows of the transcription factor."),
                      ("Mean AUCell, wild type", "Mean over the four wild-type mice of the per-mouse mean AUCell activity."),
                      ("Mean AUCell, mdx23", "As above, mdx23."), ("Mean AUCell, mdx52", "As above, mdx52."),
                      ("logFC (mdx23 minus mdx52)", "limma coefficient of the primary test, in AUCell units (positive = lower in mdx52)."),
                      ("Cohen's d (mdx23 against mdx52)", "Difference in per-mouse mean AUCell (mdx23 minus mdx52) divided by the pooled within-group standard deviation (positive = lower in mdx52)."),
                      ("Moderated t", "limma empirical-Bayes moderated t of the primary test."), ("Empirical-Bayes p", "Two-sided p of the moderated t."),
                      (f"Benjamini–Hochberg q ({n} regulons)", f"Benjamini–Hochberg adjustment over the {n} regulons."),
                      ("Storey q", f"Storey null proportion estimated at λ=0.5 ({pi0:.3f}) multiplied by the Benjamini–Hochberg q."),
                      ("Nominal candidate (p<0.05)", f"yes for the {ncand} regulons at nominal p<0.05."),
                      ("Depth-adjusted effect, 8 mice", "mdx23 vs mdx52 coefficient with per-animal log10 median UMI count per nucleus as a covariate (AUCell units; sign as in the fit)."),
                      ("Depth-adjusted p, 8 mice", "Empirical-Bayes p of that coefficient."), ("Depth-adjusted q, 8 mice", f"Benjamini–Hochberg q over the {n} regulons."),
                      ("Depth-adjusted effect, 12 mice", "mdx23 vs mdx52 coefficient of the model with the four wild-type mice added (three-level genotype plus depth)."),
                      ("Depth-adjusted p, 12 mice", "Empirical-Bayes p of that coefficient."), ("Depth-adjusted q, 12 mice", f"Benjamini–Hochberg q over the {n} regulons.")],
             numfmt={k: "0.00000" for k in ["Mean AUCell, wild type", "Mean AUCell, mdx23", "Mean AUCell, mdx52", "logFC (mdx23 minus mdx52)", "Depth-adjusted effect, 8 mice", "Depth-adjusted effect, 12 mice"]} | {"Cohen's d (mdx23 against mdx52)": "0.000", "Moderated t": "0.000"},
             widths={}, sources=[S_ALL, S_LIM, S_REG], unit=ULIM, tests=TLIM + ["Linear model with per-animal depth as a covariate (limma)"], notes=[]),
        dict(name="Test family", df=family, description=f"Summary of the family of {n} tests of the primary comparison.",
             columns=[("Quantity", "Summary quantity."), ("Value", "Value (numeric)."), ("Regulon", "Regulon to which the value refers, where applicable."), ("Definition", "How the value was obtained.")],
             numfmt={}, widths={}, sources=[S_ALL, S_S3, S_RSUM], unit=ULIM, tests=TLIM + ["Kolmogorov–Smirnov test against uniformity", "Storey q value"], notes=[]),
        dict(name="Candidates and targets", df=cand, description=f"One row per candidate regulon at nominal p<0.05 ({ncand} rows): statistics and predicted targets among the {p_} pseudo-bulk genes and the {c}-gene cell-wise signature.",
             columns=[("Candidate regulon", "Transcription factor of the regulon."), ("Cohen's d (mdx23 against mdx52)", "As in the sheet All regulons."),
                      ("Empirical-Bayes p", "As in the sheet All regulons."), ("Benjamini–Hochberg q", "As in the sheet All regulons."),
                      ("Mean AUCell, wild type", "Per-mouse mean AUCell, mean over the four mice."), ("Mean AUCell, mdx23", "As above."), ("Mean AUCell, mdx52", "As above."),
                      ("Strict wild type > mdx23 > mdx52 ordering", "yes if the three genotype means are strictly ordered wild type > mdx23 > mdx52."),
                      ("Predicted targets (n)", "Size of the predicted target set."),
                      (f"Targets among the {p_} pseudo-bulk genes (n)", f"Predicted targets among the {p_} genes at padj<0.05 in the pseudo-bulk mdx23 vs mdx52 contrast (Supplementary Data 5); not tested against regulon size."),
                      (f"Targets among the {p_} pseudo-bulk genes", "Names of those targets."), (f"SFARI Score 1+2 targets among the {p_}", "Those targets that are SFARI Gene Score 1 or 2 genes."),
                      (f"Targets in the {c}-gene cell-wise signature (n)", f"Predicted targets in the {c}-gene cell-wise signature (Supplementary Data 6)."),
                      (f"Targets in the {c}-gene cell-wise signature", "Names of those targets."), ("Note", "Additional information.")],
             numfmt={"Cohen's d (mdx23 against mdx52)": "0.000", "Mean AUCell, wild type": "0.0000", "Mean AUCell, mdx23": "0.0000", "Mean AUCell, mdx52": "0.0000"},
             widths={}, sources=[S_ALL] + SRC_T, unit=ULIM, tests=TLIM, notes=[f"The overlaps of predicted targets with the {p_} genes were not tested against regulon size."]),
        dict(name="Sensitivity models", df=sens, description="The primary test and the two depth-adjusted models (3 rows).",
             columns=[("Model", "Model fitted to the per-mouse mean AUCell of each regulon."), ("Mice (n)", "Mice in the fit."), ("Model terms", "Terms of the linear model."),
                      ("Regulons at nominal p<0.05 (n)", "Regulons with p<0.05 for the mdx23 vs mdx52 coefficient."),
                      (f"Primary candidates still at nominal p<0.05 (n of {ncand})", f"Of the {ncand} primary candidates."),
                      ("Primary candidates no longer at nominal p<0.05", "Names."), ("Regulons newly at nominal p<0.05", "Regulons at p<0.05 in this model but not in the primary test."),
                      ("Minimum Benjamini–Hochberg q", f"Over the {n} regulons."), ("Regulon with the minimum q", "Name."), ("Regulons at q<0.05", "Names."),
                      ("Hivep2 effect (AUCell units)", "Absolute mdx23 vs mdx52 difference (primary) or coefficient (depth-adjusted models)."),
                      ("Hivep2 p", "p of the Hivep2 coefficient."), ("Hivep2 q", "Benjamini–Hochberg q of Hivep2."), ("Zfp148 p", "p of the Zfp148 coefficient."),
                      (LOO_COL, "Refits of the 12-mouse model leaving out each animal in turn, for the regulons at q<0.05 in that model.")],
             numfmt={"Hivep2 effect (AUCell units)": "0.0000"}, widths={}, sources=[S_ALL, S_LOO, S_DEP, S_RSUM], unit=ULIM, tests=TLIM, notes=[]),
        dict(name="Prespecified TFs", df=pre_df, description=f"The {len(s2)} transcription factors specified in advance ({len(s2)} rows); only those that exist as regulons were tested, with adjustment within that family.",
             columns=[("Transcription factor", "Specified in advance (deep-layer projection-neuron identity and ASD-risk factors)."),
                      ("Exists as a regulon after cisTarget motif filtering", "yes if SCENIC returned a regulon for the factor."),
                      ("logFC (mdx23 minus mdx52)", "Primary limma coefficient (AUCell units)."), ("Empirical-Bayes p", "p of the primary test."),
                      ("Benjamini–Hochberg q within the family", "Benjamini–Hochberg over the factors that exist as regulons."),
                      ("Bonferroni-adjusted p within the family", f"p multiplied by the number of factors that exist as regulons ({nfam}), capped at 1.")],
             numfmt={}, widths={}, sources=[S_S2, S_ALL], unit=ULIM, tests=TLIM + ["Bonferroni within the family"], notes=[]),
        dict(name="Cross-species", df=cross, description=f"Comparison with de novo SCENIC on the HTR2C-positive L5/6 sub-cluster of the idiopathic ASD data ({len(cross)} rows).",
             columns=[("Comparison", "Quantity compared."), ("n", "Nuclei, donors, regulons, or transcription factors in the comparison."),
                      ("Spearman rho", "Spearman rank correlation of the mouse and human effects."), ("p", "p of the correlation, or of the human group test."), ("Note", "Details.")],
             numfmt={}, widths={}, sources=[S_C4, S_C1, S_XSUM, S_C3, S_C2, S_HOM, S_LIM, S_VEL], unit="Transcription factor (correlation); donor (human test)", tests=["Spearman rank correlation", "Mann–Whitney U test"], notes=[]),
        dict(name="Cross-species TFs", df=xtf, description=f"One row per transcription factor with a regulon in both species under MGI one-to-one orthology ({len(xtf)} rows).",
             columns=[("Mouse transcription factor", "Mouse regulon."), ("Human ortholog (MGI one-to-one)", "Human regulon joined through the MGI curated one-to-one homology class."),
                      ("Mouse Dp140-loss-step effect (AUCell logFC, mdx52 minus mdx23)", "Negated limma coefficient of the primary test (not Cohen's d)."),
                      ("Human effect (Cohen's d, ASD against control)", "Cohen's d of the per-donor mean AUCell, ASD against control."),
                      ("Same direction", "yes if the two effects have the same sign.")],
             numfmt={"Mouse Dp140-loss-step effect (AUCell logFC, mdx52 minus mdx23)": "0.000000", "Human effect (Cohen's d, ASD against control)": "0.000"},
             widths={}, sources=[S_C4], unit="Transcription factor", tests=["Spearman rank correlation"], notes=[]),
        dict(name="Human regulons", df=hum, description=f"One row per human regulon of the idiopathic ASD HTR2C-positive sub-cluster ({len(hum)} rows), sorted by p.",
             columns=[("Human regulon", "Transcription factor."), ("Mean AUCell, ASD donors", "Mean over donors of the per-donor mean AUCell."),
                      ("Mean AUCell, control donors", "As above."), ("ASD donors (n)", "Donors with ASD."), ("Control donors (n)", "Control donors."),
                      ("Cohen's d (ASD against control)", "Standardized difference of the per-donor means."), ("Mann–Whitney p", "Two-sided Mann–Whitney U test on the per-donor means, no covariates.")],
             numfmt={"Mean AUCell, ASD donors": "0.00000", "Mean AUCell, control donors": "0.00000", "Cohen's d (ASD against control)": "0.000"},
             widths={}, sources=[S_C3], unit="Donor (per-donor mean AUCell)", tests=["Mann–Whitney U test"], notes=[]),
    ]
    cand_set = set(nom.index)

    # ================================================================ nucleus-level tests (port of sd4_d)
    G = pd.read_csv(f"{LC}/G11a_regulon_cellwise_all.tsv", sep="\t")
    O = pd.read_csv(f"{LC}/G11b_target_overlap_all192.tsv", sep="\t")
    OG = pd.read_csv(f"{LC}/G11b_overlap_genes_candidates13.tsv", sep="\t")
    ck.eq("G11a rows", len(G), 2 * n, src="LC/G11a_regulon_cellwise_all.tsv"); ck.eq("G11b rows", len(O), n, src="LC/G11b_target_overlap_all192.tsv")
    st6 = pd.read_csv(S_LIM).set_index("regulon")
    g52 = G[G.contrast == "mdx23_vs_mdx52"].set_index("regulon")
    ck.series("G11a limma_p = stored limma", cl(g52.loc[st6.index, "limma_p"].values, st6["P.Value"].values), np.ones(n, bool), src="LC/G11a_regulon_cellwise_all.tsv")
    ck.eq("candidate flag of G11a = nominal candidates", sorted(g52.index[g52.candidate13]), sorted(cand_set), src="LC/G11a_regulon_cellwise_all.tsv")
    M = pd.read_csv(I1, index_col=0); M = M.assign(genotype=M.Sample.str.split("_").str[0])
    regs = [x for x in M.columns if x.endswith("(+)")]; ck.eq("regulons in the AUCell matrix", len(regs), n, src="mouse_auc_matrix_with_loom_counts.csv.gz")
    ck.eq("nuclei per genotype = PN_L6_Htr2c of the mirror", (int((M.genotype == "WT").sum()), int((M.genotype == "mdx23").sum()), int((M.genotype == "mdx52").sum())), (NC["pn_WT"], NC["pn_mdx23"], NC["pn_mdx52"]), src="dr_manifest.json")
    ck.eq("animals", (M.Sample.nunique(), M.groupby("genotype").Sample.nunique().tolist()), (12, [4, 4, 4]), src="mouse_auc_matrix_with_loom_counts.csv.gz")
    LG = parse_g11a_log(open(f"{LC}/G11a_log.txt").read())
    for key, comp in [("mdx23_vs_mdx52", "mdx52"), ("mdx23_vs_WT", "WT")]:
        gg = G[G.contrast == key].set_index("regulon")
        a = M[M.genotype == "mdx23"]; b = M[M.genotype == comp]
        wp = []; md = []; cdl = []; ma = []; mb = []
        for r in gg.index:
            x, y = a[r].values, b[r].values
            sp = np.sqrt(((len(x) - 1) * x.var(ddof=1) + (len(y) - 1) * y.var(ddof=1)) / (len(x) + len(y) - 2))
            wp.append(mannwhitneyu(x, y, alternative="two-sided").pvalue); ma.append(x.mean()); mb.append(y.mean()); md.append(x.mean() - y.mean()); cdl.append((x.mean() - y.mean()) / sp)
        for lab, val, col in (("nucleus Wilcoxon p", wp, "wilcox_p"), ("mean AUCell mdx23", ma, "mean_mdx23"), ("mean AUCell comparator", mb, "mean_comp"), ("mean difference", md, "mean_diff"), ("Cohen's d over nuclei", cdl, "cohen_d_nuclei")):
            ck.series(f"{key}: {lab} recomputed from the AUCell matrix", cl(np.array(val), gg[col].values), np.ones(n, bool), src="mouse_auc_matrix_with_loom_counts.csv.gz")
        ck.eq(f"{key}: nuclei counts", (sorted(set(gg.n_nuclei_mdx23)), sorted(set(gg.n_nuclei_comp))), ([NC["pn_mdx23"]], [NC[f"pn_{comp}"]]), src="dr_manifest.json")
        for pc, qc in [("wilcox_p", "wilcox_q"), ("lmm_p_wald", "lmm_q_wald"), ("lmm_p_t6", "lmm_q_t6"), ("limma_p", "limma_q")]:
            ck.series(f"{key}: {qc} = BH over the regulons of {pc}", cl(gg[qc].values, bh(gg[pc].values)), np.ones(n, bool), src="recomputed from LC/G11a_regulon_cellwise_all.tsv")
        for c_, rc_ in [("wilcox_q", "wilcox_rank"), ("lmm_q_wald", "lmm_rank"), ("limma_q", "limma_rank")]:
            pcol = {"wilcox_q": "wilcox_p", "lmm_q_wald": "lmm_p_wald", "limma_q": "limma_p"}[c_]
            ck.series(f"{key}: {rc_} = rank of {pcol}", gg[pcol].rank(method="min").astype(int).values, gg[rc_].values, src="recomputed from LC/G11a_regulon_cellwise_all.tsv")
        lg = LG[key]
        for t, col in (("wilcox", "wilcox_q"), ("lmm_wald", "lmm_q_wald"), ("lmm_t6", "lmm_q_t6"), ("limma", "limma_q")):
            sg = gg[gg[col] < 0.05]
            ck.eq(f"{key}: {t} q<0.05 n, lower, higher, names vs G11a_log", (len(sg), int((sg.mean_diff > 0).sum()), int((sg.mean_diff < 0).sum()), sorted(sg.index.str[:-3])),
                  (lg[t]["n"], lg[t]["lower"], lg[t]["higher"], sorted(lg[t]["names"])), src="LC/G11a_log.txt")
        ck.eq(f"{key}: nominal p<0.05 (Wilcoxon, Wald, limma) vs G11a_log", (int((gg.wilcox_p < 0.05).sum()), int((gg.lmm_p_wald < 0.05).sum()), int((gg.limma_p < 0.05).sum())), (lg["nom_w"], lg["nom_l"], lg["nom_li"]), src="LC/G11a_log.txt")
        ck.eq(f"{key}: LMM converged, animal variance at the boundary vs G11a_log", (int(gg.lmm_converged.sum()), int((gg.lmm_var_animal < 1e-6 * gg.lmm_var_resid).sum())), (lg["converged"], lg["boundary"]), src="LC/G11a_log.txt")
    a52 = g52
    nw = int((a52.wilcox_q < 0.05).sum()); nlo = int(((a52.wilcox_q < 0.05) & (a52.mean_diff > 0)).sum()); nhi = nw - nlo
    lmm_q = sorted(a52.index[a52.lmm_q_wald < 0.05].str[:-3]); n_lim = int((a52.limma_q < 0.05).sum())
    cand_wq = int((a52.loc[sorted(cand_set), "wilcox_q"] < 0.05).sum())
    INFO.update(nuc=dict(n=n, wilcox_q05=nw, lower=nlo, higher=nhi, lmm_q05=lmm_q, limma_q05=n_lim, cand_wq05=cand_wq))
    CANDCOL = f"Nominal candidate (p<0.05, animal-mean limma, mdx23 vs mdx52)"
    NCOL = [("Regulon", "Transcription factor of the SCENIC regulon (activating regulons; suffix (+) omitted)"),
            ("Contrast", "mdx23 vs mdx52 or mdx23 vs wild type; the effect is mdx23 minus the comparator, so a positive value means lower in mdx52 (or in wild type)"),
            (CANDCOL, f"Yes for the {ncand} regulons at nominal p<0.05 in the animal-mean limma test of mdx23 vs mdx52 (the sheet Candidates and targets)"),
            ("Nuclei, mdx23 (n)", "Number of PN_L6_Htr2c nuclei of mdx23 (four animals)"), ("Nuclei, comparator (n)", "Number of nuclei of the comparator genotype (mdx52, four animals, or wild type, four animals)"),
            ("Mean AUCell, mdx23", "Mean AUCell over the nuclei of mdx23"), ("Mean AUCell, comparator", "Mean AUCell over the nuclei of the comparator"),
            ("Mean difference (mdx23 minus comparator)", "Difference of the two nucleus means, in AUCell units"), ("Cohen's d over nuclei", "Mean difference over the pooled standard deviation of the nuclei (nuclei as observations; not comparable to the animal-level d)"),
            ("Wilcoxon p (nuclei)", "Two-sided Wilcoxon rank-sum p with nuclei as observations (treats nuclei as independent)"), (f"Wilcoxon q ({n} regulons)", f"Benjamini-Hochberg q over the {n} regulons of the same contrast"), ("Wilcoxon rank", f"Rank of the Wilcoxon p among the {n} regulons (ties share the lowest rank)"),
            ("Mixed-model estimate", "Coefficient of genotype in the linear mixed model AUCell ~ genotype + (1 | animal), REML, in AUCell units (the fit was made on the standardized AUCell and the coefficient converted back to AUCell units)"),
            ("Mixed-model SE", "Standard error of the coefficient"), ("Mixed-model z", "Wald z of the coefficient"), ("Mixed-model Wald p", "Two-sided p of z (liberal with eight animals)"), (f"Mixed-model Wald q ({n} regulons)", f"Benjamini-Hochberg q of the Wald p over the {n} regulons"),
            ("Mixed-model p, t on 6 df", "Two-sided p of the same statistic on the t distribution with 6 (between-animal) degrees of freedom"), (f"Mixed-model q, t on 6 df ({n} regulons)", f"Benjamini-Hochberg q over the {n} regulons"),
            ("Mixed-model rank", f"Rank of the Wald p among the {n} regulons"),
            ("Animal variance", "Estimated variance of the animal random intercept (AUCell units squared)"), ("Residual variance", "Estimated residual variance (AUCell units squared)"), ("Mixed model converged", "Yes if the fit converged"),
            ("Optimizer of the reported fit", "statsmodels optimizer (lbfgs, powell or nm) whose fit had the highest REML log-likelihood with a finite standard error"),
            ("Animal-mean limma logFC", "limma coefficient on per-animal mean AUCell (four vs four animals), mdx23 minus comparator, in AUCell units"), ("Animal-mean limma t", "Moderated t"), ("Animal-mean limma p", "Two-sided empirical-Bayes p"),
            (f"Animal-mean limma q ({n} regulons)", f"Benjamini-Hochberg q over the {n} regulons"), ("Animal-mean limma rank", f"Rank of the limma p among the {n} regulons")]
    rows = []
    for key in CONTR:
        gg = G[G.contrast == key].sort_values("wilcox_rank")
        for r in gg.itertuples(index=False):
            rows.append([r.regulon[:-3], CONTR[key], yn(r.regulon in cand_set), int(r.n_nuclei_mdx23), int(r.n_nuclei_comp), r.mean_mdx23, r.mean_comp, r.mean_diff, r.cohen_d_nuclei,
                         r.wilcox_p, r.wilcox_q, int(r.wilcox_rank), r.lmm_beta, r.lmm_se, r.lmm_z, r.lmm_p_wald, r.lmm_q_wald, r.lmm_p_t6, r.lmm_q_t6, int(r.lmm_rank), r.lmm_var_animal, r.lmm_var_resid, yn(r.lmm_converged), r.lmm_optimizer,
                         r.limma_logFC, r.limma_t, r.limma_p, r.limma_q, int(r.limma_rank)])
    N1 = pd.DataFrame(rows, columns=[x for x, _ in NCOL])
    ck.eq(f"nucleus-level sheet rows ({n} x 2 contrasts)", len(N1), 2 * n); ck.eq("candidate flag rows", int((N1[CANDCOL] == "Yes").sum()), 2 * ncand)
    nf1 = {x: "General" for x, _ in NCOL}
    for x in ["Mean AUCell, mdx23", "Mean AUCell, comparator", "Mean difference (mdx23 minus comparator)", "Animal-mean limma logFC"]: nf1[x] = "0.00000"
    for x in ["Cohen's d over nuclei", "Mixed-model z", "Animal-mean limma t"]: nf1[x] = "0.000"
    for x in ["Nuclei, mdx23 (n)", "Nuclei, comparator (n)", "Wilcoxon rank", "Mixed-model rank", "Animal-mean limma rank"]: nf1[x] = "0"
    w1 = {x: 16 for x, _ in NCOL}; w1.update({"Contrast": 20, CANDCOL: 26, "Optimizer of the reported fit": 16})
    sheets.append(dict(name="Regulons, nucleus level", df=N1, columns=NCOL, numfmt=nf1, widths=w1,
                       sources=[f"{LC}/G11a_regulon_cellwise_all.tsv", f"{LC}/G11a_log.txt", I1, S_LIM, f"{F6}/F6C_per_mouse_AUC.csv"],
                       description=f"Nucleus-level test of the {n} mouse regulons in PN_L6_Htr2c for the two contrasts (mdx23 vs mdx52 and mdx23 vs wild type; {2 * n} rows): nucleus Wilcoxon rank-sum test, nucleus-level linear mixed model with the animal as random intercept, and animal-mean limma, each with Benjamini-Hochberg q over the {n} regulons.",
                       unit="Nucleus for the Wilcoxon test (nuclei treated as independent); animal for the mixed model (random intercept) and for the animal-mean limma test (four animals per genotype)",
                       tests=["Wilcoxon rank-sum test on nuclei", "Linear mixed model AUCell ~ genotype + (1 | animal), REML, Wald z and t on 6 df", "limma empirical-Bayes moderated t on per-animal mean AUCell", f"Benjamini-Hochberg over {n} regulons"],
                       notes=["The nucleus-level Wilcoxon p treats nuclei as independent and is anti-conservative for a genotype difference with four animals per group; the mixed-model and animal-mean limma columns account for the animal.",
                              "The mixed-model Wald p on eight animals is liberal; the columns with t on 6 df give the conservative version."]))

    # ================================================================ target overlap with the cell-wise genes (port of sd4_d)
    LB = parse_g11b_log(open(f"{LC}/G11b_log.txt").read())
    Oi = O.set_index("TF")
    ck.eq("regulons of G11b = mouse_regulons.csv", sorted(Oi.index), sorted(tt), src="mouse_regulons.csv")
    ck.series("targets incl. TF vs mouse_regulons.csv", np.array([len(tt[t]) for t in Oi.index]), Oi.n_targets_incl_self.values, src="mouse_regulons.csv")
    ck.series("TF is its own target vs mouse_regulons.csv", np.array([t in tt[t] for t in Oi.index]), Oi.tf_self_target.values, src="mouse_regulons.csv")
    ck.series("targets without the TF", np.array([len(tt[t] - {t}) for t in Oi.index]), Oi.n_targets.values, src="mouse_regulons.csv")
    ck.series(f"TF is among the {c}", np.array([t in S136 for t in Oi.index]), Oi.tf_in_136.values, src="F3_v5_DP140_effect_136.csv")
    ck.series(f"overlap with the {c} (TF removed)", np.array([len((tt[t] - {t}) & S136) for t in Oi.index]), Oi.overlap_136.values, src="F3_v5_DP140_effect_136.csv")
    ck.series(f"overlap with the {c} (TF counted)", np.array([len(tt[t] & S136) for t in Oi.index]), Oi.overlap_136_incl_self.values, src="F3_v5_DP140_effect_136.csv")
    ck.series("overlap Down", np.array([sum(DIR[g] == "Down" for g in (tt[t] - {t}) & S136) for t in Oi.index]), Oi.overlap_down.values, src="F3_v5_DP140_effect_136.csv")
    ck.series("overlap Up", np.array([sum(DIR[g] == "Up" for g in (tt[t] - {t}) & S136) for t in Oi.index]), Oi.overlap_up.values, src="F3_v5_DP140_effect_136.csv")
    ck.series("overlap genes text vs recomputed set", np.array([";".join(sorted(f"{g}({DIR[g]})" for g in (tt[t] - {t}) & S136)) for t in Oi.index]), Oi.overlap_genes.fillna("").values, src="F3_v5_DP140_effect_136.csv")
    EXPR = set(pb.gene[pb.baseMean >= 5]); UNIV = set().union(*tt.values())
    ck.eq("expressed universe (B) = M06 universe of the mirror", len(EXPR), NC["univ"], src="expressed_universe_baseMean5.txt")
    tf_in = sorted(Oi.index[Oi.tf_in_136])
    ck.eq("universes and TFs in the signature vs G11b_log", (len(UNIV), len(S136 & UNIV), len(S136 & EXPR), len(UNIV & EXPR), tf_in), (LB["univA"], LB["s_in_A"], LB["s_in_B"], LB["A_in_B"], sorted(LB["tf_in_sig"])), src="LC/G11b_log.txt")
    for P, univ in (("A", UNIV), ("B", EXPR)):
        Nn = np.array([len(univ) - (t in univ) for t in Oi.index]); Kk = np.array([len((tt[t] - {t}) & univ) for t in Oi.index]); nn = np.array([len(S136 & univ) - ((t in S136) and (t in univ)) for t in Oi.index])
        kk = np.array([len((tt[t] - {t}) & S136 & univ) for t in Oi.index])
        ck.series(f"population {P}: N", Nn, Oi[f"pop{P}_N"].values, src="recomputed"); ck.series(f"population {P}: K", Kk, Oi[f"pop{P}_K"].values, src="recomputed")
        ck.series(f"population {P}: n", nn, Oi[f"pop{P}_n"].values, src="recomputed"); ck.series(f"population {P}: k", kk, Oi[f"pop{P}_k"].values, src="recomputed")
        ph = np.array([float(hypergeom.sf(k - 1, N_, K, n_)) if k > 0 else 1.0 for k, N_, K, n_ in zip(kk, Nn, Kk, nn)])
        ck.series(f"population {P}: hypergeometric p recomputed", cl(ph, Oi[f"pop{P}_p"].values), np.ones(n, bool), src="recomputed with scipy.stats.hypergeom")
        ck.series(f"population {P}: expected", cl(nn * Kk / Nn, Oi[f"pop{P}_expected"].values), np.ones(n, bool), src="recomputed")
        ck.series(f"population {P}: BH q over the regulons", cl(bh(Oi[f"pop{P}_p"].values), Oi[f"pop{P}_q192"].values), np.ones(n, bool), src="recomputed")
        ck.series(f"population {P}: rank of p", Oi[f"pop{P}_p"].rank(method="min").astype(int).values, Oi[f"pop{P}_rank192"].values, src="recomputed")
        cc_ = Oi[Oi.candidate13]; ck.eq(f"population {P}: candidates", len(cc_), ncand)
        ck.series(f"population {P}: BH q within the candidates", cl(bh(cc_[f"pop{P}_p"].values), cc_[f"pop{P}_q13"].values), np.ones(ncand, bool), src="recomputed")
        ck.eq(f"population {P}: q within the candidates empty outside them", int(Oi.loc[~Oi.candidate13, f"pop{P}_q13"].notna().sum()), 0, src="LC/G11b_target_overlap_all192.tsv")
        ck.eq(f"population {P}: q<0.05 over the regulons and within the candidates vs G11b_log", (sorted(Oi.index[Oi[f"pop{P}_q192"] < 0.05]), sorted(Oi.index[Oi[f"pop{P}_q13"] < 0.05])), (sorted(LB[P]["q192"]), sorted(LB[P]["q13"])), src="LC/G11b_log.txt")
    ck.eq("candidate flag of G11b = the nominal candidates", sorted(Oi.index[Oi.candidate13] + "(+)"), sorted(cand_set), src=S_LIM)
    n_with = int((Oi.overlap_136 > 0).sum()); n_cwith = int(((Oi.overlap_136 > 0) & Oi.candidate13).sum())
    ck.eq("regulons and candidates with at least one target in the signature vs G11b_log", (n_with, n_cwith), (LB["all_with"], LB["cand_with"]), src="LC/G11b_log.txt")   # the log prints the denominator as the literal '/13' (label of 2026-09; regulon follow-up report)
    ck.series("animal-mean limma p vs G11a", cl(Oi.limma_animal_p.values, g52.loc[Oi.index + "(+)", "limma_p"].values), np.ones(n, bool), src="LC/G11a_regulon_cellwise_all.tsv")
    ck.series("Wilcoxon q vs G11a", cl(Oi.wilcox_nuclei_q.values, g52.loc[Oi.index + "(+)", "wilcox_q"].values), np.ones(n, bool), src="LC/G11a_regulon_cellwise_all.tsv")
    ck.series("mixed-model q vs G11a", cl(Oi.lmm_q_wald.values, g52.loc[Oi.index + "(+)", "lmm_q_wald"].values), np.ones(n, bool), src="LC/G11a_regulon_cellwise_all.tsv")
    ck.series("mean difference vs G11a", cl(Oi.mean_diff_nuclei.values, g52.loc[Oi.index + "(+)", "mean_diff"].values), np.ones(n, bool), src="LC/G11a_regulon_cellwise_all.tsv")
    for t, gs in OG.groupby("TF"):
        ck.eq(f"{t}: genes of the detail file = overlap genes", sorted(f"{g}({d})" for g, d in zip(gs.gene, gs.direction)), sorted(Oi.at[t, "overlap_genes"].split(";")), src="LC/G11b_overlap_genes_candidates13.tsv")
    ck.eq("candidates with an entry in the detail file", sorted(OG.TF.unique()), sorted(Oi.index[Oi.candidate13 & (Oi.overlap_136 > 0)]), src="LC/G11b_overlap_genes_candidates13.tsv")
    ck.eq("detail rows = sum of the candidate overlaps", len(OG), int(Oi.loc[Oi.candidate13, "overlap_136"].sum()), src="LC/G11b_overlap_genes_candidates13.tsv")
    cw = pd.read_csv(f"{CP}/server/cw_full_mdx23_vs_mdx52.csv").set_index("gene")
    ck.series("detail: cell-wise avg log2FC vs cw_full (rounded in the file)", np.abs(OG.cw_avg_log2FC_mdx23_vs_mdx52.values - cw.loc[OG.gene, "avg_log2FC"].values) < 6e-5, np.ones(len(OG), bool), src="server/cw_full_mdx23_vs_mdx52.csv")
    ck.series("detail: Bonferroni p vs cw_full", cl(OG.cw_p_val_adj.values, cw.loc[OG.gene, "p_val_adj"].values), np.ones(len(OG), bool), src="server/cw_full_mdx23_vs_mdx52.csv")
    ck.series("detail: pseudo-bulk log2FC vs DESeq2 table", cl(OG.pb_log2FC_mdx23_vs_mdx52.values, pbi.loc[OG.gene, "log2FoldChange"].values), np.ones(len(OG), bool), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    ck.series("detail: pseudo-bulk padj (NA where DESeq2 gives NA)", np.isnan(OG.pb_padj.values), np.isnan(pd.to_numeric(pbi.loc[OG.gene, "padj"], errors="coerce").values), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    ck.series("detail: in the pseudo-bulk set", OG.in_PB50.values.astype(bool), np.array([g in PB for g in OG.gene]), src="drsets.pb_sets")
    na_genes = sorted(OG.gene[OG.pb_padj.isna()].unique())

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
    sg = f"the {c}"
    T2 = pd.DataFrame({
        "Regulon": T.TF, f"Nominal candidate ({ncand})": [yn(x) for x in T.candidate13], f"TF is among {sg}": [yn(x) for x in T.tf_in_136], "TF is its own target": [yn(x) for x in T.tf_self_target],
        "Targets, TF counted (n)": T.n_targets_incl_self, "Targets, TF removed (n)": T.n_targets, f"Targets in {sg}, TF counted (n)": T.overlap_136_incl_self, f"Targets in {sg}, TF removed (n)": T.overlap_136,
        "Of which lower in mdx52 (n)": T.overlap_down, "Of which higher in mdx52 (n)": T.overlap_up,
        "Population A: genes (N)": T.popA_N, "Population A: targets (K)": T.popA_K, f"Population A: {c} genes (n)": T.popA_n, "Population A: overlap (k)": T.popA_k, "Population A: expected overlap": T.popA_expected,
        "Population A: fold enrichment": T.popA_fold, "Population A: p": T.popA_p, f"Population A: q ({n} regulons)": T.popA_q192, f"Population A: rank ({n} regulons)": T.popA_rank192, f"Population A: q ({ncand} candidates)": T.popA_q13,
        "Population B: genes (N)": T.popB_N, "Population B: targets (K)": T.popB_K, f"Population B: {c} genes (n)": T.popB_n, "Population B: overlap (k)": T.popB_k, "Population B: expected overlap": T.popB_expected,
        "Population B: fold enrichment": T.popB_fold, "Population B: p": T.popB_p, f"Population B: q ({n} regulons)": T.popB_q192, f"Population B: rank ({n} regulons)": T.popB_rank192, f"Population B: q ({ncand} candidates)": T.popB_q13,
        f"Rank of the overlap count ({n} regulons)": T.overlap_rank192,
        "Overlap genes": T.overlap_genes.fillna(""), "Overlap genes with statistics (candidates)": [det(t) for t in T.TF],
        "Animal-mean limma p (mdx23 vs mdx52)": T.limma_animal_p, "Wilcoxon q (nuclei, mdx23 vs mdx52)": T.wilcox_nuclei_q, "Mixed-model Wald q (mdx23 vs mdx52)": T.lmm_q_wald, "Mean difference (nuclei, mdx23 minus mdx52)": T.mean_diff_nuclei})
    ck.eq("overlap sheet rows", len(T2), n)
    n_det = int(T2["Overlap genes with statistics (candidates)"].notna().sum()); ck.eq("candidates with details", n_det, n_cwith)
    top = T.iloc[0]
    defs2 = {
        "Regulon": "Transcription factor of the SCENIC regulon; sorted by population A p",
        f"Nominal candidate ({ncand})": f"Yes for the {ncand} regulons at nominal p<0.05 in the animal-mean limma test",
        f"TF is among {sg}": f"Yes if the transcription factor gene is one of the {c} cell-wise genes ({names(tf_in)})",
        "TF is its own target": "Yes if the regulon lists its own transcription factor among its targets",
        "Targets, TF counted (n)": "Union of the target genes over all motif rows of the transcription factor, its own gene included",
        "Targets, TF removed (n)": "The same set with the transcription factor removed from its own targets (used for the tests)",
        f"Targets in {sg}, TF counted (n)": f"Targets that are among the {c} genes, TF counted",
        f"Targets in {sg}, TF removed (n)": f"Targets among the {c} with the TF removed from its own targets",
        "Of which lower in mdx52 (n)": f"Overlap genes among the {cd} genes lower in mdx52", "Of which higher in mdx52 (n)": f"Overlap genes among the {cu} genes higher in mdx52",
        f"Rank of the overlap count ({n} regulons)": f"Rank of the overlap count with the {c} (TF removed) among the {n} regulons",
        "Overlap genes": f"Target genes (TF removed) that are among the {c}, with the direction in mdx52 (Down = lower in mdx52)",
        "Overlap genes with statistics (candidates)": "Candidates only: for each overlap gene, the direction, the cell-wise avg log2FC and Bonferroni p (mdx23 vs mdx52) and the pseudo-bulk log2FC and padj" + (f"; NA is the DESeq2 padj of an independently filtered gene ({', '.join(na_genes)})" if na_genes else ""),
        "Animal-mean limma p (mdx23 vs mdx52)": "Two-sided empirical-Bayes p of the animal-mean limma test (four vs four animals)", "Wilcoxon q (nuclei, mdx23 vs mdx52)": f"Benjamini-Hochberg q of the nucleus Wilcoxon test over {n} regulons (nuclei treated as independent)",
        "Mixed-model Wald q (mdx23 vs mdx52)": f"Benjamini-Hochberg q of the nucleus-level mixed-model Wald p over {n} regulons", "Mean difference (nuclei, mdx23 minus mdx52)": "Difference of the nucleus mean AUCell (positive = lower in mdx52)"}
    for P, txt in (("A", f"population A: the {f_(len(UNIV))} genes targeted by any of the {n} regulons (the {c} genes inside: {len(S136 & UNIV)})"),
                   ("B", f"population B: the {f_(len(EXPR))} genes with pseudo-bulk baseMean >= 5 (the {c} genes inside: {len(S136 & EXPR)})")):
        defs2.update({f"Population {P}: genes (N)": f"Size of {txt}, with the TF removed from the population",
                      f"Population {P}: targets (K)": "Targets (TF removed) inside the population", f"Population {P}: {c} genes (n)": f"The {c} genes inside the population (TF removed if it is one of them)",
                      f"Population {P}: overlap (k)": f"Targets that are among the {c} within the population",
                      f"Population {P}: expected overlap": "n x K / N", f"Population {P}: fold enrichment": "k / expected",
                      f"Population {P}: p": f"One-sided hypergeometric P(X >= k) (post hoc, feature-level; the {ncand} candidates were chosen on the same animals)",
                      f"Population {P}: q ({n} regulons)": f"Benjamini-Hochberg q over the {n} regulons", f"Population {P}: rank ({n} regulons)": f"Rank of p among the {n} regulons (ties share the lowest rank)",
                      f"Population {P}: q ({ncand} candidates)": f"Benjamini-Hochberg q within the {ncand} candidates (empty for the other regulons)"})
    cols2 = [(x, defs2[x]) for x in T2.columns]
    nf2 = {x: "General" for x in T2.columns}
    for x in T2.columns:
        if "(n)" in x or "(N)" in x or "(K)" in x or "(k)" in x or "rank" in x.lower():
            nf2[x] = "0"
    for x in [x for x in T2.columns if "expected" in x or "fold" in x]: nf2[x] = "0.000"
    w2 = {x: 15 for x in T2.columns}; w2.update({"Overlap genes": 50, "Overlap genes with statistics (candidates)": 70, "Regulon": 12})
    n_not_expr = len(UNIV - EXPR)
    sheets.append(dict(name=f"Regulon targets vs {sg}", df=T2, columns=cols2, numfmt=nf2, widths=w2,
                       sources=[f"{LC}/G11b_target_overlap_all192.tsv", f"{LC}/G11b_overlap_genes_candidates13.tsv", f"{LC}/G11b_log.txt", S_REG, S_136, S_PB],
                       description=f"Overlap of the predicted targets of each of the {n} mouse regulons with the {c} cell-wise genes, with the regulon's own transcription factor removed from its targets and from the population; one-sided hypergeometric tests in two populations (targeted genes; expressed genes), Benjamini-Hochberg q over {n} regulons and within the {ncand} candidates, and the overlapping genes ({n} rows).",
                       unit="Gene (the regulon targets and the cell-wise genes are gene sets; hypergeometric tests treat genes as independent)",
                       tests=["One-sided hypergeometric test", f"Benjamini-Hochberg over {n} regulons and within {ncand} candidates"],
                       notes=[f"The overlap p values are post hoc: the {ncand} candidates were selected on the same animals. Regulon size drives the ranking over {n} ({top.TF}, {int(top.n_targets)} targets, is first" + (" and is not a candidate)." if not bool(top.candidate13) else " and is a candidate)."),
                              f"In population B, targets not expressed at baseMean >= 5 ({f_(n_not_expr)} of the {f_(len(UNIV))}) drop out, which changes significance relative to population A.",
                              f"The detail file for the candidates holds {len(OG)} gene rows (one per candidate and overlap gene); the sheet lists them in the column Overlap genes with statistics."]))
    INFO.update(overlap=dict(univA=len(UNIV), univB=len(EXPR), s_in_A=len(S136 & UNIV), s_in_B=len(S136 & EXPR), all_with=n_with, cand_with=n_cwith, popA_q192=LB["A"]["q192"], popB_q192=LB["B"]["q192"],
                             popA_q13=LB["A"]["q13"], popB_q13=LB["B"]["q13"], detail_rows=len(OG), top=str(top.TF), na_genes=na_genes))

    # ================================================================ Test family: nucleus-level rows (port of sd4_g.patch9)
    sh = sheets[1]; df = sh["df"]; n0 = len(df)
    NUC9 = "Nucleus-level Wilcoxon test"
    mn = a52.loc[a52.wilcox_q.idxmin()]
    ind = " The nucleus-level p treats nuclei as independent."
    add = pd.DataFrame([{"Quantity": q, "Value": v, "Regulon": r_, "Definition": d} for q, v, r_, d in [
        (f"{NUC9}: regulons tested", n, None, f"mdx23 ({f_(NC['pn_mdx23'])} nuclei) vs mdx52 ({f_(NC['pn_mdx52'])} nuclei), nucleus-level AUCell; two-sided Wilcoxon rank-sum test per regulon; BH over the {n} regulons." + ind),
        (f"{NUC9}: regulons at BH q<0.05", nw, None, f"Wilcoxon q<0.05 among the {n} regulons." + ind),
        (f"{NUC9}: of these, lower in mdx52", nlo, None, "Mean AUCell of mdx23 minus mean AUCell of mdx52 greater than zero (regulon activity lower in mdx52)."),
        (f"{NUC9}: of these, higher in mdx52", nhi, None, "Mean AUCell of mdx23 minus mean AUCell of mdx52 less than zero (regulon activity higher in mdx52)."),
        (f"{NUC9}: prespecified nominal candidates at BH q<0.05", cand_wq, None, f"Of the {ncand} regulons at animal-mean limma p<0.05 (the candidates), the number that also have nucleus-level Wilcoxon q<0.05."),
        (f"{NUC9}: smallest BH q", float(mn.wilcox_q), str(mn.name)[:-3], f"Smallest nucleus-level Wilcoxon q among the {n} regulons."),
        ("Nucleus-level mixed model (animal as random intercept): regulons at BH q<0.05, Wald z", len(lmm_q), ", ".join(lmm_q) or None, f"AUCell ~ genotype + (1 | animal), REML; BH over the {n} regulons; the regulon listed is the one at q<0.05." + ind),
        ("Animal-mean limma: regulons at BH q<0.05", n_lim, None, "Same nuclei aggregated to four animal means per genotype; the unit is the animal."),
    ]])
    new = pd.concat([df.astype(object), add.astype(object)], ignore_index=True)
    sh["df"] = new.where(new.notna(), None)
    sh["description"] = sh["description"].rstrip() + f" Rows {n0 + 1} to {len(sh['df'])} give the nucleus-level counterpart for mdx23 vs mdx52 ({n} regulons tested, {nw} at BH q<0.05: {nlo} lower and {nhi} higher in mdx52; Wilcoxon rank-sum test on nuclei, which treats nuclei as independent)."
    sh["tests"] = list(sh["tests"]) + [f"Wilcoxon rank-sum test on nuclei (mdx23 vs mdx52), Benjamini-Hochberg over {n} regulons", f"Linear mixed model on nuclei, Wald z, Benjamini-Hochberg over {n} regulons"]
    sh["notes"] = list(sh["notes"]) + [f"The nucleus-level rows (from row {n0 + 1}) use nuclei as the unit and treat nuclei as independent; with four animals per genotype the animal-level rows are the primary test family, and the nucleus-level Wilcoxon q is anti-conservative."]
    sh["unit"] = sh["unit"] + "; nucleus for the rows on the nucleus-level Wilcoxon test (nuclei treated as independent)"
    sh["sources"] = list(sh["sources"]) + [f"{LC}/G11a_regulon_cellwise_all.tsv", f"{LC}/G11a_log.txt"]
    sd4_g.add_note(9, sheet="Test family", rows=len(add), first_row=n0 + 1, source="LC/G11a_regulon_cellwise_all.tsv")

    # ================================================================ README
    tests = [("Empirical-Bayes moderated t test", f"limma lmFit and eBayes on per-mouse mean AUCell; mdx23 vs mdx52; two-sided; Benjamini–Hochberg across {n} regulons."),
             ("Storey q value", "Null proportion at λ=0.5; q = null proportion × Benjamini–Hochberg q."),
             ("Kolmogorov–Smirnov test", f"The {n} p values against the uniform distribution."),
             ("Mann–Whitney U test", "Human per-donor means, ASD against control, two-sided, no covariates."),
             ("Spearman rank correlation", "Mouse against human effects across shared transcription factors."),
             ("Wilcoxon rank-sum test", f"Nucleus level, two-sided, mdx23 vs mdx52 and mdx23 vs wild type; treats nuclei as independent; Benjamini-Hochberg across {n} regulons."),
             ("Linear mixed model", f"AUCell ~ genotype + (1 | animal), REML, Wald z and t on 6 degrees of freedom; Benjamini-Hochberg across {n} regulons."),
             ("Hypergeometric test", f"One-sided P(X >= k) for the overlap of regulon targets (TF removed) with the {c} genes in two populations; Benjamini-Hochberg across {n} regulons and within the {ncand} candidates.")]
    abbrev = ("SCENIC, single-cell regulatory network inference and clustering; AUCell, area under the recovery curve of a regulon's targets in each nucleus's gene-expression ranking; logFC, log fold change; UMI, unique molecular identifier; "
              "ASD, autism spectrum disorder; MGI, Mouse Genome Informatics; SFARI, Simons Foundation Autism Research Initiative; BH, Benjamini–Hochberg; LMM, linear mixed model; REML, restricted maximum likelihood; TF, transcription factor.")
    notes = [f"The overlaps of predicted targets with the {p_} genes were not tested against regulon size.",
             f"Storey's q-value correction: the null proportion was estimated at λ=0.5 as {pi0:.3f} (number of p>0.5 divided by 0.5 × {n}), and each Storey q is that estimate multiplied by the Benjamini–Hochberg q. The minimum q is {qmin:.3f} (Benjamini–Hochberg) and {storey.min():.3f} (Storey, {pi0:.3f} × {qmin:.3f}).",
             "The moderated t required for Bonferroni significance and the number of mice at which the largest t would clear it use the moderated degrees of freedom of the empirical-Bayes fit; the number of mice is an illustration and not a power calculation.",
             f"The human test compared per-donor mean AUCell activity between {n_asd} donors with ASD and {n_ctl} controls with an unadjusted two-sided Mann–Whitney test.",
             "The mouse effect in the cross-species comparison is the negated limma coefficient (AUCell logFC), whereas the human effect is Cohen's d; the Spearman correlation depends only on the ranks.",
             f"AUCell breaks ties in the gene ranking at random; the regulon activities are those of the fixed seed {int(json.load(open(f'{A}/2026-04-27_results_inventory/F6_SCENIC/L11_aucell_run.json'))['seed'])}, and the nominal set depends on the seed (Supplementary Data 12, sheet AUCell seeds).",
             f"The nucleus-level Wilcoxon p treats nuclei as independent. With four animals per group it is anti-conservative; {nw} regulons pass q<0.05 in mdx23 vs mdx52 on nuclei, {len(lmm_q)}" + (f" ({', '.join(lmm_q)})" if lmm_q else "") + f" with the animal as a random effect (Wald z), and {'none' if n_lim == 0 else n_lim} with animal-mean limma.",
             f"Overlap of regulon targets with the {c}: p values are post hoc and the transcription factor is removed from its own targets and from the population (populations A and B, see the sheet Regulon targets vs {sg})."]
    unit = f"Mouse (per-mouse mean AUCell, four mice per genotype) for the animal-level mouse tests; nucleus for the nucleus-level Wilcoxon test (nuclei treated as independent) and the animal as random effect in the mixed model; donor (per-donor mean AUCell) for the human test; transcription factor for the cross-species correlation; gene sets for the target overlap."
    title = f"Candidate regulons at the Dp140-loss step: animal-level and nucleus-level test statistics, target overlap with the {c} genes, and cross-species comparison"
    pts = [f"Title: {title} (ten data sheets).",
           f"Sheet 'All regulons': one row per mouse SCENIC regulon of PN_L6_Htr2c ({n} rows), sorted by p; per-mouse mean AUCell by genotype, logFC (mdx23 minus mdx52, AUCell units), Cohen's d, moderated t, empirical-Bayes p, Benjamini–Hochberg q over {n} regulons, Storey q, and the two depth-adjusted models (8 and 12 mice).",
           f"Sheet 'Test family': summary of the {n} tests (moderated degrees of freedom {dftot:.2f}, Bonferroni t {tcrit:.2f}, largest t {tmax:.2f} for {tmax_reg}, {ncand} nominal against {0.05 * n:.1f} expected, Kolmogorov–Smirnov D={ks.statistic:.3f}, p={ks.pvalue:.3f}); rows {n0 + 1} to {len(sh['df'])} for the nucleus-level Wilcoxon test ({nw} at BH q<0.05, {nlo} lower and {nhi} higher in mdx52).",
           f"Storey q: null proportion {pi0:.3f} estimated at λ=0.5; minimum Storey q {storey.min():.3f} ({pi0:.3f} × minimum Benjamini–Hochberg q {qmin:.3f}). No regulon passes either correction.",
           f"Sheet 'Candidates and targets': one row per candidate at nominal p<0.05 ({ncand} rows; {dec} lower and {inc} higher in mdx52; strict wild type > mdx23 > mdx52 ordering in {names(sorted(ordering))}), with predicted targets among the {p_} pseudo-bulk genes and the {c}-gene cell-wise signature (overlaps not tested against regulon size).",
           f"Sheet 'Sensitivity models': primary test and the two depth-adjusted models (3 rows; with depth as a covariate {INFO['a8_kept']} of the {ncand} candidates stay at nominal p<0.05, Hivep2 p={INFO['a8_hivep2_p']:.1e}, minimum q {INFO['a8_minq']:.3f} for {INFO['a8_minq_reg']}); 'Prespecified TFs': the {len(s2)} factors specified in advance (only the {nfam} that exist as regulons tested; smallest p {pmin['P.Value']:.4f} for {pmin.TF}, Benjamini–Hochberg q {pmin.BH_q_within_prespecified_family:.3f}).",
           f"Sheets 'Cross-species', 'Cross-species TFs' ({len(xtf)} rows) and 'Human regulons' ({len(hum)} rows): de novo SCENIC of the HTR2C-positive L5/6 sub-cluster of the idiopathic ASD data; Spearman rho={m(rc.statistic, '.2f')} (p={rc.pvalue:.2f}) across {len(c4)} shared factors under MGI one-to-one orthologs, same direction in {int(c4.same_direction.sum())}; human regulons at nominal p<0.05: {', '.join(hs) or 'none'}.",
           f"Sheet 'Regulons, nucleus level': all {n} mouse regulons in the two contrasts ({2 * n} rows): {nw} pass q<0.05 by the nucleus Wilcoxon test in mdx23 vs mdx52, {len(lmm_q)} by the mixed model" + (f" ({', '.join(lmm_q)})" if lmm_q else "") + f", {n_lim} by limma.",
           f"Sheet 'Regulon targets vs {sg}': TF-self-excluded target overlap with the {c} genes for all {n} regulons in two populations (targeted genes, expressed genes) with q over {n} and within the {ncand} candidates, and the overlapping genes (details for the {n_cwith} candidates with overlap).",
           f"Units: mouse (four per genotype) for the animal-level mouse tests, nucleus for the nucleus-level tests, donor ({n_asd} ASD, {n_ctl} control) for the human test, transcription factor for the cross-species correlation, gene set for the target overlap."]
    ent = finish(9, title, sheets, unit, tests, abbrev, notes, ck, pts,
                 extra=dict(from_manuscript_text=["Klf7 note text 'Krüppel-like factor 7, an ASD-associated gene' and citation key tian2022klf7, rendered from refs.bib"], dr_variant=DR.VARIANT,
                            dr_values=json.loads(json.dumps(INFO, default=lambda o: o.item() if hasattr(o, "item") else str(o)))))
    return ent
