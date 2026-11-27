"""Supplementary Data build key 8 (final Supplementary Data 12): CellChat pathways onto PN_L6_Htr2c ranked by the absolute
and the signed contrast, from the main mirror (stage 3, B1; 2026-10-22). Port of sd8() of v3/build_supp_data_B.py (which the
v4 build copied from the v3 workbook). The pathway table is recomputed from the receiver delta table of the mirror (M11 on the
L10 CellChat fits of the doublet rerun) and asserted against the mirror's M11 pathway table and summary; the v3 assertions
against the v2 text are dropped (the rerun changes the ranking: preregistration item 6, weakened with direction kept)."""
from sd4_common import *

CC = f"{A}/2026-09-07_cellchat_rerun/data"
DELTA = f"{A}/2026-04-27_results_inventory/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv"
MINUS = "−"


def m(x, fmt):
    return format(x, fmt).replace("-", MINUS)


def build8():
    ck = Check("SD8")
    d = pd.read_csv(DELTA)
    S = json.load(open(f"{CC}/M11_receiver_delta_summary.json")); L10 = json.load(open(f"{CC}/L10_run.json"))
    T = pd.read_csv(f"{CC}/M11_pathway_table_PN_L6_Htr2c.tsv", sep="\t").set_index("pathway")
    ck.eq("target", set(d.target), {"PN_L6_Htr2c"}, src=os.path.basename(DELTA))
    d52 = d.delta52.notna(); d23 = d.delta23.notna(); j = d52 & d23
    ck.eq("scored counts = M11 summary (rows, delta52, lower, delta23, joint)", (len(d), int(d52.sum()), int((d.delta52[d52] < 0).sum()), int(d23.sum()), int(j.sum())),
          (S["n_rows"], S["n_delta52"], S["n_delta52_lower"], S["n_delta23"], S["n_joint"]), src="M11_receiver_delta_summary.json")
    jj = d[j]
    t = jj.groupby("pathway_name").agg(n=("delta52", "size"), m23=("delta23", "mean"), m52=("delta52", "mean"))
    t["absc"] = t.m52.abs() - t.m23.abs(); t["sgn"] = t.m52 - t.m23
    t["r_abs"] = t.absc.rank(ascending=False, method="first").astype(int)
    t["r_sgn"] = t.sgn.rank(ascending=True, method="first").astype(int)
    n23 = d[d23].groupby("pathway_name").size(); n52 = d[d52].groupby("pathway_name").size(); nrow = d.groupby("pathway_name").size()
    t = t.sort_values("r_abs")
    ck.eq("pathways = M11 pathway table", sorted(t.index), sorted(T.index), src="M11_pathway_table_PN_L6_Htr2c.tsv")
    for pw in t.index:
        ck.eq(f"{pw}: n joint, mdx23, mdx52, rows", (int(t.n[pw]), int(n23.get(pw, 0)), int(n52.get(pw, 0)), int(nrow.get(pw, 0))),
              (int(T.n_joint[pw]), int(T.n_scored_mdx23[pw]), int(T.n_scored_mdx52[pw]), int(T.n_rows[pw])), src="M11_pathway_table_PN_L6_Htr2c.tsv")
        ck.eq(f"{pw}: means and contrasts", tuple(round(float(v), 12) for v in (t.m23[pw], t.m52[pw], t.absc[pw], t.sgn[pw])),
              tuple(round(float(v), 12) for v in (T.mean_d23[pw], T.mean_d52[pw], T.abs_contrast[pw], T.signed_diff[pw])), src="M11_pathway_table_PN_L6_Htr2c.tsv")
        ck.eq(f"{pw}: ranks", (int(t.r_abs[pw]), int(t.r_sgn[pw])), (int(T.rank_abs[pw]), int(T.rank_signed[pw])), src="M11_pathway_table_PN_L6_Htr2c.tsv")
    ck.eq("top three by the absolute contrast = M11 summary", list(t.index[:3]), list(S["top3_abs_contrast"]), src="M11_receiver_delta_summary.json")
    top_a = set(t.index[t.r_abs <= 5]); top_s = set(t.index[t.r_sgn <= 5])
    rev = [pw for pw in t.index if np.sign(t.m23[pw]) != np.sign(t.m52[pw])]
    rows = []
    for pw in t.index:
        rows.append({"Pathway": pw, "Interactions scored in both genotypes (n)": int(t.n[pw]), "Interactions scored in mdx23 (n)": int(n23.get(pw, 0)),
                     "Interactions scored in mdx52 (n)": int(n52.get(pw, 0)), "Mean Δ in mdx23 (mdx23 minus wild type)": float(t.m23[pw]),
                     "Mean Δ in mdx52 (mdx52 minus wild type)": float(t.m52[pw]), "Absolute contrast |mean Δ mdx52| − |mean Δ mdx23|": float(t.absc[pw]),
                     "Rank by the absolute contrast": int(t.r_abs[pw]), "Signed difference, mean Δ mdx52 − mean Δ mdx23": float(t.sgn[pw]),
                     "Rank by the signed difference": int(t.r_sgn[pw]), "In the top five of both rankings": pw in (top_a & top_s),
                     "Mean Δ of opposite sign in the two genotypes": pw in rev})
    df = pd.DataFrame(rows)
    cols = [("Pathway", "CellChatDB.mouse pathway annotation of the ligand-receptor pairs (Glutamate is the glutamatergic input)"),
            ("Interactions scored in both genotypes (n)", "Interactions onto PN_L6_Htr2c (one ligand-receptor pair from one source cell type) with a communication probability change in both mdx23 and mdx52; the means below are taken over these"),
            ("Interactions scored in mdx23 (n)", "Interactions of the pathway with a change scored in mdx23 against wild type"),
            ("Interactions scored in mdx52 (n)", "Interactions of the pathway with a change scored in mdx52 against wild type"),
            ("Mean Δ in mdx23 (mdx23 minus wild type)", "Mean over the jointly scored interactions of the change in CellChat communication probability, mdx23 minus wild type"),
            ("Mean Δ in mdx52 (mdx52 minus wild type)", "Mean over the jointly scored interactions of the change in communication probability, mdx52 minus wild type"),
            ("Absolute contrast |mean Δ mdx52| − |mean Δ mdx23|", "Dp140-specificity of the pathway, computed from the two pathway means (not the mean of per-interaction contrasts)"),
            ("Rank by the absolute contrast", "1 = largest absolute contrast"), ("Signed difference, mean Δ mdx52 − mean Δ mdx23", "Difference of the two pathway means"),
            ("Rank by the signed difference", "1 = most negative signed difference (largest further decrease in mdx52)"),
            ("In the top five of both rankings", "yes if the pathway ranks in the top five by both the absolute contrast and the signed difference"),
            ("Mean Δ of opposite sign in the two genotypes", "yes if the pathway mean change is positive in one genotype and negative in the other")]
    top3 = list(t.index[:3]); glu = t.loc["Glutamate"] if "Glutamate" in t.index else None
    shared = ", ".join(pw for pw in t.index if pw in (top_a & top_s))
    nI = L10["n_interactions"]
    sheet = dict(name="Pathway ranking", df=df, columns=cols, numfmt={k: "0.0000" for k in df.columns if k.startswith(("Mean", "Absolute", "Signed"))},
                 description=f"One row per CellChat pathway with at least one interaction onto PN_L6_Htr2c scored in both genotypes ({len(t)} rows), sorted by the absolute contrast.",
                 sources=[DELTA, f"{CC}/M11_pathway_table_PN_L6_Htr2c.tsv", f"{CC}/M11_receiver_delta_summary.json", f"{CC}/L10_run.json"],
                 unit="Ligand-receptor interaction (one pair from one source cell type onto PN_L6_Htr2c)", tests=["None (descriptive ranking)"], notes=[])
    notes = ["The pathway contrasts were computed from the pathway mean Δ of each genotype, |mean Δ_mdx52| − |mean Δ_mdx23| and mean Δ_mdx52 − mean Δ_mdx23, over the interactions scored in both genotypes.",
             f"By the absolute contrast the top three pathways are {', '.join(top3)} ({', '.join(f'{t.absc[p]:.3f}' for p in top3)})" + (f"; Glutamate is {int(glu.r_abs)}th ({glu.absc:.3f}; mean Δ {m(glu.m52, '.3f')} in mdx52 and {m(glu.m23, '.3f')} in mdx23, lower in both)." if glu is not None else "."),
             f"{len(top_a & top_s)} of the top five pathways are shared between the two rankings ({shared}).",
             (f"The mean change has opposite signs in the two genotypes in {len(rev)} pathways: " + "; ".join(
                 f"{pw} ({m(t.m23[pw], '+.4f')} in mdx23, {m(t.m52[pw], '+.4f')} in mdx52; rank {int(t.r_sgn[pw])} by the signed difference, {int(t.r_abs[pw])} by the absolute contrast)" for pw in rev) + ".") if rev else "No pathway changes sign between the two genotypes.",
             f"Of the {int(d52.sum())} interactions scored in mdx52 against wild type, {int((d.delta52[d52] < 0).sum())} were lower in mdx52; {int(d23.sum())} were scored in mdx23 and {int(j.sum())} in both.",
             f"CellChat {L10['cellchat_version']} ({L10['db']}, min.cells {L10['min_cells']}, {L10['seed']}) was run once per genotype on the pooled nuclei of four animals ({f_(nI['WT'])}, {f_(nI['mdx23'])}, and {f_(nI['mdx52'])} interactions in wild type, mdx23, and mdx52), so the rankings are descriptive and carry no inferential statistics."]
    finish(8, "CellChat pathways onto PN_L6_Htr2c ranked according to the absolute and the signed contrast", [sheet],
           "Ligand-receptor interaction (one pair from one source cell type onto PN_L6_Htr2c), from one CellChat fit per genotype on nuclei pooled over four animals; no animal-level replication.",
           [("None", "Descriptive ranking; no test.")],
           "CellChat, cell–cell communication inference; Δ, change in communication probability from wild type; CADM, cell adhesion molecule; GABA-B, γ-aminobutyric acid type B receptor; NCAM, neural cell adhesion molecule; ADGRL, adhesion G protein-coupled receptor L (latrophilin); NRXN, neurexin; PTPR, receptor-type protein tyrosine phosphatase.",
           notes, ck, [f"One sheet, Pathway ranking ({len(t)} rows); top three by the absolute contrast {', '.join(top3)}; sign-reversing pathways {', '.join(rev) if rev else 'none'}."],
           extra={"sign_reversing_pathways": rev, "top3_abs": top3, "dr_variant": DR.VARIANT})
    return rev


f_ = drsupp.f
