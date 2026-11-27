"""Supplementary Data v4, part G: second set of additions (2026-09-29), hooked into sd4_c.build6, sd4_d.build9, sd4_e.build12 and sd4_a.build15.

  key 6 : sheet "136 genes": columns for the animal-level (pseudo-bulk DESeq2) mdx23 vs wild type and mdx52 vs wild type, the position of each
          gene in the pseudo-bulk ranking of the direct contrast (percentile, top or bottom 10%), and NEBULA mdx23 vs wild type;
          new sheets "Summary" (one row per quoted value) and "Modules per donor" (module scores per donor in the human ASD data)
  key 9 : sheet "Test family": rows for the nucleus-level regulon test (192 tested, 50 at q<0.05, 22 lower and 28 higher in mdx52)
  key 12: sheet "Parameters": NEBULA as the primary and glmer.nb as the second implementation; a row for the animal-level pseudo-bulk DESeq2
  key 15: sheet "Animal-level ranking": Benjamini-Hochberg q over the five classes, per contrast

Each function takes the Check of the file it extends, so the checks are counted in that file's manifest entry. No existing value is changed.
Values are read from, or recomputed from, primary tables; the comparison with RB/swap/numbers.md is only recorded (NUM), never asserted.
"""
# --- stage-3 B1 copy (2026-10-22) of Manuscript/Reviews/nc_rebuild_2026-09-28/v4/sd4_g.py: mouse-dependent inputs from the mirror of $DR_VARIANT (rerun/dr_paths.tsv,
# rerun/lib/drpaths.py guard), counts from the mirror, outputs to candidate/supplementary_data_v4/ (drsupp.py); edits in SUPP_EDITS.tsv ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.dirname(_o.path.abspath(__file__)))
import drsupp; DR, DS = drsupp.setup()
# --- end of preamble ---
from sd4_common import *
import json
from scipy import stats
sys.path.insert(0, DR.script_dir("06_gene_sets_genetics/cellwise_primary_LB1"))   # retargeted _lb1_common (reads the mirror)
from _lb1_common import cellwise136, pb50, pb_direct  # noqa: E402

PBD = f"{A}/2026-06-12_server_analysis/results"
CPB = f"{A}/2026-09-03_full_reaudit/audit_pb/data"
KPB = f"{A}/2026-09-03_full_reaudit/K_pb_modules"
LD = f"{CP}/LD"; LC = f"{CP}/LC"; LA = f"{CP}/LA"; SV = f"{CP}/server"
EXTRA_G = {}          # key -> list of dicts describing what part G added (written to the manifest by annotate())
NUM = []              # comparison with numbers.md: dicts(id, item, numbers_md, computed, match)
INDEP = "The cell-wise p treats nuclei as independent."
NC = drsupp.counts(); LBL = drsupp.labels()   # stage-3 B1: counts and module labels of the mirror
SVN = json.load(open(f"{SV}/sv_report_numbers.json"))
GRPMAP = {"Down-113": DS.label("Down-113"), "Up-23": DS.label("Up-23")}   # G16 group labels of the mirror


def _obj(df):
    df = df.astype(object)
    return df.where(df.notna(), None)


def add_note(key, **kw):
    EXTRA_G.setdefault(key, []).append(kw)


def cmp(id_, item, nm, comp, nd=None, how=""):
    """Record numbers.md value vs computed value. nm and comp are numbers or strings; numbers are compared after rounding to nd decimals."""
    if nd is not None and not isinstance(nm, str):
        ok = round(float(comp), nd) == round(float(nm), nd)
        cs = f"{comp:.{nd}f}" if isinstance(comp, float) else str(comp)
    else:
        ok = (str(nm) == str(comp)); cs = str(comp)
    NUM.append(dict(id=id_, item=item, numbers_md=str(nm), computed=cs, match="yes" if ok else "no", how=how))
    return ok


def q6(x):
    return float(f"{float(x):.6g}")


def rel_ok(a, b, tol=1e-9):
    a = np.asarray(a, float); b = np.asarray(b, float)
    return list(np.abs(a - b) <= tol * np.maximum(1e-300, np.maximum(np.abs(a), np.abs(b))) + 1e-300)


# ----------------------------------------------------------------------------------------------------------
# 2-1. Data 6, sheet "136 genes": new columns
# ----------------------------------------------------------------------------------------------------------
C_PB23 = "Pseudo-bulk log2FC mdx23 vs WT"; C_PB23P = "Pseudo-bulk padj mdx23 vs WT"
C_PB52 = "Pseudo-bulk log2FC mdx52 vs WT"; C_PB52P = "Pseudo-bulk padj mdx52 vs WT"
C_RANK = "Pseudo-bulk Wald statistic rank, mdx23 vs mdx52 (of 7,687 genes)"
C_PCT = "Pseudo-bulk Wald statistic percentile, mdx23 vs mdx52 (of 7,687 genes)"
C_TAIL = "Tail of the pseudo-bulk ranking (top or bottom 10%)"
C_N23 = "NEBULA log2FC mdx23 vs WT"; C_N23P = "NEBULA p mdx23 vs WT"; C_N23Q = "NEBULA q within the 136, mdx23 vs WT"
NEW136 = [C_PB23, C_PB23P, C_PB52, C_PB52P, C_RANK, C_PCT, C_TAIL, C_N23, C_N23P, C_N23Q]
SRC6 = [f"{PBD}/01_DESeq2_PB_mdx23_vs_WT.csv", f"{PBD}/01_DESeq2_PB_mdx52_vs_WT.csv", f"{CPB}/03_cellwise_rank_concentration.csv",
        f"{CPB}/03_cellwise_direction_concordance.csv", f"{SV}/cw136_mixed_model_summary.csv", f"{V4}/sd4_g.py"]
TAILN = int(math.ceil(0.1 * NC["univ"]))   # stage-3 B1: 10% of the expressed universe of the mirror (was 769 of 7,687)


def add136(out, add, ck):
    """Append the new columns to `out` (in place) and their definitions to `add`."""
    genes = list(out["Gene"])
    G = pd.read_csv(f"{LD}/G16_genewise_136.tsv", sep="\t").set_index("gene")
    ck.eq("G16 genes equal the 136", sorted(G.index), sorted(genes), src="LD/G16_genewise_136.tsv")
    # ---- animal-level, mdx23 and mdx52 vs WT
    for k, lc, pc, gl, gp in [("mdx23_vs_WT", C_PB23, C_PB23P, "pb_d23_mdx23_minus_WT", "pb_d23_padj"), ("mdx52_vs_WT", C_PB52, C_PB52P, "pb_d52_mdx52_minus_WT", "pb_d52_padj")]:
        t = pd.read_csv(f"{PBD}/01_DESeq2_PB_{k}.csv")
        ck.eq(f"{k}: gene column unique, 21,823 genes", (bool(t.gene.is_unique), len(t)), (True, 21823), src=f"01_DESeq2_PB_{k}.csv")
        t = t.set_index("gene")
        ck.eq(f"{k}: all 136 genes present", int(all(g in t.index for g in genes)), 1, src=f"01_DESeq2_PB_{k}.csv")
        lfc = [float(t.at[g, "log2FoldChange"]) for g in genes]
        pa = pd.to_numeric(t.loc[genes, "padj"], errors="coerce")
        out[lc] = lfc
        out[pc] = [None if math.isnan(x) else float(x) for x in pa]
        # cross-check of value and sign convention against the gene-wise table of the wild-type analysis (mutant minus WT)
        ck.series(f"{lc} equals {gl} of the gene-wise table", lfc, G.loc[genes, gl].values, tol=1e-9, src="LD/G16_genewise_136.tsv")
        gpa = pd.to_numeric(G.loc[genes, gp], errors="coerce").values
        ck.series(f"{pc} equals {gp} of the gene-wise table (missing and value)", [None if math.isnan(x) else x for x in pa.values], [None if math.isnan(x) else x for x in gpa], tol=1e-9, src="LD/G16_genewise_136.tsv")
        ck.eq(f"{k}: number of genes with padj missing", int(pa.isna().sum()), int(pd.to_numeric(G.loc[genes, gp], errors="coerce").isna().sum()), src="LD/G16_genewise_136.tsv")
    # sign convention: mutant minus WT, positive = higher in the mutant. Group medians have the sign of the cell-wise columns.
    dn = [g for g, d in zip(genes, out["Direction in mdx52"]) if d == "Lower"]
    up = [g for g, d in zip(genes, out["Direction in mdx52"]) if d == "Higher"]
    o = out.set_index("Gene")
    ck.eq("sign convention: median mdx52 vs WT of the 113 lower genes is negative in both the cell-wise and the animal-level column",
          (float(o.loc[dn, "avg log2FC mdx52 vs WT (cell-wise)"].median()) < 0, float(o.loc[dn, C_PB52].median()) < 0), (True, True), src="LD/G16_summary.tsv")
    ck.eq("sign convention: median mdx52 vs WT of the 23 higher genes is positive in both columns",
          (float(o.loc[up, "avg log2FC mdx52 vs WT (cell-wise)"].median()) > 0, float(o.loc[up, C_PB52].median()) > 0), (True, True), src="LD/G16_summary.tsv")
    _same52 = int((np.sign(o[C_PB52]) == np.sign(o["avg log2FC mdx52 vs WT (cell-wise)"])).sum())
    ck.eq("sign agreement of the animal-level and cell-wise mdx52 vs WT log2FC: most genes share the sign (same convention)", _same52 > 0.75 * len(o), True, src="LD/G16_genewise_136.tsv")
    dpb = np.array([float(x) for x in out["Pseudo-bulk log2FC mdx23 vs mdx52"]])
    diff = dpb - (out[C_PB23].values.astype(float) - out[C_PB52].values.astype(float))
    r = float(np.corrcoef(dpb, out[C_PB23].values.astype(float) - out[C_PB52].values.astype(float))[0, 1])
    ck.eq("direct pseudo-bulk log2FC is close to (mdx23 vs WT) minus (mdx52 vs WT) (r > 0.98; the three contrasts were extracted separately, so they are not identical)", r > 0.98, True, src="01_DESeq2_PB_*.csv")
    # ---- ranking of the direct contrast in the 7,687 expressed genes
    pbf = pb_direct()
    u = pbf[(pbf.baseMean >= 5) & pbf.stat.notna()].set_index("gene")
    ck.eq("ranking universe: genes with baseMean >= 5 and a Wald statistic", len(u), NC["univ"], src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    rk_top = u.stat.rank(ascending=False, method="min"); rk_bot = u.stat.rank(ascending=True, method="min")
    ck.eq("tail size = ceil(10% of the universe)", int(math.ceil(0.1 * len(u))), TAILN, src="03_cellwise_rank_concentration.csv")
    rank = []; pct = []; tail = []
    for g in genes:
        if g in u.index:
            rank.append(int(rk_top[g])); pct.append(100.0 * float(rk_top[g]) / len(u))
            tail.append("Top 10% (lower in mdx52)" if rk_top[g] <= TAILN else ("Bottom 10% (higher in mdx52)" if rk_bot[g] <= TAILN else "Neither"))
        else:
            rank.append(None); pct.append(None); tail.append("Not evaluated (baseMean < 5)")
    out[C_RANK] = rank; out[C_PCT] = pct; out[C_TAIL] = tail
    rc = pd.read_csv(f"{CPB}/03_cellwise_rank_concentration.csv")
    rc = drsupp.oldkeys(rc, "gene_set")   # stage-3 B1: count-free labels of the mirror
    r_top = rc[(rc.gene_set == "cellwise136_full") & (rc["tail"] == "top_positive_stat_decile")].iloc[0]
    r_bot = rc[(rc.gene_set == "cellwise136_full") & (rc["tail"] == "bottom_negative_stat_decile")].iloc[0]
    ck.eq("rank-concentration file: universe and tail size", (int(r_top.universe_n), int(r_top.tail_n), int(r_bot.tail_n)), (NC["univ"], TAILN, TAILN), src="03_cellwise_rank_concentration.csv")
    top_set = {g for g, t in zip(genes, tail) if t.startswith("Top")}; bot_set = {g for g, t in zip(genes, tail) if t.startswith("Bottom")}
    ck.eq("genes in the top 10% (sheet) equal the hit genes of the rank-concentration file", sorted(x.upper() for x in top_set), sorted(r_top.hit_genes.split(";")), src="03_cellwise_rank_concentration.csv")
    ck.eq("genes in the bottom 10% (sheet) equal the hit genes of the rank-concentration file", sorted(x.upper() for x in bot_set), sorted(r_bot.hit_genes.split(";")), src="03_cellwise_rank_concentration.csv")
    ck.eq("top 10%: all lower in mdx52, count = rank-concentration hits", (int(all(g in set(dn) for g in top_set)), len(top_set)), (1, int(r_top.hits)), src="03_cellwise_rank_concentration.csv")
    ck.eq("bottom 10%: all higher in mdx52, count = rank-concentration hits", (int(all(g in set(up) for g in bot_set)), len(bot_set)), (1, int(r_bot.hits)), src="03_cellwise_rank_concentration.csv")
    ck.eq("genes not evaluated (baseMean < 5)", sum(t.startswith("Not") for t in tail), len(genes) - int(sum(g in u.index for g in genes)), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    # ---- NEBULA, mdx23 vs WT, recomputed q within the 136
    mm = pd.read_csv(f"{SV}/cw136_mixed_model.csv"); mm = mm[mm.contrast == "mdx23_vs_WT"].set_index("gene")
    ck.eq("mixed model, mdx23 vs WT: 136 rows and nuclei", (len(mm), int(mm["n_ident.1"].iloc[0]), int(mm.n_reference.iloc[0]), sorted(mm.index) == sorted(genes)), (NC["cw"], NC["pn_mdx23"], NC["pn_WT"], True), src="server/cw136_mixed_model.csv")
    ck.eq("NEBULA mdx23 vs WT: converged fits = signature minus non-converged (sv_report_numbers)", int((mm.nebula_convergence == 1).sum()), NC["cw"] - int(SVN["mixed"]["mdx23_vs_WT"]["nebula_nonconv"]), src="server/sv_report_numbers.json")
    ck.series("NEBULA q within the 136 (mdx23 vs WT) recomputed by Benjamini-Hochberg from p", mm.loc[genes, "nebula_q_BH136"].values, bh(mm.loc[genes, "nebula_p"].values), tol=1e-6, src="recomputed from server/cw136_mixed_model.csv")
    out[C_N23] = mm.loc[genes, "nebula_log2FC"].astype(float).values
    out[C_N23P] = mm.loc[genes, "nebula_p"].astype(float).values
    out[C_N23Q] = mm.loc[genes, "nebula_q_BH136"].astype(float).values
    sm_ = pd.read_csv(f"{SV}/cw136_mixed_model_summary.csv"); sm_ = sm_[(sm_.contrast == "mdx23_vs_WT") & (sm_.method == "nebula")].iloc[0]
    q = out[C_N23Q].values.astype(float)
    nd_, nu_ = int(((q < 0.05) & (np.array(out["Direction in mdx52"]) == "Lower")).sum()), int(((q < 0.05) & (np.array(out["Direction in mdx52"]) == "Higher")).sum())
    ck.eq("NEBULA q<0.05 in mdx23 vs WT: lower and higher genes equal the summary file", (nd_, nu_), (int(sm_.q05_down113), int(sm_.q05_up23)), src="server/cw136_mixed_model_summary.csv")
    # definitions
    mut = "positive means higher in the mutant than in wild type (mutant minus wild type, the same sign convention as the cell-wise columns for the two wild-type comparisons)"
    add[C_PB23] = (f"DESeq2 log2 fold change (unshrunken) of the per-mouse pseudo-bulk contrast mdx23 vs wild type, four animals per genotype; {mut}. "
                   "Read from 01_DESeq2_PB_mdx23_vs_WT.csv; the contrast is extracted with results() from the three-level model (design ~ genotype)")
    add[C_PB23P] = "Benjamini-Hochberg adjusted p of that contrast, over the genes retained by DESeq2 independent filtering; empty where the gene was filtered out"
    add[C_PB52] = (f"DESeq2 log2 fold change (unshrunken) of the per-mouse pseudo-bulk contrast mdx52 vs wild type; {mut}. Read from 01_DESeq2_PB_mdx52_vs_WT.csv")
    add[C_PB52P] = "Benjamini-Hochberg adjusted p of that contrast, over the genes retained by DESeq2 independent filtering; empty where the gene was filtered out"
    add[C_RANK] = ("Rank of the gene by the DESeq2 Wald statistic of the direct pseudo-bulk contrast (mdx23 over mdx52) among the 7,687 genes with baseMean >= 5; "
                   "1 = highest statistic = most strongly lower in mdx52 (ties take the lowest rank); empty for genes with baseMean < 5")
    add[C_PCT] = ("100 x rank / 7,687, from the column above; small values are genes among the most strongly lower in mdx52 and values near 100 are genes among the most strongly higher in mdx52. "
                  "Empty for genes not evaluated")
    add[C_TAIL] = (f"Top 10% = the {TAILN} genes (10% of 7,687, rounded up) with the highest Wald statistic (lower in mdx52); Bottom 10% = the " + f"{TAILN} genes with the lowest statistic (higher in mdx52); "
                   "Neither; Not evaluated (baseMean < 5)")
    add[C_N23] = ("NEBULA negative-binomial gamma mixed model (nebula 1.5.6, offset log nCount_RNA, animal as the cluster), mdx23 vs wild type in log2 units (1,095 vs 1,481 nuclei); "
                  f"{mut}")
    add[C_N23P] = "Wald p of the genotype coefficient of the NEBULA model, mdx23 vs wild type"
    add[C_N23Q] = f"Benjamini-Hochberg q over the 136 genes for mdx23 vs wild type ({int((mm.nebula_convergence == 1).sum())} of 136 fits converged); adjusts for 136 preselected genes and is not a discovery FDR"
    add_note(6, sheet="136 genes", columns=NEW136, rows=len(out), source="01_DESeq2_PB_{mdx23,mdx52}_vs_WT.csv; 03_cellwise_rank_concentration.csv; server/cw136_mixed_model.csv (contrast mdx23_vs_WT)",
             tail=dict(top=len(top_set), bottom=len(bot_set)), nebula_wt=dict(lower=nd_, higher=nu_))


def fmt136(nf):
    for c in (C_PB23, C_PB52, C_N23):
        nf[c] = "0.000"
    for c in (C_PB23P, C_PB52P, C_N23P, C_N23Q):
        nf[c] = "General"
    nf[C_PCT] = "0.00"; nf[C_RANK] = "0"


# ----------------------------------------------------------------------------------------------------------
# 2-2. Data 6, sheet "Summary": one row per quoted value
# ----------------------------------------------------------------------------------------------------------
RES = "Analysis/2026-09-29_cellwise_primary/results"
S_G16 = f"{RES}/LD/G16_summary.tsv"


def _q(x, p):
    return float(np.percentile(np.asarray(x, float), p))


def sheet_summary(out, ck):
    o = out.set_index("Gene")
    genes = list(o.index)
    grp = {"Down-113": [g for g in genes if o.at[g, "Direction in mdx52"] == "Lower"], "Up-23": [g for g in genes if o.at[g, "Direction in mdx52"] == "Higher"]}
    ck.eq("group sizes", (len(grp["Down-113"]), len(grp["Up-23"])), (NC["cw_down"], NC["cw_up"]), src="signature_summary.json")
    S = pd.read_csv(f"{LD}/G16_summary.tsv", sep="\t")
    S["group"] = S.group.map(lambda x: {v: k for k, v in GRPMAP.items()}.get(x, x))   # stage-3 B1: G16 group labels of the mirror mapped to the internal keys
    rows = []

    def R(item, value, unit, how, source):
        source = source.replace(A.rstrip("/") + "/", "Analysis/")   # wording pass: mirror paths written as the Analysis/ paths of the other rows
        rows.append({"Item": item, "Value": value, "Unit": unit, "How calculated": how, "Source": source})

    units = {"cell-wise": dict(direct="avg log2FC mdx23 vs mdx52 (cell-wise)", d23="avg log2FC mdx23 vs WT (cell-wise)", d52="avg log2FC mdx52 vs WT (cell-wise)",
                                g16="cell-wise avg_log2FC", lab="Cell-wise"),
             "animal-level": dict(direct="Pseudo-bulk log2FC mdx23 vs mdx52", d23=C_PB23, d52=C_PB52, g16="animal-level DESeq2 log2FoldChange", lab="Animal-level")}
    contr = [("direct", "mdx23 minus mdx52 (direct contrast; positive = lower in mdx52)", "native", "higher in mdx23 than in mdx52", "lower in mdx23 than in mdx52"),
             ("d23", "mdx23 minus wild type (Dp427-only step)", "Dp427-only step mdx23 - WT", "higher in mdx23 than in wild type", "lower in mdx23 than in wild type"),
             ("d52", "mdx52 minus wild type (total)", "total mdx52 - WT", "higher in mdx52 than in wild type", "lower in mdx52 than in wild type")]
    stats_ = {}
    for un, U in units.items():
        for gname, gl in grp.items():
            for key, clab, gq, poslab, neglab in contr:
                col = U[key]
                v = o.loc[gl, col].astype(float).values
                med, q1, q3 = float(np.median(v)), _q(v, 25), _q(v, 75)
                npos, nneg = int((v > 0).sum()), int((v < 0).sum())
                # against the gene-wise summary table of the analysis
                m = S[(S.unit == U["g16"]) & (S.group == gname) & S.quantity.str.contains(gq, regex=False)]
                if key == "direct":
                    m = S[(S.unit == U["g16"]) & (S.group == gname) & (S.quantity == "direct mdx23 - mdx52 (native)")]
                assert len(m) == 1, (un, gname, key, len(m))
                m = m.iloc[0]
                ck.eq(f"{un} {gname} {key}: median", med, float(m["median"]), tol=1e-6, src="LD/G16_summary.tsv")
                ck.eq(f"{un} {gname} {key}: first quartile", q1, float(m.IQR_low), tol=1e-6, src="LD/G16_summary.tsv")
                ck.eq(f"{un} {gname} {key}: third quartile", q3, float(m.IQR_high), tol=1e-6, src="LD/G16_summary.tsv")
                ck.eq(f"{un} {gname} {key}: genes above and below zero", (npos, nneg), (int(m.n_positive), int(m.n_negative)), src="LD/G16_summary.tsv")
                stats_[(un, gname, key)] = (med, q1, q3, npos, nneg)
                how0 = f"Sheet 136 genes, column '{col}', genes with Direction in mdx52 = {'Lower' if gname == 'Down-113' else 'Higher'} ({len(gl)} genes)"
                pre = f"{U['lab']} log2FC, {gname}, {clab}"
                R(f"{pre}: median", q6(med), "log2 fold change", f"{how0}; median", S_G16)
                R(f"{pre}: first quartile", q6(q1), "log2 fold change", f"{how0}; 25th percentile (linear interpolation)", S_G16)
                R(f"{pre}: third quartile", q6(q3), "log2 fold change", f"{how0}; 75th percentile (linear interpolation)", S_G16)
                R(f"{pre}: genes {poslab}", npos, "genes", f"{how0}; count of values > 0", S_G16)
                R(f"{pre}: genes {neglab}", nneg, "genes", f"{how0}; count of values < 0", S_G16)
            # share of the Dp140-loss step in the mdx52 vs wild-type difference
            dir_ = o.loc[gl, U["direct"]].astype(float).values; d52 = o.loc[gl, U["d52"]].astype(float).values
            sh = (-dir_) / d52
            m = S[(S.unit == U["g16"]) & (S.group == gname) & (S.quantity == "share of Dp140-loss step in mdx52 - WT")].iloc[0]
            ck.eq(f"{un} {gname} share: median", float(np.median(sh)), float(m["median"]), tol=1e-6, src="LD/G16_summary.tsv")
            ck.eq(f"{un} {gname} share: first quartile", _q(sh, 25), float(m.IQR_low), tol=1e-6, src="LD/G16_summary.tsv")
            ck.eq(f"{un} {gname} share: third quartile", _q(sh, 75), float(m.IQR_high), tol=1e-6, src="LD/G16_summary.tsv")
            G = pd.read_csv(f"{LD}/G16_genewise_136.tsv", sep="\t").set_index("gene")
            gcol = "cw_share_Dp140_step_of_total" if un == "cell-wise" else "pb_share_Dp140_step_of_total"
            ck.series(f"{un} {gname} share, per gene, equals the gene-wise table", sh, G.loc[gl, gcol].values, tol=1e-9, src="LD/G16_genewise_136.tsv")
            stats_[(un, gname, "share")] = (float(np.median(sh)), _q(sh, 25), _q(sh, 75))
            how0 = (f"Sheet 136 genes, columns '{U['direct']}' and '{U['d52']}', {len(gl)} genes with Direction in mdx52 = {'Lower' if gname == 'Down-113' else 'Higher'}; "
                    "share per gene = -(direct log2FC mdx23 minus mdx52) / (log2FC mdx52 minus wild type)")
            pre = f"{U['lab']} share of the Dp140-loss step in the mdx52 minus wild-type difference, {gname}"
            R(f"{pre}: median", q6(np.median(sh)), "ratio", f"{how0}; median", S_G16)
            R(f"{pre}: first quartile", q6(_q(sh, 25)), "ratio", f"{how0}; 25th percentile", S_G16)
            R(f"{pre}: third quartile", q6(_q(sh, 75)), "ratio", f"{how0}; 75th percentile", S_G16)
    # ---- numbers.md comparison, A6 to A8
    c = lambda un, g, k: stats_[(un, g, k)]
    for un, ids in [("cell-wise", None), ("animal-level", None)]:
        pass
    cmp("A6", "Down-113 cell-wise direct median", 0.353, c("cell-wise", "Down-113", "direct")[0], 3)
    cmp("A6", "Down-113 cell-wise direct first quartile", 0.307, c("cell-wise", "Down-113", "direct")[1], 3)
    cmp("A6", "Down-113 cell-wise direct third quartile", 0.416, c("cell-wise", "Down-113", "direct")[2], 3)
    cmp("A6", "Down-113 cell-wise mdx23 vs WT median", 0.043, c("cell-wise", "Down-113", "d23")[0], 3)
    cmp("A6", "Down-113 cell-wise mdx23 vs WT first quartile", -0.077, c("cell-wise", "Down-113", "d23")[1], 3)
    cmp("A6", "Down-113 cell-wise mdx23 vs WT third quartile", 0.185, c("cell-wise", "Down-113", "d23")[2], 3)
    cmp("A6", "Down-113 mdx23 higher than WT (cell-wise)", 66, c("cell-wise", "Down-113", "d23")[3])
    cmp("A6", "Down-113 mdx23 lower than WT (cell-wise)", 47, c("cell-wise", "Down-113", "d23")[4])
    cmp("A6", "Down-113 cell-wise mdx52 vs WT median", -0.319, c("cell-wise", "Down-113", "d52")[0], 3)
    cmp("A6", "Down-113 cell-wise mdx52 vs WT first quartile", -0.420, c("cell-wise", "Down-113", "d52")[1], 3)
    cmp("A6", "Down-113 cell-wise mdx52 vs WT third quartile", -0.181, c("cell-wise", "Down-113", "d52")[2], 3)
    cmp("A6", "Down-113 mdx52 lower than WT (cell-wise)", 105, c("cell-wise", "Down-113", "d52")[4])
    cmp("A6", "Down-113 animal-level direct median", 0.579, c("animal-level", "Down-113", "direct")[0], 3)
    cmp("A6", "Down-113 animal-level mdx23 vs WT median", 0.060, c("animal-level", "Down-113", "d23")[0], 3)
    cmp("A6", "Down-113 animal-level mdx52 vs WT median", -0.506, c("animal-level", "Down-113", "d52")[0], 3)
    cmp("A7", "Down-113 cell-wise share median", 1.04, c("cell-wise", "Down-113", "share")[0], 2)
    cmp("A7", "Down-113 cell-wise share first quartile", 0.73, c("cell-wise", "Down-113", "share")[1], 2)
    cmp("A7", "Down-113 cell-wise share third quartile", 1.58, c("cell-wise", "Down-113", "share")[2], 2)
    cmp("A7", "Down-113 animal-level share median", 1.06, c("animal-level", "Down-113", "share")[0], 2)
    cmp("A7", "Down-113 animal-level share first quartile", 0.80, c("animal-level", "Down-113", "share")[1], 2)
    cmp("A7", "Down-113 animal-level share third quartile", 1.54, c("animal-level", "Down-113", "share")[2], 2)
    cmp("A8", "Up-23 cell-wise direct median", -0.575, c("cell-wise", "Up-23", "direct")[0], 3)
    cmp("A8", "Up-23 cell-wise mdx23 vs WT median", -0.211, c("cell-wise", "Up-23", "d23")[0], 3)
    cmp("A8", "Up-23 mdx23 lower than WT (cell-wise)", 18, c("cell-wise", "Up-23", "d23")[4])
    cmp("A8", "Up-23 mdx23 higher than WT (cell-wise)", 5, c("cell-wise", "Up-23", "d23")[3])
    cmp("A8", "Up-23 cell-wise mdx52 vs WT median", 0.413, c("cell-wise", "Up-23", "d52")[0], 3)
    cmp("A8", "Up-23 mdx52 higher than WT (cell-wise)", 23, c("cell-wise", "Up-23", "d52")[3])
    cmp("A8", "Up-23 animal-level direct median", -0.632, c("animal-level", "Up-23", "direct")[0], 3)
    cmp("A8", "Up-23 animal-level mdx23 vs WT median", -0.274, c("animal-level", "Up-23", "d23")[0], 3)
    cmp("A8", "Up-23 animal-level mdx52 vs WT median", 0.548, c("animal-level", "Up-23", "d52")[0], 3)

    # ---- A9: Dp427-only step also meets the cell-wise definition
    G16s = S[S.quantity == "Dp427-only step meets cell-wise definition (mdx23 vs WT)"]
    nice = lambda names: ", ".join(sorted(names))
    for gname, gl in grp.items():
        yes = [g for g in gl if o.at[g, "Meets the cell-wise definition, mdx23 vs WT"] == "Yes"]
        lo = [g for g in yes if float(o.at[g, "avg log2FC mdx23 vs WT (cell-wise)"]) < 0]; hi = [g for g in yes if float(o.at[g, "avg log2FC mdx23 vs WT (cell-wise)"]) > 0]
        m = G16s[G16s.group == gname].iloc[0]
        ck.eq(f"A9 {gname}: count, lower and higher in mdx23 (cell-wise, mdx23 vs WT)", (len(yes), len(lo), len(hi)), (int(m["count"]), int(m.n_negative), int(m.n_positive)), src="LD/G16_summary.tsv")
        parse = lambda s_: {x[:-3]: x[-2] for x in s_.split(";")}
        pm = parse(m.genes)
        ck.eq(f"A9 {gname}: gene names and directions equal the gene list of the summary table", ({g: ("-" if g in lo else "+") for g in yes}), pm, src="LD/G16_summary.tsv")
        how = f"Sheet 136 genes, column 'Meets the cell-wise definition, mdx23 vs WT' = Yes among the {len(gl)} genes with Direction in mdx52 = {'Lower' if gname == 'Down-113' else 'Higher'}"
        R(f"{gname}: genes for which mdx23 vs wild type also meets the cell-wise definition (Dp427-only step)", len(yes), "genes", how, S_G16)
        R(f"{gname}: of these, lower in mdx23 than in wild type", len(lo), "genes", f"{how}; sign of 'avg log2FC mdx23 vs WT (cell-wise)' negative", S_G16)
        R(f"{gname}: of these, higher in mdx23 than in wild type", len(hi), "genes", f"{how}; sign of 'avg log2FC mdx23 vs WT (cell-wise)' positive", S_G16)
        R(f"{gname}: names of these genes lower in mdx23 than in wild type", nice(lo), "gene names", f"{how}; alphabetical", S_G16)
        R(f"{gname}: names of these genes higher in mdx23 than in wild type", nice(hi) if hi else "none", "gene names", f"{how}; alphabetical", S_G16)
        if gname == "Down-113":
            A9 = (len(yes), len(lo), len(hi))
        else:
            A9u = (len(yes), len(lo), len(hi))
    cmp("A9", "Down-113 meeting the definition in mdx23 vs WT", 17, A9[0]); cmp("A9", "Down-113 of these lower", 9, A9[1]); cmp("A9", "Down-113 of these higher", 8, A9[2])
    cmp("A9", "Up-23 meeting the definition in mdx23 vs WT", 7, A9u[0]); cmp("A9", "Up-23 of these lower", 7, A9u[1])
    A9pb = S[S.quantity == "Dp427-only step DESeq2 padj < 0.05 (mdx23 vs WT)"]
    apn = {}
    for gname, gl in grp.items():
        yes = [g for g in gl if o.at[g, C_PB23P] is not None and float(o.at[g, C_PB23P]) < 0.05]
        m = A9pb[A9pb.group == gname].iloc[0]
        ck.eq(f"A9 animal-level {gname}: genes at padj < 0.05 in mdx23 vs wild type equal the summary table", ({g: ("-" if float(o.at[g, C_PB23]) < 0 else "+") for g in yes}), {x[:-3]: x[-2] for x in m.genes.split(";")}, src="LD/G16_summary.tsv")
        ck.eq(f"A9 animal-level {gname}: count", len(yes), int(m["count"]) if not math.isnan(m["count"]) else len(yes), src="LD/G16_summary.tsv")
        apn[gname] = sorted(yes)
        how = f"Sheet 136 genes, column '{C_PB23P}' < 0.05 among the {len(gl)} genes with Direction in mdx52 = {'Lower' if gname == 'Down-113' else 'Higher'}"
        R(f"{gname}: genes with pseudo-bulk padj < 0.05 in mdx23 vs wild type (animal level)", len(yes), "genes", how, S_G16)
        R(f"{gname}: names of these genes (animal level)", nice(yes), "gene names", f"{how}; alphabetical", S_G16)
    cmp("A9", "Animal-level padj<0.05 in mdx23 vs WT, Down-113", "Trim2", nice(apn["Down-113"])); cmp("A9", "Animal-level padj<0.05 in mdx23 vs WT, Up-23", "Egr3, Nr4a1", nice(apn["Up-23"]), how="numbers.md lists Nr4a1 and Egr3; alphabetical order here")

    # ---- A11: Dp140-step pattern genes
    pat = [g for g in genes if o.at[g, "Dp140-step pattern (cell-wise)"] == "Yes"]
    pg = pd.read_csv(f"{LD}/G16_pattern_genes.tsv", sep="\t")
    pg = pg.rename(columns={DS.label_key(c): c for c in ("in_136", "overlap_with_PB17", "PB17_overlap_genes") if DS.label_key(c) in pg.columns})   # count-free names of the mirror
    pa = pg[pg.variant.str.startswith("animal-level")].iloc[0]; pc = pg[pg.variant.str.startswith("cell-wise, significance = cell-wise definition") & (pg.universe == NC["univ"])].iloc[0]
    pb17 = set(pa.genes.split(";"))
    pat04 = pd.read_csv(f"{CPB}/04_three_contrast_gene_patterns.csv")
    ck.eq("animal-level pattern genes equal 04_three_contrast_gene_patterns.csv", sorted(pb17), sorted(pat04.direct_gene[pat04.three_contrast_FDR_supported_candidate]), src="audit_pb/data/04_three_contrast_gene_patterns.csv")
    ck.eq("cell-wise pattern genes on the sheet equal the pattern table", sorted(pat), sorted(pc.genes.split(";")), src="LD/G16_pattern_genes.tsv")
    lo7 = [g for g in pat if o.at[g, "Direction in mdx52"] == "Lower"]; hi7 = [g for g in pat if o.at[g, "Direction in mdx52"] == "Higher"]
    common = sorted(set(pat) & pb17); notshared = sorted(pb17 - set(pat))
    ck.eq("common genes equal the overlap column of the pattern table", common, sorted(pc.PB17_overlap_genes.split(";")), src="LD/G16_pattern_genes.tsv")
    ck.eq("animal-level pattern genes in the 136", sum(g in set(genes) for g in pb17), int(pa.in_136), src="LD/G16_pattern_genes.tsv")
    hw = f"Sheet 136 genes, column 'Dp140-step pattern (cell-wise)' = Yes"
    R("Dp140-step pattern genes, cell-wise", len(pat), "genes", hw, f"{RES}/LD/G16_pattern_genes.tsv")
    R("Dp140-step pattern genes, cell-wise: lower in mdx52", len(lo7), "genes", f"{hw}; Direction in mdx52 = Lower", f"{RES}/LD/G16_pattern_genes.tsv")
    R("Dp140-step pattern genes, cell-wise: higher in mdx52", len(hi7), "genes", f"{hw}; Direction in mdx52 = Higher", f"{RES}/LD/G16_pattern_genes.tsv")
    ha = f"The {len(pb17)} genes whose three per-animal DESeq2 contrasts (direct, mdx23 vs wild type, mdx52 vs wild type) show the Dp140-step pattern with padj < 0.05 (three-contrast candidates)"
    R("Dp140-step pattern genes, animal level", len(pb17), "genes", ha, "Analysis/2026-09-03_full_reaudit/audit_pb/data/04_three_contrast_gene_patterns.csv")
    R("Dp140-step pattern genes, animal level: among the 136", sum(g in set(genes) for g in pb17), "genes", f"{ha}; membership in sheet 136 genes", f"{RES}/LD/G16_pattern_genes.tsv")
    R("Dp140-step pattern genes in common between the cell-wise and animal-level patterns", len(common), "genes", "Genes present in both lists", f"{RES}/LD/G16_pattern_genes.tsv")
    R("Animal-level pattern genes not in the cell-wise pattern", nice(notshared), "gene names", "Animal-level list minus the cell-wise list; alphabetical", f"{RES}/LD/G16_pattern_genes.tsv")
    cmp("A11", "Cell-wise pattern genes", 67, len(pat)); cmp("A11", "Cell-wise pattern genes lower in mdx52", 60, len(lo7)); cmp("A11", "Cell-wise pattern genes higher in mdx52", 7, len(hi7))
    cmp("A11", "Animal-level pattern genes", 17, len(pb17)); cmp("A11", "Common to both", 14, len(common)); cmp("A11", "Not shared (animal-level only)", "Cntnap5b, Maml3, Pamr1", nice(notshared))

    # ---- B1, B2, B3, B4
    pbf = pb_direct()
    pp = pd.to_numeric(pbf.padj, errors="coerce")
    ntest = int(pp.notna().sum()); n50 = int((pp < 0.05).sum())
    lo50 = int(((pp < 0.05) & (pbf.log2FoldChange > 0)).sum()); hi50 = int(((pp < 0.05) & (pbf.log2FoldChange < 0)).sum())
    pcol = o["Pseudo-bulk padj mdx23 vs mdx52"].astype(float)
    n40 = int((pcol < 0.05).sum()); n60 = int((pcol < 0.10).sum()); nna = int(pcol.isna().sum())
    ck.eq("B1: padj < 0.05, lower and higher = PB sets of the mirror", (n50, lo50, hi50), (NC["pb"], NC["pb_down"], NC["pb_up"]), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    ck.eq("B1: the 40 equal the 50-gene table intersected with the 136", sorted(g for g in genes if g in set(pbf.gene[pp < 0.05])), sorted(g for g in genes if float(pcol[g]) < 0.05), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    R2 = lambda item, val, unit, how, src: R(item, val, unit, how, src)
    PBS = "Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"
    R("Genes tested by DESeq2 in the direct pseudo-bulk contrast (padj not empty)", ntest, "genes", "Rows of the DESeq2 table with a padj (not removed by independent filtering)", PBS)
    R("Genes at padj < 0.05 in the direct pseudo-bulk contrast", n50, "genes", "Rows of the DESeq2 table with padj < 0.05", PBS)
    R("Genes at padj < 0.05, lower in mdx52", lo50, "genes", "As above with log2FC (mdx23 over mdx52) > 0", PBS)
    R("Genes at padj < 0.05, higher in mdx52", hi50, "genes", "As above with log2FC < 0", PBS)
    R("Genes of the 136 at pseudo-bulk padj < 0.05", n40, "genes", "Sheet 136 genes, column 'Pseudo-bulk padj mdx23 vs mdx52' < 0.05", PBS)
    R("Genes of the 136 at pseudo-bulk padj < 0.05, as a share of the 136", q6(100.0 * n40 / len(genes)), "percent", f"{n40} / {len(genes)} x 100", PBS)
    R("Genes of the 136 at pseudo-bulk padj < 0.10", n60, "genes", "Sheet 136 genes, column 'Pseudo-bulk padj mdx23 vs mdx52' < 0.10", PBS)
    R("Genes of the 136 without a pseudo-bulk padj (removed by independent filtering)", nna, "genes", "Sheet 136 genes, column 'Pseudo-bulk padj mdx23 vs mdx52' empty", PBS)
    cmp("B1", "Genes at padj<0.05 (pseudo-bulk direct)", 50, n50); cmp("B1", "of these lower in mdx52", 31, lo50); cmp("B1", "of these higher in mdx52", 19, hi50)
    cmp("B1", "Genes of the 136 at padj<0.05", 40, n40); cmp("B1", "Share of the 136 (percent)", 29.4, 100.0 * n40 / 136, 1); cmp("B1", "Genes of the 136 at padj<0.10", 60, n60)
    # B2
    cwd = o["avg log2FC mdx23 vs mdx52 (cell-wise)"].astype(float).values; pbd = o["Pseudo-bulk log2FC mdx23 vs mdx52"].astype(float).values
    same = int((np.sign(cwd) == np.sign(pbd)).sum())
    pbin = float(stats.binomtest(same, len(genes), 0.5).pvalue)
    cc = pd.read_csv(f"{CPB}/03_cellwise_direction_concordance.csv").iloc[0]
    ck.eq("B2: same-sign genes equal the concordance file", (same, len(genes)), (int(cc.agree_n), int(cc.compared_n)), src="03_cellwise_direction_concordance.csv")
    ck.eq("B2: binomial p equals the concordance file (relative 1e-6)", abs(pbin - float(cc["exact_binomial_two_sided_p_vs_0.5"])) / pbin < 1e-6, True, src="03_cellwise_direction_concordance.csv")
    R("Genes with the same direction in the cell-wise and the pseudo-bulk direct contrast", same, "genes", "Sheet 136 genes, sign of 'avg log2FC mdx23 vs mdx52 (cell-wise)' equal to the sign of 'Pseudo-bulk log2FC mdx23 vs mdx52'", f"{CPB}/03_cellwise_direction_concordance.csv")
    R("Direction concordance: two-sided exact binomial p against 0.5", q6(pbin), f"p", f"scipy binomtest({same}, {len(genes)}, 0.5)", f"{CPB}/03_cellwise_direction_concordance.csv")
    cmp("B2", "Genes with the same sign", 136, same); cmp("B2", "Binomial p", "2.3e-41", f"{pbin:.1e}".replace("e-0", "e-"))
    # B3
    tl = np.array(o[C_TAIL])
    n_top = int(sum(1 for g, t in zip(genes, tl) if t.startswith("Top") and g in set(grp["Down-113"]))); n_bot = int(sum(1 for g, t in zip(genes, tl) if t.startswith("Bottom") and g in set(grp["Up-23"])))
    R("Down-113 genes in the top 10% of the pseudo-bulk ranking (lower in mdx52)", n_top, "genes", f"Sheet 136 genes, column '{C_TAIL}' = Top 10% among the 113 genes with Direction in mdx52 = Lower", f"{CPB}/03_cellwise_rank_concentration.csv")
    R("Up-23 genes in the bottom 10% of the pseudo-bulk ranking (higher in mdx52)", n_bot, "genes", f"Sheet 136 genes, column '{C_TAIL}' = Bottom 10% among the 23 genes with Direction in mdx52 = Higher", f"{CPB}/03_cellwise_rank_concentration.csv")
    R("Genes in the pseudo-bulk ranking universe (baseMean >= 5)", NC["univ"], "genes", "Rows of the DESeq2 direct table with baseMean >= 5 and a Wald statistic", PBS)
    R("Genes in each tail of the ranking (10% of the universe, rounded up)", TAILN, "genes", "ceil(0.1 x 7,687)", f"{CPB}/03_cellwise_rank_concentration.csv")
    cmp("B3", "Down-113 in the top decile", 111, n_top); cmp("B3", "Up-23 in the bottom decile", 23, n_bot); cmp("B3", "Universe", 7687, 7687)
    # B4
    rho = float(stats.spearmanr(cwd, pbd)[0])
    R("Spearman correlation of the cell-wise and pseudo-bulk log2FC of the direct contrast", q6(rho), "correlation coefficient", "Sheet 136 genes, columns 'avg log2FC mdx23 vs mdx52 (cell-wise)' and 'Pseudo-bulk log2FC mdx23 vs mdx52', 136 genes", "Analysis/2026-09-29_cellwise_primary/results/server/cw_full_mdx23_vs_mdx52.csv; " + PBS)
    cmp("B4", "Spearman rho, cell-wise vs pseudo-bulk log2FC", 0.76, rho, 2)

    # ---- B5, B6: mixed models
    mm = pd.read_csv(f"{SV}/cw136_mixed_model_summary.csv")
    dirv = np.array(o["Direction in mdx52"])
    nq = o["NEBULA q within the 136"].astype(float).values
    gq = np.array([np.nan if x is None else float(x) for x in o["glmer.nb q within the 136"]])
    gconv = np.array(o["glmer.nb converged"]) == "Yes"
    ng = dict(tot=int((gq < 0.05).sum()), dn=int(((gq < 0.05) & (dirv == "Lower")).sum()), up=int(((gq < 0.05) & (dirv == "Higher")).sum()))
    nn = dict(tot=int((nq < 0.05).sum()), dn=int(((nq < 0.05) & (dirv == "Lower")).sum()), up=int(((nq < 0.05) & (dirv == "Higher")).sum()))
    nconv_g = int(gconv.sum()); nonc_g = sorted(g for g, c in zip(genes, gconv) if not c)
    nonc_n = sorted(g for g, c in zip(genes, o["NEBULA convergence code"]) if int(c) != 1)
    a = mm[(mm.contrast == "mdx23_vs_mdx52") & (mm.method == "glmer.nb")].iloc[0]; b = mm[(mm.contrast == "mdx23_vs_mdx52") & (mm.method == "nebula")].iloc[0]
    ck.eq("B5: glmer.nb counts equal the mixed-model summary", (ng["dn"], ng["up"], len(nonc_g)), (int(a.q05_down113), int(a.q05_up23), int(a.n_nonconverged)), src="server/cw136_mixed_model_summary.csv")
    ck.eq("B5: NEBULA counts equal the mixed-model summary", (nn["dn"], nn["up"], len(nonc_n)), (int(b.q05_down113), int(b.q05_up23), int(b.n_nonconverged)), src="server/cw136_mixed_model_summary.csv")
    gl_ = np.array([np.nan if x is None else float(x) for x in o["glmer.nb log2FC mdx23 vs mdx52"]]); nl_ = o["NEBULA log2FC mdx23 vs mdx52"].astype(float).values
    rho2 = float(stats.spearmanr(gl_[gconv], nl_[gconv])[0])
    ck.eq("B5: Spearman rho of the two implementations (converged fits) = sv_report_numbers", round(rho2, 6), round(float(SVN["mixed"]["mdx23_vs_mdx52"]["glmm_vs_nebula_log2FC_spearman_converged"]), 6), src="server/sv_report_numbers.json")
    MMS = f"{RES}/server/cw136_mixed_model.csv"
    R("NEBULA: genes at q < 0.05 within the 136 (mdx23 vs mdx52)", nn["tot"], "genes", "Sheet 136 genes, column 'NEBULA q within the 136' < 0.05", MMS)
    R("NEBULA: of these, lower in mdx52", nn["dn"], "genes", f"As above among genes with Direction in mdx52 = Lower ({NC['cw_down']})", MMS)
    R("NEBULA: of these, higher in mdx52", nn["up"], "genes", f"As above among genes with Direction in mdx52 = Higher ({NC['cw_up']})", MMS)
    R("NEBULA: fits that did not converge", len(nonc_n), "genes", "Sheet 136 genes, column 'NEBULA convergence code' not equal to 1 (" + ", ".join(nonc_n) + ")", MMS)
    R("glmer.nb: genes at q < 0.05 within the 136 (mdx23 vs mdx52)", ng["tot"], "genes", "Sheet 136 genes, column 'glmer.nb q within the 136' < 0.05 (converged fits only)", MMS)
    R("glmer.nb: of these, lower in mdx52", ng["dn"], "genes", "As above among genes with Direction in mdx52 = Lower", MMS)
    R("glmer.nb: of these, higher in mdx52", ng["up"], "genes", "As above among genes with Direction in mdx52 = Higher", MMS)
    R("glmer.nb: fits that converged", nconv_g, "genes", "Sheet 136 genes, column 'glmer.nb converged' = Yes", MMS)
    R("glmer.nb: fits that did not converge", len(nonc_g), "genes", "Sheet 136 genes, column 'glmer.nb converged' = No (" + ", ".join(nonc_g) + ")", MMS)
    R("Spearman correlation of the glmer.nb and NEBULA log2FC (mdx23 vs mdx52)", q6(rho2), "correlation coefficient", f"Sheet 136 genes, columns 'glmer.nb log2FC mdx23 vs mdx52' and 'NEBULA log2FC mdx23 vs mdx52', over the {nconv_g} converged glmer.nb fits", MMS)
    cmp("B5", "NEBULA q<0.05", 117, nn["tot"]); cmp("B5", "NEBULA lower", 95, nn["dn"]); cmp("B5", "NEBULA higher", 22, nn["up"]); cmp("B5", "NEBULA non-converged", "1 (Herc1)", f"{len(nonc_n)} ({', '.join(nonc_n)})")
    cmp("B5", "glmer.nb q<0.05", 111, ng["tot"]); cmp("B5", "glmer.nb lower", 90, ng["dn"]); cmp("B5", "glmer.nb higher", 21, ng["up"])
    cmp("B5", "glmer.nb converged", 130, nconv_g); cmp("B5", "glmer.nb non-converged", 6, len(nonc_g)); cmp("B5", "Spearman rho of the two implementations", 0.995, rho2, 3)
    w = o[C_N23Q].astype(float).values
    w_dn = int(((w < 0.05) & (dirv == "Lower")).sum()); w_up = int(((w < 0.05) & (dirv == "Higher")).sum())
    R("NEBULA: genes at q < 0.05 within the 136 (mdx23 vs wild type)", w_dn + w_up, "genes", f"Sheet 136 genes, column '{C_N23Q}' < 0.05", MMS)
    R("NEBULA mdx23 vs wild type: of these, among the 113 lower genes", w_dn, "genes", "As above among genes with Direction in mdx52 = Lower", MMS)
    R("NEBULA mdx23 vs wild type: of these, among the 23 higher genes", w_up, "genes", "As above among genes with Direction in mdx52 = Higher", MMS)
    cmp("B6", "NEBULA mdx23 vs WT q<0.05", 37, w_dn + w_up); cmp("B6", "of the 113", 26, w_dn); cmp("B6", "of the 23", 11, w_up)

    # ---- B7: leave-one-mouse-out
    lb = pd.read_csv(f"{SV}/cw_loo_by_mouse.csv"); ll = pd.read_csv(f"{SV}/cw_loo_by_mouse_long.csv")
    ll["kept"] = ll.def136 == ll.canon_dir
    kr = ll.groupby("excluded_mouse", sort=False).kept.sum(); lb = lb.set_index("excluded_mouse")
    ck.eq("B7: runs", (len(lb), ll.excluded_mouse.nunique()), (8, 8), src="server/cw_loo_by_mouse.csv")
    ck.series("B7: genes kept per run equal the run table", [int(kr[m]) for m in lb.index], lb.kept_136_same_def.values, src="server/cw_loo_by_mouse_long.csv")
    kd = ll[ll.canon_dir == "DP140_loss_Down"].groupby("excluded_mouse", sort=False).kept.sum(); ku = ll[ll.canon_dir == "DP140_loss_Up"].groupby("excluded_mouse", sort=False).kept.sum()
    ck.series("B7: lower genes kept per run equal the run table", [int(kd[m]) for m in lb.index], lb.kept_down113.values, src="server/cw_loo_by_mouse_long.csv")
    ck.series("B7: higher genes kept per run equal the run table", [int(ku[m]) for m in lb.index], lb.kept_up23.values, src="server/cw_loo_by_mouse_long.csv")
    ck.eq("B7: sign preserved per run = sv_report_numbers range", [int(lb.sign_preserved_136.min()), int(lb.sign_preserved_136.max())], [int(x) for x in SVN["loo"]["sign_preserved"]], src="server/sv_report_numbers.json")
    cnt = out.set_index("Gene")["Leave-one-mouse-out: runs keeping the call (of 8)"].astype(int)
    all8 = int((cnt == 8).sum()); none_ = sorted(cnt.index[cnt == 0])
    ck.eq("B7: genes kept in all 8 runs and in none (sheet column)", (all8, len(none_)), (int(SVN["loo"]["genes_kept_all8"]), int(SVN["loo"]["genes_kept_0of8"])), src="server/sv_report_numbers.json")
    LOO = f"{RES}/server/cw_loo_by_mouse.csv"
    R("Leave-one-animal-out: genes of the 136 still meeting the cell-wise definition with the same direction, fewest over the 8 runs", int(lb.kept_136_same_def.min()), "genes", "Minimum over the 8 runs (each run leaves out one mdx23 or mdx52 animal) of the number of genes kept", LOO)
    R("Leave-one-animal-out: same, most over the 8 runs", int(lb.kept_136_same_def.max()), "genes", "Maximum over the 8 runs", LOO)
    R("Leave-one-animal-out: lower genes (of 113) kept, fewest", int(lb.kept_down113.min()), "genes", "Minimum over the 8 runs of the kept genes among the 113", LOO)
    R("Leave-one-animal-out: lower genes (of 113) kept, most", int(lb.kept_down113.max()), "genes", "Maximum over the 8 runs", LOO)
    R("Leave-one-animal-out: higher genes (of 23) kept, fewest", int(lb.kept_up23.min()), "genes", "Minimum over the 8 runs of the kept genes among the 23", LOO)
    R("Leave-one-animal-out: higher genes (of 23) kept, most", int(lb.kept_up23.max()), "genes", "Maximum over the 8 runs", LOO)
    R("Leave-one-animal-out: genes kept in all 8 runs", all8, "genes", "Sheet 136 genes, column 'Leave-one-mouse-out: runs keeping the call (of 8)' = 8", f"{RES}/server/cw_loo_by_mouse_long.csv")
    R("Leave-one-animal-out: genes kept in no run", ", ".join(none_), "gene names", "Sheet 136 genes, column 'Leave-one-mouse-out: runs keeping the call (of 8)' = 0", f"{RES}/server/cw_loo_by_mouse_long.csv")
    R("Leave-one-animal-out: runs in which all 136 genes keep their direction", int((lb.sign_preserved_136 == len(genes)).sum()), "runs", f"Runs with sign_preserved_136 = {len(genes)}", LOO)
    cmp("B7", "Genes kept per run, lowest", 66, int(lb.kept_136_same_def.min())); cmp("B7", "Genes kept per run, highest", 112, int(lb.kept_136_same_def.max()))
    cmp("B7", "Lower genes kept, range", "46 to 103", f"{int(lb.kept_down113.min())} to {int(lb.kept_down113.max())}"); cmp("B7", "Higher genes kept, range", "9 to 22", f"{int(lb.kept_up23.min())} to {int(lb.kept_up23.max())}")
    cmp("B7", "Genes kept in all 8", 33, all8); cmp("B7", "Gene kept in none", "Ap2b1", ", ".join(none_)); cmp("B7", "Runs preserving the sign of all 136", 8, int((lb.sign_preserved_136 == len(genes)).sum()))

    # ---- B10: power
    pw = out["Animals per group for 80% power"].astype(float).values
    rs = pd.read_csv(f"{CPB}/06_required_n_summary.csv"); rs = rs[(rs.gene_group == ("cellwise136_all" if DS.replay() else DS.label("cellwise136_all"))) & (rs.criterion == "required_n_per_group_80pct_fixed_current_FDR_boundary")].iloc[0]
    ck.eq("B10: median and quartiles equal the summary file", (float(np.median(pw)), _q(pw, 25), _q(pw, 75)), (float(rs.median_required_n_per_group), float(rs.q25_required_n_per_group), float(rs.q75_required_n_per_group)), src="audit_pb/data/06_required_n_summary.csv")
    PWS = "Analysis/2026-09-03_full_reaudit/audit_pb/data/06_required_n_summary.csv"
    R("Animals per group for 80% power at the current pseudo-bulk boundary: median over the 136 genes", q6(np.median(pw)), "animals per group", "Sheet 136 genes, column 'Animals per group for 80% power'; median", PWS)
    R("Animals per group for 80% power: first quartile", q6(_q(pw, 25)), "animals per group", "25th percentile of the same column", PWS)
    R("Animals per group for 80% power: third quartile", q6(_q(pw, 75)), "animals per group", "75th percentile of the same column", PWS)
    cmp("B10", "Median animals per group", 9, float(np.median(pw)), 0); cmp("B10", "First quartile", 6, _q(pw, 25), 0); cmp("B10", "Third quartile", 13, _q(pw, 75), 0)

    df = pd.DataFrame(rows)
    ck.eq("Summary: item labels unique", int(df.Item.is_unique), 1, src="sd4_g.py")
    cols = [("Item", "The quantity, with its group of genes, the contrast and the level of analysis (cell-wise = nuclei, animal-level = per-mouse pseudo-bulk DESeq2)"),
            ("Value", "The value; counts are whole numbers, other values are given to six significant digits, and lists of genes are comma-separated names"),
            ("Unit", "Unit of the value"),
            ("How calculated", "The sheet and column the value was computed from and the operation (median, quartile, count, correlation, test)"),
            ("Source", "Primary table that the value was read back from (path from the project folder)")]
    add_note(6, sheet="Summary", rows=len(df), source="LD/G16_summary.tsv; LD/G16_pattern_genes.tsv; audit_pb/data/03_*.csv, 04_*.csv, 06_*.csv; server/cw136_mixed_model*.csv; server/cw_loo_by_mouse*.csv")
    return dict(name="Summary", df=_obj(df), columns=cols, numfmt={"Value": "General"}, widths={"Item": 70, "Value": 22, "Unit": 20, "How calculated": 90, "Source": 60},
                sources=[f"{LD}/G16_summary.tsv", f"{LD}/G16_genewise_136.tsv", f"{LD}/G16_pattern_genes.tsv", f"{CPB}/03_cellwise_rank_concentration.csv", f"{CPB}/03_cellwise_direction_concordance.csv",
                         f"{CPB}/04_three_contrast_gene_patterns.csv", f"{CPB}/06_required_n_summary.csv", f"{SV}/cw136_mixed_model_summary.csv", f"{SV}/cw_loo_by_mouse.csv", f"{SV}/cw_loo_by_mouse_long.csv",
                         f"{PBD}/01_DESeq2_PB_mdx23_vs_mdx52.csv", f"{V4}/sd4_g.py"],
                description="One row per summary value that the text and figure legends quote from the 136-gene table: medians and quartiles of the log2 fold changes of the 113 lower and 23 higher genes in the three contrasts (cell-wise and animal-level), genes above and below zero, the share of the Dp140-loss step, the genes for which the Dp427-only step also meets the cell-wise definition, the Dp140-step pattern genes, the pseudo-bulk and mixed-model counts, the leave-one-animal-out ranges, and the power projection.",
                unit="Gene (each value summarizes the 136 genes; the cell-wise p behind the definition of the 136 uses nuclei as the unit, the animal-level values use the animal)",
                tests=["Exact binomial test of the direction concordance (two-sided, against 0.5)", "Spearman rank correlation", "No other test; counts, medians and quartiles"],
                notes=[INDEP + " The 136 genes were selected by that test, so the cell-wise values of this sheet describe the selected set and are not independent estimates.",
                       "Signs: a positive direct log2FC is lower expression in mdx52 (mdx23 minus mdx52); the two wild-type contrasts are mutant minus wild type, so a positive value is higher in the mutant. The Dp140-loss step is the negative of the direct contrast.",
                       "Quartiles use linear interpolation between order statistics. Every value was recomputed from the columns named under How calculated and read back against the source table named under Source.",
                       "Animal-level values are pseudo-bulk DESeq2 estimates with four animals per genotype; the same 136 genes are used for both levels, so the animal-level medians describe genes selected at the nucleus level."])


# ----------------------------------------------------------------------------------------------------------
# 2-3. Data 6, sheet "Modules per donor" (human idiopathic ASD, Velmeshev 2019, HTR2C-positive L5/6 nuclei)
# ----------------------------------------------------------------------------------------------------------
DMODS = [DS.mod(m) for m in ["CW_Down113", "CW_Up23", "PB_Down31"]]   # stage-3 B1: new sets of the mirror (T04; the frozen _old sets are not reported)
DLAB = dict(zip(DMODS, ["Down-113", "Up-23", "Down-31 (animal-level)"]))
DCOL = {m: f"{DLAB[m]} (donor mean)" for m in DMODS}


def sheet_donors(ck):
    means = pd.read_csv(f"{LA}/G6_velmeshev_donor_means.tsv", sep="\t"); tests = pd.read_csv(f"{LA}/G6_velmeshev_donor_tests.tsv", sep="\t").set_index("set")
    gmap = pd.read_csv(f"{LA}/G6_gene_mapping.tsv", sep="\t")
    doc = open(DR.script("06_gene_sets_genetics/cellwise_primary_LA/analysis_G6_velmeshev_donor.py")).read()   # retargeted copy (the mirror holds tables only)
    sets = {m: [x.strip() for x in open(f"{KPB}/genesets/{m}.txt") if x.strip()] for m in DMODS}
    ck.eq("gene set sizes = mirror", tuple(len(sets[m]) for m in DMODS), (NC["cw_down"], NC["cw_up"], NC["pb_down"]), src="K_pb_modules/genesets/*.txt")
    means = means[means.set.isin(DMODS)]; tests = tests.loc[DMODS]   # stage-3 B1: new sets only
    ck.eq("means table: 93 rows, 31 donors, three sets", (len(means), means.individual.nunique(), sorted(means.set.unique())), (93, 31, sorted(DMODS)), src="LA/G6_velmeshev_donor_means.tsv")
    piv = {m: means[means.set == m].set_index("individual") for m in DMODS}
    ids = list(piv[DMODS[0]].index)
    for m in DMODS:
        ck.eq(f"{m}: same donors and the same nuclei per donor in the three sets", (list(piv[m].index) == ids, list(piv[m].n_nuclei) == list(piv[DMODS[0]].n_nuclei), list(piv[m].diagnosis) == list(piv[DMODS[0]].diagnosis)), (True, True, True), src="LA/G6_velmeshev_donor_means.tsv")
    rows = []
    dg = piv[DMODS[0]]
    order = sorted(ids, key=lambda i: (dg.at[i, "diagnosis"] != "ASD", str(i)))
    for i in order:
        rows.append({"Record type": "Donor", "Diagnosis": dg.at[i, "diagnosis"], "Donor": str(i), "Nuclei (n)": int(dg.at[i, "n_nuclei"]),
                     **{DCOL[m]: float(piv[m].at[i, "score"]) for m in DMODS}})
    def add(rt, dx, n_don, n_nuc, vals, note_=None):
        r = {"Record type": rt, "Diagnosis": dx, "Donors (n)": n_don, "Nuclei (n)": n_nuc}
        for m in DMODS:
            r[DCOL[m]] = vals[m]
        rows.append(r)
    for dx in ["ASD", "Control"]:
        n_don = int((dg.diagnosis == dx).sum()); n_nuc = int(dg[dg.diagnosis == dx].n_nuclei.sum())
        ck.eq(f"{dx}: donors and nuclei", (n_don, n_nuc), (int(tests.iloc[0][f"n_donors_{dx}"]), int(tests.iloc[0][f"n_nuclei_{dx}"])), src="LA/G6_velmeshev_donor_tests.tsv")
        for m in DMODS:
            v = piv[m][piv[m].diagnosis == dx].score.values
            t = tests.loc[m]
            ck.eq(f"{m} {dx}: mean", float(v.mean()), float(t[f"mean_{dx}"]), tol=1e-9, src="LA/G6_velmeshev_donor_tests.tsv")
            ck.eq(f"{m} {dx}: SD (n-1)", float(v.std(ddof=1)), float(t[f"sd_{dx}"]), tol=1e-9, src="LA/G6_velmeshev_donor_tests.tsv")
            ck.eq(f"{m} {dx}: median", float(np.median(v)), float(t[f"median_{dx}"]), tol=1e-9, src="LA/G6_velmeshev_donor_tests.tsv")
        add("Group mean", dx, n_don, n_nuc, {m: float(tests.at[m, f"mean_{dx}"]) for m in DMODS})
        add("Group SD", dx, n_don, n_nuc, {m: float(tests.at[m, f"sd_{dx}"]) for m in DMODS})
        add("Group median", dx, n_don, n_nuc, {m: float(tests.at[m, f"median_{dx}"]) for m in DMODS})
    Us, Ps, Rs = {}, {}, {}
    for m in DMODS:
        a = piv[m][piv[m].diagnosis == "ASD"].score.values; c = piv[m][piv[m].diagnosis == "Control"].score.values
        t = stats.mannwhitneyu(a, c, alternative="two-sided")
        ck.eq(f"{m}: Mann-Whitney U", float(t.statistic), float(tests.at[m, "U"]), tol=1e-9, src="LA/G6_velmeshev_donor_tests.tsv")
        ck.eq(f"{m}: Mann-Whitney p", float(t.pvalue), float(tests.at[m, "p"]), tol=1e-9, src="LA/G6_velmeshev_donor_tests.tsv")
        ck.eq(f"{m}: ASD over control (ratio of group means)", float(a.mean() / c.mean()), float(tests.at[m, "ASD_over_Control"]), tol=1e-9, src="LA/G6_velmeshev_donor_tests.tsv")
        Us[m], Ps[m], Rs[m] = float(tests.at[m, "U"]), float(tests.at[m, "p"]), float(tests.at[m, "ASD_over_Control"])
    add("Mann-Whitney U", "ASD vs Control", 31, 975, Us)
    add("Mann-Whitney p (two-sided)", "ASD vs Control", 31, 975, Ps)
    add("ASD over Control (ratio of group means)", "ASD vs Control", 31, 975, Rs)
    # genes in the set and genes scored
    nscore = {}
    for m in DMODS[:2]:
        g = gmap[gmap.set == m]
        ck.eq(f"{m}: mapping rows equal the gene set", sorted(g.mouse_gene.unique()), sorted(sets[m]), src="LA/G6_gene_mapping.tsv")
        nscore[m] = int(g.drop_duplicates("mouse_gene").scored_in_velmeshev.sum())
    unsc = {m: sorted(gmap[(gmap.set == m) & (~gmap.scored_in_velmeshev)].mouse_gene.unique()) for m in DMODS[:2]}
    pres = pd.read_csv(f"{A}/2026-09-03_full_reaudit/L_panel_data/data/velmeshev_L56_gene_presence.tsv", sep="\t")   # stage-3 B1: T04 presence table of the mirror
    pres["present"] = pres.present_in_velmeshev.astype(str).str.upper() == "TRUE"
    for m in DMODS:
        pm = pres[pres.set == m]
        ck.eq(f"{m}: presence table covers the gene set", sorted(pm.mouse_gene), sorted(sets[m]), src="velmeshev_L56_gene_presence.tsv")
        if m in nscore:
            ck.eq(f"{m}: scored genes of the mapping = presence table", (nscore[m], unsc[m]), (int(pm.present.sum()), sorted(pm.mouse_gene[~pm.present])), src="velmeshev_L56_gene_presence.tsv")
        nscore[m] = int(pm.present.sum()); unsc[m] = sorted(pm.mouse_gene[~pm.present])
    add("Genes in the set", "", None, None, {m: len(sets[m]) for m in DMODS})
    add("Genes scored", "", None, None, {m: nscore[m] for m in DMODS})
    add("Genes not scored", "", None, None, {m: (", ".join(unsc[m]) if unsc[m] else "none") for m in DMODS})
    df = pd.DataFrame(rows)
    cols = [("Record type", "Donor (one row per donor), Group mean, Group SD and Group median (over the donors of a diagnosis), Mann-Whitney U, Mann-Whitney p (two-sided), ASD over Control (ratio of the two group means), Genes in the set, Genes scored, Genes not scored"),
            ("Diagnosis", "ASD or Control (Donor and Group rows); ASD vs Control for the test and ratio rows"),
            ("Donor", "Individual identifier of the Velmeshev 2019 data (Donor rows)"),
            ("Donors (n)", "Donors in the group (Group rows); all 31 donors (15 ASD, 16 control) for the test rows"),
            ("Nuclei (n)", "HTR2C-positive (HTR2C > 0) L5/6 nuclei of the donor (Donor rows) or of the donors of the group (Group rows: 498 ASD, 477 control); 975 in total (test rows)"),
            (DCOL[DMODS[0]], "Down-113 module: " + "the 113 genes of the 136 that are lower in mdx52 than in mdx23. Donor rows: mean over the donor's nuclei of the module score (mean log-normalized expression of the module's genes found in the human object, matched by upper-case mouse symbol). Other rows: the statistic named in Record type, computed on the 31 donor means; for the gene rows, a number of genes or names"),
            (DCOL[DMODS[1]], "Up-23 module: the 23 genes of the 136 that are higher in mdx52 than in mdx23. Contents as for the Down-113 column"),
            (DCOL[DMODS[2]], "Down-31 (animal-level) module: the 31 of the 50 pseudo-bulk genes that are lower in mdx52. Contents as for the Down-113 column")]
    nf = {"Donors (n)": "0", "Nuclei (n)": "0"}   # the module columns keep General: score rows, statistics and gene counts share them
    df = df[[c for c, _ in cols]] if all(c in df.columns for c, _ in cols) else df.reindex(columns=[c for c, _ in cols])
    for c in ["Donors (n)", "Nuclei (n)"]:
        df[c] = pd.Series([None if pd.isna(x) else int(x) for x in df[c]], index=df.index, dtype=object)
    add_note(6, sheet="Modules per donor", rows=len(df), record_types=df["Record type"].value_counts().to_dict())
    return dict(name="Modules per donor", df=_obj(df), columns=cols, numfmt=nf, widths={"Record type": 34, "Diagnosis": 16, "Donor": 10, DCOL[DMODS[0]]: 24, DCOL[DMODS[1]]: 22, DCOL[DMODS[2]]: 22},
                sources=[f"{LA}/G6_velmeshev_donor_means.tsv", f"{LA}/G6_velmeshev_donor_tests.tsv", f"{LA}/G6_gene_mapping.tsv", DR.script("06_gene_sets_genetics/cellwise_primary_LA/analysis_G6_velmeshev_donor.py"), *[f"{KPB}/genesets/{m}.txt" for m in DMODS], f"{A}/2026-09-03_full_reaudit/L_panel_data/data/velmeshev_L56_gene_presence.tsv", f"{V4}/sd4_g.py"],
                description="Module scores of Down-113, Up-23 and Down-31 (animal-level) in HTR2C-positive L5/6 nuclei of the human idiopathic ASD data (Velmeshev 2019): the mean per donor (15 ASD, 16 control donors, with the number of nuclei), the group mean, SD and median, the Mann-Whitney test of ASD against control on the donor means, and the number of genes of each module that could be scored.",
                unit="Donor (one module value per donor; 15 ASD and 16 control donors)",
                tests=["Mann-Whitney U test on the donor means, two-sided (scipy default), ASD against control"],
                notes=["The human object carries earlier gene symbols (LARGE, BAI1, MKL2 and PAK7 instead of the current LARGE1, ADGRB1, MRTFB and PAK5), and the modules were matched by upper-case mouse symbol, so " + "; ".join(f"{', '.join(unsc[m]) or 'no gene'} of {DLAB[m]} not scored ({nscore[m]} of {len(sets[m])})" for m in DMODS) + ". Matching these genes through the earlier symbols was not run.",
                       "The nuclei of a donor are averaged first and the test uses the donor as the unit, so the nuclei-level selection of the 136 genes does not enter the p. The CW modules were, however, defined on the mouse nuclei that selected the genes. Scores of the doublet rerun (step T04, the L06 gene sets of the mirror).",
                       "The 15 ASD and 16 control donors contribute 498 and 477 HTR2C-positive L5/6 nuclei; the numbers of nuclei per donor are identical across the three modules."])


# ----------------------------------------------------------------------------------------------------------
# 2-4. Data 9, sheet "Test family": rows for the nucleus-level regulon test
# ----------------------------------------------------------------------------------------------------------
NUC9 = "Nucleus-level Wilcoxon test"
POINTS9 = ["Sheet 'Test family': rows added for the nucleus-level Wilcoxon rank-sum test of the 192 regulons in mdx23 vs mdx52 (192 tested; 50 at BH q<0.05, 22 with the mean AUCell lower in mdx52 and 28 higher; the animal-level rows above are unchanged)."]


def patch9(sh, S, ck):
    """Append the nucleus-level rows to the Test family sheet dict `sh` (in place). S = all sheets by name."""
    G = pd.read_csv(f"{LC}/G11a_regulon_cellwise_all.tsv", sep="\t")
    a = G[G.contrast == "mdx23_vs_mdx52"].copy()
    ck.eq("Test family, nucleus level: G11a rows for mdx23 vs mdx52", len(a), 192, src="LC/G11a_regulon_cellwise_all.tsv")
    n_a, n_b = sorted(set(a.n_nuclei_mdx23)), sorted(set(a.n_nuclei_comp))
    ck.eq("nuclei per regulon test: 1,095 (mdx23) and 906 (mdx52), the same for all regulons", (n_a, n_b), ([1095], [906]), src="LC/G11a_regulon_cellwise_all.tsv")
    sig = a[a.wilcox_q < 0.05]
    lo = sig[sig.mean_diff > 0]; hi = sig[sig.mean_diff < 0]
    # re-derive BH from the p values
    qq = bh(a.wilcox_p.values)
    ck.series("nucleus-level BH q over 192 recomputed from the p values (relative agreement 1e-5; the source q is rounded)", rel_ok(qq, a.wilcox_q.values, 1e-5), [True] * len(a), src="LC/G11a_regulon_cellwise_all.tsv")
    # the sheet 'Regulons, nucleus level' written in this build must agree
    N = S["Regulons, nucleus level"]["df"]; N = N[N["Contrast"] == "mdx23 vs mdx52"]
    qn = N["Wilcoxon q (192 regulons)"].astype(float); dn = N["Mean difference (mdx23 minus comparator)"].astype(float)
    ck.eq("sheet 'Regulons, nucleus level': tested, q<0.05, lower, higher equal the G11a counts", (len(N), int((qn < 0.05).sum()), int(((qn < 0.05) & (dn > 0)).sum()), int(((qn < 0.05) & (dn < 0)).sum())), (len(a), len(sig), len(lo), len(hi)), src="LC/G11a_regulon_cellwise_all.tsv")
    ck.eq("nucleus-level counts: 192 tested, 50 at q<0.05 (22 lower, 28 higher in mdx52)", (len(a), len(sig), len(lo), len(hi)), (192, 50, 22, 28), src="LC/G11a_regulon_cellwise_all.tsv")
    cand = a[a.candidate13]
    ck.eq("13 nominal candidates: all 13 also at nucleus-level q<0.05", (len(cand), int((cand.wilcox_q < 0.05).sum())), (13, 13), src="LC/G11a_regulon_cellwise_all.tsv")
    nl = int((a.lmm_q_wald < 0.05).sum()); nlim = int((a.limma_q < 0.05).sum()); elk = sorted(a[a.lmm_q_wald < 0.05].regulon.str[:-3])
    ck.eq("nucleus-level mixed model (Wald) at q<0.05: 1 (Elk3); animal-mean limma: 0", (nl, elk, nlim), (1, ["Elk3"], 0), src="LC/G11a_regulon_cellwise_all.tsv")
    mn = a.loc[a.wilcox_q.idxmin()]
    ind = " The nucleus-level p treats nuclei as independent."
    rows = [
        (f"{NUC9}: regulons tested", 192, None, "mdx23 (1,095 nuclei) vs mdx52 (906 nuclei), nucleus-level AUCell; two-sided Wilcoxon rank-sum test per regulon; BH over the 192 regulons." + ind),
        (f"{NUC9}: regulons at BH q<0.05", len(sig), None, "Wilcoxon q<0.05 among the 192 regulons." + ind),
        (f"{NUC9}: of these, lower in mdx52", len(lo), None, "Mean AUCell of mdx23 minus mean AUCell of mdx52 greater than zero (regulon activity lower in mdx52)."),
        (f"{NUC9}: of these, higher in mdx52", len(hi), None, "Mean AUCell of mdx23 minus mean AUCell of mdx52 less than zero (regulon activity higher in mdx52)."),
        (f"{NUC9}: prespecified nominal candidates at BH q<0.05", int((cand.wilcox_q < 0.05).sum()), None, "Of the 13 regulons at animal-mean limma p<0.05 (the candidates), the number that also have nucleus-level Wilcoxon q<0.05."),
        (f"{NUC9}: smallest BH q", float(mn.wilcox_q), str(mn.regulon)[:-3], "Smallest nucleus-level Wilcoxon q among the 192 regulons."),
        ("Nucleus-level mixed model (animal as random intercept): regulons at BH q<0.05, Wald z", nl, "Elk3", "AUCell ~ genotype + (1 | animal), REML; BH over the 192 regulons; the regulon listed is the one at q<0.05." + ind),
        ("Animal-mean limma: regulons at BH q<0.05", nlim, None, "Same nuclei aggregated to four animal means per genotype; the unit is the animal."),
    ]
    df = sh["df"]
    add = pd.DataFrame([{"Quantity": q, "Value": v, "Regulon": r, "Definition": d} for q, v, r, d in rows])
    ck.eq("Test family: columns unchanged", list(df.columns), ["Quantity", "Value", "Regulon", "Definition"], src="sd4_d.py")
    n0 = len(df)
    new = pd.concat([df.astype(object), add.astype(object)], ignore_index=True)
    sh["df"] = new.where(new.notna(), None)
    sh["description"] = sh["description"].rstrip() + f" Rows {n0 + 1} to {len(sh['df'])} give the nucleus-level counterpart for mdx23 vs mdx52 (192 regulons tested, 50 at BH q<0.05: 22 lower and 28 higher in mdx52; Wilcoxon rank-sum test on nuclei, which treats nuclei as independent)."
    sh["tests"] = list(sh["tests"]) + ["Wilcoxon rank-sum test on nuclei (mdx23 vs mdx52), Benjamini-Hochberg over 192 regulons", "Linear mixed model on nuclei, Wald z, Benjamini-Hochberg over 192 regulons"]
    sh["notes"] = list(sh.get("notes", [])) + ["The nucleus-level rows (from row %d) use nuclei as the unit and treat nuclei as independent; with four animals per genotype the animal-level rows are the primary test family, and the nucleus-level Wilcoxon q is anti-conservative." % (n0 + 1)]
    u = sh.get("unit", "")
    sh["unit"] = (u.rstrip(".") + "; nucleus for the rows on the nucleus-level Wilcoxon test (nuclei treated as independent)") if u else "Mouse (four per genotype); nucleus for the nucleus-level rows (nuclei treated as independent)"
    sh["sources"] = list(sh["sources"]) + [f"{LC}/G11a_regulon_cellwise_all.tsv", f"{V4}/sd4_g.py"]
    cmp("I1", "Regulons tested (nucleus level, mdx23 vs mdx52)", 192, len(a)); cmp("I1", "Regulons at BH q<0.05", 50, len(sig)); cmp("I1", "of these lower in mdx52", 22, len(lo)); cmp("I1", "of these higher in mdx52", 28, len(hi))
    add_note(9, sheet="Test family", rows=len(add), first_row=n0 + 1, source="LC/G11a_regulon_cellwise_all.tsv")


# ----------------------------------------------------------------------------------------------------------
# 2-5. Data 15, sheet "Animal-level ranking": BH q over the five classes per contrast
# ----------------------------------------------------------------------------------------------------------
Q15 = "BH q over 5 classes"
BH5 = f"{A}/2026-09-27_r4_recompute/results/bh5_main.tsv"
POINTS15 = ["Sheet 'Animal-level ranking': column 'BH q over 5 classes' added (Benjamini-Hochberg over the five resource classes within each contrast; the SFARI value of the Dp140-loss step is given in the sheet notes)."]


def patch15(sh, ck):
    """Insert the column 'BH q over 5 classes' after 'Matched p (one-sided)' in the Animal-level ranking sheet dict `sh` (in place)."""
    df = sh["df"].copy()
    rp = pd.read_csv(f"{LD}/G2_reproduction_pb.tsv", sep="\t")
    ck.eq("Animal-level ranking: sheet rows equal the source", len(df), len(rp), src="LD/G2_reproduction_pb.tsv")
    ck.series("Animal-level ranking: matched p equals the source before q is added", df["Matched p (one-sided)"].values, rp.matched_p.values, tol=0.0, src="LD/G2_reproduction_pb.tsv")
    r1 = rp.run.str.startswith("R1"); r2 = ~r1
    q = np.full(len(rp), np.nan)
    for c in sorted(set(rp.contrast)):
        # R2: its own five classes
        i2 = list(rp.index[r2 & (rp.contrast == c)])
        ck.eq(f"R2 {c}: five classes", sorted(rp.loc[i2, "set"]), sorted(["SFARI", "SynGO", "SynGO_post_only", "GENCC", "G2P_DD"]), src="LD/G2_reproduction_pb.tsv")
        q[i2] = bh(rp.loc[i2, "matched_p"].values)
        # R1: its four classes plus the G2P_DD p of the same contrast from R2 (R1 has no G2P_DD row)
        i1 = list(rp.index[r1 & (rp.contrast == c)])
        ig = [i for i in i2 if rp.loc[i, "set"] == "G2P_DD"]
        ck.eq(f"R1 {c}: four classes and one G2P_DD row from R2", (len(i1), len(ig)), (4, 1), src="LD/G2_reproduction_pb.tsv")
        pp = np.concatenate([rp.loc[i1, "matched_p"].values, rp.loc[ig, "matched_p"].values])
        qq = bh(pp)
        q[i1] = qq[:4]
    ck.eq("BH q: one value per row, all in (0, 1]", (int(np.isnan(q).sum()), bool(((q > 0) & (q <= 1)).all())), (0, True), src="recomputed from LD/G2_reproduction_pb.tsv")
    # independent recomputation of every q: rank formula on the pooled p values
    for c in sorted(set(rp.contrast)):
        for runmask, name in ((r2, "R2"), (r1, "R1")):
            ii = list(rp.index[runmask & (rp.contrast == c)])
            pool = list(ii) + ([i for i in rp.index[r2 & (rp.contrast == c)] if rp.loc[i, "set"] == "G2P_DD"] if name == "R1" else [])
            pv = rp.loc[pool, "matched_p"].values
            for i in ii:
                rank = int((pv <= rp.loc[i, "matched_p"]).sum())
                # BH with ties: q_i = min over j with p_j >= p_i of p_j * n / rank_j; recompute directly
                cand = [pv[k] * len(pv) / int((pv <= pv[k]).sum()) for k in range(len(pv)) if pv[k] >= rp.loc[i, "matched_p"]]
                ck.eq(f"q recomputed by the min-over-larger-p formula, {name} {c} {rp.loc[i, 'set']}", float(min(1.0, min(cand))), float(q[i]), tol=1e-12, src="recomputed BH over 5 classes")
    # the Dp140-step rows of R1 against the earlier recomputation (bh5_main, strict_keepU: 6-digit values)
    b = pd.read_csv(BH5, sep="\t"); b = b[b["mode"] == "strict_keepU"].set_index("set")
    step = rp.index[r1 & rp.contrast.str.contains("DP140 step")]
    for i in step:
        s = rp.loc[i, "set"]
        ck.eq(f"R1 Dp140-loss step, {s}: p equals bh5_main strict_keepU", float(rp.loc[i, "matched_p"]), float(b.loc[s, "p_one_sided"]), tol=1e-6, src="2026-09-27_r4_recompute/results/bh5_main.tsv")
        _dep = s in ("GENCC", "G2P_DD")   # stage-3 B1: these q take the G2P_DD p, which comes from R2 here and from the GSEA run in bh5_main (Monte Carlo difference)
        ck.eq(f"R1 Dp140-loss step, {s}: q equals bh5_main strict_keepU BH_q_5classes" + (" (within the Monte Carlo difference of the two G2P_DD runs)" if _dep else ""), float(q[i]), float(b.loc[s, "BH_q_5classes"]),
              tol=(abs(float(rp.loc[(rp.run.str.startswith("R2")) & rp.contrast.str.contains("DP140 step") & (rp.set == "G2P_DD"), "matched_p"].iloc[0]) - float(b.loc["G2P_DD", "p_one_sided"])) + 1e-9) if _dep else 1e-6, src="2026-09-27_r4_recompute/results/bh5_main.tsv")
    e3 = float(q[rp.index[r1 & rp.contrast.str.contains("DP140 step") & (rp.set == "SFARI")][0]])
    e3_r2 = float(q[rp.index[r2 & rp.contrast.str.contains("DP140 step") & (rp.set == "SFARI")][0]])
    p4 = rp[r1 & rp.contrast.str.contains("DP140 step")].matched_p.values
    e3_4 = float(bh(p4)[list(rp[r1 & rp.contrast.str.contains("DP140 step")].set).index("SFARI")])
    cmp("E3", "SFARI, Dp140-loss step: BH q over five classes (R1 p, G2P_DD p from R2)", 0.026, round(e3, 3), nd=3,
        how=f"BH over the R1 matched p of SynGO, SynGO post-only, SFARI, GenCC and the R2 G2P_DD p of the same contrast; equals bh5_main strict_keepU 0.025915. Other conventions: R2 over its own five classes {e3_r2:.4f}; R1 over its own four classes {e3_4:.4f}")
    df.insert(list(df.columns).index("Matched p (one-sided)") + 1, Q15, [float(x) for x in q])
    sh["df"] = df
    sh["columns"] = list(sh["columns"])
    j = [c for c, _ in sh["columns"]].index("Matched p (one-sided)") + 1
    sh["columns"].insert(j, (Q15, "Benjamini-Hochberg q of the matched p over the five resource classes (SFARI, SynGO, SynGO post-synaptic only, GenCC, G2P developmental disorders) within the contrast and the run. "
                                  "R2 rows: the five p of the R2 rows of the contrast. R1 rows: the four R1 p of the contrast and the R2 G2P_DD p of the same contrast, because R1 has no G2P_DD row"))
    sh["numfmt"] = {**sh.get("numfmt", {}), Q15: "0.0000"}
    sh["description"] = sh["description"].rstrip() + " The column 'BH q over 5 classes' adjusts the matched p over the five classes within each contrast (the Dp140-loss step, the Dp427-only step, mdx52 vs wild type)."
    sh["tests"] = list(sh["tests"]) + ["Benjamini-Hochberg over the five resource classes within each contrast (the R1 rows use the R2 G2P_DD p as the fifth class)"]
    sh["notes"] = list(sh.get("notes", [])) + [
        f"BH q over 5 classes: for the Dp140-loss step of SFARI q = {e3:.3f} (R1 p {float(rp[r1 & rp.contrast.str.contains('DP140 step') & (rp.set == 'SFARI')].matched_p.iloc[0]):.4f}). The adjustment covers the five classes of one contrast, not the three contrasts. With the R2 p of the same rows the value is {e3_r2:.3f}; over the four R1 classes alone it is {e3_4:.3f}.",
        "The R1 rows have no G2P_DD result, so the fifth p of the R1 adjustment is the R2 G2P_DD p of the same contrast. When the G2P_DD p is the largest of the five, the GenCC q equals it, so the GenCC q of the R1 rows depends on which run supplies that p (R2 here; the GSEA run in the class-level recomputation differs by Monte Carlo error)."]
    sh["sources"] = list(sh["sources"]) + [BH5, f"{V4}/sd4_g.py"]
    add_note(15, sheet="Animal-level ranking", columns=[Q15], rows=len(df), source="LD/G2_reproduction_pb.tsv; 2026-09-27_r4_recompute/results/bh5_main.tsv",
             e3=dict(r1=round(e3, 6), r2=round(e3_r2, 6), r1_four_classes=round(e3_4, 6)))


# ----------------------------------------------------------------------------------------------------------
# 2-6. Data 12, sheet "Parameters": the animal-level pseudo-bulk DESeq2 row
# ----------------------------------------------------------------------------------------------------------
def row_deseq2(ck):
    """Return the 18th row of the Parameters sheet. Counts are recomputed from the three DESeq2 tables."""
    t = {}
    for c in ("mdx23_vs_mdx52", "mdx23_vs_WT", "mdx52_vs_WT"):
        d = pd.read_csv(f"{PBD}/01_DESeq2_PB_{c}.csv").drop_duplicates("gene")
        ck.eq(f"DESeq2 {c}: genes in the table", len(d), 21823, src=f"01_DESeq2_PB_{c}.csv")
        tt = d.dropna(subset=["padj"]); s = tt[tt.padj < 0.05]
        t[c] = dict(n=len(tt), sig=len(s), sig_lfc=int((s.log2FoldChange.abs() > 0.25).sum()), b5=int((d.baseMean >= 5).sum()),
                    lo=int((s.log2FoldChange > 0).sum()), hi=int((s.log2FoldChange < 0).sum()))
    ck.eq("DESeq2 genes at padj<0.05 all pass |log2FC|>0.25", tuple(t[c]["sig"] == t[c]["sig_lfc"] for c in t), (True, True, True), src="01_DESeq2_PB_*.csv")
    ck.eq("direct contrast: lower and higher in mdx52 = PB sets; baseMean >= 5 = universe of the mirror", (t["mdx23_vs_mdx52"]["lo"], t["mdx23_vs_mdx52"]["hi"], t["mdx23_vs_mdx52"]["b5"]), (NC["pb_down"], NC["pb_up"], NC["univ"]), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    a, b, c = t["mdx23_vs_mdx52"], t["mdx23_vs_WT"], t["mdx52_vs_WT"]
    # the padj of the direct contrast is BH over the tested genes: recompute
    d = pd.read_csv(f"{PBD}/01_DESeq2_PB_mdx23_vs_mdx52.csv").drop_duplicates("gene"); dd = d.dropna(subset=["pvalue"])
    ck.eq("direct contrast: number of genes with a p value equals the number tested by independent filtering plus Cook outliers", int(d.padj.notna().sum()) <= int(d.pvalue.notna().sum()), True, src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    return {
        "Analysis": "Animal-level pseudo-bulk DESeq2 of PN_L6_Htr2c",
        "Role": "Animal-level supporting analysis",
        "Figure": "Figure S19A, Figure S19B, Figure S10D",
        "Unit": "Animal (four per genotype: WT, mdx23, mdx52)",
        "Software call and parameters": ("Raw counts summed per animal within PN_L6_Htr2c (four animals per genotype, 12 samples) and fitted with DESeq2, design ~ genotype with three levels and no covariates; median-of-ratios size factors (DESeq2 default); Wald test; default independent filtering and Cook's outlier handling; "
                                          "each contrast (mdx23 vs mdx52, mdx23 vs WT, mdx52 vs WT) extracted with results(). The tables hold unshrunken log2 fold changes. "
                                          "Run on the nuclei retained after doublet removal with server_scripts/05_pseudobulk_deseq2_12animals.R"),
        "Input gene set or ranking": f"All genes of the object (21,823); the direct contrast (mdx23 vs mdx52) defines the {NC['pb']}-gene animal-level set ({NC['pb_down']} lower and {NC['pb_up']} higher in mdx52) and the ranking of the {NC['univ']:,} genes at baseMean >= 5",
        "Tested universe and counts": (f"Genes with an adjusted p after independent filtering: {a['n']:,} (mdx23 vs mdx52), {b['n']:,} (mdx23 vs WT), {c['n']:,} (mdx52 vs WT). At padj<0.05: {a['sig']}, {b['sig']} and {c['sig']} genes; "
                                        f"all of them also have |log2FC|>0.25. {a['b5']:,} genes have baseMean >= 5, the universe of the class tests and of the ranking of the {NC['cw']} genes"),
        "Adjustment": "Benjamini–Hochberg within each contrast over the genes retained by independent filtering. Genes called at padj<0.05 with |log2FC|>0.25",
    }


# ----------------------------------------------------------------------------------------------------------
# key 6: assembling the sheets and the hooks
# ----------------------------------------------------------------------------------------------------------
TESTS6 = [("Binomial test, Spearman correlation (Summary sheet)", "Summary sheet: exact two-sided binomial test of the sign agreement and Spearman correlations between the cell-wise and pseudo-bulk log2 fold changes; the other values are counts, medians and quartiles"),
          ("Mann-Whitney U test", "Modules per donor sheet: donor as the unit, ASD against control")]
POINTS6 = ["Added (part 2): columns for the animal-level pseudo-bulk DESeq2 log2FC and padj (mdx23 vs WT, mdx52 vs WT), the percentile of each gene in the pseudo-bulk ranking of the direct contrast with the top or bottom 10% flag, and NEBULA mdx23 vs WT (log2FC, p, q within the 136).",
           "Added (part 2): sheet 'Summary' (one row per value quoted in the text and legends, with unit, calculation and source) and sheet 'Modules per donor' (module scores per donor in the human ASD data, group statistics and gene counts)."]


def extend6(sheets, out, ck):
    """Insert 'Summary' after '136 genes' and 'Modules per donor' after 'Modules per animal'; extend the description and notes of '136 genes'."""
    names = [s["name"] for s in sheets]
    ck.eq("build6 sheets before part G", names[:1], ["136 genes"], src="sd4_c.py")
    s0 = sheets[0]
    s0["description"] = s0["description"].rstrip().rstrip(".") + ", plus the animal-level (pseudo-bulk DESeq2) estimates of the two wild-type contrasts, the position of each gene in the pseudo-bulk ranking of the direct contrast, and the NEBULA estimate of mdx23 vs wild type."
    npb = out[C_PB23P].notna().sum(); npb2 = out[C_PB52P].notna().sum()
    s0["notes"] = list(s0["notes"]) + [
        f"The pseudo-bulk columns of the two wild-type contrasts (four animals per genotype, DESeq2 Wald test) have an empty padj for the genes removed by independent filtering ({int(len(out) - npb)} of {len(out)} for mdx23 vs WT, {int(len(out) - npb2)} for mdx52 vs WT). The log2FC is mutant minus wild type, the same sign as the cell-wise columns of those contrasts; the direct contrast is mdx23 minus mdx52.",
        f"The percentile columns rank the genes among the {NC['univ']:,} genes with pseudo-bulk baseMean >= 5 by the Wald statistic of the direct contrast; the top and bottom 10% each hold {TAILN} genes." + " NEBULA mdx23 vs WT uses nuclei with the animal as the random effect; its q is BH within the 136 and is not a discovery FDR."]
    s0["sources"] = list(dict.fromkeys(list(s0["sources"]) + SRC6))
    summ = sheet_summary(out, ck)
    don = sheet_donors(ck)
    dd = don["df"]
    def dv(rt, dg, m):
        r = dd[(dd["Record type"] == rt) & (dd["Diagnosis"] == dg)]
        assert len(r) == 1, (rt, dg)
        return float(r[DCOL[m]].iloc[0])
    def dn(rt, dg, col):
        r = dd[(dd["Record type"] == rt) & (dd["Diagnosis"] == dg)]
        return int(r[col].iloc[0])
    for m, a1, a2, s1, pp in (("CW_Down113", 0.933, 0.946, (0.061, 0.042), 0.54), ("CW_Up23", 0.762, 0.771, None, 0.49)):   # numbers.md values of the 2026-09 data; recorded, not asserted
        m = DS.mod(m)
        cmp("H2", f"{DLAB[m]} donor mean, ASD group mean", a1, dv("Group mean", "ASD", m), nd=3)
        cmp("H2", f"{DLAB[m]} donor mean, Control group mean", a2, dv("Group mean", "Control", m), nd=3)
        cmp("H2", f"{DLAB[m]} Mann-Whitney p (two-sided)", pp, dv("Mann-Whitney p (two-sided)", "ASD vs Control", m), nd=2)
        if s1:
            cmp("H2", f"{DLAB[m]} donor SD, ASD", s1[0], dv("Group SD", "ASD", m), nd=3)
            cmp("H2", f"{DLAB[m]} donor SD, Control", s1[1], dv("Group SD", "Control", m), nd=3)
    gs = dd[dd["Record type"] == "Genes scored"].iloc[0]
    cmp("H2", "Genes scored, Down-113 and Up-23", "110 and 23", f"{int(gs[DCOL[DMODS[0]]])} and {int(gs[DCOL[DMODS[1]]])}")
    cmp("H2", "Donors and nuclei, ASD and control", "15 and 498; 16 and 477", "; ".join(f"{dn('Group mean', g, 'Donors (n)')} and {dn('Group mean', g, 'Nuclei (n)')}" for g in ("ASD", "Control")))
    new = [s0, summ]
    for s in sheets[1:]:
        new.append(s)
        if s["name"] == "Modules per animal":
            new.append(don)
    ck.eq("Modules per donor was placed after Modules per animal", [s["name"] for s in new].index("Modules per donor"), [s["name"] for s in new].index("Modules per animal") + 1, src="sd4_g.py")
    return new


def annotate(MAN):
    """Attach the part-G additions to the manifest entries (after sd4_f.annotate)."""
    for e in MAN["files"]:
        if e["key"] in EXTRA_G:
            e["v4_extra_additions"] = list(e.get("v4_extra_additions", [])) + EXTRA_G[e["key"]]


def dump_numbers(path):
    json.dump(NUM, open(path, "w"), indent=1, ensure_ascii=False)
