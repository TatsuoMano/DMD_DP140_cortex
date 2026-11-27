"""Supplementary Data v4, part F: five additions (2026-09-29).

  key 5 : sheet "Contrasts against wild type" (animal-level DESeq2, padj < 0.05, mdx23 vs WT and mdx52 vs WT)
  key 6 : column "Animals per group for 80% power" on sheet "136 genes"; sheets "Modules per animal" and "Covariate models"
  key 16: sheets "Cross-disorder concordance" and "Concordance by gene"

Each function takes the Check object of the file it extends (so the checks are counted in that file's manifest entry)
and returns pieces that sd4_c.build5 / build6 and sd4_b.build16 append to their existing sheet lists. No existing
sheet value is changed. Every written value is read from, or recomputed from, the primary tables named in `sources`.
"""
# --- stage-3 B1 copy (2026-10-22) of Manuscript/Reviews/nc_rebuild_2026-09-28/v4/sd4_f.py: mouse-dependent inputs from the mirror of $DR_VARIANT (rerun/dr_paths.tsv,
# rerun/lib/drpaths.py guard), counts from the mirror, outputs to candidate/supplementary_data_v4/ (drsupp.py); edits in SUPP_EDITS.tsv ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.dirname(_o.path.abspath(__file__)))
import drsupp; DR, DS = drsupp.setup()
# --- end of preamble ---
from sd4_common import *
import itertools
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
sys.path.insert(0, DR.script_dir("06_gene_sets_genetics/cellwise_primary_LB1"))   # retargeted _lb1_common (reads the mirror)
from _lb1_common import cellwise136, pb50, pb_direct  # noqa: E402
MGI = f"{A}/2026-09-24_mgi_strict_orthology"   # stage-3 B1: the analysis folder in the mirror (MGI of the retargeted _lb1_common is the script folder)

PBD = f"{A}/2026-06-12_server_analysis/results"
CPB = f"{A}/2026-09-03_full_reaudit/audit_pb/data"
KPB = f"{A}/2026-09-03_full_reaudit/K_pb_modules"
LA = f"{CP}/LA"; LB1 = f"{CP}/LB1"; SV = f"{CP}/server"
EXTRA = {}          # key -> list of dicts describing what part F added (written to the manifest by annotate())
NC = drsupp.counts(); LBL = drsupp.labels()   # stage-3 B1: counts and module labels of the mirror


def drsets_col(df, c):
    """Column of a mirror table: the 2026-09 name or its count-free form (drsets.label_key)."""
    return c if c in df.columns else DS.label_key(c)


def _obj(df):
    df = df.astype(object)
    return df.where(df.notna(), None)


def note(key, **kw):
    EXTRA.setdefault(key, []).append(kw)


# ----------------------------------------------------------------------------------------------------------
# 1. Data 5: Contrasts against wild type
# ----------------------------------------------------------------------------------------------------------
def sheet_wt_contrasts(ck):
    g136 = set(cellwise136().gene); g50 = set(pb50().gene)
    ck.eq("signature and PB set sizes of the mirror", (len(g136), len(g50)), (NC["cw"], NC["pb"]), src="F3_v5_DP140_effect_136.csv; 01_DESeq2_PB_mdx23_vs_mdx52.csv")
    rows = []; per = {}
    NWT = {k: int((pd.to_numeric(pd.read_csv(f"{PBD}/01_DESeq2_PB_{k}.csv").padj, errors="coerce") < 0.05).sum()) for k in ("mdx23_vs_WT", "mdx52_vs_WT")}   # stage-3 B1: counts of the mirror (were 7 and 70)
    for k, lab, n_exp, mut in [("mdx23_vs_WT", "mdx23 vs wild type", NWT["mdx23_vs_WT"], "mdx23"), ("mdx52_vs_WT", "mdx52 vs wild type", NWT["mdx52_vs_WT"], "mdx52")]:
        f = f"{PBD}/01_DESeq2_PB_{k}.csv"
        t = pd.read_csv(f)
        ck.eq(f"{lab}: gene column unique", bool(t.gene.is_unique), True, src=f"01_DESeq2_PB_{k}.csv")
        pa = pd.to_numeric(t.padj, errors="coerce")
        s = t[pa < 0.05].copy(); s["padj"] = pd.to_numeric(s.padj)
        ck.eq(f"{lab}: genes at padj < 0.05", len(s), n_exp, src=f"01_DESeq2_PB_{k}.csv")
        s = s.sort_values(["padj", "pvalue", "gene"]).reset_index(drop=True)
        per[k] = s
        for r in s.itertuples(index=False):
            rows.append({"Contrast": lab, "Gene": r.gene, "baseMean": float(r.baseMean), "log2FC": float(r.log2FoldChange), "lfcSE": float(r.lfcSE),
                         "Wald statistic": float(r.stat), "p": float(r.pvalue), "padj": float(r.padj),
                         "Direction": f"Higher in {mut}" if r.log2FoldChange > 0 else f"Lower in {mut}",
                         "Among the 136 cell-wise genes": yn(r.gene in g136), "Among the 50 pseudo-bulk genes": yn(r.gene in g50)})
    df = pd.DataFrame(rows)
    ck.eq("rows = sum of the two contrasts", len(df), sum(NWT.values()), src="01_DESeq2_PB_*_vs_WT.csv")
    # re-read the source per written row (independent lookup) and compare every numeric column
    for k, lab in [("mdx23_vs_WT", "mdx23 vs wild type"), ("mdx52_vs_WT", "mdx52 vs wild type")]:
        t = pd.read_csv(f"{PBD}/01_DESeq2_PB_{k}.csv").set_index("gene"); sub = df[df.Contrast == lab]
        for c, s in [("baseMean", "baseMean"), ("log2FC", "log2FoldChange"), ("lfcSE", "lfcSE"), ("Wald statistic", "stat"), ("p", "pvalue"), ("padj", "padj")]:
            ck.series(f"{lab}: {c}", sub[c].astype(float).values, pd.to_numeric(t.loc[sub.Gene, s]).values, src=f"01_DESeq2_PB_{k}.csv")
        ck.eq(f"{lab}: all rows padj < 0.05", bool((sub.padj < 0.05).all()), True, src=f"01_DESeq2_PB_{k}.csv")
        # Wald statistic = log2FC / lfcSE (DESeq2 Wald test), and two-sided normal p
        ck.series(f"{lab}: stat = log2FC / lfcSE", sub["Wald statistic"].values, (sub.log2FC / sub.lfcSE).values, tol=1e-6, src="recomputed from the row")
        ck.series(f"{lab}: p = 2 * (1 - Phi(|stat|))", sub.p.values, 2 * stats.norm.sf(sub["Wald statistic"].abs().values), tol=1e-9, src="recomputed from the row")
    # membership columns against the cell-wise definition and the direct contrast
    d = pd.read_csv(f"{SV}/cw_full_mdx23_vs_mdx52.csv").set_index("gene")
    dfn = (d.p_val_adj < 0.05) & (d.avg_log2FC.abs() > 0.25) & (np.maximum(d["pct.1"], d["pct.2"]) >= 0.1)
    ck.series("136 membership = cell-wise definition on the all-gene table", [yn(g in set(dfn.index[dfn])) for g in df.Gene], df["Among the 136 cell-wise genes"].values, src="server/cw_full_mdx23_vs_mdx52.csv")
    dd = pd.read_csv(f"{PBD}/01_DESeq2_PB_mdx23_vs_mdx52.csv").set_index("gene"); dpa = pd.to_numeric(dd.padj, errors="coerce")
    ck.series("PB membership = the PB rule of the mirror", [yn(g in g50) for g in df.Gene], df["Among the 50 pseudo-bulk genes"].values, src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    # sign convention: log2(mutant / WT), the same numerator as the direct contrast (positive = lower in mdx52)
    for k, lab in [("mdx23_vs_WT", "mdx23 vs wild type"), ("mdx52_vs_WT", "mdx52 vs wild type")]:
        t = pd.read_csv(f"{PBD}/01_DESeq2_PB_{k}.csv").set_index("gene"); c = pd.read_csv(f"{SV}/cw_full_{k}.csv").set_index("gene")
        j = t[t.baseMean >= 5].join(c.avg_log2FC, how="inner").dropna(subset=["log2FoldChange", "avg_log2FC"])
        rho = stats.spearmanr(j.log2FoldChange, j.avg_log2FC).statistic
        ck.eq(f"{lab}: pseudo-bulk and cell-wise log2FC have the same sign convention (Spearman rho > 0.2)", bool(rho > 0.2), True, src=f"01_DESeq2_PB_{k}.csv; server/cw_full_{k}.csv")
    n = df.groupby("Contrast").apply(lambda x: (int((x.Direction.str.startswith("Higher")).sum()), int((x.Direction.str.startswith("Lower")).sum())), include_groups=False).to_dict()
    n136 = df.groupby("Contrast")["Among the 136 cell-wise genes"].apply(lambda x: int((x == "Yes").sum())).to_dict()
    n50 = df.groupby("Contrast")["Among the 50 pseudo-bulk genes"].apply(lambda x: int((x == "Yes").sum())).to_dict()
    note(5, sheet="Contrasts against wild type", rows=len(df), counts={"mdx23 vs wild type": NWT["mdx23_vs_WT"], "mdx52 vs wild type": NWT["mdx52_vs_WT"]}, higher_lower=n, in_136=n136, in_50=n50)
    cols = [("Contrast", "Pseudo-bulk contrast: mdx23 vs wild type or mdx52 vs wild type (DESeq2, three-genotype design, animal as the unit)"),
            ("Gene", "Mouse gene symbol"),
            ("baseMean", "DESeq2 mean of normalized counts"),
            ("log2FC", "DESeq2 log2 fold change, log2(mutant/wild type); positive means higher in the mutant. The Wald statistic equals log2FC / lfcSE, so this is the unshrunken estimate"),
            ("lfcSE", "Standard error of log2FC"),
            ("Wald statistic", "log2FC / lfcSE (DESeq2 Wald statistic)"),
            ("p", "Two-sided Wald p (standard normal reference)"),
            ("padj", "Benjamini-Hochberg adjusted p over the genes tested in the contrast (DESeq2 independent filtering); every listed gene has padj < 0.05"),
            ("Direction", "Higher or Lower in the mutant (mdx23 or mdx52) than in wild type, from the sign of log2FC"),
            ("Among the 136 cell-wise genes", "Yes if the gene is one of the 136 genes meeting the cell-wise definition in the primary mdx23 vs mdx52 comparison (Bonferroni-adjusted p < 0.05, |avg log2FC| > 0.25, larger expressing fraction >= 0.1)"),
            ("Among the 50 pseudo-bulk genes", "Yes if the gene is one of the 50 genes at padj < 0.05 in the pseudo-bulk mdx23 vs mdx52 contrast")]
    nf = {"baseMean": "0.0", "log2FC": "0.000", "lfcSE": "0.000", "Wald statistic": "0.00", "p": "0.00E+00", "padj": "0.00E+00"}
    sh = dict(name="Contrasts against wild type", df=_obj(df[[c for c, _ in cols]]), columns=cols, numfmt=nf, widths={"Contrast": 22, "Gene": 14, "Direction": 18, "Among the 136 cell-wise genes": 20, "Among the 50 pseudo-bulk genes": 20},
              sources=[f"{PBD}/01_DESeq2_PB_mdx23_vs_WT.csv", f"{PBD}/01_DESeq2_PB_mdx52_vs_WT.csv", f"{PBD}/01_DESeq2_PB_mdx23_vs_mdx52.csv", f"{SV}/cw_full_mdx23_vs_mdx52.csv", f"{V4}/sd4_f.py"],
              description="Genes at padj < 0.05 in the per-animal pseudo-bulk contrasts of each mutant against wild type in PN_L6_Htr2c (mdx23 vs wild type, " + f"{NWT['mdx23_vs_WT']} genes; mdx52 vs wild type, {NWT['mdx52_vs_WT']} genes), with the DESeq2 statistics, the direction, and membership in the 136 cell-wise genes and the 50 pseudo-bulk genes.",
              unit="Animal (per-mouse pseudo-bulk, four animals per genotype)", tests=["DESeq2 Wald test on per-mouse pseudo-bulk counts (design ~ genotype, three genotypes), Benjamini-Hochberg adjustment within each contrast"],
              notes=[f"The list is the set at padj < 0.05 without a fold-change threshold; {NWT['mdx23_vs_WT']} genes in mdx23 vs wild type and {NWT['mdx52_vs_WT']} in mdx52 vs wild type.",
                     "Genes are sorted by padj within each contrast. A gene can appear in both contrasts."])
    return sh


# ----------------------------------------------------------------------------------------------------------
# 2. Data 6: animals per group for 80% power (column of sheet "136 genes")
# ----------------------------------------------------------------------------------------------------------
POWER_COL = "Animals per group for 80% power"
_d0 = pd.read_csv(f"{PBD}/01_DESeq2_PB_mdx23_vs_mdx52.csv").drop_duplicates("gene"); _m0, _k0 = int(_d0.padj.notna().sum()), int((_d0.padj < 0.05).sum())
_pb0 = 0.05 * _k0 / _m0; _zf0 = float(stats.norm.isf(_pb0 / 2))   # stage-3 B1: boundary of the mirror's DESeq2 table
POWER_DEF = ("Animals per genotype group needed for 80% power to reach the current pseudo-bulk false-discovery boundary in the mdx23 vs mdx52 contrast: "
             "n = ceil(4 x ((z_boundary + z_0.80) / |Wald statistic|)^2), where 4 is the present number of animals per group, |Wald statistic| is the gene's present DESeq2 statistic taken as the true effect with its standard error shrinking as sqrt(4/n), "
             f"z_boundary = {_zf0:.3f} is the two-sided normal quantile of the fixed Benjamini-Hochberg raw-p boundary (0.05 x {_k0} discoveries / {_m0:,} tested genes = {_pb0:.2g}), and z_0.80 = 0.842. "
             "An optimistic projection that ignores estimation error of the effect size")


def power_column(genes, ck):
    f = pd.read_csv(f"{CPB}/06_required_n_by_gene.csv")
    IC = "in_cellwise136" if "in_cellwise136" in f.columns else "in_cellwise"   # count-free name in the mirror
    ck.eq("06_required_n_by_gene rows = signature plus the PB genes outside it, unique genes", (len(f), bool(f.gene.is_unique)), (len(set(cellwise136().gene) | set(pb50().gene)), True), src="audit_pb/data/06_required_n_by_gene.csv")
    s = f.set_index("gene")
    miss = [g for g in genes if g not in s.index]
    ck.eq("all 136 genes are in 06_required_n_by_gene.csv", miss, [], src="audit_pb/data/06_required_n_by_gene.csv")
    flag = s.loc[genes, IC]
    ck.eq("in_cellwise136 flag is True for all 136", bool(flag.all()), True, src="audit_pb/data/06_required_n_by_gene.csv")
    ck.eq("in_cellwise marks exactly the signature", int(f[IC].sum()), NC["cw"], src="audit_pb/data/06_required_n_by_gene.csv")
    v = s.loc[genes, "required_n_per_group_80pct_fixed_current_FDR_boundary"].astype(float)
    ck.eq("required n has no missing or infinite value", (int(v.isna().sum()), int(np.isinf(v).sum()), int((v % 1 != 0).sum())), (0, 0, 0), src="audit_pb/data/06_required_n_by_gene.csv")
    # recompute from the DESeq2 statistic and the boundary
    d = pd.read_csv(f"{PBD}/01_DESeq2_PB_mdx23_vs_mdx52.csv").drop_duplicates("gene").set_index("gene")
    m = int(d.padj.notna().sum()); k = int((d.padj < 0.05).sum())
    ck.eq("boundary inputs: discoveries = PB set of the mirror", k, NC["pb"], src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    pb_ = 0.05 * k / m
    zf = stats.norm.isf(pb_ / 2); zp = stats.norm.ppf(0.80)
    ck.eq("z boundary = the value in the column definition", round(float(zf), 3), round(_zf0, 3), src="recomputed from 01_DESeq2_PB_mdx23_vs_mdx52.csv")
    calc = np.ceil(4 * ((zf + zp) / d.loc[genes, "stat"].abs().values) ** 2)
    ck.series("required n recomputed from the DESeq2 statistic", v.values, calc, src="recomputed from 01_DESeq2_PB_mdx23_vs_mdx52.csv")
    S = pd.read_csv(f"{CPB}/06_required_n_summary.csv").set_index(["gene_group", "criterion"]).loc[(DS.label("cellwise136_all") if not DS.replay() else "cellwise136_all", "required_n_per_group_80pct_fixed_current_FDR_boundary")]
    ck.eq("summary: n genes", int(S.n_genes), NC["cw"], src="audit_pb/data/06_required_n_summary.csv")
    for lab, got, exp in [("median", v.median(), S.median_required_n_per_group), ("q25", v.quantile(0.25), S.q25_required_n_per_group),
                          ("q75", v.quantile(0.75), S.q75_required_n_per_group), ("max", v.max(), S.max_required_n_per_group)]:
        ck.eq(f"summary {lab} of the written column", float(got), float(exp), src="audit_pb/data/06_required_n_summary.csv")
    note(6, column=POWER_COL, sheet="136 genes", median=float(v.median()), q25=float(v.quantile(0.25)), q75=float(v.quantile(0.75)), max=float(v.max()), source="audit_pb/data/06_required_n_by_gene.csv (per-gene table exists, so a column was written; no README fallback)")
    return [int(x) for x in v.values]


# ----------------------------------------------------------------------------------------------------------
# 3 and 4. Data 6: Modules per animal, Covariate models
# ----------------------------------------------------------------------------------------------------------
MODS = [DS.mod(m) for m in ["CW_Down113", "CW_Up23", "PB_Down31"]]   # stage-3 B1: module columns of the mirror (new sets; the frozen _old sets are not reported)
MODLAB = dict(zip(MODS, ["Down-113", "Up-23", "Down-31 (animal-level)"]))
GENOS = ["WT", "mdx23", "mdx52"]
MOD_DEF = ("Down-113 = the 113 genes of the 136 that are lower in mdx52 than in mdx23 in the cell-wise test; Up-23 = the 23 that are higher; "
           "Down-31 (animal-level) = the 31 of the 50 genes of the per-animal pseudo-bulk analysis that are lower in mdx52")


def _exact_p(a, b):
    allv = np.concatenate([a, b]); obs = a.mean() - b.mean()
    perms = [allv[list(c)].mean() - np.delete(allv, list(c)).mean() for c in itertools.combinations(range(len(allv)), len(a))]
    return float(np.mean(np.abs(perms) >= abs(obs) - 1e-12)), len(perms)


def _check_modsets(ck):
    cw = cellwise136(); p = pb50()
    for f, exp in [(MODS[0], set(cw.gene[cw.direction == "Down"])), (MODS[1], set(cw.gene[cw.direction == "Up"])), (MODS[2], set(p.gene[p.direction == "Down"]))]:
        g = set(open(f"{KPB}/genesets/{f}.txt").read().split())
        ck.eq(f"module gene set {f} equals the gene list of the analysis", sorted(g), sorted(exp), src=f"K_pb_modules/genesets/{f}.txt")


def sheet_modules_per_animal(ck):
    _check_modsets(ck)
    vals = pd.read_csv(f"{LA}/G3a_pn_per_animal_values.tsv", sep="\t"); summ = pd.read_csv(f"{LA}/G3a_pn_per_animal_summary.tsv", sep="\t").set_index("set")
    vals = vals[vals.set.isin(MODS)]; summ = summ.loc[MODS]   # stage-3 B1: the new sets only (the mirror tables also carry the frozen _old sets)
    ck.eq("values rows 36", len(vals), 36, src="LA/G3a_pn_per_animal_values.tsv")
    ck.eq("summary rows 3", len(summ), 3, src="LA/G3a_pn_per_animal_summary.tsv")
    rows = []
    for s in MODS:
        v = vals[vals.set == s]
        ck.eq(f"{s}: 12 animals, 4 per genotype", (len(v), v.Condition.value_counts().reindex(GENOS).tolist()), (12, [4, 4, 4]), src="LA/G3a_pn_per_animal_values.tsv")
        ck.eq(f"{s}: PN_L6_Htr2c nuclei of the mirror", int(v.n_nuclei.sum()), NC["pn"], src="dr_manifest.json")
        r = summ.loc[s]
        k = r.WT_raw_mean
        ck.series(f"{s}: WT-normalised = raw mean / WT animal mean", v.WT_normalised.values, (v.raw_mean / k).values, tol=1e-9, src="LA/G3a_pn_per_animal_values.tsv")
        ck.eq(f"{s}: WT animal mean of raw values = WT_raw_mean", float(v[v.Condition == "WT"].raw_mean.mean()), float(k), tol=1e-9, src="LA/G3a_pn_per_animal_summary.tsv")
        # animal rows
        for x in v.itertuples(index=False):
            rows.append({"Module": MODLAB[s], "Record type": "Animal", "Genotype": x.Condition, "Animal": x.Sample, "Nuclei (n)": int(x.n_nuclei),
                         "Raw module score (animal mean)": float(x.raw_mean), "Module value (WT mean = 1)": float(x.WT_normalised)})
        g = {c: v[v.Condition == c] for c in GENOS}
        n = {c: g[c].WT_normalised.values for c in GENOS}; raw = {c: g[c].raw_mean.values for c in GENOS}
        # group rows: mean and SD recomputed from the animal values and compared with the summary file
        for c in GENOS:
            m_, sd_ = float(n[c].mean()), float(n[c].std(ddof=1))
            ck.eq(f"{s}: {c} mean", m_, float(r[f"{c}_mean"]), tol=1e-9, src="LA/G3a_pn_per_animal_summary.tsv")
            ck.eq(f"{s}: {c} SD (n-1)", sd_, float(r[f"{c}_sd"]), tol=1e-9, src="LA/G3a_pn_per_animal_summary.tsv")
            rows.append({"Module": MODLAB[s], "Record type": "Group", "Genotype": c, "Animals (n)": 4, "Nuclei (n)": int(g[c].n_nuclei.sum()),
                         "Mean (WT mean = 1)": float(r[f"{c}_mean"]), "SD": float(r[f"{c}_sd"])})
        ck.eq(f"{s}: animals per group string", str(r.n_animals_per_group), "4/4/4", src="LA/G3a_pn_per_animal_summary.tsv")
        # tests, recomputed
        kw = stats.kruskal(*[raw[c] for c in GENOS])
        ck.eq(f"{s}: Kruskal-Wallis H", float(kw.statistic), float(r.kruskal_H), tol=1e-9, src="LA/G3a_pn_per_animal_summary.tsv")
        ck.eq(f"{s}: Kruskal-Wallis p", float(kw.pvalue), float(r.kruskal_p), tol=1e-9, src="LA/G3a_pn_per_animal_summary.tsv")
        w1 = stats.ttest_ind(n["mdx23"], n["mdx52"], equal_var=False); w2 = stats.ttest_ind(n["WT"], n["mdx52"], equal_var=False)
        ck.eq(f"{s}: Welch t mdx23 vs mdx52", float(w1.statistic), float(r.welch_t_23_vs_52), tol=1e-9, src="LA/G3a_pn_per_animal_summary.tsv")
        ck.eq(f"{s}: Welch p mdx23 vs mdx52", float(w1.pvalue), float(r.welch_p_23_vs_52), tol=1e-9, src="LA/G3a_pn_per_animal_summary.tsv")
        ck.eq(f"{s}: Welch t WT vs mdx52", float(w2.statistic), float(r.welch_t_WT_vs_52), tol=1e-9, src="LA/G3a_pn_per_animal_summary.tsv")
        ck.eq(f"{s}: Welch p WT vs mdx52", float(w2.pvalue), float(r.welch_p_WT_vs_52), tol=1e-9, src="LA/G3a_pn_per_animal_summary.tsv")
        pe, nperm = _exact_p(raw["mdx23"], raw["mdx52"])
        ck.eq(f"{s}: number of splits", nperm, 70, src="recomputed from LA/G3a_pn_per_animal_values.tsv")
        ck.eq(f"{s}: exact permutation p mdx23 vs mdx52", pe, float(r.exact_perm_p_23_vs_52), tol=1e-9, src="LA/G3a_pn_per_animal_summary.tsv")
        ck.eq(f"{s}: step WT minus mdx23", float(n["WT"].mean() - n["mdx23"].mean()), float(r.step427_WT_minus_mdx23), tol=1e-9, src="LA/G3a_pn_per_animal_summary.tsv")
        ck.eq(f"{s}: step mdx23 minus mdx52", float(n["mdx23"].mean() - n["mdx52"].mean()), float(r.step140_mdx23_minus_mdx52), tol=1e-9, src="LA/G3a_pn_per_animal_summary.tsv")
        T = lambda test, comp, stat, p: rows.append({"Module": MODLAB[s], "Record type": "Test", "Test": test, "Comparison": comp,
                                                     "Statistic": None if stat is None else float(stat), "p": None if p is None else float(p)})
        T("Kruskal-Wallis", "WT, mdx23, mdx52 (4 animals each)", r.kruskal_H, r.kruskal_p)
        T("Welch t (unequal variances)", "mdx23 vs mdx52", r.welch_t_23_vs_52, r.welch_p_23_vs_52)
        T("Exact permutation of the difference in means (70 splits)", "mdx23 vs mdx52", None, r.exact_perm_p_23_vs_52)
        T("Welch t (unequal variances)", "WT vs mdx52", r.welch_t_WT_vs_52, r.welch_p_WT_vs_52)
        T("Difference of group means", "WT minus mdx23 (Dp427-only step)", r.step427_WT_minus_mdx23, None)
        T("Difference of group means", "mdx23 minus mdx52 (Dp140-loss step)", r.step140_mdx23_minus_mdx52, None)
    df = pd.DataFrame(rows)
    cols = [("Module", "Module: " + MOD_DEF),
            ("Record type", "Animal (one row per animal), Group (mean and SD over the four animals of a genotype) or Test (one row per test or difference, per module)"),
            ("Genotype", "WT, mdx23 or mdx52 (Animal and Group rows)"),
            ("Animal", "Animal identifier (Animal rows)"),
            ("Nuclei (n)", f"PN_L6_Htr2c nuclei of the animal (Animal rows) or of the four animals of the genotype (Group rows); {NC['pn']:,} nuclei in total"),
            ("Raw module score (animal mean)", "Mean over the animal's nuclei of the per-nucleus module score (mean log-normalized expression of the module's genes)"),
            ("Module value (WT mean = 1)", "Raw module score divided by the mean of the four wild-type animals; the unit of all tests on this sheet"),
            ("Animals (n)", "Animals per genotype (Group rows)"),
            ("Mean (WT mean = 1)", "Mean over the four animals of the module value (Group rows)"),
            ("SD", "Sample standard deviation (n - 1) over the four animals of the module value (Group rows)"),
            ("Test", "Name of the test or difference (Test rows)"),
            ("Comparison", "Groups compared (Test rows)"),
            ("Statistic", "Kruskal-Wallis H, Welch t, or the difference of group means in module-value units (Test rows); empty for the permutation test"),
            ("p", "Two-sided p (Test rows); the exact permutation p is the share of the 70 splits of the eight animals with an absolute difference in means at least as large as observed")]
    nf = {"Raw module score (animal mean)": "0.0000", "Module value (WT mean = 1)": "0.0000", "Mean (WT mean = 1)": "0.0000", "SD": "0.0000", "Statistic": "0.000", "p": "0.0000"}
    df = df[[c for c, _ in cols]]
    note(6, sheet="Modules per animal", rows=len(df), record_types=df["Record type"].value_counts().to_dict())
    return dict(name="Modules per animal", df=_obj(df), columns=cols, numfmt=nf, widths={"Module": 14, "Record type": 12, "Test": 40, "Comparison": 34},
                sources=[f"{LA}/G3a_pn_per_animal_values.tsv", f"{LA}/G3a_pn_per_animal_summary.tsv", f"{LA}/analysis_G3a_pn_per_animal.py", *[f"{KPB}/genesets/{m}.txt" for m in MODS], f"{V4}/sd4_f.py"],
                description="Per-animal module scores in PN_L6_Htr2c (Down-113, Up-23, Down-31 (animal-level); 12 animals in three genotypes; values relative to the wild-type mean, with nuclei per animal), the group mean and SD, and the tests of the three genotypes (Kruskal-Wallis, Welch t, exact permutation).",
                unit="Animal (one module value per animal; four animals per genotype)",
                tests=["Kruskal-Wallis over the three genotypes (raw animal means)", "Welch t (unequal variances) on the module values, mdx23 vs mdx52 and WT vs mdx52", "Exact permutation test of the difference in means, mdx23 vs mdx52 (all 70 splits, 4 vs 4)"],
                notes=["The CW modules were scored on the same mdx23 and mdx52 nuclei that selected the 136 genes, so the genotype difference is not independent of the selection.",
                       "With four animals per group the smallest attainable two-sided exact permutation p is 2/70 = 0.029.",
                       "The Group rows report mean and SD; the tests use the animal values, not the nuclei."])


def sheet_covariates(ck):
    mod = pd.read_csv(f"{LA}/G3b_covariate_models.tsv", sep="\t"); cor = pd.read_csv(f"{LA}/G3b_cell_correlations.tsv", sep="\t")
    mod = mod[mod.set.isin(MODS)]; cor = cor[cor.set.isin(MODS)]   # stage-3 B1: new sets only
    ck.eq("model rows 15 and correlation rows 24", (len(mod), len(cor)), (15, 24), src="LA/G3b_covariate_models.tsv; LA/G3b_cell_correlations.tsv")
    # independent recomputation of every model and correlation from the per-nucleus table
    d = pd.read_csv(f"{KPB}/data/per_cell_modules_all_celltypes.csv"); d = d[d.celltype42 == "PN_L6_Htr2c"].copy()
    ck.eq("PN_L6_Htr2c nuclei", len(d), NC["pn"], src="K_pb_modules/data/per_cell_modules_all_celltypes.csv")
    d["log_nCount"] = np.log10(d.nCount_RNA); d["log_nFeature"] = np.log10(d.nFeature_RNA)
    d["Condition"] = pd.Categorical(d.Condition, ["mdx23", "WT", "mdx52"])
    pn_n = d.groupby("Condition", observed=True).size()
    ck.eq("nuclei per genotype WT / mdx23 / mdx52", (int(pn_n["WT"]), int(pn_n["mdx23"]), int(pn_n["mdx52"])), (NC["pn_WT"], NC["pn_mdx23"], NC["pn_mdx52"]), src="dr_manifest.json")
    NAME = {"unadjusted": "Genotype only", "adjusted (log10 UMI, mito, IEG)": "Genotype, log10 UMI, percent mitochondrial, IEG score", "extra: adjusted (log10 UMI only)": "Genotype and log10 UMI"}
    LVL = {"cell": "Nucleus", "animal": "Animal"}
    rows = []
    for s in MODS:
        m0 = smf.ols(f"{s} ~ C(Condition, Treatment('mdx23'))", d).fit()
        m1 = smf.ols(f"{s} ~ C(Condition, Treatment('mdx23')) + log_nCount + Q('percent.mt') + IEG", d).fit()
        k52 = [c for c in m0.params.index if "mdx52" in c][0]
        a = d.groupby(["Sample", "Condition"], observed=True).agg(M=(s, "mean"), log_nCount=("log_nCount", "mean"), mt=("percent.mt", "mean"), IEG=("IEG", "mean")).reset_index()
        kWT = a.loc[a.Condition == "WT", "M"].mean()
        a = a[a.Condition.isin(["mdx23", "mdx52"])].copy(); a["is52"] = (a.Condition == "mdx52").astype(float)
        fits = {("cell", "unadjusted"): (m0, k52), ("cell", "adjusted (log10 UMI, mito, IEG)"): (m1, k52),
                ("animal", "unadjusted"): (sm.OLS(a.M, sm.add_constant(a[["is52"]])).fit(), "is52"),
                ("animal", "adjusted (log10 UMI, mito, IEG)"): (sm.OLS(a.M, sm.add_constant(a[["is52", "log_nCount", "mt", "IEG"]])).fit(), "is52"),
                ("animal", "extra: adjusted (log10 UMI only)"): (sm.OLS(a.M, sm.add_constant(a[["is52", "log_nCount"]])).fit(), "is52")}
        sub = mod[mod.set == s]
        ck.eq(f"{s}: 5 model rows", len(sub), 5, src="LA/G3b_covariate_models.tsv")
        for x in sub.itertuples(index=False):
            fit, kk = fits[(x.level, x.model)]
            ci = fit.conf_int().loc[kk]
            ck.eq(f"{s} {x.level} {x.model}: n", int(x.n), NC["pn"] if x.level == "cell" else 8, src="LA/G3b_covariate_models.tsv")
            for lab, got, exp in [("beta", fit.params[kk], x.beta_mdx52_vs_mdx23), ("se", fit.bse[kk], x.se), ("ci lo", ci[0], x.ci95_lo), ("ci hi", ci[1], x.ci95_hi),
                                  ("beta WT units", fit.params[kk] / kWT, x.beta_WT_units), ("t", fit.tvalues[kk], x.t)]:
                ck.eq(f"{s} {x.level} {x.model}: {lab} recomputed", float(got), float(exp), tol=1e-8 * max(1.0, abs(float(exp))), src="recomputed from K_pb_modules/data/per_cell_modules_all_celltypes.csv")
            ck.eq(f"{s} {x.level} {x.model}: p recomputed (relative)", bool(abs(fit.pvalues[kk] - x.p) <= 1e-7 * max(x.p, 1e-300)), True, src="recomputed from K_pb_modules/data/per_cell_modules_all_celltypes.csv")
            ck.eq(f"{s} {x.level} {x.model}: residual df", int(fit.df_resid), int(x.df_resid), src="recomputed from K_pb_modules/data/per_cell_modules_all_celltypes.csv")
            rows.append({"Module": MODLAB[s], "Record type": "Model coefficient", "Level": LVL[x.level], "Model or covariate": NAME[x.model],
                         "Nuclei (n)": NC["pn"] if x.level == "cell" else int(pn_n["mdx23"] + pn_n["mdx52"]), "Animals (n)": 12 if x.level == "cell" else 8,
                         "Coefficient, mdx52 vs mdx23": float(x.beta_mdx52_vs_mdx23), "Coefficient, WT-mean units": float(x.beta_WT_units), "SE": float(x.se),
                         "95% CI lower": float(x.ci95_lo), "95% CI upper": float(x.ci95_hi), "t": float(x.t), "p": float(x.p), "Residual df": int(x.df_resid)})
        cs = cor[cor.set == s]
        ck.eq(f"{s}: 8 correlation rows", len(cs), 8, src="LA/G3b_cell_correlations.tsv")
        for x in cs.itertuples(index=False):
            if x.covariate in ("log_nCount", "nCount_RNA", "nFeature_RNA", "log_nFeature", "percent.mt", "IEG"):
                r_, p_ = stats.pearsonr(d[s], d[x.covariate]); rho = stats.spearmanr(d[s], d[x.covariate]).statistic
                ck.eq(f"{s} {x.covariate}: Pearson r recomputed", float(r_), float(x.pearson_r), tol=1e-9, src="recomputed from K_pb_modules/data/per_cell_modules_all_celltypes.csv")
                ck.eq(f"{s} {x.covariate}: Pearson p recomputed", bool(abs(p_ - x.pearson_p) <= 1e-7 * max(x.pearson_p, 1e-300)), True, src="recomputed from K_pb_modules/data/per_cell_modules_all_celltypes.csv")
                ck.eq(f"{s} {x.covariate}: Spearman rho recomputed", float(rho), float(x.spearman_rho), tol=1e-9, src="recomputed from K_pb_modules/data/per_cell_modules_all_celltypes.csv")
                ck.eq(f"{s} {x.covariate}: n", int(x.n_cells), NC["pn"], src="LA/G3b_cell_correlations.tsv")
                CN = {"log_nCount": "log10 UMI count", "nCount_RNA": "UMI count", "nFeature_RNA": "Detected genes", "log_nFeature": "log10 detected genes", "percent.mt": "Percent mitochondrial", "IEG": "IEG score"}[x.covariate]
                rows.append({"Module": MODLAB[s], "Record type": "Correlation with nucleus module score", "Level": "Nucleus", "Model or covariate": CN, "Nuclei (n)": NC["pn"], "Animals (n)": 12,
                             "Pearson r": float(x.pearson_r), "Pearson p": float(x.pearson_p), "Spearman rho": float(x.spearman_rho)})
            else:
                g = "mdx23" if "mdx23" in x.covariate else "mdx52"
                a2 = d[d.Condition == g].groupby("Sample").log_nCount.mean()
                ck.eq(f"{s} {g}: animal-mean log10 UMI recomputed", float(a2.mean()), float(x.value), tol=1e-9, src="recomputed from K_pb_modules/data/per_cell_modules_all_celltypes.csv")
                ck.eq(f"{s} {g}: nuclei and animals", (int(x.n_cells), len(a2)), (int(pn_n[g]), 4), src="LA/G3b_cell_correlations.tsv")
                rows.append({"Module": MODLAB[s], "Record type": "Genotype mean of a covariate", "Level": "Animal", "Model or covariate": f"Mean over 4 {g} animals of the animal-mean log10 UMI count",
                             "Nuclei (n)": int(x.n_cells), "Animals (n)": 4, "Value": float(x.value)})
    df = pd.DataFrame(rows)
    ck.eq("Covariate sheet rows 15 + 24", len(df), 39, src="LA/G3b_covariate_models.tsv; LA/G3b_cell_correlations.tsv")
    cols = [("Module", "Module: " + MOD_DEF),
            ("Record type", f"Model coefficient (genotype coefficient of a linear model of the module score), Correlation with nucleus module score (across the {NC['pn']:,} nuclei of the three genotypes), or Genotype mean of a covariate"),
            ("Level", "Nucleus (one observation per nucleus; nuclei treated as independent) or Animal (one observation per animal)"),
            ("Model or covariate", "For coefficients, the covariates in the model besides the genotype term (IEG score = mean log-normalized expression of Fos, Fosb, Jun, Junb, Egr1, Egr2, Egr3, Arc, Npas4, Nr4a1, Ier2); for correlations, the covariate correlated with the module score; otherwise the covariate averaged"),
            ("Nuclei (n)", f"Nuclei in the model or correlation ({NC['pn']:,} for the nucleus-level models; {NC['pn_23_52']:,} mdx23 and mdx52 nuclei for the animal-level models)"),
            ("Animals (n)", "Animals contributing (12 for the nucleus-level models and correlations, 8 for the animal-level models, 4 for a genotype mean)"),
            ("Coefficient, mdx52 vs mdx23", "Ordinary least squares coefficient of mdx52 relative to mdx23 in raw module-score units; negative means lower in mdx52. Nucleus-level models include all three genotypes (mdx23 as reference); animal-level models use the animal means of mdx23 and mdx52 (covariates averaged per animal)"),
            ("Coefficient, WT-mean units", "The coefficient divided by the mean module score of the four wild-type animals, the unit of the Modules per animal sheet"),
            ("SE", "Standard error of the coefficient"),
            ("95% CI lower", "Lower bound of the 95% confidence interval of the coefficient (t distribution, residual df)"),
            ("95% CI upper", "Upper bound of the 95% confidence interval of the coefficient"),
            ("t", "t statistic of the coefficient"),
            ("p", "Two-sided p of the t test of the genotype coefficient"),
            ("Residual df", f"Residual degrees of freedom of the model ({NC['pn'] - 3:,} or {NC['pn'] - 6:,} at the nucleus level; 6, 5 or 3 at the animal level)"),
            ("Pearson r", f"Pearson correlation of the nucleus module score with the covariate ({NC['pn']:,} nuclei)"),
            ("Pearson p", "Two-sided p of the Pearson correlation; 0 where the source value underflows double precision (below about 1e-300)"),
            ("Spearman rho", "Spearman rank correlation of the nucleus module score with the covariate"),
            ("Value", "Mean of the four animal-mean log10 UMI counts of the genotype (Genotype mean rows)")]
    nf = {"Coefficient, mdx52 vs mdx23": "0.0000", "Coefficient, WT-mean units": "0.0000", "SE": "0.0000", "95% CI lower": "0.0000", "95% CI upper": "0.0000", "t": "0.00", "p": "0.00E+00",
          "Pearson r": "0.000", "Pearson p": "0.00E+00", "Spearman rho": "0.000", "Value": "0.000"}
    df = df[[c for c, _ in cols]]
    note(6, sheet="Covariate models", rows=len(df), record_types=df["Record type"].value_counts().to_dict())
    return dict(name="Covariate models", df=_obj(df), columns=cols, numfmt=nf, widths={"Module": 14, "Record type": 34, "Model or covariate": 52},
                sources=[f"{LA}/G3b_covariate_models.tsv", f"{LA}/G3b_cell_correlations.tsv", f"{LA}/analysis_G3b_covariate_sensitivity.py", f"{KPB}/data/per_cell_modules_all_celltypes.csv", f"{V4}/sd4_f.py"],
                description="Covariate models of the module scores in PN_L6_Htr2c: the mdx52 vs mdx23 coefficient with 95% CI, p and residual df for the models with and without covariates (genotype only; genotype with log10 UMI, percent mitochondrial and IEG score; genotype with log10 UMI only), at the nucleus level and the animal level, for Down-113, Up-23 and Down-31 (animal-level), with the nucleus-level correlations of the module score with the covariates.",
                unit="Nucleus for the nucleus-level models and correlations (nuclei treated as independent); animal for the animal-level models (4 mdx23 and 4 mdx52 animals)",
                tests=["Ordinary least squares t test of the genotype coefficient", "Pearson and Spearman correlation across nuclei"],
                notes=["The nucleus-level p values treat nuclei as independent and are not evidence on the animal scale; the animal-level models have 3 to 6 residual degrees of freedom.",
                       "The animal-level model with the three covariates has 3 residual df; the model with log10 UMI only (5 residual df) was added as an extra analysis.",
                       "The mdx52 animals have a lower mean log10 UMI count than the mdx23 animals (see the Genotype mean rows)."])


# ----------------------------------------------------------------------------------------------------------
# 5. Data 16: cross-disorder concordance
# ----------------------------------------------------------------------------------------------------------
def _bh6(p):
    p = np.asarray(p, float); o = np.argsort(p); r = p[o] * len(p) / np.arange(1, len(p) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]; out = np.empty_like(r); out[o] = np.clip(r, 0, 1); return out


def sheets_gandal(ck):
    g19 = drsupp.oldkeys(pd.read_csv(f"{LB1}/g19_gandal_tests.tsv", sep="\t"), "gene_set")
    E = pd.read_csv(f"{MGI}/results/gandal_tests.tsv", sep="\t")
    E = E[(E["mode"] == "strict") & (E.route == "hybrid")].copy()
    ck.eq("g19 rows 24 (12 per gene set)", (len(g19), int((g19.gene_set == "cellwise136").sum()), int((g19.gene_set == "PB50").sum())), (24, 12, 12), src="LB1/g19_gandal_tests.tsv")
    ck.eq("gandal_tests strict/hybrid rows 12", len(E), 12, src="2026-09-24_mgi_strict_orthology/results/gandal_tests.tsv")
    A136 = g19[g19.gene_set == "cellwise136"].set_index(["subset", "disorder"]); E = E.set_index(["subset", "disorder"])
    T = []
    # 136 rows are read from the 2026-09-24 table (strict MGI ortholog, hybrid join) and agree with the LB1 recomputation
    for sub, dis in [(x, y) for x in ["full", "Down", "Up", "SFARI"] for y in ["ASD", "SCZ", "BD"]]:
        b = E.loc[(sub, dis)]
        a = A136.loc[(sub, dis)]
        ck.eq(f"136 {sub} {dis}: n_set, n, concordant vs LB1 g19", (int(b.n_set), int(b.n), int(b.concordant)), (int(a.n_set), int(a.n), int(a.concordant)), src="LB1/g19_gandal_tests.tsv (reproduction of 2026-09-24)")
        for c in ["fraction", "binom_p", "expected_fraction_fixed_margins", "fisher_p"]:
            ck.eq(f"136 {sub} {dis}: {c} vs LB1 g19", float(b[c]), float(a[c]), tol=1e-12 * max(1.0, abs(float(a[c]))), src="LB1/g19_gandal_tests.tsv (reproduction of 2026-09-24)")
        bq = b.BH_q_6; aq = a.BH_q_6
        ck.eq(f"136 {sub} {dis}: BH q vs LB1 g19", (bool(pd.isna(bq)), None if pd.isna(bq) else round(float(bq), 12)), (bool(pd.isna(aq)), None if pd.isna(aq) else round(float(aq), 12)), src="LB1/g19_gandal_tests.tsv (reproduction of 2026-09-24)")
        T.append(dict(gs="136 cell-wise genes", sub=sub, dis=dis, n_set=int(b.n_set), n=int(b.n), k=int(b.concordant), frac=float(b.fraction), exp=float(b.expected_fraction_fixed_margins),
                      bp=float(b.binom_p), fp=float(b.fisher_p), med=float(a.median_abs_log2FC), q=None if pd.isna(bq) else float(bq)))
    for r in g19[g19.gene_set == "PB50"].itertuples(index=False):
        T.append(dict(gs="50 pseudo-bulk genes", sub=r.subset, dis=r.disorder, n_set=int(r.n_set), n=int(r.n), k=int(r.concordant), frac=float(r.fraction), exp=float(r.expected_fraction_fixed_margins),
                      bp=float(r.binom_p), fp=float(r.fisher_p), med=float(r.median_abs_log2FC), q=None if pd.isna(r.BH_q_6) else float(r.BH_q_6)))
    SUB = {"full": "All genes of the set", "Down": "Lower in mdx52", "Up": "Higher in mdx52", "SFARI": "SFARI genes"}
    DIS = {"ASD": "ASD", "SCZ": "Schizophrenia", "BD": "Bipolar disorder"}
    df = pd.DataFrame([{"Gene set": t["gs"], "Subset": SUB[t["sub"]], "Disorder": DIS[t["dis"]], "Genes in the subset (n)": t["n_set"], "Genes with a nonzero cortical estimate (n)": t["n"],
                        "Concordant genes (n)": t["k"], "Concordant (%)": 100 * t["frac"], "Expected concordant (%), fixed margins": 100 * t["exp"],
                        "Binomial p": t["bp"], "Fisher exact p": t["fp"], "Median |log2FC| in disorder cortex": t["med"], "BH q (six full-set and SFARI tests)": t["q"]} for t in T])
    ck.eq("concordance rows 24", len(df), 24, src="LB1/g19_gandal_tests.tsv; 2026-09-24 gandal_tests.tsv")
    # BH over the six full/SFARI tests of each set, recomputed
    for gs in df["Gene set"].unique():
        m = (df["Gene set"] == gs) & df.Subset.isin(["All genes of the set", "SFARI genes"])
        ck.series(f"{gs}: BH q recomputed over the six full-set and SFARI tests", df.loc[m, "BH q (six full-set and SFARI tests)"].values, _bh6(df.loc[m, "Binomial p"].values), tol=1e-9, src="recomputed from the written binomial p")
        ck.eq(f"{gs}: q empty for Lower and Higher subsets", bool(df.loc[(df["Gene set"] == gs) & ~m, "BH q (six full-set and SFARI tests)"].isna().all()), True, src="LB1/g19_gandal_tests.tsv")
    ck.series("binomial p recomputed from n and concordant", df["Binomial p"].values, [stats.binomtest(int(k), int(n), 0.5).pvalue for k, n in zip(df["Concordant genes (n)"], df["Genes with a nonzero cortical estimate (n)"])], tol=1e-9, src="recomputed from the written counts")
    ck.series("concordant (%) = concordant / n x 100", df["Concordant (%)"].values, (100 * df["Concordant genes (n)"] / df["Genes with a nonzero cortical estimate (n)"]).values, tol=1e-9, src="recomputed from the written counts")
    # gene-level sheet, and recomputation of the counts of the test sheet from it
    G = pd.read_csv(f"{MGI}/results/gandal_gene_table.tsv", sep="\t"); G = G[G["mode"] == "strict/hybrid"].copy()
    om = pd.read_csv(f"{MGI}/results/orthology_map.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("gene")
    G["human_symbol"] = G.gene.map(om.strict_human_symbol)
    ck.eq("cell-wise gene table rows (strict/hybrid)", len(G), NC["cw"], src="2026-09-24_mgi_strict_orthology/results/gandal_gene_table.tsv")
    G["loss_sign"] = G.dp140_effect.map({"DP140_loss_Down": -1, "DP140_loss_Up": 1})
    cw = cellwise136().set_index("gene")
    ck.eq("136 gene table = the 136 genes", sorted(G.gene), sorted(cw.index), src="F3_v5_DP140_effect_136.csv")
    ck.eq("136 gene table directions = F3 directions", G.set_index("gene").loc[cw.index, "loss_sign"].tolist(), cw.direction.map({"Down": -1, "Up": 1}).tolist(), src="F3_v5_DP140_effect_136.csv")
    P = pd.read_csv(f"{LB1}/g19_gandal_gene_table.tsv", sep="\t"); P["loss_sign"] = P.loss_sign.astype(int)
    ck.eq("PB gene table rows", len(P), NC["pb"], src="LB1/g19_gandal_gene_table.tsv")
    p50 = pb50().set_index("gene")
    ck.eq("50 gene table = the 50 genes with their directions", (sorted(P.gene), P.set_index("gene").loc[p50.index, "direction"].tolist()), (sorted(p50.index), p50.direction.tolist()), src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    g50 = set(P.gene); g136 = set(G.gene)
    ck.eq("genes in both sets = intersection of the signature and the PB set", len(g50 & g136), len(set(cellwise136().gene) & set(pb50().gene)), src="F3_v5_DP140_effect_136.csv; 01_DESeq2_PB_mdx23_vs_mdx52.csv")
    ck.series("in_cellwise136 flag of the 50-gene table", P[drsets_col(P, "in_cellwise136")].astype(bool).values, np.array([g in g136 for g in P.gene]), src="LB1/g19_gandal_gene_table.tsv")
    for gs, tab, name in [("136 cell-wise genes", G, "136"), ("50 pseudo-bulk genes", P, "50")]:
        for dis in ["ASD", "SCZ", "BD"]:
            col = f"{dis}.beta_log2FC"
            for sub, m in [("All genes of the set", np.ones(len(tab), bool)), ("Lower in mdx52", (tab.loss_sign == -1).values), ("Higher in mdx52", (tab.loss_sign == 1).values)]:
                v = tab[m]; v = v[v[col].notna() & (v[col] != 0)]
                n_ = len(v); k_ = int((np.sign(v[col]) == v.loss_sign).sum())
                row = df[(df["Gene set"] == gs) & (df.Subset == sub) & (df.Disorder == DIS[dis])].iloc[0]
                ck.eq(f"{name} {sub} {dis}: n and concordant recomputed from the gene table", (n_, k_), (int(row["Genes with a nonzero cortical estimate (n)"]), int(row["Concordant genes (n)"])), src="recomputed from the gene table")
            # SFARI subset
            v = tab[tab.is_sfari.astype(bool)]; v = v[v[col].notna() & (v[col] != 0)]
            row = df[(df["Gene set"] == gs) & (df.Subset == "SFARI genes") & (df.Disorder == DIS[dis])].iloc[0]
            ck.eq(f"{name} SFARI {dis}: n and concordant recomputed from the gene table", (len(v), int((np.sign(v[col]) == v.loss_sign).sum())), (int(row["Genes with a nonzero cortical estimate (n)"]), int(row["Concordant genes (n)"])), src="recomputed from the gene table")
    # build with explicit column access (itertuples renames dotted columns)
    rows = []
    for gs, tab in [("136 cell-wise genes", G), ("50 pseudo-bulk genes", P)]:
        other = g50 if gs.startswith("136") else g136
        sym_col = "human_symbol"
        for _, r in tab.iterrows():
            def fv(c):
                v = r[c]
                return None if pd.isna(v) else float(v)
            sym = r[sym_col]
            rows.append({"Gene set": gs, "Gene": r.gene, "Direction in mdx52": "Lower" if r.loss_sign == -1 else "Higher", "Also in the other gene set": yn(r.gene in other),
                         "Human ortholog symbol (MGI one-to-one)": sym if isinstance(sym, str) and sym else None, "Join route to the cortical table": r.join_route, "SFARI gene": yn(bool(r.is_sfari)),
                         "ASD log2FC": fv("ASD.beta_log2FC"), "Schizophrenia log2FC": fv("SCZ.beta_log2FC"), "Bipolar disorder log2FC": fv("BD.beta_log2FC")})
    gd = pd.DataFrame(rows)
    ck.eq("gene rows = signature + PB set", len(gd), NC["cw"] + NC["pb"], src="gandal_gene_table.tsv; LB1/g19_gandal_gene_table.tsv")
    ck.eq("136 join routes (from the gene table)", gd[gd["Gene set"] == "136 cell-wise genes"]["Join route to the cortical table"].value_counts().to_dict(), G.join_route.value_counts().to_dict(), src="gandal_gene_table.tsv")
    # the 50-gene rows for genes also in the 136 agree in the betas of the 136 table (same join)
    gg = gd.set_index(["Gene set", "Gene"])
    both = sorted(g50 & g136); bad = 0
    for g in both:
        for c in ["ASD log2FC", "Schizophrenia log2FC", "Bipolar disorder log2FC"]:
            a_ = gg.loc[("136 cell-wise genes", g), c]; b_ = gg.loc[("50 pseudo-bulk genes", g), c]
            ok = (a_ is None and b_ is None) or (a_ is not None and b_ is not None and abs(a_ - b_) < 1e-12) or (pd.isna(a_) and pd.isna(b_))
            bad += 0 if ok else 1
    ck.eq("genes in both sets have identical cortical estimates in the two tables", bad, 0, src="gandal_gene_table.tsv vs LB1/g19_gandal_gene_table.tsv")
    ck.series("beta columns of the 136 rows vs the 2026-09-24 table", [x for x in gd[gd["Gene set"] == "136 cell-wise genes"]["ASD log2FC"]], [None if pd.isna(v) else float(v) for v in G["ASD.beta_log2FC"]], tol=1e-12, src="gandal_gene_table.tsv")
    ck.series("beta columns of the 50 rows vs g19 table", [x for x in gd[gd["Gene set"] == "50 pseudo-bulk genes"]["ASD log2FC"]], [None if pd.isna(v) else float(v) for v in P["ASD.beta_log2FC"]], tol=1e-12, src="LB1/g19_gandal_gene_table.tsv")
    note(16, sheet="Cross-disorder concordance", rows=len(df)); note(16, sheet="Concordance by gene", rows=len(gd))
    tcols = [("Gene set", "The 136 cell-wise genes (primary mdx23 vs mdx52 comparison) or the 50 pseudo-bulk genes (padj < 0.05, mdx23 vs mdx52)"),
             ("Subset", "All genes of the set; the genes lower or higher in mdx52 than in mdx23; or the genes of the set in SFARI Gene"),
             ("Disorder", "Autism spectrum disorder (ASD), schizophrenia or bipolar disorder: the cortical case-control meta-analysis of Gandal et al. 2018 (microarray)"),
             ("Genes in the subset (n)", "Genes of the subset"),
             ("Genes with a nonzero cortical estimate (n)", "Genes of the subset whose MGI one-to-one human ortholog was found in the cortical table (Ensembl ID, else Entrez ID, else approved or previous symbol) with a nonzero log2 fold change in the disorder"),
             ("Concordant genes (n)", "Genes whose disorder log2 fold change has the sign of the loss-of-Dp140 direction (lower in mdx52 with a negative disorder estimate, higher in mdx52 with a positive one)"),
             ("Concordant (%)", "Concordant genes / genes with a nonzero estimate x 100"),
             ("Expected concordant (%), fixed margins", "Concordance expected if the signs were independent, from the two sign margins of the 2 x 2 table (lower or higher in mdx52 by negative or positive in the disorder), x 100"),
             ("Binomial p", "Two-sided exact binomial p of the concordant count against 0.5"),
             ("Fisher exact p", "Two-sided Fisher exact p on the 2 x 2 sign table"),
             ("Median |log2FC| in disorder cortex", "Median absolute log2 fold change in the disorder cortex over the genes with a nonzero estimate"),
             ("BH q (six full-set and SFARI tests)", "Benjamini-Hochberg q of the binomial p over the six tests (all genes and SFARI subset by three disorders) of the gene set; empty for the Lower and Higher subsets")]
    tnf = {"Concordant (%)": "0.0", "Expected concordant (%), fixed margins": "0.0", "Binomial p": "0.00E+00", "Fisher exact p": "0.0000", "Median |log2FC| in disorder cortex": "0.000", "BH q (six full-set and SFARI tests)": "0.0000"}
    s1 = dict(name="Cross-disorder concordance", df=_obj(df[[c for c, _ in tcols]]), columns=tcols, numfmt=tnf, widths={"Gene set": 22, "Subset": 22, "Disorder": 18},
              sources=[f"{LB1}/g19_gandal_tests.tsv", f"{LB1}/g19_gandal_gene_table.tsv", f"{MGI}/results/gandal_tests.tsv", f"{MGI}/results/gandal_gene_table.tsv", f"{LB1}/analysis_g19_gandal_pb50.py", f"{V4}/sd4_f.py"],
              description="Directional concordance of the 136 cell-wise genes and the 50 pseudo-bulk genes with the cortical expression changes in ASD, schizophrenia and bipolar disorder (Gandal et al. 2018): concordant counts, binomial and Fisher tests, by subset (all genes, lower in mdx52, higher in mdx52, SFARI genes).",
              unit="Gene (each test counts genes of a set; mouse genes are mapped to human by MGI one-to-one orthology)",
              tests=["Two-sided exact binomial test of the concordant count against 0.5", "Fisher exact test on the 2 x 2 sign table", "Benjamini-Hochberg over the six full-set and SFARI tests of each gene set"],
              notes=["The 136 rows are those of the strict-orthology concordance analysis rerun on the doublet-rerun data (folder 2026-09-24_mgi_strict_orthology of the mirror; strict MGI one-to-one orthology, hybrid join); the recomputation for this table gives identical counts and p values.",
                     "The 136 genes were selected in the nuclei of the mdx23 and mdx52 animals; the concordance tests are on the sign of an external cortical dataset and do not use those nuclei.",
                     "Genes without a one-to-one human ortholog or without a cortical estimate are not counted (see the count of genes with a nonzero estimate)."])
    gcols = [("Gene set", f"The 136 cell-wise genes or the 50 pseudo-bulk genes; {len(both)} genes are in both"),
             ("Gene", "Mouse gene symbol"),
             ("Direction in mdx52", "Lower or Higher in mdx52 than in mdx23"),
             ("Also in the other gene set", "Yes if the gene is in both the 136 and the 50"),
             ("Human ortholog symbol (MGI one-to-one)", "Human symbol of the MGI one-to-one ortholog that was joined to the cortical table; empty if none was joined"),
             ("Join route to the cortical table", "ensembl, entrez or symbol (route of the successful join); unmatched or no strict ortholog otherwise"),
             ("SFARI gene", "Yes if the human ortholog is in SFARI Gene"),
             ("ASD log2FC", "Log2 fold change in the ASD cortex (Gandal et al. 2018); empty if unavailable"),
             ("Schizophrenia log2FC", "Log2 fold change in the schizophrenia cortex; empty if unavailable"),
             ("Bipolar disorder log2FC", "Log2 fold change in the bipolar disorder cortex; empty if unavailable")]
    gnf = {"ASD log2FC": "0.000", "Schizophrenia log2FC": "0.000", "Bipolar disorder log2FC": "0.000"}
    s2 = dict(name="Concordance by gene", df=_obj(gd[[c for c, _ in gcols]]), columns=gcols, numfmt=gnf, widths={"Gene set": 22, "Human ortholog symbol (MGI one-to-one)": 22, "Join route to the cortical table": 24},
              sources=s1["sources"],
              description="The gene-level rows behind the concordance counts: for each gene of the 136 and of the 50, the direction in mdx52, the joined human ortholog, and the ASD, schizophrenia and bipolar disorder cortical log2 fold changes.",
              unit="Gene", tests=["No test; input of the concordance counts"],
              notes=["The concordance counts of the previous sheet are recomputed from these rows."])
    return [s1, s2]


# ----------------------------------------------------------------------------------------------------------
def annotate(MAN):
    """Attach the part-F additions to the manifest entries of keys 5, 6 and 16."""
    for e in MAN["files"]:
        if e["key"] in EXTRA:
            e["v4_extra_additions"] = EXTRA[e["key"]]
