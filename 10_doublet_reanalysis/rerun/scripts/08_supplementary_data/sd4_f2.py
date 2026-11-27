"""Supplementary Data v4, part F2: the polygenic analyses over three GWAS (author decisions F2 and A-a, 2026-10-06).

  key 7 : rebuilt in v4 (until 2026-10-06 a byte-identical copy of the v3 file, ASD only). One sheet per GWAS (ASD,
          Schizophrenia, Bipolar disorder) with the 20 cell types and the columns of the v3 sheet, a sheet with the class test
          and the depth correlation per GWAS, and the ASD result with the extended MHC region included as a sensitivity sheet
          (equal, cell by cell, to the v3 sheet "scDRS and depth").
  key 11: rebuilt from the v3 workbook (until 2026-10-06 a copy): the ASD GWAS row rewritten in the form of the two rows added
          for the PGC files of schizophrenia (European ancestry) and bipolar disorder; the other 15 rows are the v3 cells.
  key 12: the rows "MAGMA competitive gene-set test" and "scDRS" rewritten for three GWAS, the MHC exclusion and the three
          controls of the 136-gene test (row12(), called from sd4_e.build12).

Inputs: f2_inputs.py (paths of Analysis/2026-10-05_scdrs_scz_bd/f2_sources.json). With F2_SCZ_DRY=1 the schizophrenia values
come from the multi-ancestry primary run; the titles, a README note, the cells that hold such values and the manifest fields
(dry_run_SCZ) say so. Every written number is read from, or recomputed from, a primary table and asserted; the comparisons with
RESULTS.md and the analysis summaries (compare_*.tsv, depth_by_trait.tsv, empirical_p.tsv) are asserted where they exist.
"""
# --- stage-3 B1 copy (2026-10-22) of Manuscript/Reviews/nc_rebuild_2026-09-28/v4/sd4_f2.py: mouse-dependent inputs from the mirror of $DR_VARIANT (rerun/dr_paths.tsv,
# rerun/lib/drpaths.py guard), counts from the mirror, outputs to candidate/supplementary_data_v4/ (drsupp.py); edits in SUPP_EDITS.tsv ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.dirname(_o.path.abspath(__file__)))
import drsupp; DR, DS = drsupp.setup()
# --- end of preamble ---
from sd4_common import *
import re, itertools, hashlib
from scipy import stats
from statsmodels.stats.multitest import multipletests
import f2_inputs as F

S_UMI = f"{A}/2026-09-15_pt_ct_markers/results/median_umi_by_celltype.csv"
S_N = f"{A}/2026-09-15_pt_ct_markers/results/marker_detection_by_celltype.csv"
S_SC = f"{A}/2026-09-28_r4_unverifiable/data/scdrs_contrib_depth.tsv"
S_FILT = f"{A}/2026-09-28_r4_unverifiable/scdrs_contrib_depth.py"
S_L14 = f"{NR}/lookup/L14_scdrs_supp_data7.tsv"
S_CMP = f"{F.AN}/results_noMHC/compare_celltype.tsv"
S_CMPS = f"{F.AN}/results_noMHC/compare_summary.tsv"
S_RES = f"{F.AN}/RESULTS.md"
S_README = f"{F.AN}/README.md"
S_RUN1 = f"{F.AN}/scripts/run_scdrs_scz_bd.sh"
S_RUNE = f"{F.AN}/scripts/run_scdrs_scz_eur.sh"
S_PREP = f"{F.AN}/scripts/prepare_pgc_vcf_tsv.py"
S_CTRLB = f"{F.AN}/scripts/build_magma_control_sets.py"
S_B1 = f"{A}/2026-09-24_mgi_strict_orthology/audit/results/remote_provenance/02_B1_README.md"
EXTRA = {}
RESTXT = open(S_RES, encoding="utf8").read()
MINUS = "−"
PN_CLASS = "excitatory projection neuron"


def _obj(df):
    df = df.astype(object)
    return df.where(df.notna(), None)


def dry_title(t):
    return ("[DRY RUN] " + t) if F.DRY else t


def mark(s, dry):
    """Text of a cell that holds a dry-run value."""
    return s + " [DRY RUN value: schizophrenia from the multi-ancestry primary file]" if dry else s


def pfmt(p):
    """p in the style of the Parameters sheet (two significant digits; e notation below 0.001)."""
    p = float(p)
    if p < 1e-3:
        m_, e_ = f"{p:.1e}".split("e")
        return f"{m_}e{int(e_)}"
    return f"{p:.2g}" if p < 0.01 else f"{p:.3g}"


def md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


# ----------------------------------------------------------------------------------------------------------
# depth tables (trait-independent) and one scDRS run
# ----------------------------------------------------------------------------------------------------------
def depth_tables(ck):
    umi = pd.read_csv(S_UMI).set_index("cell_type").median_umi.astype(float)
    nall = pd.read_csv(S_N).set_index("cell_type").n_cells.astype(int)
    scn, umis = {}, {}
    lines = [l for l in open(S_SC).read().splitlines() if l and not l.startswith("#")]
    hdr = lines[0].split("\t")
    for l in lines[1:]:
        f = l.split("\t")
        if f[0] == "animal":
            break
        d = dict(zip(hdr, f)); scn[d["cell_type"]] = int(d["n"]); umis[d["cell_type"]] = float(d["umi_median"])
    ftxt = open(S_FILT).read()
    min_genes = int(re.search(r"keepc = ngc >= (\d+)", ftxt).group(1)); min_cells = int(re.search(r"keepg = ncell >= (\d+)", ftxt).group(1))
    ck.eq("scDRS nucleus filter (genes per nucleus)", min_genes, 250, src="r4_unverifiable/scdrs_contrib_depth.py")
    ck.eq("scDRS gene filter (nuclei per gene)", min_cells, 50, src="r4_unverifiable/scdrs_contrib_depth.py")
    ck.eq("nuclei in the object", int(nall.sum()), 83364, src="marker_detection_by_celltype.csv")
    ck.eq("scored nuclei in the depth table", int(sum(scn.values())), 79314, src="scdrs_contrib_depth.tsv")
    ck.eq("cell types of the three depth tables", (sorted(umi.index) == sorted(nall.index) == sorted(scn)), True, src="depth tables")
    return dict(umi=umi, nall=nall, scn=pd.Series(scn), umis=pd.Series(umis), min_genes=min_genes, min_cells=min_cells)


def exact_mw_greater(a, b):
    """One-sided exact p (a greater) of the Mann–Whitney test by enumerating every split of the pooled ranks (no ties)."""
    x = np.concatenate([a, b]); assert len(set(x)) == len(x), "ties"
    r = stats.rankdata(x); n1 = len(a); obs = r[:n1].sum()
    tot = cnt = 0
    for c in itertools.combinations(range(len(x)), n1):
        tot += 1; cnt += r[list(c)].sum() >= obs - 1e-9
    return cnt / tot


def run(ck, tag, group_path, D, n_scored_genes, n_cell_summary):
    """One scDRS run: the 20-row frame (v3 columns) and its statistics, with the checks that recompute q and the class test."""
    g = pd.read_csv(group_path, sep="\t").set_index("group")
    cts = sorted(g.index)
    ck.eq(f"{tag}: 20 cell types equal the depth tables", cts, sorted(D["umi"].index), src=os.path.basename(group_path))
    ck.series(f"{tag}: nuclei scored per type equal the scored-nuclei depth table", g.n_cell.astype(int)[cts].values, D["scn"][cts].values, src="scdrs_contrib_depth.tsv")
    ck.eq(f"{tag}: nuclei scored = compute summary n_cell", (int(g.n_cell.sum()), n_cell_summary), (79314, 79314), src="scDRS compute summary")
    ck.eq(f"{tag}: control gene sets", set(g.n_ctrl.astype(int)), {10000}, src=os.path.basename(group_path))
    z = g.assoc_mcz.astype(float); p = g.assoc_mcp.astype(float)
    q = pd.Series(bh(p[cts].values), index=cts)
    ck.series(f"{tag}: BH q (sd4_common.bh) equals statsmodels fdr_bh", q[cts].values, multipletests(p[cts].values, method="fdr_bh")[1], tol=1e-12, src="recomputed from the group table")
    rank = z.rank(ascending=False, method="first").astype(int)
    pn = [c for c in cts if c.startswith("PN_")]; ot = [c for c in cts if c not in pn]
    ck.eq(f"{tag}: six projection-neuron types", len(pn), 6, src=os.path.basename(group_path))
    umi, umis = D["umi"], D["umis"]
    drank = umi.rank(ascending=False, method="first").astype(int); drank_s = umis.rank(ascending=False, method="first").astype(int)
    part = {c: min(ot, key=lambda o: (abs(umi[o] - umi[c]), o)) for c in pn}
    part_s = {c: min(ot, key=lambda o: (abs(umis[o] - umis[c]), o)) for c in pn}
    rho, prho = stats.spearmanr(umi[cts], z[cts]); rho_s, prho_s = stats.spearmanr(umis[cts], z[cts])
    mw = stats.mannwhitneyu(z[pn], z[ot], alternative="greater")
    u_count = sum((a > b) + 0.5 * (a == b) for a in z[pn] for b in z[ot])
    ck.eq(f"{tag}: Mann–Whitney U = pairs with the projection type above", float(mw.statistic), float(u_count), src="recomputed from the group table")
    ck.eq(f"{tag}: one-sided p (scipy) = exact enumeration of the 38,760 splits", float(mw.pvalue), exact_mw_greater(z[pn].values, z[ot].values), tol=1e-12, src="recomputed from the group table")
    above = sum(z[c] > z[part[c]] for c in pn); above_s = sum(z[c] > z[part_s[c]] for c in pn)
    cls = lambda c: PN_CLASS if c in pn else ("interneuron" if c.startswith("IN_") else "non-neuronal")
    rows = []
    for c in sorted(cts, key=lambda c: rank[c]):
        pc, ps = part.get(c), part_s.get(c)
        rows.append({
            "Cell type": c, "Class": cls(c),
            "Nuclei in the dataset (n)": int(D["nall"][c]), "Nuclei scored by scDRS (n)": int(g.n_cell[c]),
            "Median UMI count per nucleus, all nuclei": float(umi[c]), "Rank by median UMI count, all nuclei": int(drank[c]),
            "Median UMI count per nucleus, scored nuclei": float(umis[c]), "Rank by median UMI count, scored nuclei": int(drank_s[c]),
            "scDRS score (Monte Carlo z)": float(z[c]), "Monte Carlo p": float(p[c]),
            "Benjamini–Hochberg q across the 20 cell types": float(q[c]), "Rank by score": int(rank[c]),
            "Nearest-depth non-projection type (all-nuclei medians)": pc or "",
            "Median UMI count of that type, all nuclei": float(umi[pc]) if pc else np.nan,
            "scDRS score of that type": float(z[pc]) if pc else np.nan,
            "Projection type scores above that type": (bool(z[c] > z[pc])) if pc else None,
            "Nearest-depth non-projection type (scored-nuclei medians)": ps or "",
        })
    st = dict(z=z, p=p, q=q, rank=rank, pn=pn, ot=ot, mean_pn=float(z[pn].mean()), mean_ot=float(z[ot].mean()), U=float(mw.statistic), p_mw=float(mw.pvalue),
              rho=float(rho), prho=float(prho), rho_s=float(rho_s), prho_s=float(prho_s), above=int(above), above_s=int(above_s),
              n_q05=int((q < 0.05).sum()), min_q=float(q.min()), top=str(z.idxmax()), top_z=float(z.max()), htr2c_rank=int(rank["PN_L6_Htr2c"]),
              n_genes=n_scored_genes, umi_min=float(umi.min()), umi_max=float(umi.max()), umis_min=float(umis.min()), umis_max=float(umis.max()),
              drank=drank)
    return pd.DataFrame(rows), st


def cross_check_summaries(ck, tag, st, trait_key, mhc, class_file, group_path, results_md=True):
    """Compare a run with the analysis summaries: class_level_test (printed line), compare_*.tsv and depth_by_trait.tsv."""
    m1, m2, u, ptxt = F.class_line(class_file, group_path)
    ck.eq(f"{tag}: class test means, U and p as printed by analysis_class_level_test.py", (round(st["mean_pn"], 3), round(st["mean_ot"], 3), int(st["U"]), f"{st['p_mw']:.2g}"),
          (m1, m2, u, ptxt), src=os.path.relpath(class_file, A))
    dep = pd.read_csv(F.DEPTH_TSV, sep="\t")
    r = dep[(dep.trait == trait_key) & (dep.MHC == mhc)]
    ck.eq(f"{tag}: a row of depth_by_trait.tsv ({trait_key}, {mhc})", len(r), 1, src="results_noMHC/depth_by_trait.tsv (run analysis_depth_by_trait.py after the European run)")
    r = r.iloc[0]
    ck.eq(f"{tag}: Spearman rho, p and projection types above the depth partner", (float(f"{st['rho']:.4g}"), float(f"{st['prho']:.4g}"), f"{st['above']}/6"),
          (float(r.spearman_rho_umi_vs_mcz), float(r.p), r.PN_above_depth_partner), src="results_noMHC/depth_by_trait.tsv")
    ck.eq(f"{tag}: PN_L6_IT Monte Carlo p and q", (float(f"{st['p']['PN_L6_IT']:.4g}"), float(f"{st['q']['PN_L6_IT']:.4g}")), (float(r.PN_L6_IT_mc_p), float(r.PN_L6_IT_q)), src="results_noMHC/depth_by_trait.tsv")
    ct = pd.read_csv(S_CMP, sep="\t"); ct = ct[(ct.trait == trait_key) & (ct.MHC == mhc)].set_index("cell_type")
    if len(ct):
        cts = sorted(ct.index)
        ck.series(f"{tag}: Monte Carlo z, p, q and rank against compare_celltype.tsv",
                  [float(f"{v:.4g}") for v in st["z"][cts]] + [float(f"{v:.4g}") for v in st["p"][cts]] + [float(f"{v:.4g}") for v in st["q"][cts]] + [int(v) for v in st["rank"][cts]],
                  list(ct.mc_z[cts]) + list(ct.mc_p[cts]) + list(ct.q[cts]) + list(ct["rank"][cts]), src="results_noMHC/compare_celltype.tsv")
        cs = pd.read_csv(S_CMPS, sep="\t"); cs = cs[(cs.trait == trait_key) & (cs.MHC == mhc)].iloc[0]
        ck.eq(f"{tag}: class test against compare_summary.tsv", (float(f"{st['mean_pn']:.4g}"), float(f"{st['mean_ot']:.4g}"), st["U"], float(f"{st['p_mw']:.4g}"), float(f"{st['min_q']:.4g}")),
              (float(cs.class_PN_mean_z), float(cs.class_other_mean_z), float(cs.class_U), float(cs.class_p), float(cs.min_q)), src="results_noMHC/compare_summary.tsv")
    if results_md:
        s = f"{st['rho']:.2f}（{st['prho']:.2g}）".replace("-", MINUS)
        ck.eq(f"{tag}: Spearman rho (p) as written in RESULTS.md", s in RESTXT, True, src="RESULTS.md depth table")


def mhc_counts(ck, T):
    """Genes of each GWAS gene analysis in chr6:25-34 Mb (NCBI37 START), i.e. the genes removed before the top 500 were taken."""
    out = {}
    for t in F.TRAITS:
        go = pd.read_csv(T[t]["genes_out"], sep=r"\s+", dtype={"GENE": str})
        mp = json.load(open(T[t]["mapping"]))
        n = int(((go.CHR.astype(str) == "6") & (go.START >= 25_000_000) & (go.START <= 34_000_000)).sum())
        ck.eq(f"{t}: gene analysis minus the region genes = genes entering the mapping", len(go) - n, mp["magma_to_mouse"]["magma_genes"], src=os.path.basename(T[t]["mapping"]))
        out[t] = n
    return out


def mhc_phrase(nm, short=False):
    v = [nm[t] for t in F.TRAITS]
    if len(set(v)) == 1:
        return f"{v[0]} genes" if short else f"the {v[0]} genes of the extended MHC region (chr6:25–34 Mb, NCBI37)"
    s = f"{v[0]}, {v[1]} and {v[2]} genes in the ASD, schizophrenia and bipolar disorder gene analyses"
    return s if short else f"the genes of the extended MHC region (chr6:25–34 Mb, NCBI37; {s})"


# ----------------------------------------------------------------------------------------------------------
# key 7
# ----------------------------------------------------------------------------------------------------------
COLS7 = [
    ("Cell type", "Cell type of the mouse mPFC sci-RNA-seq3 data (Supplementary Data 3)."),
    ("Class", "Excitatory projection neuron (the six PN_* types), interneuron (IN_*), or non-neuronal."),
    ("Nuclei in the dataset (n)", "Nuclei of the cell type in the annotated Seurat object (83,364 nuclei in total)."),
    ("Nuclei scored by scDRS (n)", "Nuclei of the cell type that passed the scDRS cell filter (at least 250 detected genes) and were scored (79,314 in total)."),
    ("Median UMI count per nucleus, all nuclei", "Median of the UMI count per nucleus (Seurat nCount_RNA) over all nuclei of the cell type in the Seurat object. The nearest-depth pairing uses this column."),
    ("Rank by median UMI count, all nuclei", "Rank among the 20 cell types, 1 = deepest."),
    ("Median UMI count per nucleus, scored nuclei", "Median of the raw count sum per nucleus over the nuclei scored by scDRS (sensitivity; a different set of nuclei from the previous column)."),
    ("Rank by median UMI count, scored nuclei", "Rank among the 20 cell types by the scored-nuclei median, 1 = deepest."),
    ("scDRS score (Monte Carlo z)", "scDRS group-analysis association statistic (assoc_mcz): Monte Carlo z of the cell-type mean score against the 10,000 control gene sets, for the disease gene set of the GWAS named in the sheet description."),
    ("Monte Carlo p", "scDRS Monte Carlo p of the cell-type association (assoc_mcp)."),
    ("Benjamini–Hochberg q across the 20 cell types", "Benjamini–Hochberg adjustment of the Monte Carlo p over the 20 cell types, within the GWAS of the sheet."),
    ("Rank by score", "Rank among the 20 cell types by the Monte Carlo z, 1 = highest."),
    ("Nearest-depth non-projection type (all-nuclei medians)", "For the six projection-neuron types only: the non-projection type whose all-nuclei median UMI count is closest."),
    ("Median UMI count of that type, all nuclei", "All-nuclei median UMI count of the nearest-depth type."),
    ("scDRS score of that type", "Monte Carlo z of the nearest-depth type, for the same GWAS."),
    ("Projection type scores above that type", "yes if the projection-neuron type has the higher Monte Carlo z."),
    ("Nearest-depth non-projection type (scored-nuclei medians)", "The same pairing computed on the scored-nuclei medians (sensitivity)."),
]
COLS7T = [
    ("Disorder", "Disorder of the GWAS."),
    ("GWAS summary statistics", "Study and file of the GWAS summary statistics (Supplementary Data 11)."),
    ("Extended MHC region", "Excluded: the genes of chr6:25–34 Mb (NCBI37; {MHCN}) were removed from the MAGMA gene analysis before the top 500 genes were taken. Included: the earlier ASD run without this step (sensitivity)."),
    ("Sheet with the 20 cell types", "Sheet of this file that holds the per-cell-type values of the row."),
    ("Disease gene set genes scored (of 500)", "Genes of the top-500 disease gene set that pass the scDRS gene filter (detection in at least 50 nuclei) and are scored."),
    ("Cell types at Benjamini–Hochberg q<0.05 (n)", "Cell types with q<0.05 across the 20 cell types."),
    ("Smallest Benjamini–Hochberg q", "Smallest q of the 20 cell types."),
    ("Highest-scoring cell type", "Cell type with the largest Monte Carlo z."),
    ("Monte Carlo z of the highest-scoring type", "Its Monte Carlo z."),
    ("Rank of PN_L6_Htr2c by score (of 20)", "Rank of PN_L6_Htr2c among the 20 cell types by the Monte Carlo z, 1 = highest."),
    ("Mean Monte Carlo z, six projection-neuron types", "Mean Monte Carlo z of the six PN_* types."),
    ("Mean Monte Carlo z, other 14 types", "Mean Monte Carlo z of the other 14 types."),
    ("Mann–Whitney U", "U statistic of the six projection-neuron types against the other 14 (projection types first; maximum 84)."),
    ("One-sided Mann–Whitney p", "One-sided p (projection-neuron types greater), exact, with the cell type as the unit."),
    ("Spearman rho, score against all-nuclei depth", "Spearman rank correlation of the Monte Carlo z with the all-nuclei median UMI count across the 20 cell types."),
    ("Spearman p, all-nuclei depth", "Two-sided p of that correlation."),
    ("Spearman rho, score against scored-nuclei depth", "The same correlation with the scored-nuclei median UMI count."),
    ("Spearman p, scored-nuclei depth", "Two-sided p of that correlation."),
    ("Projection types above their nearest-depth type, all-nuclei medians (of 6)", "Projection-neuron types with a higher Monte Carlo z than their nearest-depth non-projection type (all-nuclei medians)."),
    ("Projection types above their nearest-depth type, scored-nuclei medians (of 6)", "The same count with the pairing on the scored-nuclei medians."),
]
NF7 = None   # number formats and widths of the v3 sheet, set in build7
SENS = "ASD with the MHC region"   # sensitivity sheet (no comma, so the name reads cleanly in a list of sheets)


def _cmp_v3(ck, df, v3df):
    """Every cell of the sensitivity sheet equals the v3 sheet 'scDRS and depth'."""
    ck.eq("sensitivity sheet: columns equal v3", list(df.columns), list(v3df.columns), src="v3 Supplementary_Data_7.xlsx")
    ck.eq("sensitivity sheet: rows equal v3", len(df), len(v3df), src="v3 Supplementary_Data_7.xlsx")
    norm = lambda v: None if (v is None or (isinstance(v, float) and math.isnan(v)) or v == "") else ("yes" if v is True else "no" if v is False else v)
    for c in df.columns:
        a = [norm(v) for v in df[c]]; b = [norm(v) for v in v3df[c]]
        a = [float(v) if isinstance(v, (int, float, np.integer, np.floating)) else v for v in a]
        b = [float(v) if isinstance(v, (int, float)) else v for v in b]
        num = all(isinstance(v, float) or v is None for v in a + b)
        # xlsx keeps 16 significant digits, so numbers are compared to 1e-12 (values below 2,300)
        ck.series(f"sensitivity sheet equals v3: {c}", a, b, tol=(1e-12 if num else 0.0), src="v3 Supplementary_Data_7.xlsx")


def build7():
    ck = Check("SD7")
    T = F.load(); miss = F.missing(T)
    assert not miss, f"F2 inputs missing (European run not finished? set F2_SCZ_DRY=1 for a layout test): {miss}"
    D = depth_tables(ck)
    NM = mhc_counts(ck, T)
    cols7t = [(c, d.replace("{MHCN}", mhc_phrase(NM, short=True))) for c, d in COLS7T]
    v3 = read_v3(7); v3s = v3["sheets"]["scDRS and depth"]
    runs = {}
    for t in F.TRAITS:
        ng, nc = F.scored_genes(T[t]["compute_summary"], T[t]["label"])
        df, st = run(ck, t, T[t]["group"], D, ng, nc)
        cross_check_summaries(ck, t, st, T[t]["depth_trait"], "without", T[t]["class_test"], T[t]["group"], results_md=(T[t]["label"] != "SCZEUR"))
        runs[t] = (df, st)
    # ASD with the MHC region included (sensitivity): the earlier run
    ng, nc = F.scored_genes(F.ASD_MHC["compute_summary"], "ASD")
    ck.eq("ASD with MHC: 438 of the 500 genes scored", ng, 438, src="2026-09-24 scdrs_compute_summary")
    dfm, stm = run(ck, "ASD with MHC", F.ASD_MHC["group"], D, ng, nc)
    cross_check_summaries(ck, "ASD with MHC", stm, "ASD", "with", F.ASD_MHC["class_test"], F.ASD_MHC["group"])
    _cmp_v3(ck, dfm, v3s["df"])
    l14 = pd.read_csv(S_L14, sep="\t").set_index("cell_type")
    for c in sorted(l14.index):
        ck.eq(f"L14 lookup {c} (z, q, depth rank, scored median)", (round(float(stm["z"][c]), 4), round(float(stm["q"][c]), 4), int(stm["drank"][c]), float(D["umis"][c])),
              (float(l14.scdrs_mc_z[c]), round(float(l14.bh_q[c]), 4), int(l14.depth_rank[c]), float(l14.median_umi_scored_nuclei[c])), src="lookup/L14_scdrs_supp_data7.tsv")
    # values stated in RESULTS.md (the run of the noMHC block; the European schizophrenia run is not yet in RESULTS.md)
    if T["SCZ"]["label"] != "SCZEUR":
        s = f"採点に使われた遺伝子は ASD {runs['ASD'][1]['n_genes']}、統合失調症 {runs['SCZ'][1]['n_genes']}、双極性障害 {runs['BD'][1]['n_genes']}"
    else:
        s = f"採点に使われた遺伝子は ASD {runs['ASD'][1]['n_genes']}、"
    ck.eq("genes scored as written in RESULTS.md", s in RESTXT, True, src="RESULTS.md")
    ck.eq("ASD noMHC class test p and BD noMHC class test p as in RESULTS.md (5.2×10⁻⁵, 0.33)", (f"{runs['ASD'][1]['p_mw']:.2g}", f"{runs['BD'][1]['p_mw']:.2g}"), ("5.2e-05", "0.33"), src="RESULTS.md MHC table")
    # the depth columns are the same in every sheet
    for t in F.TRAITS[1:]:
        ck.eq(f"{t}: depth columns equal the ASD sheet (by cell type)",
              runs[t][0].set_index("Cell type")[["Nuclei in the dataset (n)", "Nuclei scored by scDRS (n)", "Median UMI count per nucleus, all nuclei", "Median UMI count per nucleus, scored nuclei"]].sort_index().values.tolist(),
              runs["ASD"][0].set_index("Cell type")[["Nuclei in the dataset (n)", "Nuclei scored by scDRS (n)", "Median UMI count per nucleus, all nuclei", "Median UMI count per nucleus, scored nuclei"]].sort_index().values.tolist(), src="this file")
    nf = dict(v3s["numfmt"]); wd = dict(v3s["widths"])
    gw = {"ASD": "Grove et al. 2019, iPSYCH-PGC ASD 2017", "SCZ": "Trubetskoy et al. 2022, PGC3 schizophrenia, European ancestry", "BD": "Mullins et al. 2021, PGC3 bipolar disorder"}
    if T["SCZ"]["dry"]:
        gw["SCZ"] = "Trubetskoy et al. 2022, PGC3 schizophrenia, primary multi-ancestry file [DRY RUN]"
    sheets = []
    for t in F.TRAITS:
        df, st = runs[t]
        desc = (f"One row per cell type (20 rows): scDRS score of the {F.LONG[t].lower() if t != 'ASD' else 'ASD'} GWAS gene set ({gw[t]}; extended MHC region excluded; "
                f"{st['n_genes']} of the 500 genes scored), Monte Carlo p and q, sequencing depth on two sets of nuclei, and the nearest-depth non-projection type of each projection-neuron type.")
        if T[t]["dry"]:
            desc = F.DRY_TAG + ". " + desc
        sheets.append(dict(name=F.SHEET[t], df=_obj(df), columns=COLS7, numfmt=nf, widths=wd, description=desc,
                           unit="Cell type (20 cell types from the same 12 animals); scDRS scores nuclei and summarizes them per cell type.",
                           tests=["scDRS Monte Carlo test (10,000 control gene sets); Benjamini–Hochberg across the 20 cell types"],
                           sources=[T[t]["group"], T[t]["compute_summary"], T[t]["class_test"], S_UMI, S_N, S_SC, S_FILT, F.SRC_JSON],
                           notes=([F.DRY_TAG] if T[t]["dry"] else [])))
    rows = []
    for t, st, mhc, sh in [(t, runs[t][1], "Excluded", F.SHEET[t]) for t in F.TRAITS] + [("ASD", stm, "Included (sensitivity)", SENS)]:
        rows.append({"Disorder": F.LONG[t] if t != "ASD" else "ASD", "GWAS summary statistics": gw[t], "Extended MHC region": mhc, "Sheet with the 20 cell types": sh,
                     "Disease gene set genes scored (of 500)": st["n_genes"], "Cell types at Benjamini–Hochberg q<0.05 (n)": st["n_q05"], "Smallest Benjamini–Hochberg q": st["min_q"],
                     "Highest-scoring cell type": st["top"], "Monte Carlo z of the highest-scoring type": st["top_z"], "Rank of PN_L6_Htr2c by score (of 20)": st["htr2c_rank"],
                     "Mean Monte Carlo z, six projection-neuron types": st["mean_pn"], "Mean Monte Carlo z, other 14 types": st["mean_ot"],
                     "Mann–Whitney U": st["U"], "One-sided Mann–Whitney p": st["p_mw"],
                     "Spearman rho, score against all-nuclei depth": st["rho"], "Spearman p, all-nuclei depth": st["prho"],
                     "Spearman rho, score against scored-nuclei depth": st["rho_s"], "Spearman p, scored-nuclei depth": st["prho_s"],
                     "Projection types above their nearest-depth type, all-nuclei medians (of 6)": st["above"],
                     "Projection types above their nearest-depth type, scored-nuclei medians (of 6)": st["above_s"]})
    tdf = pd.DataFrame(rows)[[c for c, _ in cols7t]]
    # the tests sheet against the per-cell-type sheets
    for i, (t, st) in enumerate([(t, runs[t][1]) for t in F.TRAITS] + [("ASD", stm)]):
        sdf = runs[t][0] if i < 3 else dfm
        zz = sdf.set_index("Cell type")["scDRS score (Monte Carlo z)"]
        ck.eq(f"tests row {i + 1}: means and highest type recomputed from the cell-type sheet",
              (round(zz[[c for c in zz.index if c.startswith('PN_')]].mean(), 12), round(zz[[c for c in zz.index if not c.startswith('PN_')]].mean(), 12), zz.idxmax()),
              (round(tdf.iloc[i]["Mean Monte Carlo z, six projection-neuron types"], 12), round(tdf.iloc[i]["Mean Monte Carlo z, other 14 types"], 12), tdf.iloc[i]["Highest-scoring cell type"]), src="this file")
        ck.eq(f"tests row {i + 1}: projection types above their partner = the yes count of the cell-type sheet",
              int((sdf["Projection type scores above that type"] == True).sum()), int(tdf.iloc[i]["Projection types above their nearest-depth type, all-nuclei medians (of 6)"]), src="this file")
    nft = {"Smallest Benjamini–Hochberg q": "0.0000", "Monte Carlo z of the highest-scoring type": "0.000", "Mean Monte Carlo z, six projection-neuron types": "0.000",
           "Mean Monte Carlo z, other 14 types": "0.000", "Mann–Whitney U": "0", "One-sided Mann–Whitney p": "0.00E+00", "Spearman rho, score against all-nuclei depth": "0.000",
           "Spearman p, all-nuclei depth": "0.0000", "Spearman rho, score against scored-nuclei depth": "0.000", "Spearman p, scored-nuclei depth": "0.0000"}
    sheets.append(dict(name="Class and depth tests", df=_obj(tdf), columns=cols7t, numfmt=nft, widths={"GWAS summary statistics": 40, "Disorder": 18, "Extended MHC region": 18},
                       description="One row per GWAS run (four rows; the fourth is the ASD sensitivity run with the MHC region included): genes scored, cell types passing Benjamini–Hochberg, the one-sided Mann–Whitney test of the six projection-neuron types against the other 14, and the Spearman correlation of the score with sequencing depth.",
                       unit="Cell type (each test uses the 20 cell types of one GWAS run as the unit; one row per GWAS run)",
                       tests=["One-sided Mann–Whitney U test (exact), six projection-neuron types against the other 14", "Spearman rank correlation of the Monte Carlo z with the median UMI count (two-sided)"],
                       sources=[T[t]["group"] for t in F.TRAITS] + [F.ASD_MHC["group"], S_UMI, S_SC, F.DEPTH_TSV, S_CMPS] + [T[t]["class_test"] for t in F.TRAITS],
                       notes=([F.DRY_TAG] if F.DRY else [])))
    sheets.append(dict(name=SENS, df=_obj(dfm), columns=COLS7, numfmt=nf, widths=wd,
                       description=f"Sensitivity analysis. One row per cell type (20 rows): the ASD analysis with the extended MHC region included in the MAGMA gene analysis (the earlier run of the same pipeline; {stm['n_genes']} of the 500 genes scored).",
                       unit="Cell type (20 cell types from the same 12 animals)", tests=["scDRS Monte Carlo test (10,000 control gene sets); Benjamini–Hochberg across the 20 cell types"],
                       sources=[F.ASD_MHC["group"], F.ASD_MHC["compute_summary"], F.ASD_MHC["class_test"], S_UMI, S_N, S_SC, S_FILT, S_L14, f"{V3DIR}/Supplementary_Data_7.xlsx"],
                       notes=["Sensitivity analysis; the primary ASD result is in the sheet ASD."]))
    a, s_, b = runs["ASD"][1], runs["SCZ"][1], runs["BD"][1]
    title = dry_title("scDRS disease-relevance scores for three psychiatric GWAS and sequencing depth of the 20 mPFC cell types")
    notes = [
        f"GWAS: ASD (Grove et al. 2019), schizophrenia (PGC3, Trubetskoy et al. 2022, European-ancestry file) and bipolar disorder (PGC3, Mullins et al. 2021); files in Supplementary Data 11. For each GWAS {mhc_phrase(NM)} were removed from the MAGMA gene analysis, and the disease gene set is the top 500 of the remaining human genes by MAGMA z score mapped through MGI strict one-to-one orthologs; {a['n_genes']} (ASD), {s_['n_genes']} (schizophrenia) and {b['n_genes']} (bipolar disorder) of the 500 pass the scDRS gene filter (detection in at least {D['min_cells']} nuclei) and are scored.",
        f"Two sets of nuclei are used. The median UMI counts marked 'all nuclei' are taken over all {int(D['nall'].sum()):,} nuclei of the Seurat object, and the scDRS score is taken over the {int(D['scn'].sum()):,} nuclei that pass the scDRS filter (nuclei with at least {D['min_genes']} detected genes; genes detected in at least {D['min_cells']} nuclei). The columns marked 'scored nuclei' repeat the depth on the scored set. The depth columns are the same in every sheet.",
        f"Median sequencing depth ranges from {a['umi_min']:g} (Pericyte) to {a['umi_max']:,.0f} (PN_L23_IT) UMI per nucleus over all {int(D['nall'].sum()):,} nuclei, and from {a['umis_min']:.0f} to {a['umis_max']:,.0f} over the {int(D['scn'].sum()):,} scored nuclei.",
        "The sheet 'Class and depth tests' gives, per GWAS, the one-sided Mann–Whitney test of the six projection-neuron types against the other 14 and the Spearman correlation of the score with depth; the Benjamini–Hochberg q is computed within each GWAS over the 20 cell types.",
        f"The sheet '{SENS}' is a sensitivity analysis: ASD with the extended MHC region kept in the MAGMA gene analysis ({stm['n_genes']} of the 500 genes scored).",
    ]
    if F.DRY:
        notes.insert(0, F.DRY_TAG + ". The schizophrenia values of this build come from the PGC3 primary (multi-ancestry) file of the first run, for testing the layout only. Rebuild without F2_SCZ_DRY once the European-ancestry run has finished.")
    pts = [f"Title: {title} (five data sheets: ASD, Schizophrenia, Bipolar disorder, Class and depth tests, and {SENS}).",
           "Rows: one per cell type of the mouse mPFC sci-RNA-seq3 data (20 rows) in each GWAS sheet and in the sensitivity sheet, sorted by the scDRS score; one row per GWAS run (four rows) in Class and depth tests. The statistical unit is the cell type.",
           f"GWAS: ASD (Grove et al. 2019), schizophrenia (PGC3, European ancestry) and bipolar disorder (PGC3), each with the extended MHC region ({mhc_phrase(NM, short=True)}) removed before the top 500 genes were taken; the sensitivity sheet keeps the region for ASD.",
           f"Two sets of nuclei: median UMI count over all {int(D['nall'].sum()):,} nuclei of the Seurat object; scDRS score over the {int(D['scn'].sum()):,} nuclei passing the scDRS filter. Name both sets.",
           "Columns of the GWAS sheets: class, nuclei in the dataset and nuclei scored, median UMI count and its rank on each set of nuclei, scDRS Monte Carlo z, Monte Carlo p, Benjamini–Hochberg q across the 20 cell types, rank by score, and for the six projection-neuron types the nearest-depth non-projection type with its depth and score.",
           f"Tests: scDRS Monte Carlo test against 10,000 control gene sets (Benjamini–Hochberg across the 20 cell types within each GWAS); Spearman rank correlation of score with depth; one-sided Mann–Whitney U test of the six projection-neuron types against the other 14 (ASD p={a['p_mw']:.2g}, schizophrenia p={s_['p_mw']:.2g}, bipolar disorder p={b['p_mw']:.2g}).",
           "Related to Figure S15A, Figure S15B, and Figure S15C."]
    extra = dict(dry_run_SCZ=bool(F.DRY), scz_run_label=T["SCZ"]["label"], f2_inputs={t: {k: T[t][k] for k in ("group", "compute_summary", "class_test")} for t in F.TRAITS},
                 status_note="rebuilt in v4 on 2026-10-06 (three GWAS, extended MHC region excluded; ASD with the region included as a sensitivity sheet equal to the v3 sheet)")
    if F.DRY:
        extra["dry_run_note"] = F.DRY_TAG
    EXTRA[7] = dict(runs={t: dict(class_p=runs[t][1]["p_mw"], rho=runs[t][1]["rho"], prho=runs[t][1]["prho"], min_q=runs[t][1]["min_q"], genes_scored=runs[t][1]["n_genes"]) for t in F.TRAITS})
    finish(7, title, sheets,
           {"Cell type": "Cell type (20 cell types from the same 12 animals); scDRS scores nuclei and summarizes them per cell type. Each test of the sheet 'Class and depth tests' uses the 20 cell types of one GWAS run."},
           [("scDRS Monte Carlo test", "scdrs perform-downstream --group-analysis cell_type, 10,000 control gene sets, one run per GWAS; Benjamini–Hochberg across the 20 cell types within each GWAS."),
            ("Spearman rank correlation", "Score against median UMI count across the 20 cell types, per GWAS."),
            ("Mann–Whitney U test", "One-sided (projection-neuron types greater), exact, six projection-neuron types against the other 14, per GWAS.")],
           "scDRS, single-cell disease relevance score; UMI, unique molecular identifier; GWAS, genome-wide association study; ASD, autism spectrum disorder; PGC, Psychiatric Genomics Consortium; MHC, major histocompatibility complex; MAGMA, multi-marker analysis of genomic annotation; MGI, Mouse Genome Informatics; PN, projection neuron; IN, interneuron; IT, intratelencephalic; CT, corticothalamic; OPC, oligodendrocyte precursor cell; ODC, oligodendrocyte.",
           notes, ck, pts, extra=extra)


# ----------------------------------------------------------------------------------------------------------
# GWAS facts shared by keys 11 and 12
# ----------------------------------------------------------------------------------------------------------
def gwas_facts(ck):
    T = F.load()
    out = {}
    mhc = set(open(F.MHC_LIST).read().split())
    ck.eq("MHC list: 266 Entrez", len(mhc), F.N_MHC, src="results_noMHC/mhc_entrez_266.txt")
    for t in F.TRAITS:
        d = T[t]
        go = pd.read_csv(d["genes_out"], sep=r"\s+", dtype={"GENE": str})
        in_mhc = (go.CHR.astype(str) == "6") & (go.START >= 25_000_000) & (go.START <= 34_000_000)
        h1, s1, _ = F.read_gsa(d["magma_set"]); h2, s2, _ = F.read_gsa(d["magma_dirs"])
        n0, n1 = len(go), int(h1["TOTAL_GENES"])
        listed = set(go.GENE) & mhc
        ck.eq(f"{t}: genes removed by gene-exclude = listed genes present in the gene analysis = its genes in chr6:25–34 Mb", (n0 - n1, set(go.GENE[in_mhc])), (len(listed), listed), src=os.path.basename(d["genes_out"]))
        ck.eq(f"{t}: TOTAL_GENES equal in the 136 and arm runs", int(h2["TOTAL_GENES"]), n1, src="gsa.out headers")
        ck.eq(f"{t}: genes of the sets tested (134, 111, 23)", (int(s1.loc["DP140_loss_136", "NGENES"]), int(s2.loc["DP140_Down_113", "NGENES"]), int(s2.loc["DP140_Up_23", "NGENES"])), (134, 111, 23), src="gsa.out")
        logt = open(d["magma_set"].replace(".gsa.out", ".log")).read()
        ck.eq(f"{t}: MAGMA v1.10 with gene-exclude in the set analysis", ("MAGMA v1.10" in logt, "gene-exclude=" in logt), (True, True), src="MAGMA log of the 136-gene run")
        cond = h1.get("CONDITIONED_INTERNAL", "")
        per_n = "sample size" in cond
        ck.eq(f"{t}: per-gene sample size conditioned only where N is per variant", per_n, t != "ASD", src="gsa.out CONDITIONED_INTERNAL")
        if t == "ASD":
            ck.eq("ASD: constant N=46,350", h1.get("MEAN_SAMPLE_SIZE"), "46350", src="ASD gsa.out MEAN_SAMPLE_SIZE")
        hb, sb, _ = F.read_gsa(d["bg_expressed"]); hc, sc_, ex = F.read_gsa(d["cond_expressed"])
        lb = open(d["bg_expressed"].replace(".gsa.out", ".log")).read(); lc = open(d["cond_expressed"].replace(".gsa.out", ".log")).read()
        ck.eq(f"{t}: control flags (gene-include for the background; condition=EXPRESSED with gene-exclude)", ("gene-include=" in lb, "condition=EXPRESSED" in lc, "gene-exclude=" in lc), (True, True, True), src="control logs")
        ck.eq(f"{t}: conditional run has the full background", int(hc["TOTAL_GENES"]), n1, src="condExpressed gsa.out")
        rnd136 = F.read_gsa(d["random_136"])[1]; rnd113 = F.read_gsa(d["random_113"])[1]
        ck.eq(f"{t}: 1,000 random sets of each size", (len(rnd136), len(rnd113)), (1000, 1000), src="random gsa.out")
        ck.eq(f"{t}: random-set runs have the background of the 136-gene run", (int(F.read_gsa(d["random_136"])[0]["TOTAL_GENES"]), int(F.read_gsa(d["random_113"])[0]["TOTAL_GENES"])), (n1, n1), src="random gsa.out")
        mp = json.load(open(d["mapping"]))
        ck.eq(f"{t}: mapping summary has the post-exclusion gene count", mp["magma_to_mouse"]["magma_genes"], n1, src=os.path.basename(d["mapping"]))
        ng, _ = F.scored_genes(d["compute_summary"], d["label"])
        out[t] = dict(n0=n0, n1=n1, n_mhc=int(in_mhc.sum()), bg_genes=int(hb["TOTAL_GENES"]), set136=s1, dirs=s2, bg=sb, cond=sc_, expressed=ex, rnd136=rnd136, rnd113=rnd113,
                      mapped=mp["magma_to_mouse"]["mapped_strict_entrez"], max_p=mp["top_set"]["after_mapping"]["max_P"], rank_last=mp["top_set"]["after_mapping"]["human_rank_of_last"],
                      genes_scored=ng, dry=d["dry"], label=d["label"], per_n=per_n, d=d)
    cb = json.load(open(F.CTRL_SUMMARY))
    ck.eq("control universe: 7,647 = 7,687 - 40; 7,336 with an Entrez; random sets of 136 and 113", (cb["universe"], cb["excluded_by_entrez_list"], cb["universe_with_strict_entrez"], cb["random_136_size"], cb["random_113_size"], sum(cb["random_136_bins"].values()), sum(cb["random_113_bins"].values())),
          (7647, 40, 7336, 136, 113, 136, 113), src="ctrl_noMHC/control_build_summary.json")
    ck.eq("control universe 7,687 + exclusion list", (cb["universe"] + cb["excluded_by_entrez_list"], os.path.basename(cb["exclude_list"])), (7687, "mhc_entrez_266.txt"), src="ctrl_noMHC/control_build_summary.json")
    ck.eq("expressed_entrez.txt: 7,336 lines", len(open(f"{F.AN}/ctrl_noMHC/expressed_entrez.txt").read().split()), 7336, src="ctrl_noMHC/expressed_entrez.txt")
    bt = open(S_CTRLB).read()
    ck.eq("control sets: 20 detection bins, seed 20261005, 1,000 sets", ("qcut(U.det.rank(method=\"first\"), 20" in bt, "default_rng(20261005)" in bt, "range(1, 1001)" in bt), (True, True, True), src="scripts/build_magma_control_sets.py")
    out["_ctrl"] = cb
    return out


def empirical(G, t):
    """k (random sets with P at or below the observed P) and (k + 1)/(n + 1); checked against empirical_p.tsv where it has the row."""
    obs = float(G[t]["set136"].loc["DP140_loss_136", "P"]); r = G[t]["rnd136"]
    k = int((r.P <= obs).sum()); return obs, k, (k + 1) / (len(r) + 1)


# ----------------------------------------------------------------------------------------------------------
# key 11
# ----------------------------------------------------------------------------------------------------------
ASD_OLD = ("ASD genome-wide association summary statistics", "grove2019", "iPSYCH-PGC ASD 2017", "N=46,350",
           "MAGMA gene locations NCBI37.3 (18,349 genes); 1000 Genomes European reference panel (g1000_eur)")
FIG_SCZ, FIG_BD = "34517828", "26603681"
MD5_SCZ, MD5_BD = "6ebe2376f5cda972d37efa0f214c4df0", "02e610aaf630e0c869a22fe179d37067"
FILE_SCZ, FILE_BD = "PGC3_SCZ_wave3.european.autosome.public.v3.vcf.tsv.gz", "pgc-bip2021-all.vcf.tsv.gz"


def build11():
    ck = Check("SD11")
    G = gwas_facts(ck)
    v3 = read_v3(11); e3 = v3_manifest_entry(11)
    sh = v3["sheets"]["Datasets and resources"]; old = sh["df"].copy()
    ck.eq("v3 rows", len(old), 16, src="v3 Supplementary_Data_11.xlsx")
    cols = list(old.columns)
    ck.eq("v3 columns", cols, ["Dataset or resource", "Citation key", "Files, release, or accession", "Size", "Labels and notes"], src="v3 Supplementary_Data_11.xlsx")
    ix = [i for i, v in enumerate(old["Dataset or resource"]) if v == ASD_OLD[0]]
    ck.eq("one ASD GWAS row", len(ix), 1, src="v3 Supplementary_Data_11.xlsx"); ix = ix[0]
    ck.eq("ASD row of v3 as expected", tuple(old.iloc[ix]), ASD_OLD, src="v3 Supplementary_Data_11.xlsx")
    # sources of the facts written in the three GWAS rows
    b1 = open(S_B1).read(); run1 = open(S_RUN1).read(); rune = open(S_RUNE).read(); readme = open(S_README, encoding="utf8").read()
    ck.eq("ASD file, figshare article and N from the B1 provenance", ("iPSYCH-PGC_ASD_Nov2017.gz" in b1, "figshare article 14671989" in b1, "N=46,350 (18,381 cases + 27,969 controls)" in b1), (True, True, True), src="02_B1_README.md")
    ck.eq("BD: URL, file and license in the download script", (f"https://ndownloader.figshare.com/files/{FIG_BD}" in run1, FILE_BD in run1, "CC BY 4.0" in run1, "CC BY 4.0" in readme), (True, True, True, True), src="scripts/run_scdrs_scz_bd.sh, README.md")
    md5_bd = [l.split()[0] for l in open(f"{F.AN}/results/input_and_script_md5.txt") if l.strip().endswith(FILE_BD)]
    ck.eq("BD md5 in the server record and in RESULTS.md", (md5_bd, MD5_BD in RESTXT), ([MD5_BD], True), src="results/input_and_script_md5.txt, RESULTS.md")
    ck.eq("SCZ European: URL, file and md5 asserted by the run script", (f"https://ndownloader.figshare.com/files/{FIG_SCZ}" in rune, FILE_SCZ in rune, f"= {MD5_SCZ} ]" in rune), (True, True, True), src="scripts/run_scdrs_scz_eur.sh")
    rec_e = f"{F.AN}/results_scz_eur/input_and_script_md5.txt"
    if os.path.exists(rec_e):
        md5_e = [l.split()[0] for l in open(rec_e) if l.strip().endswith(FILE_SCZ)]
        ck.eq("SCZ European md5 in the server record", md5_e, [MD5_SCZ], src="results_scz_eur/input_and_script_md5.txt")
    else:
        ck.eq("SCZ European md5 record absent only in the dry run", F.DRY, True, src="results_scz_eur/input_and_script_md5.txt")
    ck.eq("prepare script identical to the one run on the server", md5(S_PREP), "255c9890f7bd33b73b42cfac46d35aef", src="results/input_and_script_md5.txt")
    for t, lg in (("SCZ", "logs_scz_eur/02_prepare.log"), ("BD", "logs/02_prepare_BD.log")):   # SCZ: the European run (2026-10-06)
        txt = open(f"{F.AN}/{lg}").read()
        ck.eq(f"{t}: columns used by the prepare script", ("'id': 'ID', 'chr': 'CHROM', 'pos': 'POS', 'p': 'PVAL', 'ncas': 'NCAS', 'ncon': 'NCON'" in txt, "N per SNP from NCAS+NCON" in txt), (True, True), src=lg)
    # case counts: maxima of NCAS and NCON in the two PGC files, tallied on the server on 2026-10-06 and recorded in RESULTS.md
    ck.eq("case counts recorded from the files", ("統合失調症ヨーロッパ系（PGC3_SCZ_wave3.european.autosome.public.v3）: NCAS 最大 53,386、NCON 最大 77,258" in RESTXT,
          "双極性障害（pgc-bip2021-all）: NCAS 最大 41,917、NCON 最大 371,549" in RESTXT), (True, True), src="RESULTS.md, file maxima")
    a, s_, b = G["ASD"], G["SCZ"], G["BD"]
    mhc_txt = lambda x: f"the {x['n_mhc']} genes of the extended MHC region (chr6:25–34 Mb, NCBI37)"
    ref = "MAGMA gene analysis on the NCBI37.3 gene locations with the 1000 Genomes European reference panel (g1000_eur)"
    asd = {"Dataset or resource": ASD_OLD[0], "Citation key": "grove2019",
           "Files, release, or accession": "iPSYCH-PGC ASD 2017, file iPSYCH-PGC_ASD_Nov2017.gz (figshare article 14671989)",
           "Size": "N=46,350 (18,381 cases and 27,969 controls)",
           "Labels and notes": f"Used: SNP identifier and p value, with the sample size of the study as a constant N=46,350. {ref}: {a['n0']:,} genes, {a['n1']:,} after removing {mhc_txt(a)}"}
    scz_counts = mark(f"{s_['n0']:,} genes, {s_['n1']:,} after removing {mhc_txt(s_)}", s_["dry"])
    scz = {"Dataset or resource": "Schizophrenia genome-wide association summary statistics", "Citation key": "trubetskoy2022",
           "Files, release, or accession": f"PGC3 schizophrenia (wave 3) European-ancestry autosomal summary statistics, file {FILE_SCZ} (release v3), figshare file {FIG_SCZ} (https://ndownloader.figshare.com/files/{FIG_SCZ}); md5 {MD5_SCZ}",
           "Size": "53,386 cases; sample size per variant (NCAS + NCON)",
           "Labels and notes": f"Used: rs identifier, chromosome, position, p value (PVAL) and the per-variant sample size NCAS + NCON; rows without an rs identifier or with a p outside (0, 1] dropped. {ref}: {scz_counts}. License CC BY 4.0"}
    bd = {"Dataset or resource": "Bipolar disorder genome-wide association summary statistics", "Citation key": "mullins2021",
          "Files, release, or accession": f"PGC3 bipolar disorder 2021 summary statistics, all cohorts, file {FILE_BD}, figshare file {FIG_BD} (https://ndownloader.figshare.com/files/{FIG_BD}); md5 {MD5_BD}",
          "Size": "41,917 cases; sample size per variant (NCAS + NCON)",
          "Labels and notes": f"Used: rs identifier, chromosome, position, p value (PVAL) and the per-variant sample size NCAS + NCON; rows without an rs identifier or with a p outside (0, 1] dropped. {ref}: {b['n0']:,} genes, {b['n1']:,} after removing {mhc_txt(b)}. License CC BY 4.0"}
    ck.eq("ASD gene counts 18,349 and 18,083", (a["n0"], a["n1"]), (18349, 18083), src="asd_gene.genes.out, ASD gsa.out")
    ck.eq("BD gene counts 18,356 and 18,090", (b["n0"], b["n1"]), (18356, 18090), src="BD_gene.genes.out, BD gsa.out")
    if s_["dry"]:
        ck.eq("SCZ (dry run, primary file) gene counts 18,360 and 18,094", (s_["n0"], s_["n1"]), (18360, 18094), src="SCZ_gene.genes.out, SCZ gsa.out")
    df = pd.concat([old.iloc[:ix], pd.DataFrame([asd, scz, bd]), old.iloc[ix + 1:]], ignore_index=True)[cols]
    keep = [i for i in range(len(old)) if i != ix]
    newpos = [i if i < ix else i + 2 for i in keep]
    for c in cols:
        ck.series(f"v3 rows other than ASD unchanged: {c}", [df.iloc[j][c] for j in newpos], [old.iloc[i][c] for i in keep], src="v3 Supplementary_Data_11.xlsx")
    # R8 (2026-10-14, author): the mouse visual-cortex baseline analysis left the paper, so its dataset row goes too
    VIS = "Mouse visual cortex SMART-seq"
    ck.eq("one mouse visual-cortex row", int((df["Dataset or resource"] == VIS).sum()), 1, src="v3 Supplementary_Data_11.xlsx")
    df = df[df["Dataset or resource"] != VIS].reset_index(drop=True)
    ck.eq("17 rows", len(df), 17, src="this table")
    rd = v3["readme"]
    coldef = {r[1].split(": ", 1)[1]: r[2] for r in rd if r[0] == "Column"}
    notes = [r[2] for r in rd if r[0] == "Note"]
    ck.eq("v3 README has one note", len(notes), 1, src="v3 Supplementary_Data_11.xlsx README")
    VN_OLD = "the release of the mouse visual cortex data and the file of the cross-disorder tables were read from"
    ck.eq("v3 note names the visual-cortex release once", sum(VN_OLD in x for x in notes), 1, src="v3 Supplementary_Data_11.xlsx README")
    notes = [x.replace(VN_OLD, "the file of the cross-disorder tables was read from") for x in notes]   # R8
    abbrev = [r[2] for r in rd if r[0] == "Abbreviations"][0]
    abbrev = abbrev.rstrip(".") + "; PGC, Psychiatric Genomics Consortium; MHC, major histocompatibility complex; SNP, single-nucleotide polymorphism."
    ck.eq("abbreviation VISp defined once", abbrev.count("VISp, primary visual cortex; "), 1, src="v3 Supplementary_Data_11.xlsx README")
    abbrev = abbrev.replace("VISp, primary visual cortex; ", "")   # R8: the visual-cortex row was the only use
    unit = [r[2] for r in rd if r[0] == "Independent unit"][0]
    tests = [(r[1], r[2]) for r in rd if r[0] == "Test"]
    if F.DRY:
        notes = [F.DRY_TAG + ". The gene counts in the schizophrenia row of this build are those of the multi-ancestry primary file; the file named in the row is the European-ancestry file. Rebuild without F2_SCZ_DRY once the European-ancestry run has finished."] + notes
    sheet = dict(name="Datasets and resources", df=_obj(df), columns=[(c, coldef[c]) for c in cols], numfmt=sh["numfmt"], widths=sh["widths"],
                 description=f"One row per external dataset or resource ({len(df)} rows).",
                 sources=list(e3["sheets"][0]["sources"]) + [S_B1, S_RUN1, S_RUNE, S_PREP, f"{F.AN}/results/input_and_script_md5.txt", f"{F.AN}/logs/02_prepare_SCZ.log", f"{F.AN}/logs/02_prepare_BD.log", S_RES, S_README]
                         + [G[t]["d"][k] for t in F.TRAITS for k in ("genes_out", "magma_set")])
    pts = list(e3["description_points"])
    for x in ("(16 rows)", "and the ASD GWAS (iPSYCH-PGC 2017, N=46,350) used for MAGMA"):
        ck.eq(f"v3 description point holds {x!r}", sum(x in p for p in pts), 1, src="v3 manifest description_points")
    pts = [p.replace("(16 rows)", f"({len(df)} rows)").replace("and the ASD GWAS (iPSYCH-PGC 2017, N=46,350) used for MAGMA",
                                                                 "and the three GWAS used for MAGMA and scDRS: ASD (iPSYCH-PGC 2017, N=46,350), schizophrenia (PGC3, European-ancestry file) and bipolar disorder (PGC3, all cohorts), with figshare file numbers, md5 checksums and licenses for the two PGC files") for p in pts]
    for a_, b_ in (("the mouse visual cortex SMART-seq release (mouse_VISp_2018-06-14), ", ""),                       # R8
                   ("the mouse visual cortex release and the cross-disorder file were read from", "the cross-disorder file was read from")):
        ck.eq(f"description point holds {a_!r}", sum(a_ in p for p in pts), 1, src="v3 manifest description_points")
        pts = [p.replace(a_, b_) for p in pts]
    if F.DRY:
        pts.insert(0, F.DRY_TAG)
    extra = dict(dry_run_SCZ=bool(F.DRY), status_note="rebuilt in v4 on 2026-10-06 from the v3 workbook: ASD GWAS row rewritten, rows added for the schizophrenia (European ancestry) and bipolar disorder PGC files; the other 15 rows are the v3 cells; the mouse visual-cortex row removed on 2026-10-14 (R8)",
                 from_manuscript_text=list(e3.get("from_manuscript_text", [])) + ["Case numbers of schizophrenia (53,386) and bipolar disorder (41,917) from RESULTS.md of Analysis/2026-10-05_scdrs_scz_bd, not from a primary file; ASD cases and controls from the B1 provenance README"])
    if F.DRY:
        extra["dry_run_note"] = F.DRY_TAG
    EXTRA[11] = dict(rows_added=[scz, bd], asd_row=asd)
    finish(11, dry_title(v3["title"]), [sheet], unit, tests, abbrev, notes, ck, pts, extra=extra)


# ----------------------------------------------------------------------------------------------------------
# key 12: rows MAGMA and scDRS
# ----------------------------------------------------------------------------------------------------------
V3_MAGMA = dict(Figure="Figure S15B", Unit="Gene",
                sc="--annotate window=10,1.5; NCBI37.3 gene locations; --bfile g1000_eur; one-sided for the set; conditions on gene size, gene density, inverse minor-allele count, and the logarithms of all three",
                inp="136-gene cell-wise signature as human Entrez Gene identifiers of MGI strict one-to-one orthologs; not repeated on the 50-gene set",
                adj="None")
V3_SCDRS = dict(Figure="Figure S15A", Unit="Cell, summarized per cell type",
                sc="munge-gs --weight zscore --n-max 500; compute-score on the raw counts; perform-downstream --group-analysis cell_type; 10,000 control gene sets; nucleus filter of at least 250 detected genes (79,314 of the 83,364 nuclei pass); gene filter of detection in at least 50 nuclei",
                adj="Benjamini–Hochberg across the 20 cell types (Figure S15A legend)")
SC_, IN_, TU_, AD_ = "Software call and parameters", "Input gene set or ranking", "Tested universe and counts", "Adjustment"


def row12(ck, old):
    """{analysis: row} for the two rewritten rows of the Parameters sheet; `old` is the v3 Parameters frame."""
    G = gwas_facts(ck)
    vm = old[old.Analysis == "MAGMA competitive gene-set test"].iloc[0]; vs = old[old.Analysis == "scDRS"].iloc[0]
    ck.eq("v3 MAGMA row as expected", (vm.Figure, vm.Unit, vm[SC_], vm[IN_], vm[AD_]), (V3_MAGMA["Figure"], V3_MAGMA["Unit"], V3_MAGMA["sc"], V3_MAGMA["inp"], V3_MAGMA["adj"]), src="v3 Supplementary_Data_12.xlsx")
    ck.eq("v3 scDRS row as expected", (vs.Figure, vs.Unit, vs[SC_], vs[AD_]), (V3_SCDRS["Figure"], V3_SCDRS["Unit"], V3_SCDRS["sc"], V3_SCDRS["adj"]), src="v3 Supplementary_Data_12.xlsx")
    ck.eq("v3 MAGMA universe text starts with the ASD count of the earlier run", vm[TU_].startswith("18,349 genes; all 136 genes have an ortholog; 134 are in the NCBI37.3 gene locations (111 of the 113 down-regulated and all 23 up-regulated); GALNT9 and SRGAP2 are absent"), True, src="v3 Supplementary_Data_12.xlsx")
    a, s_, b = G["ASD"], G["SCZ"], G["BD"]
    ck.eq("scDRS/MAGMA versions as recorded", ("scDRS 1.0.2" in RESTXT, "MAGMA v1.10" in RESTXT), (True, True), src="RESULTS.md")
    for t in F.TRAITS:
        mp = json.load(open(G[t]["d"]["mapping"]))
        ck.eq(f"{t}: 136 genes in the gene locations (134; 111 down, 23 up)", (mp["set136"]["strict_entrez_in_gene_loc"], mp["set136"]["down_in_gene_loc"], mp["set136"]["up_in_gene_loc"], sorted(mp["set136"]["not_used"])), (134, 111, 23, ["Galnt9", "Srgap2"]), src=os.path.basename(G[t]["d"]["mapping"]))
        _, kk, pe = empirical(G, t)
        ep = G[t]["d"]["empirical"]
        if os.path.exists(ep):
            e = pd.read_csv(ep, sep="\t"); e = e[(e.trait == t) & (e.set == "DP140_loss_136")]
            if len(e) and not (G[t]["label"] == "SCZEUR"):
                ck.eq(f"{t}: random sets at or below the observed P and the empirical p as in empirical_p.tsv", (kk, float(f"{pe:.4g}")), (int(e.k_random_le_obs.iloc[0]), float(e.p_empirical.iloc[0])), src="ctrl_noMHC/empirical_p.tsv")
    sz = lambda t: mark(f"{G[t]['n1']:,} of {G[t]['n0']:,}", G[t]["dry"])
    magma = {"Analysis": "MAGMA competitive gene-set test", "Figure": "Figure S15D, Figure S15E", "Unit": "Gene",
             SC_: ("MAGMA v1.10, one run per GWAS (ASD, schizophrenia, bipolar disorder). Gene analysis: --annotate window=10,1.5 on the NCBI37.3 gene locations; --bfile g1000_eur; "
                   "sample size the constant N=46,350 of the study for ASD and the per-variant NCAS + NCON (ncol=N) for schizophrenia and bipolar disorder. "
                   f"Gene-set analysis: --settings gene-exclude= with the {F.N_MHC} genes of the extended MHC region (chr6:25–34 Mb, NCBI37); one-sided for the set; conditions on gene size, gene density, inverse minor-allele count, "
                   "and the logarithms of all three, and for schizophrenia and bipolar disorder also on the per-gene sample size and its logarithm. "
                   "Controls of the 136-gene test: the background restricted to the expressed genes (--settings gene-include=); the expressed genes as a covariate set (--model condition=EXPRESSED); "
                   "1,000 detection-matched random sets, with the empirical p = (k + 1)/1,001, k being the number of random sets with a MAGMA p at or below the observed p"),
             IN_: ("136-gene cell-wise signature, and its 113 lower and 23 higher genes, as human Entrez Gene identifiers of MGI strict one-to-one orthologs; not repeated on the 50-gene set. "
                   "Random sets: 1,000 sets matched to the 136 genes and 1,000 matched to the 113, drawn without replacement from the expressed genes with an MGI strict Entrez identifier, excluding the 136, "
                   "with the composition of the observed set over 20 quantile bins of detection (mean of the fractions of nuclei expressing in mdx23 and mdx52); seed 20261005"),
             TU_: (f"Genes in the gene analysis after removing the MHC-region genes: ASD {sz('ASD')}, schizophrenia {sz('SCZ')}, bipolar disorder {sz('BD')}. "
                   "All 136 genes have an ortholog; 134 are in the NCBI37.3 gene locations (111 of the 113 down-regulated and all 23 up-regulated) and none lies in the MHC region; GALNT9 and SRGAP2 are absent. "
                   f"Expressed background: {G['_ctrl']['universe']:,} genes (the {G['_ctrl']['universe'] + G['_ctrl']['excluded_by_entrez_list']:,} of the class tests less the {G['_ctrl']['excluded_by_entrez_list']} with an ortholog in the MHC region), "
                   f"{G['_ctrl']['universe_with_strict_entrez']:,} with an MGI strict Entrez identifier, of which {a['bg_genes']:,} (ASD), {mark(format(s_['bg_genes'], ','), s_['dry'])} (schizophrenia) and {b['bg_genes']:,} (bipolar disorder) are in the gene analysis. "
                   f"Random sets: median genes tested {int(np.median(np.concatenate([G[t]['rnd136'].NGENES.values for t in F.TRAITS]))):,} per set of 136 and {int(np.median(np.concatenate([G[t]['rnd113'].NGENES.values for t in F.TRAITS]))):,} per set of 113"),
             AD_: "None; the three gene sets in three GWAS are reported unadjusted"}
    for t in F.TRAITS:
        ck.eq(f"{t}: the 136 genes have no gene in the MHC region (NGENES 134 with and without exclusion)", int(G[t]["set136"].loc["DP140_loss_136", "NGENES"]), 134, src="gsa.out")
        ck.eq(f"{t}: median random-set sizes 132 and 109", (int(G[t]["rnd136"].NGENES.median()), int(G[t]["rnd113"].NGENES.median())), (132, 109), src="random gsa.out")
    ck.eq("expressed background in the gene analysis: ASD 7,081, BD 7,087", (a["bg_genes"], b["bg_genes"]), (7081, 7087), src="bgExpressed gsa.out")
    ck.eq("expressed set size in the conditional runs equals the background count", [int(G[t]["expressed"].NGENES.iloc[0]) for t in F.TRAITS], [G[t]["bg_genes"] for t in F.TRAITS], src="condExpressed gsa.out")
    part = []
    for t, lab in (("ASD", "ASD"), ("SCZ", "schizophrenia"), ("BD", "bipolar disorder")):
        x = G[t]
        part.append(mark(f"{lab}, {x['mapped']:,} of the {x['n1']:,} MAGMA genes map to genes of the mouse dataset, the top 500 are drawn from the {x['rank_last']} most significant human genes "
                         f"(largest human gene-level p {pfmt(x['max_p'])}), and {x['genes_scored']} of the 500 pass the gene filter and are scored", x["dry"]))
    mp0 = json.load(open(F.ASD_MHC["mapping"])); ng0, _ = F.scored_genes(F.ASD_MHC["compute_summary"], "ASD")
    ck.eq("ASD with MHC: 15,617 of 18,349 mapped, 573, 438 scored", (mp0["magma_to_mouse"]["mapped_strict_entrez"], mp0["magma_to_mouse"]["magma_genes"], mp0["top_set"]["after_mapping"]["human_rank_of_last"], ng0), (15617, 18349, 573, 438), src="2026-09-24 mapping_summary.json")
    ck.eq("scored genes ASD 439, BD 456 after exclusion", (a["genes_scored"], b["genes_scored"]), (439, 456), src="results_noMHC compute summary")
    nm_txt = mhc_phrase({t: G[t]["n_mhc"] for t in F.TRAITS})
    scdrs = {"Analysis": "scDRS", "Figure": "Figure S15A, Figure S15B, Figure S15C", "Unit": V3_SCDRS["Unit"],
             SC_: "scDRS 1.0.2, one run per GWAS: " + V3_SCDRS["sc"],
             IN_: ("For each GWAS (ASD, Grove et al. 2019; schizophrenia, PGC3 European ancestry; bipolar disorder, PGC3), the GWAS gene set alone (independent of the 136-gene and the 50-gene sets): "
                   f"the top 500 mapped genes by MAGMA z score, after {nm_txt} were removed from the MAGMA gene analysis"),
             TU_: ("; ".join(part) + f". Sensitivity, ASD with the MHC region kept: {mp0['magma_to_mouse']['mapped_strict_entrez']:,} of the {mp0['magma_to_mouse']['magma_genes']:,} MAGMA genes map, "
                   f"the top 500 are drawn from the {mp0['top_set']['after_mapping']['human_rank_of_last']} most significant human genes, and {ng0} of the 500 are scored"),
             AD_: "Benjamini–Hochberg across the 20 cell types within each GWAS; the class test (one-sided Mann–Whitney, six projection-neuron types against the other 14) is unadjusted"}
    EXTRA[12] = dict(rows_rewritten=["MAGMA competitive gene-set test", "scDRS"], dry_run_SCZ=bool(F.DRY))
    return {"MAGMA competitive gene-set test": magma, "scDRS": scdrs}


def annotate(MAN):
    for e in MAN["files"]:
        if e["key"] in EXTRA:
            e["v4_f2"] = EXTRA[e["key"]]
            if e["key"] == 12:
                e["dry_run_SCZ"] = bool(F.DRY)
                if F.DRY:
                    e["dry_run_note"] = F.DRY_TAG
