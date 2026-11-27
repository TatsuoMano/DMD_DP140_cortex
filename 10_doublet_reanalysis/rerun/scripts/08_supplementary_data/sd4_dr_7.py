"""Build key 7 (final Supplementary Data 11, scDRS and depth) and the MAGMA and scDRS rows of key 12 from the doublet rerun
(stage 3, B1; 2026-10-22).

The v4 part sd4_f2.py reads the 2026-10-05 server runs (Analysis/2026-10-05_scdrs_scz_bd/f2_sources.json, compute summaries,
MAGMA logs, mapping summaries, RESULTS.md); the rerun replaced them by steps T02 (scDRS on the analysis nuclei, five runs) and
T03 (MAGMA of the new signature with its three controls), fetched by M00 into rerun/_fetched/ and placed in the mirror. This part
reads the placed group tables, gsa.out files and (since the audit of 2026-10-22) the T02 and T03 summaries of the mirror, and the
fetched T02 compute logs (each fetched file is read only after its sha256 equals the line of outputs.sha256 written on the server). Layout of the sheets as in sd4_f2.build7:
one sheet per GWAS (ASD, schizophrenia from the European-ancestry file, bipolar disorder; extended MHC region excluded), a sheet
of class and depth tests, and ASD with the MHC region included as a sensitivity sheet. Not ported: the depth columns of the
scored nuclei (the 2026-09 table scdrs_contrib_depth.tsv has no rerun counterpart; the all-nuclei medians of L09 are given) and
the cross-checks against RESULTS.md and compare_*.tsv of 2026-10-05.
"""
from sd4_common import *
import hashlib, itertools, re
from scipy import stats

FE = os.path.join(DR.MIRROR, "_fetched")
SC = f"{A}/2026-10-05_scdrs_scz_bd"
L09 = f"{A}/2026-09-15_pt_ct_markers/results"
TR = {"ASD": dict(long="Autism spectrum disorder", sheet="ASD", gwas="Grove et al. 2019 (iPSYCH-PGC 2017)", run="ASD", group=f"{SC}/results_noMHC/group_g500_c10000_ASD_noMHC.tsv",
                  sig=f"{SC}/results_noMHC/ASD_136set_mgi_noMHC.gsa.out", dirs=f"{SC}/results_noMHC/ASD_136dirs_mgi_noMHC.gsa.out", rnd=f"{SC}/ctrl_noMHC/ASD_random_136.gsa.out", rnd_d=f"{SC}/ctrl_noMHC/ASD_random_113.gsa.out",
                  bg=f"{SC}/ctrl_noMHC/ASD_observed_bgExpressed.gsa.out", cond=f"{SC}/ctrl_noMHC/ASD_observed_condExpressed.gsa.out"),
      "SCZ": dict(long="Schizophrenia", sheet="Schizophrenia", gwas="Trubetskoy et al. 2022, PGC3 European ancestry", run="SCZEUR", group=f"{SC}/results_scz_eur/group_g500_c10000_SCZEUR_noMHC.tsv",
                  sig=f"{SC}/results_scz_eur/SCZEUR_136set_mgi_noMHC.gsa.out", dirs=f"{SC}/results_scz_eur/SCZEUR_136dirs_mgi_noMHC.gsa.out", rnd=f"{SC}/results_scz_eur/ctrl/SCZEUR_random_136.gsa.out",
                  rnd_d=f"{SC}/results_scz_eur/ctrl/SCZEUR_random_113.gsa.out", bg=f"{SC}/results_scz_eur/ctrl/SCZEUR_observed_bgExpressed.gsa.out", cond=f"{SC}/results_scz_eur/ctrl/SCZEUR_observed_condExpressed.gsa.out"),
      "BD": dict(long="Bipolar disorder", sheet="Bipolar disorder", gwas="Mullins et al. 2021, PGC3", run="BD", group=f"{SC}/results_noMHC/group_g500_c10000_BD_noMHC.tsv",
                 sig=f"{SC}/results_noMHC/BD_136set_mgi_noMHC.gsa.out", dirs=f"{SC}/results_noMHC/BD_136dirs_mgi_noMHC.gsa.out", rnd=f"{SC}/ctrl_noMHC/BD_random_136.gsa.out", rnd_d=f"{SC}/ctrl_noMHC/BD_random_113.gsa.out",
                 bg=f"{SC}/ctrl_noMHC/BD_observed_bgExpressed.gsa.out", cond=f"{SC}/ctrl_noMHC/BD_observed_condExpressed.gsa.out")}
ASD_MHC = dict(group=f"{A}/2026-09-24_scdrs_magma_mgi/results/group_g500_c10000_mgi.tsv", run="ASD_MHC")
T02S_F = f"{SC}/results_noMHC/T02_summary.json"   # stage-3 audit (2026-10-22): placed in the mirror by M00_place_fetched.py (dr_fetch_map.tsv row, sha256 checked by M00)
T03S_F = f"{SC}/results_noMHC/T03_summary.json"
NC = drsupp.counts()
f_ = drsupp.f
_SUMS = {}


def fetched(step, rel):
    """A fetched server output, read after its sha256 equals the line of outputs.sha256 (written on the server)."""
    base = os.path.join(FE, step)
    if step not in _SUMS:
        _SUMS[step] = {}
        for l in open(os.path.join(base, "outputs.sha256")):
            if l.strip():
                h, n = l.rstrip("\n").split(None, 1)
                _SUMS[step][n.strip().lstrip("*").removeprefix("./")] = h
    p = os.path.join(base, rel)
    assert rel in _SUMS[step], (step, rel, "not in outputs.sha256")
    assert hashlib.sha256(open(p, "rb").read()).hexdigest() == _SUMS[step][rel], (step, rel, "sha256 differs")
    return p


def gsa(path):
    head, rows = {}, []
    for ln in open(path):
        if ln.startswith("#"):
            m = re.match(r"#\s*(\w+)\s*=\s*(.*)$", ln.rstrip("\n"))
            if m:
                head[m.group(1)] = m.group(2).strip()
        else:
            rows.append(ln.split())
    d = pd.DataFrame(rows[1:], columns=rows[0])
    for c in ("NGENES", "BETA", "BETA_STD", "SE", "P"):
        d[c] = pd.to_numeric(d[c])
    return head, d.set_index("VARIABLE")


def class_line(txt):
    m = re.search(r"PN\(n=6\) ([+-][\d.]+)\s+others\(n=14\) ([+-][\d.]+)\s+U=(\d+)/84\s+one-sided p=(\S+)", txt)
    return float(m.group(1)), float(m.group(2)), int(m.group(3)), float(m.group(4))


def exact_mw_greater(a, b):
    x = np.concatenate([a, b]); assert len(set(x)) == len(x), "ties"
    r = stats.rankdata(x); n1 = len(a); obs = r[:n1].sum(); tot = cnt = 0
    for c in itertools.combinations(range(len(x)), n1):
        tot += 1; cnt += r[list(c)].sum() >= obs - 1e-9
    return cnt / tot


def scored(run):
    txt = open(fetched("T02", f"{run}/compute.log"), errors="replace").read()
    n_cell = int(re.search(r"n_cell=(\d+), n_gene=\d+", txt).group(1))
    n_gene = int(re.search(r"Trait=\w+, n_gene=(\d+)", txt).group(1))
    return n_gene, n_cell


def one(ck, tag, group, run, T02S):
    M = DR.manifest()
    g = pd.read_csv(group, sep="\t").set_index("group")
    types = sorted(DS.allowed_types())
    ck.eq(f"{tag}: cell types = allowed types", sorted(g.index), types, src=os.path.basename(group))
    ck.eq(f"{tag}: control gene sets", set(g.n_ctrl.astype(int)), {10000}, src=os.path.basename(group))
    ng, ncell = scored(run)
    ck.eq(f"{tag}: nuclei scored = compute log", int(g.n_cell.sum()), ncell, src=f"_fetched/T02/{run}/compute.log")
    umi = pd.read_csv(f"{L09}/median_umi_by_celltype.csv").set_index("cell_type").median_umi.astype(float)
    z = g.assoc_mcz.astype(float); p = g.assoc_mcp.astype(float)
    q = pd.Series(bh(p[types].values), index=types)
    rank = z.rank(ascending=False, method="first").astype(int)
    pn = [c for c in types if c.startswith("PN_")]; ot = [c for c in types if c not in pn]
    ck.eq(f"{tag}: six projection-neuron types", len(pn), 6, src=os.path.basename(group))
    mw = stats.mannwhitneyu(z[pn], z[ot], alternative="greater"); pex = exact_mw_greater(z[pn].values, z[ot].values)
    ck.eq(f"{tag}: one-sided p (scipy) = exact enumeration", float(mw.pvalue), pex, tol=1e-12, src="recomputed from the group table")
    mp_, mo_, U_, pp_ = class_line(T02S["runs"][run]["class_level_test"])
    ck.eq(f"{tag}: class test = T02 summary (means, U, p as printed)", (round(z[pn].mean(), 3), round(z[ot].mean(), 3), int(mw.statistic)), (mp_, mo_, U_), src="results_noMHC/T02_summary.json")
    ck.eq(f"{tag}: class test p as printed", float(f"{pex:.2g}"), float(f"{pp_:.2g}"), src="results_noMHC/T02_summary.json")
    rho, prho = stats.spearmanr(umi[types], z[types])
    drank = umi.rank(ascending=False, method="first").astype(int)
    part = {c: min(ot, key=lambda o: (abs(umi[o] - umi[c]), o)) for c in pn}
    cls = lambda c: "excitatory projection neuron" if c in pn else ("interneuron" if c.startswith("IN_") else "non-neuronal")
    rows = []
    for c in sorted(types, key=lambda c: rank[c]):
        pc = part.get(c)
        rows.append({"Cell type": c, "Class": cls(c), "Nuclei with a cell type (n)": int(M["cell_types_analysis"][c]), "Nuclei scored by scDRS (n)": int(g.n_cell[c]),
                     "Median UMI count per nucleus": float(umi[c]), "Rank by median UMI count": int(drank[c]), "scDRS score (Monte Carlo z)": float(z[c]), "Monte Carlo p": float(p[c]),
                     "Benjamini–Hochberg q across the 20 cell types": float(q[c]), "Rank by score": int(rank[c]),
                     "Nearest-depth non-projection type": pc or None, "Median UMI count of that type": float(umi[pc]) if pc else None,
                     "Score above that type": (yn(z[c] > z[pc]) if pc else None)})
    df = pd.DataFrame(rows)
    st = dict(mean_pn=float(z[pn].mean()), mean_ot=float(z[ot].mean()), U=float(mw.statistic), p=pex, rho=float(rho), prho=float(prho), above=int(sum(z[c] > z[part[c]] for c in pn)),
              n_gene=ng, n_cell=ncell, pn_rank=int(rank["PN_L6_Htr2c"]), pn_z=float(z["PN_L6_Htr2c"]), pn_p=float(p["PN_L6_Htr2c"]), pn_q=float(q["PN_L6_Htr2c"]), minq=float(q.min()))
    return df, st


COLS7 = [("Cell type", "Cell type (20 types of the analysis object)"), ("Class", "Excitatory projection neuron, interneuron, or non-neuronal"),
         ("Nuclei with a cell type (n)", "Nuclei of the type in the analysis object (after doublet removal)"), ("Nuclei scored by scDRS (n)", "Nuclei of the type that passed the scDRS filters and were scored"),
         ("Median UMI count per nucleus", "Median UMI count per nucleus of the type (all nuclei with a cell type)"), ("Rank by median UMI count", "1 = deepest type"),
         ("scDRS score (Monte Carlo z)", "Cell-type association of scDRS (assoc_mcz) against 10,000 control gene sets"), ("Monte Carlo p", "Cell-type association p (assoc_mcp)"),
         ("Benjamini–Hochberg q across the 20 cell types", "Benjamini–Hochberg q of the Monte Carlo p over the 20 cell types"), ("Rank by score", "1 = highest score"),
         ("Nearest-depth non-projection type", "For each projection-neuron type, the non-projection type with the closest median UMI count"),
         ("Median UMI count of that type", "Median UMI count of the nearest-depth type"), ("Score above that type", "yes if the projection-neuron type scores above its nearest-depth non-projection type")]


def build7():
    ck = Check("SD7")
    T02S = json.load(open(T02S_F))
    ck.eq("T02 runs", sorted(T02S["runs"]), sorted(["ASD", "ASD_MHC", "SCZ", "SCZEUR", "BD"]), src="T02_summary.json")
    # stage-3 audit (2026-10-22): the class-test files placed next to the group tables print the same lines as the summary
    CLT = {"ASD": f"{SC}/results_noMHC/class_level_test_ASD.txt", "SCZ": f"{SC}/results_noMHC/class_level_test_SCZ.txt", "BD": f"{SC}/results_noMHC/class_level_test_BD.txt",
           "SCZEUR": f"{SC}/results_scz_eur/class_level_test_SCZEUR.txt", "ASD_MHC": f"{A}/2026-09-24_scdrs_magma_mgi/results/class_level_test_ASD_MHC.txt"}
    for r_, f in CLT.items():
        ck.eq(f"T02 {r_}: placed class-test file = summary line", open(f).read().strip(), T02S["runs"][r_]["class_level_test"].strip(), src=os.path.basename(f))
    sheets, stt = [], {}
    nf = {"Median UMI count per nucleus": "0", "Median UMI count of that type": "0", "scDRS score (Monte Carlo z)": "0.000", "Monte Carlo p": "0.0000", "Benjamini–Hochberg q across the 20 cell types": "0.0000"}
    for t, d in TR.items():
        df, st = one(ck, t, d["group"], d["run"], T02S); stt[t] = st
        sheets.append(dict(name=d["sheet"], df=_obj(df), columns=COLS7, numfmt=nf, sources=[d["group"], f"{FE}/T02/{d['run']}/compute.log", T02S_F, f"{L09}/median_umi_by_celltype.csv"],
                           description=f"One row per cell type (20 rows): scDRS score of the {d['long'] if t != 'ASD' else 'ASD'} GWAS gene set ({d['gwas']}; extended MHC region excluded), with the nuclei, depth, and the nearest-depth non-projection type.",
                           unit="Cell type", tests=["scDRS Monte Carlo test against 10,000 control gene sets; Benjamini–Hochberg across the 20 cell types"], notes=[]))
    dfm, stm = one(ck, "ASD with MHC", ASD_MHC["group"], ASD_MHC["run"], T02S); stt["ASD_MHC"] = stm
    rows = []
    for t, st, mhc, sh in [(t, stt[t], "Excluded", TR[t]["sheet"]) for t in TR] + [("ASD", stm, "Included (sensitivity)", "ASD with the MHC region")]:
        rows.append({"Disorder": TR[t]["long"] if t != "ASD" else "ASD", "GWAS summary statistics": TR[t]["gwas"], "Extended MHC region": mhc, "Sheet with the 20 cell types": sh,
                     "Disease genes scored (of 500)": st["n_gene"], "Nuclei scored": st["n_cell"], "Mean score, projection-neuron types": st["mean_pn"], "Mean score, other types": st["mean_ot"],
                     "Mann–Whitney U (projection neurons above others)": st["U"], "One-sided Mann–Whitney p (exact)": st["p"],
                     "Spearman rho, score vs median UMI count": st["rho"], "Spearman p": st["prho"], "Projection-neuron types above their nearest-depth non-projection type (of 6)": st["above"],
                     "PN_L6_Htr2c rank (of 20)": st["pn_rank"], "PN_L6_Htr2c score (z)": st["pn_z"], "PN_L6_Htr2c Monte Carlo p": st["pn_p"], "PN_L6_Htr2c q": st["pn_q"], "Smallest q across the 20 cell types": st["minq"]})
    cdf = pd.DataFrame(rows)
    ccols = [(c, d) for c, d in [("Disorder", "GWAS trait"), ("GWAS summary statistics", "Source of the summary statistics"), ("Extended MHC region", "Excluded (chr6:25–34 Mb, NCBI37) or included (sensitivity)"),
             ("Sheet with the 20 cell types", "Sheet of this file with the cell-type rows"), ("Disease genes scored (of 500)", "Genes of the top-500 disease gene set that passed the scDRS gene filter (compute log)"),
             ("Nuclei scored", "Nuclei scored by scDRS"), ("Mean score, projection-neuron types", "Mean Monte Carlo z of the six excitatory projection-neuron types"),
             ("Mean score, other types", "Mean Monte Carlo z of the other 14 types"), ("Mann–Whitney U (projection neurons above others)", "Mann–Whitney U of the six types against the 14 (out of 84 pairs)"),
             ("One-sided Mann–Whitney p (exact)", "Exact one-sided p over all 38,760 splits"), ("Spearman rho, score vs median UMI count", "Spearman correlation over the 20 types"), ("Spearman p", "Two-sided p"),
             ("Projection-neuron types above their nearest-depth non-projection type (of 6)", "Count of the six types scoring above the non-projection type with the closest median UMI count"),
             ("PN_L6_Htr2c rank (of 20)", "Rank of PN_L6_Htr2c by score"), ("PN_L6_Htr2c score (z)", "Monte Carlo z of PN_L6_Htr2c"), ("PN_L6_Htr2c Monte Carlo p", "Monte Carlo p"), ("PN_L6_Htr2c q", "Benjamini–Hochberg q over the 20 types"),
             ("Smallest q across the 20 cell types", "Smallest Benjamini–Hochberg q of the GWAS")]]
    sheets.append(dict(name="Class and depth tests", df=cdf, columns=ccols, numfmt={c: "0.000" for c, _ in ccols if c.startswith(("Mean", "Spearman rho", "PN_L6_Htr2c score"))} | {c: "0.0000" for c, _ in ccols if " p" in c or c.endswith("q") or c.startswith("Smallest")},
                       description="Per GWAS: the class test of the projection-neuron types against the other types, the correlation of score with depth, the nearest-depth comparison, and the PN_L6_Htr2c result.",
                       unit="Cell type", tests=["One-sided Mann–Whitney U test (exact)", "Spearman correlation"], sources=[TR[t]["group"] for t in TR] + [ASD_MHC["group"], T02S_F], notes=[]))
    sheets.append(dict(name="ASD with the MHC region", df=_obj(dfm), columns=COLS7, numfmt=nf, sources=[ASD_MHC["group"], f"{FE}/T02/ASD_MHC/compute.log", f"{L09}/median_umi_by_celltype.csv"],
                       description="As the ASD sheet, with the extended MHC region kept in the GWAS gene analysis (sensitivity analysis).", unit="Cell type", tests=["As in the ASD sheet"], notes=[]))
    title = "scDRS disease-relevance scores of ASD, schizophrenia, and bipolar disorder and sequencing depth of the 20 mPFC cell types"
    notes = ["scDRS 1.0.2 compute-score on the analysis nuclei (mouse h5ad, mean_var control matching, vs weights, 10,000 control gene sets); disease gene sets: top 500 human genes by MAGMA z through MGI strict one-to-one orthologs.",
             "The schizophrenia statistics are those of the PGC3 European-ancestry file; the extended MHC region (chr6:25–34 Mb, NCBI37) was removed from each GWAS before the disease gene set was taken.",
             "The depth columns use the median UMI count of all nuclei with a cell type."]
    finish(7, title, sheets, {"Cell type": "Each row is a cell type (scores aggregate nuclei); the class test compares cell types."},
           [("scDRS Monte Carlo", "Against 10,000 control gene sets; Benjamini–Hochberg across the 20 cell types within each GWAS"), ("Mann–Whitney U (one-sided, exact)", "Projection-neuron types against the others"), ("Spearman", "Score against median UMI count")],
           "ASD, autism spectrum disorder; GWAS, genome-wide association study; MAGMA, multi-marker analysis of genomic annotation; MHC, major histocompatibility complex; PGC, Psychiatric Genomics Consortium; scDRS, single-cell disease relevance score; UMI, unique molecular identifier.",
           notes, ck, [f"Five sheets: ASD, Schizophrenia, Bipolar disorder (20 rows each), Class and depth tests (4 rows), ASD with the MHC region (20 rows)."], extra=dict(dr_variant=DR.VARIANT))
    return stt


def row12(ck, stt=None):
    """The MAGMA and scDRS rows of the Parameters sheet for the rerun."""
    T03 = json.load(open(T03S_F)); S = T03["sets"]
    ck.eq("T03 signature sizes = mirror", (S["signature"]["all"], S["signature"]["down"], S["signature"]["up"]), (NC["cw"], NC["cw_down"], NC["cw_up"]), src="T03_summary.json")
    parts, emp = [], {}
    for t, d in TR.items():
        h, s = gsa(d["sig"]); _, dd = gsa(d["dirs"]); _, r = gsa(d["rnd"]); _, b = gsa(d["bg"]); _, c = gsa(d["cond"])
        obs = s.iloc[0]; rr = r[r.index.str.startswith("R_all")]
        k = int((rr.P <= obs.P).sum()); pe = (k + 1) / (len(rr) + 1)
        emp[t] = pe
        parts.append(f"{TR[t]['long'] if t != 'ASD' else 'ASD'}: {int(obs.NGENES)} genes tested of the {NC['cw']} (gene analysis of {int(h['TOTAL_GENES']):,} genes, MHC region removed), p = {obs.P:.2g}; "
                     f"Down p = {dd.loc['DP140_Down'].P:.2g}, Up p = {dd.loc['DP140_Up'].P:.2g}; with the expressed background p = {b.loc['DP140_loss'].P:.2g}, conditioned on the expressed genes p = {c.loc['DP140_loss'].P:.2g}; "
                     f"empirical p against {len(rr):,} detection-matched random sets {pe:.2g}")
    e = pd.read_csv(f"{SC}/ctrl_noMHC/empirical_p.tsv", sep="\t"); e = e[e.set == "DP140_loss"].set_index("trait")
    for t in ("ASD", "BD"):
        ck.eq(f"{t}: empirical p recomputed = empirical_p.tsv", round(emp[t], 4), round(float(e.loc[t, "p_empirical"]), 4), src="ctrl_noMHC/empirical_p.tsv")
    magma = {"Analysis": "MAGMA competitive gene-set test", "Role": "Downstream analysis of the primary signature", "Figure": "Figure S15D, Figure S15E", "Unit": "Gene",
             "Software call and parameters": "MAGMA v1.10 competitive gene-set analysis on the gene analyses of the three GWAS (NCBI37.3 gene locations), with the extended MHC region (chr6:25–34 Mb) excluded through gene-exclude; mouse genes mapped to human Entrez identifiers through MGI strict one-to-one orthology. "
                                             "Controls: the expressed genes as background, conditioning on the expressed genes, and 1,000 random gene sets matched on detection",
             "Input gene set or ranking": f"{NC['cw']}-gene cell-wise signature and its {NC['cw_down']} lower and {NC['cw_up']} higher genes",
             "Tested universe and counts": f"Expressed background {S['universe']:,} genes, {S['universe_with_strict_entrez']:,} with an MGI strict Entrez identifier; signature genes in the NCBI37.3 gene locations {S['strict_entrez_in_gene_loc']['all']} of {NC['cw']}. " + "; ".join(parts),
             "Adjustment": "None (three GWAS reported separately; the empirical p accounts for detection)"}
    if stt is None:
        T02S = json.load(open(T02S_F))
        stt = {t: one(Check("tmp"), t, d["group"], d["run"], T02S)[1] for t, d in TR.items()}
    scd = {"Analysis": "scDRS", "Role": "Downstream analysis of the primary signature", "Figure": "Figure S15A, Figure S15B, Figure S15C", "Unit": "Nucleus scores aggregated by cell type",
           "Software call and parameters": "scDRS 1.0.2 compute-score (mouse h5ad of the analysis nuclei, raw counts, mean_var control matching, vs weights, 10,000 control gene sets) and perform-downstream by cell type",
           "Input gene set or ranking": "Top 500 human genes by MAGMA z per GWAS (MHC region removed), mapped through MGI strict one-to-one orthology",
           "Tested universe and counts": "; ".join(f"{TR[t]['long'] if t != 'ASD' else 'ASD'}: {stt[t]['n_gene']} of the 500 genes scored in {stt[t]['n_cell']:,} nuclei" for t in TR),
           "Adjustment": "Benjamini–Hochberg across the 20 cell types within each GWAS"}
    return {"MAGMA competitive gene-set test": magma, "scDRS": scd}


def _obj(df):
    df = df.astype(object)
    return df.where(df.notna(), None)
