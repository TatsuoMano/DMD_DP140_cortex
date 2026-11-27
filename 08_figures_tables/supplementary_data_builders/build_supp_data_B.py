#!/usr/bin/env python3.13
"""Build Supplementary Data 7-13 (manuscript build, v3) from the primary data.

Run:  python3.13 build_supp_data_B.py
Writes candidate/supplementary_data/Supplementary_Data_{7..13}.xlsx and v3/supp_data_manifest_B.json.
Every number is read from a primary file (Analysis/, Figures/figures_for_final/) or computed from one.
Descriptive rows of Supplementary Data 11 and 12 (datasets, software calls) are copied from the text
of gen/gen2_supp_package.md and listed as such in the manifest. Values checked against the manuscript
(candidate/manuscript_nc_trial_v2.md), the lookup reports (lookup/found_G*.md), the specification
(gen/gen2_supp_package.md) and the current manuscript (Doc/manuscript.md) are asserted; the number
of checks per file is written to the manifest.
Read-only on everything outside v3/ and candidate/supplementary_data/.
"""
import sys
sys.dont_write_bytecode = True
import os, re, csv, json, ast, math, zipfile, datetime, collections, importlib
import numpy as np
import pandas as pd
from scipy import stats
import xlsxwriter

R = (os.environ["DMD_ROOT"])
A = f"{R}/Analysis"
RI = f"{A}/2026-04-27_results_inventory"
NR = f"{R}/Manuscript/Reviews/nc_rebuild_2026-09-28"
OUTDIR = f"{NR}/candidate/supplementary_data"
MANIFEST = f"{NR}/v3/supp_data_manifest_B.json"
os.makedirs(OUTDIR, exist_ok=True)

TEXT = {
    "candidate": open(f"{NR}/candidate/manuscript_nc_trial_v2.md").read(),
    "lookup": "\n".join(open(f"{NR}/lookup/found_G{i}.md").read() for i in range(1, 6)),
    "spec": open(f"{NR}/gen/gen2_supp_package.md").read(),
    "current": open(f"{R}/Manuscript/Doc/manuscript.md").read(),
    "methodsB": open(f"{NR}/gen/gen2_methods_B.md").read(),
    "v3": open(f"{NR}/candidate/manuscript_nc_trial_v3.md").read(),
}
MINUS = "−"


def bib_short(key):
    """'First-author et al., year, journal' from the entry of Manuscript/References/refs.bib (X-03)."""
    bib = open(f"{R}/Manuscript/References/refs.bib", encoding="utf-8").read()
    ent = re.search(r"@\w+\{" + re.escape(key) + r",(.*?)\n\}", bib, re.S).group(1)
    fld = lambda k: re.search(r"\b" + k + r"\s*=\s*\{(.*?)\},?\s*\n", ent, re.S).group(1)
    first = fld("author").split(" and ")[0].split(",")[0].strip()
    return f"{first} et al., {fld('year')}, {fld('journal')}"


BIB_TIAN = bib_short("tian2022klf7")
assert BIB_TIAN == "Tian et al., 2022, Int J Mol Sci", BIB_TIAN
DCOL = "Cohen's d (mdx23 against mdx52)"


def m(x, fmt):
    """Format with the manuscript's minus sign."""
    s = format(x, fmt)
    return s.replace("-", MINUS)


class Check:
    def __init__(self, name):
        self.name, self.n, self.by = name, 0, collections.Counter()

    def txt(self, s, where="candidate"):
        """Assert that a string built from computed values appears in a source text."""
        assert s in TEXT[where], f"[{self.name}] not found in {where}: {s!r}"
        self.n += 1; self.by[where] += 1

    def eq(self, label, got, exp, tol=0.0):
        """Assert agreement with a value from another primary output or a lookup table."""
        ok = (got == exp) if tol == 0 else abs(float(got) - float(exp)) <= tol
        assert ok, f"[{self.name}] {label}: got {got!r}, expected {exp!r}"
        self.n += 1; self.by["primary cross-check"] += 1


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = np.empty(n); prev = 1.0
    for i in range(n - 1, -1, -1):
        prev = min(prev, p[o[i]] * n / (i + 1)); q[o[i]] = prev
    return q


# ------------------------------------------------------------------------------------------------
# workbook writer (deterministic: fixed creation date; xlsxwriter writes fixed zip timestamps)
# ------------------------------------------------------------------------------------------------
FIXED = datetime.datetime(2026, 9, 29, 0, 0, 0)


def write_book(path, title, readme, sheets):
    wb = xlsxwriter.Workbook(path, {"nan_inf_to_errors": True})
    wb.set_properties({"title": title, "author": "", "company": "", "created": FIXED})
    bold = wb.add_format({"bold": True, "valign": "top", "text_wrap": True})
    wrap = wb.add_format({"text_wrap": True, "valign": "top"})
    fmts = {}

    def F(code):
        if code not in fmts:
            fmts[code] = wb.add_format({"num_format": code, "valign": "top"})
        return fmts[code]

    ws = wb.add_worksheet("README")
    ws.write_row(0, 0, ["Section", "Item", "Text"], bold)
    for i, (a, b, c) in enumerate(readme, start=1):
        ws.write_string(i, 0, a, wrap); ws.write_string(i, 1, b, wrap); ws.write_string(i, 2, c, wrap)
    ws.set_column(0, 0, 20); ws.set_column(1, 1, 38); ws.set_column(2, 2, 120)
    ws.freeze_panes(1, 0)
    for sh in sheets:
        ws = wb.add_worksheet(sh["name"])
        df = sh["df"]; nf = sh.get("numfmt", {})
        for j, c in enumerate(df.columns):
            ws.write_string(0, j, str(c), bold)
            ws.set_column(j, j, sh.get("widths", {}).get(c, max(12, min(45, len(str(c)) * 0.6 + 6))))
        for i, row in enumerate(df.itertuples(index=False), start=1):
            for j, v in enumerate(row):
                col = df.columns[j]
                if v is None:
                    continue
                if isinstance(v, (float, np.floating)) and math.isnan(v):
                    continue
                if isinstance(v, str):
                    if v == "":
                        continue
                    ws.write_string(i, j, v, wrap)
                elif isinstance(v, (bool, np.bool_)):
                    ws.write_string(i, j, "yes" if v else "no")
                elif isinstance(v, (int, np.integer)):
                    ws.write_number(i, j, int(v), F(nf.get(col, "0")))
                else:
                    ws.write_number(i, j, float(v), F(nf.get(col, "General")))
        ws.freeze_panes(1, 0)
    wb.close()


def readme_rows(title, sheets, unit, tests, abbrev, notes):
    rows = [("Title", "", title)]
    for sh in sheets:
        rows.append(("Sheet", sh["name"], sh["description"]))
    for sh in sheets:
        for c, d in sh["columns"]:
            rows.append(("Column", f"{sh['name']}: {c}", d))
    rows.append(("Independent unit", "", unit))
    for t in tests:
        rows.append(("Test", t[0], t[1]))
    rows.append(("Abbreviations", "", abbrev))
    for i, n in enumerate(notes, 1):
        rows.append(("Note", str(i), n))
    return rows


MAN = {"script": os.path.abspath(__file__), "files": []}


def finish(n, title, sheets, unit, tests, abbrev, notes, ck, from_ms=None, extra=None, points=None):
    assert points, f"description_points missing for Supplementary Data {n}"
    for sh in sheets:
        assert list(sh["df"].columns) == [c for c, _ in sh["columns"]], (sh["name"], list(sh["df"].columns))
    path = f"{OUTDIR}/Supplementary_Data_{n}.xlsx"
    write_book(path, title, readme_rows(title, sheets, unit, tests, abbrev, notes), sheets)
    MAN["files"].append(dict(
        file=path, title=title,
        sheets=[dict(name=sh["name"], description=sh["description"], n_rows=int(len(sh["df"])),
                     columns=[dict(name=c, definition=d) for c, d in sh["columns"]],
                     unit=sh.get("unit", unit), tests=sh.get("tests", [t[0] for t in tests]),
                     sources=sh["sources"], notes=sh.get("notes", [])) for sh in sheets],
        description_points=points, readme_notes=notes, from_manuscript_text=from_ms or [], asserts=ck.n,
        asserts_by_source=dict(ck.by), **(extra or {})))
    print(f"Supplementary_Data_{n}.xlsx: {len(sheets)} data sheets, {ck.n} checks")


# ================================================================================================
# Supplementary Data 7: scDRS and sequencing depth of the 20 cell types
# ================================================================================================
def sd7():
    ck = Check("SD7")
    S_GROUP = f"{A}/2026-09-24_scdrs_magma_mgi/results/group_g500_c10000_mgi.tsv"
    S_UMI = f"{A}/2026-09-15_pt_ct_markers/results/median_umi_by_celltype.csv"
    S_N = f"{A}/2026-09-15_pt_ct_markers/results/marker_detection_by_celltype.csv"
    S_SC = f"{A}/2026-09-28_r4_unverifiable/data/scdrs_contrib_depth.tsv"
    S_L14 = f"{NR}/lookup/L14_scdrs_supp_data7.tsv"
    S_FILT = f"{A}/2026-09-28_r4_unverifiable/scdrs_contrib_depth.py"
    S_LOG = f"{A}/2026-09-24_scdrs_magma_mgi/logs/03_compute_g500_c10000.log"
    g = pd.read_csv(S_GROUP, sep="\t").set_index("group")
    # scDRS filter of --flag-filter-data True, as re-implemented in the depth script, and the cell count in the scDRS log (item 9)
    ftxt = open(S_FILT).read()
    min_genes = int(re.search(r"keepc = ngc >= (\d+)", ftxt).group(1)); min_cells = int(re.search(r"keepg = ncell >= (\d+)", ftxt).group(1))
    logt = open(S_LOG).read()
    log_ncell = int(re.search(r"n_cell=(\d+), n_gene=\d+", logt).group(1)); n_gs = int(re.search(r"Trait=ASD, n_gene=(\d+)", logt).group(1))
    ck.eq("gene-set genes scored", n_gs, 438)
    ck.eq("scDRS cell filter", min_genes, 250); ck.eq("scDRS gene filter", min_cells, 50); ck.eq("scDRS log n_cell", log_ncell, 79314)
    umi = pd.read_csv(S_UMI).set_index("cell_type").median_umi.astype(float)
    nall = pd.read_csv(S_N).set_index("cell_type").n_cells.astype(int)
    lines = [l for l in open(S_SC).read().splitlines() if l and not l.startswith("#")]
    hdr = lines[0].split("\t"); sc = {}
    for l in lines[1:]:
        f = l.split("\t")
        if f[0] == "animal":
            break
        d = dict(zip(hdr, f)); sc[d["cell_type"]] = (int(d["n"]), float(d["umi_median"]))
    cts = sorted(g.index)
    assert set(cts) == set(umi.index) == set(nall.index) == set(sc)
    ck.eq("nuclei in object", int(nall.sum()), 83364)
    ck.eq("nuclei scored", int(g.n_cell.sum()), 79314)
    ck.eq("scored n per type = contrib table n", all(int(g.n_cell[c]) == sc[c][0] for c in cts), True)
    ck.eq("control gene sets", int(g.n_ctrl.iloc[0]), 10000)
    z = g.assoc_mcz.astype(float); p = g.assoc_mcp.astype(float)
    q = pd.Series(bh(p[cts].values), index=cts)
    rank = z.rank(ascending=False, method="first").astype(int)
    pn = [c for c in cts if c.startswith("PN_")]; ot = [c for c in cts if c not in pn]
    umis = pd.Series({c: sc[c][1] for c in cts})
    drank = umi.rank(ascending=False, method="first").astype(int)
    drank_s = umis.rank(ascending=False, method="first").astype(int)
    part = {c: min(ot, key=lambda o: (abs(umi[o] - umi[c]), o)) for c in pn}
    part_s = {c: min(ot, key=lambda o: (abs(umis[o] - umis[c]), o)) for c in pn}
    rho, prho = stats.spearmanr(umi[cts], z[cts])
    rho_s, prho_s = stats.spearmanr(umis[cts], z[cts])
    u, pmw = stats.mannwhitneyu(z[pn], z[ot], alternative="greater")
    above = sum(z[c] > z[part[c]] for c in pn); above_s = sum(z[c] > z[part_s[c]] for c in pn)
    # manuscript values
    ck.txt(f"mean Monte Carlo z {m(z[pn].mean(), '+.2f')} against {m(z[ot].mean(), '.2f')}, one-sided Mann–Whitney p=5.2×10⁻⁵")
    ck.eq("MW p", f"{pmw:.2g}", "5.2e-05")
    ck.txt(f"PN_L6_Htr2c ranked second of the 20 (Monte Carlo p={p['PN_L6_Htr2c']:.3f})")
    ck.eq("PN_L6_Htr2c rank", int(rank["PN_L6_Htr2c"]), 2)
    ck.txt(f"(q={q['PN_L6_IT']:.3f} against {q['PN_L6_Htr2c']:.2f}; Figure S15A)")
    ck.eq("PN_L6_IT only q<0.05", int((q < 0.05).sum()), 1)
    ck.txt(f"Spearman rho={rho:.2f}, p={prho:.3f}")
    ck.eq("six of six", above, 6); ck.txt("six of six pairs; Supplementary Data 7")
    ck.eq("IN_Vip rank", int(rank["IN_Vip"]), 6); ck.txt("IN_Vip ranking sixth")
    ck.txt(f"PN_L6_IT had a Monte Carlo z of {z['PN_L6_IT']:.2f} (p={p['PN_L6_IT']:.5f}, q={q['PN_L6_IT']:.3f})", "lookup")
    ck.txt(f"medians range from {umis.min():.0f} to {umis.max():,.0f}", "lookup")
    ck.txt(f"recomputed Spearman is rho={rho_s:.2f}, p={prho_s:.2f}", "lookup")
    ck.eq("Microglia depth rank", int(drank["Microglia"]), 2); ck.eq("Microglia score rank", int(rank["Microglia"]), 20)
    ck.eq("six of six, scored-nuclei depth", above_s, 6)
    ck.eq("depth max", umi.max(), 2240.0); ck.eq("depth min", umi.min(), 438.5)
    ck.eq("depth min is Pericyte", umi.idxmin(), "Pericyte")  # item B: 438.5 (439 when rounded in the text)
    ck.eq("scored nuclei = log", int(g.n_cell.sum()), log_ncell)
    ck.txt(f"(nuclei with at least {min_genes} detected genes and genes detected in at least {min_cells} nuclei), which left {int(g.n_cell.sum()):,} of the {int(nall.sum()):,} nuclei", "methodsB")
    ck.txt(f"median UMI count per cell type, taken over all {int(nall.sum()):,} nuclei of the Seurat object", "methodsB")
    # cross-check against the lookup table
    l14 = pd.read_csv(S_L14, sep="\t").set_index("cell_type")
    for c in cts:
        ck.eq(f"L14 z {c}", round(z[c], 4), float(l14.scdrs_mc_z[c]), 1e-4)
        ck.eq(f"L14 q {c}", q[c], float(l14.bh_q[c]), 1e-4)
        ck.eq(f"L14 depth rank {c}", int(drank[c]), int(l14.depth_rank[c]))
        ck.eq(f"L14 scored median {c}", umis[c], float(l14.median_umi_scored_nuclei[c]))
    cls = lambda c: "excitatory projection neuron" if c in pn else ("interneuron" if c.startswith("IN_") else "non-neuronal")
    rows = []
    for c in sorted(cts, key=lambda c: rank[c]):
        pc, ps = part.get(c), part_s.get(c)
        rows.append({
            "Cell type": c, "Class": cls(c),
            "Nuclei in the dataset (n)": int(nall[c]), "Nuclei scored by scDRS (n)": int(g.n_cell[c]),
            "Median UMI count per nucleus, all nuclei": float(umi[c]), "Rank by median UMI count, all nuclei": int(drank[c]),
            "Median UMI count per nucleus, scored nuclei": float(umis[c]), "Rank by median UMI count, scored nuclei": int(drank_s[c]),
            "scDRS score (Monte Carlo z)": float(z[c]), "Monte Carlo p": float(p[c]),
            "Benjamini–Hochberg q across the 20 cell types": float(q[c]), "Rank by score": int(rank[c]),
            "Nearest-depth non-projection type (all-nuclei medians)": pc or "",
            "Median UMI count of that type, all nuclei": float(umi[pc]) if pc else np.nan,
            "scDRS score of that type": float(z[pc]) if pc else np.nan,
            "Projection type scores above that type": (z[c] > z[pc]) if pc else None,
            "Nearest-depth non-projection type (scored-nuclei medians)": ps or "",
        })
    df = pd.DataFrame(rows)
    cols = [
        ("Cell type", "Cell type of the mouse mPFC sci-RNA-seq3 data (Supplementary Data 3)."),
        ("Class", "Excitatory projection neuron (the six PN_* types), interneuron (IN_*), or non-neuronal."),
        ("Nuclei in the dataset (n)", "Nuclei of the cell type in the annotated Seurat object (83,364 nuclei in total)."),
        ("Nuclei scored by scDRS (n)", "Nuclei of the cell type that passed the scDRS cell filter (at least 250 detected genes) and were scored (79,314 in total)."),
        ("Median UMI count per nucleus, all nuclei", "Median of the UMI count per nucleus (Seurat nCount_RNA) over all nuclei of the cell type in the Seurat object. The depth sentence of the Results and the nearest-depth pairing use this column."),
        ("Rank by median UMI count, all nuclei", "Rank among the 20 cell types, 1 = deepest."),
        ("Median UMI count per nucleus, scored nuclei", "Median of the raw count sum per nucleus over the nuclei scored by scDRS (sensitivity; a different set of nuclei from the previous column)."),
        ("Rank by median UMI count, scored nuclei", "Rank among the 20 cell types by the scored-nuclei median, 1 = deepest."),
        ("scDRS score (Monte Carlo z)", "scDRS group-analysis association statistic (assoc_mcz): Monte Carlo z of the cell-type mean score against the 10,000 control gene sets."),
        ("Monte Carlo p", "scDRS Monte Carlo p of the cell-type association (assoc_mcp)."),
        ("Benjamini–Hochberg q across the 20 cell types", "Benjamini–Hochberg adjustment of the Monte Carlo p over the 20 cell types."),
        ("Rank by score", "Rank among the 20 cell types by the Monte Carlo z, 1 = highest."),
        ("Nearest-depth non-projection type (all-nuclei medians)", "For the six projection-neuron types only: the non-projection type whose all-nuclei median UMI count is closest."),
        ("Median UMI count of that type, all nuclei", "All-nuclei median UMI count of the nearest-depth type."),
        ("scDRS score of that type", "Monte Carlo z of the nearest-depth type."),
        ("Projection type scores above that type", "yes if the projection-neuron type has the higher Monte Carlo z."),
        ("Nearest-depth non-projection type (scored-nuclei medians)", "The same pairing computed on the scored-nuclei medians (sensitivity)."),
    ]
    sheet = dict(name="scDRS and depth", df=df, columns=cols,
                 description="One row per cell type (20 rows): scDRS score of the ASD GWAS gene set, Monte Carlo p and q, sequencing depth on two sets of nuclei, and the nearest-depth non-projection type of each projection-neuron type.",
                 numfmt={"scDRS score (Monte Carlo z)": "0.000", "scDRS score of that type": "0.000",
                         "Median UMI count per nucleus, all nuclei": "0.0", "Median UMI count per nucleus, scored nuclei": "0",
                         "Median UMI count of that type, all nuclei": "0.0"},
                 sources=[S_GROUP, S_UMI, S_N, S_SC, S_FILT, S_LOG])
    notes = [
        f"Two sets of nuclei are used. The median UMI counts marked 'all nuclei' are taken over all {int(nall.sum()):,} nuclei of the Seurat object, and the scDRS score is taken over the {int(g.n_cell.sum()):,} nuclei that pass the scDRS filter (nuclei with at least {min_genes} detected genes; genes detected in at least {min_cells} nuclei). The columns marked 'scored nuclei' repeat the depth on the scored set.",
        f"Median sequencing depth ranges from {umi.min():g} (Pericyte) to {umi.max():,.0f} (PN_L23_IT) UMI per nucleus over all {int(nall.sum()):,} nuclei, and from {umis.min():.0f} to {umis.max():,.0f} over the {int(g.n_cell.sum()):,} scored nuclei.",
        f"The scDRS score and the all-nuclei depth correlate at Spearman rho={rho:.2f} (p={prho:.3f}, 20 cell types); on the scored-nuclei depth rho={rho_s:.2f} (p={prho_s:.2f}).",
        f"Each projection-neuron type ranks above its nearest-depth non-projection type in {above} of 6 pairs on the all-nuclei depth and in {above_s} of 6 on the scored-nuclei depth.",
        f"The six projection-neuron types have a mean Monte Carlo z of {m(z[pn].mean(), '+.2f')} against {m(z[ot].mean(), '+.2f')} for the other 14 (one-sided Mann–Whitney U={u:.0f}, p={pmw:.2g}, cell types as the unit).",
        "Microglia rank second of the 20 by all-nuclei depth and last by score.",
        "The disease gene set is the top 500 human genes by MAGMA z score mapped through MGI strict one-to-one orthologs; 438 of the 500 pass the scDRS gene filter (detection in at least 50 nuclei) and are scored.",
    ]
    finish(7, "scDRS disease-relevance score and sequencing depth of the 20 mPFC cell types", [sheet],
           "Cell type (20 cell types from the same 12 animals); scDRS scores nuclei and summarizes them per cell type.",
           [("scDRS Monte Carlo test", "scdrs perform-downstream --group-analysis cell_type, 10,000 control gene sets; Benjamini–Hochberg across the 20 cell types."),
            ("Spearman rank correlation", "Score against median UMI count across the 20 cell types."),
            ("Mann–Whitney U test", "One-sided (projection-neuron types greater), six projection-neuron types against the other 14.")],
           "scDRS, single-cell disease relevance score; UMI, unique molecular identifier; GWAS, genome-wide association study; MAGMA, multi-marker analysis of genomic annotation; MGI, Mouse Genome Informatics; PN, projection neuron; IN, interneuron; IT, intratelencephalic; CT, corticothalamic; OPC, oligodendrocyte precursor cell; ODC, oligodendrocyte.",
           notes, ck, points=[
               "Title: scDRS disease-relevance score and sequencing depth of the 20 mPFC cell types (one data sheet, 'scDRS and depth').",
               "Rows: one per cell type of the mouse mPFC sci-RNA-seq3 data (20 rows), sorted by the scDRS score; statistical unit is the cell type.",
               f"Two sets of nuclei: median UMI count over all {int(nall.sum()):,} nuclei of the Seurat object; scDRS score over the {int(g.n_cell.sum()):,} nuclei passing the scDRS filter (at least {min_genes} detected genes per nucleus; genes detected in at least {min_cells} nuclei). Name both sets.",
               "Columns: class, nuclei in the dataset and nuclei scored, median UMI count and its rank on each set of nuclei, scDRS Monte Carlo z, Monte Carlo p, Benjamini–Hochberg q across the 20 cell types, rank by score, and for the six projection-neuron types the nearest-depth non-projection type with its depth and score.",
               f"Tests: scDRS Monte Carlo test against 10,000 control gene sets (Benjamini–Hochberg across 20 cell types); Spearman rank correlation of score with depth (rho={rho:.2f}, p={prho:.3f}); one-sided Mann–Whitney U test of the six projection-neuron types against the other 14 (p={pmw:.2g}).",
               f"Depth ranges from {umi.min():g} (Pericyte; 439 when rounded to an integer) to {umi.max():,.0f} (PN_L23_IT) UMI per nucleus on all nuclei; each projection-neuron type scores above its nearest-depth non-projection type in {above} of 6 pairs.",
               f"Disease gene set: top 500 human genes by MAGMA z score through MGI strict one-to-one orthologs, {int(g.n_ctrl.iloc[0]):,} control gene sets; {n_gs} of the 500 pass the gene filter.",
           ])


# ================================================================================================
# Supplementary Data 8: CellChat pathway ranking onto PN_L6_Htr2c
# ================================================================================================
def sd8():
    ck = Check("SD8")
    S_DELTA = f"{RI}/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv"
    S_L15 = f"{NR}/lookup/L15_cellchat_pathway_table.tsv"
    d = pd.read_csv(S_DELTA)
    assert set(d.target) == {"PN_L6_Htr2c"}
    d52 = d.delta52.notna(); d23 = d.delta23.notna(); j = d52 & d23
    ck.txt(f"Of the {int(d52.sum())} interactions scored onto PN_L6_Htr2c in the mdx52-versus-wild-type comparison, {int((d.delta52[d52] < 0).sum())} ({100*(d.delta52[d52] < 0).mean():.0f}%)")
    ck.txt(f"each of the {int(j.sum())} interactions scored in both contrasts")
    ck.txt(f"Scored counts: delta52 in {int(d52.sum())} rows ({int((d.delta52[d52] < 0).sum())} lower), delta23 in {int(d23.sum())}, both in {int(j.sum())}", "lookup")
    jj = d[j]
    t = jj.groupby("pathway_name").agg(n=("delta52", "size"), m23=("delta23", "mean"), m52=("delta52", "mean"))
    t["absc"] = t.m52.abs() - t.m23.abs(); t["sgn"] = t.m52 - t.m23
    t["r_abs"] = t.absc.rank(ascending=False, method="first").astype(int)
    t["r_sgn"] = t.sgn.rank(ascending=True, method="first").astype(int)
    n23 = d[d23].groupby("pathway_name").size(); n52 = d[d52].groupby("pathway_name").size()
    t = t.sort_values("r_abs")
    ck.eq("21 pathways", len(t), 21)
    c, gb, gl = t.loc["CADM"], t.loc["GABA-B"], t.loc["Glutamate"]
    ck.txt(f"(Dp140-specificity {c.absc:.3f}; mean Δ {m(c.m52, '.3f')} in mdx52 against {m(c.m23, '.3f')} in mdx23 across nine jointly scored interactions")
    ck.eq("CADM n", int(c.n), 9)
    ck.txt(f"({gb.absc:.3f}; mean Δ {m(gb.m52, '.3f')} against {m(gb.m23, '.3f')} across five interactions)")
    ck.eq("GABA-B n", int(gb.n), 5)
    ck.txt(f"({gl.absc:.3f}; {m(gl.m52, '.3f')} against {m(gl.m23, '.3f')} across {int(gl.n)} interactions")
    pr, nx = t.loc["PTPR"], t.loc["NRXN"]
    ck.txt(f"(mean Δ {m(pr.m52, '.3f')} against {m(pr.m23, '.3f')} across {int(pr.n)} interactions, and {m(nx.m52, '.3f')} against {m(nx.m23, '.3f')} across {int(nx.n)})")
    ck.txt(f"CADM {c.absc:.3f} (n={int(c.n)}), GABA-B {gb.absc:.3f} (n={int(gb.n)}) and glutamatergic input {gl.absc:.3f} (n={int(gl.n)})")
    ck.eq("CADM rank abs/sgn", (int(c.r_abs), int(c.r_sgn)), (1, 1)); ck.eq("GABA-B rank abs/sgn", (int(gb.r_abs), int(gb.r_sgn)), (2, 2))
    ck.txt("Ranking by the signed difference, mdx52 minus mdx23, also placed CADM and GABA-B first and second")
    top_a = set(t.index[t.r_abs <= 5]); top_s = set(t.index[t.r_sgn <= 5])
    ck.eq("shared top five", len(top_a & top_s), 4)
    lam = t.loc["LAMININ"]
    ck.eq("LAMININ ranks", (int(lam.r_sgn), int(lam.r_abs)), (3, 21))
    ck.txt(f"LAMININ −0.0256 (n=4; positive in mdx23 at +{lam.m23:.4f}, negative in mdx52 at {m(lam.m52, '.4f')})".replace("−0.0256", m(lam.sgn, ".4f")), "lookup")
    rev = [pw for pw in t.index if np.sign(t.m23[pw]) != np.sign(t.m52[pw])]
    ck.eq("sign-reversing pathways (item A)", sorted(rev), ["LAMININ", "PTPRM"])
    ck.eq("contrast on pathway means (item 10)", bool(np.allclose(t.absc, t.m52.abs() - t.m23.abs())), True)
    # Flrt2 -> Adgrl and Tenm -> Adgrl (checked here; the values belong to Source Data Fig. 6)
    fl = jj[(jj.ligand == "Flrt2") & jj.receptor.str.startswith("Adgrl")]
    te = jj[jj.ligand.str.startswith("Tenm") & jj.receptor.str.startswith("Adgrl")]
    ck.txt(f"The six Flrt2 → Adgrl interactions of the same pathway decreased by similar amounts in the two genotypes ({m(fl.delta52.mean(), '.3f')} against {m(fl.delta23.mean(), '.3f')}, difference {m(fl.delta52.mean()-fl.delta23.mean(), '.3f')}")
    ck.eq("Flrt2 n", len(fl), 6)
    ck.txt(f"Across the {len(te)} Tenm1–4 → Adgrl1–3 interactions scored in both genotypes, it did modestly (mean Δ {m(te.delta52.mean(), '.3f')} in mdx52 against {m(te.delta23.mean(), '.3f')} in mdx23, difference {m(te.delta52.mean()-te.delta23.mean(), '.3f')}")
    l15 = pd.read_csv(S_L15, sep="\t").set_index("pathway")
    for pw in t.index:
        ck.eq(f"L15 {pw} n", int(t.n[pw]), int(l15.n_joint[pw]))
        ck.eq(f"L15 {pw} abs", t.absc[pw], float(l15.abs_contrast[pw]), 1e-6)
        ck.eq(f"L15 {pw} ranks", (int(t.r_abs[pw]), int(t.r_sgn[pw])), (int(l15.rank_abs[pw]), int(l15.rank_signed[pw])))
    rows = []
    for pw in t.index:
        rows.append({
            "Pathway": pw,
            "Interactions scored in both genotypes (n)": int(t.n[pw]),
            "Interactions scored in mdx23 (n)": int(n23.get(pw, 0)),
            "Interactions scored in mdx52 (n)": int(n52.get(pw, 0)),
            "Mean Δ in mdx23 (mdx23 minus wild type)": float(t.m23[pw]),
            "Mean Δ in mdx52 (mdx52 minus wild type)": float(t.m52[pw]),
            "Absolute contrast |mean Δ mdx52| − |mean Δ mdx23|": float(t.absc[pw]),
            "Rank by the absolute contrast": int(t.r_abs[pw]),
            "Signed difference, mean Δ mdx52 − mean Δ mdx23": float(t.sgn[pw]),
            "Rank by the signed difference": int(t.r_sgn[pw]),
            "In the top five of both rankings": pw in (top_a & top_s),
            "Mean Δ of opposite sign in the two genotypes": pw in rev,
        })
    df = pd.DataFrame(rows)
    cols = [
        ("Pathway", "CellChatDB.mouse pathway annotation of the ligand-receptor pairs (Glutamate is the glutamatergic input of Figure 6B)."),
        ("Interactions scored in both genotypes (n)", "Interactions onto PN_L6_Htr2c (one ligand-receptor pair from one source cell type) with a communication probability change in both mdx23 and mdx52; the means below are taken over these."),
        ("Interactions scored in mdx23 (n)", "Interactions of the pathway with a change scored in mdx23 against wild type."),
        ("Interactions scored in mdx52 (n)", "Interactions of the pathway with a change scored in mdx52 against wild type."),
        ("Mean Δ in mdx23 (mdx23 minus wild type)", "Mean over the jointly scored interactions of the change in CellChat communication probability, mdx23 minus wild type."),
        ("Mean Δ in mdx52 (mdx52 minus wild type)", "Mean over the jointly scored interactions of the change in communication probability, mdx52 minus wild type."),
        ("Absolute contrast |mean Δ mdx52| − |mean Δ mdx23|", "Dp140-specificity of the pathway, computed from the two pathway means (not the mean of per-interaction contrasts)."),
        ("Rank by the absolute contrast", "1 = largest absolute contrast."),
        ("Signed difference, mean Δ mdx52 − mean Δ mdx23", "Difference of the two pathway means."),
        ("Rank by the signed difference", "1 = most negative signed difference (largest further decrease in mdx52)."),
        ("In the top five of both rankings", "yes if the pathway ranks in the top five by both the absolute contrast and the signed difference."),
        ("Mean Δ of opposite sign in the two genotypes", "yes if the pathway mean change is positive in one genotype and negative in the other."),
    ]
    sheet = dict(name="Pathway ranking", df=df, columns=cols,
                 description="One row per CellChat pathway with at least one interaction onto PN_L6_Htr2c scored in both genotypes (21 rows), sorted by the absolute contrast.",
                 numfmt={k: "0.0000" for k in df.columns if k.startswith(("Mean", "Absolute", "Signed"))},
                 sources=[S_DELTA])
    shared = ", ".join(pw for pw in t.index if pw in (top_a & top_s))
    notes = [
        "The pathway contrasts were computed from the pathway mean Δ of each genotype, |mean Δ_mdx52| − |mean Δ_mdx23| and mean Δ_mdx52 − mean Δ_mdx23, over the interactions scored in both genotypes.",
        f"Four of the top five pathways are shared between the two rankings ({shared}); LAMININ is third by the signed difference and last of 21 by the absolute contrast.",
        f"The mean change has opposite signs in the two genotypes in {len(rev)} pathways: " + "; ".join(
            f"{pw} ({m(t.m23[pw], '+.4f')} in mdx23, {m(t.m52[pw], '+.4f')} in mdx52; rank {int(t.r_sgn[pw])} by the signed difference, {int(t.r_abs[pw])} by the absolute contrast)" for pw in rev) + ".",
        f"Of the {int(d52.sum())} interactions scored in mdx52 against wild type, {int((d.delta52[d52] < 0).sum())} were lower in mdx52; {int(d23.sum())} were scored in mdx23 and {int(j.sum())} in both.",
        "CellChat was run once per genotype on the pooled nuclei of four animals, so the rankings are descriptive and carry no inferential statistics.",
    ]
    finish(8, "CellChat pathways onto PN_L6_Htr2c ranked according to the absolute and the signed contrast", [sheet],
           "Ligand-receptor interaction (one pair from one source cell type onto PN_L6_Htr2c), from one CellChat fit per genotype on nuclei pooled over four animals; no animal-level replication.",
           [("None", "Descriptive ranking; no test.")],
           "CellChat, cell–cell communication inference; Δ, change in communication probability from wild type; CADM, cell adhesion molecule; GABA-B, γ-aminobutyric acid type B receptor; NCAM, neural cell adhesion molecule; ADGRL, adhesion G protein-coupled receptor L (latrophilin); NRXN, neurexin; PTPR, receptor-type protein tyrosine phosphatase.",
           notes, ck, extra={"sign_reversing_pathways": rev}, points=[
               "Title: CellChat pathways onto PN_L6_Htr2c ranked according to the absolute and the signed contrast (one data sheet, 'Pathway ranking').",
               f"Rows: one per CellChat pathway with at least one interaction onto PN_L6_Htr2c scored in both genotypes ({len(t)} rows), sorted by the absolute contrast; the unit is the ligand–receptor interaction (one pair from one source cell type), from one CellChat fit per genotype on nuclei pooled over four animals.",
               "Columns: interactions scored in both genotypes, in mdx23, and in mdx52; mean Δ (change in communication probability from wild type) in each genotype over the jointly scored interactions; the absolute contrast and its rank; the signed difference and its rank; flags for the shared top five and for opposite signs.",
               "State that both contrasts are taken on pathway means over the jointly scored interactions: absolute contrast |mean Δ_mdx52| − |mean Δ_mdx23|, signed difference mean Δ_mdx52 − mean Δ_mdx23 (not means of per-interaction contrasts).",
               f"CADM and GABA-B rank first and second by both contrasts; four of the top five are shared ({shared}).",
               "Write 'the pathways whose change reverses sign' (plural): LAMININ and PTPRM have mean Δ of opposite sign in the two genotypes; LAMININ is third by the signed difference and last by the absolute contrast. Do not write 'the one pathway'.",
               "No test: the rankings are descriptive (no animal-level replication).",
           ])
    return rev


# ================================================================================================
# Supplementary Data 9: regulon analysis
# ================================================================================================
def sd9():
    ck = Check("SD9")
    S_ALL = f"{A}/2026-09-28_regulon_depth/results/regulon_depth_all.tsv"
    S_LOO = f"{A}/2026-09-28_regulon_depth/results/A12_leave_one_animal_out.tsv"
    S_DEP = f"{A}/2026-09-28_regulon_depth/results/animal_depth.tsv"
    S_LIM = f"{RI}/F6_SCENIC/F6_limma_dp140_regulon_stats.csv"
    S_REG = f"{RI}/F6_SCENIC/mouse_regulons.csv"
    S_S2 = f"{A}/2026-09-01_scenic_power/results/S2_prespecified_TF_test.csv"
    S_S3 = f"{A}/2026-09-01_scenic_power/results/S3_detection_limit.csv"
    S_C4 = f"{A}/2026-09-01_crossspecies_mgi/results/C4_TF_overlap_concordance.csv"
    S_C1 = f"{A}/2026-09-01_crossspecies_mgi/results/C1_tf_orthology_mgi.csv"
    S_SUM = f"{A}/2026-09-01_crossspecies_mgi/results/summary.txt"
    S_C3 = f"{RI}/F6_SCENIC/C3_human_diff.csv"
    S_C2 = f"{RI}/F6_SCENIC/C2_mouse_diff_regulon_perm.csv"
    S_HOM = f"{RI}/public_gene_lists/MGI/HOM_MouseHumanSequence.rpt"
    S_TIERS = f"{A}/2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv"
    S_PB = f"{A}/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"
    S_136 = f"{RI}/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"
    S_SF = f"{RI}/public_gene_lists/SFARI/sfari_gene_20260428.csv"
    S_VEL = f"{A}/2026-09-03_full_reaudit/L_panel_data/data/velmeshev_L56_modules.csv"
    st = pd.read_csv(S_ALL, sep="\t")
    lim = pd.read_csv(S_LIM).set_index("regulon")
    ck.eq("192 regulons", len(st), 192)
    st = st.set_index("regulon")
    L = lim.reindex(st.index)
    ck.eq("regulon sets identical", L["P.Value"].notna().all(), True)
    # regulon_depth_all.tsv stores 6 significant digits; take the primary statistics at full precision from the limma output
    for a_, b_ in [("un_p", "P.Value"), ("un_q", "adj.P.Val"), ("un_t", "t"), ("un_logFC", "logFC")]:
        ck.eq(f"limma {b_} reproduced", bool(((st[a_] - L[b_]).abs() <= 1e-5 * L[b_].abs().clip(lower=1e-3)).all()), True)
        st[a_] = L[b_].values
    # targets
    raw = pd.read_csv(S_REG, skiprows=3, header=None)
    raw.columns = ["TF", "Motif", "AUC", "NES", "MotifSimQ", "OrthID", "Annot", "Context", "TargetGenes", "RankAtMax"]
    tt = {}
    for _, r in raw.iterrows():
        tt.setdefault(r["TF"], set()).update(g for g, _ in ast.literal_eval(r["TargetGenes"]))
    tiers = pd.read_csv(S_TIERS); pb = pd.read_csv(S_PB).drop_duplicates("gene")
    s2g = {g.upper(): g for g in pb.gene}; PB50 = {s2g[g] for g in tiers.gene}
    f3 = pd.read_csv(S_136); S136 = set(f3.loc[f3.dp140_effect.isin(["DP140_loss_Down", "DP140_loss_Up"]), "gene"])
    sf = pd.read_csv(S_SF); SF = {x.upper() for x in sf.loc[sf["gene-score"].isin([1, 2]), "gene-symbol"].dropna()}
    ck.eq("PB50", len(PB50), 50); ck.eq("S136", len(S136), 136)
    tfname = lambda r: r.replace("(+)", "")
    ck.eq("every regulon has targets", all(tfname(r) in tt for r in st.index), True)
    # test family
    s3 = dict(csv.reader(open(S_S3)))
    p = st.un_p.values; n = len(p)
    nom = st[st.un_p < 0.05]
    ck.txt(f"Thirteen regulons changed at nominal p<0.05 (Figure 7A), against {0.05*n:.1f} expected by chance")
    ck.eq("13 nominal", len(nom), 13)
    ks = stats.kstest(p, "uniform")
    ck.txt(f"Kolmogorov–Smirnov D={ks.statistic:.3f}, p={ks.pvalue:.3f}")
    ck.eq("KS vs stored", (f"{ks.statistic:.3f}", f"{ks.pvalue:.3f}"), (s3["KS_uniformity_D"], s3["KS_uniformity_p"]))
    qmin = st.un_q.min()
    ck.txt(f"(minimum q={qmin:.3f}; Figure 7A)")
    pi0 = min(1.0, (p > 0.5).sum() / (n * 0.5)); storey = pi0 * st.un_q
    ck.txt(f"(minimum q={storey.min():.2f}; Supplementary Data 9)")
    ck.eq("pi0 stored", f"{pi0:.3f}", s3["storey_pi0_lambda0.5"]); ck.eq("storey min q stored", f"{storey.min():.3f}", s3["storey_min_q_lambda0.5"])
    ck.txt(f"null proportion 0.85 estimated at λ=0.5; minimum q=0.46", "lookup")
    # item 12: Storey q named with its values (Methods gives the procedure only)
    ck.eq("Storey pi0 (item 12)", f"{pi0:.3f}", "0.854"); ck.eq("minimum BH q (item 12)", f"{qmin:.3f}", "0.544")
    ck.eq("minimum Storey q (item 12)", f"{storey.min():.3f}", "0.464"); ck.eq("Storey q = pi0 x BH q", bool(np.allclose(storey, pi0 * st.un_q)), True)
    ck.txt("the null proportion was estimated using the Storey method at λ=0.5, with Storey q values obtained as the Benjamini–Hochberg q multiplied by this estimate", "methodsB")
    # moderated df: limma posterior df = residual df + prior df; residual df 6, prior d0 from summary
    summ = open(f"{A}/2026-09-28_regulon_depth/results/summary.txt").read()
    dftot = float(re.search(r"unadjusted: d0 ([\d.]+), s0\^2 [\deE.+-]+, df.total ([\d.]+)", summ).group(2))
    d0 = float(re.search(r"unadjusted: d0 ([\d.]+)", summ).group(1))
    tcrit = stats.t.ppf(1 - 0.05 / (2 * n), dftot)
    tmax = st.un_t.abs().max(); tmax_reg = tfname(st.un_t.abs().idxmax())
    ck.eq("largest t stored", f"{tmax:.2f} ({tmax_reg})", s3["largest_observed_t"])
    se = (st.un_logFC / st.un_t).abs()
    ck.eq("median |logFC| stored", f"{st.un_logFC.abs().median():.5f}", s3["median_abs_logFC"])
    ck.eq("median SE stored", f"{se.median():.5f}", s3["median_SE"])
    n_req = next(k for k in range(4, 50) if tmax * math.sqrt(k / 4) >= stats.t.ppf(1 - 0.05 / (2 * n), 2 * k - 2 + d0))
    ck.txt(f"| Moderated degrees of freedom of the empirical-Bayes fit | {dftot:.2f} |", "spec")
    ck.txt(f"| Moderated t required for Bonferroni significance across 192 regulons | {tcrit:.2f} |", "spec")
    ck.txt(f"| Largest observed moderated t | {tmax:.2f} ({tmax_reg}) |", "spec")
    ck.txt(f"| Median absolute logFC and median standard error | {st.un_logFC.abs().median():.4f} and {se.median():.4f} |", "spec")
    ck.eq("about eight mice", n_req, 8)
    family = pd.DataFrame([
        ("Regulons tested", n, "", "mdx23 vs mdx52, four mice per genotype"),
        ("Residual degrees of freedom", 6, "", "Two groups of four mice"),
        ("Prior degrees of freedom of the empirical-Bayes fit", d0, "", ""),
        ("Moderated degrees of freedom of the empirical-Bayes fit", dftot, "", "Residual plus prior degrees of freedom"),
        ("Moderated t required for Bonferroni significance across the regulons", tcrit, "", "Two-sided, α=0.05/192"),
        ("Largest observed absolute moderated t", float(tmax), tmax_reg, ""),
        ("Regulons at nominal p<0.05", len(nom), "", ""),
        ("Regulons expected at p<0.05 under the null", 0.05 * n, "", "0.05 × 192"),
        ("Kolmogorov–Smirnov D of the p values against uniformity", ks.statistic, "", ""),
        ("Kolmogorov–Smirnov p", ks.pvalue, "", ""),
        ("Storey estimate of the null proportion (λ=0.5)", pi0, "", "Number of p>0.5 divided by 0.5 × 192"),
        ("Minimum Benjamini–Hochberg q", float(qmin), tfname(st.un_q.idxmin()), ""),
        ("Minimum Storey q", float(storey.min()), tfname(storey.idxmin()), "Storey null proportion × Benjamini–Hochberg q"),
        ("Median absolute logFC (AUCell units)", float(st.un_logFC.abs().median()), "", ""),
        ("Median standard error of the logFC (AUCell units)", float(se.median()), "", "|logFC| / |moderated t|"),
        ("Mice per genotype at which the largest t would clear Bonferroni correction if t scaled with the square root of sample size", n_req, "", "Illustration, not a power calculation; degrees of freedom 2n − 2 plus the prior degrees of freedom"),
    ], columns=["Quantity", "Value", "Regulon", "Definition"])
    # all regulons sheet
    allr = pd.DataFrame({
        "Regulon": [tfname(r) for r in st.index],
        "Predicted targets (n)": [len(tt[tfname(r)]) for r in st.index],
        "Mean AUCell, wild type": st.mean_WT.values, "Mean AUCell, mdx23": st.mean_mdx23.values, "Mean AUCell, mdx52": st.mean_mdx52.values,
        "logFC (mdx23 minus mdx52)": st.un_logFC.values, "Cohen's d (mdx23 against mdx52)": st.un_d.values,
        "Moderated t": st.un_t.values, "Empirical-Bayes p": st.un_p.values,
        "Benjamini–Hochberg q (192 regulons)": st.un_q.values, "Storey q": storey.values,
        "Nominal candidate (p<0.05)": (st.un_p < 0.05).values,
        "Depth-adjusted effect, 8 mice": st.A8_coef.values, "Depth-adjusted p, 8 mice": st.A8_p.values, "Depth-adjusted q, 8 mice": st.A8_q.values,
        "Depth-adjusted effect, 12 mice": st.A12_coef.values, "Depth-adjusted p, 12 mice": st.A12_p.values, "Depth-adjusted q, 12 mice": st.A12_q.values,
    }).sort_values(["Empirical-Bayes p", "Regulon"]).reset_index(drop=True)
    # candidates
    hv_padj = float(pb.set_index("gene").loc["Hivep2", "padj"])
    ck.txt(f"The *Hivep2* transcript did not reach animal-level significance (padj={hv_padj:.3f}")
    rows = []; ordering = []
    for r, x in nom.sort_values("un_p").iterrows():
        tf = tfname(r); tg = tt[tf]
        a = sorted(tg & PB50); b = sorted(tg & S136)
        strict = x.mean_WT > x.mean_mdx23 > x.mean_mdx52
        if strict: ordering.append(tf)
        note = ""
        if tf == "Klf7":
            note = f"Krüppel-like factor 7, an ASD-associated gene ({BIB_TIAN})."
        if tf == "Hivep2":
            note = ("All 19 predicted targets: " + ", ".join(sorted(tg)) +
                    f". The target set includes Hivep2 itself (a predicted self-target edge, not measured auto-regulation) and Thrb. Hivep2 is a SFARI Score 1 gene; its transcript padj in the pseudo-bulk mdx23 vs mdx52 contrast is {hv_padj:.3f}.")
        rows.append({"Candidate regulon": tf, "Cohen's d (mdx23 against mdx52)": x.un_d, "Empirical-Bayes p": x.un_p,
                     "Benjamini–Hochberg q": x.un_q, "Mean AUCell, wild type": x.mean_WT, "Mean AUCell, mdx23": x.mean_mdx23,
                     "Mean AUCell, mdx52": x.mean_mdx52, "Strict wild type > mdx23 > mdx52 ordering": bool(strict),
                     "Predicted targets (n)": len(tg), "Targets among the 50 pseudo-bulk genes (n)": len(a),
                     "Targets among the 50 pseudo-bulk genes": ", ".join(a),
                     "SFARI Score 1+2 targets among the 50": ", ".join(g for g in a if g.upper() in SF),
                     "Targets in the 136-gene cell-wise signature (n)": len(b),
                     "Targets in the 136-gene cell-wise signature": ", ".join(b), "Note": note})
    cand = pd.DataFrame(rows)
    C = cand.set_index("Candidate regulon")
    z148 = C.loc["Zfp148"]
    ck.txt(f"five of its {int(z148['Predicted targets (n)'])} targets among the 50 and {int(z148['Targets in the 136-gene cell-wise signature (n)'])} in the cell-wise signature")
    ck.eq("Zfp148 PB50", z148["Targets among the 50 pseudo-bulk genes"], "Cacng2, Iqgap2, Lrrk2, Maml3, Pde10a")
    ck.txt("5: Cacng2, Iqgap2, Lrrk2, Maml3, Pde10a", "lookup")
    ck.txt(f"The Zfp148 regulon was less active in mdx52 than in mdx23 (Cohen's d={z148[DCOL]:.2f}, empirical-Bayes p={z148['Empirical-Bayes p']:.3f}")
    counts = {tf: int(C.loc[tf, "Targets among the 50 pseudo-bulk genes (n)"]) for tf in C.index}
    ck.txt(f"Zfp148 {counts['Zfp148']} targets, Klf7 {counts['Klf7']}, Thra {counts['Thra']}, Elk3, Fos and Hdac2 one each")
    ck.eq("Elk3/Fos/Hdac2 one each", (counts["Elk3"], counts["Fos"], counts["Hdac2"]), (1, 1, 1))
    ck.eq("six with targets", sum(v > 0 for v in counts.values()), 6); ck.txt("Six of the 13 nominal candidates had predicted targets among the 50 genes")
    ck.txt("| Klf7 | *Gpc6*, *Hivep1*, *Maml3*, *Trim2* |", "spec"); ck.eq("Klf7 targets", C.loc["Klf7", "Targets among the 50 pseudo-bulk genes"], "Gpc6, Hivep1, Maml3, Trim2")
    ck.txt("3: Cdyl2, Gpc6, Large1", "lookup"); ck.eq("Thra targets", C.loc["Thra", "Targets among the 50 pseudo-bulk genes"], "Cdyl2, Gpc6, Large1")
    ck.eq("Elk3", C.loc["Elk3", "Targets among the 50 pseudo-bulk genes"], "Sgsm1"); ck.eq("Fos", C.loc["Fos", "Targets among the 50 pseudo-bulk genes"], "Egr3")
    ck.eq("Hdac2", C.loc["Hdac2", "Targets among the 50 pseudo-bulk genes"], "Pde10a")
    hv = C.loc["Hivep2"]
    ck.txt(f"mean activity {hv['Mean AUCell, wild type']:.2f}, {hv['Mean AUCell, mdx23']:.2f}, and {hv['Mean AUCell, mdx52']:.2f} in wild type, mdx23, and mdx52; Cohen's d={hv[DCOL]:.2f}, p={hv['Empirical-Bayes p']:.3f}")
    ck.txt(f"none of its {int(hv['Predicted targets (n)'])} predicted targets was among the 50 genes")
    ck.eq("Hivep2 targets include Hivep2 and Thrb", {"Hivep2", "Thrb"} <= tt["Hivep2"], True)
    dec = int((nom.un_d > 0).sum()); inc = int((nom.un_d < 0).sum())
    ck.txt(f"Seven of the 13 decreased in activity at the Dp140-loss step and six increased"); ck.eq("7 dec 6 inc", (dec, inc), (7, 6))
    ck.eq("strict ordering", sorted(ordering), ["Hdac2", "Hivep2", "Thra", "Zfp148"]); ck.txt("only in Hdac2, Hivep2, Thra, and Zfp148")
    dep = pd.read_csv(S_DEP, sep="\t"); ck.txt(f"In the {int(dep.n_nuclei.sum()):,} PN_L6_Htr2c nuclei, SCENIC returned {n} regulons")
    # sensitivity models
    def model_row(label, mice, terms, pre):
        pc, qc = f"{pre}_p", f"{pre}_q"
        nomm = set(st.index[st[pc] < 0.05]); kept = nomm & set(nom.index); new = sorted(tfname(r) for r in nomm - set(nom.index))
        eff = "un_logFC" if pre == "un" else f"{pre}_coef"
        return {"Model": label, "Mice (n)": mice, "Model terms": terms,
                "Regulons at nominal p<0.05 (n)": len(nomm), "Primary candidates still at nominal p<0.05 (n of 13)": len(kept),
                "Primary candidates no longer at nominal p<0.05": ", ".join(sorted(tfname(r) for r in set(nom.index) - nomm)),
                "Regulons newly at nominal p<0.05": ", ".join(new),
                "Minimum Benjamini–Hochberg q": float(st[qc].min()), "Regulon with the minimum q": tfname(st[qc].idxmin()),
                "Regulons at q<0.05": ", ".join(sorted(tfname(r) for r in st.index[st[qc] < 0.05])),
                "Hivep2 effect (AUCell units)": abs(float(st.loc["Hivep2(+)", eff])), "Hivep2 p": float(st.loc["Hivep2(+)", pc]),
                "Hivep2 q": float(st.loc["Hivep2(+)", qc]), "Zfp148 p": float(st.loc["Zfp148(+)", pc]),
                "Zfp142 p": float(st.loc["Zfp142(+)", pc])}
    sens = pd.DataFrame([
        model_row("Primary: mdx23 vs mdx52", 8, "Genotype", "un"),
        model_row("Per-animal sequencing depth as a covariate", 8, "Genotype + log10 median UMI count per nucleus", "A8"),
        model_row("Wild-type mice added to the depth-adjusted model", 12, "Genotype (three levels) + log10 median UMI count per nucleus; mdx23 vs mdx52 coefficient", "A12"),
    ])
    loo = pd.read_csv(S_LOO, sep="\t"); loo = loo[loo.dropped != "none"]
    hl = loo[loo.regulon == "Hivep2(+)"]; sl = loo[loo.regulon == "Smad1(+)"]
    sens["Leave-one-animal-out refits with q<0.05 (Hivep2; Smad1)"] = ["", "", f"{int((hl.q < 0.05).sum())} of {len(hl)}; {int((sl.q < 0.05).sum())} of {len(sl)}"]
    S = sens.set_index("Model")
    a8 = S.loc["Per-animal sequencing depth as a covariate"]; a12 = S.loc["Wild-type mice added to the depth-adjusted model"]
    ck.txt(f"although it fell from {S.iloc[0]['Hivep2 effect (AUCell units)']:.3f} to {a8['Hivep2 effect (AUCell units)']:.3f} AUCell units (p=7×10⁻⁴)")
    ck.eq("A8 Hivep2 p", f"{a8['Hivep2 p']:.0e}", "7e-04")
    ck.txt(f"all candidates but Zfp148 (p={a8['Zfp148 p']:.3f}) and Zfp142 (p={a8['Zfp142 p']:.2f}) stayed at nominal p<0.05")
    ck.eq("A8 kept 11", int(a8["Primary candidates still at nominal p<0.05 (n of 13)"]), 11)
    ck.eq("A8 five added", len(a8["Regulons newly at nominal p<0.05"].split(", ")), 5); ck.txt("five other regulons reached it")
    ck.txt(f"no regulon passed Benjamini–Hochberg correction (minimum q={a8['Minimum Benjamini–Hochberg q']:.2f}; Supplementary Data 9)")
    ck.eq("A8 min q regulon", a8["Regulon with the minimum q"], "Hivep2")
    ck.txt(f"Hivep2 and Smad1 reached q={a12['Hivep2 q']:.3f}, which held in {int((hl.q < 0.05).sum())} of {len(hl)} leave-one-animal-out refits")
    ck.eq("A12 q<0.05 set", a12["Regulons at q<0.05"], "Hivep2, Smad1")
    # prespecified TFs
    s2 = pd.read_csv(S_S2)
    s2["Bonferroni-adjusted p within the family"] = [min(1.0, x * s2.regulon_constructed.eq("yes").sum()) if x == x else np.nan for x in s2["P.Value"]]
    pre_df = pd.DataFrame({"Transcription factor": s2.TF, "Exists as a regulon after cisTarget motif filtering": s2.regulon_constructed.eq("yes"),
                           "logFC (mdx23 minus mdx52)": s2.logFC, "Empirical-Bayes p": s2["P.Value"],
                           "Benjamini–Hochberg q within the family": s2.BH_q_within_prespecified_family,
                           "Bonferroni-adjusted p within the family": s2["Bonferroni-adjusted p within the family"]})
    for tf in ["Tcf4", "Pou3f2", "Satb2"]:
        ck.eq(f"prespecified {tf} p matches primary", float(s2.set_index("TF").loc[tf, "P.Value"]), float(st.loc[f"{tf}(+)", "un_p"]), 5e-4)
    sat = s2.set_index("TF").loc["Satb2"]
    ck.txt(f"the smallest p among them was {sat['P.Value']:.3f} (Satb2")
    ck.txt(f"Satb2 at p={sat['P.Value']:.3f} (Benjamini–Hochberg q={sat.BH_q_within_prespecified_family:.3f} within the family of three; Bonferroni {sat['P.Value']*3:.3f})", "spec")
    # cross-species
    c4 = pd.read_csv(S_C4); c1 = pd.read_csv(S_C1); c3 = pd.read_csv(S_C3)
    rho_c = stats.spearmanr(c4.d_mouse_DP140_loss_step, c4.d_human_ASD_vs_Ctrl)
    ck.eq("47", len(c4), 47); ck.txt(f"(Spearman rho={m(rho_c.statistic, '.2f')}, p={rho_c.pvalue:.2f}) and agreed in direction for {int(c4.same_direction.sum())}")
    ck.txt(f"({len(c4)} of the 192 mouse regulons)")
    one2one = collections.defaultdict(lambda: {"mouse": [], "human": []})
    with open(S_HOM, encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            sym = (r["Symbol"] or "").strip()
            if sym:
                k = "mouse" if r["Common Organism Name"].startswith("mouse") else ("human" if r["Common Organism Name"].startswith("human") else None)
                if k: one2one[r["DB Class Key"]][k].append(sym)
    o2o = {v["mouse"][0]: v["human"][0] for v in one2one.values() if len(v["mouse"]) == 1 and len(v["human"]) == 1}
    human = dict(zip(c3.TF, c3.d_ASD_vs_Ctrl))
    mouse = {tfname(r): -float(x) for r, x in lim.logFC.items()}
    mvwt = {tfname(r): float(x) for r, x in pd.read_csv(S_C2).set_index("TF").d_mdx52_vs_WT.items()}
    def uni(src, mapfn):
        prs = [(k, mapfn(k), v, human[mapfn(k)]) for k, v in src.items() if mapfn(k) and mapfn(k) in human]
        return prs, stats.spearmanr([x[2] for x in prs], [x[3] for x in prs])
    cur, rc = uni(mouse, lambda k: o2o.get(k)); up, ru = uni(mouse, lambda k: k.upper())
    _, rw_c = uni(mvwt, lambda k: o2o.get(k)); _, rw_u = uni(mvwt, lambda k: k.upper())
    ck.eq("recomputed curated rho = C4", round(rc.statistic, 6), round(rho_c.statistic, 6))
    ck.txt(f"(rho={m(ru.statistic, '.2f')}, p={ru.pvalue:.2f}, {len(up)} factors)")
    ck.txt(f"(rho={m(rw_c.statistic, '.2f')} and {m(rw_u.statistic, '.2f')} under the two mappings")
    mapped = c1[c1.mgi_curated_human.notna() & (c1.mgi_curated_human != "")]
    dis = mapped[mapped.agrees == 0]
    ck.eq("21 of 180", (len(dis), len(mapped)), (21, 180))
    ck.eq("Zfp148 -> ZNF148", c1.set_index("mouse_TF").loc["Zfp148", "mgi_curated_human"], "ZNF148")
    sig_h = c3[c3.p_mwu < 0.05]
    ck.eq("NFATC2 only", list(sig_h.TF), ["NFATC2"]); ck.txt(f"NFATC2 (per-donor mean activity, Mann–Whitney p={sig_h.p_mwu.iloc[0]:.3f}")
    ck.txt(f"returned {len(c3)} regulons")
    vel = pd.read_csv(S_VEL); c1v = vel[vel.seurat_clusters.astype(str) == "1"]
    ck.txt(f"underpowered at {len(c1v)} nuclei from {c1v.individual.nunique()} donors")
    ck.eq("donors in C3", int(c3.n_ASD.iloc[0] + c3.n_Ctrl.iloc[0]), 31)
    ck.eq("NFATC2 not a mouse candidate", "Nfatc2" in set(C.index), False)
    cross = pd.DataFrame([
        ("Human de novo analysis: HTR2C-positive L5/6 sub-cluster (cluster 1) nuclei", len(c1v), np.nan, np.nan, ""),
        ("Human de novo analysis: donors (ASD; control)", int(c1v.individual.nunique()), np.nan, np.nan, f"{int(c3.n_ASD.iloc[0])} with ASD; {int(c3.n_Ctrl.iloc[0])} controls"),
        ("Human regulons", len(c3), np.nan, np.nan, ""),
        ("Human regulons at nominal p<0.05 (per-donor mean AUCell, two-sided Mann–Whitney)", len(sig_h), np.nan, float(sig_h.p_mwu.iloc[0]), "NFATC2; not among the 13 mouse candidates"),
        ("Transcription factors with regulons in both species, MGI one-to-one orthologs", len(c4), float(rc.statistic), float(rc.pvalue), f"Mouse Dp140-loss-step effect against human ASD effect; same direction in {int(c4.same_direction.sum())} of {len(c4)}"),
        ("Transcription factors with regulons in both species, uppercase symbol join", len(up), float(ru.statistic), float(ru.pvalue), "Sensitivity"),
        ("Mouse mdx52 vs wild type against human ASD effect, MGI one-to-one orthologs", len(_ := uni(mvwt, lambda k: o2o.get(k))[0]), float(rw_c.statistic), float(rw_c.pvalue), ""),
        ("Mouse mdx52 vs wild type against human ASD effect, uppercase symbol join", len(uni(mvwt, lambda k: k.upper())[0]), float(rw_u.statistic), float(rw_u.pvalue), ""),
        ("Mouse regulons with an MGI one-to-one ortholog", len(mapped), np.nan, np.nan, f"Uppercase conversion disagrees with the curated ortholog for {len(dis)}, across the Zfp-to-ZNF family (for example Zfp148 maps to ZNF148, not ZFP148)"),
    ], columns=["Comparison", "n", "Spearman rho", "p", "Note"])
    xtf = pd.DataFrame({"Mouse transcription factor": c4.mouse_TF, "Human ortholog (MGI one-to-one)": c4.human_TF,
                        "Mouse Dp140-loss-step effect (AUCell logFC, mdx52 minus mdx23)": c4.d_mouse_DP140_loss_step,
                        "Human effect (Cohen's d, ASD against control)": c4.d_human_ASD_vs_Ctrl,
                        "Same direction": c4.same_direction.astype(bool)})
    hum = pd.DataFrame({"Human regulon": c3.TF, "Mean AUCell, ASD donors": c3.mean_ASD, "Mean AUCell, control donors": c3.mean_Ctrl,
                        "ASD donors (n)": c3.n_ASD.astype(int), "Control donors (n)": c3.n_Ctrl.astype(int),
                        "Cohen's d (ASD against control)": c3.d_ASD_vs_Ctrl, "Mann–Whitney p": c3.p_mwu}).sort_values(["Mann–Whitney p", "Human regulon"]).reset_index(drop=True)
    SRC_T = [S_REG, S_TIERS, S_PB, S_136, S_SF]
    sheets = [
        dict(name="All regulons", df=allr, description="One row per mouse regulon of PN_L6_Htr2c (192 rows), sorted by the primary p: per-mouse AUCell means, the primary mdx23 vs mdx52 test, and the two depth-adjusted models.",
             columns=[("Regulon", "Transcription factor of the SCENIC regulon (activating regulons, suffix (+) omitted)."),
                      ("Predicted targets (n)", "Union of the target genes over all motif rows of the transcription factor."),
                      ("Mean AUCell, wild type", "Mean over the four wild-type mice of the per-mouse mean AUCell activity."),
                      ("Mean AUCell, mdx23", "As above, mdx23."), ("Mean AUCell, mdx52", "As above, mdx52."),
                      ("logFC (mdx23 minus mdx52)", "limma coefficient of the primary test, in AUCell units (positive = lower in mdx52)."),
                      ("Cohen's d (mdx23 against mdx52)", "Difference in per-mouse mean AUCell (mdx23 minus mdx52) divided by the pooled within-group standard deviation (positive = lower in mdx52)."),
                      ("Moderated t", "limma empirical-Bayes moderated t of the primary test."), ("Empirical-Bayes p", "Two-sided p of the moderated t."),
                      ("Benjamini–Hochberg q (192 regulons)", "Benjamini–Hochberg adjustment over the 192 regulons."),
                      ("Storey q", "Storey null proportion estimated at λ=0.5 (0.854) multiplied by the Benjamini–Hochberg q."),
                      ("Nominal candidate (p<0.05)", "yes for the 13 regulons at nominal p<0.05."),
                      ("Depth-adjusted effect, 8 mice", "mdx23 vs mdx52 coefficient with per-animal log10 median UMI count per nucleus as a covariate (AUCell units; sign as in the fit)."),
                      ("Depth-adjusted p, 8 mice", "Empirical-Bayes p of that coefficient."), ("Depth-adjusted q, 8 mice", "Benjamini–Hochberg q over the 192 regulons."),
                      ("Depth-adjusted effect, 12 mice", "mdx23 vs mdx52 coefficient of the model with the four wild-type mice added (three-level genotype plus depth)."),
                      ("Depth-adjusted p, 12 mice", "Empirical-Bayes p of that coefficient."), ("Depth-adjusted q, 12 mice", "Benjamini–Hochberg q over the 192 regulons.")],
             numfmt={k: "0.00000" for k in ["Mean AUCell, wild type", "Mean AUCell, mdx23", "Mean AUCell, mdx52", "logFC (mdx23 minus mdx52)", "Depth-adjusted effect, 8 mice", "Depth-adjusted effect, 12 mice"]} | {"Cohen's d (mdx23 against mdx52)": "0.000", "Moderated t": "0.000"},
             sources=[S_ALL, S_LIM, S_REG]),
        dict(name="Test family", df=family, description="Summary of the family of 192 tests of the primary comparison.",
             columns=[("Quantity", "Summary quantity."), ("Value", "Value (numeric)."), ("Regulon", "Regulon to which the value refers, where applicable."), ("Definition", "How the value was obtained.")],
             sources=[S_ALL, S_S3, f"{A}/2026-09-28_regulon_depth/results/summary.txt"]),
        dict(name="Candidates and targets", df=cand, description="One row per candidate regulon at nominal p<0.05 (13 rows): statistics and predicted targets among the 50 pseudo-bulk genes and the 136-gene cell-wise signature.",
             columns=[("Candidate regulon", "Transcription factor of the regulon."), ("Cohen's d (mdx23 against mdx52)", "As in the sheet All regulons."),
                      ("Empirical-Bayes p", "As in the sheet All regulons."), ("Benjamini–Hochberg q", "As in the sheet All regulons."),
                      ("Mean AUCell, wild type", "Per-mouse mean AUCell, mean over the four mice."), ("Mean AUCell, mdx23", "As above."), ("Mean AUCell, mdx52", "As above."),
                      ("Strict wild type > mdx23 > mdx52 ordering", "yes if the three genotype means are strictly ordered wild type > mdx23 > mdx52."),
                      ("Predicted targets (n)", "Size of the predicted target set."),
                      ("Targets among the 50 pseudo-bulk genes (n)", "Predicted targets among the 50 genes at padj<0.05 in the pseudo-bulk mdx23 vs mdx52 contrast (Supplementary Data 5); not tested against regulon size."),
                      ("Targets among the 50 pseudo-bulk genes", "Names of those targets."), ("SFARI Score 1+2 targets among the 50", "Those targets that are SFARI Gene Score 1 or 2 genes."),
                      ("Targets in the 136-gene cell-wise signature (n)", "Predicted targets in the 136-gene cell-wise signature (Supplementary Data 6)."),
                      ("Targets in the 136-gene cell-wise signature", "Names of those targets."), ("Note", "Additional information.")],
             numfmt={"Cohen's d (mdx23 against mdx52)": "0.000", "Mean AUCell, wild type": "0.0000", "Mean AUCell, mdx23": "0.0000", "Mean AUCell, mdx52": "0.0000"},
             sources=[S_ALL] + SRC_T),
        dict(name="Sensitivity models", df=sens, description="The primary test and the two depth-adjusted models (3 rows).",
             columns=[("Model", "Model fitted to the per-mouse mean AUCell of each regulon."), ("Mice (n)", "Mice in the fit."), ("Model terms", "Terms of the linear model."),
                      ("Regulons at nominal p<0.05 (n)", "Regulons with p<0.05 for the mdx23 vs mdx52 coefficient."),
                      ("Primary candidates still at nominal p<0.05 (n of 13)", "Of the 13 primary candidates."),
                      ("Primary candidates no longer at nominal p<0.05", "Names."), ("Regulons newly at nominal p<0.05", "Regulons at p<0.05 in this model but not in the primary test."),
                      ("Minimum Benjamini–Hochberg q", "Over the 192 regulons."), ("Regulon with the minimum q", "Name."), ("Regulons at q<0.05", "Names."),
                      ("Hivep2 effect (AUCell units)", "Absolute mdx23 vs mdx52 difference (primary) or coefficient (depth-adjusted models)."),
                      ("Hivep2 p", "p of the Hivep2 coefficient."), ("Hivep2 q", "Benjamini–Hochberg q of Hivep2."), ("Zfp148 p", "p of the Zfp148 coefficient."), ("Zfp142 p", "p of the Zfp142 coefficient."),
                      ("Leave-one-animal-out refits with q<0.05 (Hivep2; Smad1)", "Refits of the 12-mouse model leaving out each animal in turn.")],
             numfmt={"Hivep2 effect (AUCell units)": "0.0000"}, sources=[S_ALL, S_LOO, S_DEP]),
        dict(name="Prespecified TFs", df=pre_df, description="The 13 transcription factors specified in advance (13 rows); only those that exist as regulons were tested, with adjustment within that family.",
             columns=[("Transcription factor", "Specified in advance (deep-layer projection-neuron identity and ASD-risk factors)."),
                      ("Exists as a regulon after cisTarget motif filtering", "yes if SCENIC returned a regulon for the factor."),
                      ("logFC (mdx23 minus mdx52)", "Primary limma coefficient (AUCell units)."), ("Empirical-Bayes p", "p of the primary test."),
                      ("Benjamini–Hochberg q within the family", "Benjamini–Hochberg over the factors that exist as regulons."),
                      ("Bonferroni-adjusted p within the family", "p multiplied by the number of factors that exist as regulons (3), capped at 1.")],
             sources=[S_S2, S_ALL]),
        dict(name="Cross-species", df=cross, description="Comparison with de novo SCENIC on the HTR2C-positive L5/6 sub-cluster of the idiopathic ASD data (9 rows).",
             columns=[("Comparison", "Quantity compared."), ("n", "Nuclei, donors, regulons, or transcription factors in the comparison."),
                      ("Spearman rho", "Spearman rank correlation of the mouse and human effects."), ("p", "p of the correlation, or of the human group test."), ("Note", "Details.")],
             sources=[S_C4, S_C1, S_SUM, S_C3, S_C2, S_HOM, S_LIM, S_VEL]),
        dict(name="Cross-species TFs", df=xtf, description="One row per transcription factor with a regulon in both species under MGI one-to-one orthology (47 rows).",
             columns=[("Mouse transcription factor", "Mouse regulon."), ("Human ortholog (MGI one-to-one)", "Human regulon joined through the MGI curated one-to-one homology class."),
                      ("Mouse Dp140-loss-step effect (AUCell logFC, mdx52 minus mdx23)", "Negated limma coefficient of the primary test (not Cohen's d)."),
                      ("Human effect (Cohen's d, ASD against control)", "Cohen's d of the per-donor mean AUCell, ASD against control."),
                      ("Same direction", "yes if the two effects have the same sign.")],
             numfmt={"Mouse Dp140-loss-step effect (AUCell logFC, mdx52 minus mdx23)": "0.000000", "Human effect (Cohen's d, ASD against control)": "0.000"},
             sources=[S_C4]),
        dict(name="Human regulons", df=hum, description="One row per human regulon of the idiopathic ASD HTR2C-positive sub-cluster (108 rows), sorted by p.",
             columns=[("Human regulon", "Transcription factor."), ("Mean AUCell, ASD donors", "Mean over donors of the per-donor mean AUCell."),
                      ("Mean AUCell, control donors", "As above."), ("ASD donors (n)", "Donors with ASD."), ("Control donors (n)", "Control donors."),
                      ("Cohen's d (ASD against control)", "Standardized difference of the per-donor means."), ("Mann–Whitney p", "Two-sided Mann–Whitney U test on the per-donor means, no covariates.")],
             numfmt={"Mean AUCell, ASD donors": "0.00000", "Mean AUCell, control donors": "0.00000", "Cohen's d (ASD against control)": "0.000"},
             sources=[S_C3]),
    ]
    notes = [
        "The overlaps of predicted targets with the 50 genes were not tested against regulon size.",
        f"Storey's q-value correction: the null proportion was estimated at λ=0.5 as {pi0:.3f} (number of p>0.5 divided by 0.5 × 192), and each Storey q is that estimate multiplied by the Benjamini–Hochberg q. The minimum q is {qmin:.3f} (Benjamini–Hochberg) and {storey.min():.3f} (Storey, {pi0:.3f} × {qmin:.3f}).",
        "The moderated t required for Bonferroni significance and the number of mice at which the largest t would clear it use the moderated degrees of freedom of the empirical-Bayes fit; the number of mice is an illustration and not a power calculation.",
        "The human test compared per-donor mean AUCell activity between 15 donors with ASD and 16 controls with an unadjusted two-sided Mann–Whitney test.",
        "The mouse effect in the cross-species comparison is the negated limma coefficient (AUCell logFC), whereas the human effect is Cohen's d; the Spearman correlation depends only on the ranks.",
    ]
    finish(9, "Candidate regulons at the Dp140-loss step: test statistics, predicted targets, and cross-species comparison", sheets,
           "Mouse (per-mouse mean AUCell, four mice per genotype) for the mouse tests; donor (per-donor mean AUCell) for the human test; transcription factor for the cross-species correlation.",
           [("Empirical-Bayes moderated t test", "limma lmFit and eBayes on per-mouse mean AUCell; mdx23 vs mdx52; two-sided; Benjamini–Hochberg across 192 regulons."),
            ("Storey q value", "Null proportion at λ=0.5; q = null proportion × Benjamini–Hochberg q."),
            ("Kolmogorov–Smirnov test", "The 192 p values against the uniform distribution."),
            ("Mann–Whitney U test", "Human per-donor means, ASD against control, two-sided, no covariates."),
            ("Spearman rank correlation", "Mouse against human effects across shared transcription factors.")],
           "SCENIC, single-cell regulatory network inference and clustering; AUCell, area under the recovery curve of a regulon's targets in each nucleus's gene-expression ranking; logFC, log fold change; UMI, unique molecular identifier; ASD, autism spectrum disorder; MGI, Mouse Genome Informatics; SFARI, Simons Foundation Autism Research Initiative; BH, Benjamini–Hochberg.",
           notes, ck, from_ms=["Klf7 note text 'Krüppel-like factor 7, an ASD-associated gene' and citation key tian2022klf7 (from actions.md X45/V2-S30), rendered from refs.bib as 'Tian et al., 2022, Int J Mol Sci' (X-03)"], points=[
               "Title: Candidate regulons at the Dp140-loss step: test statistics, predicted targets, and cross-species comparison (eight data sheets).",
               f"Sheet 'All regulons': one row per mouse SCENIC regulon of PN_L6_Htr2c ({n} rows), sorted by p; per-mouse mean AUCell by genotype, logFC (mdx23 minus mdx52, AUCell units), Cohen's d, moderated t, empirical-Bayes p, Benjamini–Hochberg q over {n} regulons, Storey q, and the two depth-adjusted models (8 and 12 mice).",
               f"Sheet 'Test family': summary of the {n} tests (moderated degrees of freedom {dftot:.2f}, Bonferroni t {tcrit:.2f}, largest t {tmax:.2f} for {tmax_reg}, {len(nom)} nominal against {0.05*n:.1f} expected, Kolmogorov–Smirnov D={ks.statistic:.3f}, p={ks.pvalue:.3f}).",
               f"Name the alternative correction as Storey q: null proportion {pi0:.3f} estimated at λ=0.5; minimum Storey q {storey.min():.3f} ({pi0:.3f} × minimum Benjamini–Hochberg q {qmin:.3f}). No regulon passes either correction.",
               f"Sheet 'Candidates and targets': one row per candidate at nominal p<0.05 ({len(nom)} rows), with predicted targets among the 50 pseudo-bulk genes and the 136-gene cell-wise signature (overlaps not tested against regulon size).",
               "Sheet 'Sensitivity models': primary test and the two depth-adjusted models (3 rows); 'Prespecified TFs': the 13 factors specified in advance (only the three that exist as regulons tested; Benjamini–Hochberg and Bonferroni within that family).",
               "Sheets 'Cross-species', 'Cross-species TFs' (47 rows) and 'Human regulons' (108 rows): comparison with de novo SCENIC of the HTR2C-positive L5/6 sub-cluster of the idiopathic ASD data; the mouse effect is an AUCell logFC (mdx52 minus mdx23; write logFC, not Cohen's d), the human effect is Cohen's d; Spearman correlation across shared factors under MGI one-to-one orthologs and an uppercase-symbol join.",
               "Units: mouse (four per genotype) for the mouse tests, donor (15 ASD, 16 control) for the human test, transcription factor for the cross-species correlation.",
               "Tests: limma empirical-Bayes moderated t (two-sided), Benjamini–Hochberg, Storey q, Kolmogorov–Smirnov against uniformity, two-sided Mann–Whitney U (human, no covariates), Spearman rank correlation.",
           ])


# ================================================================================================
# Supplementary Data 10: annotation versions and DP140 call sets of the human long-read data
# ================================================================================================
def sd10():
    ck = Check("SD10")
    N = f"{A}/2026-09-03_full_reaudit/N_fctx_ont"
    S_QC = f"{A}/2026-09-03_full_reaudit/M_fctx2_depth/data/fctx_shortread_percell_qc.csv"
    S_META = f"{A}/2026-06-12_server_analysis/fctx_results/09_FCtx1_meta_full.csv"
    HL = f"{RI}/human_FCtx_longread"
    S_PBC = {d: f"{HL}/{d}_barcode_celltype_assignments.txt" for d in ["FCtx1", "FCtx2"]}
    S_PUB = lambda iso, d: f"{HL}/barcodes_{iso}_{d}.txt"
    S_PCV = {d: f"{N}/data/percell_verify/{d}_percell_calls.csv" for d in ["FCtx1", "FCtx2"]}
    S_PBCELLS = {d: f"{N}/data/{d}_PB/{d}_PB_cells.tsv" for d in ["FCtx1", "FCtx2"]}
    S_ONTCELLS = {d: f"{N}/data/{d}_combined/{d}_ONT_cells.tsv" for d in ["FCtx1", "FCtx2"]}
    S_ONTREADS = {d: f"{N}/data/{d}_combined/{d}_ONT_reads.tsv" for d in ["FCtx1", "FCtx2"]}
    S_PBREADS = {d: f"{N}/data/{d}_PB/{d}_PB_reads.tsv" for d in ["FCtx1", "FCtx2"]}
    AUD = f"{A}/2026-09-03_full_reaudit/audit_human_check/audit_results"
    S_ALN = f"{AUD}/alignment_summary.json"; S_BCS = f"{AUD}/barcode_sensitivity_summary.csv"
    S_NRES = f"{N}/RESULTS.md"
    S_VER = f"{N}/RESULTS_percell_verification.md"
    S_TC = f"{N}/technology_comparison.json"
    S_HTR = f"{A}/2026-09-03_full_reaudit/L_panel_data/data/fctx_umap_htr2c.csv"
    qc = pd.read_csv(S_QC); qc["cb"] = qc.cell.str.replace(r"-FCtx[12]$", "", regex=True)
    final = {d: dict(zip(qc.loc[qc["sample"] == d, "cb"], qc.loc[qc["sample"] == d, "celltype"])) for d in ["FCtx1", "FCtx2"]}
    meta = pd.read_csv(S_META, index_col=0); meta.index = meta.index.str.split("-").str[0]
    ck.eq("FCtx1 final = meta_full", all(final["FCtx1"][c] == meta.celltype[c] for c in meta.index), True)
    perb = {}
    for d in ["FCtx1", "FCtx2"]:
        t = pd.read_csv(S_PBC[d], sep="\t", header=None, names=["bc", "ct"]); t = t[t.bc != "barcode"]
        perb[d] = dict(zip(t.bc.str.split("-").str[0], t.ct))
    ann_rows = []
    for d in ["FCtx1", "FCtx2"]:
        assert set(final[d]) == set(perb[d])
        diff = [(perb[d][c], final[d][c]) for c in final[d] if perb[d][c] != final[d][c]]
        cnt = collections.Counter(diff)
        for (a, b), k in sorted(cnt.items(), key=lambda x: -x[1]):
            ann_rows.append({"Donor": d, "Nuclei in the donor (n)": len(final[d]), "Per-barcode assignment during processing": a,
                             "Final annotation of the source study": b, "Nuclei that differ (n)": k,
                             "Excitatory nuclei among them (n)": sum(1 for x in diff if (x == (a, b)) and (a.startswith("Ex_") or b.startswith("Ex_"))),
                             "Ex_Neuron_L56 nuclei among them (n)": sum(1 for x in diff if (x == (a, b)) and "Ex_Neuron_L56" in (a, b))})
        L56 = (sum(v == "Ex_Neuron_L56" for v in final[d].values()), sum(v == "Ex_Neuron_L56" for v in perb[d].values()))
        ck.eq(f"{d} L56 identical", L56[0], L56[1])
        ck.eq(f"{d} L56 count (item 6)", L56[0], {"FCtx1": 184, "FCtx2": 71}[d])
        ck.eq(f"{d} nuclei (item 6)", len(final[d]), {"FCtx1": 8055, "FCtx2": 7075}[d])
    ann = pd.DataFrame(ann_rows)
    tot = ann.groupby("Donor")["Nuclei that differ (n)"].sum().to_dict()
    ck.eq("L6 counts", (tot["FCtx1"], tot["FCtx2"]), (96, 74))
    ck.eq("L6 split", list(ann["Nuclei that differ (n)"]), [95, 1, 54, 20])
    ck.eq("no excitatory", int(ann["Excitatory nuclei among them (n)"].sum()), 0)
    ck.txt("FCtx1: 8,055 核のうち 96 核が違う", "lookup"); ck.txt("FCtx2: 7,075 核のうち 74 核が違う", "lookup")
    ck.txt("differed from the final annotation in neither donor within Ex_Neuron_L56")
    # HTR2C stratified p under both assignments (CMH as analysis_technology_comparison.py)
    def cmh(dp, hp, wl):
        sa = e = v = num = den = 0.0
        for ct in sorted(set(wl.values())):
            cs = [c for c, t in wl.items() if t == ct]
            a_ = sum(1 for c in cs if c in dp and c in hp); b_ = sum(1 for c in cs if c in dp and c not in hp)
            c_ = sum(1 for c in cs if c not in dp and c in hp); n_ = len(cs); d_ = n_ - a_ - b_ - c_
            if n_ < 2 or (a_ + b_) == 0 or (a_ + c_) == 0: continue
            num += a_ * d_ / n_; den += b_ * c_ / n_; sa += a_; e += (a_ + b_) * (a_ + c_) / n_
            v += (a_ + b_) * (c_ + d_) * (a_ + c_) * (b_ + d_) / (n_ * n_ * (n_ - 1))
        zz = (abs(sa - e) - 0.5) / np.sqrt(v)
        return num / den, 2 * (1 - stats.norm.cdf(zz))
    htr = pd.read_csv(S_HTR)
    hp2 = {c.split("-")[0] for c, v in zip(htr.cell, htr.HTR2C) if c.endswith("FCtx2") and v > 0}
    hp1 = set(meta.index[meta.HTR2C_pos == True]) if meta.HTR2C_pos.dtype == bool else set(meta.index[meta.HTR2C_pos.astype(str) == "TRUE"])
    tc = {(r["sample"], r["tech"]): r for r in json.load(open(S_TC))}
    hrows = []
    for d, hp in [("FCtx1", hp1), ("FCtx2", hp2)]:
        for tech, src in [("PacBio", S_PBCELLS[d]), ("Nanopore", S_ONTCELLS[d])]:
            cells = pd.read_csv(src, sep="\t")
            dp = set(cells.cb[(cells.DP140_pos == 1) & (cells.exact_barcode_reads > 0)])
            orp, pp = cmh(dp, hp, perb[d]); orf, pf = cmh(dp, hp, final[d])
            stored = tc[(d, "ONT" if tech == "Nanopore" else "PacBio")]["cmh_p"]
            ck.eq(f"{d} {tech} CMH stored", pf if d == "FCtx1" else pp, stored, 1e-9)
            hrows.append({"Donor": d, "Platform": tech, "DP140+ nuclei, strict call (n)": len(dp), "HTR2C+ nuclei (n)": len(hp & set(final[d])),
                          "Mantel–Haenszel odds ratio, per-barcode assignment": orp, "Cochran–Mantel–Haenszel p, per-barcode assignment": pp,
                          "Mantel–Haenszel odds ratio, final annotation": orf, "Cochran–Mantel–Haenszel p, final annotation": pf})
    hdf = pd.DataFrame(hrows); H = hdf.set_index(["Donor", "Platform"])
    f2 = H.loc[("FCtx2", "Nanopore")]
    ck.txt(f"| Stratified *HTR2C* p | FCtx2 | {f2['Cochran–Mantel–Haenszel p, per-barcode assignment']:.2f} | {f2['Cochran–Mantel–Haenszel p, final annotation']:.2f} |", "spec")
    ck.txt(f"CMH p={f2['Cochran–Mantel–Haenszel p, final annotation']:.2f})", "current")
    f1 = H.loc[("FCtx1", "PacBio")]; f1o = H.loc[("FCtx1", "Nanopore")]
    ck.txt(f"(CMH p={f1['Cochran–Mantel–Haenszel p, final annotation']:.3f} on PacBio and p={f1o['Cochran–Mantel–Haenszel p, final annotation']:.3f} on Nanopore)", "current")
    # ---- nuclei per rule ----
    pub = {(iso, d): {l.strip().split("\t")[0].split("-")[0] for l in open(S_PUB(iso, d)) if l.strip()} for iso in ["DMD", "Dp427", "Dp140", "Dp70"] for d in ["FCtx1", "FCtx2"]}
    ver = open(S_VER).read()
    vt = {}
    for line in ver.splitlines():
        mm = re.match(r"\| (DMD|DP427|DP140|Dp71) \| ([\d,]+) \| ([\d,]+) \| ([\d,]+) \| \**([\d,]+)\** \|", line)
        if mm:
            vt[mm.group(1)] = [int(x.replace(",", "")) for x in mm.groups()[1:]]
    pcv = {d: pd.read_csv(S_PCV[d]) for d in ["FCtx1", "FCtx2"]}
    pbc = {d: pd.read_csv(S_PBCELLS[d], sep="\t") for d in ["FCtx1", "FCtx2"]}
    prim = lambda d, col: set(pcv[d].barcode[pcv[d][col] > 0])
    ex = lambda d: pbc[d].exact_barcode_reads > 0
    sets_ = {
        ("FCtx1", "DP140", "strict"): set(pbc["FCtx1"].cb[(pbc["FCtx1"].DP140_pos == 1) & ex("FCtx1")]),
        ("FCtx1", "DP140", "win"): set(pbc["FCtx1"].cb[(pbc["FCtx1"].DP140_win_pos == 1) & ex("FCtx1")]),
        ("FCtx1", "Dp71", "strict"): set(pbc["FCtx1"].cb[(pbc["FCtx1"].Dp71_pos == 1) & ex("FCtx1")]),
        ("FCtx1", "Dp71", "win"): set(pbc["FCtx1"].cb[(pbc["FCtx1"].Dp71_win_pos == 1) & ex("FCtx1")]),
        ("FCtx2", "Dp71", "strict"): set(pbc["FCtx2"].cb[(pbc["FCtx2"].Dp71_pos == 1) & ex("FCtx2")]),
        ("FCtx2", "Dp71", "win"): set(pbc["FCtx2"].cb[(pbc["FCtx2"].Dp71_win_pos == 1) & ex("FCtx2")]),
    }
    ck.eq("junction set within window set", sets_[("FCtx1", "DP140", "strict")] <= sets_[("FCtx1", "DP140", "win")], True)
    ck.eq("per-barcode primary Dp71 window = remapped window", prim("FCtx1", "Dp71_win") == sets_[("FCtx1", "Dp71", "win")], True)
    L56 = {c for c, t in final["FCtx1"].items() if t == "Ex_Neuron_L56"}
    sP, sPub = sets_[("FCtx1", "DP140", "strict")], pub[("Dp140", "FCtx1")]
    rules = [
        ("FCtx1", "DMD-positive (locus)", "Archived: published window call", len(pub[("DMD", "FCtx1")]), np.nan),
        ("FCtx1", "DMD-positive (locus)", "Window test re-derived from the per-barcode BAMs, all alignments counted (secondary and supplementary included)", vt["DMD"][3], vt["DMD"][3]),
        ("FCtx1", "DMD-positive (locus)", "Window test re-derived, primary and supplementary alignments", vt["DMD"][2], np.nan),
        ("FCtx1", "DMD-positive (locus)", "Window test re-derived, primary alignments only", len(prim("FCtx1", "DMD_win")), len(prim("FCtx1", "DMD_win") & pub[("DMD", "FCtx1")])),
        ("FCtx1", "DP427-positive (5′ region proxy)", "Archived: published window call", len(pub[("Dp427", "FCtx1")]), np.nan),
        ("FCtx1", "DP427-positive (5′ region proxy)", "Window test re-derived, all alignments counted", vt["DP427"][3], vt["DP427"][3]),
        ("FCtx1", "DP427-positive (5′ region proxy)", "Window test re-derived, primary and supplementary alignments", vt["DP427"][2], np.nan),
        ("FCtx1", "DP427-positive (5′ region proxy)", "Window test re-derived, primary alignments only", len(prim("FCtx1", "DP427_win")), len(prim("FCtx1", "DP427_win") & pub[("Dp427", "FCtx1")])),
        ("FCtx2", "DMD-positive (locus)", "Archived: published window call", len(pub[("DMD", "FCtx2")]), np.nan),
        ("FCtx2", "DMD-positive (locus)", "Window test re-derived, primary alignments only", len(prim("FCtx2", "DMD_win")), len(prim("FCtx2", "DMD_win") & pub[("DMD", "FCtx2")])),
        ("FCtx2", "DP427-positive (5′ region proxy)", "Archived: published window call", len(pub[("Dp427", "FCtx2")]), np.nan),
        ("FCtx2", "DP427-positive (5′ region proxy)", "Window test re-derived, primary alignments only", len(prim("FCtx2", "DP427_win")), len(prim("FCtx2", "DP427_win") & pub[("Dp427", "FCtx2")])),
        ("FCtx1", "DP140-positive", "Archived: published window call", len(sPub), np.nan),
        ("FCtx1", "DP140-positive", "Window test re-derived from the per-barcode BAMs, all alignments counted", vt["DP140"][3], vt["DP140"][3]),
        ("FCtx1", "DP140-positive", "Window test re-derived, primary alignments only", len(prim("FCtx1", "DP140_win")), len(prim("FCtx1", "DP140_win") & sPub)),
        ("FCtx1", "DP140-positive", "Remapped PacBio reads, first-exon window alone (exact barcode)", len(sets_[("FCtx1", "DP140", "win")]), len(sets_[("FCtx1", "DP140", "win")] & sPub)),
        ("FCtx1", "DP140-positive", "Strict, PacBio (junction into the unique first exon, exact barcode)", len(sP), len(sP & sPub)),
        ("FCtx1", "DP140-positive", "Strict, PacBio: called here but not in the source study", len(sP - sPub), np.nan),
        ("FCtx1", "DP140-positive", "Published call not recovered by the strict PacBio call", len(sPub - sP), np.nan),
        ("FCtx1", "DP140-positive Ex_Neuron_L56", "Archived: published window call", len(sPub & L56), np.nan),
        ("FCtx1", "DP140-positive Ex_Neuron_L56", "Remapped PacBio reads, first-exon window alone (exact barcode)", len(sets_[("FCtx1", "DP140", "win")] & L56), np.nan),
        ("FCtx1", "DP140-positive Ex_Neuron_L56", "Strict, PacBio", len(sP & L56), np.nan),
        ("FCtx1", "DP71-positive", "Archived: published window call", len(pub[("Dp70", "FCtx1")]), np.nan),
        ("FCtx1", "DP71-positive", "Window test re-derived from the per-barcode BAMs, all alignments counted", vt["Dp71"][3], vt["Dp71"][3]),
        ("FCtx1", "DP71-positive", "Window restricted to the unique first exon (remapped PacBio reads, exact barcode)", len(sets_[("FCtx1", "Dp71", "win")]), len(sets_[("FCtx1", "Dp71", "win")] & pub[("Dp70", "FCtx1")])),
        ("FCtx1", "DP71-positive", "Strict, PacBio", len(sets_[("FCtx1", "Dp71", "strict")]), len(sets_[("FCtx1", "Dp71", "strict")] & pub[("Dp70", "FCtx1")])),
        ("FCtx2", "DP140-positive", "Archived: published window call", len(pub[("Dp140", "FCtx2")]), np.nan),
        ("FCtx2", "DP140-positive", "Strict, PacBio", tc[("FCtx2", "PacBio")]["dp140"], tc[("FCtx2", "PacBio")]["overlap_published"]),
        ("FCtx2", "DP71-positive", "Archived: published window call", len(pub[("Dp70", "FCtx2")]), np.nan),
        ("FCtx2", "DP71-positive", "Window restricted to the unique first exon (remapped PacBio reads, exact barcode)", len(sets_[("FCtx2", "Dp71", "win")]), len(sets_[("FCtx2", "Dp71", "win")] & pub[("Dp70", "FCtx2")])),
        ("FCtx2", "DP71-positive", "Strict, PacBio", len(sets_[("FCtx2", "Dp71", "strict")]), len(sets_[("FCtx2", "Dp71", "strict")] & pub[("Dp70", "FCtx2")])),
    ]
    # ---- DP427 diagnostic-junction call (item 2; Supplementary Note 1 values) ----
    READS = {(d, "PacBio"): pd.read_csv(S_PBREADS[d], sep="\t", low_memory=False) for d in ["FCtx1", "FCtx2"]}
    READS.update({(d, "Nanopore"): pd.read_csv(S_ONTREADS[d], sep="\t", low_memory=False) for d in ["FCtx1", "FCtx2"]})
    CELLS = {(d, "PacBio"): pbc[d] for d in ["FCtx1", "FCtx2"]}
    CELLS.update({(d, "Nanopore"): pd.read_csv(S_ONTCELLS[d], sep="\t") for d in ["FCtx1", "FCtx2"]})
    bcs = pd.read_csv(S_BCS).set_index(["dataset", "mode"])
    j427 = {}
    for d in ["FCtx1", "FCtx2"]:
        for tech in ["PacBio", "Nanopore"]:
            r_, c_ = READS[(d, tech)], CELLS[(d, tech)]
            rs = set(r_.cb[(r_.DP427 == 1) & (r_.cb_dist == 0) & r_.celltype.notna()])
            nl = set(c_.cb[(c_.DP427_pos == 1) & (c_.exact_barcode_reads > 0)])
            j427[(d, tech)] = (rs, nl)
            ck.eq(f"DP427 junction read-specific {d} {tech} = barcode sensitivity audit", len(rs), int(bcs.loc[(f"{d}_{tech}", "exact"), "dp427_nuclei"]))
            ck.eq(f"read-specific within nucleus-level {d} {tech}", rs <= nl, True)
            rules.append((d, "DP427-positive (diagnostic junction)", f"Junction into the unique DP427 first exon, {tech}; the junction read itself carries an exact barcode (read-specific)", len(rs), len(rs & pub[("Dp427", d)])))
            if tech == "Nanopore":
                rules.append((d, "DP427-positive (diagnostic junction)", f"Junction into the unique DP427 first exon, {tech}; an exact barcode on any read of the nucleus qualifies the junction read", len(nl), len(nl & pub[("Dp427", d)])))
    ck.eq("DP427 junction (item 2)", [len(j427[k][0]) for k in [("FCtx1", "PacBio"), ("FCtx2", "PacBio"), ("FCtx1", "Nanopore"), ("FCtx2", "Nanopore")]], [0, 0, 24, 5])
    ck.eq("DP427 junction nucleus-level FCtx1 Nanopore (item 2)", len(j427[("FCtx1", "Nanopore")][1]), 25)
    ck.txt(f"leaves no nucleus in either PacBio sample and {len(j427[('FCtx1','Nanopore')][0])} in FCtx1 on Nanopore under the same read-specific exact-barcode rule, or {len(j427[('FCtx1','Nanopore')][1])} if an exact barcode match elsewhere in the nucleus is allowed to qualify the DP427 read", "current")
    nuc = pd.DataFrame(rules, columns=["Donor", "Call", "Rule", "Nuclei called (n)", "Of these, in the published set (n)"])
    pubsize = {("FCtx1", "DMD"): len(pub[("DMD", "FCtx1")]), ("FCtx1", "DP427"): len(pub[("Dp427", "FCtx1")]), ("FCtx1", "DP140"): len(sPub),
               ("FCtx1", "DP71"): len(pub[("Dp70", "FCtx1")]), ("FCtx2", "DMD"): len(pub[("DMD", "FCtx2")]), ("FCtx2", "DP427"): len(pub[("Dp427", "FCtx2")]),
               ("FCtx2", "DP140"): len(pub[("Dp140", "FCtx2")]), ("FCtx2", "DP71"): len(pub[("Dp70", "FCtx2")])}
    nuc["Published set (n)"] = [pubsize[(d, c.split("-")[0])] if not c.endswith("Ex_Neuron_L56") else len(sPub & L56) for d, c in zip(nuc.Donor, nuc.Call)]
    NU = nuc.set_index(["Donor", "Call", "Rule"])["Nuclei called (n)"]
    ck.eq("FCtx2 DP140 archived (item 1)", int(NU[("FCtx2", "DP140-positive", "Archived: published window call")]), 13)
    ck.eq("FCtx2 DP71 archived (item 1)", int(NU[("FCtx2", "DP71-positive", "Archived: published window call")]), 6)
    ck.eq("FCtx1 archived DP140/DP427/DP71 and FCtx2 DP427 (item 1)", [int(NU[(d, c, "Archived: published window call")]) for d, c in [("FCtx1", "DP140-positive"), ("FCtx1", "DP427-positive (5′ region proxy)"), ("FCtx1", "DP71-positive"), ("FCtx2", "DP427-positive (5′ region proxy)")]], [191, 1533, 64, 511])
    # checks against the manuscript, the specification and the verification table
    ck.eq("verification md published = lists", (vt["DMD"][0], vt["DP427"][0], vt["DP140"][0], vt["Dp71"][0]),
          (len(pub[("DMD", "FCtx1")]), len(pub[("Dp427", "FCtx1")]), len(sPub), len(pub[("Dp70", "FCtx1")])))
    ck.eq("primary-only recomputed = verification md", (len(prim("FCtx1", "DMD_win")), len(prim("FCtx1", "DP427_win")), len(prim("FCtx1", "DP140_win")), len(prim("FCtx1", "Dp71_win"))),
          (vt["DMD"][1], vt["DP427"][1], vt["DP140"][1], vt["Dp71"][1]))
    ck.eq("FCtx2 reproduced exactly (md)", f"DMD {len(pub[('DMD', 'FCtx2')])} and DP427 {len(pub[('Dp427', 'FCtx2')])} reproduced exactly" in ver, True)
    for n_ in [vt["DMD"][3], len(prim("FCtx1", "DMD_win")), vt["DP427"][3], len(prim("FCtx1", "DP427_win")), len(pub[("DMD", "FCtx2")]), len(pub[("Dp427", "FCtx2")]),
               len(sets_[("FCtx1", "DP140", "win")]), len(sP), len(sPub & L56), len(sP & L56), len(sets_[("FCtx1", "Dp71", "win")]), len(sets_[("FCtx1", "Dp71", "strict")]),
               len(sets_[("FCtx2", "Dp71", "win")]), len(sets_[("FCtx2", "Dp71", "strict")])]:
        ck.txt(f"| {n_:,}", "spec")
    ck.txt(f"| {len(sP & sPub)}, {len(sP - sPub)}, and {len(sPub - sP)} |", "spec")
    ck.txt(f"reproduced the published DMD-positive and DP427-positive sets exactly ({vt['DMD'][3]:,} and {vt['DP427'][3]:,} nuclei in FCtx1, and {len(pub[('DMD','FCtx2')])} and {len(pub[('Dp427','FCtx2')])} in FCtx2), whereas a primary-only filter returned {len(prim('FCtx1','DMD_win')):,} and {len(prim('FCtx1','DP427_win')):,}", "current")
    ck.txt(f"identified {len(sPub)} DP140+ nuclei, {len(pub[('Dp427','FCtx1')]):,} DP427+ nuclei, and {len(pub[('Dp70','FCtx1')])} DP71+ nuclei among the 8,055 FCtx1 nuclei. The corresponding numbers in FCtx2 were {len(pub[('Dp140','FCtx2')])}, {len(pub[('Dp427','FCtx2')])}, and {len(pub[('Dp70','FCtx2')])}")
    ck.txt(f"Junction re-calling yields {len(sP)} FCtx1 PacBio DP140+ nuclei, {len(sP & sPub)} of them among the {len(sPub)} published calls")
    ck.eq("tech comparison 189/184", (tc[("FCtx1", "PacBio")]["dp140"], tc[("FCtx1", "PacBio")]["overlap_published"]), (len(sP), len(sP & sPub)))
    ck.txt(f"Nanopore recovers {tc[('FCtx1','ONT')]['overlap_published']} of the {len(sPub)} ({100*tc[('FCtx1','ONT')]['overlap_published']/len(sPub):.0f}%, against 7.8 expected by chance) and adds {tc[('FCtx1','ONT')]['dp140'] - tc[('FCtx1','ONT')]['overlap_published']}")
    # unrecovered DP71 nuclei
    lost = pub[("Dp70", "FCtx1")] - sets_[("FCtx1", "Dp71", "win")]
    lost_ct = collections.Counter(final["FCtx1"][c] for c in lost)
    ck.eq("eight lost DP71", dict(lost_ct), {"Ex_Neuron_L23": 3, "Ex_Neuron_L4": 1, "In_Neuron_SST": 1, "Astrocyte": 1, "OPC": 1, "Oligodendrocytes": 1})
    astro = [c for c, t in final["FCtx1"].items() if t == "Astrocyte"]
    a_pub = len(pub[("Dp70", "FCtx1")] & set(astro)); a_win = len(sets_[("FCtx1", "Dp71", "win")] & set(astro)); a_str = len(sets_[("FCtx1", "Dp71", "strict")] & set(astro))
    ck.txt(f"Astrocytes carried a call in {a_win} of {len(astro):,} nuclei"); ck.eq("astro 23->22", (a_pub, a_win, a_str), (23, 22, 22))
    # ---- DP71 by layer (values moved from the Figure S2B legend) ----
    layers = [("Ex_Neuron_L23", "L2/3"), ("Ex_Neuron_L4", "L4"), ("Ex_Neuron_L56", "L5/6")]
    lay_rows = []
    for setname, s in [("Archived: published window call (drawn in Figure S2B)", pub[("Dp70", "FCtx1")]),
                       ("Window restricted to the unique first exon", sets_[("FCtx1", "Dp71", "win")]),
                       ("Strict (junction, exact barcode)", sets_[("FCtx1", "Dp71", "strict")])]:
        for ct, lab in layers:
            den = [c for c, t in final["FCtx1"].items() if t == ct]
            k = len(s & set(den))
            lay_rows.append({"Call set": setname, "Layer class": lab, "Excitatory nuclei in the layer (n)": len(den), "DP71-positive nuclei (n)": k, "DP71 detection (%)": 100 * k / len(den)})
    lay = pd.DataFrame(lay_rows)
    def trip(setname):
        x = lay[lay["Call set"] == setname]
        return list(x["DP71-positive nuclei (n)"]), list(x["DP71 detection (%)"])
    kP, rP = trip("Archived: published window call (drawn in Figure S2B)"); kW, rW = trip("Window restricted to the unique first exon"); kS, rS = trip("Strict (junction, exact barcode)")
    ck.txt(f"({kP[0]}, {kP[1]}, and {kP[2]} nuclei)")
    ck.txt(f"({rP[0]:.1f}%, {rP[1]:.1f}%, {rP[2]:.1f}%; p=0.7)")
    ck.txt(f"DP71 is detected in {rW[0]:.1f}% of L2/3 ({kW[0]} of 985), {rW[1]:.1f}% of L4 ({kW[1]} of 464), and {rW[2]:.1f}% of L5/6 ({kW[2]} of 184) excitatory nuclei")
    ck.txt(f"the strict set gives {rS[0]:.1f}%, {rS[1]:.1f}%, and {rS[2]:.1f}% ({kS[0]}, {kS[1]}, and {kS[2]} nuclei)")
    ck.eq("DP71 first-exon window by layer (item 17)", kW, [22, 4, 8]); ck.eq("DP71 strict by layer (item 17)", kS, [21, 4, 7])
    ck.eq("layer denominators (item 17)", list(lay[lay["Call set"] == "Strict (junction, exact barcode)"]["Excitatory nuclei in the layer (n)"]), [985, 464, 184])
    # ---- junction reads (values of the Figure S2C legend) ----
    aln = {x["dataset"]: x for x in json.load(open(S_ALN))}
    jr_rows = []
    for d in ["FCtx1", "FCtx2"]:
        for tech in ["PacBio", "Nanopore"]:
            r = READS[(d, tech)]; au = aln[f"{d}_{tech}"]
            w = r.DP140_win == 1; jn = w & (r.DP140 == 1)
            uns = w & (r.DP140 == 0) & (r.ref_start <= 32155371 - 100) & (r.ref_end >= 32155469 + 100)
            ck.eq(f"{d} {tech} window reads = audit", int(w.sum()), au["all_DP140_win"])
            ck.eq(f"{d} {tech} junction reads = audit", int(jn.sum()), au["all_DP140_junc"])
            ck.eq(f"{d} {tech} unspliced span = audit", int(uns.sum()), au["all_DP140_readthrough"])
            jr_rows.append({"Donor": d, "Platform": tech, "Reads covering the DP140 first exon (n)": int(w.sum()),
                            "Reads crossing the junction into the first exon (n)": int(jn.sum()), "Share crossing the junction (%)": 100 * jn.sum() / w.sum(),
                            "Reads crossing the junction with exact edges (n)": int(au["all_DP140_junc_exact"]),
                            "Reads spanning the first exon and 100 bp of both flanks without the junction (n)": int(uns.sum())})
    jr = pd.DataFrame(jr_rows); JJ = jr.set_index(["Donor", "Platform"]); J = JJ.loc[("FCtx1", "Nanopore")]
    JP = JJ.loc[("FCtx1", "PacBio")]
    ck.eq("FCtx1 PacBio junction reads 461 -> 221 (item 3)", (int(JP["Reads crossing the junction into the first exon (n)"]), int(JP["Reads crossing the junction with exact edges (n)"])), (461, 221))
    ck.txt(f"Requiring literally exact edges would have dropped the FCtx1 PacBio junction reads from {int(JP['Reads crossing the junction into the first exon (n)'])} to {int(JP['Reads crossing the junction with exact edges (n)'])}", "current")
    ck.eq("Nanopore read structure (item 18)", (int(J["Reads covering the DP140 first exon (n)"]), int(J["Reads crossing the junction into the first exon (n)"]), int(J["Reads spanning the first exon and 100 bp of both flanks without the junction (n)"])), (3382, 3323, 24))
    # ---- barcode-assignment specificity controls (item 4) ----
    nres = re.sub(r"\s+", " ", open(S_NRES).read())
    mb = re.search(r"a 16-mer taken 30 nt further into the insert matches the whitelist in (\d+) of ([\d,]+) reads \(([\d.]+)%\) against ([\d.]+)% at the true position, and a composition-matched decoy whitelist yields (\d+) exact and (\d+) one-edit assignments", nres)
    off_k, off_n, off_pct, true_pct, dec_ex, dec_e1 = int(mb.group(1)), int(mb.group(2).replace(",", "")), float(mb.group(3)), float(mb.group(4)), int(mb.group(5)), int(mb.group(6))
    ck.eq("barcode controls (item 4)", (off_k, off_n, true_pct, dec_ex, dec_e1), (0, 18956, 49.6, 0, 0))
    ck.txt(f"which matched the whitelist in {off_k} of {off_n:,} reads against {true_pct}% at the true position, and independently against a composition-matched decoy whitelist, which produced no exact and no one-edit assignment", "current")
    bc_rows = [
        {"Control": "Offset 16-mer taken 30 nt further into the insert, matched to the whitelist", "Library": "Not recorded", "Reads tested (n)": off_n,
         "Whitelist matches, exact (n)": np.nan, "Whitelist matches, one edit (n)": np.nan, "Whitelist matches, total (n)": off_k, "Whitelist matches (%)": off_pct, "Record": "Analysis summary of the barcode recovery"},
        {"Control": "Barcode at the true position (the 16 nt after the Read-1 primer), matched to the whitelist", "Library": "Not recorded", "Reads tested (n)": np.nan,
         "Whitelist matches, exact (n)": np.nan, "Whitelist matches, one edit (n)": np.nan, "Whitelist matches, total (n)": np.nan, "Whitelist matches (%)": true_pct, "Record": "Analysis summary of the barcode recovery"},
        {"Control": "Composition-matched decoy whitelist in place of the sample whitelist", "Library": "Not recorded", "Reads tested (n)": np.nan,
         "Whitelist matches, exact (n)": dec_ex, "Whitelist matches, one edit (n)": dec_e1, "Whitelist matches, total (n)": dec_ex + dec_e1, "Whitelist matches (%)": np.nan, "Record": "Analysis summary of the barcode recovery"},
    ]
    for d in ["FCtx1", "FCtx2"]:
        for tech in ["PacBio", "Nanopore"]:
            au = aln[f"{d}_{tech}"]
            bc_rows.append({"Control": "Offset 16-mer, re-run on all primary locus reads with the Read-1 primer located", "Library": f"{d} {tech}", "Reads tested (n)": int(au["primer_found"]),
                            "Whitelist matches, exact (n)": int(au["offset30_exact"]), "Whitelist matches, one edit (n)": int(au["offset30_hamming1"]),
                            "Whitelist matches, total (n)": int(au["offset30_exact"] + au["offset30_hamming1"]),
                            "Whitelist matches (%)": 100 * (au["offset30_exact"] + au["offset30_hamming1"]) / au["primer_found"], "Record": "Independent re-run of the alignment audit"})
    bcd = pd.DataFrame(bc_rows)
    rerun = bcd[bcd.Control.str.startswith("Offset 16-mer, re-run")]
    ck.eq("re-run offset matches", list(rerun["Whitelist matches, total (n)"]), [0, 1, 0, 0])
    ck.txt(f"Of {int(J['Reads covering the DP140 first exon (n)']):,} Nanopore first-exon-covering reads, {int(J['Reads crossing the junction into the first exon (n)']):,} ({J['Share crossing the junction (%)']:.1f}%) cross the junction and {int(J['Reads spanning the first exon and 100 bp of both flanks without the junction (n)'])} span both flanks unspliced")
    # ---- call sets and panels (definition text from the specification; provenance inputs from the figures) ----
    callsets = pd.DataFrame([
        ("Archived", "Published PacBio window call of the source study: a nucleus is positive when at least one long read, counting every alignment including secondary and supplementary alignments, maps within the diagnostic first-exon window (DP140 chrX:32,155,366–32,155,474; DP71 chrX:31,266,801–31,266,970), or within the locus (DMD) or 5′ region (DP427).",
         "Figure S1C, Figure S3B, Figure S3C, Figure S3D, Figure S5B, Figure S5C, the recovery rows of Figure S2C, and Figure S2B"),
        ("Strict", "Re-call of this study: a primary alignment crossing the RefSeq junction into the unique first exon within 12 bp at each edge, with at least one supporting read carrying an exactly matching barcode.",
         "Every rate, odds ratio, and test reported as a result of this work, including Figure 1B, Figure 1C, Figure 1E, Figure 1F, Figure S1B, Figure S5D, and Figure S7B"),
    ], columns=["Call set", "Definition", "Panels"])
    import yaml
    FIG = f"{R}/Manuscript/Figures"
    specs = [("Figure 1", f"{FIG}/composite/Figure1.yaml"), ("Figure S1", f"{FIG}/composite/FigureS1.yaml"), ("Figure S2", f"{FIG}/composite/FigureS2.yaml"),
             ("Figure S3", f"{FIG}/composite_nc_trial/FigureS3.yaml"), ("Figure S5", f"{FIG}/composite/FigureS5.yaml"), ("Figure S7", f"{FIG}/composite/FigureS7.yaml")]
    NO_CALL_PANELS = {("Figure 1", "A"), ("Figure 1", "D"), ("Figure S1", "A"), ("Figure S5", "A"), ("Figure S7", "A"), ("Figure S7", "C"), ("Figure S7", "D")}
    ARCHIVED_BY_SPLIT = {("Figure S3", "D")}
    prow = []
    for fig, sp in specs:
        y = yaml.safe_load(open(sp))
        for row in y["rows"]:
            for c in row:
                f = os.path.normpath(os.path.join(os.path.dirname(sp), c["file"]))
                pj = json.load(open(f + ".prov.json"))
                ins = [os.path.basename(i["path"] if isinstance(i, dict) else i) for i in pj.get("inputs", [])]
                if any(i.startswith("barcodes_") for i in ins) or any("celltype_frozen" in i for i in ins):
                    cs = "Archived (published barcode lists)"
                elif any(i in ("technology_comparison.json", "FCtx_L56_subclusters.csv", "fctx_umap_htr2c.csv", "RESULTS_htr2c_within_layer.md") for i in ins) or any(i.endswith(("_reads.tsv",)) for i in ins):
                    cs = "Strict re-call of this study"
                else:
                    cs = "No isoform call (coverage or markers)"
                # X-05: the file-name rule reads the inputs, not what the panel draws. Panels that draw identity, markers,
                # or cluster sizes from a table that also holds the calls carry no call; Figure S3D splits the coverage by
                # the published PacBio DP140 call (column 'DP140 call (published PacBio)' of Source Data S3d).
                if (fig, c["label"]) in NO_CALL_PANELS:
                    cs = "No isoform call (coverage or markers)"
                elif (fig, c["label"]) in ARCHIVED_BY_SPLIT:
                    cs = "Archived (published barcode lists)"
                prow.append({"Figure": fig, "Panel": c["label"], "Panel file": os.path.basename(f), "Inputs recorded in the panel provenance": ", ".join(ins), "Call set read from the inputs": cs})
    pan = pd.DataFrame(prow)
    P = pan.set_index(["Figure", "Panel"])
    for fp in [("Figure S1", "C"), ("Figure S2", "B"), ("Figure S3", "B"), ("Figure S3", "C"), ("Figure S5", "B"), ("Figure S5", "C")]:
        ck.eq(f"archived panel {fp}", P.loc[fp, "Call set read from the inputs"], "Archived (published barcode lists)")
    for fp in [("Figure 1", "B"), ("Figure 1", "C"), ("Figure 1", "E"), ("Figure 1", "F"), ("Figure S1", "B"), ("Figure S5", "D"), ("Figure S7", "B")]:
        ck.eq(f"strict panel {fp}", P.loc[fp, "Call set read from the inputs"], "Strict re-call of this study")
    for fp in sorted(NO_CALL_PANELS):
        ck.eq(f"no-call panel {fp}", P.loc[fp, "Call set read from the inputs"], "No isoform call (coverage or markers)")
    ck.eq("S3D archived", P.loc[("Figure S3", "D"), "Call set read from the inputs"], "Archived (published barcode lists)")
    # X-05: the Panel inputs sheet and the Call sets by panel sheet must name the same panels for each call set
    _cs_txt = dict(zip(callsets["Call set"], callsets["Panels"]))
    for (fg_, pl_), cs_ in P["Call set read from the inputs"].items():
        ref_ = f"Figure {fg_.split()[-1]}{pl_}"
        if cs_.startswith("Archived"):
            assert ref_ not in re.findall(r"Figure \w+", _cs_txt["Strict"]), (ref_, "listed as strict")
        elif cs_.startswith("Strict"):
            assert ref_ not in re.findall(r"Figure \w+", _cs_txt["Archived"]) or ref_ == "Figure S2C", (ref_, "listed as archived")
        else:
            assert ref_ not in re.findall(r"Figure \w+", _cs_txt["Strict"]) + re.findall(r"Figure \w+", _cs_txt["Archived"]), (ref_, "no-call panel listed in a call set")
    for cs_name, lab_ in (("Archived", "Archived"), ("Strict", "Strict")):
        for ref_ in re.findall(r"Figure (S?\d+)([A-Z])\b", _cs_txt[cs_name]):
            got_ = P.loc[(f"Figure {ref_[0]}", ref_[1]), "Call set read from the inputs"]
            assert got_.startswith(lab_) or (ref_ == ("S2", "C")), (cs_name, ref_, got_)
    s3d = P.loc[("Figure S3", "D"), "Inputs recorded in the panel provenance"]
    SRC = [S_QC, S_META, S_PBC["FCtx1"], S_PBC["FCtx2"]]
    sheets = [
        dict(name="Annotation versions", df=ann, description="One row per donor and kind of difference between the per-barcode cell-type assignment written during processing and the final annotation of the source study (4 rows).",
             columns=[("Donor", "FCtx1 or FCtx2."), ("Nuclei in the donor (n)", "Nuclei that passed quality control."),
                      ("Per-barcode assignment during processing", "Cell type in the per-barcode assignment file written during processing."),
                      ("Final annotation of the source study", "Cell type in the final annotation used for every count and rate of this work."),
                      ("Nuclei that differ (n)", "Nuclei with this pair of labels."), ("Excitatory nuclei among them (n)", "Nuclei labeled Ex_* under either assignment."),
                      ("Ex_Neuron_L56 nuclei among them (n)", "Nuclei labeled Ex_Neuron_L56 under either assignment.")],
             sources=SRC),
        dict(name="HTR2C p by annotation", df=hdf, description="Cell-type-stratified association of DP140 with HTR2C under the two assignments, for each donor and platform on the strict call (4 rows).",
             columns=[("Donor", "FCtx1 or FCtx2."), ("Platform", "Long-read platform."), ("DP140+ nuclei, strict call (n)", "Strict call (junction, exact barcode)."),
                      ("HTR2C+ nuclei (n)", "Nuclei with at least one HTR2C UMI."),
                      ("Mantel–Haenszel odds ratio, per-barcode assignment", "Pooled odds ratio over the cell types of the per-barcode assignment with at least one HTR2C+ and one DP140+ nucleus."),
                      ("Cochran–Mantel–Haenszel p, per-barcode assignment", "Two-sided, with continuity correction."),
                      ("Mantel–Haenszel odds ratio, final annotation", "As above, cell types of the final annotation."), ("Cochran–Mantel–Haenszel p, final annotation", "As above.")],
             numfmt={"Mantel–Haenszel odds ratio, per-barcode assignment": "0.00", "Mantel–Haenszel odds ratio, final annotation": "0.00"},
             sources=[S_PBCELLS["FCtx1"], S_PBCELLS["FCtx2"], S_ONTCELLS["FCtx1"], S_ONTCELLS["FCtx2"], S_META, S_HTR, S_TC] + SRC,
             tests=["Cochran–Mantel–Haenszel test"]),
        dict(name="Call sets by panel", df=callsets, description="The two DP140 call sets and the panels that use each (2 rows).",
             columns=[("Call set", "Name used in Methods."), ("Definition", "Rule."), ("Panels", "Figure panels drawn from the call set.")],
             sources=[S_VER, f"{N}/RESULTS_technology_comparison.md"]),
        dict(name="Panel inputs", df=pan, description="One row per panel of Figures 1, S1, S2, S3, S5, and S7 (27 rows) with the input files recorded in its provenance and the call set they imply.",
             columns=[("Figure", "Figure."), ("Panel", "Panel letter."), ("Panel file", "Panel PDF."),
                      ("Inputs recorded in the panel provenance", "Input files listed in the panel's provenance record."),
                      ("Call set read from the inputs", "Archived if the inputs are the published per-isoform barcode lists or the frozen table of the published calls, or if the panel splits the data by the published PacBio call (Figure S3D); strict if the panel draws calls of the re-call of this study; no isoform call if the panel draws cell identity, markers, cluster sizes, or coverage without a DP140 split.")],
             sources=[sp for _, sp in specs]),
        dict(name="Nuclei per rule", df=nuc, description=f"Nuclei called under each rule, for each donor and call ({len(nuc)} rows), including the DP427 call that requires the diagnostic junction.",
             columns=[("Donor", "FCtx1 or FCtx2."), ("Call", "Isoform or locus call."), ("Rule", "Calling rule."), ("Nuclei called (n)", "Nuclei positive under the rule."),
                      ("Of these, in the published set (n)", "Nuclei also in the published per-isoform barcode list, where computed (for the DP427 junction rows, the published DP427 region-proxy list)."), ("Published set (n)", "Size of the published barcode list (for Ex_Neuron_L56, its members in that cell type; for the DP427 junction rows, the published DP427 region-proxy list).")],
             sources=[S_PUB(i, d) for i in ["DMD", "Dp427", "Dp140", "Dp70"] for d in ["FCtx1", "FCtx2"]] + [S_VER, S_PCV["FCtx1"], S_PCV["FCtx2"], S_PBCELLS["FCtx1"], S_PBCELLS["FCtx2"], S_TC, S_QC,
                     S_PBREADS["FCtx1"], S_PBREADS["FCtx2"], S_ONTREADS["FCtx1"], S_ONTREADS["FCtx2"], S_ONTCELLS["FCtx1"], S_ONTCELLS["FCtx2"], S_BCS]),
        dict(name="DP71 by layer", df=lay, description="FCtx1 PacBio DP71 detection in the three excitatory layer classes under the three DP71 call sets (9 rows).",
             columns=[("Call set", "DP71 call set."), ("Layer class", "Excitatory layer class of the final annotation."), ("Excitatory nuclei in the layer (n)", "Denominator."),
                      ("DP71-positive nuclei (n)", "Numerator."), ("DP71 detection (%)", "Numerator over denominator.")],
             numfmt={"DP71 detection (%)": "0.0"}, sources=[S_PUB("Dp70", "FCtx1"), S_PBCELLS["FCtx1"], S_QC]),
        dict(name="Junction reads", df=jr, description="Read-level structure of the PacBio and Nanopore reads covering the DP140 first exon, per donor and platform (4 rows).",
             columns=[("Donor", "FCtx1 or FCtx2."), ("Platform", "Long-read platform (remapped reads of this study)."), ("Reads covering the DP140 first exon (n)", "Primary alignments overlapping the DP140 first-exon window, with or without barcode."),
                      ("Reads crossing the junction into the first exon (n)", "Of those, alignments crossing the RefSeq junction into the first exon with a tolerance of 12 bp at each edge (the rule of the strict call)."),
                      ("Share crossing the junction (%)", "Ratio of the two previous columns."),
                      ("Reads crossing the junction with exact edges (n)", "The same alignments counted with no tolerance at either edge (independent re-run of the alignment audit)."),
                      ("Reads spanning the first exon and 100 bp of both flanks without the junction (n)", "Window reads without the junction whose alignment starts at least 100 bp before and ends at least 100 bp after the first exon (unspliced readthrough).")],
             numfmt={"Share crossing the junction (%)": "0.0"}, sources=[S_PBREADS["FCtx1"], S_PBREADS["FCtx2"], S_ONTREADS["FCtx1"], S_ONTREADS["FCtx2"], S_ALN]),
        dict(name="Barcode controls", df=bcd, description="Specificity controls of the barcode assignment from the long reads (7 rows): the offset 16-mer and decoy-whitelist controls as recorded, and the offset control re-run on every library.",
             columns=[("Control", "Control of the barcode assignment."), ("Library", "Donor and platform, where recorded."),
                      ("Reads tested (n)", "Reads entered into the control (for the re-run, primary locus alignments with the Read-1 primer located)."),
                      ("Whitelist matches, exact (n)", "Reads whose 16-mer matches a whitelist barcode exactly."), ("Whitelist matches, one edit (n)", "Reads whose 16-mer is one substitution from a whitelist barcode."),
                      ("Whitelist matches, total (n)", "Exact plus one-edit matches (for the recorded offset control, the total as recorded)."),
                      ("Whitelist matches (%)", "Total matches over reads tested (for the true position, the share as recorded)."),
                      ("Record", "Where the value was read.")],
             numfmt={"Whitelist matches (%)": "0.00"}, sources=[S_NRES, S_ALN],
             tests=["None"]),
    ]
    notes = [
        "All cell-type counts and rates reported for FCtx1 and FCtx2 used the final annotation of the source study. No excitatory nucleus differed between the two assignments, so the Ex_Neuron_L56 nuclei (184 and 71) and every layer and sub-cluster result are identical under either.",
        "Where the two call sets differ, both values are given. In the remapped reads, the junction requirement removed one nucleus from the 190 of the first-exon window, and the junction set was contained in the window set. The remaining difference from the 191 published calls came from reprocessing.",
        "Each of the eight published DP71 nuclei of FCtx1 not recovered by the first-exon window had its nearest aligned block ending at chrX:31,261,016, the boundary of the first shared exon, so those calls rested on the adjacent shared exon rather than on the unique first exon. The eight nuclei comprised three L2/3, one L4, one SST interneuron, one astrocyte, one OPC, and one oligodendrocyte nucleus, so DP71-positive astrocytes moved from 23 to 22 of 1,776 nuclei under either count.",
        "No filter reproduced the published DP140-positive and DP71-positive sets exactly. The counts under the all-alignment and primary-plus-supplementary rules come from the re-derivation on the per-barcode BAMs of the source study; the primary-only counts were recomputed here from the per-barcode calls.",
        f"The provenance of Figure S3D records only the locus-coverage file ({s3d}); the panel splits that coverage by the published PacBio DP140 call (column DP140 call (published PacBio) of its Source Data).",
        f"The DP427 counts of the archived and window rules are a region-level proxy over the locus 5′ of the DP140 first exon. Requiring the diagnostic DP427 junction leaves {len(j427[('FCtx1','PacBio')][0])} nuclei in FCtx1 and {len(j427[('FCtx2','PacBio')][0])} in FCtx2 on PacBio, and {len(j427[('FCtx1','Nanopore')][0])} in FCtx1 and {len(j427[('FCtx2','Nanopore')][0])} in FCtx2 on Nanopore when the junction read itself must carry an exact barcode ({len(j427[('FCtx1','Nanopore')][1])} and {len(j427[('FCtx2','Nanopore')][1])} when an exact barcode on any read of the nucleus qualifies it).",
        f"With the 12-bp tolerance at each edge, {int(JP['Reads crossing the junction into the first exon (n)'])} FCtx1 PacBio reads cross the DP140 junction; with exact edges, {int(JP['Reads crossing the junction with exact edges (n)'])} do. Much of the PacBio junction signal lies two bases from the annotated edges.",
        f"Barcode-assignment controls: a 16-mer taken 30 nt further into the insert matched the whitelist in {off_k} of {off_n:,} reads, against {true_pct}% at the true position, and a composition-matched decoy whitelist gave {dec_ex} exact and {dec_e1} one-edit assignments. These values come from the analysis summary; the selection of the {off_n:,} reads and the decoy sequences were not kept. Re-running the offset control on every primary locus read with the primer located gave " + ", ".join(f"{int(x['Whitelist matches, total (n)'])} of {int(x['Reads tested (n)']):,} ({x['Library']})" for _, x in rerun.iterrows()) + ".",
    ]
    finish(10, "Annotation versions and DP140 call sets of the human long-read data", sheets,
           "Nucleus (two donors); read for the sheets Junction reads and Barcode controls. Counts are descriptive of these two donors.",
           [("Cochran–Mantel–Haenszel test", "DP140 by HTR2C status stratified by cell type, cell types with at least one HTR2C+ and one DP140+ nucleus, continuity-corrected.")],
           "OPC, oligodendrocyte precursor cell; SST, somatostatin; UMI, unique molecular identifier; BAM, binary alignment map; CMH, Cochran–Mantel–Haenszel.",
           notes, ck, from_ms=["Call-set definitions of the sheet Call sets by panel (Methods text)", "Notes 2 and 3 (text of gen2_supp_package.md, values checked against the primary data)"],
           extra={"from_analysis_summary_only": [f"Barcode controls rows 1-3 (offset 16-mer {off_k} of {off_n:,}, {true_pct}% at the true position, decoy {dec_ex} exact and {dec_e1} one-edit): read from Analysis/2026-09-03_full_reaudit/N_fctx_ont/RESULTS.md; no per-read output or decoy sequence file exists, so these three rows cannot be recomputed. Rows 4-7 are recomputed from alignment_summary.json."]},
           points=[
               "Title: Annotation versions and DP140 call sets of the human long-read data (FCtx1 and FCtx2; eight data sheets). Cited in Methods as the table for the call rules, the junction reads and the barcode controls.",
               f"Sheet 'Annotation versions': one row per donor and kind of difference between the per-barcode assignment and the final annotation (4 rows). FCtx1 {tot['FCtx1']} of {len(final['FCtx1']):,} nuclei differ ({list(ann['Nuclei that differ (n)'])[0]} In_Neuron_SST per barcode but In_Neuron_PVALB final; {list(ann['Nuclei that differ (n)'])[1]} Lymphocyte per barcode but Astrocyte final); FCtx2 {tot['FCtx2']} of {len(final['FCtx2']):,} ({list(ann['Nuclei that differ (n)'])[2]} and {list(ann['Nuclei that differ (n)'])[3]} of the same two kinds). No excitatory nucleus differs; Ex_Neuron_L56 is 184 and 71 under both.",
               "Sheet 'HTR2C p by annotation': cell-type-stratified DP140 by HTR2C association on the strict call under the two assignments (Cochran–Mantel–Haenszel test, continuity-corrected), per donor and platform (4 rows).",
               "Sheets 'Call sets by panel' and 'Panel inputs': the archived (published window) and strict (junction, exact barcode) call sets and which panels use each, read from the panel provenance.",
               f"Sheet 'Nuclei per rule' ({len(nuc)} rows): nuclei called under each rule (archived window call, window re-derivations, first-exon window, strict junction call) per donor and isoform, with overlap with the published lists; archived counts FCtx1 191 DP140, 1,533 DP427, 64 DP71; FCtx2 13, 511, 6. Includes the DP427 diagnostic-junction call: 0 nuclei on PacBio in both donors; on Nanopore {len(j427[('FCtx1','Nanopore')][0])} in FCtx1 and {len(j427[('FCtx2','Nanopore')][0])} in FCtx2 with the read-specific exact-barcode rule ({len(j427[('FCtx1','Nanopore')][1])} and {len(j427[('FCtx2','Nanopore')][1])} if an exact barcode elsewhere in the nucleus qualifies the read). The FCtx2 Nanopore value is not stated in the text.",
               f"Sheet 'DP71 by layer' (9 rows): FCtx1 PacBio DP71 detection in L2/3, L4 and L5/6 excitatory nuclei under three call sets; first-exon window {kW[0]}, {kW[1]}, {kW[2]} of 985, 464, 184; strict {kS[0]}, {kS[1]}, {kS[2]}.",
               f"Sheet 'Junction reads' (4 rows, unit read): per donor and platform, reads covering the DP140 first exon, reads crossing the junction with 12-bp tolerance and with exact edges, and unspliced reads spanning both flanks; FCtx1 Nanopore {int(J['Reads crossing the junction into the first exon (n)']):,} of {int(J['Reads covering the DP140 first exon (n)']):,} ({J['Share crossing the junction (%)']:.1f}%) cross the junction and {int(J['Reads spanning the first exon and 100 bp of both flanks without the junction (n)'])} span unspliced; FCtx1 PacBio junction reads {int(JP['Reads crossing the junction into the first exon (n)'])} with tolerance, {int(JP['Reads crossing the junction with exact edges (n)'])} with exact edges.",
               f"Sheet 'Barcode controls' (7 rows): offset 16-mer control {off_k} of {off_n:,} reads against {true_pct}% at the true position; decoy whitelist {dec_ex} exact and {dec_e1} one-edit assignments (both as recorded in the analysis summary; read selection and decoy sequences not kept); offset control re-run on all four libraries (" + ", ".join(f"{int(x['Whitelist matches, total (n)'])} of {int(x['Reads tested (n)']):,} in {x['Library']}" for _, x in rerun.iterrows()) + ").",
               "Unit: nucleus (two donors), read for the sheets 'Junction reads' and 'Barcode controls'; counts are descriptive. Only test: Cochran–Mantel–Haenszel.",
           ])


# ================================================================================================
# markdown table parser for the descriptive tables copied from the specification
# ================================================================================================
def spec_table(heading, anchor):
    lines = TEXT["spec"].splitlines()
    i = next(k for k, l in enumerate(lines) if l.startswith(heading))
    i = next(k for k in range(i, len(lines)) if anchor in lines[k])
    i = next(k for k in range(i, len(lines)) if lines[k].startswith("|"))
    rows = []
    while i < len(lines) and lines[i].startswith("|"):
        cells = [c.strip() for c in re.split(r"(?<!\\)\|", lines[i])[1:-1]]
        rows.append([c.replace("\\|", "|") for c in cells]); i += 1
    return rows[0], [r for r in rows[2:]]


def clean(s):
    keys = re.findall(r"@([A-Za-z0-9_]+)", s)
    s = re.sub(r"\s*\[@[^\]]+\]", "", s)
    s = s.replace("*", "").replace("`", "")
    for a_, b_ in [("Cajal", "Retzius"), ("Cochran", "Armitage"), ("Kruskal", "Wallis"), ("Mann", "Whitney"), ("Benjamini", "Hochberg"),
                   ("Mantel", "Haenszel"), ("Breslow", "Day"), ("Kolmogorov", "Smirnov")]:
        s = s.replace(f"{a_}-{b_}", f"{a_}–{b_}")                       # X-01
    return s.strip(), ", ".join(keys)


# ================================================================================================
# Supplementary Data 11: external datasets and resources
# ================================================================================================
def sd11():
    ck = Check("SD11")
    hdr, rows = spec_table("#### Supplementary Data 11", "Datasets and resources")
    ck.eq("15 rows", len(rows), 15)
    MAN_PUB = f"{A}/2026-09-03_full_reaudit/audit/data/PUBLIC_DATA_MANIFEST.tsv"
    S_GAND = f"{A}/2026-09-24_mgi_strict_orthology/analysis_04_gandal.py"
    S_OMS = f"{A}/2026-09-24_mgi_strict_orthology/results/orthology_map_summary.json"
    pm = pd.read_csv(MAN_PUB, sep="\t").set_index("dataset")
    tas = pm.loc["Allen_Tasic2018_mouse_VISp_SMARTseq"]
    gand_file = re.search(r'GANDAL = f".*?/([^/"]+\.csv)"', open(S_GAND).read()).group(1)
    oms = json.load(open(S_OMS))["expressed_baseMean5"]
    ck.eq("MGI renamed resolved", oms["renamed_resolved"], 231); ck.eq("MGI unresolved", oms["dropped_unresolved_or_ambiguous"], 5)
    ck.eq("expressed 7687", oms["n"], 7687)
    ck.txt("231 of the 7,687 expressed genes resolved to current symbols", "spec")
    org = {"28126_D84": 9018, "19101_D137": 4383, "21792_D89": 2321, "21792_D145": 6588}
    ck.txt("22,310 cells collected at D84, D89, D137, and D145")
    ck.eq("organoid total", sum(org.values()), 22310)
    ck.txt("(PRJNA947248; 22,310 cells")
    ck.txt("iPSYCH-PGC ASD 2017, N=46,350")
    S_GSA = f"{A}/2026-09-24_scdrs_magma_mgi/results/asd_136set_mgi.gsa.out"
    gsa = open(S_GSA).read()
    ck.eq("MAGMA N", re.search(r"MEAN_SAMPLE_SIZE = (\d+)", gsa).group(1), "46350"); ck.eq("MAGMA genes", re.search(r"TOTAL_GENES = (\d+)", gsa).group(1), "18349")
    out = []
    for r in rows:
        d = dict(zip(hdr, r))
        name, key = clean(d["Dataset or resource"])
        files, _ = clean(d["Files, release, or accession"])
        size, _ = clean(d["Size"]); notes, _ = clean(d["Labels and notes"])
        if "(release as in Figure S6)" in files:      # X-08: name the release instead of pointing to a figure
            ck.txt("SEA-AD whole-taxonomy dataset (2024-02-13 release", "v3")
            files = files.replace("(release as in Figure S6)", "(2024-02-13 release)")
        if name.startswith("Mouse visual cortex SMART-seq"):
            files = f"VISp release {tas.local_file.split('/')[-1].replace('.zip', '')} (Allen Cell Types Database), exon count matrix mouse_VISp_2018-06-14_exon-matrix.csv; retrieved {tas.retrieved_utc}"
        if name.startswith("Cross-disorder cortical expression"):
            files = f"Supplementary Table S1 of the study, microarray meta-analyses ({gand_file}, from the authors' GitHub repository), column <DISORDER>.beta_log2FC"
        out.append({"Dataset or resource": name, "Citation key": key, "Files, release, or accession": files, "Size": size, "Labels and notes": notes})
    # the human cortex data of the two donors (added 2026-09-29; text of the Methods and Data availability sections)
    out.insert(0, {"Dataset or resource": "Human frontal cortex single-nucleus isoform RNA sequencing (donors FCtx1 and FCtx2)", "Citation key": "hardwick2022",
                   "Files, release, or accession": "GEO GSE178175. Short-read count matrices: FCtx1 from GSM5381311; FCtx2 provided by the authors of the source study, "
                       "as the files under GSM5381312 duplicate those of GSM5381311. Long reads from SRA: PacBio runs SRR14808728 to SRR14808735 (FCtx1) and "
                       "SRR14808736 to SRR14808742 (FCtx2); Nanopore runs SRR14808743 to SRR14808745 (FCtx1) and SRR14808746 to SRR14808747 (FCtx2)",
                   "Size": "8,825 and 8,047 barcodes in the short-read matrices; 8,055 and 7,075 nuclei after quality control",
                   "Labels and notes": "Cell types annotated in this study from the short-read data (Methods)"})
    ck.txt("8,055 and 7,075 passed the quality control")
    df = pd.DataFrame(out)
    sheet = dict(name="Datasets and resources", df=df, description=f"One row per external dataset or resource ({len(df)} rows).",
                 columns=[("Dataset or resource", "External dataset, database, or gene annotation used."), ("Citation key", "Reference of the dataset in the reference list (citation key)."),
                          ("Files, release, or accession", "Files, release, or accession used."), ("Size", "Size of the data used."), ("Labels and notes", "Labels used and notes on processing.")],
                 sources=[f"{NR}/gen/gen2_supp_package.md", MAN_PUB, S_GAND, S_OMS, S_GSA])
    notes = ["The rows list the resources named in Methods; the release of the mouse visual cortex data and the file of the cross-disorder tables were read from the download manifest and the analysis script."]
    finish(11, "External datasets and resources, with versions and accessions", [sheet], "Not applicable (list of resources).", [("None", "Descriptive table.")],
           "SEA-AD, Seattle Alzheimer's Disease Brain Cell Atlas; WHB, whole human brain; iPSC, induced pluripotent stem cell; ASD, autism spectrum disorder; MAGMA, multi-marker analysis of genomic annotation; GO, Gene Ontology; MGI, Mouse Genome Informatics; VISp, primary visual cortex.",
           notes, ck, from_ms=["All 15 rows (dataset names, files, sizes, labels) copied from the Supplementary Data 11 table of gen/gen2_supp_package.md, except the two cells filled from primary files (Tasic release, Gandal file)", "The row of the human frontal cortex data (accessions and sizes) copied from the Methods and Data availability text of the third version"], points=[
               "Title: External datasets and resources, with versions and accessions (one data sheet, 'Datasets and resources').",
               f"Rows: one per external dataset, database, or gene annotation used ({len(df)} rows); no statistical unit (list of resources).",
               "Columns: dataset or resource, citation key, files/release/accession, size of the data used, and the labels used with processing notes.",
               f"Includes the human long-read and short-read data of the two frontal-cortex donors, the iPSC-derived organoid data (22,310 cells at D84, D89, D137, and D145; PRJNA947248), BrainSpan, the idiopathic ASD single-nucleus reference, the mouse visual cortex SMART-seq release ({tas.local_file.split('/')[-1].replace('.zip', '')}), the cross-disorder cortical expression tables, and the ASD GWAS (iPSYCH-PGC 2017, N=46,350) used for MAGMA.",
               "No test (descriptive table). The rows were copied from the Methods text; the mouse visual cortex release and the cross-disorder file were read from the download manifest and the analysis script.",
           ])


# ================================================================================================
# Supplementary Data 12: parameters of the analyses
# ================================================================================================
def sd12():
    ck = Check("SD12")
    hdr, rows = spec_table("#### Supplementary Data 12", "Parameters")
    ck.eq("11 rows", len(rows), 11)
    S_F3 = f"{RI}/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"
    S_MAP = f"{A}/2026-09-24_scdrs_magma_mgi/results/mapping_summary.json"
    S_GS = f"{A}/2026-09-24_scdrs_magma_mgi/results/gs_in_filtered_h5ad.tsv"
    S_US = f"{A}/2026-09-24_mgi_strict_orthology/audit/results/universe_sizes.tsv"
    S_OMS = f"{A}/2026-09-24_mgi_strict_orthology/results/orthology_map_summary.json"
    S_DEP = f"{A}/2026-09-28_regulon_depth/results/animal_depth.tsv"
    f3 = pd.read_csv(S_F3); f3 = f3[f3.dp140_effect != "NS"]
    down = int((f3.dp140_effect == "DP140_loss_Down").sum()); up = int((f3.dp140_effect == "DP140_loss_Up").sum())
    ck.txt(f"136 genes called ({down} lower and {up} higher in mdx52)", "spec")
    mp = json.load(open(S_MAP)); gs = pd.read_csv(S_GS, sep="\t").set_index("set")
    ck.txt(f"{mp['magma_to_mouse']['mapped_strict_entrez']:,} of the {mp['magma_to_mouse']['magma_genes']:,} MAGMA genes map", "spec")
    ck.txt(f"{int(gs.loc['mgi_strict_top500','in_filtered_h5ad'])} of the 500 pass the gene filter", "spec")
    ck.eq("top500 max p < 0.0103", mp["top_set"]["after_mapping"]["max_P"] < 0.0103, True)
    ck.txt(f"drawn from the {mp['top_set']['after_mapping']['human_rank_of_last']} most significant human genes", "spec")
    s = mp["set136"]
    ck.txt(f"{s['strict_entrez_in_gene_loc']} are in the NCBI37.3 gene locations ({s['down_in_gene_loc']} of the {s['n_down']} down-regulated and all {s['up_in_gene_loc']} up-regulated)", "spec")
    ck.eq("h5ad genes", mp["map"]["h5ad_genes"], 21823); ck.txt("Bonferroni over all 21,823 genes", "spec")
    us = pd.read_csv(S_US, sep="\t").set_index("mode").loc["uppercase"]
    ck.txt(f"Universe of the {int(us.baseMean5):,} expressed genes", "spec"); ck.txt(f"Drawn from the {int(us.baseMean1):,} genes with baseMean ≥ 1", "spec")
    dep = pd.read_csv(S_DEP, sep="\t")
    n2001 = int(dep[dep.genotype.isin(["mdx23", "mdx52"])].n_nuclei.sum())
    ck.txt(f"Nucleus ({n2001:,} PN_L6_Htr2c nuclei)", "spec")
    out = []
    for r in rows:
        d = dict(zip(hdr, r)); rec = {}
        for c in hdr[1:]:
            rec[c], _ = clean(d[c])
        out.append(rec)
    df = pd.DataFrame(out)
    # item C: the cells that pointed to a legend now carry the values, read from the primary files and checked against the legends
    S_EDG = f"{A}/2026-06-19_additional_9_analyses/passA/A1_edgeR_QLF_mdx23_vs_mdx52.csv"
    S_NEB = f"{A}/2026-06-19_additional_9_analyses/passA/A2_NEBULA_mdx23_vs_mdx52.csv"
    S_FGS = f"{A}/2026-06-19_additional_9_analyses/passA/A3_fgsea_GOBP_mouse.csv"
    S_GAN = f"{A}/2026-06-19_additional_9_analyses/A6_Gandal_cross_disorder.csv"
    S_REGA = f"{A}/2026-09-28_regulon_depth/results/regulon_depth_all.tsv"
    MG = f"{A}/2026-09-24_mgi_strict_orthology"; sys.path.insert(0, MG)
    ar = importlib.import_module("analysis_01_reference_sets")
    e = pd.read_csv(S_EDG); sig = e[(e.FDR < 0.05) & (e.logFC.abs() > 0.25)]
    nb = pd.read_csv(S_NEB); conv = nb[nb.convergence > -20]; nfail = int((nb.convergence <= -20).sum())
    nbq = bh(conv.p_mdx52.values).min()
    fg = pd.read_csv(S_FGS)
    n_anim = int(dep[dep.genotype.isin(["mdx23", "mdx52"])].shape[0])
    ck.txt(f"{len(e):,} genes tested after filterByExpr, {len(sig)} significant at FDR<0.05 with |log2FC|>0.25 (", "v3")
    ck.eq("edgeR significant genes", sorted(sig.gene), ["Maml3", "Nr4a1", "Nr4a3", "Pamr1", "Rassf3"])
    ck.txt(f"({len(nb):,} genes, {n2001:,} nuclei, {n_anim} animals)", "v3")
    ck.txt(f"{nfail:,} genes ({100*nfail/len(nb):.1f}%) fail, and no gene among the {len(conv):,} that converge reaches FDR<0.05", "v3")
    ck.txt(f"(minimum q={nbq:.2f})", "v3")
    ck.txt(f"0 of {len(fg):,} sets reach padj<0.05, the smallest being {fg.padj.min():.2f}", "v3"); ck.eq("fgsea none significant", int((fg.padj < 0.05).sum()), 0)
    gan = pd.read_csv(S_GAN)
    mpo = pd.read_csv(f"{MG}/results/orthology_map.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("gene")
    sf_h = set(ar.hgnc_sets()["SFARI"])
    gan["sfari"] = [bool(mpo.strict_human_hgnc.get(gg, "")) and mpo.strict_human_hgnc.get(gg, "") in sf_h for gg in gan.gene]
    comps = []
    for subset, sub in [("full set", gan), ("SFARI Score 1+2 subset", gan[gan.sfari])]:
        for dis in ["ASD", "BD", "SCZ"]:
            v = sub[f"{dis}_concordant"].dropna()
            comps.append((subset, dis, int(v.sum()), len(v), stats.binomtest(int(v.sum()), len(v), 0.5).pvalue))
    cq = bh([c[4] for c in comps])
    ck.eq("concordance counts", [(c[2], c[3]) for c in comps], [(84, 126), (75, 112), (68, 112), (18, 28), (18, 25), (15, 25)])
    ck.txt(f"q={cq[0]:.4f} for both; schizophrenia q={cq[2]:.3f}, SFARI subset q={cq[3]:.2f}, {cq[4]:.3f} and {cq[5]:.2f}", "v3"); ck.eq("ASD and BD q equal", f"{cq[0]:.4f}", f"{cq[1]:.4f}")
    n_asd = int(gan.ASD_log2FC.notna().sum()); n_sb = int(gan.SCZ_log2FC.notna().sum())
    ck.eq("BD estimates = SCZ estimates", int(gan.BD_log2FC.notna().sum()), n_sb)
    ck.txt(f"Of the {len(gan)} signature genes, {n_asd} had an ASD estimate and {n_sb} a schizophrenia or bipolar disorder estimate", "v3")
    ck.txt(f"({int(gan.sfari.sum())} genes, of which {comps[3][3]} have an ASD estimate)", "v3")
    n_reg = len(pd.read_csv(S_REGA, sep="\t"))
    legend_vals = {
        ("edgeR-QLF", "Tested universe and counts"): f"{len(e):,} genes tested after filterByExpr (per-animal pseudo-bulk matrix, four animals per genotype); {len(sig)} genes at FDR<0.05 with |log2FC|>0.25 ({', '.join(sorted(sig.gene))})",
        ("edgeR-QLF", "Adjustment"): f"Benjamini–Hochberg FDR over the {len(e):,} tested genes; significance at FDR<0.05 with |log2FC|>0.25",
        ("NEBULA", "Tested universe and counts"): f"{len(nb):,} genes, {n2001:,} nuclei, {n_anim} animals; {nfail:,} genes ({100*nfail/len(nb):.1f}%) with a convergence code of −20 or lower; {len(conv):,} converged genes; minimum q {nbq:.2f}",
        ("Ranked-list GSEA", "Tested universe and counts"): f"{len(fg):,} GO biological-process sets tested; 0 at padj<0.05 (smallest padj {fg.padj.min():.2f})",
        ("Cross-disorder directional concordance", "Tested universe and counts"): f"{len(gan)} signature genes, of which {n_asd} have an ASD estimate and {n_sb} a schizophrenia or bipolar disorder estimate in the cross-disorder table (Supplementary Data 11); SFARI Score 1+2 subset {int(gan.sfari.sum())} genes ({comps[3][3]} with an ASD estimate, {comps[4][3]} with a schizophrenia or bipolar disorder estimate)",
        ("Cross-disorder directional concordance", "Adjustment"): f"Binomial p unadjusted; Benjamini–Hochberg across the six disorder-by-set comparisons (three disorders by full set and SFARI subset): q={cq[0]:.4f} for the full-set ASD and bipolar disorder results, {cq[2]:.3f} for schizophrenia, {cq[3]:.2f}, {cq[4]:.3f} and {cq[5]:.2f} for the SFARI subset",
        ("SCENIC", "Adjustment"): f"Benjamini–Hochberg across the {n_reg} regulons in each model; Storey q as an alternative (Supplementary Data 9); within-family adjustment for the prespecified transcription factors",
    }
    replaced = []
    for (an, col), val in legend_vals.items():
        ix = df.index[df.Analysis == an]; assert len(ix) == 1, an
        old = df.at[ix[0], col]; assert old.startswith("As in"), (an, col, old)
        df.at[ix[0], col] = val; replaced.append({"analysis": an, "column": col, "old": old, "new": val})
    assert not any(str(v).startswith("As in") for v in df.values.ravel()), "legend pointer left"
    # VM-11: the scDRS row names the nucleus filter as well as the gene filter (values from the scDRS log, the filter
    # script, and the group table, as in Supplementary Data 7)
    S_FILT = f"{A}/2026-09-28_r4_unverifiable/scdrs_contrib_depth.py"
    S_LOG = f"{A}/2026-09-24_scdrs_magma_mgi/logs/03_compute_g500_c10000.log"
    S_NALL = f"{A}/2026-09-15_pt_ct_markers/results/marker_detection_by_celltype.csv"
    ftxt = open(S_FILT).read()
    min_genes = int(re.search(r"keepc = ngc >= (\d+)", ftxt).group(1)); min_cells = int(re.search(r"keepg = ncell >= (\d+)", ftxt).group(1))
    n_scored = int(re.search(r"n_cell=(\d+), n_gene=\d+", open(S_LOG).read()).group(1))
    n_all = int(pd.read_csv(S_NALL).n_cells.astype(int).sum())
    ck.eq("scDRS nucleus filter", min_genes, 250); ck.eq("scDRS gene filter (SD12)", min_cells, 50)
    ck.eq("scDRS nuclei scored (SD12)", n_scored, 79314); ck.eq("nuclei in object (SD12)", n_all, 83364)
    ck.txt(f"nuclei with at least {min_genes} detected genes and genes detected in at least {min_cells} nuclei), which left {n_scored:,} of the {n_all:,} nuclei", "v3")
    ix = df.index[df.Analysis == "scDRS"]; assert len(ix) == 1
    old_sc = df.at[ix[0], "Software call and parameters"]
    tail = f"; gene filter of detection in at least {min_cells} cells"
    assert old_sc.endswith(tail), old_sc
    df.at[ix[0], "Software call and parameters"] = (old_sc[: -len(tail)] + f"; nucleus filter of at least {min_genes} detected genes "
                                                    f"({n_scored:,} of the {n_all:,} nuclei pass); gene filter of detection in at least {min_cells} nuclei")
    ck.eq("pointer cells replaced", len(replaced), 7)
    cols = [(c, {"Analysis": "Analysis.", "Figure": "Figure panels that show the analysis.", "Unit": "Statistical unit.",
                 "Software call and parameters": "Software call with its non-default parameters.", "Input gene set or ranking": "Gene set or ranking entered into the analysis.",
                 "Tested universe and counts": "Universe tested, with the counts at each step.", "Adjustment": "Multiple-testing adjustment."}[c]) for c in hdr[1:]]
    sheet = dict(name="Parameters", df=df, columns=cols, description="One row per analysis (11 rows): figure, unit, software call, input, tested universe, and adjustment.",
                 sources=[f"{NR}/gen/gen2_supp_package.md", S_F3, S_MAP, S_GS, S_US, S_OMS, S_DEP, S_EDG, S_NEB, S_FGS, S_GAN, f"{MG}/results/orthology_map.tsv", S_REGA, S_FILT, S_LOG, S_NALL])
    notes = ["The rows summarize the analyses described in Methods; the counts that exist in primary output files were checked against them.",
             f"The tested universes and adjustments of edgeR-QLF, NEBULA, ranked-list GSEA, the cross-disorder concordance and SCENIC were read from the output files of those analyses ({len(e):,} genes for edgeR-QLF, {len(nb):,} genes for NEBULA of which {len(conv):,} converged, {len(fg):,} gene sets for GSEA, {len(gan)} signature genes for the concordance)."]
    finish(12, "Parameters, tested universes, gene sets, and adjustment families of the sensitivity, common-variant, cell–cell communication, and regulon analyses", [sheet],
           "Given per analysis in the column Unit.", [("As listed per row", "See the column Software call and parameters and the column Adjustment.")],
           "edgeR-QLF, edgeR quasi-likelihood F-test; GSEA, gene set enrichment analysis; MSigDB, Molecular Signatures Database; GO, Gene Ontology; MAGMA, multi-marker analysis of genomic annotation; scDRS, single-cell disease relevance score; GWAS, genome-wide association study; SCENIC, single-cell regulatory network inference and clustering; MGI, Mouse Genome Informatics.",
           notes, ck, from_ms=["All 11 rows copied from the Supplementary Data 12 table of gen/gen2_supp_package.md; not in primary files: '321 candidates pass the two gates', 'drawing from the 7,687-gene universe changes no value by more than 0.02-fold', '106 of the 136 genes lie in the top expression decile', 'Approximately 6,000 features', '20 cell types as groups'",
                                 "Seven cells that read 'As in the Figure S11A/S11B/S11C/S16 legend' or 'As in Methods and Supplementary Data 9' now carry the legend values (edgeR-QLF 6,702 genes and 5 significant; NEBULA 9,089 genes, 2,001 nuclei, 8 animals, 4,783 failed, 4,306 converged, minimum q 0.71; GSEA 2,358 sets, minimum padj 0.63; concordance 136/126/112 genes, SFARI subset 30/28/25 and the six BH q values; SCENIC 192 regulons). Wording follows the legends; every number was recomputed from the primary output files named in the sheet sources and asserted against the v3 legends (see legend_values_replaced)."],
           extra={"legend_values_replaced": replaced},
           points=[
               "Title: Parameters, tested universes, gene sets, and adjustment families of the sensitivity, common-variant, cell–cell communication, and regulon analyses (one data sheet, 'Parameters').",
               "Rows: one per analysis (11 rows); the unit differs by analysis and is given in the column Unit.",
               "Columns: analysis, figure panels, statistical unit, software call with non-default parameters, input gene set or ranking, tested universe with counts at each step, and multiple-testing adjustment.",
               f"The tested universe and adjustment are written in the cells, not by reference to legends: edgeR-QLF {len(e):,} genes, {len(sig)} at FDR<0.05 with |log2FC|>0.25; NEBULA {len(nb):,} genes ({n2001:,} nuclei, {n_anim} animals), {len(conv):,} converged, Benjamini–Hochberg over the converged genes (minimum q {nbq:.2f}); ranked-list GSEA {len(fg):,} sets, none at padj<0.05; cross-disorder concordance {len(gan)} genes ({n_asd} with an ASD estimate), Benjamini–Hochberg across six disorder-by-set comparisons.",
               "Tests named per row (edgeR quasi-likelihood F-test, NEBULA mixed model, fgsea, exact binomial and Fisher tests, MAGMA, scDRS, CellChat, SCENIC with limma); the rows are descriptive.",
               "Some counts are from the Methods text only and not in primary files (listed in the manifest from_manuscript_text).",
           ])


# ================================================================================================
# Supplementary Data 13: curated gene sets
# ================================================================================================
def sd13():
    ck = Check("SD13")
    MG = f"{A}/2026-09-24_mgi_strict_orthology"
    sys.path.insert(0, MG)
    ar = importlib.import_module("analysis_01_reference_sets")
    PGL = f"{RI}/public_gene_lists"
    S_U = f"{A}/2026-09-03_full_reaudit/B_expressed_universe/expressed_universe_baseMean5.txt"
    S_MEM = f"{MG}/audit/results/reference_memberships.tsv"
    S_MAP = f"{MG}/results/orthology_map.tsv"
    S_SIZES = f"{MG}/audit/results/reference_sizes.tsv"
    S_CT = f"{MG}/results/class_tests_A_matched.tsv"
    S_SYNZIP = f"{PGL}/SynGO/syngo1.3_complete_data.zip"
    S_G2P = f"{PGL}/DDG2P/G2P_all_2026-04-28.csv"; S_GENCC = f"{PGL}/GENCC/gencc_submissions_20260428.csv"
    S_SFARI = f"{PGL}/SFARI/sfari_gene_20260428.csv"; S_VEL = f"{PGL}/Velmeshev_2019_ASD/velmeshev_2019_HTR2C_subcluster_significant.csv"
    S_ANN = f"{PGL}/SynGO_extracted/annotations.xlsx"; S_ONT = f"{PGL}/SynGO_extracted/ontologies.xlsx"; S_GENES = f"{PGL}/SynGO_extracted/genes.xlsx"
    U = set(open(S_U).read().split())
    ck.eq("universe", len(U), 7687)
    mp = pd.read_csv(S_MAP, sep="\t", dtype=str, keep_default_na=False)
    mp = mp[mp.uppercase.isin(U)]
    ck.eq("universe rows in map", mp.uppercase.nunique(), 7687)
    strict = set(h for h in mp.strict_human_hgnc if h)
    n1to1 = int((mp.strict_human_hgnc != "").sum())
    ck.eq("strict 1:1", n1to1, 7376); ck.txt("7,376 of the 7,687 expressed genes had a one-to-one human ortholog")
    ck.txt(f"the {7687 - n1to1} of them without a one-to-one human ortholog", "spec")
    hs = ar.hgnc_sets()
    # focused compartment terms
    ann = pd.read_excel(S_ANN); ont = pd.read_excel(S_ONT)
    kids = collections.defaultdict(list)
    for p_, c_ in zip(ont.parent_id, ont.id): kids[p_].append(c_)
    def desc(t, seen=None):
        seen = set() if seen is None else seen
        if t in seen: return seen
        seen.add(t)
        for c_ in kids.get(t, []): desc(c_, seen)
        return seen
    term = lambda go: ar.split_semicolons(ann.loc[ann.go_id.isin(desc(go)), "hgnc_id"].dropna())
    post, pre = term("GO:0098794"), term("GO:0098793")
    hs = dict(hs); hs["SynGO_AZ"] = term("GO:0048786"); hs["SynGO_SV"] = term("GO:0008021")
    ck.eq("post-only", hs["SynGO_post_only"], post - pre)
    ck.txt(f"after removal of the {len(post & pre)} genes shared with the presynapse", "spec")
    # unsplit counting of the semicolon-joined paralog groups (for the note)
    uall = set(ann.hgnc_id.dropna().astype(str))
    upost = set(ann.loc[ann.go_id.isin(desc("GO:0098794")), "hgnc_id"].dropna().astype(str)); upre = set(ann.loc[ann.go_id.isin(desc("GO:0098793")), "hgnc_id"].dropna().astype(str))
    n_unsplit, n_split, n_post_unsplit = len(uall), len(ar.split_semicolons(uall)), len(upost - upre)
    ck.txt(f"gave {n_unsplit:,} in place of {n_split:,} genes and {n_post_unsplit} in place of {len(hs['SynGO_post_only'])} postsynaptic-only genes", "spec")
    expr_strict = {k: sum(1 for h in mp.strict_human_hgnc if h and h in v) for k, v in hs.items()}
    mem = pd.read_csv(S_MEM, sep="\t")
    expr_upper = {k: len(set(g.human_symbol) & U) for k, g in mem.groupby("reference")}
    ct = pd.read_csv(S_CT, sep="\t")
    ctd = {(r["mode"], r["set"]): int(r["n_in"]) for _, r in ct[ct.contrast.str.startswith("mdx23_vs_mdx52")].iterrows()}
    for k in ["SFARI", "SynGO", "SynGO_post_only", "GENCC"]:
        ck.eq(f"strict expressed {k} = class test", expr_strict[k], ctd[("strict", k)])
        ck.eq(f"uppercase expressed {k} = class test", expr_upper[k], ctd[("uppercase", k)])
    for k, v in [("SFARI", 664), ("SynGO", "1,261"), ("SynGO_post_only", 476), ("GENCC", 964)]:
        ck.txt(f"| {v} |", "spec")
    sizes = pd.read_csv(S_SIZES, sep="\t").set_index("reference").n
    for k, v in [("SFARI", "952"), ("SynGO", "1,789"), ("SynGO_post_only", "618"), ("SynGO_pre_only", "380"), ("GENCC", "1,282"), ("G2P_DD", "2,544")]:
        ck.eq(f"size {k}", f"{int(sizes[k]):,}", v); ck.txt(f"| {v} |", "spec")
    g2p = pd.read_csv(S_G2P, low_memory=False); gc = pd.read_csv(S_GENCC, low_memory=False)
    ck.txt(f"| {g2p['gene symbol'].str.upper().nunique():,} unique genes ({len(g2p):,} gene-disease records) |", "spec")
    vel = pd.read_csv(S_VEL, index_col=0)
    ck.txt(f"| {len(vel)} ({int((vel.avg_log2FC > 0).sum())} higher in controls, {int((vel.avg_log2FC < 0).sum())} higher in ASD) |", "spec")
    zi = zipfile.ZipFile(S_SYNZIP); zdate = sorted({datetime.date(*i.date_time[:3]).isoformat() for i in zi.infolist()})
    ck.eq("SynGO release file date", zdate, ["2025-03-29"])
    gmax = str(gc.submitted_run_date.max()); pmax = str(g2p["date of last review"].max())[:10]
    ck.txt(f"latest submission run date {gmax}", "lookup"); ck.txt(f"latest record review date {pmax}", "lookup")
    dl = "2026-04-28"
    # item 13: same wording as the Reagents table of Methods; item G: SynGO version string
    ck.txt(f"| GenCC | @distefano2022 | No release number; downloaded {dl} |", "methodsB")
    ck.txt(f"European Bioinformatics Institute | No release number; downloaded {dl} |", "methodsB")
    ck.eq("GenCC latest run date (item 13)", gmax, "2026-04-26"); ck.eq("G2P latest review date (item 13)", pmax, "2026-04-23")
    ck.eq("download date in file names", (os.path.basename(S_G2P), os.path.basename(S_GENCC)), (f"G2P_all_{dl}.csv", f"gencc_submissions_{dl.replace('-', '')}.csv"))
    ck.txt("| SynGO database | @koopmans2019 | v1.3 |", "methodsB")
    rows = [
        ("SFARI Gene Score 1 and Score 2", "SFARI Gene (gene.sfari.org)", "abrahams2013", f"Downloaded {dl} (sfari_gene_20260428.csv); no release number used", "SFARI", "Score 1 (high confidence) and Score 2 (strong candidate) ASD risk genes; joined on the Ensembl identifier through HGNC"),
        ("SynGO synapse-annotated genes", "SynGO", "koopmans2019", f"v1.3 (release files dated {zdate[0]}), downloaded {dl}", "SynGO", "Genes of genes.xlsx"),
        ("SynGO synapse organization", "SynGO", "koopmans2019", "As above", "SynGO_org", "GO:0050808 including its descendant terms"),
        ("SynGO postsynaptic-only", "SynGO ontology table", "koopmans2019", "As above", "SynGO_post_only", f"Genes annotated to GO:0098794 (postsynapse) or any descendant term, after removal of the {len(post & pre)} genes shared with the presynapse"),
        ("SynGO presynaptic-only", "SynGO ontology table", "koopmans2019", "As above", "SynGO_pre_only", f"Genes annotated to GO:0098793 (presynapse) or any descendant term, after removal of the {len(post & pre)} shared genes"),
        ("SynGO presynaptic active zone", "SynGO ontology table", "koopmans2019", "As above", "SynGO_AZ", "GO:0048786 including its descendant terms; focused compartment panel selected in advance"),
        ("SynGO synaptic vesicle", "SynGO ontology table", "koopmans2019", "As above", "SynGO_SV", "GO:0008021 including its descendant terms; focused compartment panel selected in advance"),
        ("Gene2Phenotype, all panels", "Gene2Phenotype, European Bioinformatics Institute", "thormann2019", f"No release number; downloaded {dl} (all-panel download; latest record review date {pmax})", "G2P_all", "All panels"),
        ("Gene2Phenotype, developmental-disorder panel", "Gene2Phenotype, European Bioinformatics Institute", "thormann2019", "As above", "G2P_DD", "Records whose panel includes DD"),
        ("GenCC neurodevelopmental-disorder genes", "GenCC", "distefano2022", f"No release number; downloaded {dl} (submissions export; latest submission run date {gmax})", "GENCC", "Submissions whose disease_title matches neurodevelopmental|intellectual|autism|developmental delay|epilep (case-insensitive)"),
        ("ASD HTR2C+ sub-cluster differentially expressed genes", "Computed in this study from the single-nucleus data of the idiopathic ASD reference", "velmeshev2019", "Not applicable", "Velmeshev", "Control against ASD nuclei in cluster 1 of the re-clustered L5/6 nuclei (772 nuclei from 31 donors, 371 control and 401 ASD), nuclei as the unit and no donor term; test and thresholds in Methods"),
    ]
    g2p_records = {"G2P_all": len(g2p), "G2P_DD": int(g2p.panel.astype(str).str.contains("DD", na=False).sum())}
    out = []
    for name, src, key, ver, k, dfn in rows:
        out.append({"Gene set": name, "Source": src, "Citation key": key, "Version and retrieval": ver,
                    "Genes in the source list (n)": int(sizes[k]) if k in sizes.index else len(hs[k]),
                    "Genes with an HGNC identifier (n)": len(hs[k]), "Gene-disease records (n)": g2p_records.get(k, np.nan),
                    "Expressed in PN_L6_Htr2c, MGI strict one-to-one ortholog in the set (n)": expr_strict[k],
                    "Expressed in PN_L6_Htr2c, uppercase symbol in the set (n)": expr_upper.get(k, np.nan),
                    "Definition": dfn})
    df = pd.DataFrame(out)
    D = df.set_index("Gene set")
    ck.eq("G2P genes", int(D.loc["Gene2Phenotype, all panels", "Genes in the source list (n)"]), 3148)
    ck.eq("Velmeshev 63", int(D.loc["ASD HTR2C+ sub-cluster differentially expressed genes", "Genes in the source list (n)"]), 63)
    ck.eq("SynGO org 447", int(D.loc["SynGO synapse organization", "Genes in the source list (n)"]), 447); ck.txt("| 447 |", "spec")
    ck.eq("SFARI 952 symbols, 949 HGNC", (int(D.loc["SFARI Gene Score 1 and Score 2", "Genes in the source list (n)"]), int(D.loc["SFARI Gene Score 1 and Score 2", "Genes with an HGNC identifier (n)"])), (952, 949))
    sheet = dict(name="Gene sets", df=df, description="One row per curated gene set (11 rows): source, version and retrieval, size, and the number of members among the genes expressed in PN_L6_Htr2c.",
                 columns=[("Gene set", "Curated human gene set."), ("Source", "Resource."), ("Citation key", "Reference in the reference list."),
                          ("Version and retrieval", "Version, release, and download date of the file used."),
                          ("Genes in the source list (n)", "Unique upper-case gene symbols of the set as distributed (for the SynGO organization, active zone, and synaptic vesicle terms, unique HGNC identifiers)."),
                          ("Genes with an HGNC identifier (n)", "Unique HGNC identifiers of the set, the key used for the MGI strict one-to-one matching (SFARI genes are joined on their Ensembl identifier; three SFARI symbols have none)."),
                          ("Gene-disease records (n)", "Records of the Gene2Phenotype file (one gene can have several)."),
                          ("Expressed in PN_L6_Htr2c, MGI strict one-to-one ortholog in the set (n)", "Of the 7,687 genes expressed in PN_L6_Htr2c (pseudo-bulk baseMean ≥ 5), those whose MGI strict one-to-one human ortholog is in the set, matched on the HGNC identifier. This is the membership used in the class-level tests."),
                          ("Expressed in PN_L6_Htr2c, uppercase symbol in the set (n)", "The same count with the mouse symbol converted to upper case and matched on the symbol (uppercase-symbol join, for comparison)."),
                          ("Definition", "Definition of the set.")],
                 sources=[S_U, S_MAP, S_MEM, S_SIZES, S_CT, S_SYNZIP, S_ANN, S_ONT, S_GENES, S_G2P, S_GENCC, S_SFARI, S_VEL, f"{MG}/analysis_01_reference_sets.py"])
    notes = [
        f"Each resource was intersected with the expressed universe before testing. The universe was the 7,687 genes expressed in PN_L6_Htr2c, and the {7687 - n1to1} of them without a one-to-one human ortholog counted as members of no human gene set.",
        f"Where SynGO genes were read from the annotation table, the semicolon-joined gene groups of paralog families (for example TENM1;TENM2;TENM3;TENM4) were split into their members. Counting those strings as single genes gave {n_unsplit:,} in place of {n_split:,} genes and {n_post_unsplit} in place of {len(hs['SynGO_post_only'])} postsynaptic-only genes.",
        "The focused compartment panel has five terms, namely postsynaptic-only, presynaptic-only, synapse organization (GO:0050808), presynaptic active zone (GO:0048786), and synaptic vesicle (GO:0008021). The last three were selected in advance for predictions of a postsynaptic hypothesis.",
        f"GenCC and Gene2Phenotype issue no release number; both were downloaded on {dl} (as in the Reagents table of Methods), and the latest date inside each file is given (GenCC submission run date {gmax}; Gene2Phenotype record review date {pmax}).",
        "The upper-case symbol counts are given for the sets held in the symbol-keyed membership file; the synapse organization, active zone, and synaptic vesicle terms are not in that file.",
    ]
    finish(13, "Curated gene sets, with source, version, retrieval, number of genes, and definition", [sheet],
           "Gene.", [("None", "Descriptive table; the tests that use these sets are described in Methods.")],
           "ASD, autism spectrum disorder; SFARI, Simons Foundation Autism Research Initiative; SynGO, synaptic gene ontology; GenCC, Gene Curation Coalition; GO, Gene Ontology; DD, developmental disorders; HGNC, HUGO Gene Nomenclature Committee; MGI, Mouse Genome Informatics.",
           notes, ck, from_ms=["Definitions and source names copied from the Supplementary Data 13 table of gen/gen2_supp_package.md", "Velmeshev row definition values (772 nuclei, 31 donors, 371 and 401) from the Methods text"], points=[
               "Title: Curated gene sets, with source, version, retrieval, number of genes, and definition (one data sheet, 'Gene sets').",
               f"Rows: one per curated human gene set ({len(df)} rows): SFARI Gene Score 1+2, SynGO (all, synapse organization, postsynaptic-only, presynaptic-only, active zone, synaptic vesicle), Gene2Phenotype (all panels and DD panel), GenCC neurodevelopmental-disorder genes, and the ASD HTR2C+ sub-cluster differentially expressed genes. Unit: gene.",
               "Columns: source, citation key, version and retrieval, genes in the source list, genes with an HGNC identifier, Gene2Phenotype records, members among the 7,687 genes expressed in PN_L6_Htr2c under MGI strict one-to-one orthology (the membership used in the class tests) and under the earlier uppercase-symbol mapping, and definition.",
               f"Versions: SynGO v1.3 (release files dated {zdate[0]}), downloaded {dl}; GenCC and Gene2Phenotype: no release number, downloaded {dl} (latest submission run date {gmax}; latest record review date {pmax}); SFARI downloaded {dl}.",
               f"Postsynaptic-only and presynaptic-only compartments exclude the {len(post & pre)} genes shared by the two; {7687 - n1to1} expressed genes without a one-to-one human ortholog count as members of no set; semicolon-joined SynGO paralog groups were split into members.",
               "No test (descriptive table); the tests that use these sets are described in Methods.",
           ])


if __name__ == "__main__":
    sd7(); rev = sd8(); sd9(); sd10(); sd11(); sd12(); sd13()
    MAN["total_asserts"] = sum(f["asserts"] for f in MAN["files"])
    json.dump(MAN, open(MANIFEST, "w"), indent=1, ensure_ascii=False)
    print("total checks", MAN["total_asserts"], "; manifest", MANIFEST)
