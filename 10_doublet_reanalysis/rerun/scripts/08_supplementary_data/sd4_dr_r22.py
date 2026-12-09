"""R22 (2026-12-09): changes to the built Supplementary Data after the final pre-submission check of the package
the reconciled tables of the final pre-submission check of 2026-12-09; the author
approved every recommended fix on 2026-12-09).

Run by the driver (build_supp_data_v4.py, through recipes_build.py) after all parts and annotations and before the re-open
check. The workbooks are in build keys (key 10 = final Supplementary Data 1, and so on); finalize_supp_files_v4.py relabels
them. Texts written here name figures and files in their final form and are converted to the build form by bk(), so that the
finalize step gives the final labels back.

Each text change names the build key, the sheet, the phrase that must be in the cell (the number of cells that hold it is
asserted) and its replacement. Each structural change (row removed, column header renamed, values mapped, sheet added, README
rows inserted or moved) updates the manifest entry of the file. Every change is logged to MAN['r22_patches'] and printed.
"""
import os, re, json
import numpy as np
import pandas as pd
import openpyxl
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter
from sd4_common import *   # noqa: F401,F403  (DR, OUTDIR, MAN, NR, A)

LOG = []
_CAND = f"{NR}/candidate"
_DATAMAP = {int(k): int(v) for k, v in json.load(open(f"{_CAND}/supp_data_numbering_v4.json"))["map"].items()}
_FIGMAP = {int(k): int(v) for k, v in json.load(open(f"{_CAND}/supp_fig_numbering_v4.json"))["map"].items()}
_LET = json.load(open(f"{NR}/v4/relabel_map_v4_applied.json"))["map"]
_IDATA = {v: k for k, v in _DATAMAP.items()}
_IFIG = {v: k for k, v in _FIGMAP.items()}


def bk(t):
    """Final-form references in a new text -> the build form that finalize_supp_files_v4.py maps back."""
    def sfig(m):
        n_b = _IFIG[int(m.group(1))]
        l = (m.group(2) or "").upper()
        if l:
            inv = {b: a for a, b in _LET.get(f"S{n_b}", {}).items()}
            l = inv.get(l, l)
        return f"Supplementary Fig. {n_b}{l}"
    def mfig(m):
        n = int(m.group(1)); l = (m.group(2) or "").upper()
        if l:
            inv = {b: a for a, b in _LET.get(str(n), {}).items()}
            l = inv.get(l, l)
        return f"Fig. {n}{l}"
    t = re.sub(r"Supplementary Fig\. (\d+)([a-h])?(?![A-Za-z0-9])", sfig, t)
    t = re.sub(r"(?<!Supplementary )(?<![A-Za-z])Fig\. (\d+)([a-h])?(?![A-Za-z0-9])", mfig, t)
    t = re.sub(r"Supplementary Data (\d+)", lambda m: f"Supplementary Data {_IDATA[int(m.group(1))]}", t)
    return t


def _path(key):
    return f"{OUTDIR}/Supplementary_Data_{key}.xlsx"


def _entry(key):
    return next(e for e in MAN["files"] if int(e["key"]) == int(key))


def _log(key, sheet, what, old, new, reason):
    LOG.append(dict(key=key, sheet=sheet, change=what, old=old, new=new, reason=reason))


def text(wb, key, sheet, old, new, reason, count=1):
    """Replace a phrase in the text cells of a sheet; the phrase must be in exactly `count` cells."""
    ws = wb[sheet]
    hits = [c for row in ws.iter_rows() for c in row if isinstance(c.value, str) and old in c.value]
    assert len(hits) == count, (key, sheet, old[:80], len(hits))
    for c in hits:
        o = c.value; c.value = o.replace(old, new)
        _log(key, sheet, f"text {c.coordinate}", o, c.value, reason)


def _readme_rows(ws):
    return [(r, ws.cell(r, 1).value, ws.cell(r, 2).value, ws.cell(r, 3).value) for r in range(2, ws.max_row + 1)]


def readme_insert(wb, key, section, rows, reason, after=None):
    """Insert README rows (section, item, text) after the last row of `after` (default: of `section`)."""
    ws = wb["README"]
    rr = _readme_rows(ws)
    idx = max(r for r, a, _, _ in rr if a == (after or section))
    ws.insert_rows(idx + 1, len(rows))
    wrap = Alignment(wrap_text=True, vertical="top")
    for i, (a, b, c) in enumerate(rows):
        for j, v in enumerate((a, b, c), start=1):
            cell = ws.cell(idx + 1 + i, j, v)
            cell.alignment = wrap
        _log(key, "README", f"row inserted at {idx + 1 + i}", "", f"{a} | {b} | {c}", reason)


def add_sheet(wb, key, name, df, widths, numfmt, reason):
    ws = wb.create_sheet(name)
    bold = Font(bold=True); top = Alignment(wrap_text=True, vertical="top")
    for j, c in enumerate(df.columns, start=1):
        cell = ws.cell(1, j, c); cell.font = bold; cell.alignment = top
        ws.column_dimensions[get_column_letter(j)].width = widths.get(c, max(12, min(45, len(c) * 0.6 + 6)))
    for i, row in enumerate(df.itertuples(index=False, name=None), start=2):
        for j, v in enumerate(row, start=1):
            col = df.columns[j - 1]
            if v is None or (isinstance(v, float) and np.isnan(v)):
                continue
            cell = ws.cell(i, j, v.item() if hasattr(v, "item") else v)
            if isinstance(v, str):
                cell.alignment = top
            else:
                cell.number_format = numfmt.get(col, "General")
    ws.freeze_panes = "A2"
    _log(key, name, "sheet added", "", f"{len(df)} rows x {df.shape[1]} columns", reason)


def save(wb, key):
    wb.save(_path(key))


# ----------------------------------------------------------------------------------------------------------------------
# key 10 (final Supplementary Data 1)
# ----------------------------------------------------------------------------------------------------------------------
def k10():
    key = 10; wb = openpyxl.load_workbook(_path(key)); ws = wb["Panel inputs"]
    hdr = [c.value for c in ws[1]]
    rows = [r for r in range(2, ws.max_row + 1) if ws.cell(r, 1).value == "Figure S7" and ws.cell(r, 2).value == "D"]
    assert len(rows) == 1 and ws.cell(rows[0], 3).value == "sfig15_sub_A.pdf", rows
    old = " | ".join(str(ws.cell(rows[0], j).value) for j in range(1, len(hdr) + 1))
    ws.delete_rows(rows[0], 1)
    _log(key, "Panel inputs", f"row {rows[0]} removed", old, "", "R-L4-03, R-L3-20, R-L2-24: Supplementary Fig. 7 has panels a to c; the D row was a stale panel")
    pc = hdr.index("Panel") + 1
    for r in range(2, ws.max_row + 1):
        v = ws.cell(r, pc).value
        if isinstance(v, str) and re.fullmatch(r"[A-H]", v):
            ws.cell(r, pc).value = v.lower()
    _log(key, "Panel inputs", "column Panel in lower case", "A, B, ...", "a, b, ...", "R-L4-14: lower-case panel letters as in the article")
    text(wb, key, "README", "One row per panel of Figures 1, S1, S2, S3, S5, and S7 (27 rows)",
         "One row per panel of Fig. 1 and Supplementary Figs. 1, 2, 3, 5, and 7 (26 rows)", "R-L4-03, R-L3-20: 26 panels after the stale row was removed; article form of the figure names")
    save(wb, key)
    e = _entry(key)
    for s in e["sheets"]:
        if s["name"] == "Panel inputs":
            s["n_rows"] = int(s["n_rows"]) - 1
    assert next(s for s in e["sheets"] if s["name"] == "Panel inputs")["n_rows"] == 26


# ----------------------------------------------------------------------------------------------------------------------
# key 1 (final Supplementary Data 2) and key 2 (final Supplementary Data 3)
# ----------------------------------------------------------------------------------------------------------------------
def k1():
    key = 1; wb = openpyxl.load_workbook(_path(key))
    text(wb, key, "README", "Two-group comparisons of DP140 detection cited in the text and legends:", "Two-group comparisons of Dp140 detection that support the text and legends:",
         "R-L4-04: the first row (HTR2C+ L5/6 against every other nucleus) is not quoted in the text")
    text(wb, key, "README", "Cochran–Mantel–Haenszel tests without continuity correction over the 2×2 tables of the 11 cell types",
         bk("Cochran–Mantel–Haenszel tests without continuity correction, on the published PacBio calls of FCtx1 (Source Data of Supplementary Fig. 5b), over the 2×2 tables of the 11 cell types"),
         "R-L7-14, R-L1-13: the call set and the location of each contingency test are named")
    text(wb, key, "README", "Sub-clusters 0 and 2 against the remaining sub-clusters: Mantel–Haenszel odds ratio over the two donors on the Nanopore calls (chi-square test with continuity correction;",
         bk("Sub-clusters 0 and 2 against the remaining sub-clusters: Mantel–Haenszel odds ratio over the two donors on the Nanopore junction-rule calls (Source Data of Supplementary Fig. 7b; chi-square test with continuity correction;"),
         "R-L7-14: call set and location of the test")
    text(wb, key, "README", "Pearson's chi-square test on the 5×2 table of nucleus counts with the two donors pooled, without continuity correction.",
         bk("Pearson's chi-square test on the 5×2 table of nucleus counts with the two donors pooled, without continuity correction (Source Data of Fig. 1f). The Cochran–Mantel–Haenszel p values of Supplementary Data 1 (strict calls, sheet HTR2C p by annotation) are continuity-corrected."),
         "R-L7-14, R-L1-13, R-L4-15: these tests are not tabulated in this file; the note says where they are and which Cochran–Mantel–Haenszel values are corrected")
    save(wb, key)


def k2():
    key = 2; wb = openpyxl.load_workbook(_path(key))
    text(wb, key, "README", "each have one more cell here (a cell with 5,000 detected genes) than in the analysis.",
         "each have one more cell here (a cell with 5,000 detected genes) than under the analysis filter.", "R-L7-13: 28126_D84 is not in the analysis")
    save(wb, key)


# ----------------------------------------------------------------------------------------------------------------------
# key 3 (final Supplementary Data 4), key 14 (final Supplementary Data 7)
# ----------------------------------------------------------------------------------------------------------------------
def k3():
    key = 3; wb = openpyxl.load_workbook(_path(key))
    text(wb, key, "README", "Section A of the class-level tests otherwise unchanged (seed 5).", "The class-level tests were otherwise run as in the main analysis (random seed 5).",
         "R-L7-09: internal script section replaced by what it stands for")
    save(wb, key)


def k14():
    key = 14; wb = openpyxl.load_workbook(_path(key))
    text(wb, key, "README", "mdx52, Dmd mutant lacking Dp427 and Dp140 (exon 52 deletion)", "mdx52, Dmd mutant lacking Dp427, Dp260, and Dp140 (exon 52 deletion)",
         "R-L2-20: mdx52 also lacks Dp260")
    save(wb, key)


# ----------------------------------------------------------------------------------------------------------------------
# key 15 (final Supplementary Data 9): run labels, dates, and the animal-level GSEA and sweep (Supplementary Table 2)
# ----------------------------------------------------------------------------------------------------------------------
SEED2 = "seed-11 run of the animal-level class tests"   # R23 (RV-27, coordinator decision 2026-12-09, corrected: the repeat run used random seed 11): name of the run of the sheet Animal-level GSEA
MODES = [("strict_keepU", "Primary (MGI one-to-one orthologs; genes without an ortholog kept as non-members)"), ("strict", "One-to-one with removal"),
         ("class_keepU", "Homology classes"), ("class", "Homology classes with removal"), ("uppercase", "Uppercase symbol")]
SETS5 = ["SynGO_post_only", "SynGO", "SFARI", "GENCC", "G2P_DD"]


def k15():
    key = 15; wb = openpyxl.load_workbook(_path(key)); ws = wb["Animal-level ranking"]
    lab = {"R1_exact_port_seed5": "Run 1", "R2_vectorized_sampler_PB_input": "Run 2"}
    assert ws.cell(1, 1).value == "Run"
    n = 0
    for r in range(2, ws.max_row + 1):
        v = ws.cell(r, 1).value
        assert v in lab, v
        ws.cell(r, 1).value = lab[v]; n += 1
    _log(key, "Animal-level ranking", f"column Run, {n} cells", "R1_exact_port_seed5, R2_vectorized_sampler_PB_input", "Run 1, Run 2", "R-L4-19: reader-facing run labels")
    text(wb, key, "README", "R1: exact port of the animal-level class-test script (seed 5); R2: the vectorized sampler used for the cell-wise tests",
         "Run 1: the animal-level class-test script (random seed 5); Run 2: the sampler of the cell-wise class tests applied to the animal-level ranking", "R-L4-19, R-L7-09: reader-facing run labels")
    text(wb, key, "README", "R2 rows: the five p of the R2 rows of the contrast. R1 rows: the four R1 p of the contrast and the R2 G2P_DD p of the same contrast, because R1 has no G2P_DD row",
         "Run 2 rows: the five p of the Run 2 rows of the contrast. Run 1 rows: the four Run 1 p of the contrast and the Run 2 G2P_DD p of the same contrast, because Run 1 has no G2P_DD row", "R-L4-19: run labels")
    text(wb, key, "README", "The SysNDD Definitive class (sensitivity analysis added 2026-11-04) on the", "The SysNDD Definitive class (sensitivity analysis) on the", "R-L4-19, R-L7-19: working-history date dropped; the export date is kept in the note")
    text(wb, key, "README", "SysNDD Definitive was added on 2026-11-04 as a sensitivity class. SysNDD", "SysNDD Definitive is a sensitivity class. SysNDD", "R-L4-19, R-L7-19: working-history date dropped")
    text(wb, key, "README", "The primary test is the two-sided Wilcoxon rank-sum of the class", "The primary test is the two-sided Wilcoxon rank-sum test of the class", "R-L7-26: missing word")
    text(wb, key, "README", "floor 5e-5", "floor 5×10⁻⁵", "R-L7-47: number notation")
    # the second run of section B (GSEA, 20,000-draw matched test, seed 11) and the five-class sweep (r4_recompute)
    gs = pd.read_csv(f"{A}/2026-09-24_mgi_strict_orthology/results/class_tests_B_gsea_draws20000.tsv", sep="\t")
    bm = pd.read_csv(f"{A}/2026-09-27_r4_recompute/results/bh5_main.tsv", sep="\t")
    sw = pd.read_csv(f"{A}/2026-09-27_r4_recompute/results/bh5_sweep.tsv", sep="\t")
    al = pd.read_csv(f"{A}/2026-09-24_mgi_strict_orthology/results/class_tests_A_matched_draws20000.tsv", sep="\t")
    ml = dict(MODES); order = {m: i for i, (m, _) in enumerate(MODES)}
    sets6 = SETS5 + ["SynGO_pre_only"]
    g = gs[gs["mode"].isin(ml)].copy()
    g["o1"] = g["mode"].map(order); g["o2"] = g["set"].map({s: i for i, s in enumerate(sets6)})
    g = g.sort_values(["o1", "o2"]).reset_index(drop=True)
    assert len(g) == 30 and g.o2.notna().all()
    G = pd.DataFrame({"Ortholog definition": g["mode"].map(ml), "Mode": g["mode"], "Class": g["set"], "Universe genes": g.universe.astype(int), "Genes in class": g.n_in.astype(int),
                      "Rank-sum p (two-sided, unmatched)": g.ranksum_p, "AUC": g.AUC, "GSEA enrichment score": g.GSEA_ES, "GSEA NES": g.NES, "GSEA permutation p": g.GSEA_perm_p,
                      "Matched shift (Wald z)": g.matched20000_shift, "Matched p (one-sided)": g.matched20000_p})
    # checks against the run-1 sheet and the sweep table
    k = bm.set_index(["mode", "set"])
    for m_, _ in MODES:
        for s in SETS5:
            src = str(k.loc[(m_, s), "p_source"])
            ref = float(gs[(gs["mode"] == m_) & (gs["set"] == s)].matched20000_p.iloc[0]) if src.startswith("B:") else None
            if ref is not None:
                assert abs(float(k.loc[(m_, s), "p_one_sided"]) - ref) < 1e-12, (m_, s)
    S_ = []
    for m_, lab_ in MODES:
        for s in SETS5:
            r0 = k.loc[(m_, s)]
            row = {"Ortholog definition": lab_, "Mode": m_, "Class": s, "Universe genes": int(gs[(gs["mode"] == m_)].universe.iloc[0]), "Genes in class": int(r0.n_in),
                   "Matched p (one-sided; main setting)": float(r0.p_one_sided), "Run of the matched p": ((("first run (Run 1 of the sheet Animal-level ranking)" if m_ == "strict_keepU" else "first run")) if str(r0.p_source).startswith("A:") else SEED2 + " (sheet Animal-level GSEA)"),   # R23 (RV-27)
                   "BH q of the matched p over the five classes": float(r0.BH_q_5classes)}
            for b in (5, 10, 20):
                x = sw[(sw["mode"] == m_) & (sw.bins == b) & (sw["set"] == s)]
                assert len(x) == 1 and int(x.draws.iloc[0]) == 100000 and int(x.n_in.iloc[0]) == int(r0.n_in), (m_, s, b)
                row[f"Sweep shift, {b} bins"] = float(x.matched_diff.iloc[0]); row[f"Sweep p (two-sided), {b} bins"] = float(x.p_two_sided.iloc[0])
                row[f"Sweep q (BH over the five classes), {b} bins"] = float(x.BH_q_5classes.iloc[0])
            S_.append(row)
    Sw = pd.DataFrame(S_)
    # the Run 1 values of the primary definition equal the first-run p of the sweep table (the BH q of the paper's Supplementary Table 2a)
    hdr = [c.value for c in ws[1]]; ci = {h: i for i, h in enumerate(hdr)}
    a1 = {}
    for rr in ws.iter_rows(min_row=2, values_only=True):
        if rr[ci["Run"]] == "Run 1" and "mdx23_vs_mdx52" in str(rr[ci["Contrast"]]):
            a1[rr[ci["Class"]]] = float(rr[ci["Matched p (one-sided)"]])
    for s in SETS5[:4]:
        assert abs(a1[s] - float(Sw[(Sw.Mode == "strict_keepU") & (Sw.Class == s)]["Matched p (one-sided; main setting)"].iloc[0])) < 1e-12, (s, a1.get(s))
    gcols = [("Ortholog definition", "Mouse-to-human mapping of the class membership (Supplementary Table 2b)"), ("Mode", "Code of the mapping (strict_keepU is the primary one, as in the sheet Sensitivity)"),
             ("Class", "Resource class (SynGO_pre_only, presynaptic-only SynGO, was run but is not among the five classes)"), ("Universe genes", "Expressed genes in the universe of the mapping"),
             ("Genes in class", "Universe genes belonging to the class"), ("Rank-sum p (two-sided, unmatched)", "Two-sided Wilcoxon rank-sum p of the animal-level Wald statistic of the class genes against all other universe genes"),
             ("AUC", "Area under the curve of the rank-sum comparison"), ("GSEA enrichment score", "Weighted pre-ranked GSEA enrichment score on the animal-level Wald statistic"),
             ("GSEA NES", "Normalized enrichment score against 5,000 gene-label permutations"), ("GSEA permutation p", "Permutation p of the enrichment score"),
             ("Matched shift (Wald z)", "Class mean of the Wald statistic minus the mean of expression-matched random gene sets (20 baseMean bins, 20,000 draws, separate random seed)"),
             ("Matched p (one-sided)", "One-sided empirical p of the matched shift, (count + 1)/(20,000 + 1)")]
    scols = [("Ortholog definition", "Mouse-to-human mapping of the class membership (Supplementary Table 2b)"), ("Mode", "Code of the mapping"), ("Class", "Resource class"),
             ("Universe genes", "Expressed genes in the universe of the mapping"), ("Genes in class", "Universe genes belonging to the class"),
             ("Matched p (one-sided; main setting)", "One-sided empirical p of the expression-matched test in its main setting (20 baseMean bins, 20,000 draws)"),
             ("Run of the matched p", "Run the matched p comes from: the first run for SFARI, SynGO, postsynaptic-only SynGO and GenCC, the " + SEED2 + " for the Gene2Phenotype panel, which the first run did not test"),
             ("BH q of the matched p over the five classes", "Benjamini–Hochberg q of the matched p across the five classes within the mapping")]
    for b in (5, 10, 20):
        scols += [(f"Sweep shift, {b} bins", f"Class mean minus the mean of expression-matched random sets, {b} baseMean bins"),
                  (f"Sweep p (two-sided), {b} bins", f"Two-sided empirical p of a separate sweep of 100,000 permutations at {b} bins"),
                  (f"Sweep q (BH over the five classes), {b} bins", f"Benjamini–Hochberg q of the sweep p across the five classes within the mapping and number of bins")]
    assert list(G.columns) == [c for c, _ in gcols] and list(Sw.columns) == [c for c, _ in scols]
    nfG = {c: "0.000" for c in ["AUC", "GSEA enrichment score", "GSEA NES", "Matched shift (Wald z)"]}
    nfG.update({c: "0.00E+00" for c in ["Rank-sum p (two-sided, unmatched)", "GSEA permutation p", "Matched p (one-sided)"]})
    nfS = {c: ("0.0000" if "shift" in c else "0.00E+00") for c, _ in scols if c.startswith(("Sweep", "Matched p", "BH q"))}
    add_sheet(wb, key, "Animal-level GSEA", G, {"Ortholog definition": 40, "Mode": 14, "Class": 16}, nfG, "R-L1-03, R-L1-09, R-L2-38: the second run of Supplementary Table 2a (footnote c) and its GSEA")
    add_sheet(wb, key, "Animal-level sweep", Sw, {"Ortholog definition": 40, "Mode": 14, "Class": 16, "Run of the matched p": 40}, nfS, "R-L1-09, R-L2-38: the values of Supplementary Table 2b")
    desc = {"Animal-level GSEA": f"The {SEED2} on the Dp140-loss step (mdx23 vs mdx52): weighted pre-ranked GSEA (5,000 gene-label permutations) and the expression-matched test with a separate random seed (20 baseMean bins, 20,000 draws), for the five classes and presynaptic-only SynGO under five ortholog definitions ({len(G)} rows). Supplementary Table 2a takes its GSEA columns and the matched shift and p of the Gene2Phenotype panel from this run.",
            "Animal-level sweep": f"Expression-matched test of the five classes on the animal-level ranking of the Dp140-loss step under five ortholog definitions: the matched p of the main setting with its Benjamini–Hochberg q across the five classes, and a separate sweep of 100,000 permutations at 5, 10, and 20 baseMean bins with two-sided p and Benjamini–Hochberg q ({len(Sw)} rows; the values of Supplementary Table 2)."}
    readme_insert(wb, key, "Sheet", [("Sheet", n_, bk(desc[n_])) for n_ in ("Animal-level GSEA", "Animal-level sweep")], "R-L1-09, R-L2-38: two sheets added")
    if any(a == "Rows" for _, a, _, _ in _readme_rows(wb["README"])):
        readme_insert(wb, key, "Rows", [("Rows", "Animal-level GSEA", str(len(G))), ("Rows", "Animal-level sweep", str(len(Sw)))], "rows of the added sheets")
    readme_insert(wb, key, "Column", [("Column", f"Animal-level GSEA: {c}", d) for c, d in gcols] + [("Column", f"Animal-level sweep: {c}", d) for c, d in scols], "columns of the added sheets")
    readme_insert(wb, key, "Note", [("Note", "Animal-level GSEA: 1", "The first run and the " + SEED2 + " use the animal-level (pseudo-bulk DESeq2) Wald statistic of the Dp140-loss step. The two runs of the matched test differ only in the random seed; the first run is the source of the Run 1 rows of the sheet Animal-level ranking for the primary definition."),
                                    ("Note", "Animal-level GSEA: 2", "The seed-11 run is section B of the animal-level class-test script, which draws the matched sets with its own generator seeded 11 (section A, the source of Run 1 of the sheet Animal-level ranking, uses seed 5); it is not Run 2 of that sheet, which applies the sampler of the cell-wise class tests to the animal-level ranking."),   # R23 (RV-27)
                                    ("Note", "Animal-level sweep: 1", "The sweep p are two-sided and computed in a separate run (seeds 20261000 plus the number of bins); the matched p of the main setting are one-sided.")],
                  "notes of the added sheets")
    text(wb, key, "README", "in the animal-level sheet it comes from a 4 vs 4 animal pseudo-bulk model", "in the animal-level sheets it comes from a 4 vs 4 animal pseudo-bulk model",
         "R23 (RV-43): three animal-level sheets")
    save(wb, key)
    e = _entry(key)
    for nm, df, cols in (("Animal-level GSEA", G, gcols), ("Animal-level sweep", Sw, scols)):
        e["sheets"].append(dict(name=nm, description=desc[nm], n_rows=int(len(df)), columns=[dict(name=c, definition=d) for c, d in cols],
                                unit="Gene (class tests on the animal-level ranking, 4 vs 4 animals)", tests=["Wilcoxon rank-sum, weighted pre-ranked GSEA, expression-matched permutation test"],
                                sources=[f"{A}/2026-09-24_mgi_strict_orthology/results/class_tests_B_gsea_draws20000.tsv", f"{A}/2026-09-27_r4_recompute/results/bh5_main.tsv", f"{A}/2026-09-27_r4_recompute/results/bh5_sweep.tsv"],
                                notes=[]))


# ----------------------------------------------------------------------------------------------------------------------
# key 16 (final Supplementary Data 10), key 7 (final 11), key 9 (final 13)
# ----------------------------------------------------------------------------------------------------------------------
def k16():
    key = 16; wb = openpyxl.load_workbook(_path(key))
    text(wb, key, "README", "The overlap and GO computations for the 125, 104 and 21 gene sets reproduce the written tables of the cell-wise analysis exactly; the 40 pseudo-bulk gene sets use the same code.",
         "The overlap and GO computations for the 125, 104 and 21 gene sets give the values of the tables of the cell-wise gene-set analysis; the 40 pseudo-bulk genes were computed with the same code.",
         "R-L7-09: internal reference replaced")
    api = pd.read_csv(f"{A}/2026-09-29_cellwise_primary/results/LB2/api_concordance.tsv", sep="\t").set_index("set")
    cw, pb = api.loc["CW"], api.loc["PB"]
    SUPD = str.maketrans("-0123456789", "\u207b\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079")
    def fp(p):
        p = float(p)
        if p == 0:
            return "below 1×10⁻¹⁶ (reported as 0 by the API)"
        if p >= 0.001:
            return f"{p:.2g}"
        m_, e_ = f"{p:.1e}".split("e")
        return f"{m_}×10{str(int(e_)).translate(SUPD)}"
    nn = int(cw.n_query); np_ = int(pb.n_query)
    note = (f"STRING protein–protein interaction enrichment reported by the STRING v12.0 API (ppi_enrichment, whole-genome background): {nn} cell-wise genes, "
            f"{int(cw.api_ppi_enrichment_edges)} edges against {int(cw.api_expected_edges)} expected, p {fp(cw.api_ppi_p)}; {np_} pseudo-bulk genes, "
            f"{int(pb.api_ppi_enrichment_edges)} edges against {int(pb.api_expected_edges)} expected, p {fp(pb.api_ppi_p)}. The local edge tables (sheet STRING edges) and the API networks are identical. "
            + bk("Values also in the Source Data of Supplementary Figs. 17c and 15c; the expression-matched null of the sheet STRING null is the test reported in the text."))
    assert "Supplementary Fig" in note
    readme_insert(wb, key, "Note", [("Note", "STRING null: 1", note)], "R-L1-30, R-L2-32: the STRING PPI enrichment of the 125 genes (expected edges, p) quoted in the Supplementary Fig. 17c legend")
    save(wb, key)


def k7():
    key = 7; wb = openpyxl.load_workbook(_path(key))
    text(wb, key, "README", "1 = deepest type", "1 = highest median UMI count", "R-L7-12: the rank is by median UMI count", count=4)
    text(wb, key, "README", "passed the scDRS gene filter (compute log)", "passed the scDRS gene filter (from the output of scDRS compute-score)", "R-L7-09: internal reference replaced")
    save(wb, key)


def k8():
    key = 8; wb = openpyxl.load_workbook(_path(key))
    text(wb, key, "README", "4 of the top five pathways", "Four of the top five pathways", "R-L7-36: numerals of a pair in one style")
    save(wb, key)


def k9():
    key = 9; wb = openpyxl.load_workbook(_path(key))
    text(wb, key, "README", "Rows 17 to 24 give the nucleus-level counterpart", "Rows 18 to 24 give the nucleus-level counterpart", "R-L7-11: row 17 is the Bonferroni sample-size row")
    text(wb, key, "Test family", "Nucleus-level Wilcoxon test: prespecified nominal candidates at BH q<0.05", "Nucleus-level Wilcoxon test: nominal candidates at BH q<0.05",
         "R-L7-15: the candidates were selected at animal-mean limma p<0.05, not prespecified")
    text(wb, key, "Test family", "the regulon listed is the one at q<0.05. The nucleus-level p treats nuclei as independent.",
         "the regulon listed is the one at q<0.05. The Wald p of the mixed model is liberal with eight animals.", "R-L7-16: the sentence contradicted the model of the row")
    text(wb, key, "Candidates and targets", "Krüppel-like factor 7, an ASD-associated gene (Tian et al., 2022, Int J Mol Sci).", "Krüppel-like factor 7, an ASD-associated gene.",
         "R-L4-20: reference not cited in the article")
    save(wb, key)


# ----------------------------------------------------------------------------------------------------------------------
# key 12 (final Supplementary Data 14): Parameters
# ----------------------------------------------------------------------------------------------------------------------
def k12():
    key = 12; wb = openpyxl.load_workbook(_path(key))
    ws = wb["Parameters"]
    assert ws["A4"].value == "Leave-one-animal-out re-run of the cell-wise test" and ws["C4"].value == "Figure 3E, Figure S10F", ws["C4"].value
    o = ws["C4"].value; ws["C4"].value = bk("Supplementary Fig. 10e")
    _log(key, "Parameters", "text C4", o, ws["C4"].value, "R-L4-02: the leave-one-animal-out re-run of the cell-wise test is drawn in Supplementary Fig. 10e only (the module ranges of Fig. 4d, 4e are a different computation)")
    text(wb, key, "Parameters", "scDRS 1.0.2 compute-score (mouse h5ad of the analysis nuclei, raw counts, mean_var control matching, vs weights, 10,000 control gene sets) and perform-downstream by cell type",
         "scDRS 1.0.2 compute-score (mouse h5ad of the 70,722 nuclei with a cell type, raw counts, mean_var control matching, vs weights, 10,000 control gene sets; scDRS data filter on: nuclei with at least 250 detected genes and genes detected in at least 50 nuclei, which kept 66,684 nuclei and 14,151 genes) and perform-downstream by cell type",
         "R-L3-23: the scDRS cell and gene filters and the retained counts (compute-score log: n_cell=66684, n_gene=14151 after filtering; scdrs.util.load_h5ad)")
    text(wb, key, "Parameters", "Seurat: cells retained at nFeature 300–5,000 and percent.mt <5,", "Seurat 4.3.0.1 (R 4.3.2): cells retained at more than 300 and fewer than 5,000 detected genes and percent.mt <5,",
         "R-L1-34, R-L10-01: the analysis bounds are exclusive; Seurat version of the organoid analysis (organoid_reanalysis_versions.txt)")
    text(wb, key, "Parameters", "Six runs of PRJNA947248 checked (44,542 cells after quality control);", "Six runs of PRJNA947248 checked (44,542 cells at 300 to 5,000 detected genes, bounds included, as in the regional check);",
         "R-L1-34: which bound the count uses")
    text(wb, key, "Parameters", "28126_D84 (9,018 cells) excluded;", "28126_D84 (9,018 cells under the analysis bounds) excluded;", "R-L1-34: which bound the count uses")
    text(wb, key, "Parameters", "Seurat 5.3.1 re-clustering of the archived object", "Seurat 5.3.1 (R 4.5.2, SeuratObject 5.2.0, uwot 0.2.4) re-clustering of the archived object",
         "R-L9-03, decision (i): the second R environment (T01_subcluster_umap.R header)")
    text(wb, key, "Parameters", "compared with Seurat FindMarkers using MAST, with nuclei as the unit",
         "compared with Seurat FindMarkers using MAST 1.28.0 (R 4.3.2, Seurat 4.3.0.1, SeuratObject 4.1.3; mitochondrial genes excluded), with nuclei as the unit",
         "R-L10-01, R-L9-06: the reported MAST test is the re-run of 2026-12-09 in the main R environment (r22/server_versions.txt; Analysis/2026-12-09_mast_rerun)")
    text(wb, key, "Parameters", "Per-donor comparisons with a two-sided Mann–Whitney U test", "Module scores per donor in R 4.5.2 with Seurat 5.3.1 and SeuratObject 5.2.0. Per-donor comparisons with a two-sided Mann–Whitney U test",
         "R-L9-03, decision (i): environment of the ASD-reference module scores (T04_velmeshev_modules.R header)")
    text(wb, key, "Parameters", ", msigdbr 26.1.0, millefy 0.1.9. Python 3.10.20:", ", msigdbr 26.1.0, MAST 1.28.0. Python 3.10.20:", "R-L9-02, decision (h): millefy was not used for any reported panel; R-L10-01: MAST 1.28.0 in the main R environment (re-run of 2026-12-09)")
    text(wb, key, "Parameters", "the cell-wise class-level tests, and the nucleus-level regulon mixed models. Seeds:",
         "the cell-wise class-level tests, and the nucleus-level regulon mixed models. A second R environment, R 4.5.2 (Seurat 5.3.1, SeuratObject 5.2.0, uwot 0.2.4, Matrix 1.7.4), for the sub-clustering and UMAP of PN_L6_Htr2c and the module scores of the ASD reference. "
         "Organoid reanalysis: R 4.3.2 with Seurat 4.3.0.1, SeuratObject 4.1.3 and dplyr 1.2.0, and Python 3.11.16 (scanpy 1.11.5, anndata 0.12.19, leidenalg 0.12.0, scikit-learn 1.9.0, cellxgene-census 1.18.0 for the atlas projection). "
         "scDRS 1.0.2 under Python 3.10 (conda environment scdrs). Some figure panels were drawn under Python 3.14.6 (scipy 1.18.0, statsmodels 0.15.0). Seeds:",
         "R-L9-07, R-L9-03, decision (i): the organoid, scDRS and second R and figure environments (package environment/ files, r22/server_versions.txt, figprov sidecars)")
    save(wb, key)


# ----------------------------------------------------------------------------------------------------------------------
# key 11 (final Supplementary Data 15): datasets and resources
# ----------------------------------------------------------------------------------------------------------------------
REF = {"hardwick2022": "Hardwick et al. 2022", "gabitto2024": "Gabitto et al. 2024", "siletti2023": "Siletti et al. 2023", "yao2023": "Yao et al. 2023",
       "yang2023": "Yang et al. 2023", "braun2023": "Braun et al. 2023", "velmeshev2019": "Velmeshev et al. 2019", "grove2019": "Grove et al. 2019",
       "trubetskoy2022": "Trubetskoy et al. 2022", "mullins2021": "Mullins et al. 2021", "gandal2018": "Gandal et al. 2018", "castanza2023": "Castanza et al. 2023",
       "jin2021": "Jin et al. 2021"}
FILL = {"BrainSpan developmental transcriptome": "Allen Institute for Brain Science 2013; Li et al. 2018", "cisTarget databases": "Aibar et al. 2017",
        "STRING": "Szklarczyk et al. 2023", "MGI homology and marker lists": "Baldarelli et al. 2024"}


def k11():
    key = 11; wb = openpyxl.load_workbook(_path(key)); ws = wb["Datasets and resources"]
    hdr = [c.value for c in ws[1]]
    assert hdr[1] == "Citation key", hdr
    ws.cell(1, 2).value = "Reference"
    _log(key, "Datasets and resources", "header B1", "Citation key", "Reference", "R-L4-09: a reader resolves author and year in the numbered reference list, not a citation key")
    for r in range(2, ws.max_row + 1):
        name = ws.cell(r, 1).value; v = ws.cell(r, 2).value
        if v:
            assert v in REF, v
            ws.cell(r, 2).value = REF[v]; _log(key, "Datasets and resources", f"B{r}", v, REF[v], "R-L4-09: author and year")
        elif name in FILL:
            ws.cell(r, 2).value = FILL[name]; _log(key, "Datasets and resources", f"B{r}", "", FILL[name], "R-L4-09, R-L9-19: reference of the resource" + (" (decision d: brainspan2013 and li2018brain)" if name.startswith("BrainSpan") else ""))
    assert all(ws.cell(r, 2).value for r in range(2, ws.max_row + 1) if ws.cell(r, 1).value != "Genes extracted from the three atlases")
    text(wb, key, "README", "Reference of the dataset in the reference list (citation key).", "Reference of the dataset in the reference list (first author or consortium and year).", "R-L4-09")
    text(wb, key, "README", "Datasets and resources: Citation key", "Datasets and resources: Reference", "R23 (RV-32): the column is Reference")
    text(wb, key, "Datasets and resources", "analyzed: 21792_D89 (SRR25656343), 19101_D137 (SRR23933210), and 21792_D145 (SRR25656344);",
         "analyzed: 21792_D89 (SRR25656343), 19101_D137 (SRR23933210), and 21792_D145 (SRR25656344), with the Iso-Seq runs of 19101_D137 (SRR23933214, SRR23933215) and 21792_D145 (SRR25656345, SRR25656346, SRR25656347);",
         "R-L9-10: the five Iso-Seq run accessions (NCBI SRA run table of PRJNA947248, fetched 2026-12-09)")
    text(wb, key, "Datasets and resources", "M5 release 2026.1.Mm, retrieved with msigdbr 26.1.0",
         "M5 release 2026.1.Mm, retrieved with msigdbr 26.1.0 (ranked-list GSEA on the animal-level ranking); m5.go.bp v2023.2.Mm, local GMT file of 7,796 sets (GO over-representation of the cell-wise genes)",
         "R-L9-11: both MSigDB releases and the analysis that used each")
    text(wb, key, "Datasets and resources", "HOM_MouseHumanSequence.rpt; MRK_List1.rpt retrieved 2026-09-24", "HOM_MouseHumanSequence.rpt retrieved 2026-09-01; MRK_List1.rpt retrieved 2026-09-24",
         "R-L9-14: retrieval date of the homology file of the main analysis (Analysis/2026-09-24_mgi_strict_orthology/RESULTS.md section 2)")
    text(wb, key, "Datasets and resources", "file iPSYCH-PGC_ASD_Nov2017.gz (figshare article 14671989)", "file iPSYCH-PGC_ASD_Nov2017.gz (figshare article 14671989)", "(anchor check only)")
    text(wb, key, "Datasets and resources", "figshare file 34517828 (https://ndownloader.figshare.com/files/34517828)", "figshare article 19426775, file 34517828 (https://ndownloader.figshare.com/files/34517828)",
         "R-L9-18: article and file identifiers, as in the Data availability statement")
    text(wb, key, "Datasets and resources", "figshare file 26603681 (https://ndownloader.figshare.com/files/26603681)", "figshare article 14102594, file 26603681 (https://ndownloader.figshare.com/files/26603681)",
         "R-L9-18: article and file identifiers, as in the Data availability statement")
    text(wb, key, "README", "The rows list the resources named in Methods; the file of the cross-disorder tables",
         bk("The rows list the external datasets and the main resources named in Methods. The genome assemblies and annotations, the Mouse Genomes Project release REL-1505 and the HGNC complete set are given with the analyses that used them: Supplementary Data 1 and 3 (human long-read and organoid processing), Supplementary Data 4 (mouse processing and genetic background) and Supplementary Data 10 (gene-set tests). The file of the cross-disorder tables"),
         "R-L9-05, R-L3-21: the note names where the resources without a row are")
    save(wb, key)


# ----------------------------------------------------------------------------------------------------------------------
# key 13 (final Supplementary Data 16): note order and date
# ----------------------------------------------------------------------------------------------------------------------
def k13():
    key = 13; wb = openpyxl.load_workbook(_path(key)); ws = wb["README"]
    rr = _readme_rows(ws)
    notes = [(r, b, c) for r, a, b, c in rr if a == "Note"]
    six = [x for x in notes if str(x[1]) == "6"]
    assert len(six) == 1 and [str(b) for _, b, _ in notes] == ["6", "1", "2", "3", "4", "5"], [b for _, b, _ in notes]
    r6, _, c6 = six[0]
    assert "was added on 2026-11-04 as a sensitivity class" in c6
    new6 = c6.replace("was added on 2026-11-04 as a sensitivity class", "is a sensitivity class")
    last = max(r for r, _, _ in notes)
    vals = [(ws.cell(r, 1).value, ws.cell(r, 2).value, ws.cell(r, 3).value) for r in range(r6 + 1, last + 1)] + [("Note", "6", new6)]
    for i, (a, b, c) in enumerate(vals):
        ws.cell(r6 + i, 1).value = a; ws.cell(r6 + i, 2).value = b; ws.cell(r6 + i, 3).value = c
    _log(key, "README", f"rows {r6}-{last}", "Notes 6, 1, 2, 3, 4, 5", "Notes 1, 2, 3, 4, 5, 6", "R-L4-19: notes in numerical order")
    _log(key, "README", "Note 6", c6, new6, "R-L4-19, R-L7-19: working-history date dropped")
    save(wb, key)


# ----------------------------------------------------------------------------------------------------------------------
# R23 (2026-12-09, re-verification of R22: RECONCILED_reverify.md)
# ----------------------------------------------------------------------------------------------------------------------
REF13 = {"abrahams2013": "Abrahams et al. 2013", "koopmans2019": "Koopmans et al. 2019", "thormann2019": "Thormann et al. 2019",
         "distefano2022": "DiStefano et al. 2022", "velmeshev2019": "Velmeshev et al. 2019", "popp2026": "Popp et al. 2026", "kochinke2016": "Kochinke et al. 2016"}


def k13_ref():
    """RV-33: the citation keys of Supplementary Data 16 in the author-year form of Supplementary Data 15 (refs.bib: all seven have more than two authors)."""
    key = 13; wb = openpyxl.load_workbook(_path(key)); ws = wb["Gene sets"]
    hdr = [c.value for c in ws[1]]
    j = hdr.index("Citation key") + 1
    ws.cell(1, j).value = "Reference"
    _log(key, "Gene sets", f"header {get_column_letter(j)}1", "Citation key", "Reference", "RV-33: author and year, as Supplementary Data 15")
    for r in range(2, ws.max_row + 1):
        v = ws.cell(r, j).value
        if v:
            new = "; ".join(REF13[k.strip()] for k in str(v).split(";"))
            ws.cell(r, j).value = new; _log(key, "Gene sets", f"{get_column_letter(j)}{r}", v, new, "RV-33: author and year")
    text(wb, key, "README", "Gene sets: Citation key", "Gene sets: Reference", "RV-33: column renamed")
    text(wb, key, "README", "Reference in the reference list.", "Reference in the reference list (first author and year).", "RV-33: as Supplementary Data 15")
    save(wb, key)
    e = _entry(key)
    for s_ in e["sheets"]:
        for c in s_.get("columns", []) or []:
            if isinstance(c, dict) and c.get("name") == "Citation key":
                c["name"] = "Reference"


def k3_notes():
    """RV-45: numbered notes 1 to 6 together, then the notes named after a sheet (order otherwise kept)."""
    key = 3; wb = openpyxl.load_workbook(_path(key)); ws = wb["README"]
    rr = _readme_rows(ws)
    notes = [(r, b, c) for r, a, b, c in rr if a == "Note"]
    rows_ = [r for r, _, _ in notes]
    assert rows_ == list(range(rows_[0], rows_[-1] + 1)), rows_
    num = [x for x in notes if re.fullmatch(r"\d+", str(x[1]))]; named = [x for x in notes if not re.fullmatch(r"\d+", str(x[1]))]
    assert [int(b) for _, b, _ in num] == list(range(1, len(num) + 1)) and len(num) == 6, [b for _, b, _ in num]
    new = sorted(num, key=lambda x: int(x[1])) + named
    old_order = [str(b) for _, b, _ in notes]
    for i, (_, b, c) in enumerate(new):
        ws.cell(rows_[0] + i, 1).value = "Note"; ws.cell(rows_[0] + i, 2).value = b; ws.cell(rows_[0] + i, 3).value = c
    _log(key, "README", f"rows {rows_[0]}-{rows_[-1]}", ", ".join(old_order), ", ".join(str(b) for _, b, _ in new), "RV-45: numbered notes together, then the sheet-named notes")
    save(wb, key)


_SUP = str.maketrans("-0123456789", "\u207b\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079")


def _notation(t):
    t = re.sub(r" ?>= ?", " ≥ ", t)
    t = re.sub(r" ?<= ?", " ≤ ", t)
    t = re.sub(r"(?<=[\w),%]) x (?=[\w(])", " × ", t)
    t = re.sub(r"(?<![\w.-])0-1(?![\w.])", "0–1", t)
    t = re.sub(r"(?<![\w.])(\d+(?:\.\d+)?)e(-?)0*(\d+)(?![\w.])", lambda m: f"{m.group(1)}×10{(m.group(2) + m.group(3)).translate(_SUP)}", t)
    return t


def _ge(t):
    return re.sub(r" ?<= ?", " ≤ ", re.sub(r" ?>= ?", " ≥ ", t))


def _ge_obj(o):
    if isinstance(o, str):
        return _ge(o)
    if isinstance(o, list):
        return [_ge_obj(x) for x in o]
    if isinstance(o, dict):
        return {k: _ge_obj(v) for k, v in o.items()}
    return o


def notation_all():
    """RV-44: README text column of every file: ≥, ≤, ×, 0–1 and ×10⁻ⁿ for the ASCII forms.
    W-B-06 (R23 second pass): ≥ and ≤ also in every other text cell (data-sheet headers and values, README items, which repeat
    the headers); runs after every builder check, and the manifest's sheet entries (column names and definitions) follow."""
    for key in range(1, 17):
        wb = openpyxl.load_workbook(_path(key)); n = 0; nd = 0
        ws = wb["README"]
        for r in range(1, ws.max_row + 1):
            c = ws.cell(r, 3); v = c.value
            if isinstance(v, str):
                w = _notation(v)
                if w != v:
                    c.value = w; n += 1
                    _log(key, "README", f"text {c.coordinate}", v, w, "RV-44: mathematical notation")
        for ws in wb.worksheets:
            cnt = 0; ex = None
            for row in ws.iter_rows():
                for c in row:
                    v = c.value
                    if isinstance(v, str) and (">=" in v or "<=" in v):
                        w = _ge(v); c.value = w; cnt += 1; ex = ex or (c.coordinate, v, w)
            if cnt:
                nd += cnt
                _log(key, ws.title, f"{cnt} text cells (first {ex[0]})", ex[1], ex[2], "W-B-06: ≥ and ≤ in headers, values and README items")
        if n or nd:
            save(wb, key)
            e = _entry(key)
            e["sheets"] = _ge_obj(e["sheets"])
        wb.close()


# ----------------------------------------------------------------------------------------------------------------------
# R24 (2026-12-10, night check of 2026-12-09: RECONCILED_G1, G2, G4 of final_check_2026-12-09_night, action fix-workbook and the
# workbook halves of R-L4-08, R-L9-02, R-L7-33)
# ----------------------------------------------------------------------------------------------------------------------
import itertools as _it


def r24_k1():
    key = 1; wb = openpyxl.load_workbook(_path(key))
    text(wb, key, "README", "Two-group comparisons of Dp140 detection that support the text and legends: HTR2C+ L5/6 nuclei against every other FCtx1 nucleus, excitatory against inhibitory neurons, and Ex_Neuron_L56 sub-clusters 0 and 2 against sub-clusters 1, 3, and 4, per donor and platform.",
         "Two-group comparisons of Dp140 detection computed for the text and legends (excitatory against inhibitory neurons, and Ex_Neuron_L56 sub-clusters 0 and 2 against sub-clusters 1, 3, and 4, per donor and platform), and one further descriptive contrast (HTR2C+ L5/6 nuclei against every other FCtx1 nucleus).",
         "R-L1-21: the HTR2C+ L5/6 row is not quoted in the text or legends")
    save(wb, key)


def _r24_perm(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float); allv = np.concatenate([a, b]); obs = abs(a.mean() - b.mean())
    d = [abs(allv[list(c)].mean() - np.delete(allv, list(c)).mean()) for c in _it.combinations(range(len(allv)), len(a))]
    return float(np.mean(np.asarray(d) >= obs - 1e-12)), len(d)


def _r24_animal(s):
    s = s.replace("leave-one-mouse-out", "leave-one-animal-out").replace("Leave-one-mouse-out", "Leave-one-animal-out")
    return s.replace("per-mouse", "per-animal").replace("Per-mouse", "Per-animal")


def _r24_animal_obj(o):
    if isinstance(o, str):
        return _r24_animal(o)
    if isinstance(o, list):
        return [_r24_animal_obj(x) for x in o]
    if isinstance(o, dict):
        return {k: _r24_animal_obj(v) for k, v in o.items()}
    return o


def _r24_mouse_to_animal(wb, key, expect):
    """R-L4-14: 'animal' for 'mouse' in leave-one-mouse-out and per-mouse pseudo-bulk, in every text cell (README rows, the column
    header that a README item repeats, the Summary rows naming that column); the file names of the Summary source column hold neither phrase."""
    n = 0
    for ws in wb.worksheets:
        for row in ws.iter_rows():
            for c in row:
                v = c.value
                if isinstance(v, str):
                    w = _r24_animal(v)
                    if w != v:
                        c.value = w; n += 1
                        _log(key, ws.title, f"text {c.coordinate}", v, w, "R-L4-14: 'animal' throughout, as in the Description and the sheets")
    assert n == expect, (key, n, expect)
    e = _entry(key)
    e["sheets"] = _r24_animal_obj(e["sheets"])


def r24_k6():
    key = 6; wb = openpyxl.load_workbook(_path(key))
    _r24_mouse_to_animal(wb, key, 12)
    # R-L1-13: exact permutation test of WT against mdx52 per module (Methods name it), next to the Welch test of the same comparison
    ws = wb["Modules per animal"]
    hdr = [c.value for c in ws[1]]
    ci = {h: hdr.index(h) + 1 for h in ("Module", "Record type", "Genotype", "Raw module score (animal mean)", "Test", "Comparison", "Statistic", "p")}
    mods = []
    for r in range(2, ws.max_row + 1):
        m = ws.cell(r, ci["Module"]).value
        if m not in mods:
            mods.append(m)
    assert len(mods) == 3, mods
    added = 0
    for m in mods:
        rows = [r for r in range(2, ws.max_row + 1) if ws.cell(r, ci["Module"]).value == m]
        raw = {g: [float(ws.cell(r, ci["Raw module score (animal mean)"]).value) for r in rows if ws.cell(r, ci["Record type"]).value == "Animal" and ws.cell(r, ci["Genotype"]).value == g]
               for g in ("WT", "mdx23", "mdx52")}
        assert [len(raw[g]) for g in raw] == [4, 4, 4], (m, [len(raw[g]) for g in raw])
        t = {(ws.cell(r, ci["Test"]).value, ws.cell(r, ci["Comparison"]).value): r for r in rows if ws.cell(r, ci["Record type"]).value == "Test"}
        rp = t[("Exact permutation of the difference in means (70 splits)", "mdx23 vs mdx52")]
        p23, n23 = _r24_perm(raw["mdx23"], raw["mdx52"])
        assert n23 == 70 and abs(p23 - float(ws.cell(rp, ci["p"]).value)) < 1e-12, (m, p23, ws.cell(rp, ci["p"]).value)
        pw, nw = _r24_perm(raw["WT"], raw["mdx52"])
        assert nw == 70
        rw = t[("Welch t (unequal variances)", "WT vs mdx52")]
        ws.insert_rows(rw + 1, 1)
        for j in range(1, len(hdr) + 1):
            src = ws.cell(rp, j); dst = ws.cell(rw + 1, j)
            dst.number_format = src.number_format; dst.alignment = src.alignment.copy(); dst.font = src.font.copy()
            dst.value = src.value
        ws.cell(rw + 1, ci["Comparison"]).value = "WT vs mdx52"
        ws.cell(rw + 1, ci["p"]).value = pw
        added += 1
        _log(key, "Modules per animal", f"row inserted at {rw + 1}", "", f"{m} | Test | Exact permutation of the difference in means (70 splits) | WT vs mdx52 | p {pw:.6g}",
             "R-L1-13: the Methods name the WT-vs-mdx52 exact permutation test; recomputed from the animal rows of the sheet (the same function gives the mdx23-vs-mdx52 p of the sheet)")
    text(wb, key, "README", "Two-sided p (Test rows); the exact permutation p is the share of the 70 splits of the eight animals with an absolute difference in means at least as large as observed",
         "Two-sided p (Test rows); the exact permutation p is the share of the 70 splits of the eight animals of the comparison with an absolute difference in means at least as large as observed",
         "R-L1-13: the permutation test is given for two comparisons")
    rr = [r for r in range(2, wb["README"].max_row + 1) if wb["README"].cell(r, 1).value == "Rows" and wb["README"].cell(r, 2).value == "Modules per animal"]
    assert len(rr) == 1
    c = wb["README"].cell(rr[0], 3); o = c.value; c.value = str(int(o) + added) if isinstance(o, str) else int(o) + added
    _log(key, "README", f"text {c.coordinate}", o, c.value, "R-L1-13: rows of the sheet")
    save(wb, key)
    e = _entry(key)
    for s in e["sheets"]:
        if s["name"] == "Modules per animal":
            s["n_rows"] = int(s["n_rows"]) + added
            s["tests"] = [x.replace("Exact permutation test of the difference in means, mdx23 vs mdx52 (all 70 splits, 4 vs 4)",
                                    "Exact permutation test of the difference in means, mdx23 vs mdx52 and WT vs mdx52 (all 70 splits, 4 vs 4)") for x in s["tests"]]


def r24_k5():
    key = 5; wb = openpyxl.load_workbook(_path(key))
    _r24_mouse_to_animal(wb, key, 5)
    save(wb, key)


def r24_k15():
    key = 15; wb = openpyxl.load_workbook(_path(key))
    text(wb, key, "README", "Mean cell-wise z (from the Wilcoxon p, signed) of the class genes minus the mean of an expression-matched random gene set, in z units (20 detection bins, 20,000 draws)",
         "Mean cell-wise z (from the Wilcoxon p, signed) of the class genes minus the mean of a detection-matched random gene set (20 bins of the cell-wise detection rate, 20,000 draws), in z units",
         "R-L4-08: the matching variable of the cell-wise ranking is the detection rate")
    save(wb, key)


def r24_k9():
    key = 9; wb = openpyxl.load_workbook(_path(key))
    ws = wb["Test family"]
    lab = {r: str(ws.cell(r, 1).value) for r in range(18, 26)}
    assert all(lab[r].startswith("Nucleus-level Wilcoxon") for r in range(18, 24)) and lab[24].startswith("Nucleus-level mixed model") and lab[25].startswith("Animal-mean limma"), lab
    text(wb, key, "README", "Rows 18 to 24 give the nucleus-level counterpart for mdx23 vs mdx52 (192 regulons tested, 41 at BH q<0.05: 16 lower and 25 higher in mdx52; Wilcoxon rank-sum test on nuclei, which treats nuclei as independent).",
         "Rows 18 to 23 give the nucleus-level Wilcoxon counterpart for mdx23 vs mdx52 (192 regulons tested, 41 at BH q<0.05: 16 lower and 25 higher in mdx52; Wilcoxon rank-sum test on nuclei, which treats nuclei as independent), row 24 the nucleus-level mixed model, and row 25 the animal-mean limma.",
         "R-L4-12: rows of the sheet Test family")
    save(wb, key)


def r24_k12():
    key = 12; wb = openpyxl.load_workbook(_path(key))
    text(wb, key, "Parameters", "no seed set before Harmony integration;",
         "no seed set before the Harmony integration of the annotation clustering (set.seed(20261020) before the Harmony integration of the re-clustering after doublet removal);",
         "R-L9-02: 04_stability_check.R sets SEED_BASE (20261020) before RunHarmony")
    text(wb, key, "Parameters", "Retained nuclei re-clustered with the procedure of the annotation clustering (log-normalization, Harmony across the 12 animals, resolution 1.5).",
         "Retained nuclei re-clustered with the procedure of the annotation clustering (log-normalization, Harmony across the 12 animals with set.seed(20261020) before the integration, resolution 1.5).",
         "R-L9-02: the seed of the re-clustering (04_stability_check.R lines 264-265)")
    save(wb, key)


def r24_k11():
    key = 11; wb = openpyxl.load_workbook(_path(key))
    S = "Datasets and resources"
    text(wb, key, S, "SEAAD_MTG_whole_taxonomy.h5ad, raw counts (2024-02-13 release)",
         "CZ CELLxGENE Discover dataset c2876b1b-06d8-4d96-a56b-5304f815b99a, Whole Taxonomy - MTG: Seattle Alzheimer's Disease Atlas (SEA-AD) (collection 1ca90a2d-2943-483d-b678-b809bf464c30), dataset version 92b37feb-aa2c-40d7-bd90-0a9b5ddb3b27 (published 2025-10-24, schema 7.0.0; file 92b37feb-aa2c-40d7-bd90-0a9b5ddb3b27.h5ad retrieved 2026-04-10), raw counts",
         "R-L11-03: the object read (download log of the server copy: wget of datasets.cellxgene.cziscience.com/92b37feb-aa2c-40d7-bd90-0a9b5ddb3b27.h5ad on 2026-04-10; uns title and citation of the file; CELLxGENE versions API)")
    text(wb, key, S, "28126_D84, 9,018 cells, excluded",
         bk("28126_D84, 9,018 cells under the analysis bounds (9,019 in the regional check of Supplementary Data 3), excluded"),
         "R-L1-24: which bound each count uses, as in Supplementary Data 14")
    text(wb, key, S, "Source annotation of the study",
         "Count matrix and cell metadata from the UCSC Cell Browser (https://cells.ucsc.edu/autism, file rawMatrix.zip of 14 November 2022: matrix.mtx, genes.tsv, barcodes.tsv and meta.txt; 755,433,624 bytes, md5 1b8c6d7ef3a18022dba7defd55f0c177); raw reads, SRA BioProject PRJNA434002",
         "R-L4-06, R-L9-04: the files read by autism_scRNA.Rmd (Data/rawMatrix and its meta file) came from the download script of the server folder (wget https://cells.ucsc.edu/autism/rawMatrix.zip); size and last-modified date equal to the public file")
    text(wb, key, S, "REST API https://string-db.org/api, species 10090",
         "STRING version 12.0 (https://version-12-0.string-db.org): download files 10090.protein.links.v12.0.txt.gz, 10090.protein.info.v12.0.txt.gz and 10090.protein.aliases.v12.0.txt.gz (stringdb-downloads.org), and the API of that version (https://version-12-0.string-db.org/api); species 10090",
         "R-L9-03: the files and the versioned endpoint the analysis used (analysis_lb2_02_local_network_null.py, analysis_lb2_01_api_reference.py)")
    text(wb, key, S, "Unversioned endpoint serving the current release, reported as v12.0",
         "Edge sets from the local links file at combined score at least 400; the version-12.0 API returned the same edge sets and gave the protein-protein interaction enrichment p values",
         "R-L9-03: the unversioned endpoint now serves STRING 12.5")
    save(wb, key)


def r24_postmortem():
    """R-L7-33: 'postmortem', as in the manuscript and the Reporting Summary, in every text cell of every file."""
    n = 0
    for key in range(1, 17):
        wb = openpyxl.load_workbook(_path(key)); k = 0
        for ws in wb.worksheets:
            for row in ws.iter_rows():
                for c in row:
                    v = c.value
                    if isinstance(v, str) and ("post-mortem" in v or "Post-mortem" in v):
                        w = v.replace("post-mortem", "postmortem").replace("Post-mortem", "Postmortem"); c.value = w; k += 1
                        _log(key, ws.title, f"text {c.coordinate}", v, w, "R-L7-33: postmortem, as in the manuscript and the Reporting Summary")
        if k:
            save(wb, key)
        n += k
        wb.close()
    assert n == 1, n


def r24_k13():
    key = 13; wb = openpyxl.load_workbook(_path(key))
    om = json.load(open(f"{A}/2026-09-24_mgi_strict_orthology/results/orthology_map_summary.json"))["expressed_baseMean5"]
    assert int(om["n"]) == 7384 and int(om["n"]) - int(om["strict_1to1"]) == 288, (om["n"], om["strict_1to1"])
    rr = _readme_rows(wb["README"]); last = max(int(b) for _, a, b, _ in rr if a == "Note" and str(b).isdigit())
    note = (f"Of the {int(om['n']):,} expressed genes, {int(om['strict_1to1']):,} have an MGI strict one-to-one human ortholog. Converting the mouse symbol to upper case "
            f"instead would assign a different human gene to {int(om['uppercase_differs_from_strict'])} of these {int(om['strict_1to1']):,} genes.")
    readme_insert(wb, key, "Note", [("Note", str(last + 1), note)], "R-L1-18: the count of Supplementary Table 2 footnote d (orthology_map_summary.json of the mirror, expressed_baseMean5: uppercase_differs_from_strict)")
    save(wb, key)


R24_SENS = [("r05", "DoubletFinder 5%", "main setting on the PN_L6_Htr2c nuclei retained after DoubletFinder calls at an expected doublet rate of 5% (in place of scDblFinder at 10%)"),
            ("r15", "DoubletFinder 15%", "main setting on the PN_L6_Htr2c nuclei retained after DoubletFinder calls at an expected doublet rate of 15% (in place of scDblFinder at 10%)"),
            ("noreinst", "without label-transferred nuclei", "main setting on the PN_L6_Htr2c nuclei retained by scDblFinder, without the nuclei labeled by transfer")]


def r24_k15_sens():
    """L3-03 (coordinator, R24): the three nucleus-set sensitivity analyses that the Methods announce (DoubletFinder at 5% and 15%,
    and the retained set without the nuclei labeled by transfer), as rows of the sheet Sensitivity with the columns of the eleven
    settings. The class-test tables of those runs are staged with sha256 in rerun/_fetched_sensitivity/doublet_call_sets/ (SOURCE.md),
    because the drpaths guard refuses reads of another variant's mirror."""
    import hashlib
    key = 15; wb = openpyxl.load_workbook(_path(key)); ws = wb["Sensitivity"]
    base = f"{A}/_fetched_sensitivity/doublet_call_sets"
    sha = dict(reversed(l.split()) for l in open(f"{base}/outputs.sha256") if l.strip())
    for f, h in sha.items():
        assert hashlib.sha256(open(f"{base}/{f}", "rb").read()).hexdigest() == h, f
    hdr = [c.value for c in ws[1]]
    M = [("Orthology mode", "mode"), ("Statistic", "statistic"), ("Matching", "matching"), ("Contrast", "contrast"), ("Class", "set"),
         ("Universe genes", "universe"), ("Genes in class", "n_in"), ("Mean statistic, class", "mean_stat_in"), ("Mean statistic, other genes", "mean_stat_out"),
         ("Matched shift", "matched_shift"), ("Matched p (one-sided)", "matched_p_one_sided"), ("Rank-sum p (two-sided, unmatched)", "ranksum_p_two_sided"),
         ("Capped bins", "capped_bins"), ("Draws", "draws"), ("Seed", "seed"), ("BH q over 5 classes", "BH_q_5classes")]
    assert hdr == ["Setting", "Setting description"] + [h for h, _ in M], hdr
    # the mapping reproduces the main rows of the sheet from the main table of the analysis
    main = pd.read_csv(f"{A}/2026-09-29_cellwise_primary/results/LD/G2_class_tests_all.tsv", sep="\t"); main = main[main.setting == "main"].reset_index(drop=True)
    rows_main = [r for r in range(2, ws.max_row + 1) if ws.cell(r, 1).value == "main"]
    assert len(rows_main) == len(main) == 15
    for r, x in zip(rows_main, main.itertuples(index=False)):
        for j, (h, c) in enumerate(M, start=3):
            v, w = ws.cell(r, j).value, getattr(x, c)
            assert (v == w) or (isinstance(w, float) and abs(float(v) - w) <= 1e-12 * max(1.0, abs(w))), (h, v, w)
    last = ws.max_row; fmt = [ws.cell(rows_main[0], j) for j in range(1, len(hdr) + 1)]
    n = 0
    for v, name, desc in R24_SENS:
        d = pd.read_csv(f"{base}/{v}/G2_class_tests_all.tsv", sep="\t")
        s = pd.read_csv(f"{base}/{v}/G2_class_tests_main_summary.tsv", sep="\t")
        assert list(d.setting.unique()) == ["main"] and len(d) == 15, (v, d.setting.unique(), len(d))
        assert list(d.contrast) == list(main.contrast) and list(d.set) == list(main.set) and list(d.seed) == list(main.seed), v
        j_ = d.merge(s, on=["contrast", "set"], suffixes=("", "_s"))
        assert len(j_) == 15 and np.allclose(j_.BH_q_5classes, j_.BH_q_5classes_s, rtol=0, atol=1e-15) and np.allclose(j_.matched_p_one_sided, j_.matched_p_one_sided_s, rtol=0, atol=1e-15), v
        for x in d.itertuples(index=False):
            last += 1; n += 1
            vals = [name, desc] + [getattr(x, c) for _, c in M]
            for j, val in enumerate(vals, start=1):
                cell = ws.cell(last, j, val.item() if hasattr(val, "item") else val)
                cell.number_format = fmt[j - 1].number_format; cell.alignment = fmt[j - 1].alignment.copy()
        q = dict(zip(d[d.contrast.str.startswith("Dp140")].set, d[d.contrast.str.startswith("Dp140")].BH_q_5classes))
        _log(key, "Sensitivity", f"15 rows appended (setting {name})", "", "Dp140-loss step, matched BH q: " + ", ".join(f"{k} {q[k]:.2g}" for k in ["SynGO", "SynGO_post_only", "SFARI", "GENCC", "G2P_DD"]),
             f"L3-03 (R24): the Methods announce this sensitivity analysis; class-test table of the run staged in rerun/_fetched_sensitivity/doublet_call_sets/{v}/ (sha256 checked)")
    assert n == 45
    text(wb, key, "README", "All 11 settings (main plus 10 sensitivity settings) by 3 contrasts by 5 classes (165 rows).",
         "All 14 settings (main, 10 sensitivity settings of the test, and 3 sensitivity settings of the nucleus set) by 3 contrasts by 5 classes (210 data rows below the header row).", "L3-03 (R24): three settings added; W-B (README C4): data rows named as such")
    text(wb, key, "README", "Setting key (main plus ten sensitivity settings)",
         "Setting key (main plus ten sensitivity settings of the test), or the name of a sensitivity setting of the nucleus set (DoubletFinder 5%, DoubletFinder 15%, without label-transferred nuclei)", "L3-03 (R24)")
    text(wb, key, "README", "so it differs by contrast)",
         "so it differs by contrast; in the three settings of the nucleus set, the genes with pseudo-bulk baseMean of at least 5 in the PN_L6_Htr2c nuclei of that nucleus set)", "L3-03 (R24): the universe of the three runs")
    readme_insert(wb, key, "Note", [("Note", "Sensitivity: 1",
        "The settings DoubletFinder 5% and DoubletFinder 15% repeat the main setting on the PN_L6_Htr2c nuclei retained when the doublets were called with DoubletFinder at expected rates of 5% and 15% in place of scDblFinder; "
        "the setting without label-transferred nuclei repeats it on the nuclei retained by scDblFinder without the nuclei labeled by transfer. In each, the cell-wise tests and the pseudo-bulk universe were recomputed on that nucleus set "
        "with the cell-type labels of the annotation clustering, and the class tests used the seeds of the main setting.")], "L3-03 (R24): the three runs named")
    save(wb, key)
    e = _entry(key)
    for s in e["sheets"]:
        if s["name"] == "Sensitivity":
            s["n_rows"] = int(s["n_rows"]) + n
            s["description"] = "All 14 settings (main, 10 sensitivity settings of the test, and 3 sensitivity settings of the nucleus set) by 3 contrasts by 5 classes (210 rows)."
            s.setdefault("sources", []).extend(f"{base}/{v}/G2_class_tests_all.tsv" for v, _, _ in R24_SENS)




def r24b_pass2():
    """R24 second pass (lens B of the R24 verification): W-B-03, W-B-05, W-B-06."""
    key = 11; wb = openpyxl.load_workbook(_path(key))
    text(wb, key, "README", "(17 of which were also exons of DP260 transcripts)",
         "(the two DP260 first exons and the 16 rows between the DP260 and DP140 first exons; 17 of these 18 rows overlap RefSeq exons of DP260 transcripts, and the other, BrainSpan exon row 224950, overlaps no RefSeq DMD exon)",
         "W-B-03: the 17 were the rows overlapping exons of the hg19 RefSeq Dp260 transcripts (NM_004011.4, NM_004012.4); row 224950 lies between the first exons and overlaps no RefSeq DMD exon")
    save(wb, key)
    key = 15; wb = openpyxl.load_workbook(_path(key))
    text(wb, key, "README", "The comparison with expression-matched random gene sets is a sensitivity check that accounts for expression level.",
         "The comparison with detection-matched random gene sets is a sensitivity check that accounts for expression level.", "W-B-05: the cell-wise matched test matches on the detection rate")
    text(wb, key, "README", "one-sided comparison with expression-matched random gene sets (20,000 draws, 20 bins, seed",
         "one-sided comparison with detection-matched random gene sets (20,000 draws, 20 bins of the cell-wise detection rate, seed", "W-B-05")
    save(wb, key)
    key = 12; wb = openpyxl.load_workbook(_path(key))
    text(wb, key, "Parameters", "Gene (the statistic of a class is the mean z of its genes, compared with expression-matched random gene sets)",
         "Gene (the statistic of a class is the mean z of its genes, compared with detection-matched random gene sets)", "W-B-05")
    text(wb, key, "Parameters", "UMAP of Figure 3B: Seurat RunUMAP (uwot) on the same 20 principal components, seed 42",   # build form of the figure name
         "UMAP of Figure 3B: computed with the same settings (log-normalization, 2,000 variable features, 30 principal components, RunUMAP (uwot) on the first 20, seed.use 42) on all 3,298 retained PN_L6_Htr2c nuclei, including the 21 labeled by transfer",
         "W-A-11 (a): T01_subcluster_umap.R subsets the analysis object to PN_L6_Htr2c (cell_type) and runs NormalizeData, 30 PCs and RunUMAP on 20 dims with seed.use 42")
    text(wb, key, "Parameters", "Seven terms, selected from the results for the lower genes before doublet removal, compared with 5,000 random gene sets drawn as for the resource overlaps (seed 3)",
         bk("Seven terms, selected from the results for the lower genes before doublet removal, and the ten terms with the smallest p for each gene set (baseMean of at least 5 background), compared with 5,000 random gene sets drawn as for the resource overlaps (seed 3; Supplementary Data 10, sheet GO matched null)"),
         "W-A-11 (b): the ten smallest-p terms per set are also in the matched null (Supplementary Data 10, column Term selection)")
    save(wb, key)
    key = 9; wb = openpyxl.load_workbook(_path(key))
    _r24_mouse_to_animal(wb, key, 7)   # W-B-06: README C3, C15, C19, C39, C50, C154, C155
    save(wb, key)


R24_FUNCS = (r24_k1, r24_k6, r24_k5, r24_k15, r24_k15_sens, r24_k9, r24_k12, r24_k11, r24_postmortem, r24_k13, r24b_pass2)


def apply(man):
    assert man is MAN
    for f in (k10, k1, k2, k3, k14, k15, k16, k7, k8, k9, k12, k11, k13, k13_ref, k3_notes) + R24_FUNCS + (notation_all,):   # R24 (2026-12-10) before the notation pass
        f()
    MAN["r22_patches"] = LOG
    for e in MAN["files"]:   # also in each file entry, so that the written manifest carries them
        e["r22_patches"] = [x for x in LOG if int(x["key"]) == int(e["key"])]
    for x in LOG:
        print(f"[R22] key {x['key']} {x['sheet']} {x['change']}: {x['reason'][:90]}")
    print(f"[R22] {len(LOG)} changes logged")
