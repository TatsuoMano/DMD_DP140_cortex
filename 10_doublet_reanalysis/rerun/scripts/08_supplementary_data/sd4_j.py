"""SysNDD sensitivity class added to key 15 (final Supplementary Data 9, class-level tests) and to the gene-set table of key 13
(final Supplementary Data 16) (2026-11-04, edits R17p; author decision 2026-11-04).
Source: Analysis/2026-11-04_sysndd_sensitivity (REPORT.md; results/sysndd_class_tests.tsv, results/overlap.tsv). The SysNDD
Definitive export is Analysis/2026-04-27_results_inventory/public_gene_lists/SysNDD/ (README there). Key 15 is built by
sd4_a.build15 and key 13 is carried over from v3 by sd4_a.copy_unchanged; this part opens both files afterwards, appends one
sheet (key 15) and one row (key 13), and inserts the README rows into their sections without changing the existing rows."""
import os, hashlib
import numpy as np, pandas as pd, openpyxl
from openpyxl.styles import Alignment
from sd4_common import OUTDIR, MAN, A

import drsupp
# --- stage-3 copy (2026-11-06, R17r) of v4/sd4_j.py for the mirror build: the SysNDD run of 2026-11-04 read the main mirror's
# DESeq2 universe (7,384 genes); its two result tables and the SysNDD export are original-folder inputs pinned by md5 (drsupp.fixed),
# and the DESeq2 table is read from the mirror (A = mirror root). ---
_SYS_CT = drsupp.fixed("2026-11-04_sysndd_sensitivity/results/sysndd_class_tests.tsv", "0f6845d9da93f9bece0a99fa8665eaf6",
                       "SysNDD sensitivity run of 2026-11-04 on the main mirror (Analysis/2026-11-04_sysndd_sensitivity/REPORT.md)")
_SYS_OV = drsupp.fixed("2026-11-04_sysndd_sensitivity/results/overlap.tsv", "e05495a2dec2e67b45b8c333b5e0c1a8",
                       "SysNDD sensitivity run of 2026-11-04 on the main mirror (overlap with GenCC, G2P and the 125 genes)")
PGL = drsupp.fixed("2026-04-27_results_inventory/public_gene_lists/SysNDD/sysndd_definitive_2026-11-04.tsv", "0b0670ac92b7bfb891acc167c3ddbfdb",
                   "SysNDD Definitive export of 2026-11-04 (public gene list, not mouse-dependent)")
SYS = _SYS_CT.rsplit("/", 1)[0]
PB = f"{A}/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"
CLASS = {"SysNDD_def": "SysNDD Definitive", "GENCC": "GenCC", "SFARI": "SFARI"}
ROLE = {"SysNDD_def": "sensitivity class (outside the five-class family)", "GENCC": "reproduction control", "SFARI": "reproduction control"}
SHEET = "SysNDD sensitivity"
COLS = [("Ranking", "Ranking tested: cell-wise (nucleus-level Wilcoxon z, setting main) or animal-level (pseudo-bulk DESeq2 Wald statistic)"),
        ("Contrast", "Genotype contrast (the Dp140-loss step is mdx23 vs mdx52)"),
        ("Class", "SysNDD Definitive (the sensitivity class), or GenCC and SFARI re-run through the same code as reproduction controls"),
        ("Role", "Sensitivity class, or reproduction control (the control rows reproduce the saved values of the Main and Animal-level ranking sheets within Monte Carlo error)"),
        ("Genes in class", "Universe genes belonging to the class (MGI strict one-to-one orthology on the HGNC identifier; unmapped genes kept in the universe as non-members)"),
        ("Universe genes", "Genes with pseudo-bulk baseMean >= 5 in PN_L6_Htr2c"),
        ("Rank-sum p (two-sided, unmatched)", "Two-sided Wilcoxon rank-sum p of the class genes against all other universe genes"),
        ("Matched shift", "Class mean minus the mean of an expression-matched random set, averaged over the draws (cell-wise: z units, 20 detection bins; animal-level: Wald units, 20 baseMean bins). Positive = lower in the mutant of interest"),
        ("Matched p (one-sided)", "(count of draws with a shift at least as far as the observed one in its direction + 1)/(draws + 1); for a negative shift it refers to the upward direction"),
        ("Draws", "Number of random matched sets"),
        ("Seed", "numpy default_rng seed of this separate run (one generator per ranking)"),
        ("Monte Carlo SE of the shift", "Standard deviation of the per-draw shifts divided by the square root of the number of draws")]
NOTES = [f"{SHEET}: 1", "SysNDD Definitive was added on 2026-11-04 as a sensitivity class. SysNDD (sysndd.dbmr.unibe.ch; Popp et al. 2026, successor of SysID, Kochinke et al. 2016) was exported on 2026-11-04 (database update 2026-09-01) and the genes whose highest curation category is Definitive (1,838 HGNC identifiers) were tested with the same universe, mapping, matching and number of draws as the five classes, with a separate random seed, and are not part of the five-class Benjamini-Hochberg family."], \
        [f"{SHEET}: 2", "Within the universe, SysNDD Definitive (1,254 genes) shares 664 genes with GenCC (Jaccard 0.43) and 1,027 with the Gene2Phenotype developmental-disorder panel (0.62); 128 of its genes are in neither. Of the 125 cell-wise genes, 26 are in SysNDD Definitive (Rap1gds1, Prkcg, Wls, and Baiap2 in SysNDD only)."]
ABBREV_ADD = "SysNDD, systematic database for neurodevelopmental disorders"


def _sheet_df():
    t = pd.read_csv(_SYS_CT, sep="\t")
    assert len(t) == 18 and set(t.set) == set(CLASS), (len(t), set(t.set))
    return pd.DataFrame({"Ranking": t.ranking, "Contrast": t.contrast, "Class": t.set.map(CLASS), "Role": t.set.map(ROLE),
                         "Genes in class": t.n_in.astype(int), "Universe genes": t.n_universe.astype(int),
                         "Rank-sum p (two-sided, unmatched)": t.ranksum_p.astype(float), "Matched shift": t.matched_shift.astype(float),
                         "Matched p (one-sided)": t.matched_p.astype(float), "Draws": t.draws.astype(int), "Seed": t.seed.astype(int),
                         "Monte Carlo SE of the shift": t.mc_se_shift.astype(float)})


def _wrap(ws):
    for row in ws.iter_rows():
        for c in row:
            c.alignment = Alignment(wrap_text=True, vertical="top")


def _readme_insert(R, new, title_suffix=None, abbrev_add=None, sheet_text_edit=None):
    rows = [list(r) for r in R.iter_rows(values_only=True)]
    head, body = rows[0], rows[1:]
    order = ["Title", "Sheet", "Rows", "Column", "Independent unit", "Test", "Abbreviations", "Note"]
    secs = [r[0] for r in body if r and r[0]]
    extra = [s for s in secs if s not in order]
    assert not extra, extra
    out = [head]
    for sec in order:
        part = [r for r in body if r and r[0] == sec]
        if sec == "Title" and title_suffix:
            part = [[r[0], r[1], r[2] + title_suffix] for r in part]
        if sec == "Sheet" and sheet_text_edit:
            part = [[r[0], r[1], r[2].replace(sheet_text_edit[0], sheet_text_edit[1])] for r in part]
        if sec == "Abbreviations" and abbrev_add:
            part = [[r[0], r[1], "; ".join(sorted(set(r[2].rstrip(".").split("; ") + abbrev_add.split("; ")), key=str.lower)) + "."] for r in part]
        if sec == "Note":
            named = [r for r in part if not str(r[1]).isdigit()]; numbered = [r for r in part if str(r[1]).isdigit()]
            part = named + new.get("Note", []) + numbered
        else:
            part = part + new.get(sec, [])
        out += part
    assert len(out) == len(rows) + sum(len(v) for v in new.values()), "README rows lost"
    R.delete_rows(1, R.max_row)
    for r in out:
        R.append(r)
    _wrap(R)


def _sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def add_sysndd():
    # ---- key 15: the sheet
    path = f"{OUTDIR}/Supplementary_Data_15.xlsx"
    wb = openpyxl.load_workbook(path)
    df = _sheet_df()
    assert SHEET not in wb.sheetnames
    ws = wb.create_sheet(SHEET)
    ws.append(list(df.columns))
    for row in df.itertuples(index=False, name=None):
        ws.append([int(v) if isinstance(v, (np.integer,)) else (None if isinstance(v, float) and np.isnan(v) else (float(v) if isinstance(v, (np.floating,)) else v)) for v in row])
    for j, c in enumerate(df.columns, start=1):
        ws.column_dimensions[openpyxl.utils.get_column_letter(j)].width = max(12, min(45, len(str(c)) * 0.6 + 6))
    ws.freeze_panes = "A2"
    new = {"Sheet": [["Sheet", SHEET, "The SysNDD Definitive class (sensitivity analysis added 2026-11-04) on the cell-wise and the animal-level ranking, three contrasts each, with GenCC and SFARI re-run through the same code as reproduction controls (18 rows)."]],
           "Rows": [["Rows", SHEET, str(len(df))]],
           "Column": [["Column", f"{SHEET}: {c}", d] for c, d in COLS],
           "Independent unit": [["Independent unit", SHEET, "Gene (class against the other genes of the universe)"]],
           "Note": [["Note", k, v] for k, v in NOTES]}
    _readme_insert(wb["README"], new, abbrev_add=ABBREV_ADD)
    wb.save(path)
    for e in MAN["files"]:
        if e.get("key") == 15:
            e["status"] = e.get("status", "rebuilt in v4") + "; SysNDD sensitivity sheet added on 2026-11-04 (sd4_j, R17p)"
            e["sha256"] = _sha(path)
            e["sheets"] = list(e.get("sheets", [])) + [dict(name=SHEET, n_rows=int(len(df)), added="2026-11-04 (sd4_j, R17p)",
                                                            columns=[dict(name=c, definition=d) for c, d in COLS], sources=[_SYS_CT])]
    print(f"Supplementary_Data_15.xlsx: sheet '{SHEET}' added ({len(df)} rows)")
    # ---- key 13: the row
    path13 = f"{OUTDIR}/Supplementary_Data_13.xlsx"
    wb = openpyxl.load_workbook(path13)
    ws = wb["Gene sets"]
    hdr = [c.value for c in ws[1]]
    assert hdr[0] == "Gene set" and hdr[-1] == "Definition" and len(hdr) == 10, hdr
    sy = pd.read_csv(PGL, sep="\t")
    n_sym, n_hgnc = int(sy.symbol.nunique()), int(sy.hgnc_id.nunique())
    ov = pd.read_csv(_SYS_OV, sep="\t")
    n_strict = int(df.loc[df.Class == "SysNDD Definitive", "Genes in class"].iloc[0])
    expr = pd.read_csv(PB).query("baseMean >= 5").gene.astype(str).str.upper()
    n_upper = int(expr.isin(set(sy.symbol.astype(str).str.upper())).sum())
    assert n_sym == 1838 and n_hgnc == 1838 and n_strict == 1254, (n_sym, n_hgnc, n_strict)
    existing = [c.value for c in ws["A"]]
    assert not any(isinstance(v, str) and v.startswith("SysNDD") for v in existing)
    ws.append(["SysNDD neurodevelopmental-disorder genes, Definitive category", "SysNDD (sysndd.dbmr.unibe.ch)", "popp2026; kochinke2016",
               "Database update 2026-09-01; API export 2026-11-04 (panel browse, max_category = Definitive)", n_sym, n_hgnc, None, n_strict, n_upper,
               "Genes whose highest SysNDD curation category for a gene-inheritance-disease entity is Definitive; used only in a sensitivity analysis outside the five-class family (Supplementary Data 15)"])
    _wrap(ws)
    n_rows = ws.max_row - 1
    new = {"Note": [["Note", str(1 + max([int(r[1]) for r in wb["README"].iter_rows(values_only=True) if r[0] == "Note" and str(r[1]).isdigit()] or [0])),
                     "SysNDD (Definitive category) was added on 2026-11-04 as a sensitivity class; it is tested in Supplementary Data 15 and is not part of the five-class family of the main class tests."]]}
    _readme_insert(wb["README"], new, abbrev_add=ABBREV_ADD, sheet_text_edit=("(11 rows)", f"({n_rows} rows)"))
    wb.save(path13)
    for e in MAN["files"]:
        if e.get("key") == 13:
            e["status"] = e.get("status", "carried over from v3") + "; SysNDD row added to the Gene sets sheet on 2026-11-04 (sd4_j, R17p)"
            e["sha256"] = _sha(path13)
            for sh in e.get("sheets", []):
                if sh.get("name") == "Gene sets":
                    sh["n_rows_v3"] = sh.get("n_rows"); sh["n_rows"] = int(n_rows); sh["added_rows"] = "SysNDD Definitive (2026-11-04, sd4_j, R17p)"
    print(f"Supplementary_Data_13.xlsx: SysNDD row added (Gene sets now {n_rows} rows; strict ortholog {n_strict}, uppercase symbol {n_upper})")
