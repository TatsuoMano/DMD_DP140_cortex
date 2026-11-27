"""Driver for the fourth-version Supplementary Data (files 1-16, build keys).
Run: python3.13 build_supp_data_v4.py
     F2_SCZ_DRY=1 python3.13 build_supp_data_v4.py   (layout test before the European schizophrenia run exists; the outputs are marked DRY RUN)
Keys 7 and 11 are rebuilt by sd4_f2 since 2026-10-06 (three GWAS; inputs in Analysis/2026-10-05_scdrs_scz_bd/f2_sources.json),
and the MAGMA and scDRS rows of key 12 come from sd4_f2.row12.
Parts: sd4_common (writer, checks), sd4_a (copies, keys 14 and 15), sd4_b (key 16), sd4_c (keys 6 and 5), sd4_d (key 9), sd4_e (key 12), sd4_f (additions to keys 5, 6 and 16, hooked into sd4_c and sd4_b), sd4_g (second additions to keys 6, 9, 12 and 15, hooked into sd4_c, sd4_d, sd4_e and sd4_a), sd4_i (genetic background sheets added to key 3, 2026-10-15).
Writes candidate/supplementary_data_v4/Supplementary_Data_{1..16}.xlsx, v4/supp_data_manifest_v4.json, v4/report_supp_data_v4.md."""
import sys, os, json, hashlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sd4_common import *
import sd4_a, sd4_b, sd4_c, sd4_d, sd4_e, sd4_f, sd4_g, sd4_f2
import openpyxl

REPORT = f"{V4}/report_supp_data_v4.md"
os.makedirs(OUTDIR, exist_ok=True)

sd4_a.copy_unchanged()
import sd4_i
sd4_i.add_background()   # 2026-10-15 (R14): genetic background sheets added to key 3 (final Supplementary Data 4)
sd4_c.build5()
sd4_c.build6()
sd4_f2.build7()    # 2026-10-06: three GWAS (was a copy of v3)
sd4_d.build9()
sd4_f2.build11()   # 2026-10-06: two PGC rows added, ASD row rewritten (was a copy of v3)
sd4_e.build12()
sd4_a.build14()
sd4_a.build15()
sd4_b.build16()
import sd4_j
sd4_j.add_sysndd()   # 2026-11-04 (R17p): SysNDD Definitive sensitivity class added to key 15 and its row to key 13

sd4_f.annotate(MAN)
sd4_g.annotate(MAN)
import sd4_h
sd4_h.annotate(MAN)
sd4_f2.annotate(MAN)
sd4_g.dump_numbers(f"{V4}/extra2_numbers_check.json")
files = sorted(MAN["files"], key=lambda e: e["key"])
assert [e["key"] for e in files] == list(range(1, 17)), [e["key"] for e in files]
fails = sum(int(e.get("check_failures") or 0) for e in files)
assert fails == 0, fails

# re-open every workbook: sheets and rows
def count(path):
    wb = openpyxl.load_workbook(path, read_only=True)
    out = []
    for ws in wb.worksheets:
        out.append((ws.title, max(ws.max_row - 1, 0)))
    wb.close()
    return out
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
rows_tbl = []
for e in files:
    got = count(e["file"])
    data = [(n, r) for n, r in got if n != "README"]
    assert got[0][0] == "README", got[0]
    man_rows = {s["name"]: s["n_rows"] for s in e["sheets"]}
    for n, r in data:
        assert man_rows.get(n) == r, (e["key"], n, r, man_rows.get(n))
    assert [n for n, _ in data] == [s["name"] for s in e["sheets"]], (e["key"], [n for n, _ in data])
    v3 = count(f"{V3DIR}/Supplementary_Data_{e['key']}.xlsx") if e["key"] <= 13 else None
    e["reopened"] = dict(sheets=[n for n, _ in got], rows={n: r for n, r in data})
    e["sha256"] = sha(e["file"])
    rows_tbl.append((e, data, v3))

MAN["script"] = os.path.abspath(__file__)
total = sum(int(e["asserts"]) for e in files)
out = dict(script=MAN["script"], generated_by="python3.13 build_supp_data_v4.py (parts sd4_common, sd4_a, sd4_b, sd4_c, sd4_d, sd4_e, sd4_f, sd4_g, sd4_h, sd4_f2)" + (" with F2_SCZ_DRY=1" if sd4_f2.F.DRY else ""),
           dry_run_SCZ=bool(sd4_f2.F.DRY), dry_run_note=(sd4_f2.F.DRY_TAG if sd4_f2.F.DRY else ""),
           keys_note="Pre-assembly build keys 1 to 16; the final numbering is applied at assembly.", n_files=len(files), total_asserts=total, total_check_failures=fails, files=files)
json.dump(out, open(MANIFEST, "w"), indent=1, ensure_ascii=False, default=str)

# discrepancy (d): count of the working definition
d1 = sd4_c.cwfull("mdx23_vs_mdx52"); d2 = sd4_c.cwfull("mdx23_vs_WT"); d3 = sd4_c.cwfull("mdx52_vs_WT")
c1, c2, c3 = sd4_c.cwdef(d1), sd4_c.cwdef(d2), sd4_c.cwdef(d3)
only23 = int((c1 & c2.reindex(d1.index) & ~c3.reindex(d1.index)).sum())
assert only23 == 15, only23

def change(k):
    return {
        1: "None (byte-identical to v3)", 2: "None (byte-identical to v3)", 3: "None (byte-identical to v3)", 4: "None (byte-identical to v3)",
        5: "Title and description rewritten as the animal-level supporting table; column for membership in the 136 added; values unchanged",
        6: "Rebuilt as the primary cell-wise signature (136 genes, title without 'reported as a sensitivity analysis'); columns added for resources, pseudo-bulk, mixed models, leave-one-animal-out, and the two contrasts against wild type; part G adds the animal-level and NEBULA columns, the sheets Summary and Modules per donor",
        7: "Rebuilt on 2026-10-06 for three GWAS (ASD, schizophrenia from the PGC3 European-ancestry file, bipolar disorder from PGC3) with the extended MHC region excluded: one sheet per GWAS with the v3 columns, a sheet of class and depth tests, and the v3 ASD sheet kept as the sensitivity sheet 'ASD, MHC region included' (equal cell by cell)" + (" [DRY RUN: schizophrenia from the multi-ancestry file]" if sd4_f2.F.DRY else ""),
        8: "None (byte-identical to v3)",
        9: "The 8 v3 sheets kept; 2 sheets added (nucleus-level regulon tests; target overlap with the 136); 8 rows added to Test family (nucleus-level regulon test)",
        10: "None (byte-identical to v3)",
        11: "Rebuilt on 2026-10-06 from the v3 workbook: the ASD GWAS row rewritten and rows added for the PGC3 schizophrenia (European ancestry) and bipolar disorder files (figshare file, md5, license, what was used); the other 15 rows are the v3 cells",
        12: "The 11 v3 rows kept; the cell-wise test moved to the top as the primary analysis; 7 rows and a Role column added (the mixed-model row names NEBULA as primary); on 2026-10-06 the MAGMA and scDRS rows rewritten for three GWAS, the MHC exclusion and the three controls of the 136-gene test",
        13: "One row added to the Gene sets sheet on 2026-11-04 (SysNDD Definitive, sensitivity class; sd4_j, R17p); the 11 v3 rows unchanged",
        14: "New: cell-wise tests of all genes in three contrasts, and gene counts per cell type", 15: "New: class-level tests (main, sensitivity settings, animal-level ranking with BH q over 5 classes); README of 2026-10-13 (R6) names the two-sided rank-sum against all expressed genes as the primary test and the expression-matched comparison as the sensitivity check (text in sd4_a.build15)",
        16: "New: overlap of the 136 and the 50 genes with resources, GO tests, STRING edges, and the STRING null; README test rows of 2026-10-13 (R6) label the hypergeometric test against the expressed genes primary and the expression-matched null a sensitivity check (text in sd4_b)"}[k]

L = ["# Supplementary Data, fourth version (build keys 1 to 16)", "",
     f"Folder: `{OUTDIR}/`. Script: `{MAN['script']}` (parts `sd4_common.py`, `sd4_a.py` to `sd4_h.py`). Manifest: `{MANIFEST}`.",
     f"Files: {len(files)}. Value checks against primary tables (asserts): {total:,}. Check failures: {fails}. Every file was re-opened with openpyxl; sheet names and row counts equal the manifest.", "",
     "The build keys are the pre-assembly numbers. Cross-references in new text use figure keys, not Supplementary Data numbers.", "",
     "| File | Sheets (README excluded) | Rows | Checks | Change from v3 |", "|---|---|---|---|---|"]
for e, data, v3 in rows_tbl:
    sh = "; ".join(f"{n} ({r:,})" for n, r in data)
    rows = sum(r for _, r in data)
    chk = f"{int(e['asserts']):,}" + (" (v3 asserts, copied)" if e["key"] in sd4_a.UNCHANGED else "")
    L.append(f"| Supplementary_Data_{e['key']}.xlsx | {len(data)}: {sh} | {rows:,} | {chk} | {change(e['key'])} |")
L += ["", "## Discrepancies and working definitions", "",
      "1. The main table of the STRING null report (`LB2/REPORT.md`, rows N10 to N12 and N22 to N24) holds earlier values computed before the universe was filtered; `LB2/null_summary.tsv` has the redone values. File 16 and the Parameters sheet use `null_summary.tsv`.",
      "2. The regulon target-overlap report (`LC/REPORT.md`) states 31 overlap genes for the 13 candidates; `G11b_overlap_genes_candidates13.tsv` has 30 rows. The sheets use the file.",
      "3. The hypergeometric overlap of the 19 higher genes of the 50-gene set (PB50_Up19) has no row in the earlier `enrichment_hypergeom.tsv`, so it was computed in `build16` from the resource membership tables.",
      f"4. 'Only mdx23 differs from wild type' is not defined in the sources. The working definition is: the gene meets the cell-wise definition in mdx23 vs wild type and does not in mdx52 vs wild type; {only23} of the 136 genes. It is stored in the manifest of file 6 (`definition_note`).",
      "5. Several numbers of the v3 file 6 were re-derived from the cell-wise tables (for example, the statement that the ranking places the lower genes in the top 5% is recomputed: 109 of 113 in the full data). The v3 carried text was not copied where a primary table exists.",
      "6. Median animal variance of the mixed model (mdx23 vs wild type) is 0.0073 over the converged glmer.nb fits and 0.0069 over all 136; the Parameters row uses the converged fits, as the server report does.",
      "7. The v3 statement that 321 candidates pass the two gates is now asserted from the cell-wise table (max(pct.1, pct.2) ≥ 0.10 and |avg_log2FC| ≥ 0.25 gives the 321 rows of the earlier table). The remaining from-manuscript items of the Parameters sheet are listed in its manifest entry.", ""]
if sd4_f2.F.DRY:
    L.insert(1, "")
    L.insert(1, f"**{sd4_f2.F.DRY_TAG}.** Built with F2_SCZ_DRY=1: the schizophrenia values of keys 7, 11 and 12 come from the multi-ancestry primary file. Rebuild without the variable once the European-ancestry run has finished.")
open(REPORT, "w").write("\n".join(L))
print("total asserts", total, "failures", fails)
