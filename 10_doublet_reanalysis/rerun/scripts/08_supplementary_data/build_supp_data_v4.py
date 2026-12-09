"""Driver for the fourth-version Supplementary Data (files 1-16, build keys).
Run: python3.13 build_supp_data_v4.py
     F2_SCZ_DRY=1 python3.13 build_supp_data_v4.py   (layout test before the European schizophrenia run exists; the outputs are marked DRY RUN)
Keys 7 and 11 are rebuilt by sd4_f2 since 2026-10-06 (three GWAS; inputs in Analysis/2026-10-05_scdrs_scz_bd/f2_sources.json),
and the MAGMA and scDRS rows of key 12 come from sd4_f2.row12.
Parts: sd4_common (writer, checks), sd4_a (copies, keys 14 and 15), sd4_b (key 16), sd4_c (keys 6 and 5), sd4_d (key 9), sd4_e (key 12), sd4_f (additions to keys 5, 6 and 16, hooked into sd4_c and sd4_b), sd4_g (second additions to keys 6, 9, 12 and 15, hooked into sd4_c, sd4_d, sd4_e and sd4_a), sd4_i (genetic background sheets added to key 3, 2026-10-15).
Writes candidate/supplementary_data_v4/Supplementary_Data_{1..16}.xlsx, v4/supp_data_manifest_v4.json, v4/report_supp_data_v4.md."""
# --- stage-3 B1 copy (2026-10-22) of Manuscript/Reviews/nc_rebuild_2026-09-28/v4/build_supp_data_v4.py: mouse-dependent inputs from the mirror of $DR_VARIANT (rerun/dr_paths.tsv,
# rerun/lib/drpaths.py guard), counts from the mirror, outputs to candidate/supplementary_data_v4/ (drsupp.py); edits in SUPP_EDITS.tsv ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.dirname(_o.path.abspath(__file__)))
import drsupp; DR, DS = drsupp.setup()
# --- end of preamble ---
import sys, os, json, hashlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sd4_common import *
import sd4_a, sd4_b, sd4_c, sd4_e, sd4_f, sd4_g
import sd4_dr_3, sd4_dr_4, sd4_dr_7, sd4_dr_8, sd4_dr_9, sd4_dr_11_13   # stage-3 B1 and F: parts built from the mirror
import openpyxl
DEFERRED = {}   # key -> reason (none since stage-3 F: key 9 is built by sd4_dr_9)

REPORT = drsupp.REPORT
os.makedirs(OUTDIR, exist_ok=True)

sd4_a.copy_unchanged()          # keys 1, 2, 10 (human data only), byte-identical to v3
sd4_dr_3.build3()               # doublet calls, cell types, genetic background (rerun)
sd4_dr_4.build4()               # cell-type proportions (rerun)
sd4_c.build5()
sd4_c.build6()
sd4_dr_7.build7()               # scDRS (T02 of the rerun)
sd4_dr_8.build8()               # CellChat pathway ranking (M11 of the rerun)
sd4_dr_9.build9()               # regulons (L11, M12a-M12e2 of the rerun; stage-3 F; a failure stops the build)
sd4_dr_11_13.build11()          # datasets and resources (two cells of the rerun)
sd4_e.build12()
sd4_dr_11_13.build13()          # curated gene sets (expressed counts of the rerun)
sd4_a.build14()
sd4_a.build15()
sd4_b.build16()
import sd4_j
sd4_j.add_sysndd()   # 2026-11-04 (R17p): SysNDD Definitive sensitivity class added to key 15 and its row to key 13

sd4_f.annotate(MAN)
sd4_g.annotate(MAN)
import sd4_h
sd4_h.annotate(MAN)
import sd4_dr_r22
sd4_dr_r22.apply(MAN)   # R22 (2026-12-09): changes after the final pre-submission check (each logged in the manifest, r22_patches)
sd4_g.dump_numbers(drsupp.NUMBERS)
MAN["text_rewrites"] = drsupp.text_log()
MAN["deferred"] = DEFERRED
files = sorted(MAN["files"], key=lambda e: e["key"])
assert [e["key"] for e in files] == [k for k in range(1, 17) if k not in DEFERRED], [e["key"] for e in files]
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
    v3 = None   # stage-3 B1: no comparison with the v3 workbooks (different data)
    e["reopened"] = dict(sheets=[n for n, _ in got], rows={n: r for n, r in data})
    e["sha256"] = sha(e["file"])
    rows_tbl.append((e, data, v3))

MAN["script"] = os.path.abspath(__file__)
total = sum(int(e["asserts"]) for e in files)
out = dict(script=MAN["script"], generated_by=f"DR_VARIANT={DR.VARIANT} python3.13 rerun/scripts/08_supplementary_data/build_supp_data_v4.py (stage-3 B1 copy; parts sd4_common, sd4_a, sd4_b, sd4_c, sd4_e, sd4_f, sd4_g, sd4_h and sd4_dr_3, 4, 7, 8, 9, 11_13, 12, 56)",
           dry_run_SCZ=False, dry_run_note="", dr_variant=DR.VARIANT, dr_counts=drsupp.counts(), deferred=DEFERRED, text_rewrites=drsupp.text_log(), text_sites=drsupp.text_sites(),
           keys_note="Pre-assembly build keys 1 to 16; the final numbering is applied at assembly.", n_files=len(files), total_asserts=total, total_check_failures=fails, files=files)
json.dump(out, open(MANIFEST, "w"), indent=1, ensure_ascii=False, default=str)
# stage-3 audit (2026-10-22): no old() mark may reach a workbook, and every count phrase must have a decision (DRTEXT_DECISIONS.tsv)
for e in files:
    _wb = openpyxl.load_workbook(e["file"], read_only=True)
    for _ws in _wb.worksheets:
        for _row in _ws.iter_rows(values_only=True):
            assert not any(isinstance(_v, str) and (drsupp.OPEN in _v or drsupp.CLOSE in _v) for _v in _row), (e["key"], _ws.title, "old() mark left in a cell")
    _wb.close()
_unrev = drsupp.unreviewed()
if _unrev:
    print(f"[drtext] {len(_unrev)} count phrase(s) without a decision in {drsupp.DECISIONS_FILE} (not rewritten; listed in the manifest, text_sites):")
    for _x in _unrev[:40]:
        print(f"  {_x['site']}  {_x['where']}  {_x['context']}")
    if os.environ.get("DRTEXT_ALLOW_UNREVIEWED") != "1":
        raise SystemExit("[drtext] unreviewed count phrases: add a decision (rewrite or keep, with a reason) for each site, or write the text through drsupp.old()")

# discrepancy (d): count of the working definition
d1 = sd4_c.cwfull("mdx23_vs_mdx52"); d2 = sd4_c.cwfull("mdx23_vs_WT"); d3 = sd4_c.cwfull("mdx52_vs_WT")
c1, c2, c3 = sd4_c.cwdef(d1), sd4_c.cwdef(d2), sd4_c.cwdef(d3)
only23 = int((c1 & c2.reindex(d1.index) & ~c3.reindex(d1.index)).sum())   # stage-3 B1: count of the mirror (was asserted as 15)

def change(k):
    return CHANGE_DR.get(k) or {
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

CHANGE_DR = {1: "None (byte-identical to v3; human data)", 2: "None (byte-identical to v3; human data)", 3: "Rebuilt from the doublet rerun: doublet calls, label transfer, relabeling, re-clustered clusters, display clusters and markers, marker detection, genetic background (sd4_dr_3)",
             4: "Rebuilt from the rerun (sd4_dr_4)", 5: "Rebuilt from the rerun; the authors' functional-group column not carried over", 6: "Rebuilt from the rerun (base sheet sd4_dr_56)", 7: "Rebuilt from T02 of the rerun (sd4_dr_7)", 8: "Rebuilt from M11 of the rerun (sd4_dr_8)",
             9: "Rebuilt from the rerun (sd4_dr_9: the eight v3 sheets ported to the mirror, the nucleus-level and target-overlap sheets of sd4_d and the Test family rows of sd4_g.patch9 with the counts of the mirror)", 10: "None (byte-identical to v3; human data)", 11: "2026-10-15 cells with two cells recomputed from the rerun (sd4_dr_11_13)", 12: "Rebuilt from the rerun (sd4_dr_12 rows; sheets AUCell seeds, Earlier 8-animal design, Rerun comparison)",
             13: "v3 cells with the expressed counts recomputed from the rerun", 14: "Rebuilt from the rerun", 15: "Rebuilt from the rerun", 16: "Rebuilt from the rerun"}
L = ["# Supplementary Data, fourth version (build keys 1 to 16), rebuilt from the doublet rerun (stage 3, B1)", "", f"Mirror: {DR.MIRROR} (DR_VARIANT={DR.VARIANT}). Deferred keys: {DEFERRED or 'none'}.", "",
     f"Folder: `{OUTDIR}/`. Script: `{MAN['script']}` (parts `sd4_common.py`, `sd4_a.py` to `sd4_h.py`). Manifest: `{MANIFEST}`.",
     f"Files: {len(files)}. Value checks against primary tables (asserts): {total:,}. Check failures: {fails}. Every file was re-opened with openpyxl; sheet names and row counts equal the manifest.", "",
     "The build keys are the pre-assembly numbers. Cross-references in new text use figure keys, not Supplementary Data numbers.", "",
     "| File | Sheets (README excluded) | Rows | Checks | Change from v3 |", "|---|---|---|---|---|"]
for e, data, v3 in rows_tbl:
    sh = "; ".join(f"{n} ({r:,})" for n, r in data)
    rows = sum(r for _, r in data)
    chk = f"{int(e['asserts'] or 0):,}" + (" (v3 asserts, copied)" if e["key"] in sd4_a.UNCHANGED else "")
    L.append(f"| Supplementary_Data_{e['key']}.xlsx | {len(data)}: {sh} | {rows:,} | {chk} | {change(e['key'])} |")
L += ["", "## Discrepancies and working definitions", "",
      "1. The main table of the STRING null report (`LB2/REPORT.md`, rows N10 to N12 and N22 to N24) holds earlier values computed before the universe was filtered; `LB2/null_summary.tsv` has the redone values. File 16 and the Parameters sheet use `null_summary.tsv`.",
      f"2. Key 9 is built from the tables of the mirror (sd4_dr_9); its counts are asserted against the logs and summaries that the steps wrote (LC/G11a_log.txt, LC/G11b_log.txt, regulon_depth/summary.txt, scenic_power/S3, crossspecies_mgi/summary.txt). The candidate detail file holds {sd4_dr_9.INFO['overlap']['detail_rows']} rows. The LC/REPORT.md of 2026-09 is not used.",
      "3. The hypergeometric overlap of the 19 higher genes of the 50-gene set (PB50_Up19) has no row in the earlier `enrichment_hypergeom.tsv`, so it was computed in `build16` from the resource membership tables.",
      f"4. 'Only mdx23 differs from wild type' is not defined in the sources. The working definition is: the gene meets the cell-wise definition in mdx23 vs wild type and does not in mdx52 vs wild type; {only23} of the 136 genes. It is stored in the manifest of file 6 (`definition_note`).",
      "5. Several numbers of the v3 file 6 were re-derived from the cell-wise tables (for example, the statement that the ranking places the lower genes in the top 5% is recomputed: 109 of 113 in the full data). The v3 carried text was not copied where a primary table exists.",
      "6. Median animal variance of the mixed model (mdx23 vs wild type) is 0.0073 over the converged glmer.nb fits and 0.0069 over all 136; the Parameters row uses the converged fits, as the server report does.",
      "7. The v3 statement that 321 candidates pass the two gates is now asserted from the cell-wise table (max(pct.1, pct.2) ≥ 0.10 and |avg_log2FC| ≥ 0.25 gives the 321 rows of the earlier table). The remaining from-manuscript items of the Parameters sheet are listed in its manifest entry.", ""]
open(REPORT, "w").write("\n".join(L))
print("total asserts", total, "failures", fails)
