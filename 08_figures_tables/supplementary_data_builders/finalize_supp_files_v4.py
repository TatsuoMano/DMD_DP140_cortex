#!/usr/bin/env python3.13
"""Final supplementary files of the fourth version of the manuscript build (2026-09-29).

    python3.13 Reviews/nc_rebuild_2026-09-28/v4/finalize_supp_files_v4.py [--check-only]

The build scripts (v4/build_supp_data_v4.py, v4/build_source_data_v4.py) write the files under build keys: the number of
a Supplementary Data file, the number of a supplementary figure and the panel letters are those used in gen_v4/.
assemble_candidate_v4.py numbers the Supplementary Data files and the supplementary figures by first citation in the main
text (candidate/supp_data_numbering_v4.json, candidate/supp_fig_numbering_v4.json), and v4/relabel_v4.py letters the panels
by first citation (v4/relabel_map_v4.json). This script writes the files under their final labels:

  candidate/supplementary_files_v4/Supplementary_Data_<final>.xlsx   text cells rewritten, numeric cells untouched
  candidate/supplementary_files_v4/Source_Data.xlsx                  sheets renamed and ordered by final figure number;
                                                                     in a re-lettered figure the blocks are placed in the
                                                                     order of the new letters
  candidate/supplementary_files_v4/INDEX.md
  v4/supp_data_manifest_final_v4.json, v4/source_data_manifest_final_v4.json, v4/report_finalize_v4.md

Every written file is read back and compared with the built file cell by cell (numbers and types identical, text equal to
the rewritten text, same number of filled cells). Any difference makes the script exit with status 1.
The built files are left as they are.
"""
import sys
sys.dont_write_bytecode = True
import datetime, hashlib, json, math, os, re, zipfile
import openpyxl
import xlsxwriter

RB = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CAND = os.path.join(RB, "candidate")
SRC_SD = os.path.join(CAND, "supplementary_data_v4")
SRC_SRC = os.path.join(CAND, "source_data_v4", "Source_Data.xlsx")
DST = os.path.join(CAND, "supplementary_files_v4")
J = lambda p: json.load(open(p, encoding="utf8"))
DATAMAP = {int(k): int(v) for k, v in J(os.path.join(CAND, "supp_data_numbering_v4.json"))["map"].items()}
FIGMAP = {int(k): int(v) for k, v in J(os.path.join(CAND, "supp_fig_numbering_v4.json"))["map"].items()}
_AP = os.path.join(RB, "v4", "relabel_map_v4_applied.json")
LET = J(_AP if os.path.exists(_AP) else os.path.join(RB, "v4", "relabel_map_v4.json"))["map"]   # {"S10": {"C": "B", ...}}: build letter -> final letter
FAIL = []


def fail(msg):
    FAIL.append(msg)
    print("FAIL", msg, flush=True)


def new_fig(supp, num, letter=""):
    """(is supplementary, build number, build letter) -> (final number, final letter)."""
    key = ("S" if supp else "") + str(num)
    n2 = FIGMAP.get(int(num), int(num)) if supp else int(num)
    l2 = LET.get(key, {}).get(letter, letter) if letter else ""
    return n2, l2


# "Figure S10C", "Figure 3B", "Supplementary Fig. 10C", "Fig. 3B", "Supplementary Figure 10", and the items of a list
# after "Figures" ("Figures 1, S1, S2, and S7").
HEAD = re.compile(r"(?P<pre>Supplementary Fig(?:ure|\.)s? |(?<![A-Za-z])Fig(?:ure|\.)s? )(?P<s>S?)(?P<n>\d+)(?P<l>[A-H])?(?![A-Za-z0-9])")
ITEM = re.compile(r"(?P<sep>, and |, | and | to |–)(?P<s>S?)(?P<n>\d+)(?P<l>[A-H])?(?![A-Za-z0-9])")
DATA = re.compile(r"Supplementary Data (\d+)")
DATAF = re.compile(r"Supplementary_Data_(\d+)\.xlsx")


# R12 (2026-10-14): wording of the third-version builders corrected in the final files. The 16-type annotation of FCtx1 and
# FCtx2 was made in this study (030_SR_annotation.Rmd), not by the source study (code release tracing, 2026-10-14).
WORDING = [("final annotation of the source study", "final annotation of this study"),
           ("Final annotation of the source study", "Final annotation of this study"),
           # R13 (2026-10-14): the window call queried samtools regions chrX:32155365-32155474 and chrX:31266800-31266970, which
           # are 1-based inclusive (090_create_CB_filtered_DMD.sh); the third-version text had read them as 0-based starts
           ("chrX:32,155,366–32,155,474 (109 bp)", "chrX:32,155,365–32,155,474 (110 bp)"),
           ("chrX:31,266,801–31,266,970 (170 bp)", "chrX:31,266,800–31,266,970 (171 bp)"),
           ("DP140 chrX:32,155,366–32,155,474", "DP140 chrX:32,155,365–32,155,474"),
           ("DP71 chrX:31,266,801–31,266,970", "DP71 chrX:31,266,800–31,266,970"),
           # R13: the window call and the per-barcode BAMs were made by this study's window-call pipeline (ncnp-linux, 2023:
           # 060_mapping.sh, 070_split_bam_single_cell.ipynb, 090_create_CB_filtered_DMD.sh), not by the source study
           ("re-derivation on the per-barcode BAMs of the source study", "re-derivation on the per-barcode BAMs of this study's window-call pipeline"),
           ("Published PacBio window call of the source study:", "Published PacBio window call of this study's window-call pipeline:"),
           ("called here but not in the source study", "called here but not in the published window call"),
           # R16 (2026-10-15): the organoid DP140 tag was also made by this study's pipeline (organoid_longread/090_create_CB_filtered.sh,
           # samtools region chrX:32155365-32155474 on the per-cell BAMs, barcodes assigned with scISOrSeqR), not by the source study
           ("DP140 status is the long-read isoform tag of the source study (scISOrSeqR), not the junction rule applied to the adult cortex libraries.",
            "DP140 status is the first-exon window call of this study (long reads assigned to barcodes with scISOrSeqR; a cell is DP140-positive when any alignment overlaps chrX:32,155,365–32,155,474), not the junction rule applied to the adult cortex libraries."),
           # R16c (2026-10-15, audit verification F3): main-figure labels carried over from the third version, where the cell-wise
           # results were Figure 3. Main figures are not remapped, so these cells pointed to the sub-cluster panels. Whole-cell strings
           # in build keys (supplementary letters are remapped afterwards). Checked against the current Figure 3 and Figure 4 legends.
           ("Figure 3B, Figure 3C, Figure S10B, Figure S10C, Figure S10D, Figure S10E", "Figure 4A, Figure 4B, Figure S10B, Figure S10C, Figure S10D, Figure S10E"),
           ("Figure 3E, Figure S10F", "Figure 4D, Figure 4E, Figure S10F"),
           ("Figure 3B, Figure S10D, Figure S19A", "Figure 4A, Figure S10D, Figure S19A"),
           ("the threshold used for the sub-clusters of Figure 4A.", "the threshold used for the sub-clusters of Figure 3C."),
           # R16c (audit F1): the archived-call panel map omitted Supplementary Fig. 14A and 14B (build key S22), which use the
           # published FCtx1 PacBio calls, and the strict-call row claimed every result although the HTR2C enrichment tests
           # (Figure S5B, S5C) and S22A/B use the archived calls
           ("Figure S1C, Figure S3B, Figure S3C, Figure S3D, Figure S5B, Figure S5C, the recovery rows of Figure S2C, and Figure S2B",
            "Figure S1C, Figure S3B, Figure S3C, Figure S3D, Figure S5B, Figure S5C, Figure S22A, Figure S22B, the recovery rows of Figure S2C, and Figure S2B"),
           ("Every rate, odds ratio, and test reported as a result of this work, including", "Every other rate, odds ratio, and test reported as a result of this work, including"),

           # R26 (2026-12-10): one name for the FCtx1 PacBio Dp140 call set of this study (2023 window-call pipeline: 060_mapping.sh,
           # 070_split_bam_single_cell.ipynb, 090_create_CB_filtered_DMD.sh): "the window call"; the 2026 re-run of that pipeline is
           # "the re-run of the window call". "Published" and "archived" read as the source study's calls. Specific phrases first;
           # the R13 outputs above are the inputs here.
           # Supplementary Data (build key 10, final 1)
           ("Archived if the inputs are the published per-isoform barcode lists or the frozen table of the published calls, or if the panel splits the data by the published PacBio call (",
            "Window if the inputs are the per-isoform barcode lists of the window call or the frozen table built from them, or if the panel splits the data by the PacBio Dp140 window call ("),
           ("Of these, in the published set (n)", "Of these, in the window call (n)"),
           ("Published set (n)", "Window call (n)"),
           ("Nuclei also in the published per-isoform barcode list, where computed (for the DP427 junction rows, the published DP427 region-proxy list).",
            "Nuclei also in the window call, where computed (for the DP427 junction rows, the DP427 region-proxy list of the window call)."),
           ("Size of the published barcode list (for Ex_Neuron_L56, its members in that cell type; for the DP427 junction rows, the published DP427 region-proxy list).",
            "Size of the window-call list (for Ex_Neuron_L56, its members in that cell type; for the DP427 junction rows, the DP427 region-proxy list of the window call)."),
           ("The remaining difference from the 191 published calls came from reprocessing.", "The remaining difference from the 191 window calls came from reprocessing."),
           ("Each of the eight published DP71 nuclei of FCtx1 not recovered", "Each of the eight DP71 nuclei of the FCtx1 window call not recovered"),
           ("No filter reproduced the published DP140-positive and DP71-positive sets exactly. The counts under the all-alignment and primary-plus-supplementary rules come from the re-derivation on the per-barcode BAMs of this study's window-call pipeline;",
            "No filter reproduced the DP140-positive and DP71-positive sets of the window call exactly. The counts under the all-alignment and primary-plus-supplementary rules come from a 2026 re-run of the window call on its per-barcode BAMs;"),
           ("the panel splits that coverage by the published PacBio DP140 call (column DP140 call (published PacBio) of its Source Data)",
            "the panel splits that coverage by the PacBio DP140 window call (column DP140 call (PacBio window call) of its Source Data)"),
           ("The DP427 counts of the archived and window rules", "The DP427 counts of the window call and of its re-run"),
           ("Published PacBio window call of this study's window-call pipeline:", "Window call of this study (PacBio, 2023, kept unchanged):"),
           ("Archived (published barcode lists)", "Window call (barcode lists)"),
           ("Archived: published window call (drawn in", "Window call (drawn in"),
           ("Archived: published window call", "Window call (2023, used in the panels)"),
           ("called here but not in the published window call", "called here but not in the window call"),
           ("Published call not recovered by the strict PacBio call", "Window call not recovered by the strict PacBio call"),
           ("Window test re-derived from the per-barcode BAMs, all alignments counted", "Window call re-run on the per-barcode BAMs (2026), all alignments counted"),
           # Supplementary Data (build key 1, final 2)
           ("among the nuclei on the source study's published DMD-positive list", "among the DMD-positive nuclei of this study's PacBio window call"),
           ("PacBio, published calls: the source study's DP140+ barcode list (191 FCtx1 nuclei).", "PacBio, window calls: the DP140+ nuclei of this study's window call (191 FCtx1 nuclei)."),
           ("Nuclei on the published DMD-positive list (n)", "DMD-positive nuclei of the window call (n)"),
           ("Nuclei of the layer class on the source study's DMD-positive barcode list (window rule: any coverage of the DMD locus)",
            "Nuclei of the layer class on the DMD-positive list of this study's window call (any coverage of the DMD locus)"),
           ("the FCtx1 PacBio published-call rows", "the FCtx1 PacBio window-call rows"),
           ("the nuclei on the published DMD-positive list", "the DMD-positive nuclei of the window call"),
           ("(published PacBio calls of FCtx1;", "(PacBio window calls of FCtx1;"),
           ("on the published PacBio calls of FCtx1", "on the PacBio window calls of FCtx1"),
           # Supplementary Data (build key 12, final 14)
           ("on the published FCtx1 PacBio calls", "on the FCtx1 PacBio window calls"),
           # Source Data (Contents and the sheets of Supplementary Figs. 1, 2, 3, 5 and 14)
           ("(published PacBio window calls)", "(PacBio window calls)"),
           ("for each diagnostic call of the published PacBio analysis", "for each diagnostic call of the PacBio window calls"),
           ("Recovery of the published PacBio DP140+ barcode list by donor and platform", "Recovery of the DP140+ nuclei of the PacBio window call by donor and platform"),
           ("from the published window calls", "from the window calls"),
           ("split by the published PacBio DP140 call", "split by the PacBio DP140 window call"),
           ("DP140 call (published PacBio)", "DP140 call (PacBio window call)"),
           ("published DP140+ list (nuclei)", "window-call DP140+ (nuclei)"),
           ("published nuclei recovered", "window-call nuclei recovered"),
           ("re-called nuclei not on the published list", "re-called nuclei not in the window call"),
           ("(FCtx1, published PacBio calls;", "(FCtx1, PacBio window calls;"),
           # both (Supplementary Data 2 and Source Data): the generic forms last
           ("PacBio, published calls", "PacBio, window calls"),
           ("Archived", "Window"),
           # R26c (2026-12-10, verification of R26): the 2026 re-run rows named consistently, one qualifier for the 2023 call, the
           # remapped first-exon window set distinguished from the window call, and the Supplementary Fig. 2b wording
           ("Window test re-derived, all alignments counted", "Window call re-run on the per-barcode BAMs (2026), all alignments counted"),
           ("Window test re-derived, primary and supplementary alignments", "Window call re-run on the per-barcode BAMs (2026), primary and supplementary alignments"),
           ("Window test re-derived, primary alignments only", "Window call recomputed from the per-barcode calls (2026), primary alignments only"),
           ("Window call (2023, used in the panels)", "Window call (2023, kept unchanged)"),
           ("and the junction set was contained in the window set.", "and the junction set was contained in the first-exon window set of the remapped reads."),
           ("Window call not recovered by the strict PacBio call", "Window-call nuclei not recovered by the strict PacBio call"),
           ("for each diagnostic call of the PacBio window calls", "for each isoform category of the PacBio window call"),
          ]


DPRE = re.compile(r"\bDP(140|71|427|260|40)\b")   # R17p (2026-11-04, author decision): isoform names Dp140/Dp71/Dp427/Dp260/Dp40 in display text; identifiers such as DMD_DP140_cortex or n_DP140 have no word boundary there and are left


# R22 (2026-12-09, final pre-submission check: R-L4-14, R-L2-68, R-L6-18, R-L7-32, R-L2-83, R-L4-21): presentation of the final
# files, applied after the relabeling. Figure references in the article's form ("Supplementary Fig. 3d", "Fig. 2f", lower-case panel
# letters, also in the block titles and the Contents), en dashes in two-person test names and two-entity compounds, American spelling.
PRES_DASH = re.compile(r"\b(Cochran-Mantel-Haenszel|Benjamini-Hochberg|Mann-Whitney|Kruskal-Wallis|Cochran-Armitage|Mantel-Haenszel|Kamada-Kawai|"
                       r"[Ll]igand-receptor|[Tt]eneurin-latrophilin|[Pp]rotein-protein)\b")
PRES_BRIT = [(re.compile(r"\b([Cc])olour(ed|s|ing)?\b"), lambda m: m.group(1) + "olor" + (m.group(2) or "")),
             (re.compile(r"\b([Gg])rey\b"), lambda m: m.group(1) + "ray"),
             (re.compile(r"\b([Pp])(re|ost)-synaptic\b"), lambda m: m.group(1) + m.group(2) + "synaptic")]   # R-L7-30, R-L2-46: one spelling

PRES_SFIG = re.compile(r"(?<![A-Za-z])(?:Supplementary Figure |Figure S)(\d+)([A-H])?(?![A-Za-z0-9])")
PRES_FIG = re.compile(r"(?<![A-Za-z])Figure (\d+)([A-H])?(?![A-Za-z0-9])")
PRES_LET = re.compile(r"((?:Supplementary )?Fig\. \d+)([A-H])(?![A-Za-z0-9])")
PRES_PANEL = re.compile(r"\b([Pp]anels?) ([A-H])\b")
PRES_LEFT = re.compile(r"(?<![A-Za-z])Figures? S?\d|Fig\. \d+[A-H](?![A-Za-z0-9])")


def present(text, strict=True):
    if not isinstance(text, str):
        return text
    t = PRES_DASH.sub(lambda m: m.group(1).replace("-", "\u2013"), text)
    for rx, f in PRES_BRIT:
        t = rx.sub(f, t)
    t = PRES_SFIG.sub(lambda m: f"Supplementary Fig. {m.group(1)}{(m.group(2) or '').lower()}", t)
    t = PRES_FIG.sub(lambda m: f"Fig. {m.group(1)}{(m.group(2) or '').lower()}", t)
    t = PRES_LET.sub(lambda m: m.group(1) + m.group(2).lower(), t)
    t = PRES_PANEL.sub(lambda m: f"{m.group(1)} {m.group(2).lower()}", t)
    if strict and PRES_LEFT.search(t):
        fail(f"presentation: figure reference left in the build form: {t[:120]!r}")
    return t


def remap(text, strict=True):
    """Relabel (numbers, letters, Supplementary Data, isoform spelling), then the R22 presentation of the final files.
    strict: a figure reference left in the build form fails the run (workbook cells); the manifests, which also log old texts, are not checked."""
    return present(relabel(text), strict)


def relabel(text):
    """Rewrite figure numbers, panel letters, Supplementary Data numbers and the isoform spelling in one pass (no chained replacement)."""
    if isinstance(text, str):
        for a_, b_ in WORDING:
            text = text.replace(a_, b_)
        text = DPRE.sub(r"Dp\1", text)
    if not isinstance(text, str) or ("Fig" not in text and "Supplementary" not in text):
        return text
    out, i = [], 0
    while True:
        m = HEAD.search(text, i)
        if not m:
            out.append(text[i:])
            break
        out.append(text[i:m.start()])
        supp_word = m.group("pre").startswith("Supplementary")
        supp = supp_word or m.group("s") == "S"
        n2, l2 = new_fig(supp, m.group("n"), m.group("l") or "")
        out.append(m.group("pre") + m.group("s") + str(n2) + l2)
        i = m.end()
        plural = m.group("pre").rstrip().endswith("s")
        while plural:
            k = ITEM.match(text, i)
            if not k:
                break
            s2 = supp_word or k.group("s") == "S"
            n3, l3 = new_fig(s2, k.group("n"), k.group("l") or "")
            out.append(k.group("sep") + k.group("s") + str(n3) + l3)
            i = k.end()
    t = "".join(out)
    t = DATA.sub(lambda m: f"Supplementary Data {DATAMAP.get(int(m.group(1)), int(m.group(1)))}", t)
    t = DATAF.sub(lambda m: f"Supplementary_Data_{DATAMAP.get(int(m.group(1)), int(m.group(1)))}.xlsx", t)
    return t


def remap_obj(o):
    if isinstance(o, str):
        return remap(o, strict=False)
    if isinstance(o, list):
        return [remap_obj(x) for x in o]
    if isinstance(o, dict):
        return {k: remap_obj(v) for k, v in o.items()}
    return o


def same(a, b):
    if type(a) is not type(b):
        if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool) and not isinstance(b, bool):
            return float(a) == float(b) and (isinstance(a, float) == isinstance(b, float) or float(a).is_integer())
        return False
    if isinstance(a, float) and math.isnan(a):
        return math.isnan(b)
    return a == b


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


# ------------------------------------------------------------------------------------------------ Supplementary Data
def supp_data(report):
    assert sorted(DATAMAP) == list(range(1, len(DATAMAP) + 1)) and sorted(DATAMAP.values()) == list(range(1, len(DATAMAP) + 1)), DATAMAP
    built = sorted(int(re.fullmatch(r"Supplementary_Data_(\d+)\.xlsx", f).group(1)) for f in os.listdir(SRC_SD) if re.fullmatch(r"Supplementary_Data_\d+\.xlsx", f))
    if built != sorted(DATAMAP):
        fail(f"built Supplementary Data keys {built} differ from the keys cited in the text {sorted(DATAMAP)}")
    index = []
    for key in sorted(DATAMAP, key=lambda k: DATAMAP[k]):
        src = os.path.join(SRC_SD, f"Supplementary_Data_{key}.xlsx")
        if not os.path.exists(src):
            continue
        wb = openpyxl.load_workbook(src)
        changes, title = [], ""
        for ws in wb.worksheets:   # R17p: sheet names carry the isoform spelling too (SD key 10: 'DP71 by layer')
            if DPRE.search(ws.title):
                changes.append((ws.title, "<sheet name>", ws.title, DPRE.sub(r"Dp\1", ws.title)))
                new_title = DPRE.sub(r"Dp\1", ws.title)
                ws.title = "_renaming_"      # openpyxl compares titles case-insensitively and would append '1'
                ws.title = new_title
        for ws in wb.worksheets:
            for row in ws.iter_rows():
                for c in row:
                    if isinstance(c.value, str):
                        v = remap(c.value)
                        if v != c.value:
                            changes.append((ws.title, c.coordinate, c.value, v))
                            c.value = v
        for row in wb["README"].iter_rows(values_only=True):
            cells = [x for x in row if isinstance(x, str) and x != ""]
            if cells and cells[0].strip().lower() == "title" and len(cells) > 1 and not title:
                title = cells[-1]
        out = os.path.join(DST, f"Supplementary_Data_{DATAMAP[key]}.xlsx")
        wb.save(out)
        sheets = [ws.title for ws in wb.worksheets if ws.title != "README"]
        wb.close()
        # read back
        a = openpyxl.load_workbook(src, read_only=True)
        b = openpyxl.load_workbook(out, read_only=True)
        n_num = n_str = 0
        if [DPRE.sub(r"Dp\1", w.title) for w in a.worksheets] != [w.title for w in b.worksheets]:
            fail(f"{os.path.basename(out)}: sheet names differ after writing")
        for wa, wb_ in zip(a.worksheets, b.worksheets):
            ra, rb = list(wa.iter_rows(values_only=True)), list(wb_.iter_rows(values_only=True))
            strip = lambda rows: [tuple(r) for r in rows]
            ra, rb = strip(ra), strip(rb)
            while ra and all(x is None for x in ra[-1]):
                ra.pop()
            while rb and all(x is None for x in rb[-1]):
                rb.pop()
            if len(ra) != len(rb):
                fail(f"{os.path.basename(out)} [{wa.title}]: {len(ra)} rows built, {len(rb)} rows written")
                continue
            for i, (x, y) in enumerate(zip(ra, rb)):
                w = max(len(x), len(y))
                x, y = tuple(x) + (None,) * (w - len(x)), tuple(y) + (None,) * (w - len(y))
                for j in range(w):
                    if isinstance(x[j], str) and x[j] == "":
                        if y[j] not in (None, ""):
                            fail(f"{os.path.basename(out)} [{wa.title}] r{i + 1} c{j + 1}: empty text became {y[j]!r}")
                    elif isinstance(x[j], str):
                        n_str += 1
                        if y[j] != remap(x[j]):
                            fail(f"{os.path.basename(out)} [{wa.title}] r{i + 1} c{j + 1}: text differs")
                    elif x[j] is not None:
                        n_num += 1
                        if not same(x[j], y[j]):
                            fail(f"{os.path.basename(out)} [{wa.title}] r{i + 1} c{j + 1}: {x[j]!r} -> {y[j]!r}")
                    elif y[j] is not None:
                        fail(f"{os.path.basename(out)} [{wa.title}] r{i + 1} c{j + 1}: empty cell became {y[j]!r}")
        a.close(); b.close()
        index.append(dict(final=DATAMAP[key], key=key, title=title, sheets=sheets, numeric_cells=n_num, text_cells=n_str,
                          text_cells_rewritten=len(changes), sha256=sha(out)))
        report.append(f"| Supplementary_Data_{DATAMAP[key]}.xlsx | {key} | {len(sheets)} | {n_num:,} | {n_str:,} | {len(changes)} |")
        for sh, co, old, new in changes:
            d = [(m.group(0)) for m in re.finditer(r"(?:Supplementary Data \d+|Supplementary_Data_\d+\.xlsx|(?:Supplementary )?Fig(?:ure|\.)s? S?\d+[A-H]?(?:(?:, and |, | and | to |–)S?\d+[A-H]?)*)", old)]
            d2 = [(m.group(0)) for m in re.finditer(r"(?:Supplementary Data \d+|Supplementary_Data_\d+\.xlsx|(?:Supplementary )?Fig(?:ure|\.)s? S?\d+[A-H]?(?:(?:, and |, | and | to |–)S?\d+[A-H]?)*)", new)]
            CH.append((f"Supplementary_Data_{DATAMAP[key]}.xlsx", sh, co, "; ".join(f"{x} -> {y}" for x, y in zip(d, d2) if x != y)))
        print(f"Supplementary_Data_{DATAMAP[key]}.xlsx <- key {key:2d} | {len(sheets)} data sheets | {n_num:,} numeric, {n_str:,} text cells | rewritten {len(changes)} | {title[:60]}", flush=True)
    return index


CH = []


# ------------------------------------------------------------------------------------------------------- Source Data
def sheet_xml_cols(path):
    """{sheet name: [(min, max, width)]} from the <cols> element of every sheet (1-based columns)."""
    z = zipfile.ZipFile(path)
    wbx = z.read("xl/workbook.xml").decode("utf8")
    rel = z.read("xl/_rels/workbook.xml.rels").decode("utf8")
    target = {}
    for m in re.finditer(r"<Relationship\b[^>]*>", rel):
        t = m.group(0)
        i, g = re.search(r'Id="([^"]+)"', t), re.search(r'Target="([^"]+)"', t)
        if i and g:
            target[i.group(1)] = g.group(1)
    out = {}
    for m in re.finditer(r"<sheet\b[^>]*>", wbx):
        t = m.group(0)
        name = re.search(r'name="([^"]+)"', t).group(1).replace("&amp;", "&")
        rid = re.search(r'r:id="([^"]+)"', t).group(1)
        p = target[rid]
        p = p.lstrip("/") if p.startswith("/") else "xl/" + p
        with z.open(p) as f:
            head = f.read(200000).decode("utf8", errors="ignore")
        cols = []
        k = re.search(r"<cols>(.*?)</cols>", head, re.S)
        if k:
            for c in re.finditer(r"<col\b[^>]*>", k.group(1)):
                a = dict(re.findall(r'(\w+)="([^"]*)"', c.group(0)))
                cols.append((int(a["min"]), int(a["max"]), float(a["width"])))
        out[name] = cols
    return out


TITLE = re.compile(r"^(Supplementary )?Fig\. (\d+)([A-Ha-h])?( \(continued\))?\.")   # R22: the written titles carry lower-case letters


def sheet_key(name):
    m = re.fullmatch(r"(Supplementary )?Fig\. (\d+)", name)
    return (bool(m.group(1)), int(m.group(2))) if m else None


def final_sheet_name(name):
    k = sheet_key(name)
    if k is None:
        return name
    return ("Supplementary " if k[0] else "") + f"Fig. {new_fig(k[0], k[1])[0]}"


def cell_tuple(c):
    v = c.value
    if v is None:
        return None
    nf = c.number_format if getattr(c, "has_style", True) else "General"
    bold = bool(c.font and c.font.b) if getattr(c, "has_style", True) else False
    return (v, nf, bold)


class Writer:
    def __init__(self, path):
        self.wb = xlsxwriter.Workbook(path, {"constant_memory": True, "strings_to_numbers": False, "strings_to_formulas": False,
                                             "strings_to_urls": False, "nan_inf_to_errors": False})
        self.wb.set_properties({"title": "Source Data", "author": "DMD-research", "created": datetime.datetime(2026, 9, 29, 0, 0, 0)})
        self.F = {}

    def fmt(self, nf, bold):
        key = (nf or "General", bool(bold))
        if key not in self.F:
            d = {}
            if key[0] != "General":
                d["num_format"] = key[0]
            if key[1]:
                d["bold"] = True
            self.F[key] = self.wb.add_format(d) if d else None
        return self.F[key]

    def put(self, ws, r, c, cell):
        v, nf, bold = cell
        f = self.fmt(nf, bold)
        if isinstance(v, bool):
            ws.write_boolean(r, c, v, f)
        elif isinstance(v, (int, float)):
            ws.write_number(r, c, v, f)
        elif isinstance(v, str):
            ws.write_string(r, c, v, f)
        elif isinstance(v, (datetime.datetime, datetime.date)):
            ws.write_datetime(r, c, v, f)
        else:
            raise TypeError((r, c, type(v)))


def colmap_for(name, row0, ncols):
    """Column map (old 0-based -> new 0-based) of a sheet whose panels are re-lettered; identity otherwise."""
    k = sheet_key(name)
    key = ("S" if k[0] else "") + str(k[1])
    starts = [j for j, c in enumerate(row0) if c is not None and isinstance(c[0], str) and c[0] != ""]
    for j in starts:
        if not TITLE.match(row0[j][0]):
            fail(f"[{name}] row 1, column {j + 1}: not a block title: {row0[j][0][:60]!r}")
    mp = LET.get(key)
    ident = {j: j for j in range(ncols)}
    if not mp or all(a == b for a, b in mp.items()):
        return ident, []
    blocks = []
    for i, s in enumerate(starts):
        e = (starts[i + 1] - 2) if i + 1 < len(starts) else ncols - 1
        m = TITLE.match(row0[s][0])
        blocks.append(dict(start=s, end=e, old=(m.group(3) or "").upper(), new=mp.get((m.group(3) or "").upper(), (m.group(3) or "").upper()), idx=i))
    order = sorted(blocks, key=lambda b: (b["new"], b["idx"]))
    cm, col = {}, 0
    for b in order:
        for j in range(b["start"], b["end"] + 1):
            cm[j] = col + (j - b["start"])
        b["new_start"] = col
        col += b["end"] - b["start"] + 2
    return cm, order


def _lowl(t):
    """(number, letter) with the letter in lower case (R22)."""
    return (t[0], t[1].lower() if len(t[1]) == 1 else t[1])


def source_data(report):
    widths = sheet_xml_cols(SRC_SRC)
    src = openpyxl.load_workbook(SRC_SRC, read_only=True)
    names = [ws.title for ws in src.worksheets]
    figs = [n for n in names if sheet_key(n) is not None]
    other = [n for n in names if sheet_key(n) is None]
    assert other == ["Contents"], other
    built_supp = sorted(sheet_key(n)[1] for n in figs if sheet_key(n)[0])
    if built_supp != sorted(FIGMAP):
        fail(f"Source Data has supplementary sheets {built_supp}; the text cites {sorted(FIGMAP)}")
    final_order = sorted(figs, key=lambda n: (sheet_key(n)[0], new_fig(sheet_key(n)[0], sheet_key(n)[1])[0]))
    out = os.path.join(DST, "Source_Data.xlsx")
    W = Writer(out)
    plan = {}
    # Contents first
    ws_c = src["Contents"]
    rows = [[cell_tuple(c) for c in row] for row in ws_c.iter_rows()]
    head, body = rows[:2], [r for r in rows[2:] if any(x is not None for x in r)]
    def crow(r):
        fig = r[0][0]
        k = sheet_key(fig)
        letter = r[1][0] if r[1] is not None else ""
        n2, l2 = new_fig(k[0], k[1], letter)
        r2 = list(r)
        r2[0] = (final_sheet_name(fig), r[0][1], r[0][2])
        if r[1] is not None:
            r2[1] = (l2.lower() if len(l2) == 1 else l2, r[1][1], r[1][2])   # R22: lower-case panel letters (R-L6-18)
        r2 = [None if x is None else ((remap(x[0]), x[1], x[2]) if isinstance(x[0], str) and i >= 2 else x) for i, x in enumerate(r2)]
        return (k[0], n2, l2), r2
    new_body = sorted((crow(r) for r in body), key=lambda t: t[0])
    wsn = W.wb.add_worksheet("Contents")
    for a, b, w in widths.get("Contents", []):
        wsn.set_column(a - 1, b - 1, w)
    contents_written = []
    for i, r in enumerate(head + [r for _, r in new_body]):
        r = [None if x is None else ((remap(x[0]), x[1], x[2]) if isinstance(x[0], str) else x) for x in r] if i < 2 else r
        contents_written.append(r)
        for j, x in enumerate(r):
            if x is not None:
                W.put(wsn, i, j, x)
    contents_src = dict(head=head, body=body)
    stats = {}
    for name in final_order:
        ws = src[name]
        fname = final_sheet_name(name)
        k = sheet_key(name)
        key = ("S" if k[0] else "") + str(k[1])
        relettered = key in LET and any(a != b for a, b in LET[key].items())
        wsn = W.wb.add_worksheet(fname)
        n_num = n_str = n_changed = 0
        if relettered:
            rows = [[cell_tuple(c) for c in row] for row in ws.iter_rows()]
            ncols = max(len(r) for r in rows)
            rows = [r + [None] * (ncols - len(r)) for r in rows]
            used = [any(r[j] is not None for r in rows) for j in range(ncols)]
            while ncols and not used[ncols - 1]:
                ncols -= 1
            cm, order = colmap_for(name, rows[0], ncols)
            for b in order:
                if b["start"] > 0 and used[b["start"] - 1]:
                    fail(f"[{name}] the column before the block at column {b['start'] + 1} is not empty")
            wcol = {}
            for a, b, w in widths.get(name, []):
                for j in range(a - 1, min(b, ncols + 1)):
                    wcol[j] = w
            for j, w in wcol.items():
                if j in cm:
                    wsn.set_column(cm[j], cm[j], w)
            for i, r in enumerate(rows):
                for j in sorted(range(ncols), key=lambda j: cm.get(j, 10 ** 6)):
                    x = r[j]
                    if x is None:
                        continue
                    v = x[0]
                    if isinstance(v, str):
                        n_str += 1
                        v2 = remap(v)
                        n_changed += v2 != v
                        x = (v2, x[1], x[2])
                    else:
                        n_num += 1
                    W.put(wsn, i, cm[j], x)
            plan[name] = dict(final=fname, colmap=cm, blocks=[dict(old=b["old"], new=b["new"], built_column=b["start"] + 1, final_column=b["new_start"] + 1, width=b["end"] - b["start"] + 1) for b in order])
        else:
            for a, b, w in widths.get(name, []):
                wsn.set_column(a - 1, b - 1, w)
            for i, row in enumerate(ws.iter_rows()):
                for j, c in enumerate(row):
                    if c.value is None:
                        continue
                    x = cell_tuple(c)
                    if i == 0 and isinstance(x[0], str) and not TITLE.match(x[0]):
                        fail(f"[{name}] row 1, column {j + 1}: not a block title: {x[0][:60]!r}")
                    if isinstance(x[0], str):
                        n_str += 1
                        v2 = remap(x[0])
                        n_changed += v2 != x[0]
                        x = (v2, x[1], x[2])
                    else:
                        n_num += 1
                    W.put(wsn, i, j, x)
            plan[name] = dict(final=fname, colmap=None, blocks=[])
        stats[name] = [n_num, n_str, n_changed]
        print(f"Source Data [{name}] -> [{fname}] | {n_num:,} numeric, {n_str:,} text cells | text rewritten {n_changed}" + (" | blocks re-ordered" if relettered else ""), flush=True)
    W.wb.close()
    src.close()
    # ---- read back and compare
    a = openpyxl.load_workbook(SRC_SRC, read_only=True)
    b = openpyxl.load_workbook(out, read_only=True)
    want = ["Contents"] + [final_sheet_name(n) for n in final_order]
    if [w.title for w in b.worksheets] != want:
        fail("Source Data: sheet order differs from the final figure order")
    total = 0
    for name in final_order:
        wa, wb_ = a[name], b[plan[name]["final"]]
        cm = plan[name]["colmap"]
        n = 0
        if cm is None:
            ita, itb = wa.iter_rows(values_only=True), wb_.iter_rows(values_only=True)
            i = 0
            while True:
                x, y = next(ita, None), next(itb, None)
                if x is None and y is None:
                    break
                x, y = x or (), y or ()
                w = max(len(x), len(y))
                x, y = tuple(x) + (None,) * (w - len(x)), tuple(y) + (None,) * (w - len(y))
                for j in range(w):
                    if x[j] is None and y[j] is None:
                        continue
                    n += 1
                    ok = (y[j] == remap(x[j])) if isinstance(x[j], str) else same(x[j], y[j])
                    if not ok:
                        fail(f"Source Data [{name}] r{i + 1} c{j + 1}: {str(x[j])[:40]!r} -> {str(y[j])[:40]!r}")
                i += 1
        else:
            ra = [tuple(r) for r in wa.iter_rows(values_only=True)]
            rb = [tuple(r) for r in wb_.iter_rows(values_only=True)]
            filled_b = sum(1 for r in rb for v in r if v is not None)
            for i, x in enumerate(ra):
                for j, v in enumerate(x):
                    if v is None:
                        continue
                    n += 1
                    y = rb[i][cm[j]] if i < len(rb) and cm[j] < len(rb[i]) else None
                    ok = (y == remap(v)) if isinstance(v, str) else same(v, y)
                    if not ok:
                        fail(f"Source Data [{name}] r{i + 1} c{j + 1} -> c{cm[j] + 1}: {str(v)[:40]!r} -> {str(y)[:40]!r}")
            if filled_b != n:
                fail(f"Source Data [{name}]: {n} filled cells built, {filled_b} written")
            # the titles of the written sheet are in panel order
            t = [v for v in rb[0] if isinstance(v, str)]
            letters = [(TITLE.match(v).group(3) or "").upper() for v in t]
            if letters != sorted(letters):
                fail(f"Source Data [{name}]: written blocks are not in panel order: {letters}")
        if n != sum(stats[name][:2]):
            fail(f"Source Data [{name}]: {sum(stats[name][:2])} cells written, {n} compared")
        total += n
        report.append(f"| {plan[name]['final']} | {name} | {stats[name][0]:,} | {stats[name][1]:,} | {stats[name][2]} | " +
                      (", ".join(f"{x['old']}→{x['new']}" for x in plan[name]["blocks"] if x["old"] != x["new"]) or "") + " |")
    # contents
    rb = [tuple(r) for r in b["Contents"].iter_rows(values_only=True)]
    rb = [r for r in rb if any(v is not None for v in r)]
    if len(rb) != len(contents_written):
        fail(f"Contents: {len(contents_written)} rows written, {len(rb)} read back")
    built_rows = sorted(((sheet_key(r[0][0])[0],) + _lowl(new_fig(sheet_key(r[0][0])[0], sheet_key(r[0][0])[1], r[1][0] if r[1] else "")),
                         tuple(None if x is None else x[0] for x in r[2:])) for r in contents_src["body"])
    got_rows = []
    for r in rb[2:]:
        k = sheet_key(r[0])
        got_rows.append(((k[0], k[1], r[1] or ""), tuple(r[2:])))
    for (ka, va), (kb, vb) in zip(built_rows, got_rows):
        va = tuple(remap(v) if isinstance(v, str) else v for v in va)
        w = max(len(va), len(vb))
        va, vb = va + (None,) * (w - len(va)), vb + (None,) * (w - len(vb))
        if ka != kb or any(not (x == y if isinstance(x, str) or x is None else same(x, y)) for x, y in zip(va, vb)):
            fail(f"Contents: row of {ka} differs from the built row")
    # every Contents row names a block of its sheet
    for (s, n, l), rest in got_rows:
        nm = ("Supplementary " if s else "") + f"Fig. {n}"
        t0 = next(b[nm].iter_rows(values_only=True, max_row=1))
        letters = {(TITLE.match(v).group(3) or "").lower() for v in t0 if isinstance(v, str)}
        single = letters == {""}
        no_data = len(rest) > 4 and rest[4] in (0, "0")          # a schematic panel, listed with 0 rows
        if not (l in letters or (single and l in ("", "a", "single panel")) or no_data):
            fail(f"Contents: {nm} panel {l!r} has no block in the sheet (blocks {sorted(letters)})")
    a.close(); b.close()
    print(f"Source Data: {len(final_order)} figure sheets, {total:,} cells compared with the built file", flush=True)
    return dict(file=out, sheets=want, cells_compared=total, sha256=sha(out), plan={k: dict(final=v["final"], blocks=v["blocks"]) for k, v in plan.items()})


def main():
    os.makedirs(DST, exist_ok=True)
    for f in os.listdir(DST):
        if re.fullmatch(r"(Supplementary_Data_\d+|Source_Data)\.xlsx", f):
            os.remove(os.path.join(DST, f))
    rep = ["# Final supplementary files of the fourth version (2026-09-29)", "",
           "Numbers and panel letters follow the first citation in the main text. The built files under candidate/supplementary_data_v4/ and candidate/source_data_v4/ are unchanged.", "",
           f"- Supplementary Data, build key to final number: " + ", ".join(f"{k}→{v}" for k, v in sorted(DATAMAP.items()) if k != v),
           f"- Supplementary figures, build key to final number: " + ", ".join(f"S{k}→S{v}" for k, v in sorted(FIGMAP.items()) if k != v),
           f"- Panels, build letter to final letter: " + "; ".join(f"Figure {k} (build key): " + ", ".join(f"{a}→{b}" for a, b in v.items() if a != b) for k, v in LET.items()), "",
           "## Supplementary Data", "", "| File | Build key | Data sheets | Numeric cells | Text cells | Text cells rewritten |", "|---|---:|---:|---:|---:|---:|"]
    index = supp_data(rep)
    rep += ["", "## Source Data", "", "| Sheet | Built as | Numeric cells | Text cells | Text cells rewritten | Panels re-lettered |", "|---|---|---:|---:|---:|---|"]
    sd = source_data(rep)
    rep += ["", "## Text cells rewritten in the Supplementary Data files", "", "| File | Sheet | Cell | Change |", "|---|---|---|---|"]
    rep += [f"| {f} | {s} | {c} | {d} |" for f, s, c, d in CH]
    # 2026-10-06 (F2): a build made with F2_SCZ_DRY=1 (schizophrenia from the multi-ancestry file) is marked in every output
    dry = bool(J(os.path.join(RB, "v4", "supp_data_manifest_v4.json")).get("dry_run_SCZ")) or bool(J(os.path.join(RB, "v4", "source_data_manifest_v4.json")).get("dry_run_SCZ"))
    if dry:
        rep.insert(1, "**DRY RUN: the built files were made with F2_SCZ_DRY=1 (schizophrenia from the multi-ancestry PGC3 primary file). Not for submission.**")
    rep += ["", f"Check failures: {len(FAIL)}"] + [f"- {x}" for x in FAIL[:200]]
    open(os.path.join(RB, "v4", "report_finalize_v4.md"), "w", encoding="utf8").write("\n".join(rep) + "\n")
    L = ["# Supplementary files of the fourth version (2026-09-29)", "",
         "Final numbers follow the first citation in the main text. The build key is the number under which the build scripts write the file.", "",
         "| File | Build key | Title | Data sheets |", "|---|---:|---|---|"]
    for x in index:
        L.append(f"| Supplementary_Data_{x['final']}.xlsx | {x['key']} | {x['title']} | {', '.join(x['sheets'])} |")
    L += [f"| Source_Data.xlsx | | Source data of the figures, one sheet per figure | {len(sd['sheets']) - 1} figure sheets and Contents |", ""]
    if dry:
        L.insert(1, "**DRY RUN: schizophrenia values (Supplementary Data 11, 14 and 15; Source Data, Supplementary Fig. 17) come from the multi-ancestry PGC3 primary file. Not for submission; rebuild without F2_SCZ_DRY.**")
        L.insert(2, "")
    open(os.path.join(DST, "INDEX.md"), "w", encoding="utf8").write("\n".join(L))
    m = J(os.path.join(RB, "v4", "supp_data_manifest_v4.json"))
    files = []
    for f in m["files"]:
        g = remap_obj({k: v for k, v in f.items() if k not in ("assert_details",)})
        g["key"] = f.get("key")
        g["final"] = DATAMAP.get(int(f["key"])) if f.get("key") is not None else None
        g["file"] = os.path.join(DST, f"Supplementary_Data_{g['final']}.xlsx")
        x = next((x for x in index if x["key"] == f.get("key")), None)
        if x:
            g["sha256"] = x["sha256"]
        files.append(g)
    files.sort(key=lambda g: g["final"] or 0)
    json.dump({"numbering": {str(k): v for k, v in sorted(DATAMAP.items())}, "figure_numbering": {str(k): v for k, v in sorted(FIGMAP.items())},
               "panel_letters": LET, "dry_run_SCZ": dry, "files": files}, open(os.path.join(RB, "v4", "supp_data_manifest_final_v4.json"), "w", encoding="utf8"), ensure_ascii=False, indent=1)
    ms = J(os.path.join(RB, "v4", "source_data_manifest_v4.json"))
    json.dump({"file": sd["file"], "sha256": sd["sha256"], "dry_run_SCZ": dry, "sheets": sd["sheets"], "cells_compared": sd["cells_compared"], "plan": sd["plan"],
               "built_manifest_sheets": [dict(built_name=s["name"], final_name=final_sheet_name(s["name"]), n_rows=s.get("n_rows")) for s in ms["sheets"]]},
              open(os.path.join(RB, "v4", "source_data_manifest_final_v4.json"), "w", encoding="utf8"), ensure_ascii=False, indent=1)
    print("check failures:", len(FAIL))
    sys.exit(1 if FAIL else 0)


def selftest():
    global FIGMAP, LET, DATAMAP
    keep = (FIGMAP, LET, DATAMAP)
    FIGMAP = {10: 10, 11: 12, 19: 11, 20: 14, 14: 16, 1: 1, 2: 2, 7: 7}
    LET = {"S10": {"A": "A", "C": "B", "E": "C", "D": "D", "F": "E", "B": "F"}, "S14": {"C": "A", "A": "B", "B": "C"}}
    DATAMAP = {5: 8, 14: 7, 8: 12}
    T = [("Figure S10C and Figure S19A (Supplementary Data 14)", "Figure S10B and Figure S11A (Supplementary Data 7)"),
         ("Supplementary Fig. 10F (continued). Genes", "Supplementary Fig. 10E (continued). Genes"),
         ("Supplementary Fig. 14C. One row", "Supplementary Fig. 16A. One row"),
         ("Figures 1, S1, S2, S11, and S7 (27 rows)", "Figures 1, S1, S2, S12, and S7 (27 rows)"),
         ("Fig4 and Fig. 3B; Figure 3E, Figure S10F", "Fig4 and Fig. 3B; Figure 4D, Figure 4E, Figure S10E"),  # R16c: WORDING re-points the stale Figure 3E first
         ("Supplementary_Data_5.xlsx; Supplementary Data 8", "Supplementary_Data_8.xlsx; Supplementary Data 12"),
         ("Supplementary Table S1 of the study", "Supplementary Table S1 of the study"),
         ("Supplementary Figure 20B", "Supplementary Figure 14B"),
         ("Figure S19", "Figure S11"), ("Fig. 11D", "Fig. 11D")]
    bad = [(a, relabel(a), b) for a, b in T if relabel(a) != b]
    P = [("Figure S10C and Figure S19A (Supplementary Data 14)", "Supplementary Fig. 10c and Supplementary Fig. 19a (Supplementary Data 14)"),
         ("Supplementary Fig. 10F (continued). Benjamini-Hochberg q, Kruskal-Wallis and Mann-Whitney", "Supplementary Fig. 10f (continued). Benjamini–Hochberg q, Kruskal–Wallis and Mann–Whitney"),
         ("Fig. 2A. coloured by genotype; grey bars (Figure 4D; panel A)", "Fig. 2a. colored by genotype; gray bars (Fig. 4d; panel a)"),
         ("Cochran-Mantel-Haenszel and Mantel-Haenszel; ligand-receptor", "Cochran–Mantel–Haenszel and Mantel–Haenszel; ligand–receptor"),
         ("SynGO post-synaptic only; Pre-synaptic source", "SynGO postsynaptic only; Presynaptic source")]
    bad += [(a, present(a), b) for a, b in P if present(a) != b]
    FIGMAP, LET, DATAMAP = keep
    for x in bad:
        print("SELFTEST FAIL", x)
    return not bad


if __name__ == "__main__":
    if not selftest():
        sys.exit(2)
    if "--selftest" in sys.argv:
        print("selftest passed"); sys.exit(0)
    main()
