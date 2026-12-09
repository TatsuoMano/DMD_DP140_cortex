#!/usr/bin/env python3.13
"""Build the Source Data workbook of trial version 4 (cell-wise main analysis, animal-level support).

Inputs (read only)
  candidate/source_data/parts/*.xlsx                        v3 Source Data, one workbook per figure
  v3/source_data_manifest.json                              v3 column definitions
  Analysis/2026-09-29_cellwise_primary/results/**           primary tables of the cell-wise analysis
  Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv   animal-level DESeq2
  Analysis/2026-10-05_scdrs_scz_bd/** (f2_sources.json, via v4/f2_inputs.py)   Supplementary Fig. 15, three GWAS (since 2026-10-06)
Run: python3.13 build_source_data_v4.py; F2_SCZ_DRY=1 takes schizophrenia from the multi-ancestry file (layout test; marked DRY RUN).
Outputs (rewritten on each run, deterministic)
  candidate/source_data_v4/Source_Data.xlsx
  v4/source_data_manifest_v4.json
  v4/report_source_data_v4.md
Every new block is read back from the written workbook and compared with a fresh read of its source table;
every copied region is compared with the v3 cells. Any failure makes the script exit with status 1.
"""
# --- stage 3 B1 copy (2026-10-22) of Manuscript/Reviews/nc_rebuild_2026-09-28/v4/build_source_data_v4.py: inputs from the
# mirror of --mirror VARIANT through drpaths (rerun/dr_paths.tsv), mouse v3 blocks from the DR parts (build_parts_dr.py),
# counts from the mirror; edits in SD_EDITS.tsv (make_copy.py) ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.dirname(_o.path.abspath(__file__)))
import _drsd; DR, DS = _drsd.setup()
# --- end of the stage 3 B1 preamble ---
import sys
sys.dont_write_bytecode = True
import os, re, json, math, datetime, zipfile, hashlib
import numpy as np
import pandas as pd
import openpyxl
import xlsxwriter

ROOT = (os.environ["DMD_ROOT"])
NC = f"{ROOT}/Manuscript/Reviews/nc_rebuild_2026-09-28"
PARTS = f"{NC}/candidate/source_data/parts"
OUTDIR = f"{NC}/candidate/source_data_v4"
OUT = f"{OUTDIR}/Source_Data.xlsx"
MAN_V3 = f"{NC}/v3/source_data_manifest.json"
MAN_OUT = f"{NC}/v4/source_data_manifest_v4.json"
REPORT = f"{NC}/v4/report_source_data_v4.md"
RES = DR.mirror("2026-09-29_cellwise_primary/results")
PBCSV = DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")
os.makedirs(OUTDIR, exist_ok=True)
# stage 3 B1: counts of the mirror (never typed) and the DR parts (mouse blocks of the v3 layout rebuilt by build_parts_dr.py)
_SIG, _NS = DS.signature(); NCW, ND, NU = _NS["called"], _NS["down"], _NS["up"]
PB_ALL, _PBD, _PBU = DS.pb_sets(); NPB, NPBD, NPBU = len(PB_ALL), len(_PBD), len(_PBU)
N_PN = DR.expected_n("PN_L6_Htr2c"); N_UNIV = len(DS.universe5())
CWMOD, CWUPMOD, PBMOD = DS.mod("CW_Down113"), DS.mod("CW_Up23"), DS.mod("PB_Down31")
_cwh = pd.read_csv(f"{RES}/server/cw_full_mdx23_vs_mdx52.csv", nrows=1); N23, N52 = int(_cwh["n_ident.1"].iloc[0]), int(_cwh["n_ident.2"].iloc[0])
NWT = int(pd.read_csv(f"{RES}/server/cw_full_mdx23_vs_WT.csv", nrows=1)["n_ident.2"].iloc[0])
PARTS_DR = _drsd.PARTS_DR; MAN_DR = f"{PARTS_DR}/source_data_manifest_DR.json"; DRMAN = json.load(open(MAN_DR))
assert DRMAN["variant"] == DR.VARIANT and not [c for c in DRMAN["checks"] if not c["ok"]], "DR parts of another mirror, or with a failed check: run build_parts_dr.py"
assert DRMAN["counts"]["cw_called"] == NCW and DRMAN["counts"]["pb"] == NPB and DRMAN["counts"]["pn"] == N_PN
HL = "Zfp148" if "Zfp148" in set(pd.read_csv(f"{RES}/LC/G11b_target_overlap_candidates13.tsv", sep="\t").TF) else "Hivep2"   # highlighted regulon of the R17 Fig. 7c (D1)
print(f"[B1] {DR.VARIANT} mirror: cell-wise {NCW} ({ND}/{NU}), PB {NPB} ({NPBD}/{NPBU}), PN_L6_Htr2c {N_PN}, mdx23/mdx52/WT nuclei {N23}/{N52}/{NWT}, universe {N_UNIV}, highlighted {HL}")
_DRSUB = [(r"Down-113", f"Down-{ND}"), (r"Up-23", f"Up-{NU}"), (r"Down 113 / Up 23", f"Down {ND} / Up {NU}"), (r"\b136-gene", f"{NCW}-gene"),
          (r"\b113 and 23 genes", f"{ND} and {NU} genes"), (r"\b113 genes", f"{ND} genes"), (r"\b(the|all|and|Up) 23\b", lambda m: f"{m.group(1)} {NU}"),
          (r"\b(the|all) 113\b", lambda m: f"{m.group(1)} {ND}"), (r"\b23 genes\b", f"{NU} genes"), (r"\b136\b", str(NCW)),
          (r"\b1,095\b", f"{N23:,}"), (r"\b906\b", f"{N52:,}"), (r"\b1,481\b", f"{NWT:,}"), (r"\b3,482\b", f"{N_PN:,}"), (r"\b7,687\b", f"{N_UNIV:,}"),
          (r"Down-31\b", f"Down-{NPBD}"), (r"\bthe 50 (pseudo-bulk genes|genes)", lambda m: f"the {NPB} {m.group(1)}"), (r"\bthe 50\b", f"the {NPB}")]


def drlabel(s):
    """Old count-bearing text of the v4 builder -> the counts of the mirror (titles, column names, definitions, units, tests; stage 3 B1).
    The written workbook is scanned afterwards for any old count left (scan_old_counts)."""
    if not isinstance(s, str):
        return s
    for a, b in _DRSUB:
        s = re.sub(a, b, s)
    return s


NOTE_CW = "Cell-wise p values treat nuclei as independent."


def F2_DRY():
    """True when F2_SCZ_DRY=1 (Supplementary Fig. 15: schizophrenia from the multi-ancestry file, layout test only)."""
    return os.environ.get("F2_SCZ_DRY", "") == "1"

# ----------------------------------------------------------------------------------------------
# check counter
# ----------------------------------------------------------------------------------------------
CHK = {"n": 0, "fail": 0, "sheets": {}, "blocks": {}, "failures": []}


def check(sheet, block, name, cond, detail=""):
    CHK["n"] += 1
    s = CHK["sheets"].setdefault(sheet, [0, 0]); s[0] += 1
    b = CHK["blocks"].setdefault((sheet, block), [0, 0]); b[0] += 1
    if not cond:
        CHK["fail"] += 1; s[1] += 1; b[1] += 1
        CHK["failures"].append(f"{sheet} | {block} | {name} | {detail}")
        print("FAIL", sheet, block, name, detail, flush=True)
    return bool(cond)


def close(a, b, rel=1e-13, ab=0.0):
    if a is None or b is None:
        return a is None and b is None
    if isinstance(a, float) and math.isnan(a):
        return isinstance(b, float) and math.isnan(b)
    return math.isclose(a, b, rel_tol=rel, abs_tol=ab)


# ----------------------------------------------------------------------------------------------
# v3 access
# ----------------------------------------------------------------------------------------------
def v3_path(part):
    if part.startswith("DR:"):   # stage 3 B1: mouse blocks rebuilt from the mirror (build_parts_dr.py)
        return f"{PARTS_DR}/{part[3:]}.xlsx"
    return f"{PARTS}/{part}.xlsx"


def sheet_of(part):
    p = part[3:] if part.startswith("DR:") else part
    return ("DR:" if part.startswith("DR:") else "") + (f"Fig. {p[3:]}" if p.startswith("Fig") else f"Supplementary Fig. {p[7:]}")


def bspan(part, i0, i1=None):
    """Columns (0-based, inclusive) of blocks i0..i1 of a part (stage 3 B1: the DR parts can differ in width from v3)."""
    b = v3_blocks(part)
    return b[i0]["start"], b[i1 if i1 is not None else i0]["end"]


def col_widths(path):
    z = zipfile.ZipFile(path)
    name = [n for n in z.namelist() if re.match(r"xl/worksheets/sheet\d+\.xml$", n)][0]
    head = z.open(name).read(200000).decode("utf-8", "ignore")
    return [(int(m.group(1)) - 1, int(m.group(2)) - 1, float(m.group(3)))
            for m in re.finditer(r'<col [^>]*min="(\d+)"[^>]*max="(\d+)"[^>]*width="([\d.]+)"', head)]


def v3_sheet(part):
    wb = openpyxl.load_workbook(v3_path(part), read_only=True, data_only=False)
    assert len(wb.sheetnames) == 1
    return wb, wb[wb.sheetnames[0]]


V3_BLOCKS = {}


def v3_blocks(part):
    """Blocks of one v3 sheet: start, end (contiguous header cells), title, headers."""
    if part in V3_BLOCKS:
        return V3_BLOCKS[part]
    wb, ws = v3_sheet(part)
    rows = list(ws.iter_rows(min_row=1, max_row=2, values_only=True))
    wb.close()
    r1, r2 = rows[0], rows[1]
    starts = [i for i, v in enumerate(r1) if v not in (None, "")]
    out = []
    for k, s in enumerate(starts):
        lim = starts[k + 1] if k + 1 < len(starts) else len(r2)
        e = s
        while e + 1 < lim and r2[e + 1] not in (None, ""):
            e += 1
        assert r2[s] not in (None, ""), (part, s)
        out.append(dict(start=s, end=e, title=r1[s], headers=list(r2[s:e + 1])))
    V3_BLOCKS[part] = out
    return out


def load_region(part, c0, c1):
    """All cells of columns c0..c1 (0-based, inclusive) of a v3 sheet: dict row -> list of (value, numfmt, bold)."""
    wb, ws = v3_sheet(part)
    grid = {}
    for r, row in enumerate(ws.iter_rows(min_col=c0 + 1, max_col=c1 + 1)):
        cells = []
        any_ = False
        for cell in row:
            v = cell.value
            if v is None:
                cells.append(None)
            else:
                any_ = True
                cells.append((v, cell.number_format, bool(cell.font and cell.font.b) if r < 2 else False))
        if any_:
            grid[r] = cells
    wb.close()
    return grid


UPPER_REF = re.compile(r"\b((?:Supplementary )?Fig\. ?\d+)([a-f])\b")
UPPER_PANEL = re.compile(r"\b([Pp]anels?) ([a-f])\b")


def relabel_upper(s):
    s = UPPER_REF.sub(lambda m: m.group(1) + m.group(2).upper(), s)
    s = UPPER_PANEL.sub(lambda m: m.group(1) + " " + m.group(2).upper(), s)
    return s


def pb_words(s):
    # 2026-09-29 (author): the animal-level gene set is named as such; the cell-wise sets carry no prefix
    s = re.sub(r"(^|(?<=\. ))PB Down-(\d+)", r"\1Animal-level Down-\2", s)
    s = re.sub(r"PB Down-(\d+)", r"animal-level Down-\1", s)
    s = re.sub(r"^PB\b", "Pseudo-bulk", s)
    return re.sub(r"\bPB\b", "pseudo-bulk", s)


# ----------------------------------------------------------------------------------------------
# block model
# ----------------------------------------------------------------------------------------------
# R23 (2026-12-09, W-B-05): numeric ranges of developmental periods and ages ("8-12 pcw", "0-1 yr") with an en dash in the two
# sheets that print them (Fig. 2 and Supplementary Fig. 8), in the copied v3 blocks (data and heading rows) and in the new blocks;
# verify_raw compares the v3 file through the same function, and NB applies it to the expected values too.
PERIOD_SHEETS = {"Fig. 2", "Supplementary Fig. 8"}
_PERIOD_RANGE = re.compile(r"(?<![\w.])(\d+)-(\d+)(?=\+?\s?(?:pcw|yrs?|mos?|months|years)\b)")


def period_dash(v, sheet):
    if sheet in PERIOD_SHEETS and isinstance(v, str):
        return _PERIOD_RANGE.sub("\\1\u2013\\2", v)
    return v


# R24 (2026-12-10, night check 2026-12-09: R-L4-07, R-L2-06): changes to copied v3 blocks. A title gets a sentence appended
# (heading rows are compared by format only in verify_raw); the region label of the Supplementary Fig. 8B exon rows is set from the
# hg19 coordinates of the Dp260 first exons (NM_004011.4, NM_004012.4: 32,430,136-32,430,345), in the copied grid and, through the
# same function, in the fresh read of verify_raw.
R24_RAW_TITLES = {("Supplementary Fig. 9", "Supplementary Fig. 9B."): "Animal and genotype of each nucleus are in the block of Supplementary Fig. 9A, joined by the nucleus barcode."}
R24_S8B_OLD = "5' of the DP140 first exon (DP427, DP260)"   # build form; finalize writes Dp
R24_S8B_427 = "5' of the DP260 first exons (DP427 only)"
R24_S8B_260 = "DP260 first exons (DP260 only)"
# R24 second pass (W-B-02): the Dp140 unique first exon (hg19 32,173,487-32,173,586; RefSeq NM_004013, NM_004020 to NM_004023 only) and the Dp71
# first exon (31,284,926-31,285,069; RefSeq Dp71 NM_004015 to NM_004018 and Dp40 NM_004019, UCSC hg19 ncbiRefSeq) by their own labels
R24_S8B_FIRST = {(32173487, "DP140 region (shared by DP427, DP260, DP140)"): "DP140 first exon (DP140 only)",
                 (31284926, "DP71 region"): "DP71 first exon (DP71, DP40)"}


def r24_title(v, sheet):
    for (sh, pre), add_ in R24_RAW_TITLES.items():
        if sheet == sh and isinstance(v, str) and v.startswith(pre) and not v.endswith(add_):
            return v.rstrip(" .") + ". " + add_
    return v


def r24_rows(grid, sheet):
    """R-L2-06: exon rows 5' of the Dp260 first exons belong to Dp427 transcripts only; the two rows inside the Dp260 first exons
    to Dp260 only. Returns the grid and the number of rows relabeled (Dp427 only, Dp260 only)."""
    if sheet != "Supplementary Fig. 8" or 1 not in grid:
        return grid, (0, 0, 0)
    hdr = [c_[0] if c_ else None for c_ in grid[1]]
    jr = hdr.index("exon rank, 5' to 3'"); js, je, jg = jr + 1, jr + 2, jr + 4
    assert hdr[js] == "exon start (chrX, hg19)" and hdr[je] == "exon end (chrX, hg19)" and hdr[jg] == "region", hdr[jr:jr + 5]
    n4 = n2 = n1 = 0
    out = {}
    for r, cells in grid.items():
        cells = list(cells)
        if r >= 2 and cells[jg] is not None and cells[jg][0] == R24_S8B_OLD:
            st, en = int(cells[js][0]), int(cells[je][0])
            if st > 32430345:
                cells[jg] = (R24_S8B_427,) + tuple(cells[jg][1:]); n4 += 1
            elif st >= 32430135 and en <= 32430345:
                cells[jg] = (R24_S8B_260,) + tuple(cells[jg][1:]); n2 += 1
        elif r >= 2 and cells[jg] is not None and cells[js] is not None and (int(cells[js][0]), cells[jg][0]) in R24_S8B_FIRST:
            cells[jg] = (R24_S8B_FIRST[(int(cells[js][0]), cells[jg][0])],) + tuple(cells[jg][1:]); n1 += 1
        out[r] = cells
    return out, (n4, n2, n1)


class Raw:
    """Copy of columns c0..c1 of a v3 sheet. mode: 'upper' (panel letters upper case) or ('supp', new_prefix_map)."""
    def __init__(self, sheet, panel, part, c0, c1, mode="upper", newprefix=None, stat_unit="", test="", note="", v3panel=None):
        self.sheet, self.panel, self.part, self.c0, self.c1 = sheet, panel, part, c0, c1
        self.mode, self.newprefix = mode, newprefix
        self.stat_unit, self.test, self.note = stat_unit, test, note
        self.v3panel = v3panel
        self.kind = "raw"
        self.width = c1 - c0 + 1
        self.grid = load_region(part, c0, c1)
        self.nrows = max(self.grid) + 1
        v3s = sheet_of(part)
        self.dr = part.startswith("DR:")
        self.status = "rebuilt" if self.dr else ("unchanged" if v3s == sheet else "moved")
        self.defs = None
        self.pb_left = []
        self.grid = self._relabel(self.grid)

    def _relabel(self, grid):
        blocks = [b for b in v3_blocks(self.part) if self.c0 <= b["start"] <= self.c1]
        self.v3blocks = blocks
        for b in blocks:
            assert b["end"] <= self.c1
        # no cell may lie in a gap column of the region
        used = set()
        for b in blocks:
            used.update(range(b["start"], b["end"] + 1))
        for r, cells in grid.items():
            for j, cell in enumerate(cells):
                if cell is not None:
                    assert (self.c0 + j) in used, (self.part, r, self.c0 + j, "cell in gap column")
        out = {}
        for r, cells in grid.items():
            cells = list(cells)
            if r in (0, 1):
                for j, cell in enumerate(cells):
                    if cell is not None and isinstance(cell[0], str):
                        v = cell[0]
                        if self.mode == "upper":
                            v = relabel_upper(pb_words(v))
                            self.pb_left += re.findall(r"\S*PB\S*", v)
                        else:
                            if r == 0 and (self.c0 + j) in [b["start"] for b in blocks]:
                                m = re.match(r"^(?:Supplementary )?Fig\. \d+[a-f]( \(continued\))?\.", v)   # 2026-10-13: also a supplementary block moved to a main sheet (Supplementary Fig. 7d -> Fig. 3D)
                                assert m, v
                                cont = m.group(1) or ""
                                v = self.newprefix + cont + "." + v[m.end():]
                            v = relabel_upper(pb_words(v))
                            self.pb_left += re.findall(r"\S*PB\S*", v)
                        cells[j] = (v, cell[1], cell[2])
            cells = [None if c_ is None else (period_dash(c_[0], self.sheet), c_[1], c_[2]) for c_ in cells]   # R23 (W-B-05)
            if r == 0:   # R24 (R-L4-07): sentence appended to a copied title
                cells = [None if c_ is None else (r24_title(c_[0], self.sheet), c_[1], c_[2]) for c_ in cells]
            out[r] = cells
        out, self.r24_n = r24_rows(out, self.sheet)   # R24 (R-L2-06)
        return out

    def data_rows(self):
        return self.nrows - 2


class NB:
    """New block: title, then columns [(header, values, definition)]. exp: header -> independently derived values."""
    def __init__(self, sheet, panel, title, cols, stat_unit, test, exp=None, source="", note="", status="new", row_unit=""):
        title = drlabel(title); cols = [(drlabel(h), ([drlabel(x) for x in v] if h in ("Quantity", "Statistic") else v), drlabel(d)) for h, v, d in cols]; exp = {drlabel(k): v for k, v in (exp or {}).items()}
        stat_unit, test, row_unit = drlabel(stat_unit), drlabel(test), drlabel(row_unit)
        self.sheet, self.panel, self.title = sheet, panel, title
        self.cols = cols
        n = {len(c[1]) for c in cols}
        assert len(n) == 1, (sheet, panel, title, n)
        self.n = n.pop()
        self.width = len(cols)
        self.stat_unit, self.test, self.source, self.note, self.status = stat_unit, test, source, note, status
        self.row_unit = row_unit
        self.exp = exp or {}
        if sheet in PERIOD_SHEETS:   # R23 (W-B-05): written values and the expected values through the same function
            self.title = period_dash(self.title, sheet)
            self.cols = [(period_dash(h, sheet), [period_dash(v, sheet) for v in vals], d) for h, vals, d in self.cols]
            self.exp = {period_dash(h, sheet): [period_dash(v, sheet) for v in e] for h, e in self.exp.items()}
        self.kind = "new"
        self.nrows = self.n + 2

    def data_rows(self):
        return self.n


def scalar(v):
    if v is None:
        return None
    if isinstance(v, (np.bool_, bool)):
        return bool(v)
    if isinstance(v, (np.integer, int)):
        return int(v)
    if isinstance(v, (np.floating, float)):
        v = float(v)
        return None if math.isnan(v) else v
    if isinstance(v, str):
        return v if v != "" else None
    if isinstance(v, (pd.Timestamp, datetime.datetime)):
        raise TypeError("datetime")
    if v is pd.NA:
        return None
    raise TypeError((type(v), v))


def new_width(hdr, vals):
    L = len(str(hdr))
    for v in vals[:200]:
        if isinstance(v, str):
            L = max(L, min(len(v), 60))
        elif v is not None:
            L = max(L, 12)
    return round(min(max(L * 0.95 + 1, 10), 46), 2)


# ----------------------------------------------------------------------------------------------
# panels for the table of contents
# ----------------------------------------------------------------------------------------------
def strip_prefix(t):
    return re.sub(r"^(Supplementary )?Fig\. ?\d+[A-Fa-f]?( \(continued\))?\.? ?", "", t).strip()


def one_row_per(t):
    m = re.search(r"[Oo]ne row per ([^:;.(]+)", t or "")
    return ("one row per " + m.group(1).strip().rstrip(",")) if m else ""


ROW_UNITS = [("interaction", "interactions"), ("nucle", "nuclei"), ("cell type", "cell types"), ("cell-type pair", "cell-type pairs"), ("pair", "cell-type pairs"),
             ("cell", "cells"), ("animal", "animals"), ("mouse", "animals"), ("donor", "donors"), ("sample", "samples"),
             ("gene", "genes"), ("regulon", "regulons"), ("pathway", "pathways"), ("sub-cluster", "sub-clusters"),
             ("stage", "stages"), ("exon", "exons"), ("isoform", "isoforms"), ("genomic bin", "genomic bins")]

TEST_KEYS = [("kruskal", "Kruskal-Wallis"), ("mann", "Mann-Whitney U"), ("hypergeometric", "hypergeometric test"),
             ("fgsea", "fgsea"), ("magma", "MAGMA competitive gene-set test"), ("cochran-armitage", "Cochran-Armitage trend test"),
             ("cochran\u2013armitage", "Cochran-Armitage trend test"), ("cochran-mantel", "Cochran-Mantel-Haenszel test"),
             ("cochran\u2013mantel", "Cochran-Mantel-Haenszel test"), ("spearman", "Spearman correlation"),
             ("fisher", "Fisher exact test"), ("chi-square", "chi-square test"), ("wilcoxon", "Wilcoxon rank-sum test"),
             ("welch", "Welch t test"), ("permutation", "permutation test"), ("empirical p", "empirical p value over matched random sets"),
             ("monte carlo", "Monte Carlo test"), ("binomial", "binomial test"), ("logistic", "logistic regression"),
             ("limma", "limma moderated t test"), ("moderated t", "limma moderated t test"), ("odds ratio", "odds ratio"), ("deseq2", "DESeq2 Wald test"), ("wald", "Wald test"),
             ("cellchat", "CellChat communication probability (no additional test)"), ("lowess", "LOWESS smoothing (no test)")]


def derive_unit_test(title, headers=()):
    txt = (title or "").lower()
    both = txt + " " + " ".join(str(h) for h in headers if h).lower()
    unit = ""
    m = re.search(r"one row per ([^:;.(,]+)", txt)
    if m:
        ru = m.group(1)
        for key, u in ROW_UNITS:
            if key in ru:
                unit = u; break
    if not unit:
        for key, u in [("interaction", "interactions"), ("organoid", "cells"), ("per nucleus", "nuclei"), ("nuclei", "nuclei"), ("per animal", "animals"), ("per mouse", "animals"),
                       ("per-mouse", "animals"), ("animal", "animals"), ("donor", "donors"), ("gene", "genes"),
                       ("cell type", "cell types"), ("sub-cluster", "sub-clusters"), ("sample", "samples"),
                       ("regulon", "regulons"), ("stage", "stages"), ("cells", "cells")]:
            if key in both:
                unit = u; break
    test = ""
    for key, tt in TEST_KEYS:
        if key in both:
            test = tt; break
    return unit, test


def panels_of(sheet_items):
    """[(panel, content, row_unit, stat_unit, test, rows, status, note)] in first-appearance order, merged by panel letter."""
    agg = {}
    order = []
    for it in sheet_items:
        if it.kind == "raw":
            if it.mode == "upper":
                groups = {}
                for b in it.v3blocks:
                    m = re.match(r"^(?:Supplementary )?Fig\. ?\d+([a-f])?", b["title"])
                    letter = (m.group(1) or "").upper() if m else ""
                    if letter == "" and it.panel:
                        letter = it.panel
                    nrows = sum(1 for r, cells in it.grid.items() if r >= 2 and any(
                        cells[j] is not None for j in range(b["start"] - it.c0, b["end"] - it.c0 + 1)))
                    groups.setdefault(letter, []).append((b, nrows))
                items = [(l, g) for l, g in groups.items()]
            else:
                b = it.v3blocks[0]
                nrows = sum(1 for r, cells in it.grid.items() if r >= 2 and any(
                    cells[j] is not None for j in range(b["start"] - it.c0, b["end"] - it.c0 + 1)))
                items = [(it.panel, [(bb, sum(1 for r, cells in it.grid.items() if r >= 2 and any(
                    cells[j] is not None for j in range(bb["start"] - it.c0, bb["end"] - it.c0 + 1)))) for bb in it.v3blocks])]
            for letter, g in items:
                title = strip_prefix(relabel_upper(pb_words(g[0][0]["title"]) if it.mode != "upper" else g[0][0]["title"]))
                rows = sum(n for _, n in g)
                ru = one_row_per(g[0][0]["title"])
                us_, ts_ = [], []
                for bb_, _n in g:
                    u1, t1 = derive_unit_test(bb_["title"], bb_.get("headers", []))
                    if u1 and u1 not in us_:
                        us_.append(u1)
                    if t1 and t1 not in ts_:
                        ts_.append(t1)
                u, t = "; ".join(us_), "; ".join(ts_)
                su = it.stat_unit or u
                tt = it.test or t
                rec = dict(panel=letter, content=title, row_unit=ru, stat_unit=su, test=tt, rows=rows, status=it.status, note=it.note)
                key = letter
                if key in agg:
                    agg[key]["rows"] += rows
                    for f_, v_ in (("stat_unit", su), ("test", tt)):
                        if v_ and v_ not in agg[key][f_].split("; "):
                            agg[key][f_] = (agg[key][f_] + "; " + v_) if agg[key][f_] else v_
                else:
                    agg[key] = rec; order.append(key)
        else:
            key = it.panel
            first = key not in agg
            if first:
                agg[key] = dict(panel=it.panel, content=strip_prefix(it.title), row_unit=it.row_unit, stat_unit=it.stat_unit,
                                test=it.test, rows=it.n, status=it.status, note=it.note)
                order.append(key)
            else:
                agg[key]["rows"] += it.n
                if it.row_unit and it.row_unit not in agg[key]["row_unit"]:
                    agg[key]["row_unit"] = (agg[key]["row_unit"] + "; " + it.row_unit) if agg[key]["row_unit"] else it.row_unit   # R6: no leading "; " after a copied block without a row unit
    for k in order:
        r_ = agg[k]
        if r_["status"] != "new":
            if not r_["test"]:
                r_["test"] = "descriptive (no test)"
            if not r_["stat_unit"]:
                r_["stat_unit"] = "not applicable"
    return [agg[k] for k in sorted(order, key=lambda x: (x == "", x))]


# ----------------------------------------------------------------------------------------------
# writer
# ----------------------------------------------------------------------------------------------
class Book:
    def __init__(self, path):
        self.wb = xlsxwriter.Workbook(path, {"constant_memory": True, "strings_to_numbers": False, "strings_to_formulas": False,
                                             "strings_to_urls": False, "nan_inf_to_errors": False})
        self.wb.set_properties({"title": "Source Data", "author": "DMD-research", "created": datetime.datetime(2026, 9, 29, 0, 0, 0)})
        self.F = {}
        self.layout = {}

    def fmt(self, numfmt, bold):
        key = (numfmt or "General", bool(bold))
        if key not in self.F:
            d = {}
            if key[0] != "General":
                d["num_format"] = key[0]
            if key[1]:
                d["bold"] = True
            self.F[key] = self.wb.add_format(d) if d else None
        return self.F[key]

    def write_sheet(self, name, items):
        ws = self.wb.add_worksheet(name)
        col = 0
        pos = []
        for it in items:
            it.col0 = col
            pos.append(col)
            if it.kind == "raw":
                wmap = col_widths(v3_path(it.part))
                for a, b, w in wmap:
                    a2, b2 = max(a, it.c0), min(b, it.c1)
                    if a2 <= b2:
                        ws.set_column(col + a2 - it.c0, col + b2 - it.c0, round(w - 0.7109375, 4) if w > 0.72 else w)
            else:
                for j, (h, vals, d) in enumerate(it.cols):
                    ws.set_column(col + j, col + j, new_width(h, vals))
            col += it.width + 1
        nrows = max(it.nrows for it in items)
        BOLD = self.fmt(None, True)
        for r in range(nrows):
            for it in items:
                if it.kind == "raw":
                    cells = it.grid.get(r)
                    if cells is None:
                        continue
                    for j, cell in enumerate(cells):
                        if cell is None:
                            continue
                        v, nf, bold = cell
                        f = self.fmt(nf, bold)
                        c = it.col0 + j
                        if isinstance(v, bool):
                            ws.write_boolean(r, c, v, f)
                        elif isinstance(v, (int, float)):
                            ws.write_number(r, c, v, f)
                        elif isinstance(v, str):
                            ws.write_string(r, c, v, f)
                        elif isinstance(v, (datetime.datetime, datetime.date)):
                            ws.write_datetime(r, c, v, f)
                        else:
                            raise TypeError((name, r, c, type(v)))
                else:
                    if r == 0:
                        ws.write_string(0, it.col0, it.title, BOLD)
                    elif r == 1:
                        for j, (h, vals, d) in enumerate(it.cols):
                            ws.write_string(1, it.col0 + j, h, BOLD)
                    elif r - 2 < it.n:
                        for j, (h, vals, d) in enumerate(it.cols):
                            v = vals[r - 2]
                            if v is None:
                                continue
                            if isinstance(v, bool):
                                ws.write_boolean(r, it.col0 + j, v)
                            elif isinstance(v, (int, float)):
                                ws.write_number(r, it.col0 + j, v)
                            elif isinstance(v, str):
                                ws.write_string(r, it.col0 + j, v)
                            else:
                                raise TypeError((name, h, type(v)))
        self.layout[name] = pos

    def close(self):
        self.wb.close()


def raw_letter(it, b):
    m = re.match(r"^(?:Supplementary )?Fig\. ?\d+([a-f])?", b["title"])
    letter = (m.group(1) or "").upper() if m else ""
    if it.mode != "upper":
        letter = it.panel if it.panel is not None else letter   # "" = a single panel without a printed letter
    elif letter == "" and it.panel:
        letter = it.panel
    return letter


def verify_raw(name, it):
    """Compare a fresh read of the v3 file with the copied grid: data rows identical, heading rows only relabeled."""
    fresh = load_region(it.part, it.c0, it.c1)
    fresh = {r: [None if c_ is None else (period_dash(c_[0], name), c_[1], c_[2]) for c_ in cells] for r, cells in fresh.items()}   # R23 (W-B-05)
    fresh = r24_rows(fresh, name)[0]   # R24 (R-L2-06): the region labels through the same function
    check(name, "layout", f"copied region {it.part}:{it.c0}-{it.c1} has the v3 row set", set(fresh) == set(it.grid))
    for bk in it.v3blocks:
        lt = raw_letter(it, bk)
        j0, j1 = bk["start"] - it.c0, bk["end"] - it.c0
        bad = 0; n = 0
        for r, cells in fresh.items():
            for j in range(j0, j1 + 1):
                a = cells[j]; b = it.grid[r][j]
                if a is None or b is None:
                    bad += (a is None) != (b is None); continue
                n += 1
                if r >= 2:
                    bad += not (type(a[0]) is type(b[0]) and a[0] == b[0] and a[1] == b[1])
                else:
                    bad += not (isinstance(b[0], str) and a[1] == b[1] and a[2] == b[2])
        check(name, lt, f"copied block equals the v3 file ({n} cells; heading rows relabeled only)", bad == 0, f"{bad} differing cells")


def readback(sheets):
    """Reopen the written workbook and compare every region with what was meant to be written."""
    wb = openpyxl.load_workbook(OUT, read_only=True)
    check("workbook", "sheets", "sheet order", wb.sheetnames == [s for s, _ in sheets], str(wb.sheetnames))
    for name, items in sheets:
        ws = wb[name]
        for it in items:
            bl = it.panel or ""
            c0 = it.col0 + 1
            c1 = it.col0 + it.width
            rows = list(ws.iter_rows(min_row=1, max_row=it.nrows + 1, min_col=c0, max_col=c1, values_only=True))
            if it.kind == "raw":
                bad_all = 0
                covered = set()
                for bk in it.v3blocks:
                    lt = raw_letter(it, bk)
                    j0, j1 = bk["start"] - it.c0, bk["end"] - it.c0
                    covered.update(range(j0, j1 + 1))
                    bad = 0
                    nonempty = 0
                    for r in range(it.nrows):
                        got = rows[r] if r < len(rows) else (None,) * it.width
                        want = it.grid.get(r)
                        for j in range(j0, j1 + 1):
                            w = want[j][0] if (want is not None and want[j] is not None) else None
                            g = got[j]
                            if w is not None:
                                nonempty += 1
                            if not (type(g) is type(w) and g == w):
                                bad += 1
                    check(name, lt, f"read-back of copied block at column {it.col0 + j0 + 1} ({nonempty} cells)", bad == 0, f"{bad} differing cells")
                bad = 0
                for r in range(len(rows)):
                    for j in range(it.width):
                        if j not in covered and rows[r][j] is not None:
                            bad += 1
                check(name, "layout", f"no cells outside the blocks of the copied region at column {it.col0 + 1}", bad == 0, f"{bad} cells")
                verify_raw(name, it)
            else:
                got_cols = [[rows[r][j] if r < len(rows) else None for r in range(2, it.nrows)] for j in range(it.width)]
                check(name, bl, "title", rows[0][0] == it.title)
                check(name, bl, "headers", list(rows[1]) == [c[0] for c in it.cols])
                nrow_got = sum(1 for row in rows[2:it.nrows] if any(v is not None for v in row))
                check(name, bl, "row count", nrow_got == it.n, f"{nrow_got} vs {it.n}")
                extra = [row for row in list(ws.iter_rows(min_row=it.nrows + 1, max_row=it.nrows + 3, min_col=c0, max_col=c1, values_only=True))]
                check(name, bl, "nothing below the block", all(v is None for row in extra for v in row))
                for j, (h, vals, d) in enumerate(it.cols):
                    g = got_cols[j]
                    ok = len(g) == len(vals)
                    if ok:
                        for a, b in zip(g, vals):
                            if isinstance(b, bool) or isinstance(a, bool):
                                if a is not b:
                                    ok = False; break
                            elif isinstance(b, (int, float)):
                                if not isinstance(a, (int, float)) or not close(float(a), float(b)):
                                    ok = False; break
                            elif a != b:
                                ok = False; break
                    check(name, bl, f"round trip: {h}", ok)
                    if h in it.exp:
                        e = it.exp[h]
                        ok2 = len(e) == len(g)
                        if ok2:
                            for a, b in zip(g, e):
                                b = scalar(b)
                                if isinstance(b, bool) or isinstance(a, bool):
                                    if a is not b:
                                        ok2 = False; break
                                elif isinstance(b, (int, float)):
                                    if not isinstance(a, (int, float)) or not close(float(a), float(b)):
                                        ok2 = False; break
                                elif a != b:
                                    ok2 = False; break
                        check(name, bl, f"equals source table: {h}", ok2)
    wb.close()


# ----------------------------------------------------------------------------------------------
# sheet definitions: copies of v3
# ----------------------------------------------------------------------------------------------
def whole(part, sheet, **kw):
    blocks = v3_blocks(part)
    return Raw(sheet, None, part, 0, blocks[-1]["end"], **kw)


SHEETS = []   # (name, items)
V3_ROWS = {}


def add(name, items):
    SHEETS.append((name, items))


# ----------------------------------------------------------------------------------------------
# R22 (2026-12-09): blocks added after the final pre-submission check of the package . The builder runs as the stage-3
# copy (Analysis/2026-10-20_doublet_reanalysis/rerun/scripts/source_data/), where DR, DS and the counts of the mirror
# exist: mouse-dependent inputs are read from the mirror there and human inputs from the original folder.
# ----------------------------------------------------------------------------------------------
def _r22_mirror(rel):
    g = globals()
    return g["DR"].mirror(rel) if "DR" in g else f"{ROOT}/Analysis/{rel}"


def _r22_orig(rel):
    g = globals()
    return g["DR"].orig(rel) if "DR" in g else f"{ROOT}/Analysis/{rel}"


def _r22_mod(name):
    g = globals()
    return g["DS"].mod(name) if "DS" in g else name


def _r22_lab(t):
    """A set label of the v4 text (Down-113, Up-23) in a value cell: the label of the mirror in the stage-3 copy (drlabel)."""
    return globals().get("drlabel", lambda x: x)(t)


def _r24_perm(a, b):
    """R24 (R-L1-13): two-sided exact permutation p of the difference in means over all splits of the pooled values (70 for 4 and 4)."""
    import itertools
    a = np.asarray(a, float); b = np.asarray(b, float); allv = np.concatenate([a, b]); obs = abs(a.mean() - b.mean())
    d = [abs(allv[list(c)].mean() - np.delete(allv, list(c)).mean()) for c in itertools.combinations(range(len(allv)), len(a))]
    return float(np.mean(np.asarray(d) >= obs - 1e-12))


def _welch(a, b):
    """Two-sided Welch t test: (t, Welch-Satterthwaite degrees of freedom, p)."""
    from scipy.stats import ttest_ind
    r = ttest_ind(np.asarray(a, float), np.asarray(b, float), equal_var=False)
    return float(r.statistic), float(r.df), float(r.pvalue)


R22_MOUSE_MARKERS = [("Near-projecting", ["Tshz2", "Cpne7", "Etv1", "Nxph1"]), ("Intratelencephalic", ["Rorb", "Satb2", "Cux2"]),
                     ("Pyramidal-tract/extratelencephalic", ["Fezf2", "Bcl11b", "Crym", "Npr3"]), ("Corticothalamic", ["Syt6", "Foxp2", "Tle4"]),
                     ("Population marker", ["Htr2c"])]
R22_CORTICOFUGAL = ["Fezf2", "Bcl11b", "Crym", "Pcp4", "Foxp2", "Bhlhe22", "Slc30a3", "Tle4", "Hcn1"]


def r22_fig3c():
    """R-L1-10, R-L3-17, R-L3-18: detection of every mouse marker of Supplementary Table 1 per PN_L6_Htr2c sub-cluster and the
    share of the corticofugal panel score carried by each panel gene (per-nucleus tables of the sub-clustering)."""
    S = "Fig. 3"
    mk = rd(_r22_mirror("2026-09-03_full_reaudit/K_pb_modules/data/PN_L6_Htr2c_subclusters_markers_modules.csv"))
    ex = rd(_r22_mirror("2026-09-03_full_reaudit/K_pb_modules/data/PN_L6_Htr2c_extra_genes.csv"))
    check(S, "C", "R22: the two per-nucleus tables list the same nuclei in the same order", list(mk.cell) == list(ex.cell) and list(mk.subcluster) == list(ex.subcluster))
    def col(g):
        return mk["g_" + g] if ("g_" + g) in mk.columns else ex[g]
    cf = pd.DataFrame({g: col(g).values for g in R22_CORTICOFUGAL})
    check(S, "C", "R22: the corticofugal panel score is the mean of its nine genes", np.allclose(cf.mean(axis=1).values, mk.corticofugal_paper.values))
    classes = {}
    for cl, gs in R22_MOUSE_MARKERS:
        for g in gs:
            classes.setdefault(g, []).append(cl)
    for g in R22_CORTICOFUGAL:
        classes.setdefault(g, []).append("Corticofugal panel")
    genes = [g for cl, gs in R22_MOUSE_MARKERS for g in gs] + [g for g in R22_CORTICOFUGAL if not any(g in gs for _, gs in R22_MOUSE_MARKERS)]
    rows = []
    for sc in sorted(mk.subcluster.unique()):
        m = (mk.subcluster == sc).values
        tot = float(cf[m].mean().sum())
        for g in genes:
            v = col(g).values[m]
            rows.append(dict(sc=f"sc{int(sc)}", n=int(m.sum()), g=g, cls="; ".join(classes[g]), k=int((v > 0).sum()), pct=100.0 * float((v > 0).mean()),
                             share=(100.0 * float(cf[g].values[m].mean()) / tot) if g in R22_CORTICOFUGAL else None,
                             score=float(mk.corticofugal_paper.values[m].mean())))
    r = pd.DataFrame(rows)
    cols = [("Sub-cluster", L(r.sc), "PN_L6_Htr2c sub-cluster."), ("Nuclei", L(r.n), "Nuclei of the sub-cluster."), ("Marker", L(r.g), "Mouse marker of Supplementary Table 1."),
            ("Marker class (Supplementary Table 1)", L(r.cls), "Class or classes under which the marker is listed."),
            ("Nuclei with at least one count", L(r.k), "Nuclei of the sub-cluster with at least one count of the marker."),
            ("Nuclei with at least one count (%)", L(r.pct), "Percentage of the sub-cluster."),
            ("Share of the corticofugal panel score (%)", L(r.share), "Mean expression of the gene divided by the sum over the nine panel genes, in the sub-cluster (panel genes only)."),
            ("Corticofugal panel score, sub-cluster mean", L(r.score), "Mean over the nuclei of the per-nucleus panel score (mean of the nine genes' log-normalized expression).")]
    exp = {"Nuclei with at least one count": [int((col(g).values[(mk.subcluster == int(s[2:])).values] > 0).sum()) for s, g in zip(r.sc, r.g)]}
    return [NB(S, "C", "Fig. 3C (continued). One row per PN_L6_Htr2c sub-cluster and mouse marker of Supplementary Table 1: nuclei with at least one count, and the share of the corticofugal panel score carried by each panel gene (not drawn). Unit: nuclei. Fam84b (current symbol Lratd2) is not in the per-nucleus marker tables and is not listed.",
               cols, "nuclei", "descriptive (no test)", exp=exp,
               source="2026-09-03_full_reaudit/K_pb_modules/data/PN_L6_Htr2c_subclusters_markers_modules.csv; PN_L6_Htr2c_extra_genes.csv", row_unit="one row per sub-cluster and marker", status="new (not drawn)")]


ORGANOID_PANEL = [("Radial glia", ["HES1", "HES5", "FABP7", "SOX2", "VIM", "PAX6", "NES", "SLC1A3"]), ("Outer radial glia", ["HOPX", "MOXD1", "TNC", "PTPRZ1"]),
                  ("Cycling progenitors", ["ASPM", "MKI67", "TOP2A", "CENPF"]), ("Intermediate progenitors", ["EOMES", "NEUROG2", "PPP1R17", "NEUROG1"]),
                  ("Newborn neurons", ["NEUROD2", "NEUROD6", "NEUROD4"]), ("Upper-layer projection neurons", ["CUX1", "CUX2", "SATB2", "POU3F2", "LHX2"]),
                  ("Layer 4 projection neurons", ["RORB", "FOXP1"]), ("Layer 5 projection neurons", ["FEZF2", "BCL11B", "ETV1", "CRYM"]),
                  ("Layer 6 projection neurons", ["FOXP2", "TBR1", "TLE4", "NR4A2"]), ("Inhibitory neurons", ["GAD1", "GAD2", "DLX1", "DLX2", "SLC32A1"]),
                  ("Astrocytes", ["GFAP", "AQP4", "S100B", "AGT", "ALDH1L1", "SLC1A2"]), ("Oligodendrocytes", ["OLIG1", "OLIG2", "MBP", "MOG", "PLP1"]),
                  ("Oligodendrocyte precursors", ["PDGFRA", "CSPG4"]), ("Endothelial cells", ["CLDN5", "PECAM1"]), ("Pericytes", ["PDGFRB", "RGS5"]),
                  ("Microglia", ["CX3CR1", "P2RY12", "AIF1", "C1QC"]), ("Choroid plexus", ["TTR", "CLIC6"]), ("Cajal-Retzius cells", ["RELN", "NHLH2"])]


def r22_fig2d():
    """R-L1-51: mean expression of the 68 organoid annotation markers per Seurat cluster (the ranking behind Supplementary Table 1, footnote e)."""
    S = "Fig. 2"
    a = rd(_r22_orig("2026-12-07_organoid_D84_regional/F2_noD84/F2_avgexpr_per_cluster.csv"), index_col=0)
    cls = {g: c for c, gs in ORGANOID_PANEL for g in gs}
    genes = [g for _, gs in ORGANOID_PANEL for g in gs]
    check(S, "D", "R22: the average-expression table holds the 68 markers of Supplementary Table 1", sorted(a.index) == sorted(genes), str(sorted(set(genes) ^ set(a.index))))
    clusters = [c for c in a.columns]
    rank1 = a["1"].rank(ascending=False, method="first").astype(int)
    top = a.idxmax(axis=1)
    cols = [("Marker", genes, "Organoid annotation marker of Supplementary Table 1."), ("Marker class", [cls[g] for g in genes], "Class of Supplementary Table 1.")]
    cols += [(f"Seurat cluster {c}", L(a.loc[genes, c]), f"Mean normalized expression of the marker in Seurat cluster {c}.") for c in clusters]
    cols += [("Rank in Seurat cluster 1 (NewbornN_DeepPN)", L(rank1.loc[genes]), "Rank of the marker among the 68 by mean expression in cluster 1 (1 = highest)."),
             ("Seurat cluster with the highest mean", [f"Seurat cluster {top[g]}" for g in genes], "Cluster where the marker has its highest mean expression.")]
    check(S, "D", "R22: NEUROD6 and BCL11B are highest in Seurat cluster 1", top["NEUROD6"] == "1" and top["BCL11B"] == "1")
    return [NB(S, "D", "Fig. 2D (continued). One row per organoid annotation marker of Supplementary Table 1: mean normalized expression (counts per 10,000; Seurat AverageExpression of the LogNormalize data, averaged in linear space) in each of the 19 Seurat clusters of the analysis without 28126_D84 (not drawn). Unit: cells.",
               cols, "cells", "descriptive (no test)", exp={"Seurat cluster 1": L(rd(_r22_orig("2026-12-07_organoid_D84_regional/F2_noD84/F2_avgexpr_per_cluster.csv"), index_col=0).loc[genes, "1"])},
               source="2026-12-07_organoid_D84_regional/F2_noD84/F2_avgexpr_per_cluster.csv", row_unit="one row per marker", status="new (not drawn)")]


def r22_fig4d():
    """R-L4-07, R-L6-06: per-animal module means per cell type behind Fig. 4d, and the Welch test per cell type with its degrees of freedom."""
    S = "Fig. 4"
    mod = _r22_mod("CW_Down113")
    agg = rd(_r22_mirror("2026-09-03_full_reaudit/K_pb_modules/data/per_animal_celltype_modules.csv"))
    ok = agg.groupby("celltype").n_cells.min(); nan_ = agg.groupby("celltype").Sample.nunique()
    cts = [c for c in ok.index if ok[c] >= 20 and nan_[c] == 12]
    g4 = rt(f"{RES}/LA/G4_celltype_steps.tsv"); g4 = g4[g4.set == mod].set_index("celltype")
    check(S, "D", "R22: cell types with at least 20 nuclei in every animal equal the drawn cell types", sorted(cts) == sorted(g4.index), str(sorted(set(cts) ^ set(g4.index))))
    order = list(g4.sort_values("step140", kind="stable").index)[::-1]
    pa, tw = [], []
    for c in order:
        s = agg[agg.celltype == c].copy()
        k = float(s.loc[s.Condition == "WT", mod].mean())
        s["o"] = s.Condition.map({"WT": 0, "mdx23": 1, "mdx52": 2}); s = s.sort_values(["o", "Sample"])
        for r_ in s.itertuples():
            pa.append(dict(c=c, a=r_.Sample, g=r_.Condition, n=int(r_.n_cells), raw=float(getattr(r_, mod)), wt1=float(getattr(r_, mod)) / k))
        t_, df_, p_ = _welch(s.loc[s.Condition == "mdx23", mod], s.loc[s.Condition == "mdx52", mod])
        check(S, "D", f"R22: {c}: Welch p recomputed from the animal means equals G4_celltype_steps.tsv", close(p_, float(g4.loc[c, "welch_p_23_vs_52"]), 1e-9))
        st140 = (s.loc[s.Condition == "mdx23", mod].mean() - s.loc[s.Condition == "mdx52", mod].mean()) / k
        check(S, "D", f"R22: {c}: Dp140-loss step recomputed from the animal means", close(float(st140), float(g4.loc[c, "step140"]), 1e-9))
        tw.append(dict(c=c, t=t_, df=df_, p=p_))
    pa = pd.DataFrame(pa); tw = pd.DataFrame(tw)
    items = [NB(S, "D", "Fig. 4D (continued). One row per cell type and animal: animal mean of the Down-113 module in each drawn cell type, raw and scaled to the WT mean of the cell type (the values behind the steps and whiskers; not drawn). Unit: animals.",
                [("Cell type", L(pa.c), "Cell type of the panel (top to bottom)."), ("Animal", L(pa.a), "Animal."), ("Genotype", L(pa.g), "WT, mdx23 or mdx52."),
                 ("Nuclei of the cell type in the animal", L(pa.n), "Nuclei that enter the animal mean."),
                 ("Down-113 module, raw animal mean", L(pa.raw), "Mean of the per-nucleus module score over the nuclei of the cell type in the animal."),
                 ("Down-113 module, WT mean of the cell type = 1", L(pa.wt1), "Animal mean divided by the mean of the four WT animals of the cell type.")],
                "animals (4 per genotype)", "none", exp={"Cell type": L(pa.c)},
                source="2026-09-03_full_reaudit/K_pb_modules/data/per_animal_celltype_modules.csv (the input of G4_celltype_steps.tsv)", row_unit="one row per cell type and animal", status="new (not drawn)"),
             NB(S, "D", "Fig. 4D (continued). One row per cell type: two-sided Welch t test of the animal means, mdx23 against mdx52, with the Welch–Satterthwaite degrees of freedom (not drawn). Unit: animals (4 per genotype).",
                [("Cell type", L(tw.c), "Cell type."), ("Welch t", L(tw.t), "t statistic, mdx23 against mdx52."), ("Degrees of freedom (Welch–Satterthwaite)", L(tw.df), "Degrees of freedom of the Welch test."),
                 ("p value, two-sided", L(tw.p), "Equal to the Welch p value of the first block.")],
                "animals (4 per genotype)", "Welch t test", exp={"p value, two-sided": [float(g4.loc[c, "welch_p_23_vs_52"]) for c in tw.c]},
                source="recomputed from the block above; p checked against G4_celltype_steps.tsv", row_unit="one row per cell type", status="new (not drawn)")]
    return items


def r22_s6():
    """R-L1-16: HTR2C mean expression (counts per 10,000) and TSHZ2 and FEZF2 detection per subclass in the three atlases (values of the legend)."""
    S = "Supplementary Fig. 6"
    base = "2026-09-03_full_reaudit/F_allen_htr2c/aggregated"
    spec = [("SEA-AD MTG (human)", f"{base}/SEAAD_by_subclass.csv", "Subclass", "HTR2C", "TSHZ2", "FEZF2"),
            ("Allen whole human brain, neocortex", f"{base}/WHB_neocortex_by_supercluster.csv", "supercluster", "HTR2C", "TSHZ2", "FEZF2"),
            ("Allen whole mouse brain, isocortex", f"{base}/WMB_isocortex_by_subclass.csv", "subclass", "Htr2c", "Tshz2", "Fezf2")]
    rows = []
    for atlas, path, key, h, t, f in spec:
        d = rd(_r22_orig(path))
        for r_ in d.itertuples(index=False):
            r_ = r_._asdict()
            rows.append(dict(atlas=atlas, unit=r_[key], n=int(r_["n_cells"]), hp=float(r_[f"{h}_pct_pos"]), hm=float(r_[f"{h}_mean_cp10k"]),
                             tp=float(r_[f"{t}_pct_pos"]), fp=float(r_[f"{f}_pct_pos"])))
    r = pd.DataFrame(rows)
    def val(a, u, c):
        return float(r[(r.atlas == a) & (r.unit == u)][c].iloc[0])
    check(S, "", "R22: legend values (21.7 and 20.6 counts per 10,000; TSHZ2 99.9% and FEZF2 64% in human, 99.9% and 85% in mouse NP)",
          (round(val(spec[0][0], "L5/6 NP", "hm"), 1), round(val(spec[1][0], "Deep-layer near-projecting", "hm"), 1), round(val(spec[1][0], "Deep-layer near-projecting", "tp"), 1),
           round(val(spec[1][0], "Deep-layer near-projecting", "fp")), round(val(spec[2][0], "032 L5 NP CTX Glut", "tp"), 1), round(val(spec[2][0], "032 L5 NP CTX Glut", "fp"))) == (21.7, 20.6, 99.9, 64, 99.9, 85))
    return [NB(S, "", "Supplementary Fig. 6 (continued). One row per subclass (SEA-AD and whole mouse brain) or supercluster (whole human brain): mean HTR2C expression and the percentages of cells with at least one HTR2C, TSHZ2 and FEZF2 UMI, all cells of the atlas pooled (values given in the legend; not drawn); subclasses and superclusters with at least 20 annotated cells, atlas totals in Supplementary Data 11. Unit: cells.",   # R24 (R-L1-07): build key 11 = final Supplementary Data 15
               [("Atlas", L(r.atlas), "Reference atlas."), ("Subclass or supercluster", L(r.unit), "Annotation level of the atlas."), ("Cells", L(r.n), "Cells of the subclass or supercluster."),
                ("HTR2C+ cells (%)", L(r.hp), "Cells with at least one HTR2C (human) or Htr2c (mouse) UMI, pooled over donors."),
                ("HTR2C mean expression (counts per 10,000)", L(r.hm), "Mean over the cells of the HTR2C counts per 10,000 UMIs."),
                ("TSHZ2+ cells (%)", L(r.tp), "Cells with at least one TSHZ2 (Tshz2) UMI."), ("FEZF2+ cells (%)", L(r.fp), "Cells with at least one FEZF2 (Fezf2) UMI.")],
               "cells", "descriptive (no test)", exp={"Cells": L(r.n)},
               source=f"{base}/SEAAD_by_subclass.csv; WHB_neocortex_by_supercluster.csv; WMB_isocortex_by_subclass.csv", row_unit="one row per atlas and subclass", status="new (not drawn)")]


def r22_s8c():
    """R-L1-11: donor means of the two module scores and the donor-level tests of the Supplementary Fig. 8c legend."""
    from scipy.stats import mannwhitneyu, kruskal
    S = "Supplementary Fig. 8"
    s = rt(f"{RES}/LB1/g14_brainspan_samples.tsv")
    dt = rt(f"{RES}/LB1/g14_brainspan_donor_tests.tsv")
    dm = s.groupby("donor_id").agg(age=("age", "first"), pcw=("pcw", "first"), period=("period", "first"), epoch=("epoch", "first"), n=("pcw", "size"),
                                   down=("Down_MGIstrict", "mean"), up=("Up_MGIstrict", "mean")).reset_index().sort_values(["pcw", "donor_id"]).reset_index(drop=True)
    dm["prenatal"] = dm.pcw < 40
    EPN = {"early_fetal": "early fetal", "later_fetal": "later fetal", "postnatal": "postnatal"}   # R23 (RV-42): display names of the epochs
    rows = []
    for nm, c, key in [("Down-113", "down", "Down_MGIstrict"), ("Up-23", "up", "Up_MGIstrict")]:
        mw = mannwhitneyu(dm.loc[~dm.prenatal, c], dm.loc[dm.prenatal, c], alternative="two-sided")
        kw = kruskal(*[dm.loc[dm.epoch == e, c] for e in ["early_fetal", "later_fetal", "postnatal"]])
        ref = dt[dt.module == key].set_index(dt[dt.module == key].test.str.split(",").str[0])
        check(S, "C", f"R22: {key}: Mann-Whitney and Kruskal-Wallis recomputed from the donor means equal g14_brainspan_donor_tests.tsv",
              close(float(mw.pvalue), float(ref.loc["Mann-Whitney two-sided", "p"]), 1e-9) and close(float(kw.pvalue), float(ref.loc["Kruskal-Wallis", "p"]), 1e-9))
        adult = dm.loc[dm.period.str.startswith("adult"), c]
        nm = _r22_lab(nm)
        rows += [dict(m=nm, t="Two-sided Mann-Whitney U, postnatal against prenatal donors", n=f"{int((~dm.prenatal).sum())} postnatal, {int(dm.prenatal.sum())} prenatal", st="U", v=float(mw.statistic), p=float(mw.pvalue)),
                 dict(m=nm, t="Kruskal-Wallis across three epochs (early fetal, later fetal, postnatal)", n=" / ".join(f"{EPN[e]} {int((dm.epoch == e).sum())}" for e in ["early_fetal", "later_fetal", "postnatal"]), st="H (2 degrees of freedom)", v=float(kw.statistic), p=float(kw.pvalue)),
                 dict(m=nm, t="Adult-period mean of the donor means (donors weighted equally)", n=f"{len(adult)} adult donors", st="mean", v=float(adult.mean()), p=None)]
    t = pd.DataFrame(rows)
    return [NB(S, "C", "Supplementary Fig. 8C (continued). One row per BrainSpan donor: mean of the sample scores of the Down-113 and Up-23 modules over the neocortical samples of the donor (the unit of the tests; not drawn). Unit: donors.",
               [("Donor", L(dm.donor_id), "BrainSpan donor identifier."), ("Age", L(dm.age), "Age as reported by BrainSpan."), ("Post-conception weeks", L(dm.pcw), "Age converted to post-conception weeks."),
                ("Developmental period", [re.sub(r"(\d)-(\d)", "\\1–\\2", x) for x in L(dm.period)], "Period of the donor."), ("Epoch", [EPN[x] for x in L(dm.epoch)], "Epoch of the Kruskal-Wallis test."), ("Prenatal (below 40 post-conception weeks)", L(dm.prenatal), "Group of the Mann-Whitney test."),
                ("Samples of the donor", L(dm.n), "Neocortical samples averaged."), ("Down-113 module score, donor mean", L(dm.down), "Mean of the sample scores of the donor."),
                ("Up-23 module score, donor mean", L(dm.up), "Mean of the sample scores of the donor.")],
               "donors (42)", "none", exp={"Samples of the donor": [int((s.donor_id == d).sum()) for d in dm.donor_id]},
               source="results/LB1/g14_brainspan_samples.tsv", row_unit="one row per donor", status="new (not drawn)"),
            NB(S, "C", "Supplementary Fig. 8C (continued). Donor-level tests of the legend, computed from the block above (not drawn). Unit: donors.",
               [("Module", L(t.m), "Gene set."), ("Test", L(t.t), "Test or summary."), ("Donors", L(t.n), "Donors in each group."), ("Statistic", L(t.st), "Name of the statistic."),
                ("Value", L(t.v), "Value of the statistic or of the mean."), ("p value", L(t.p), "Two-sided p value (empty for the mean).")],
               "donors (42)", "Mann-Whitney U test, two-sided; Kruskal-Wallis test", exp={"p value": L(t.p)},
               source="recomputed from the donor means; checked against results/LB1/g14_brainspan_donor_tests.tsv", row_unit="one row per module and test", status="new (not drawn)")]


def r22_s11():
    """R-L1-50, R-L2-41, R-L3-24, R-L2-39: genome-wide edgeR-QLF and nucleus-level mixed-model calls behind the Supplementary Fig. 12b, c
    legend and the Results (Spearman rho with DESeq2, direction split, overlap with the cell-wise set, minimum q)."""
    from scipy.stats import spearmanr
    S = "Supplementary Fig. 11"
    cw = set(canon136().gene)
    e = rd(_r22_mirror("2026-06-19_additional_9_analyses/passA/A1_edgeR_QLF_mdx23_vs_mdx52.csv"))
    n = rd(_r22_mirror("2026-06-19_additional_9_analyses/passA/A2_NEBULA_mdx23_vs_mdx52.csv"))
    pb = rd(PBCSV)
    pbset = set(pb.gene[pb.padj < 0.05])
    check(S, "A", "R22: membership flags of the edgeR table equal the cell-wise set", set(e.gene[e.in_new_signature]) == (cw & set(e.gene)))
    m = e.merge(pb[["gene", "log2FoldChange"]], on="gene", how="inner")
    check(S, "A", "R22: every gene tested by edgeR has a DESeq2 estimate", len(m) == len(e))
    rho = float(spearmanr(m.logFC, -m.log2FoldChange)[0])
    sig = e[(e.FDR < 0.05) & (e.logFC.abs() > 0.25)].sort_values("FDR", kind="stable").reset_index(drop=True)
    st = [("Genes tested after filterByExpr", len(e)), ("Called at FDR<0.05 and |log2 fold change|>0.25", len(sig)), ("Of which lower in mdx52", int((sig.logFC < 0).sum())),
          ("Of which higher in mdx52", int((sig.logFC > 0).sum())), ("Of which in the 136-gene cell-wise set", int(sig.gene.isin(cw).sum())),
          ("Of which among the pseudo-bulk DESeq2 genes (padj<0.05)", int(sig.gene.isin(pbset).sum())),
          ("Spearman rho, edgeR against DESeq2 log2 fold change (mdx52 against mdx23), all genes tested", rho)]
    items = [NB(S, "A", "Supplementary Fig. 11A (continued). One row per gene called by edgeR-QLF (FDR<0.05, |log2 fold change|>0.25), mdx52 against mdx23 in PN_L6_Htr2c, with its membership in the cell-wise set and among the pseudo-bulk DESeq2 genes (not drawn). Unit: animals (pseudo-bulk samples).",
                [("Gene", L(sig.gene), "Mouse gene."), ("log2 fold change, mdx52 against mdx23", L(sig.logFC), "edgeR logFC (negative = lower in mdx52)."), ("log2 counts per million", L(sig.logCPM), "edgeR logCPM."),
                 ("Quasi-likelihood F", L(sig.F), "edgeR QLF statistic."), ("p value", L(sig.PValue), "edgeR p value."), ("FDR", L(sig.FDR), "Benjamini-Hochberg FDR over the genes tested."),
                 ("In the 136-gene cell-wise set", L(sig.gene.isin(cw)), "True for genes of the cell-wise set."),
                 ("Among the pseudo-bulk DESeq2 genes", L(sig.gene.isin(pbset)), "True for genes at DESeq2 padj<0.05 in the per-animal pseudo-bulk contrast.")],
                "animals (pseudo-bulk samples, 4 per genotype)", "edgeR quasi-likelihood F test, Benjamini-Hochberg", exp={"Gene": L(sig.gene)},
                source="2026-06-19_additional_9_analyses/passA/A1_edgeR_QLF_mdx23_vs_mdx52.csv; 01_DESeq2_PB_mdx23_vs_mdx52.csv", row_unit="one row per gene", status="new (not drawn)"),
             NB(S, "A", "Supplementary Fig. 11A (continued). Counts and the correlation with DESeq2 given in the legend, computed from the edgeR and DESeq2 tables (not drawn). Unit: genes.",
                [("Quantity", [a for a, _ in st], "Quantity."), ("Value", [float(b) if isinstance(b, float) else int(b) for _, b in st], "Value.")],
                "genes", "Spearman correlation", exp={"Value": [float(b) if isinstance(b, float) else int(b) for _, b in st]},
                source="2026-06-19_additional_9_analyses/passA/A1_edgeR_QLF_mdx23_vs_mdx52.csv; 01_DESeq2_PB_mdx23_vs_mdx52.csv", row_unit="one row per quantity", status="new (not drawn)")]
    c = n[n.converged]
    check(S, "B", "R22: membership flags of the mixed-model table equal the cell-wise set", set(n.gene[n.in_new_signature]) == (cw & set(n.gene)))
    called = c[(c.FDR_converged < 0.05) & (c.log2FC_mdx23_vs_mdx52.abs() > 0.25)].sort_values("FDR_converged", kind="stable").reset_index(drop=True)
    st2 = [("Genes fitted", len(n)), ("Genes converged (codes 1 and -10)", len(c)), ("FDR<0.05 among the converged genes", int((c.FDR_converged < 0.05).sum())),
           ("Of which with |log2 fold change|>0.25", len(called)), ("Of which in the 136-gene cell-wise set", int(called.gene.isin(cw).sum())),
           ("Of which lower in mdx52", int((called.log2FC_mdx23_vs_mdx52 > 0).sum())), ("Minimum FDR", float(c.FDR_converged.min()))]
    items += [NB(S, "B", "Supplementary Fig. 11B (continued). One row per gene called by the nucleus-level mixed model (NEBULA, animal as subject; Benjamini-Hochberg FDR over the converged genes below 0.05 and |log2 fold change|>0.25), mdx52 against mdx23, with its membership in the cell-wise set (not drawn). Unit: nuclei (animal as a random effect).",
                 [("Gene", L(called.gene), "Mouse gene."), ("log2 fold change, mdx52 against mdx23", L(-called.log2FC_mdx23_vs_mdx52), "Negative = lower in mdx52."),
                  ("p value", L(called.p_mdx52), "Wald p value of the mdx52 coefficient (mdx23 as reference)."), ("FDR over the converged genes", L(called.FDR_converged), "Benjamini-Hochberg FDR recomputed over the converged genes."),
                  ("Convergence code", L(called.convergence), "NEBULA convergence code."), ("In the 136-gene cell-wise set", L(called.gene.isin(cw)), "True for genes of the cell-wise set.")],
                 "nuclei (animal as a random effect)", "NEBULA negative binomial mixed model (Wald), Benjamini-Hochberg", exp={"Gene": L(called.gene)},
                 source="2026-06-19_additional_9_analyses/passA/A2_NEBULA_mdx23_vs_mdx52.csv", row_unit="one row per gene", status="new (not drawn)"),
              NB(S, "B", "Supplementary Fig. 11B (continued). Counts and the minimum FDR given in the legend and the text, computed from the mixed-model table (not drawn). Unit: genes.",
                 [("Quantity", [a for a, _ in st2], "Quantity."), ("Value", [float(b) if isinstance(b, float) else int(b) for _, b in st2], "Value.")],
                 "genes", "none", exp={"Value": [float(b) if isinstance(b, float) else int(b) for _, b in st2]},
                 source="2026-06-19_additional_9_analyses/passA/A2_NEBULA_mdx23_vs_mdx52.csv", row_unit="one row per quantity", status="new (not drawn)")]
    return items


def r22_s13():
    """R-L2-42: the genes that differed between ASD and control nuclei of the HTR2C+ layer 5/6 cluster, before the intersection with the universe."""
    S = "Supplementary Fig. 13"
    v = rd(_r22_orig("2026-12-09_mast_rerun/results/velmeshev_2019_HTR2C_subcluster_significant_rerun_R432_MAST1280_noMT.csv"), index_col=0)
    v0 = rd(_r22_orig("2026-04-27_results_inventory/public_gene_lists/Velmeshev_2019_ASD/velmeshev_2019_HTR2C_subcluster_significant.csv"), index_col=0)
    check(S, "A", "R22: every listed gene is marked significant with adjusted p below 0.05 and |log2FC| above 0.25", bool(v.significant.all()) and bool((v.p_val_adj < 0.05).all()) and bool((v.avg_log2FC.abs() > 0.25).all()))
    check(S, "A", "R22: the re-run list holds the genes of the list used by the overlap test, with the same log2 fold changes", set(v.index) == set(v0.index) and np.allclose(v.loc[v0.index, "avg_log2FC"], v0.avg_log2FC, atol=1e-9))
    return [NB(S, "A", "Supplementary Fig. 13A (continued). One row per gene that differed between ASD and control nuclei of the HTR2C+ layer 5/6 cluster of the Velmeshev data (MAST 1.28.0 through Seurat FindMarkers, R 4.3.2 and Seurat 4.3.0.1, nuclei as the unit, mitochondrial genes excluded, Bonferroni-adjusted p below 0.05 and |log2 fold change| above 0.25; the list entered into the overlap test before its intersection with the expressed universe; not drawn). Unit: nuclei. Cell-wise p values treat nuclei as independent.",   # R24 (R-L4-05)
               [("Human gene", [str(x) for x in v.index], "Gene symbol in the human data."), ("Average log2 fold change, control against ASD", L(v.avg_log2FC), "Seurat FindMarkers avg_log2FC with control as ident.1 and ASD as ident.2; positive values are higher in control."),
                ("Fraction of control nuclei expressing", L(v["pct.1"]), "pct.1 (ident.1, control)."), ("Fraction of ASD nuclei expressing", L(v["pct.2"]), "pct.2 (ident.2, ASD)."),
                ("p value", L(v.p_val), "MAST p value."), ("Adjusted p value", L(v.p_val_adj), "Bonferroni-adjusted p value.")],
               "nuclei", "MAST (Seurat FindMarkers), Bonferroni", exp={"Adjusted p value": L(v.p_val_adj)},
               source="2026-12-09_mast_rerun/results/velmeshev_2019_HTR2C_subcluster_significant_rerun_R432_MAST1280_noMT.csv (re-run of 2026-12-09; same 63 genes as the list of the overlap test)", row_unit="one row per gene", status="new (not drawn)")]


def r22_s14():
    """R-L1-30, R-L2-32: STRING protein-protein interaction enrichment of the cell-wise set reported by the STRING API (expected edges, p)."""
    S = "Supplementary Fig. 14"
    a = rt(f"{RES}/LB2/api_concordance.tsv").set_index("set")
    r = a.loc["CW"]
    e = rt(f"{RES}/LB2/S136_edges.tsv"); e = e[e.combined_score >= 0.4]
    check(S, "C", "R22: edges of the API enrichment call equal the local edge table", int(r.api_ppi_enrichment_edges) == len(e) and int(r.n_query) == len(canon136()))
    return [NB(S, "C", "Supplementary Fig. 14C (continued). STRING protein-protein interaction enrichment of the 136 genes reported by the STRING v12.0 API (ppi_enrichment, Mus musculus, combined score at least 0.4, whole-genome background; values given in the legend; not drawn). Unit: genes.",
               [("Query genes", [int(r.n_query)], "Genes submitted."), ("Edges observed", [int(r.api_ppi_enrichment_edges)], "Edges among the query genes."),
                ("Edges expected", [int(r.api_expected_edges)], "Edges expected for a random set of proteins of the same size and degree distribution (STRING)."),
                ("PPI enrichment p value", [("<1×10⁻¹⁶ (API value 0)" if float(r.api_ppi_p) == 0 else float(r.api_ppi_p))], "p value of the STRING API; the API reports 0 below its floor, written here as <1×10⁻¹⁶ (API value 0)."),   # R23 (RV-40)
                ("Edges in the local edge table", [len(e)], "Edges of the network block above.")],
               "genes", "STRING PPI enrichment (API)", exp={"Edges observed": [len(e)]},
               source="results/LB2/api_concordance.tsv (set CW); S136_edges.tsv", row_unit="one row", status="new (not drawn)")]


R22_EXTRA = [("Fig. 2", "D", r22_fig2d), ("Fig. 3", "C", r22_fig3c), ("Fig. 4", "D", r22_fig4d), ("Supplementary Fig. 6", "", r22_s6),
             ("Supplementary Fig. 8", "C", r22_s8c), ("Supplementary Fig. 11", "A", r22_s11), ("Supplementary Fig. 13", "A", r22_s13),
             ("Supplementary Fig. 14", "C", r22_s14)]


def r24_s5b():
    """R24 (R-L1-03): Breslow-Day test of homogeneity of the odds ratios over the cell types of the stratified row of Supplementary Fig. 5B,
    from the per-cell-type table of the copied v3 block (the Cochran-Mantel-Haenszel p of that row is reproduced as a check)."""
    from statsmodels.stats.contingency_tables import StratifiedTable
    S = "Supplementary Fig. 5"
    df = rd(_r22_orig("2026-06-12_server_analysis/fctx_results/01_FCtx1_HTR2C_DP140_celltype_frozen.csv"))
    def t22(sub):
        a_ = int(sub["n_DP140_HTR2C_pos"].sum()); b_ = int(sub["n_HTR2C_pos"].sum()) - a_
        c_ = int(sub["n_DP140"].sum()) - a_; d_ = int(sub["n_total"].sum()) - a_ - b_ - c_
        return np.array([[a_, b_], [c_, d_]])
    strata = [ct for ct in df["celltype"] if (df.loc[df.celltype == ct, "n_HTR2C_pos"].iloc[0] > 0 and df.loc[df.celltype == ct, "n_DP140"].iloc[0] > 0)]
    st = StratifiedTable([t22(df[df.celltype == ct]) for ct in strata])
    check(S, "B", "R24: the strata reproduce the stratified row of the copied block (11 cell types, 7,080 nuclei, Mantel-Haenszel OR 1.5566, p 0.0898)",
          len(strata) == 11 and int(df[df.celltype.isin(strata)].n_total.sum()) == 7080 and close(st.oddsratio_pooled, 1.556576923752102, 1e-12) and close(st.test_null_odds().pvalue, 0.0898411931915215, 1e-12))
    bd = st.test_equal_odds()
    check(S, "B", "R24: Breslow-Day p of the legend (0.46)", round(float(bd.pvalue), 2) == 0.46, str(bd.pvalue))
    return [NB(S, "B", "Supplementary Fig. 5B (continued). Breslow–Day test of homogeneity of the odds ratios over the 11 cell types of the stratified row (FCtx1, published PacBio calls; without the Tarone adjustment; value given in the legend; not drawn). Unit: nuclei.",
               [("comparison", ["all nuclei, stratified by cell type"], "Row of the block above."), ("strata", [len(strata)], "Cell types with at least one HTR2C+ and one Dp140+ nucleus."),
                ("test", ["Breslow–Day test of homogeneity of the odds ratios"], "Test."), ("chi-square statistic", [float(bd.statistic)], "Breslow–Day statistic."),
                ("degrees of freedom", [len(strata) - 1], "Strata minus one."), ("p", [float(bd.pvalue)], "p value of the chi-square distribution.")],
               "nuclei", "Breslow–Day test", exp={"strata": [11], "p": [float(StratifiedTable([t22(df[df.celltype == ct]) for ct in strata]).test_equal_odds().pvalue)]},
               source="2026-06-12_server_analysis/fctx_results/01_FCtx1_HTR2C_DP140_celltype_frozen.csv (the table of the copied block)", row_unit="one row per test", status="new (not drawn)")]


R24_EXTRA = [("Supplementary Fig. 5", "B", r24_s5b)]


def r22_extend():
    """Insert the R22 blocks after the last block of their panel (at the end of the sheet when the panel lies in a copied
    multi-panel block; finalize_supp_files_v4.py orders the blocks of a re-lettered sheet by the final letters)."""
    for name, panel, fn in R22_EXTRA + R24_EXTRA:   # R24 (2026-12-10): one more block
        items = next(it for n_, it in SHEETS if n_ == name)
        new = fn()
        panels = {x.panel for x in new}
        assert panel in panels, (name, panel, panels)
        pos = [i for i, it in enumerate(items) if it.kind == "new" and it.panel in panels or it.kind == "raw" and it.panel in panels]
        at = (max(pos) + 1) if pos else len(items)
        items[at:at] = new


def build_sheets():
    add("Fig. 1", [whole("Fig1", "Fig. 1")])
    add("Fig. 2", [whole("Fig2", "Fig. 2")])
    add("Fig. 3", fig3_items())
    add("Fig. 4", fig4_items())
    add("Fig. 5", fig5_items())
    add("Fig. 6", [whole("DR:Fig6", "Fig. 6")])
    add("Fig. 7", fig7_items())
    for n in range(1, 23):   # R6 2026-10-13: build key 22 (gradient of DP140 detection against the steps)
        nm = f"Supplementary Fig. {n}"
        if n in (1, 2, 3, 4, 5, 6, 9, 16, 18):   # 17: heatmap version since R10 (2026-10-14), s17_items
            add(nm, [whole(("DR:" if n in (9, 16, 18) else "") + f"SuppFig{n}", nm)])
        else:
            add(nm, {7: s7_items, 8: s8_items, 10: s10_items, 11: s11_items, 12: s12_items, 13: s13_items, 14: s14_items, 15: s15_items,
                     17: s17_items, 19: s19_items, 20: s20_items, 21: s21_items, 22: s22_items}[n]())
    r22_extend()   # R22 (2026-12-09): blocks added after the final pre-submission check


def s19_items():
    nm = "Supplementary Fig. 19"
    pre = lambda L: f"Supplementary Fig. 19{L}"
    spec = [(L_, "DR:Fig3") + bspan("DR:Fig3", i_) for L_, i_ in [("A", 0), ("B", 1), ("B", 2), ("C", 3), ("C", 4), ("D", 5), ("D", 6), ("D", 7)]]
    # 2026-09-29: E and F are redrawn as the same-format pairs of Fig. 4B and 4C (steps, then the module per animal; Fig. 4E and 4F since revision round 5).
    # E keeps the v3 block of the steps (v3 Fig. 4c); F is a new block, as the redrawn panel shows the mean of the animal
    # values (bars) and marks the animals with fewer than 5 nuclei, which the v3 block of the module (v3 Fig. 4b) does not hold.
    items = [Raw(nm, L, part, c0, c1, mode="supp", newprefix=pre(L), stat_unit="", test="") for L, part, c0, c1 in spec]
    return items + subcluster_step_blocks(nm, "E", PBMOD, f"animal-level Down-{NPBD}", "Supplementary Fig. 19E") + per_animal_blocks(nm, "F", PBMOD, f"animal-level Down-{NPBD}", "Supplementary Fig. 19F", status="new")


def subcluster_step_blocks(S, letter, mod, name, prefix):
    """Stage 3 B1: a panel in the format of Fig. 4E (steps per sub-cluster) for module mod, from G5_subcluster_steps.tsv (the input of the R17
    panel copy plot_fig4b_cw_subcluster_steps.py --module PB_Down31). Replaces the copy of the v3 block of v3 Fig. 4c."""
    st = rt(f"{RES}/LA/G5_subcluster_steps.tsv"); st = st[st.set == mod].set_index("subcluster").loc[SUB].reset_index()
    sr = rt(f"{RES}/LA/G5_subcluster_steps.tsv"); sr = sr[sr.set == mod].set_index("subcluster")
    spec = [(h, c, d) for h, c, d in SUBSTEP_SPEC]
    cols = [("Sub-cluster", L(st.subcluster), "Sub-cluster of PN_L6_Htr2c.")] + [(h, L(st[c]), d) for h, c, d in spec]
    exp = {"Sub-cluster": SUB}
    for h, c, d in spec:
        exp[h] = [sr.loc[k, c] for k in SUB]
    check(S, letter, "nuclei per sub-cluster equal those of the per-animal table", all(int(sr.loc[k, f"n_nuclei_{g}"]) == int(PA_SUB.loc[(PA_SUB.subcluster == k) & (PA_SUB.Condition == g), "n_nuclei"].sum()) for k in SUB for g in GT))
    return [NB(S, letter, f"{prefix}. One row per PN_L6_Htr2c sub-cluster: genotype steps of the {name} module from pooled nuclei (bars) and with animals weighted equally (diamonds), with leave-one-animal-out ranges (whiskers). Unit: animals for the diamonds and whiskers, nuclei for the bars. No test is drawn. " + NOTE_CW,
               cols, "nuclei (bars); animals (diamonds, whiskers)", "none drawn", exp=exp, source="results/LA/G5_subcluster_steps.tsv", row_unit="one row per sub-cluster", status="new")]


def per_animal_blocks(S, letter, mod, name, prefix, status="new"):
    """Blocks of a panel in the format of Fig. 4F (module per animal and sub-cluster, bars = mean of the animal values)."""
    sub = ["sc0", "sc1", "sc2", "sc3"]; gt = ["WT", "mdx23", "mdx52"]
    V = f"{mod}_eqWT_units"
    sr = rt(f"{RES}/LA/G5_subcluster_steps.tsv"); sr = sr[sr.set == mod].set_index("subcluster")
    p = rt(f"{RES}/LA/G5_subcluster_per_animal.tsv")
    p["s_ord"] = p.subcluster.map({s: i for i, s in enumerate(sub)}); p["c_ord"] = p.Condition.map({c: i for i, c in enumerate(gt)})
    p = p.sort_values(["s_ord", "c_ord", "Sample"], kind="stable").reset_index(drop=True)
    assert len(p) == 48
    pr = rt(f"{RES}/LA/G5_subcluster_per_animal.tsv")
    key = {(a, b): (n, l, v) for a, b, n, l, v in zip(pr.subcluster, pr.Sample, pr.n_nuclei, pr.lt5_nuclei, pr[V])}
    drawn = p[V].notna()
    hollow = p.lt5_nuclei.astype(str).str.lower().eq("true") & drawn
    check(S, letter, "drawn points are the animals with nuclei in the sub-cluster; hollow points those with fewer than 5", (drawn == (p.n_nuclei > 0)).all() and (hollow == ((p.n_nuclei > 0) & (p.n_nuclei < 5))).all(), f"{int(hollow.sum())} of {int(drawn.sum())}")
    cols = [("Sub-cluster", L(p.subcluster), "Sub-cluster of PN_L6_Htr2c."), ("Animal", L(p.Sample), "Animal identifier."), ("Genotype", L(p.Condition), "WT, mdx23 or mdx52."),
            ("Nuclei of the animal in the sub-cluster", L(p.n_nuclei), "Nuclei of the animal that fall in the sub-cluster."),
            ("Fewer than 5 nuclei", L(p.lt5_nuclei.astype(str).str.lower().eq("true")), "True when the animal has fewer than 5 nuclei in the sub-cluster (hollow point)."),
            (f"{name[0].upper() + name[1:]} module, WT mean = 1 within sub-cluster (y)", L(p[V]), "Animal mean of the module score divided by the mean of the WT animal means of the sub-cluster; empty where the animal has no nucleus in the sub-cluster (point not drawn)."),
            ("Drawn as a point", L(drawn), "True when the animal has a value in the sub-cluster.")]
    expc = {"Sub-cluster": p.subcluster.tolist(), "Animal": p.Sample.tolist(),
            "Nuclei of the animal in the sub-cluster": [key[(a, b)][0] for a, b in zip(p.subcluster, p.Sample)],
            f"{name[0].upper() + name[1:]} module, WT mean = 1 within sub-cluster (y)": [key[(a, b)][2] for a, b in zip(p.subcluster, p.Sample)],
            "Drawn as a point": [not math.isnan(key[(a, b)][2]) for a, b in zip(p.subcluster, p.Sample)]}
    items = [NB(S, letter, f"{prefix}. One row per sub-cluster and animal: {name} module in PN_L6_Htr2c, WT mean = 1 within the sub-cluster (points; " + f"{int(drawn.sum())} drawn of {len(p)} rows). Unit: animals. No test is drawn. The horizontal jitter of the points is random and is not tabulated.",
                cols, "animals", "none drawn", exp=expc, source="results/LA/G5_subcluster_per_animal.tsv", row_unit="one row per sub-cluster and animal", status=status)]
    bars = p[drawn].groupby(["subcluster", "Condition"])[V].agg(["count", "mean"]).reset_index()
    bars["s_ord"] = bars.subcluster.map({s: i for i, s in enumerate(sub)}); bars["c_ord"] = bars.Condition.map({c: i for i, c in enumerate(gt)})
    bars = bars.sort_values(["s_ord", "c_ord"]).reset_index(drop=True)
    assert len(bars) == 12
    eq = {"WT": lambda k: 1.0, "mdx23": lambda k: sr.loc[k, "eqwt_mdx23"], "mdx52": lambda k: sr.loc[k, "eqwt_mdx52"]}
    for k, c, m in zip(bars.subcluster, bars.Condition, bars["mean"]):
        check(S, letter, f"bar mean equals the equal-weight mean of the steps table ({k}, {c})", close(m, eq[c](k), 1e-9), f"{m} vs {eq[c](k)}")
    items.append(NB(S, letter, f"{prefix} (continued). Bars: mean of the animal values per sub-cluster and genotype.",
                    [("Sub-cluster", L(bars.subcluster), "Sub-cluster."), ("Genotype", L(bars.Condition), "Genotype."),
                     ("Animals drawn", L(bars["count"]), "Animals with a point in the group."),
                     ("Mean of the animal values (bar)", L(bars["mean"]), "Mean of the drawn points (bar height).")],
                    "animals", "none", exp={"Mean of the animal values (bar)": [eq[c](k) for k, c in zip(bars.subcluster, bars.Condition)]},
                    source="results/LA/G5_subcluster_steps.tsv (eqwt_mdx23, eqwt_mdx52)", row_unit="one row per sub-cluster and genotype", status=status))
    return items


S20A_SRC = DR.mirror("2026-09-24_mgi_strict_orthology/results/class_tests_A_matched_draws20000.tsv")
S20A_TEST = ("two-sided Wilcoxon rank-sum test against all other expressed genes (left); one-sided empirical p value over "
             "expression-matched random sets (right)")


def s20_items():
    nm = "Supplementary Fig. 20"
    spec = [(L_, "DR:Fig5") + bspan("DR:Fig5", i_) for L_, i_ in [("A", 0), ("B", 1), ("B", 2), ("C", 3), ("C", 4), ("C", 5)]]
    # R6 2026-10-13: panel A draws the class mean minus rest of the Wald statistic with the two-sided rank-sum p (left) and
    # the expression-matched shift (right). The v3 block already holds both; the Contents name both tests, and a new
    # block gives the p labels printed in the redrawn panel.
    items = [Raw(nm, L, part, c0, c1, mode="supp", newprefix=f"Supplementary Fig. 20{L}",
                 **({"stat_unit": f"genes ({N_UNIV:,} expressed genes; Wald statistics from 4 animals per genotype)", "test": S20A_TEST} if L == "A" else {}))
             for L, part, c0, c1 in spec]
    return items[:1] + s20a_labels(nm, items[0]) + items[1:]


def s20a_labels(S, raw):
    d = rt(S20A_SRC); d = d[d["mode"] == "strict_keepU"].copy()
    assert len(d) == 12 and (d.universe == N_UNIV).all()
    cons = ["mdx23_vs_WT (DP427 loss)", "mdx52_vs_WT (DP427+DP140 loss)", "mdx23_vs_mdx52 (DP140 step)"]
    clab = {"mdx23_vs_WT (DP427 loss)": "mdx23 vs WT (Dp427 loss)", "mdx52_vs_WT (DP427+DP140 loss)": "mdx52 vs WT (Dp427 + Dp140 loss)",
            "mdx23_vs_mdx52 (DP140 step)": "mdx23 vs mdx52 (Dp140-loss step)"}
    d["c_ord"] = d.contrast.map({c: i for i, c in enumerate(cons)}); d["s_ord"] = d.set.map({k: i for i, k in enumerate(CLASSES)})
    d = d.sort_values(["c_ord", "s_ord"]).reset_index(drop=True)
    un = (d.mean_stat_in - d.mean_stat_out).tolist()
    # the v3 block (copied unchanged) holds the same values: compare its rows with the source, in its order
    hdr = [c[0] if c else None for c in raw.grid[1]]
    rows = [raw.grid[r] for r in sorted(raw.grid) if r >= 2 and raw.grid[r][0] is not None]
    jU, jR, jM, jP = hdr.index("Shift against all other genes"), hdr.index("Rank-sum p value"), hdr.index("Shift against expression-matched genes"), hdr.index("One-sided empirical p value, matched")
    check(S, "A", "v3 block has 12 rows", len(rows) == 12, str(len(rows)))
    for i, r in enumerate(rows):
        check(S, "A", f"v3 block row {i + 1}: shift against all other genes equals the source", close(r[jU][0], un[i], 1e-12), f"{r[jU][0]} vs {un[i]}")
        check(S, "A", f"v3 block row {i + 1}: rank-sum p equals the source", close(r[jR][0], float(d.ranksum_p[i]), 1e-12))
        check(S, "A", f"v3 block row {i + 1}: matched shift equals the source", close(r[jM][0], float(d.matched_shift[i]), 1e-12))
        check(S, "A", f"v3 block row {i + 1}: matched p equals the source", close(r[jP][0], float(d.matched_p[i]), 1e-12))
    sel = d.set.isin(CLASSES)
    dd = d[sel].reset_index(drop=True); unl = [u for u, k in zip(un, sel) if k]
    lab_l = [pfmt_txt(p) if p < 0.05 else "n.s." for p in dd.ranksum_p]
    lab_r = [pfmt_txt(p) if p < 0.05 else "n.s." for p in dd.matched_p]
    cols = [("Contrast", [clab[c] for c in dd.contrast], "Per-animal pseudo-bulk ranking (DESeq2 Wald statistic, 4 vs 4 animals)."),
            ("Gene class", [CLASS_LABEL[k] for k in dd.set], "Curated gene class."),
            ("Class mean minus rest (bar, left panel)", L(unl), "Mean Wald statistic of the class minus that of all other expressed genes (7,687 in the universe)."),
            ("Wilcoxon rank-sum p value, two-sided (left panel)", L(dd.ranksum_p), "Class genes against all other expressed genes, without matching."),
            ("p label printed in the left panel", lab_l, "p printed when p<0.05 (two significant digits, m×10^e below 0.001), otherwise n.s."),
            ("Expression-matched shift (bar, right panel)", L(dd.matched_shift), "Class mean minus the mean of expression-matched random sets (20 baseMean bins, 20,000 draws)."),
            ("One-sided empirical p value (right panel)", L(dd.matched_p), "Fraction of the 20,000 matched draws at or above the observed shift (with the observed draw counted)."),
            ("p label printed in the right panel", lab_r, "As in the left panel.")]
    f = rt(S20A_SRC); f = f[(f["mode"] == "strict_keepU") & f.set.isin(CLASSES)].set_index(["contrast", "set"])
    keys = list(zip(dd.contrast, dd.set))
    exp = {"Class mean minus rest (bar, left panel)": [f.loc[k, "mean_stat_in"] - f.loc[k, "mean_stat_out"] for k in keys],
           "Wilcoxon rank-sum p value, two-sided (left panel)": [f.loc[k, "ranksum_p"] for k in keys],
           "Expression-matched shift (bar, right panel)": [f.loc[k, "matched_shift"] for k in keys],
           "One-sided empirical p value (right panel)": [f.loc[k, "matched_p"] for k in keys],
           "p label printed in the left panel": [pfmt_txt(f.loc[k, "ranksum_p"]) if f.loc[k, "ranksum_p"] < 0.05 else "n.s." for k in keys],
           "p label printed in the right panel": [pfmt_txt(f.loc[k, "matched_p"]) if f.loc[k, "matched_p"] < 0.05 else "n.s." for k in keys]}
    check(S, "A", "DR block rows are the 12 class-by-contrast rows of the source table (universe of the mirror)", len(rows) == 12 and all(int(r_[hdr.index("Expressed genes in the ranking")][0]) == N_UNIV for r_ in rows))
    return [NB(S, "A", "Supplementary Fig. 20A (continued). One row per gene class and contrast: the values drawn in the panel and the p labels printed above the bars (class mean minus rest with the two-sided rank-sum p, left; expression-matched shift with the one-sided empirical p, right). Unit: genes (7,687 in the universe). Test: two-sided Wilcoxon rank-sum test against all other expressed genes; one-sided empirical p value from 20,000 expression-matched draws.",
               cols, "genes (7,687 expressed genes)", S20A_TEST, exp=exp,
               source="Analysis/2026-09-24_mgi_strict_orthology/results/class_tests_A_matched_draws20000.tsv (mode strict_keepU)", row_unit="one row per gene class and contrast")]



GRAD = DR.mirror("2026-10-13_dp140_gradient_vs_decline/results")
S22_PANELS = [("A", "FCtx1_PB_pub", "step140"), ("B", "FCtx1_PB_pub", "step427"), ("C", "FCtx1_ONT_rule", "step140"), ("D", "FCtx2_ONT_rule", "step140")]
S22_STEP = {"step140": f"Dp140-loss step of Down-{ND} (mdx23 \u2212 mdx52)", "step427": f"Dp427-only step of Down-{ND} (WT \u2212 mdx23)"}


def s22_items():
    """Build key S22 (R6 2026-10-13): per-cell-type steps of Down-113 against DP140 detection in the human long-read data.
    Per panel: the 15 points drawn (mouse types), the 12 class-level pairs of the primary test, and the correlation rows printed."""
    nm = "Supplementary Fig. 22"
    pts = rt(f"{GRAD}/paired_points.tsv"); cor = rt(f"{GRAD}/correlations.tsv")
    items = []
    for P, key, step in S22_PANELS:
        pre = f"Supplementary Fig. 22{P}"
        other = "step427" if step == "step140" else "step140"
        m = pts[(pts.set == key) & (pts.version == "many-to-one")].reset_index(drop=True)
        c = pts[(pts.set == key) & (pts.version == "collapsed")].reset_index(drop=True)
        NT_, NC_ = len(m), len(c)
        check(nm, P, "mouse types and classes equal the many-to-one and collapsed rows of correlations.tsv", [NC_, NT_] == sorted(set(int(x) for x in cor[(cor.set == key) & (cor.subset == "all") & (cor.method == "spearman")].n)), f"{len(m)}, {len(c)}")
        label = cor[cor.set == key].label.iloc[0]
        fresh = rt(f"{GRAD}/paired_points.tsv"); fm = fresh[(fresh.set == key) & (fresh.version == "many-to-one")].reset_index(drop=True)
        fc = fresh[(fresh.set == key) & (fresh.version == "collapsed")].reset_index(drop=True)
        drawn_y = "Dp140-loss step" if step == "step140" else "Dp427-only step"
        cols = [("Human class", L(m.human_class), "Cell class of the human frontal cortex long-read single-nucleus data."),
                ("Mouse type", L(m.mouse_type), "Mouse cell type mapped to the human class (several mouse types can share one human class)."),
                ("Group", L(m.group), "Excitatory neuron, interneuron or glia (point colour)."),
                (f"Human nuclei with DP140 (%), {label} (x)", L(m.x), "Percentage of the nuclei of the human class with a DP140 call."),
                ("Dp140-loss step (mdx23 \u2212 mdx52)" + (" (y)" if step == "step140" else ""), L(m.step140), "Step of the Down-113 module in the mouse cell type, per-animal means with the WT mean = 1 (Analysis/2026-09-29_cellwise_primary/results/LA/G4_celltype_steps.tsv)."),
                ("Dp427-only step (WT \u2212 mdx23)" + (" (y)" if step == "step427" else ""), L(m.step427), "Step of the Down-113 module in the mouse cell type, per-animal means with the WT mean = 1 (Analysis/2026-09-29_cellwise_primary/results/LA/G4_celltype_steps.tsv)."),
                ("Human nuclei of the class", L(m.human_nuclei_FCtx1 if key.startswith("FCtx1") else m.human_nuclei_FCtx2), "Nuclei of the human class in the donor of the call set.")]
        exp = {cols[3][0]: fm.x.tolist(), cols[4][0]: fm.step140.tolist(), cols[5][0]: fm.step427.tolist(), "Mouse type": fm.mouse_type.tolist()}
        items.append(NB(nm, P, f"{pre}. One row per mouse cell type ({NT_} points): human DP140 detection of the mapped class ({label}) against the {drawn_y} of the Down-113 module in the mouse. Unit: cell types. Test: Spearman correlation with a permutation p value (rows in the third block of the panel).",
                        cols, "cell types", "Spearman correlation, permutation p value", exp=exp,
                        source="Analysis/2026-10-13_dp140_gradient_vs_decline/results/paired_points.tsv (version many-to-one)", row_unit="one row per mouse cell type"))
        cols = [("Human class", L(c.human_class), "Human cell class."),
                ("Mouse types", L(c.mouse_type), "Mouse types mapped to the class, joined by '+'; their steps are averaged."),
                ("Group", L(c.group), "Excitatory neuron, interneuron or glia."),
                (f"Human nuclei with DP140 (%), {label}", L(c.x), "Percentage of the nuclei of the human class with a DP140 call."),
                ("Dp140-loss step, mean over the mouse types", L(c.step140), "Mean of the steps of the mapped mouse types."),
                ("Dp427-only step, mean over the mouse types", L(c.step427), "Mean of the steps of the mapped mouse types.")]
        exp = {cols[3][0]: fc.x.tolist(), cols[4][0]: fc.step140.tolist(), cols[5][0]: fc.step427.tolist(), "Mouse types": fc.mouse_type.tolist()}
        items.append(NB(nm, P, f"{pre} (continued). One row per matched class ({NC_} classes): the pairs of the primary test (not drawn as points). Unit: cell classes. Test: Spearman correlation with a permutation p value.",
                        cols, "cell classes", "Spearman correlation, permutation p value", exp=exp,
                        source="Analysis/2026-10-13_dp140_gradient_vs_decline/results/paired_points.tsv (version collapsed)", row_unit="one row per matched class"))
        r = cor[(cor.set == key) & (cor.subset == "all") & (cor.mouse_step == step) & (cor.method == "spearman")].copy()
        r["v_ord"] = r.version.map({"collapsed": 0, "many-to-one": 1}); r = r.sort_values("v_ord").reset_index(drop=True)
        check(nm, P, "two correlation rows (classes, types)", len(r) == 2 and list(r.n) == [NC_, NT_], str(list(r.n)))
        printed = [f"{NC_} classes: Spearman \u03c1 = {r.r[0]:.2f}".replace("-", "\u2212"), f"{NT_} types: \u03c1 = {r.r[1]:.2f}".replace("-", "\u2212")]
        cols = [("Pairs", [f"{NC_} matched classes (primary)", f"{NT_} mouse types"], "Unit of the correlation."),
                ("Call set", [label, label], "Human long-read call set (donor, platform and calling rule)."),
                ("Mouse step", [S22_STEP[step]] * 2, "Outcome of the correlation."),
                ("n", L(r.n), "Number of pairs."),
                ("Spearman rho", L(r.r), "Spearman correlation coefficient (printed to two decimals)."),
                ("Permutation p value", L(r.p_perm), "Two-sided permutation p value (printed to two significant digits)."),
                ("Permutation scheme", L(r.p_type), "Exact enumeration or Monte Carlo permutations."),
                ("Text printed in the panel (rho)", printed, "Line of the panel text (the p value follows it).")]
        fr = rt(f"{GRAD}/correlations.tsv"); fr = fr[(fr.set == key) & (fr.subset == "all") & (fr.mouse_step == step) & (fr.method == "spearman")].set_index("version")
        exp = {"Spearman rho": [fr.loc["collapsed", "r"], fr.loc["many-to-one", "r"]], "Permutation p value": [fr.loc["collapsed", "p_perm"], fr.loc["many-to-one", "p_perm"]]}
        items.append(NB(nm, P, f"{pre} (continued). Correlation rows printed in the panel. Unit: cell classes or cell types. Test: Spearman correlation with a two-sided permutation p value.",
                        cols, "cell classes; cell types", "Spearman correlation, permutation p value", exp=exp,
                        source="Analysis/2026-10-13_dp140_gradient_vs_decline/results/correlations.tsv (subset all, method spearman)", row_unit="one row per correlation"))
    # correlations stated in the text and the legend but not drawn (R6 verification 2026-10-13): FCtx1 PacBio published calls,
    # 12 human classes, Dp140-loss step
    corr = rt(f"{GRAD}/correlations.tsv"); alt = rt(f"{GRAD}/alternative_predictors_collapsed.tsv"); dep = rt(f"{GRAD}/depth_check.tsv")
    strat = corr.query("set == 'FCtx1_PB_pub' and version == 'collapsed' and subset == 'all, permuted within neuron and glia' and mouse_step == 'step140' and method == 'spearman'").iloc[0]
    neur = alt.query("set == 'FCtx1_PB_pub' and predictor == 'pct_dp140' and outcome == 'step140' and subset == 'neurons only'").iloc[0]
    anyd = alt.query("set == 'FCtx1_PB_pub' and predictor == 'pct_any_dmd' and outcome == 'step140' and subset == 'all'").iloc[0]
    umi = alt.query("set == 'FCtx1_PB_pub' and predictor == 'median_umi' and outcome == 'step140' and subset == 'all'").iloc[0]
    d = dep.query("set == 'FCtx1_PB_pub' and subset == 'all'").iloc[0]
    rows = [("DP140 detection (%) against the Dp140-loss step, mouse values permuted within neurons and within glia", NC_, strat.r, strat.p_perm, strat.p_type),
            (f"DP140 detection (%) against the Dp140-loss step, {int(neur.n)} neuronal classes", int(neur.n), neur.spearman_rho, neur.p_perm, neur.p_type),
            ("Detection of any DMD transcript (%) against the Dp140-loss step", int(anyd.n), anyd.spearman_rho, anyd.p_perm, anyd.p_type),
            ("Median UMI count of the human class against the Dp140-loss step", int(umi.n), umi.spearman_rho, umi.p_perm, umi.p_type),
            ("DP140 detection (%) against the median UMI count of the human class", int(d.n_classes), d.spearman_rho, d.p_perm, d.p_type)]
    check(nm, "A", "not-drawn correlations: one row each in the mirror tables, class counts within the primary set", all(int(x) <= NC_ for x in (neur.n, anyd.n, umi.n, d.n_classes)))
    cols = [("Comparison", [x[0] for x in rows], "Predictor and outcome of the correlation (FCtx1 PacBio published calls, human classes as the unit)."),
            ("n", [x[1] for x in rows], "Number of human classes."),
            ("Spearman rho", [float(x[2]) for x in rows], "Spearman correlation coefficient."),
            ("Permutation p value", [float(x[3]) for x in rows], "Two-sided permutation p value."),
            ("Permutation scheme", [x[4] for x in rows], "Exact enumeration or Monte Carlo permutations (stratified where stated).")]
    # independent re-read of the source tables for the check of the block
    c2 = pd.read_csv(f"{GRAD}/correlations.tsv", sep="\t"); a2 = pd.read_csv(f"{GRAD}/alternative_predictors_collapsed.tsv", sep="\t"); d2 = pd.read_csv(f"{GRAD}/depth_check.tsv", sep="\t")
    e_strat = c2[(c2.set == "FCtx1_PB_pub") & (c2.version == "collapsed") & (c2.subset == "all, permuted within neuron and glia") & (c2.mouse_step == "step140") & (c2.method == "spearman")].iloc[0]
    def _a(pred, sub):
        return a2[(a2.set == "FCtx1_PB_pub") & (a2.predictor == pred) & (a2.outcome == "step140") & (a2.subset == sub)].iloc[0]
    e_d = d2[(d2.set == "FCtx1_PB_pub") & (d2.subset == "all")].iloc[0]
    exp = {"Spearman rho": [e_strat.r, _a("pct_dp140", "neurons only").spearman_rho, _a("pct_any_dmd", "all").spearman_rho, _a("median_umi", "all").spearman_rho, e_d.spearman_rho],
           "Permutation p value": [e_strat.p_perm, _a("pct_dp140", "neurons only").p_perm, _a("pct_any_dmd", "all").p_perm, _a("median_umi", "all").p_perm, e_d.p_perm]}
    items.append(NB(nm, "A", "Supplementary Fig. 22A (continued). Correlations stated in the legend and the text but not drawn. Unit: human cell classes. Test: Spearman correlation with a two-sided permutation p value.",
                    cols, "cell classes", "Spearman correlation, permutation p value", exp=exp,
                    source="Analysis/2026-10-13_dp140_gradient_vs_decline/results/correlations.tsv, alternative_predictors_collapsed.tsv, depth_check.tsv (FCtx1_PB_pub)",
                    row_unit="one row per correlation"))
    p0 = rt(f"{GRAD}/correlations.tsv").query("set == 'FCtx1_PB_pub' and version == 'collapsed' and subset == 'all' and mouse_step == 'step140' and method == 'spearman'").iloc[0]
    check(nm, "A", "primary correlation row present with n = the classes drawn", int(p0.n) == NC_)
    return items


CCM = DR.mirror("2026-09-07_cellchat_rerun/data/matrices")
S17_ORDER = ["PN_L23_IT", "PN_L4_IT", "PN_L5_IT", "PN_L6_IT", "PN_L6_Htr2c", "PN_L6_CT", "IN_Pvalb", "IN_Sst", "IN_Vip", "IN_Lamp5", "IN_Cck",
             "Astrocyte", "ODC", "OPC", "Microglia", "Endothelial", "Pericyte", "Fibroblast", "Meningeal", "Ependymal"]
S17_PANELS = [("A", "count", "mdx23", "WT"), ("B", "count", "mdx52", "WT"), ("C", "count", "mdx52", "mdx23"),
              ("D", "weight", "mdx23", "WT"), ("E", "weight", "mdx52", "WT"), ("F", "weight", "mdx52", "mdx23")]


def s17_items():
    """Build key S17 (R10, 2026-10-14, author decision): differential heatmaps of the CellChat interaction count and weight
    replace the circle plots. One block per panel, 400 rows (sender x receiver) in the drawn order; the plotted value is the
    difference, first genotype minus second (Analysis/2026-09-07_cellchat_rerun/plot_S20_diff_heatmap.py)."""
    nm = "Supplementary Fig. 17"
    items, mx = [], {}
    for P, k, a, b in S17_PANELS:
        A_ = pd.read_csv(f"{CCM}/net_{a}_{k}.csv", index_col=0).loc[S17_ORDER, S17_ORDER]
        B_ = pd.read_csv(f"{CCM}/net_{b}_{k}.csv", index_col=0).loc[S17_ORDER, S17_ORDER]
        snd = [s for s in S17_ORDER for _ in S17_ORDER]; rcv = [r for _ in S17_ORDER for r in S17_ORDER]
        va = [float(A_.at[s, r]) for s, r in zip(snd, rcv)]; vb = [float(B_.at[s, r]) for s, r in zip(snd, rcv)]
        d = [x - y for x, y in zip(va, vb)]
        mx[P] = max(abs(x) for x in d)
        meas = "number of significant ligand-receptor interactions" if k == "count" else "sum of the communication probabilities of the significant interactions"
        cols = [("Sender", snd, "Sending cell type (row of the panel, top to bottom)."),
                ("Receiver", rcv, "Receiving cell type (column of the panel, left to right)."),
                (f"{a} {k}", va, f"CellChat {meas} from sender to receiver in {a}."),
                (f"{b} {k}", vb, f"CellChat {meas} from sender to receiver in {b}."),
                (f"Difference, {a} minus {b} (plotted)", d, f"Plotted value; red if higher in {a}, blue if lower. Color scale shared by the three panels of the row.")]
        # independent re-read with the csv module (no pandas), for the check of the plotted column
        import csv as _csv
        def _m(g):
            rows = list(_csv.reader(open(f"{CCM}/net_{g}_{k}.csv")))
            hdr = rows[0][1:]
            return {(r[0], hdr[j]): float(v) for r in rows[1:] for j, v in enumerate(r[1:])}
        ma, mb = _m(a), _m(b)
        exp = {cols[4][0]: [ma[s, r] - mb[s, r] for s, r in zip(snd, rcv)], cols[2][0]: [ma[s, r] for s, r in zip(snd, rcv)]}
        items.append(NB(nm, P, f"Supplementary Fig. 17{P}. One row per sender and receiver cell type (400 rows): CellChat interaction {k} in {a} and {b} and the difference ({a} minus {b}) drawn in the heatmap. Unit: cell-type pairs. Test: none (descriptive).",
                        cols, "cell-type pairs", "none (descriptive)", exp=exp,
                        source=f"Analysis/2026-09-07_cellchat_rerun/data/matrices/net_{a}_{k}.csv, net_{b}_{k}.csv", row_unit="one row per sender and receiver"))
    import yaml as _yaml
    _sc = [r_[0]["scale"]["vmax"] for r_ in _yaml.safe_load(open(f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/FigureS17.yaml"))["rows"] if isinstance(r_, list) and r_ and isinstance(r_[0], dict) and "scale" in r_[0]]
    check(nm, "A-F", "largest |difference| per row equals the shared color scale of the R17 composite (FigureS17.yaml)",
          len(_sc) == 2 and abs(max(mx[x] for x in "ABC") - _sc[0]) < 1e-9 and abs(max(mx[x] for x in "DEF") - _sc[1]) < 1e-9, f"{mx} vs {_sc}")
    check(nm, "A-F", "20 cell types", len(S17_ORDER) == 20 and len(set(S17_ORDER)) == 20)
    return items


def s21_items():
    return [Raw("Supplementary Fig. 21", "", "DR:Fig7", *bspan("DR:Fig7", 2), mode="supp", newprefix="Supplementary Fig. 21")]   # single panel, no printed letter (legend and composite)


# ----------------------------------------------------------------------------------------------
# helpers for new blocks
# ----------------------------------------------------------------------------------------------
def rd(path, **kw):
    return pd.read_csv(path, **kw)


def rt(path, **kw):
    return pd.read_csv(path, sep="\t", **kw)


def L(a):
    """array-like to a list of python scalars (NaN -> None)."""
    return [scalar(x) for x in list(a)]


CANON_PATH = DR.mirror(DS.F3)
DIR_LOW, DIR_HIGH = "lower in mdx52", "higher in mdx52"
GT = ["WT", "mdx23", "mdx52"]
N_FEAT = len(pd.read_csv(f"{RES}/server/cw_full_mdx23_vs_mdx52.csv", usecols=["gene"]))


def canon136():
    c = rd(CANON_PATH)
    c = c[c.dp140_effect != "NS"]
    assert len(c) == NCW and (c.dp140_effect == "DP140_loss_Down").sum() == ND and (c.dp140_effect == "DP140_loss_Up").sum() == NU
    return c


def direction_word(canon_dir):
    return {"Down": DIR_LOW, "Up": DIR_HIGH, "DP140_loss_Down": DIR_LOW, "DP140_loss_Up": DIR_HIGH}[canon_dir]


def cw_call(d):
    call = (d.p_val_adj < 0.05) & (d.avg_log2FC.abs() > 0.25) & (np.maximum(d["pct.1"], d["pct.2"]) >= 0.1)
    return call


def pb_table():
    pb = rd(PBCSV).set_index("gene")
    return pb


# ----------------------------------------------------------------------------------------------
# Figure 3
# ----------------------------------------------------------------------------------------------
def _fig4_cellwise_items():
    S = "Fig. 4"
    items = []
    d = rd(f"{RES}/server/cw_full_mdx23_vs_mdx52.csv")
    assert len(d) == N_FEAT and d.gene.is_unique and (d["ident.1"] == "mdx23").all() and (d["ident.2"] == "mdx52").all()
    assert int(d["n_ident.1"].iloc[0]) == N23 and int(d["n_ident.2"].iloc[0]) == N52
    call = cw_call(d)
    canon = canon136()
    assert set(d.gene[call]) == set(canon.gene) and call.sum() == NCW
    x = -d.avg_log2FC
    down = call & (x < 0)
    up = call & (x > 0)
    assert down.sum() == ND and up.sum() == NU
    pb = pb_table()
    pbsig = set(pb.index[pb.padj < 0.05])
    pbe = call & d.gene.isin(pbsig)
    top = d[call].sort_values("p_val").gene.head(8).tolist()
    labeled = top + [g for g in ["Gria1", "Grin2b", "Camk2a", "Cacng2", "Hivep2"] if g not in top]
    direction = np.where(down, DIR_LOW, np.where(up, DIR_HIGH, None))
    pbpadj = d.gene.map(pb.padj)
    # independent expectations from the canonical list and a fresh read of the table
    raw = rd(f"{RES}/server/cw_full_mdx23_vs_mdx52.csv")
    cmap = dict(zip(canon.gene, canon.dp140_effect))
    exp = {"Gene": raw.gene.tolist(),
           "log2 fold change, mdx52 against mdx23 (x)": (-raw["avg_log2FC"]).tolist(),
           "-log10 raw p value (y)": (-np.log10(raw["p_val"])).tolist(),
           "Raw p value (Wilcoxon)": raw["p_val"].tolist(),
           "Bonferroni-adjusted p value": raw["p_val_adj"].tolist(),
           "Fraction of mdx23 nuclei expressing": raw["pct.1"].tolist(),
           "Fraction of mdx52 nuclei expressing": raw["pct.2"].tolist(),
           "In the 136-gene set": [g in cmap for g in raw.gene],
           "Direction on Dp140 loss": [direction_word(cmap[g]) if g in cmap else None for g in raw.gene],
           "Pseudo-bulk adjusted p value": [scalar(pb.padj.get(g, np.nan)) for g in raw.gene],
           "Pseudo-bulk adjusted p value below 0.05 (edged)": [(g in cmap) and bool(pb.padj.get(g, 1.0) < 0.05) for g in raw.gene],
           "Labeled in the panel": [g in set(labeled) for g in raw.gene]}
    cols = [("Gene", L(d.gene), "Gene symbol (Seurat FindMarkers row name)."),
            ("log2 fold change, mdx52 against mdx23 (x)", L(x), "x axis. Minus the Seurat avg_log2FC, whose first group is mdx23; positive values are higher in mdx52."),
            ("-log10 raw p value (y)", L(-np.log10(d.p_val)), "y axis. Minus the base-10 logarithm of the raw Wilcoxon p value."),
            ("Raw p value (Wilcoxon)", L(d.p_val), "Seurat FindMarkers Wilcoxon rank-sum p value, nuclei as independent observations."),
            ("Bonferroni-adjusted p value", L(d.p_val_adj), "Seurat p_val_adj (Bonferroni over the 21,823 tested features)."),
            ("Fraction of mdx23 nuclei expressing", L(d["pct.1"]), "Fraction of the 1,095 mdx23 PN_L6_Htr2c nuclei with at least one count of the gene."),
            ("Fraction of mdx52 nuclei expressing", L(d["pct.2"]), "Fraction of the 906 mdx52 PN_L6_Htr2c nuclei with at least one count of the gene."),
            ("In the 136-gene set", L(call), "True when Bonferroni p<0.05, |log2 fold change|>0.25 and the larger fraction expressing is at least 0.1 (coloured points)."),
            ("Direction on Dp140 loss", L(direction), "Colour of the point: lower or higher in mdx52 than in mdx23 (113 and 23 genes); empty for genes outside the set."),
            ("Pseudo-bulk adjusted p value", L(pbpadj), "Adjusted p value of the per-animal pseudo-bulk DESeq2 mdx23-vs-mdx52 contrast; empty where DESeq2 returned no value."),
            ("Pseudo-bulk adjusted p value below 0.05 (edged)", L(pbe), "True for genes of the 136-gene set with a pseudo-bulk adjusted p value below 0.05 (black edge, " + f"{int(pbe.sum())}" + " genes)."),
            ("Labeled in the panel", L(d.gene.isin(labeled)), "True for the genes named in the panel (the eight smallest cell-wise p values of the set plus Gria1, Grin2b, Camk2a, Cacng2 and Hivep2).")]
    items.append(NB(S, "A", "Fig. 4A. One row per gene tested in PN_L6_Htr2c, mdx23 against mdx52 (21,823 genes). Unit: genes, computed from 1,095 mdx23 and 906 mdx52 nuclei. Test: cell-wise Seurat Wilcoxon rank-sum, Bonferroni-adjusted. " + NOTE_CW,
                    cols, "nuclei (1,095 mdx23; 906 mdx52)", "Seurat FindMarkers Wilcoxon rank-sum, Bonferroni over 21,823 genes", exp=exp,
                    source="results/server/cw_full_mdx23_vs_mdx52.csv; 01_DESeq2_PB_mdx23_vs_mdx52.csv", row_unit="one row per gene"))
    thr = -math.log10(0.05 / N_FEAT)
    lines = [("Horizontal dotted line", "y", thr, "Bonferroni boundary, minus log10 of 0.05 divided by 21,823 tested genes."),
             ("Vertical dotted line", "x", -0.25, "log2 fold change of -0.25 (higher in mdx23)."),
             ("Vertical dotted line", "x", 0.25, "log2 fold change of 0.25 (higher in mdx52).")]
    items.append(NB(S, "A", "Fig. 4A (continued). Reference lines drawn in the panel.",
                    [("Line", [l[0] for l in lines], "Type of line."), ("Axis", [l[1] for l in lines], "Axis on which the value is read."),
                     ("Value", [l[2] for l in lines], "Position on that axis."), ("Definition", [l[3] for l in lines], "How the position was set.")],
                    "genes", "none", exp={"Value": [-math.log10(0.05 / 21823), -0.25, 0.25]}, source="fixed thresholds", row_unit="one row per line"))
    leg = [("Lower in mdx52", int(down.sum())), ("Higher in mdx52", int(up.sum())), ("Pseudo-bulk adjusted p value below 0.05", int(pbe.sum())),
           ("Genes tested", int(len(d))), (f"Genes in the {NCW}-gene set", int(call.sum()))]
    items.append(NB(S, "A", "Fig. 4A (continued). Counts shown in the legend and title of the panel.",
                    [("Group", [g for g, _ in leg], "Legend entry."), ("Genes", [n for _, n in leg], "Number of genes.")],
                    "genes", "none", exp={"Genes": [int((raw.avg_log2FC > 0)[cw_call(raw)].sum()), int((raw.avg_log2FC < 0)[cw_call(raw)].sum()),
                                                  int(sum(1 for g in canon.gene if pb.padj.get(g, 1) < 0.05)), len(raw), len(canon)]},
                    source="derived from the block above", row_unit="one row per legend entry"))
    check(S, "A", "counts lower / higher / called equal signature_summary.json of the mirror", (int(down.sum()), int(up.sum()), int(call.sum())) == (ND, NU, NCW))
    check(S, "A", "136 genes equal the canonical list", set(d.gene[call]) == set(canon.gene))

    # ---- C
    t = rd(f"{RES}/server/cw_top12_per_mouse_cpm.csv")
    order = t.drop_duplicates("gene").sort_values("cw_rank").gene.tolist()
    assert len(t) == 144 and len(order) == 12
    t["g_ord"] = t.gene.map({g: i for i, g in enumerate(order)})
    t["c_ord"] = t.Condition.map({c: i for i, c in enumerate(GT)})
    t = t.sort_values(["g_ord", "c_ord", "Sample"], kind="stable").reset_index(drop=True)
    tr = rd(f"{RES}/server/cw_top12_per_mouse_cpm.csv")
    exp = {"Gene": t.gene.tolist(), "Animal": t.Sample.tolist(), "Genotype": t.Condition.tolist(), "Pseudo-bulk CPM (y)": t.cpm.tolist()}
    # independent: match by (gene, sample)
    key = {(a, b): c for a, b, c in zip(tr.gene, tr.Sample, tr.cpm)}
    exp["Pseudo-bulk CPM (y)"] = [key[(g, s)] for g, s in zip(t.gene, t.Sample)]
    cols = [("Gene", L(t.gene), "Gene symbol; panels run in the order of the cell-wise rank."),
            ("Cell-wise rank", L(t.cw_rank), "Rank of the gene among the 136 by cell-wise raw p value (1 = smallest)."),
            ("Animal", L(t.Sample), "Animal identifier."),
            ("Genotype", L(t.Condition), "WT, mdx23 or mdx52."),
            ("Nuclei of the animal", L(t.n_cells), "PN_L6_Htr2c nuclei of the animal that were summed into the pseudo-bulk profile."),
            ("Pseudo-bulk CPM (y)", L(t.cpm), "Counts per million of the animal's summed PN_L6_Htr2c profile (points)."),
            ("Cell-wise raw p value", L(t.cw_p_val), "Cell-wise mdx23-vs-mdx52 Wilcoxon p value of the gene."),
            ("Cell-wise log2 fold change, mdx23 against mdx52", L(t.cw_avg_log2FC), "Seurat avg_log2FC of the gene, mdx23 against mdx52."),
            ("Direction on Dp140 loss", [direction_word(v) for v in t.canon_dir], "Lower or higher in mdx52 than in mdx23.")]
    items.append(NB(S, "B", "Fig. 4B. One row per gene and animal: pseudo-bulk CPM in PN_L6_Htr2c of the 12 genes of the 136-gene set with the smallest cell-wise p value (points; 12 genes x 12 animals). Unit: animals (4 per genotype). No test is drawn; the ranking uses the cell-wise Wilcoxon p value. " + NOTE_CW + " The horizontal jitter of the points is random and is not tabulated.",
                    cols, "animals (4 per genotype)", "none drawn; ranking by cell-wise Wilcoxon p", exp=exp,
                    source="results/server/cw_top12_per_mouse_cpm.csv", row_unit="one row per gene and animal"))
    grp = t.groupby(["gene", "Condition"]).cpm.agg(["count", "mean", "std"]).reset_index()
    grp["g_ord"] = grp.gene.map({g: i for i, g in enumerate(order)}); grp["c_ord"] = grp.Condition.map({c: i for i, c in enumerate(GT)})
    grp = grp.sort_values(["g_ord", "c_ord"]).reset_index(drop=True)
    trg = tr.groupby(["gene", "Condition"]).cpm.agg(["mean", "std"])
    expg = {"Mean CPM (horizontal line)": [trg.loc[(g, c), "mean"] for g, c in zip(grp.gene, grp.Condition)],
            "Standard deviation of CPM": [trg.loc[(g, c), "std"] for g, c in zip(grp.gene, grp.Condition)]}
    check(S, "B", "36 group rows, 3 per gene, 4 animals each", len(grp) == 36 and (grp["count"] == 4).all())
    items.append(NB(S, "B", "Fig. 4B (continued). Group means (horizontal lines) per gene and genotype, with the standard deviation (n-1 denominator; not drawn).",
                    [("Gene", L(grp.gene), "Gene symbol."), ("Genotype", L(grp.Condition), "WT, mdx23 or mdx52."),
                     ("Animals", L(grp["count"]), "Animals in the group."),
                     ("Mean CPM (horizontal line)", L(grp["mean"]), "Mean of the animal CPM values (drawn as a line)."),
                     ("Standard deviation of CPM", L(grp["std"]), "Sample standard deviation across the animals (not drawn).")],
                    "animals", "none", exp=expg, source="results/server/cw_top12_per_mouse_cpm.csv", row_unit="one row per gene and genotype"))

    # ---- D
    v = rt(f"{RES}/LA/G3a_pn_per_animal_values.tsv"); v = v[v.set == CWMOD].copy()
    sm = rt(f"{RES}/LA/G3a_pn_per_animal_summary.tsv"); sm = sm[sm.set == CWMOD].iloc[0]
    v["c_ord"] = v.Condition.map({c: i for i, c in enumerate(GT)}); v = v.sort_values(["c_ord", "Sample"]).reset_index(drop=True)
    assert len(v) == 12 and (v.groupby("Condition").size() == 4).all()
    vraw = rt(f"{RES}/LA/G3a_pn_per_animal_values.tsv"); vraw = vraw[vraw.set == CWMOD]
    vk = {s: (n, r, w) for s, n, r, w in zip(vraw.Sample, vraw.n_nuclei, vraw.raw_mean, vraw.WT_normalised)}
    cols = [("Animal", L(v.Sample), "Animal identifier."), ("Genotype", L(v.Condition), "WT, mdx23 or mdx52."),
            ("Nuclei of the animal", L(v.n_nuclei), "PN_L6_Htr2c nuclei of the animal that contribute to the module mean."),
            ("Down-113 module, raw animal mean", L(v.raw_mean), "Mean of the per-nucleus module score of the animal (mean of the 113 genes' scaled expression)."),
            ("Down-113 module, WT mean = 1 (y)", L(v.WT_normalised), "Animal mean divided by the mean of the four WT animals (points).")]
    expd = {"Animal": v.Sample.tolist(), "Nuclei of the animal": [vk[s][0] for s in v.Sample],
            "Down-113 module, raw animal mean": [vk[s][1] for s in v.Sample], "Down-113 module, WT mean = 1 (y)": [vk[s][2] for s in v.Sample]}
    items.append(NB(S, "C", "Fig. 4C. One row per animal: Down-113 module in PN_L6_Htr2c, WT mean = 1 (points; 12 animals). Unit: animals (4 per genotype). Test: Kruskal–Wallis, Welch t and exact permutation tests on the animal means.",   # R23 (W-B-04): the tests of Contents F21
                    cols, "animals (4 per genotype)", "Welch t test; exact permutation test (mdx23 vs mdx52)", exp=expd,
                    source="results/LA/G3a_pn_per_animal_values.tsv", row_unit="one row per animal"))
    means = {"WT": (sm.WT_mean, sm.WT_sd), "mdx23": (sm.mdx23_mean, sm.mdx23_sd), "mdx52": (sm.mdx52_mean, sm.mdx52_sd)}
    gm = v.groupby("Condition").WT_normalised.agg(["mean", "std"])
    for c in GT:
        check(S, "C", f"group mean equals summary table ({c})", close(gm.loc[c, "mean"], means[c][0], 1e-9) and close(gm.loc[c, "std"], means[c][1], 1e-9))
    smraw = rt(f"{RES}/LA/G3a_pn_per_animal_summary.tsv"); smraw = smraw[smraw.set == CWMOD].iloc[0]
    items.append(NB(S, "C", "Fig. 4C (continued). Group means (horizontal lines) of the animal values and their standard deviation (n-1 denominator).",
                    [("Genotype", GT, "Genotype."), ("Animals", [4, 4, 4], "Animals in the group."),
                     ("Mean, WT mean = 1 (horizontal line)", [float(means[c][0]) for c in GT], "Mean of the four animal values."),
                     ("Standard deviation", [float(means[c][1]) for c in GT], "Sample standard deviation of the four animal values.")],
                    "animals", "none", exp={"Mean, WT mean = 1 (horizontal line)": [smraw.WT_mean, smraw.mdx23_mean, smraw.mdx52_mean],
                                            "Standard deviation": [smraw.WT_sd, smraw.mdx23_sd, smraw.mdx52_sd]},
                    source="results/LA/G3a_pn_per_animal_summary.tsv", row_unit="one row per genotype"))
    tests = [("Kruskal-Wallis, three genotypes", "H", float(sm.kruskal_H), float(sm.kruskal_p), False),
             ("Welch t test, mdx23 against mdx52", "t", float(sm.welch_t_23_vs_52), float(sm.welch_p_23_vs_52), True),
             ("Exact permutation test, mdx23 against mdx52", "none", None, float(sm.exact_perm_p_23_vs_52), True),
             ("Welch t test, WT against mdx52", "t", float(sm.welch_t_WT_vs_52), float(sm.welch_p_WT_vs_52), False)]
    gv = {c: v.loc[v.Condition == c, "WT_normalised"].values for c in GT}   # R22 (R-L6-06, R-L10-09): Welch-Satterthwaite degrees of freedom
    # R24 (R-L1-13): the exact permutation test of WT against mdx52 named in Methods, from the animal values (all 70 splits, two-sided);
    # the same function reproduces the mdx23-against-mdx52 p of the summary table
    check(S, "C", "R24: exact permutation p (mdx23 vs mdx52) recomputed from the animal values equals the summary table", close(_r24_perm(gv["mdx23"], gv["mdx52"]), float(sm.exact_perm_p_23_vs_52), 1e-12))
    p_wt52 = _r24_perm(gv["WT"], gv["mdx52"])
    tests.append(("Exact permutation test, WT against mdx52", "none", None, p_wt52, False))
    dfs = [2.0, _welch(gv["mdx23"], gv["mdx52"])[1], None, _welch(gv["WT"], gv["mdx52"])[1], None]
    check(S, "C", "R22: Welch t recomputed from the animal values equals the summary table", close(_welch(gv["mdx23"], gv["mdx52"])[0], float(sm.welch_t_23_vs_52), 1e-9) and close(_welch(gv["WT"], gv["mdx52"])[0], float(sm.welch_t_WT_vs_52), 1e-9))
    items.append(NB(S, "C", "Fig. 4C (continued). Tests on the animal means (4 animals per genotype) and the two genotype steps.",
                    [("Test", [x[0] for x in tests], "Test and comparison."), ("Statistic", [x[1] for x in tests], "Name of the test statistic."),
                     ("Statistic value", [x[2] for x in tests], "Value of the statistic; empty for the permutation test, which reports only p."),
                     ("Degrees of freedom", dfs, "Kruskal-Wallis: groups minus one; Welch t test: Welch–Satterthwaite degrees of freedom; empty for the permutation test."),
                     ("p value", [x[3] for x in tests], "Two-sided p value."),
                     ("Shown in the panel", [x[4] for x in tests], "True when the p value is printed in the panel title.")],
                    "animals", "Kruskal-Wallis; Welch t; exact permutation",
                    exp={"Statistic value": [smraw.kruskal_H, smraw.welch_t_23_vs_52, None, smraw.welch_t_WT_vs_52, None],
                         "p value": [smraw.kruskal_p, smraw.welch_p_23_vs_52, smraw.exact_perm_p_23_vs_52, smraw.welch_p_WT_vs_52, p_wt52]},
                    source="results/LA/G3a_pn_per_animal_summary.tsv", row_unit="one row per test"))
    steps = [("Dp427-only step", "WT minus mdx23", float(sm.step427_WT_minus_mdx23)), ("Dp140-loss step", "mdx23 minus mdx52", float(sm.step140_mdx23_minus_mdx52))]
    check(S, "C", "steps equal the differences of the group means", close(means["WT"][0] - means["mdx23"][0], steps[0][2], 1e-9) and close(means["mdx23"][0] - means["mdx52"][0], steps[1][2], 1e-9))
    items.append(NB(S, "C", "Fig. 4C (continued). The two genotype steps of the module (differences of group means, WT mean = 1).",
                    [("Step", [s[0] for s in steps], "Step name."), ("Difference", [s[1] for s in steps], "Group means subtracted."),
                     ("Value", [s[2] for s in steps], "Difference of the group means.")],
                    "animals", "none", exp={"Value": [smraw.step427_WT_minus_mdx23, smraw.step140_mdx23_minus_mdx52]},
                    source="results/LA/G3a_pn_per_animal_summary.tsv", row_unit="one row per step"))

    # ---- E
    g = rt(f"{RES}/LA/G4_celltype_steps.tsv"); g = g[g.set == CWMOD].sort_values("step140", kind="stable").reset_index(drop=True)
    NTY = len(g)
    gr = rt(f"{RES}/LA/G4_celltype_steps.tsv"); gr = gr[gr.set == CWMOD].set_index("celltype")
    _ex = rt(f"{RES}/LA/G4_excluded_celltypes.tsv")
    check(S, "D", "drawn and excluded cell types are the allowed types of dr_manifest.json with nuclei", set(g.celltype) | set(_ex.celltype) <= set(DS.allowed_types()) and not set(g.celltype) & set(_ex.celltype), (len(g), len(_ex)))
    def grp_of(c):
        return "PN_L6_Htr2c" if c == "PN_L6_Htr2c" else ("other projection neuron" if c.startswith("PN") else ("interneuron" if c.startswith("IN") else "glia"))
    def col_of(c):
        return {"PN_L6_Htr2c": "red", "other projection neuron": "light red", "interneuron": "light gray", "glia": "gray"}[grp_of(c)]
    cols = [("Cell type", L(g.celltype), "Cell type of the mPFC annotation."), ("Order from bottom", list(range(1, NTY + 1)), "Position on the vertical axis, bottom to top (sorted by the Dp140-loss step)."),
            ("Class", [grp_of(c) for c in g.celltype], "Class that sets the bar colour."), ("Bar colour", [col_of(c) for c in g.celltype], "Fill colour of the filled bar."),
            ("Nuclei", L(g.n_nuclei_total), "Nuclei of the cell type across all 12 animals."),
            ("Fewest nuclei in one animal", L(g.min_nuclei_per_animal), "Smallest per-animal nucleus count of the cell type."),
            ("Dp140-loss step (filled bar)", L(g.step140), "Mean of the mdx23 animals minus mean of the mdx52 animals, Down-113 module scaled to WT = 1 (filled bar)."),
            ("Dp140-loss step, leave-one-animal-out minimum", L(g.step140_LOO_min), "Smallest Dp140-loss step over the leave-one-animal-out recomputations (lower whisker end)."),
            ("Dp140-loss step, leave-one-animal-out maximum", L(g.step140_LOO_max), "Largest Dp140-loss step over the leave-one-animal-out recomputations (upper whisker end)."),
            ("Dp427-only step (hatched bar)", L(g.step427), "Mean of the WT animals minus mean of the mdx23 animals (hatched bar)."),
            ("Dp427-only step, leave-one-animal-out minimum", L(g.step427_LOO_min), "Lower whisker end of the hatched bar."),
            ("Dp427-only step, leave-one-animal-out maximum", L(g.step427_LOO_max), "Upper whisker end of the hatched bar."),
            ("Welch p value, mdx23 against mdx52", L(g.welch_p_23_vs_52), "Welch t test on the animal means (not drawn)."),
            ("WT raw module mean", L(g.baseline_WT_raw), "Mean of the WT animal values before scaling to 1 (not drawn).")]
    expe = {"Cell type": g.celltype.tolist()}
    for h, c in [("Dp140-loss step (filled bar)", "step140"), ("Dp140-loss step, leave-one-animal-out minimum", "step140_LOO_min"),
                 ("Dp140-loss step, leave-one-animal-out maximum", "step140_LOO_max"), ("Dp427-only step (hatched bar)", "step427"),
                 ("Dp427-only step, leave-one-animal-out minimum", "step427_LOO_min"), ("Dp427-only step, leave-one-animal-out maximum", "step427_LOO_max"),
                 ("Welch p value, mdx23 against mdx52", "welch_p_23_vs_52"), ("WT raw module mean", "baseline_WT_raw"),
                 ("Nuclei", "n_nuclei_total"), ("Fewest nuclei in one animal", "min_nuclei_per_animal")]:
        expe[h] = [gr.loc[c_, c] for c_ in g.celltype]
    check(S, "D", "PN_L6_Htr2c, top of the sort order, has the largest step", g.celltype.iloc[-1] == "PN_L6_Htr2c" or g.step140.iloc[-1] == g.step140.max())
    items.append(NB(S, "D", f"Fig. 4D. One row per cell type ({NTY} types with at least 20 nuclei in every animal): Dp140-loss and Dp427-only steps of the Down-113 module with leave-one-animal-out ranges (bars and whiskers). Unit: animals (4 per genotype). Test: Welch t test on the animal means; two-sided Mann–Whitney U test with cell types as the unit (excitatory against glial cell types).",   # R23 (W-B-04): the tests of Contents F22
                    cols, "animals (4 per genotype)", "Welch t test on animal means (mdx23 vs mdx52)", exp=expe,
                    source="results/LA/G4_celltype_steps.tsv", row_unit="one row per cell type"))
    ev = rt(f"{RES}/LA/G4_exc_vs_glia.tsv"); ev = ev[ev.set == CWMOD].reset_index(drop=True)
    evr = rt(f"{RES}/LA/G4_exc_vs_glia.tsv"); evr = evr[evr.set == CWMOD].reset_index(drop=True)
    cols = [("Step", L(ev.step.map({"step140": "Dp140-loss step", "step427": "Dp427-only step"})), "Step compared."),
            ("Excitatory types", L(ev.n_excitatory), "Cell types counted as excitatory."), ("Glial types", L(ev.n_glia), "Cell types counted as glia."),
            ("Median step, excitatory", L(ev.median_excitatory), "Median of the excitatory cell types' steps."),
            ("Median step, interneuron", L(ev.median_interneuron), "Median of the interneuron types' steps."),
            ("Median step, glia", L(ev.median_glia), "Median of the glial types' steps."),
            ("Mann-Whitney U", L(ev.U), "U statistic, excitatory against glial cell types."), ("p value", L(ev.p), "Two-sided p value."),
            ("Test", L(ev.test), "Test description from the analysis table.")]
    items.append(NB(S, "D", "Fig. 4D (continued). Excitatory against glial cell types (values quoted in the text; not drawn). Unit: cell types.",
                    cols, "cell types", "Mann-Whitney U, two-sided", exp={"Median step, excitatory": evr.median_excitatory.tolist(), "Mann-Whitney U": evr.U.tolist(), "p value": evr.p.tolist()},
                    source="results/LA/G4_exc_vs_glia.tsv", row_unit="one row per step", status="new (not drawn)"))
    ex = rt(f"{RES}/LA/G4_excluded_celltypes.tsv")
    exr = rt(f"{RES}/LA/G4_excluded_celltypes.tsv")
    items.append(NB(S, "D", "Fig. 4D (continued). Cell types left out of the panel because at least one animal has fewer than 20 nuclei (not drawn). Unit: nuclei.",
                    [("Cell type", L(ex.celltype), "Cell type."), ("Fewest nuclei in one animal", L(ex.min_nuclei_per_animal), "Smallest per-animal nucleus count."),
                     ("Animals with nuclei", L(ex.n_animals), "Animals contributing at least one nucleus."), ("Nuclei", L(ex.n_nuclei_total), "Nuclei of the cell type.")],
                    "nuclei", "none", exp={"Cell type": exr.celltype.tolist(), "Nuclei": exr.n_nuclei_total.tolist()},
                    source="results/LA/G4_excluded_celltypes.tsv", row_unit="one row per excluded cell type", status="new (not drawn)"))
    return items


SUP = str.maketrans("-0123456789", "\u207b\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079")


def pfmt_txt(p, prefix="p="):
    """The p label of the R6 panels (figures_for_final/_pfmt.pfmt) as plain text: two significant digits,
    m\u00d710^e below 0.001 (the panel draws the exponent with Arial mathtext; here Unicode superscripts)."""
    p = float(p)
    if p >= 0.001:
        return prefix + f"{p:.2g}"
    m, e = f"{p:.1e}".split("e")
    return prefix + m + "\u00d710" + str(int(e)).translate(SUP)


def pfmt5(p, matched=False):
    """R22 (R-L1-42, R-L2-12): the p labels of the redrawn Fig. 5a: two significant digits with trailing zeros kept between 0.001 and 1
    (0.020), and a matched p at the floor of 20,000 draws (1/20,001) as the bound p<5×10⁻⁵."""
    p = float(p)
    if matched and p <= 1.0 / 20001 * (1 + 1e-6):
        return "p<5\u00d710\u207b\u2075"
    if p >= 0.05:
        return "n.s."
    return f"p={p:#.2g}" if p >= 0.001 else pfmt_txt(p)


def fmt_p(p):
    """The p label of the panel: two significant digits as a decimal."""
    pr = float(f"{p:.1e}")
    e = math.floor(math.log10(pr))
    return "p=" + f"{pr:.{max(0, 1 - e)}f}"


# ----------------------------------------------------------------------------------------------
# Figure 4
# ----------------------------------------------------------------------------------------------
SUB = ["sc0", "sc1", "sc2", "sc3"]
PA_SUB = rt(f"{RES}/LA/G5_subcluster_per_animal.tsv")


def _fig4_subcluster_items():
    S = "Fig. 4"
    items = []
    st = rt(f"{RES}/LA/G5_subcluster_steps.tsv"); st = st[st.set == CWMOD].set_index("subcluster").loc[SUB].reset_index()
    sr = rt(f"{RES}/LA/G5_subcluster_steps.tsv"); sr = sr[sr.set == CWMOD].set_index("subcluster")
    assert len(st) == 4
    spec = [("Nuclei, WT", "n_nuclei_WT", "Nuclei of the sub-cluster in WT animals."), ("Nuclei, mdx23", "n_nuclei_mdx23", "Nuclei in mdx23 animals."),
            ("Nuclei, mdx52", "n_nuclei_mdx52", "Nuclei in mdx52 animals."), ("Animals, WT", "n_animals_WT", "WT animals with at least one nucleus."),
            ("Animals, mdx23", "n_animals_mdx23", "mdx23 animals with at least one nucleus."), ("Animals, mdx52", "n_animals_mdx52", "mdx52 animals with at least one nucleus."),
            ("Dp427-only step, pooled nuclei (bar)", "pooled_step427", "WT minus mdx23 of the nucleus-level means, WT pooled mean = 1 (bar)."),
            ("Dp140-loss step, pooled nuclei (bar)", "pooled_step140", "mdx23 minus mdx52 of the nucleus-level means, WT pooled mean = 1 (bar)."),
            ("Dp427-only step, animals weighted equally (diamond)", "eqwt_step427", "WT minus mdx23 of the mean of the animal means, WT = 1 (diamond)."),
            ("Dp140-loss step, animals weighted equally (diamond)", "eqwt_step140", "mdx23 minus mdx52 of the mean of the animal means, WT = 1 (diamond)."),
            ("Dp427-only step, leave-one-animal-out minimum", "eqwt_step427_LOO_min", "Lower whisker end of the diamond."),
            ("Dp427-only step, leave-one-animal-out maximum", "eqwt_step427_LOO_max", "Upper whisker end of the diamond."),
            ("Dp140-loss step, leave-one-animal-out minimum", "eqwt_step140_LOO_min", "Lower whisker end of the diamond."),
            ("Dp140-loss step, leave-one-animal-out maximum", "eqwt_step140_LOO_max", "Upper whisker end of the diamond."),
            ("Leave-one-animal-out recomputations", "n_LOO_recomputations", "Number of animals left out in turn (each contributing animal once).")]
    global SUBSTEP_SPEC; SUBSTEP_SPEC = spec
    cols = [("Sub-cluster", L(st.subcluster), "Sub-cluster of PN_L6_Htr2c.")] + [(h, L(st[c]), d) for h, c, d in spec]
    exp = {"Sub-cluster": SUB}
    for h, c, d in spec:
        exp[h] = [sr.loc[k, c] for k in SUB]
    check(S, "E", "animals per sub-cluster and genotype equal the animals with nuclei in the per-animal table", all(int(st.loc[i, f"n_animals_{g_}"]) == int(((PA_SUB.subcluster == k) & (PA_SUB.Condition == g_) & (PA_SUB.n_nuclei > 0)).sum()) for i, k in enumerate(SUB) for g_ in GT))
    items.append(NB(S, "E", "Fig. 4E. One row per PN_L6_Htr2c sub-cluster: genotype steps of the Down-113 module from pooled nuclei (bars) and with animals weighted equally (diamonds), with leave-one-animal-out ranges (whiskers). Unit: animals for the diamonds and whiskers, nuclei for the bars. No test is drawn. " + NOTE_CW,
                    cols, "nuclei (bars); animals (diamonds, whiskers)", "none drawn", exp=exp,
                    source="results/LA/G5_subcluster_steps.tsv", row_unit="one row per sub-cluster"))
    p = rt(f"{RES}/LA/G5_subcluster_per_animal.tsv")
    p["s_ord"] = p.subcluster.map({s: i for i, s in enumerate(SUB)}); p["c_ord"] = p.Condition.map({c: i for i, c in enumerate(GT)})
    p = p.sort_values(["s_ord", "c_ord", "Sample"], kind="stable").reset_index(drop=True)
    assert len(p) == 48
    pr = rt(f"{RES}/LA/G5_subcluster_per_animal.tsv")
    VC = f"{CWMOD}_eqWT_units"; p["CW_Down113_eqWT_units"] = p[VC]
    key = {(a, b): (n, l, v) for a, b, n, l, v in zip(pr.subcluster, pr.Sample, pr.n_nuclei, pr.lt5_nuclei, pr[VC])}
    drawn = p.CW_Down113_eqWT_units.notna()
    hollow = p.lt5_nuclei.astype(str).str.lower().eq("true") & drawn
    check(S, "F", "drawn points are the animals with nuclei; hollow those with fewer than 5", (drawn == (p.n_nuclei > 0)).all() and (hollow == ((p.n_nuclei > 0) & (p.n_nuclei < 5))).all(), str(int(hollow.sum())))
    cols = [("Sub-cluster", L(p.subcluster), "Sub-cluster of PN_L6_Htr2c."), ("Animal", L(p.Sample), "Animal identifier."), ("Genotype", L(p.Condition), "WT, mdx23 or mdx52."),
            ("Nuclei of the animal in the sub-cluster", L(p.n_nuclei), "Nuclei of the animal that fall in the sub-cluster."),
            ("Fewer than 5 nuclei", L(p.lt5_nuclei.astype(str).str.lower().eq("true")), "True when the animal has fewer than 5 nuclei in the sub-cluster (hollow point)."),
            ("Down-113 module, WT mean = 1 within sub-cluster (y)", L(p.CW_Down113_eqWT_units), "Animal mean of the module score divided by the mean of the WT animal means of the sub-cluster; empty where the animal has no nucleus in the sub-cluster (point not drawn)."),
            ("Drawn as a point", L(drawn), "True when the animal has a value in the sub-cluster.")]
    expc = {"Sub-cluster": p.subcluster.tolist(), "Animal": p.Sample.tolist(),
            "Nuclei of the animal in the sub-cluster": [key[(a, b)][0] for a, b in zip(p.subcluster, p.Sample)],
            "Down-113 module, WT mean = 1 within sub-cluster (y)": [key[(a, b)][2] for a, b in zip(p.subcluster, p.Sample)],
            "Drawn as a point": [not math.isnan(key[(a, b)][2]) for a, b in zip(p.subcluster, p.Sample)]}
    items.append(NB(S, "F", "Fig. 4F. One row per sub-cluster and animal: Down-113 module in PN_L6_Htr2c, WT mean = 1 within the sub-cluster (points; " + f"{int(drawn.sum())} drawn of {len(p)} rows). Unit: animals. No test is drawn. The horizontal jitter of the points is random and is not tabulated.",
                    cols, "animals", "none drawn", exp=expc, source="results/LA/G5_subcluster_per_animal.tsv", row_unit="one row per sub-cluster and animal"))
    bars = p[drawn].groupby(["subcluster", "Condition"]).CW_Down113_eqWT_units.agg(["count", "mean"]).reset_index()
    bars["s_ord"] = bars.subcluster.map({s: i for i, s in enumerate(SUB)}); bars["c_ord"] = bars.Condition.map({c: i for i, c in enumerate(GT)})
    bars = bars.sort_values(["s_ord", "c_ord"]).reset_index(drop=True)
    assert len(bars) == 12
    eq = {"WT": lambda k: 1.0, "mdx23": lambda k: sr.loc[k, "eqwt_mdx23"], "mdx52": lambda k: sr.loc[k, "eqwt_mdx52"]}
    for k, c, m in zip(bars.subcluster, bars.Condition, bars["mean"]):
        check(S, "F", f"bar mean equals the equal-weight mean of the steps table ({k}, {c})", close(m, eq[c](k), 1e-9), f"{m} vs {eq[c](k)}")
    items.append(NB(S, "F", "Fig. 4F (continued). Bars: mean of the animal values per sub-cluster and genotype.",
                    [("Sub-cluster", L(bars.subcluster), "Sub-cluster."), ("Genotype", L(bars.Condition), "Genotype."),
                     ("Animals drawn", L(bars["count"]), "Animals with a point in the group."),
                     ("Mean of the animal values (bar)", L(bars["mean"]), "Mean of the drawn points (bar height).")],
                    "animals", "none", exp={"Mean of the animal values (bar)": [eq[c](k) for k, c in zip(bars.subcluster, bars.Condition)]},
                    source="results/LA/G5_subcluster_steps.tsv (eqwt_mdx23, eqwt_mdx52)", row_unit="one row per sub-cluster and genotype"))
    return items


def fig4_items():
    """Fig. 4 after revision round 5 (2026-10-05/06): A to D are the cell-wise blocks that were Fig. 3B to 3E,
    E and F the sub-cluster blocks that were Fig. 4B and 4C. Values unchanged; only sheet and panel letters move."""
    return _fig4_cellwise_items() + _fig4_subcluster_items()


# ----------------------------------------------------------------------------------------------
# Figure 3 (regrouped in revision round 5, 2026-10-05/06)
# ----------------------------------------------------------------------------------------------
UMAP_CSV = DR.mirror("2026-10-05_htr2c_subcluster_umap/data/PN_L6_Htr2c_subcluster_umap.csv")
SUBLAB_CSV = DR.mirror("2026-09-03_full_reaudit/K_pb_modules/data/PN_L6_Htr2c_subclusters_markers_modules.csv")
_G5S = rt(f"{RES}/LA/G5_subcluster_steps.tsv"); _G5S = _G5S[_G5S.set == CWMOD].set_index("subcluster")
UMAP_N_SUB = {k: int(_G5S.loc[k, ["n_nuclei_WT", "n_nuclei_mdx23", "n_nuclei_mdx52"]].sum()) for k in ["sc0", "sc1", "sc2", "sc3"]}   # stage 3 B1: from the sub-cluster table of the mirror
UMAP_N_GT = {"WT": NWT, "mdx23": N23, "mdx52": N52}               # mdx23 and mdx52 = nuclei of the cell-wise test (Fig. 4A); WT of the vs-WT test


def umap3b_items(S):
    """Fig. 3B: one row per PN_L6_Htr2c nucleus, UMAP coordinates of the re-clustering run and the sub-cluster labels of the paper
    (K_pb_modules sc0-sc3, joined by cell barcode, as in Analysis/2026-10-05_htr2c_subcluster_umap/plot_subcluster_umap.py)."""
    um = rd(UMAP_CSV)
    lab = rd(SUBLAB_CSV, usecols=["cell", "subcluster", "Sample", "Condition"])
    assert um.cell.is_unique and lab.cell.is_unique
    d = um.merge(lab[["cell", "subcluster"]], on="cell", how="inner", validate="one_to_one")
    assert len(d) == len(um) == len(lab) == N_PN, (len(um), len(lab), len(d))
    d["sub"] = "sc" + d.subcluster.astype(int).astype(str)
    d["s_ord"] = d["sub"].map({s: i for i, s in enumerate(SUB)}); d["c_ord"] = d.Condition.map({c: i for i, c in enumerate(GT)})
    assert d.s_ord.notna().all() and d.c_ord.notna().all()
    d = d.sort_values(["s_ord", "c_ord", "Sample", "cell"], kind="stable").reset_index(drop=True)
    cols = [("Nucleus", L(d.cell), "Nucleus identifier (library prefix and cell barcode, as in the Seurat object)."),
            ("UMAP 1 (x)", L(d.UMAP_1), "x axis. UMAP coordinate 1 of the PN_L6_Htr2c re-clustering run (20 principal components, uwot, seed 42)."),
            ("UMAP 2 (y)", L(d.UMAP_2), "y axis. UMAP coordinate 2 of the same run."),
            ("Sub-cluster", L(d["sub"]), "Sub-cluster of PN_L6_Htr2c (sc0 to sc3, the labels used in Fig. 3C and Fig. 4E and 4F); colour of the point."),
            ("Animal", L(d.Sample), "Animal identifier."),
            ("Genotype", L(d.Condition), "WT, mdx23 or mdx52.")]
    # independent expectations: fresh reads of the two tables, matched by nucleus
    umr = rd(UMAP_CSV); labr = rd(SUBLAB_CSV, usecols=["cell", "subcluster", "Sample", "Condition"])
    ku = {c: (x, y) for c, x, y in zip(umr.cell, umr.UMAP_1, umr.UMAP_2)}
    kl = {c: (s, a, g) for c, s, a, g in zip(labr.cell, labr.subcluster, labr.Sample, labr.Condition)}
    exp = {"UMAP 1 (x)": [ku[c][0] for c in d.cell], "UMAP 2 (y)": [ku[c][1] for c in d.cell],
           "Sub-cluster": [f"sc{int(kl[c][0])}" for c in d.cell],
           "Animal": [kl[c][1] for c in d.cell],          # from the label table; the written column comes from the UMAP table
           "Genotype": [kl[c][2] for c in d.cell]}
    check(S, "B", "nuclei equal those of the UMAP table and of the sub-cluster table", set(d.cell) == set(umr.cell) == set(labr.cell) and len(d) == len(umr) == N_PN)
    check(S, "B", "animal and genotype agree between the UMAP table and the sub-cluster table",
          all(kl[c][1] == a and kl[c][2] == g for c, a, g in zip(umr.cell, umr.Sample, umr.Condition)))
    nsub = d["sub"].value_counts().to_dict()
    check(S, "B", "nuclei per sub-cluster equal G5_subcluster_steps.tsv of the mirror", nsub == UMAP_N_SUB, str(nsub))
    ngt = d.Condition.value_counts().to_dict()
    check(S, "B", "nuclei per genotype equal the cell-wise tests of the mirror (mdx23 and mdx52 vs each other, WT vs mdx23)", ngt == UMAP_N_GT, str(ngt))
    na = d.groupby("Condition").Sample.nunique().to_dict()
    check(S, "B", "12 animals, 4 per genotype", na == {"WT": 4, "mdx23": 4, "mdx52": 4}, str(na))
    pa = rt(f"{RES}/LA/G5_subcluster_per_animal.tsv")
    want = {(s, a): int(n) for s, a, n in zip(pa.subcluster, pa.Sample, pa.n_nuclei) if int(n) > 0}
    got = {k: int(v) for k, v in d.groupby(["sub", "Sample"]).size().items()}
    check(S, "B", "nuclei per sub-cluster and animal equal results/LA/G5_subcluster_per_animal.tsv (Fig. 4F)", got == want,
          f"{len(set(got.items()) ^ set(want.items()))} differing pairs")
    return [NB(S, "B", "Fig. 3B. One row per nucleus: UMAP of the 3,482 PN_L6_Htr2c nuclei (WT, mdx23 and mdx52) coloured by sub-cluster (points). Unit: nuclei. No test is drawn. "
               "The plotting order of the points is random and is not tabulated.",
               cols, "nuclei", "none drawn", exp=exp,
               source="Analysis/2026-10-05_htr2c_subcluster_umap/data/PN_L6_Htr2c_subcluster_umap.csv; K_pb_modules/data/PN_L6_Htr2c_subclusters_markers_modules.csv",
               row_unit="one row per nucleus")]


def fig3_items():
    """Fig. 3 after revision round 5: A schematic (Contents only), B new sub-cluster UMAP, C the v3 block of Fig. 4a (markers per
    sub-cluster), D the v3 block of Supplementary Fig. 7d (human-mouse marker correspondence). C and D are copied unchanged."""
    S = "Fig. 3"
    return (umap3b_items(S)
            + [Raw(S, "C", "DR:Fig4", *bspan("DR:Fig4", 0), mode="supp", newprefix="Fig. 3C"),
               Raw(S, "D", "DR:SuppFig7", *bspan("DR:SuppFig7", 0), mode="supp", newprefix="Fig. 3D")])


def s7_items():
    """Supplementary Fig. 7 after revision round 5: panels A to C of v3 (its panel d moved to Fig. 3D)."""
    return [Raw("Supplementary Fig. 7", None, "SuppFig7", 0, 36)]


# ----------------------------------------------------------------------------------------------
# Figure 5
# ----------------------------------------------------------------------------------------------
CONTRASTS = ["Dp427-only step (mdx23 vs WT)", "mdx52 vs WT", "Dp140-loss step (mdx23 vs mdx52)"]
CLASSES = ["SFARI", "SynGO", "SynGO_post_only", "GENCC"]
CLASS_LABEL = {"SFARI": "SFARI 1+2", "SynGO": "SynGO", "SynGO_post_only": "SynGO postsynaptic-only", "GENCC": "GenCC NDD", "G2P_DD": "G2P DD"}


def string136_items(S, PL, PRE):
    """STRING network of the 136 genes: nodes, edges, components and the expression-matched null (panel PL of sheet S)."""
    items = []
    # ---- B: STRING network of the 136
    e = rt(f"{RES}/LB2/S136_edges.tsv"); e = e[e.combined_score >= 0.4].reset_index(drop=True)
    comps = rt(f"{RES}/LB2/S136_components.tsv")
    mem = rt(f"{RES}/LB1/g9_membership_136.tsv").set_index("gene")
    assert len(mem) == NCW and set(mem.index) == set(canon136().gene)
    deg = pd.concat([e.gene_A, e.gene_B]).value_counts()
    comp_of = {}
    for _, r in comps.iterrows():
        for gname in str(r.genes).split(";"):
            comp_of[gname] = int(r.component)
    ecomp = e.gene_A.map(comp_of)
    epc = ecomp.value_counts()
    for _, r in comps.iterrows():
        check(S, PL, f"edges of component {int(r.component)} recounted from the edge table", int(epc.get(int(r.component), 0)) == int(r.n_edges))
    check(S, PL, "every edge joins two genes of one component", (ecomp == e.gene_B.map(comp_of)).all())
    nodes = sorted(deg.index, key=lambda g_: (comp_of[g_], -deg[g_], g_))
    pbsig = [bool(pd.notna(mem.loc[g_, "PB_padj"]) and mem.loc[g_, "PB_padj"] < 0.05) for g_ in nodes]
    memraw = rt(f"{RES}/LB1/g9_membership_136.tsv").set_index("gene")
    cols = [("Gene", nodes, "Gene symbol (mouse) of the 136-gene set with at least one STRING edge."),
            ("Direction on Dp140 loss", [DIR_LOW if mem.loc[g_, "direction"] == "Down" else DIR_HIGH for g_ in nodes], "Fill colour: lower or higher in mdx52 than in mdx23."),
            ("Edges of the gene (degree)", [int(deg[g_]) for g_ in nodes], "Number of STRING edges of the gene within the 136 (combined score at least 0.4)."),
            ("Node size, points squared", [10 + 7 * int(deg[g_]) for g_ in nodes], "Marker area, 10 plus 7 times the degree."),
            ("Pseudo-bulk adjusted p value below 0.05 (outline)", pbsig, "True for genes with a pseudo-bulk DESeq2 adjusted p value below 0.05 (black outline)."),
            ("Connected component", [comp_of[g_] for g_ in nodes], "Component number from the component table; component 1 is the large connected block.")]
    expn = {"Gene": nodes,
            "Direction on Dp140 loss": [DIR_LOW if memraw.loc[g_, "direction"] == "Down" else DIR_HIGH for g_ in nodes],
            "Edges of the gene (degree)": [int(sum(1 for x_, y_ in zip(e.gene_A, e.gene_B) if g_ in (x_, y_))) for g_ in nodes],
            "Pseudo-bulk adjusted p value below 0.05 (outline)": [bool(memraw.loc[g_, "PB_padj"] < 0.05) if pd.notna(memraw.loc[g_, "PB_padj"]) else False for g_ in nodes],
            "Connected component": [comp_of[g_] for g_ in nodes]}
    check(S, PL, "nodes with an edge equal the genes of the components with two or more genes; edges equal their sum", len(nodes) == int(comps.loc[comps["size"] > 1, "size"].sum()) and len(e) == int(comps.n_edges.sum()))
    items.append(NB(S, PL, PRE + ". One row per drawn node: the " + f"{len(nodes)}" + " genes of the 136-gene set with at least one STRING v12 interaction (combined score at least 0.4). Unit: genes. The " + f"{NCW - len(nodes)}" + " genes without an edge are not drawn. Node positions come from a force-directed layout (Kamada-Kawai with overlap removal, seed 20260929) and are not tabulated.",
                    cols, "genes", "STRING v12 interaction score (network); see the enrichment block", exp=expn,
                    source="results/LB2/S136_edges.tsv; S136_components.tsv; results/LB1/g9_membership_136.tsv", row_unit="one row per gene"))
    cols = [("Gene A", L(e.gene_A), "First gene of the interaction."), ("Gene B", L(e.gene_B), "Second gene of the interaction."),
            ("STRING combined score", L(e.combined_score), "STRING v12 combined score (0 to 1), at least 0.4."),
            ("Connected component", [comp_of[x_] for x_ in e.gene_A], "Component containing both genes.")]
    er = rt(f"{RES}/LB2/S136_edges.tsv")
    items.append(NB(S, PL, PRE + " (continued). One row per STRING edge among the 136 genes (" + f"{len(e)}" + " edges; grey lines). Unit: genes.",
                    cols, "genes", "none", exp={"Gene A": er.gene_A.tolist(), "Gene B": er.gene_B.tolist(), "STRING combined score": er.combined_score.tolist()},
                    source="results/LB2/S136_edges.tsv", row_unit="one row per edge"))
    cp = comps.copy()
    cpr = rt(f"{RES}/LB2/S136_components.tsv")
    cols = [("Component", L(cp.component), "Component number."), ("Genes in the component", L(cp["size"]), "Number of genes."), ("Edges in the component", L(cp.n_edges), "Number of edges."),
            ("Drawn", L(cp["size"] > 1), "True for components with two or more genes; isolated genes are not drawn."), ("Genes", L(cp.genes), "Gene symbols separated by semicolons.")]
    check(S, PL, "components cover the signature once; isolates equal the genes without an edge", int(cp["size"].sum()) == NCW and int((cp["size"] == 1).sum()) == NCW - len(nodes))
    items.append(NB(S, PL, PRE + " (continued). One row per connected component of the STRING network of the 136 genes. Unit: genes.",
                    cols, "genes", "none", exp={"Component": cpr.component.tolist(), "Genes in the component": cpr["size"].tolist(), "Edges in the component": cpr.n_edges.tolist(), "Genes": cpr.genes.tolist()},
                    source="results/LB2/S136_components.tsv", row_unit="one row per component"))
    nsu = rt(f"{RES}/LB2/null_summary.tsv"); nsu = nsu[(nsu.set == DS.label("S136")) & (nsu.setting == "baseMean_20bins") & (nsu.role == "main")].reset_index(drop=True)
    assert len(nsu) == 3
    nr = rt(f"{RES}/LB2/null_summary.tsv"); nr = nr[(nr.set == DS.label("S136")) & (nr.setting == "baseMean_20bins") & (nr.role == "main")].reset_index(drop=True)
    names = {"edges": "STRING edges", "genes_with_edge": "Genes with an edge", "largest_cc": "Genes in the largest connected component"}
    cols = [("Metric", [names[k] for k in nsu.metric], "Network statistic."), ("Observed", L(nsu.observed), "Value in the 136 genes."),
            ("Expression-matched null, mean", L(nsu.null_mean), "Mean over 2,000 random 136-gene sets matched on mean expression (20 bins)."),
            ("Null standard deviation", L(nsu.null_sd), "Standard deviation of the null."),
            ("Null 2.5th percentile", L(nsu.null_q025), "Lower end of the central 95% of the null."), ("Null 97.5th percentile", L(nsu.null_q975), "Upper end."),
            ("Null draws at or above the observed value", L(nsu.n_null_ge_obs), "Draws with a value at least the observed one."),
            ("One-sided empirical p value", L(nsu.p_empirical), "(1 + draws at or above) / (1 + draws) as reported by the analysis.")]
    items.append(NB(S, PL, PRE + " (continued). Network statistics of the 136 genes against 2,000 expression-matched random sets (values quoted in the text; not drawn). Unit: genes. Test: one-sided empirical p value from 2,000 expression-matched draws.",
                    cols, "genes", "expression-matched permutation, one-sided empirical p (2,000 draws)",
                    exp={"Observed": nr.observed.tolist(), "Expression-matched null, mean": nr.null_mean.tolist(), "Null standard deviation": nr.null_sd.tolist(),
                         "Null 2.5th percentile": nr.null_q025.tolist(), "Null 97.5th percentile": nr.null_q975.tolist(),
                         "Null draws at or above the observed value": nr.n_null_ge_obs.tolist(), "One-sided empirical p value": nr.p_empirical.tolist()},
                    source="results/LB2/null_summary.tsv (" + DS.label("S136") + ", baseMean_20bins, main)", row_unit="one row per statistic", status="new (not drawn)"))
    return items


def fig5_items():
    S = "Fig. 5"
    s = rt(f"{RES}/LD/G2_class_tests_main_summary.tsv")
    a = rt(f"{RES}/LD/G2_class_tests_all.tsv"); a = a[a.setting == "main"]
    assert len(s) == 15 and len(a) == 15 and (s.universe == N_UNIV).all() and (a.draws == 20000).all()
    m = s.merge(a[["contrast", "set", "mean_stat_in", "mean_stat_out", "draws", "n_in"]], on=["contrast", "set"], suffixes=("", "_a"))
    assert (m.n_in == m.n_in_a).all()
    def block(sets, drawn):
        rows = m[m.set.isin(sets)].copy()
        rows["s_ord"] = rows.set.map({k: i for i, k in enumerate(sets)}); rows["c_ord"] = rows.contrast.map({c: i for i, c in enumerate(CONTRASTS)})
        rows = rows.sort_values(["s_ord", "c_ord"]).reset_index(drop=True)
        return rows
    b = block(CLASSES, True)
    assert len(b) == 12
    # R6 2026-10-13 (author decision on the expressed-gene universe): the left panel draws the class mean minus the
    # mean of all other expressed genes with the two-sided rank-sum p; the right panel the detection-matched shift.
    lab_l = [pfmt5(p) for p in b.ranksum_p_two_sided]
    lab_r = [pfmt5(p, matched=True) for p in b.matched_p_one_sided]
    cols = [("Contrast", L(b.contrast), "Gene ranking used: the three contrasts of PN_L6_Htr2c."),
            ("Gene class", [CLASS_LABEL[k] for k in b.set], "Curated gene class (mouse genes mapped one-to-one to human)."),
            ("Expressed genes in the ranking", L(b.universe), "Genes of the universe (7,687 expressed genes)."),
            ("Genes of the class in the ranking", L(b.n_in), "Genes of the class in the universe."),
            ("Mean z of the class", L(b.mean_stat_in), "Mean signed Wilcoxon z of the class genes."),
            ("Mean z of all other genes", L(b.mean_stat_out), "Mean signed Wilcoxon z of the other expressed genes."),
            ("Class mean minus rest (bar, left panel)", L(b.mean_stat_in - b.mean_stat_out), "Mean z of the class minus the mean z of all other expressed genes; positive = lower in the genotype lacking more isoforms."),
            ("Wilcoxon rank-sum p value, two-sided (left panel)", L(b.ranksum_p_two_sided), "Class genes against all other expressed genes, without matching."),
            ("p label printed in the left panel", lab_l, "p printed when p<0.05 (two significant digits, m×10^e below 0.001), otherwise n.s."),
            ("Detection-matched shift (bar, right panel)", L(b.matched_shift), "Mean signed Wilcoxon z of the class minus the mean of detection-matched random gene sets (20 detection bins, 20,000 draws); positive = lower in the genotype lacking more isoforms."),
            ("One-sided empirical p value (right panel)", L(b.matched_p_one_sided), "Fraction of the 20,000 matched draws at or above the observed shift (with the observed draw counted)."),
            ("p label printed in the right panel", lab_r, "p printed when p<0.05 (two significant digits, m×10^e below 0.001; p<5×10⁻⁵ at the floor of 20,000 draws), otherwise n.s."),
            ("Benjamini-Hochberg q over five classes", L(b.BH_q_5classes), "q value of the matched p across the five classes tested per contrast (not drawn).")]
    expd = {"Contrast": s.set_index(["contrast", "set"]).loc[list(zip(b.contrast, b.set))].reset_index().contrast.tolist()}
    srx = s.set_index(["contrast", "set"]); arx = a.set_index(["contrast", "set"])
    keys = list(zip(b.contrast, b.set))
    expd.update({"Detection-matched shift (bar, right panel)": [arx.loc[k, "matched_shift"] for k in keys],
                 "One-sided empirical p value (right panel)": [arx.loc[k, "matched_p_one_sided"] for k in keys],
                 "Genes of the class in the ranking": [arx.loc[k, "n_in"] for k in keys],
                 "Mean z of the class": [arx.loc[k, "mean_stat_in"] for k in keys],
                 "Mean z of all other genes": [arx.loc[k, "mean_stat_out"] for k in keys],
                 "Class mean minus rest (bar, left panel)": [arx.loc[k, "mean_stat_in"] - arx.loc[k, "mean_stat_out"] for k in keys],
                 "Benjamini-Hochberg q over five classes": [srx.loc[k, "BH_q_5classes"] for k in keys],
                 "Wilcoxon rank-sum p value, two-sided (left panel)": [srx.loc[k, "ranksum_p_two_sided"] for k in keys],
                 "p label printed in the left panel": [pfmt5(srx.loc[k, "ranksum_p_two_sided"]) for k in keys],
                 "p label printed in the right panel": [pfmt5(arx.loc[k, "matched_p_one_sided"], matched=True) for k in keys]})
    check(S, "A", "rank-sum p of the summary equals the all-settings table", all(close(float(srx.loc[k, "ranksum_p_two_sided"]), float(arx.loc[k, "ranksum_p_two_sided"]), 1e-12) for k in keys))
    n136 = b[(b.contrast == CONTRASTS[2])].set_index("set")
    check(S, "A", "Dp140-loss step rows: matched p on the grid of the 20,000 draws ((k + 1) / 20,001)", all(abs(float(n136.loc[k_, "matched_p_one_sided"]) * 20001 - round(float(n136.loc[k_, "matched_p_one_sided"]) * 20001)) < 1e-6 for k_ in CLASSES))
    items = [NB(S, "A", "Fig. 5A. One row per gene class and contrast: class mean minus the mean of all other expressed genes on the cell-wise rankings of PN_L6_Htr2c (bars, left) and the shift against detection-matched gene sets (bars, right). Unit: genes (7,687 in the universe). Test: two-sided Wilcoxon rank-sum test against all other expressed genes (left); one-sided empirical p value from 20,000 detection-matched draws (right). " + NOTE_CW,
                cols, "genes (7,687 expressed genes)", "two-sided Wilcoxon rank-sum test against all other expressed genes; detection-matched permutation, one-sided empirical p (20,000 draws)", exp=expd,
                source="results/LD/G2_class_tests_main_summary.tsv; G2_class_tests_all.tsv (setting main)", row_unit="one row per gene class and contrast")]
    g = block(["G2P_DD"], False)
    assert len(g) == 3
    keys = list(zip(g.contrast, g.set))
    cols = [("Contrast", L(g.contrast), "Ranking."), ("Gene class", [CLASS_LABEL[k] for k in g.set], "G2P developmental-disorder class."),
            ("Genes of the class in the ranking", L(g.n_in), "Genes in the universe."), ("Detection-matched shift", L(g.matched_shift), "As in the block above."),
            ("One-sided empirical p value", L(g.matched_p_one_sided), "As in the block above."),
            ("Mean z of the class", L(g.mean_stat_in), "Mean signed Wilcoxon z of the class."), ("Mean z of all other genes", L(g.mean_stat_out), "Mean signed Wilcoxon z of the others."),
            ("Class mean minus rest", L(g.mean_stat_in - g.mean_stat_out), "As in the block above (left panel)."),
            ("Wilcoxon rank-sum p value, two-sided", L(g.ranksum_p_two_sided), "As in the block above (left panel).")]
    items.append(NB(S, "A", "Fig. 5A (continued). G2P developmental-disorder class, computed with the same procedures and not drawn. Unit: genes. Test: two-sided Wilcoxon rank-sum test against all other expressed genes; one-sided empirical p value from 20,000 detection-matched draws. Cell-wise p values treat nuclei as independent.",   # R24 (R-L4-05)
                    cols, "genes (7,687 expressed genes)", "two-sided Wilcoxon rank-sum test against all other expressed genes; detection-matched permutation, one-sided empirical p (20,000 draws)",
                    exp={"Detection-matched shift": [arx.loc[k, "matched_shift"] for k in keys], "One-sided empirical p value": [arx.loc[k, "matched_p_one_sided"] for k in keys],
                         "Mean z of the class": [arx.loc[k, "mean_stat_in"] for k in keys],
                         "Class mean minus rest": [arx.loc[k, "mean_stat_in"] - arx.loc[k, "mean_stat_out"] for k in keys],
                         "Wilcoxon rank-sum p value, two-sided": [arx.loc[k, "ranksum_p_two_sided"] for k in keys]},
                    source="results/LD/G2_class_tests_main_summary.tsv", row_unit="one row per contrast", status="new (not drawn)"))

    items += membership136_items(S, "B", "Fig. 5B")
    return items


# ----------------------------------------------------------------------------------------------
# Figure 7
# ----------------------------------------------------------------------------------------------
def regulon_cellwise_items(S, PL, PRE):
    """Nucleus-level test of regulon activity, 192 regulons, mdx23 against mdx52 (author decision 2026-09-29: the cell-wise
    result is drawn in Figure 7A). x of the panel = Cohen's d of mdx52 against mdx23 (the table holds mdx23 minus mdx52)."""
    F = f"{RES}/LC/G11a_regulon_cellwise_all.tsv"
    t = rt(F); t = t[t.contrast == "mdx23_vs_mdx52"].reset_index(drop=True)
    tr = rt(F); tr = tr[tr.contrast == "mdx23_vs_mdx52"].set_index("regulon")
    assert len(t) == 192 and t.regulon.is_unique
    t = t.sort_values(["wilcox_q", "wilcox_p", "regulon"], kind="stable").reset_index(drop=True)
    sig = t.wilcox_q < 0.05
    low = sig & (t.mean_diff > 0); high = sig & (t.mean_diff < 0)
    cand = t.candidate13.astype(str).str.lower().eq("true")
    _lim = pd.read_csv(DR.mirror("2026-04-27_results_inventory/F6_SCENIC/F6_limma_dp140_regulon_stats.csv"))
    check(S, PL, "192 regulons; candidates equal the limma p<0.05 regulons of the mirror (F6_limma_dp140_regulon_stats.csv)",
          len(t) == 192 and set(t.regulon[cand]) == set(_lim.regulon[_lim["P.Value"] < 0.05]), str((len(t), int(sig.sum()), int(low.sum()), int(high.sum()), int(cand.sum()), int((cand & sig).sum()))))
    NSIG, NCAND = int(sig.sum()), int(cand.sum())
    d = -t.cohen_d_nuclei
    direction = [DIR_LOW if a_ else (DIR_HIGH if b_ else "not significant") for a_, b_ in zip(low, high)]
    cols = [("Regulon", L(t.regulon), "SCENIC regulon of PN_L6_Htr2c (transcription factor with its predicted targets)."),
            ("Nuclei, mdx23", L(t.n_nuclei_mdx23), "mdx23 nuclei in the test."), ("Nuclei, mdx52", L(t.n_nuclei_comp), "mdx52 nuclei in the test."),
            ("Mean activity, mdx23", L(t.mean_mdx23), "Mean AUCell activity over the mdx23 nuclei."), ("Mean activity, mdx52", L(t.mean_comp), "Mean AUCell activity over the mdx52 nuclei."),
            ("Cohen's d, mdx52 against mdx23 (x)", L(d), "Standardized difference of the nucleus-level activities; negative values are lower in mdx52."),
            ("Wilcoxon p value", L(t.wilcox_p), "Two-sided Wilcoxon rank-sum test with nuclei as the unit."),
            ("Benjamini-Hochberg q over the 192 regulons", L(t.wilcox_q), "q value across the 192 regulons; the panel draws its negative log10 (y)."),
            ("Rank by p value", L(t.wilcox_rank), "Rank among the 192 regulons."),
            ("Call at q<0.05", direction, "Fill colour: lower or higher in mdx52 at q<0.05, otherwise grey."),
            ("Candidate regulon (outline)", L(cand), f"True for the {NCAND} regulons at nominal p<0.05 in the comparison of animal means (black outline).")]
    exp = {"Regulon": t.regulon.tolist(), "Mean activity, mdx23": [tr.loc[k, "mean_mdx23"] for k in t.regulon], "Mean activity, mdx52": [tr.loc[k, "mean_comp"] for k in t.regulon],
           "Cohen's d, mdx52 against mdx23 (x)": [-tr.loc[k, "cohen_d_nuclei"] for k in t.regulon], "Wilcoxon p value": [tr.loc[k, "wilcox_p"] for k in t.regulon],
           "Benjamini-Hochberg q over the 192 regulons": [tr.loc[k, "wilcox_q"] for k in t.regulon]}
    return [NB(S, PL, PRE + ". One row per regulon: nucleus-level activity of the 192 SCENIC regulons of PN_L6_Htr2c in mdx23 (1,095 nuclei) and mdx52 (906 nuclei) (points). Unit: nuclei. Test: Wilcoxon rank-sum test, Benjamini-Hochberg q over the 192 regulons. " + NOTE_CW,
               cols, "nuclei (1,095 mdx23; 906 mdx52)", "Wilcoxon rank-sum test, two-sided, Benjamini-Hochberg over 192 regulons", exp=exp,
               source="results/LC/G11a_regulon_cellwise_all.tsv", row_unit="one row per regulon")]


def fig7_items():
    S = "Fig. 7"
    items = regulon_cellwise_items(S, "A", "Fig. 7A") + [Raw(S, "B", "DR:Fig7", *bspan("DR:Fig7", 0, 1), mode="supp", newprefix="Fig. 7B")]
    OVL = f"{RES}/LC/G11b_target_overlap_candidates13.tsv"
    GEN = f"{RES}/LC/G11b_overlap_genes_candidates13.tsv"
    MEMP = f"{RES}/LB1/g9_membership_136.tsv"
    ov = rt(OVL); gn = rt(GEN); mem = rt(MEMP).set_index("gene")
    assert ov.candidate13.all() and len(ov) == int(pd.read_csv(DR.mirror("2026-04-27_results_inventory/F6_SCENIC/F6_limma_dp140_regulon_stats.csv"))["P.Value"].lt(0.05).sum())
    cnt = gn.groupby("TF").size()
    for _, r in ov.iterrows():
        check(S, "C", f"{r.TF}: overlap_136 equals the number of link rows", int(r.overlap_136) == int(cnt.get(r.TF, 0)))
        check(S, "C", f"{r.TF}: not its own target in the link rows", r.TF not in set(gn.loc[gn.TF == r.TF, "gene"]))
    tf_with = ov.loc[ov.overlap_136 > 0].sort_values(["overlap_136", "n_targets"], ascending=[False, False]).TF.tolist()
    print("Fig. 7C regulons with a target:", tf_with)
    tf_idx = {tf: i for i, tf in enumerate(tf_with)}
    edges = [(r.TF, r.gene) for r in gn.itertuples()]
    targets = sorted(set(g for _, g in edges))
    targets = sorted(targets, key=lambda g: (np.mean([tf_idx[t] for t, gg in edges if gg == g]), g))
    check(S, "C", "links equal the sum of overlap_136 of the regulons; targets are distinct link targets", len(edges) == int(ov.overlap_136.sum()) and len(targets) == len({g_ for _, g_ in edges}))
    sf = set(mem.index[mem["SFARI"].astype(str).str.lower() == "true"])
    x_tf = {tf: i / max(1, len(tf_with) - 1) for i, tf in enumerate(tf_with)}
    x_tg = {g: i / max(1, len(targets) - 1) for i, g in enumerate(targets)}
    # links: order by TF draw order, then target draw order
    lk = gn.copy()
    lk["t_ord"] = lk.TF.map(tf_idx); lk["g_ord"] = lk.gene.map({g: i for i, g in enumerate(targets)})
    lk = lk.sort_values(["t_ord", "g_ord"]).reset_index(drop=True)
    for r in lk.itertuples():
        check(S, "C", f"{r.TF}-{r.gene}: direction and cell-wise log2 fold change agree with the membership table",
              direction_word(r.direction) == direction_word(mem.loc[r.gene, "direction"]))
        check(S, "C", f"{r.TF}-{r.gene}: cell-wise log2 fold change equals the membership table",
              abs(r.cw_avg_log2FC_mdx23_vs_mdx52 - mem.loc[r.gene, "cellwise_avg_log2FC_mdx23_vs_mdx52"]) < 1e-3)
    glk = rt(GEN)
    gl_map = {(a, b): i for i, (a, b) in enumerate(zip(glk.TF, glk.gene))}
    ix = [gl_map[(a, b)] for a, b in zip(lk.TF, lk.gene)]
    cols = [("Regulon transcription factor", L(lk.TF), "Transcription factor whose SCENIC regulon contains the target (upper row of the panel)."),
            ("Target gene", L(lk.gene), "Target gene of the regulon that belongs to the 136-gene set (lower row); the transcription factor is removed from its own targets."),
            ("Direction on Dp140 loss", [direction_word(d_) for d_ in lk.direction], "Lower or higher in mdx52 than in mdx23."),
            ("Cell-wise log2 fold change, mdx23 against mdx52", L(lk.cw_avg_log2FC_mdx23_vs_mdx52), "Seurat avg_log2FC of the target in PN_L6_Htr2c; positive values are higher in mdx23."),
            ("Cell-wise Bonferroni-adjusted p value", L(lk.cw_p_val_adj), "Seurat p_val_adj of the cell-wise Wilcoxon test."),
            ("Pseudo-bulk log2 fold change, mdx23 against mdx52", L(lk.pb_log2FC_mdx23_vs_mdx52), "DESeq2 log2 fold change from the per-animal pseudo-bulk profiles."),
            ("Pseudo-bulk adjusted p value", L(lk.pb_padj), "DESeq2 adjusted p value; empty where DESeq2 returned no value."),
            (f"In the {NPB} pseudo-bulk genes", L(lk.in_PB50), f"True when the target is one of the {NPB} genes called from the pseudo-bulk analysis."),
            ("Target is a SFARI 1+2 gene (triangle)", [g in sf for g in lk.gene], "True for SFARI Score 1 and 2 genes (MGI-strict human orthologs); drawn as an amber triangle."),
            ("Position of the regulon in the panel (x)", [x_tf[t] for t in lk.TF], "Horizontal position of the square, from 0 (left) to 1 (right)."),
            ("Position of the target in the panel (x)", [x_tg[g] for g in lk.gene], "Horizontal position of the target marker, from 0 (left) to 1 (right); targets are ordered by the mean position of their regulons, then by name.")]
    exp = {"Regulon transcription factor": glk.TF.iloc[ix].tolist(), "Target gene": glk.gene.iloc[ix].tolist(),
           "Cell-wise log2 fold change, mdx23 against mdx52": glk.cw_avg_log2FC_mdx23_vs_mdx52.iloc[ix].tolist(),
           "Cell-wise Bonferroni-adjusted p value": glk.cw_p_val_adj.iloc[ix].tolist(),
           "Pseudo-bulk log2 fold change, mdx23 against mdx52": glk.pb_log2FC_mdx23_vs_mdx52.iloc[ix].tolist(),
           "Pseudo-bulk adjusted p value": glk.pb_padj.iloc[ix].tolist(),
           f"In the {NPB} pseudo-bulk genes": glk.in_PB50.iloc[ix].tolist()}
    items.append(NB(S, "C", f"Fig. 7C. One row per link between a candidate regulon and a target in the 136-gene set ({len(edges)} links, {len(targets)} targets, {len(tf_with)} regulons; lines). Unit: genes. The overlap test of each regulon is in the next block. " + NOTE_CW + " Positions on the horizontal axis are given as drawn; the panel has no axis.",
                    cols, "genes", "none (links); hypergeometric test in the next block", exp=exp,
                    source="results/LC/G11b_overlap_genes_candidates13.tsv; results/LB1/g9_membership_136.tsv (SFARI)", row_unit="one row per regulon-target link"))
    o = ov.copy()
    o["drawn"] = o.TF.isin(tf_with)
    o["ord"] = o.TF.map(tf_idx)
    o = o.sort_values(["drawn", "ord", "TF"], ascending=[False, True, True]).reset_index(drop=True)
    orr = rt(OVL).set_index("TF")
    tfs = o.TF.tolist()
    for tf in tfs:
        check(S, "C", f"{tf}: down + up equals the overlap", int(orr.loc[tf, "overlap_down"]) + int(orr.loc[tf, "overlap_up"]) == int(orr.loc[tf, "overlap_136"]))
        check(S, "C", f"{tf}: direction counts equal the link rows",
              int(((gn.TF == tf) & (gn.direction == "Down")).sum()) == int(orr.loc[tf, "overlap_down"]) and int(((gn.TF == tf) & (gn.direction == "Up")).sum()) == int(orr.loc[tf, "overlap_up"]))
    def oc(h, c, d_, f=None):
        return (h, L(o[c]) if f is None else f, d_)
    cols = [("Regulon transcription factor", tfs, f"Candidate transcription factor ({len(tfs)} regulons)."),
            ("Drawn in the panel", L(o.drawn), f"True for the {len(tf_with)} regulons with at least one target in the 136-gene set."),
            ("Order in the panel (left to right)", [tf_idx.get(t) for t in tfs], f"Position from left to right; the {len(tfs) - len(tf_with)} regulons without a target are not drawn."),
            ("Highlighted (red square)", [t == HL for t in tfs], f"True for {HL}, drawn as a larger red square (the R17 panel highlights Zfp148 when it is a candidate, otherwise Hivep2)."),
            ("Transcription factor is in the 136-gene set", L(o.tf_in_136), "True when the gene of the transcription factor itself is in the 136."),
            ("Transcription factor is a target of its own regulon", L(o.tf_self_target), "True when the regulon lists the transcription factor as a target."),
            ("Targets of the regulon, transcription factor removed", L(o.n_targets), "Number of target genes after removing the transcription factor."),
            ("Targets in the 136-gene set", L(o.overlap_136), "Overlap with the 136 (the number of links in the block above)."),
            ("Of which lower in mdx52", L(o.overlap_down), "Targets in the 136 that are lower in mdx52."),
            ("Of which higher in mdx52", L(o.overlap_up), "Targets in the 136 that are higher in mdx52."),
            ("Expressed genes in the test universe", L(o.popB_N), "Genes expressed in the pseudo-bulk data (base mean of at least 5), minus the transcription factor when it is in that universe."),
            ("Targets among the expressed genes", L(o.popB_K), "Regulon targets inside that universe."),
            ("Genes of the 136 in the universe", L(o.popB_n), "Size of the drawn set within the universe."),
            ("Expected overlap", L(o.popB_expected), "Targets times genes of the 136 divided by the universe."),
            ("Fold enrichment", L(o.popB_fold), "Observed overlap divided by the expected overlap."),
            ("Hypergeometric p value, one-sided", L(o.popB_p), "Probability of at least the observed overlap (not adjusted; the 13 regulons were chosen on the same animals).")]
    cols += [("Population B: Benjamini-Hochberg q within the candidate regulons", L(o.popB_q13), "q value of the expressed-gene test over the candidate regulons."),   # R22 (R-L1-04)
             ("Population A: genes targeted by any of the 192 regulons", L(o.popA_N), "Genes targeted by at least one regulon (the population of Methods), minus the transcription factor."),
             ("Population A: targets", L(o.popA_K), "Regulon targets inside population A."), ("Population A: genes of the 136", L(o.popA_n), "Genes of the 136 inside population A."),
             ("Population A: overlap", L(o.popA_k), "Targets among the 136 inside population A."), ("Population A: expected overlap", L(o.popA_expected), "Targets times genes of the 136 divided by the population."),
             ("Population A: fold enrichment", L(o.popA_fold), "Observed overlap divided by the expected overlap."),
             ("Population A: hypergeometric p value, one-sided", L(o.popA_p), "Probability of at least the observed overlap in population A."),
             ("Population A: Benjamini-Hochberg q within the candidate regulons", L(o.popA_q13), "q value over the candidate regulons (the test reported in the text).")]
    from statsmodels.stats.multitest import multipletests
    check(S, "C", "R22: population A and B q values equal Benjamini-Hochberg over the candidate regulons", np.allclose(multipletests(o.popA_p, method="fdr_bh")[1], o.popA_q13, atol=1e-6) and np.allclose(multipletests(o.popB_p, method="fdr_bh")[1], o.popB_q13, atol=1e-6))
    exp = {"Regulon transcription factor": tfs}
    for h, c in [("Targets of the regulon, transcription factor removed", "n_targets"), ("Targets in the 136-gene set", "overlap_136"), ("Of which lower in mdx52", "overlap_down"),
                 ("Of which higher in mdx52", "overlap_up"), ("Expressed genes in the test universe", "popB_N"), ("Targets among the expressed genes", "popB_K"),
                 ("Genes of the 136 in the universe", "popB_n"), ("Expected overlap", "popB_expected"), ("Fold enrichment", "popB_fold"), ("Hypergeometric p value, one-sided", "popB_p"),
                 ("Transcription factor is in the 136-gene set", "tf_in_136"), ("Transcription factor is a target of its own regulon", "tf_self_target")]:
        exp[h] = [orr.loc[t, c] for t in tfs]
    exp["Drawn in the panel"] = [int(orr.loc[t, "overlap_136"]) > 0 for t in tfs]
    check(S, "C", "regulons without a target have overlap 0 in the table", all(int(orr.loc[t_, "overlap_136"]) == 0 for t_ in o.TF[~o.drawn]))
    print("Fig. 7C regulons without a target:", sorted(o.TF[~o.drawn]), "| highlighted:", HL, "with", int(orr.loc[HL, "overlap_136"]) if HL in orr.index else None, "links")
    items.append(NB(S, "C", "Fig. 7C (continued). One row per candidate regulon: overlap of its targets with the 136-gene set and hypergeometric test (" + HL + " highlighted). Unit: genes. Test: one-sided hypergeometric test in two populations, A, the genes targeted by at least one of the 192 regulons (the test reported in the text and Methods), and B, the expressed genes (the first test columns), with Benjamini-Hochberg q within the candidate regulons.",
                    cols, "genes", "hypergeometric test (one-sided), populations A and B; Benjamini-Hochberg within the candidate regulons", exp=exp,
                    source="results/LC/G11b_target_overlap_candidates13.tsv", row_unit="one row per regulon"))
    items.append(Raw(S, "D", "DR:Fig7", *bspan("DR:Fig7", 3, 5), mode="supp", newprefix="Fig. 7D"))
    return items


# ----------------------------------------------------------------------------------------------
# Supplementary Fig. 8
# ----------------------------------------------------------------------------------------------
def s8_items():
    from statsmodels.nonparametric.smoothers_lowess import lowess
    S = "Supplementary Fig. 8"
    items = [Raw(S, None, "SuppFig8", 0, 25)]
    check(S, "B", "R24: 35 exon rows 5' of the Dp260 first exons relabeled Dp427 only, 2 rows inside the Dp260 first exons relabeled Dp260 only, and the Dp140 and Dp71 first-exon rows labeled as such", items[0].r24_n == (35, 2, 2), str(items[0].r24_n))
    s = rt(f"{RES}/LB1/g14_brainspan_samples.tsv")
    per = rt(f"{RES}/LB1/g14_brainspan_periods.tsv")
    assert len(s) == 352 and s.Down_MGIstrict.notna().all() and s.Up_MGIstrict.notna().all() and len(per) == 7
    sr = rt(f"{RES}/LB1/g14_brainspan_samples.tsv")
    lx = np.log10(s.pcw.values)
    check(S, "C", "period order of the periods table equals first appearance in the sample table", list(per.period) == list(pd.unique(s.period)))
    check(S, "C", "samples per period sum to 352", int(per.n_samples.sum()) == 352)
    exp = {"Donor": sr.donor_id.tolist(), "Age": sr.age.tolist(), "Post-conception weeks": sr.pcw.tolist(),
           "Neocortical structure": sr.structure_acronym.tolist(), "Developmental period": sr.period.tolist(),
           "Age on the horizontal axis, log10 of post-conception weeks (x)": np.log10(sr.pcw.values).tolist(),
           "Down-113 module score, mean z (y)": sr.Down_MGIstrict.tolist(), "Up-23 module score, mean z (y)": sr.Up_MGIstrict.tolist()}
    cols = [("Donor", L(s.donor_id), "BrainSpan donor identifier."), ("Age", L(s.age), "Age of the donor as reported by BrainSpan."),
            ("Post-conception weeks", L(s.pcw), "Age converted to post-conception weeks."),
            ("Neocortical structure", L(s.structure_acronym), "BrainSpan structure abbreviation of the sample."),
            ("Developmental period", L(s.period), "Period of the sample (seven periods)."),
            ("Age on the horizontal axis, log10 of post-conception weeks (x)", L(lx), "x axis: base-10 logarithm of post-conception weeks."),
            ("Down-113 module score, mean z (y)", L(s.Down_MGIstrict), "Mean z score of the 113 genes lower in mdx52 (all 113 mapped by MGI-strict orthology) in the sample (orange points)."),
            ("Up-23 module score, mean z (y)", L(s.Up_MGIstrict), "Mean z score of the 23 genes higher in mdx52 (all 23 mapped) in the sample (green points).")]
    items.append(NB(S, "C", "Supplementary Fig. 8C. One row per BrainSpan neocortical sample: module scores of the cell-wise Down-113 and Up-23 gene sets over development (points; 352 samples). Unit: samples from 42 donors. No test is drawn; the tests of the legend use the donor means (last two blocks).",
                    cols, "samples (BrainSpan donors are not independent across samples)", "none drawn", exp=exp,
                    source="results/LB1/g14_brainspan_samples.tsv", row_unit="one row per sample"))
    # LOWESS
    lo_d = lowess(s.Down_MGIstrict.values, lx, frac=.45, return_sorted=True)
    lo_u = lowess(s.Up_MGIstrict.values, lx, frac=.45, return_sorted=True)
    check(S, "C", "LOWESS x values are the sorted sample ages for both modules", np.allclose(lo_d[:, 0], np.sort(lx)) and np.allclose(lo_u[:, 0], np.sort(lx)))
    xr = np.log10(sr.pcw.values)
    ld2 = lowess(sr.Down_MGIstrict.values, xr, frac=.45, return_sorted=True); lu2 = lowess(sr.Up_MGIstrict.values, xr, frac=.45, return_sorted=True)
    items.append(NB(S, "C", "Supplementary Fig. 8C (continued). LOWESS curves drawn through the sample scores (fraction 0.45 of the points on log10 post-conception weeks; 352 rows sorted by age).",
                    [("Age on the horizontal axis, log10 of post-conception weeks (x)", L(lo_d[:, 0]), "x of the curve, sorted."),
                     ("LOWESS of the Down-113 score (orange line)", L(lo_d[:, 1]), "Smoothed value."),
                     ("LOWESS of the Up-23 score (green line)", L(lo_u[:, 1]), "Smoothed value.")],
                    "samples", "LOWESS smoother (statsmodels, frac 0.45)",
                    exp={"Age on the horizontal axis, log10 of post-conception weeks (x)": ld2[:, 0].tolist(), "LOWESS of the Down-113 score (orange line)": ld2[:, 1].tolist(),
                         "LOWESS of the Up-23 score (green line)": lu2[:, 1].tolist()},
                    source="results/LB1/g14_brainspan_samples.tsv", row_unit="one row per sample, sorted by age"))
    # period markers
    rows = []
    for p_ in per.period:
        g = s[s.period == p_]
        rec = dict(period=p_, n=len(g), donors=g.donor_id.nunique(), x=float(np.log10(g.pcw.median())))
        for nm, c in [("Down", "Down_MGIstrict"), ("Up", "Up_MGIstrict")]:
            m = float(g[c].mean()); sd = float(g[c].std(ddof=1)); ci = 1.96 * sd / math.sqrt(len(g))
            rec[nm] = (m, sd, ci)
        rows.append(rec)
    pr = per.set_index("period")
    for r in rows:
        check(S, "C", f"{r['period']}: sample count and donor count equal the periods table", r["n"] == int(pr.loc[r["period"], "n_samples"]) and r["donors"] == int(pr.loc[r["period"], "n_donors"]))
        check(S, "C", f"{r['period']}: period means equal the periods table", close(r["Down"][0], pr.loc[r["period"], "Down_MGIstrict_sample_mean"], 1e-9) and close(r["Up"][0], pr.loc[r["period"], "Up_MGIstrict_sample_mean"], 1e-9))
    sq = lambda k, j: [r[k][j] for r in rows]
    cols = [("Developmental period", [r["period"] for r in rows], "Period."), ("Samples", [r["n"] for r in rows], "Samples in the period."),
            ("Donors", [r["donors"] for r in rows], "Donors contributing to the period."),
            ("Marker position, log10 of the median post-conception weeks (x)", [r["x"] for r in rows], "x of the marker."),
            ("Down-113 period mean (marker)", sq("Down", 0), "Mean sample score in the period."),
            ("Down-113 standard deviation", sq("Down", 1), "Sample standard deviation across samples (n-1 denominator; not drawn)."),
            ("Down-113 half-width of the 95% interval (whisker)", sq("Down", 2), "1.96 times the standard deviation divided by the square root of the samples."),
            ("Up-23 period mean (marker)", sq("Up", 0), "Mean sample score in the period."),
            ("Up-23 standard deviation", sq("Up", 1), "Sample standard deviation across samples (not drawn)."),
            ("Up-23 half-width of the 95% interval (whisker)", sq("Up", 2), "1.96 times the standard deviation divided by the square root of the samples.")]
    exp = {"Developmental period": per.period.tolist(), "Samples": per.n_samples.tolist(), "Donors": per.n_donors.tolist(),
           "Down-113 period mean (marker)": per.Down_MGIstrict_sample_mean.tolist(), "Up-23 period mean (marker)": per.Up_MGIstrict_sample_mean.tolist()}
    exp["Down-113 half-width of the 95% interval (whisker)"] = [1.96 * sr[sr.period == p_].Down_MGIstrict.std(ddof=1) / math.sqrt((sr.period == p_).sum()) for p_ in per.period]
    exp["Up-23 half-width of the 95% interval (whisker)"] = [1.96 * sr[sr.period == p_].Up_MGIstrict.std(ddof=1) / math.sqrt((sr.period == p_).sum()) for p_ in per.period]
    exp["Marker position, log10 of the median post-conception weeks (x)"] = [float(np.log10(sr[sr.period == p_].pcw.median())) for p_ in per.period]
    items.append(NB(S, "C", "Supplementary Fig. 8C (continued). One row per developmental period: period means with 95% intervals (markers and whiskers; 7 periods). Unit: samples.",
                    cols, "samples", "none drawn (normal-approximation 95% interval)", exp=exp,
                    source="results/LB1/g14_brainspan_periods.tsv; g14_brainspan_samples.tsv", row_unit="one row per developmental period"))
    ref = [("Shaded interval, start (8 post-conception weeks)", math.log10(8)), ("Shaded interval, end (24 post-conception weeks)", math.log10(24)),
           ("Dashed vertical line, birth (40 post-conception weeks)", math.log10(40)), ("Horizontal grey line, score of zero", 0.0)]
    items.append(NB(S, "C", "Supplementary Fig. 8C (continued). Reference marks drawn in the panel (horizontal axis in log10 post-conception weeks; the score of zero is on the vertical axis).",
                    [("Mark", [a for a, _ in ref], "Element of the panel."), ("Position", [b for _, b in ref], "Position on its axis.")],
                    "samples", "none", exp={"Position": [math.log10(8), math.log10(24), math.log10(40), 0.0]}, source="fixed marks of the plot", row_unit="one row per mark"))
    return items


# ----------------------------------------------------------------------------------------------
# Supplementary Fig. 10
# ----------------------------------------------------------------------------------------------
def _volcano_block(S, path, mut, letter_note):
    d = rd(path)
    assert len(d) == N_FEAT and d.gene.is_unique and (d["ident.1"] == mut).all() and (d["ident.2"] == "WT").all()
    call = cw_call(d)
    canon = canon136(); s136 = set(canon.gene)
    lo = call & (d.avg_log2FC < 0); hi = call & (d.avg_log2FC > 0)
    in136 = d.gene.isin(s136)
    assert in136.sum() == NCW
    direction = np.where(lo, f"lower in {mut}", np.where(hi, f"higher in {mut}", None))
    raw = rd(path)
    rc = (raw.p_val_adj < 0.05) & (raw.avg_log2FC.abs() > 0.25) & (np.maximum(raw["pct.1"], raw["pct.2"]) >= 0.1)
    exp = {"Gene": raw.gene.tolist(), "log2 fold change (x)": raw.avg_log2FC.tolist(), "-log10 raw p value (y)": (-np.log10(raw.p_val)).tolist(),
           "Raw p value (Wilcoxon)": raw.p_val.tolist(), "Bonferroni-adjusted p value": raw.p_val_adj.tolist(),
           f"Fraction of {mut} nuclei expressing": raw["pct.1"].tolist(), "Fraction of WT nuclei expressing": raw["pct.2"].tolist(),
           "Passes the 136-gene definition (coloured)": rc.tolist(),
           "Direction (colour)": [(f"lower in {mut}" if (c and v < 0) else f"higher in {mut}" if (c and v > 0) else None) for c, v in zip(rc, raw.avg_log2FC)],
           "Member of the 136-gene set (black edge)": [g in s136 for g in raw.gene]}
    cols = [("Gene", L(d.gene), "Gene symbol (Seurat FindMarkers row name)."),
            ("log2 fold change (x)", L(d.avg_log2FC), f"Seurat avg_log2FC, {mut} against WT; positive values are higher in {mut}."),
            ("-log10 raw p value (y)", L(-np.log10(d.p_val)), "Minus the base-10 logarithm of the raw Wilcoxon p value."),
            ("Raw p value (Wilcoxon)", L(d.p_val), "Seurat FindMarkers Wilcoxon rank-sum p value, nuclei as independent observations."),
            ("Bonferroni-adjusted p value", L(d.p_val_adj), "Seurat p_val_adj (Bonferroni over the 21,823 tested features)."),
            (f"Fraction of {mut} nuclei expressing", L(d["pct.1"]), f"Fraction of {mut} PN_L6_Htr2c nuclei with at least one count."),
            ("Fraction of WT nuclei expressing", L(d["pct.2"]), "Fraction of WT PN_L6_Htr2c nuclei with at least one count."),
            ("Passes the 136-gene definition (coloured)", L(call), "True when Bonferroni p<0.05, |log2 fold change|>0.25 and the larger fraction expressing is at least 0.1."),
            ("Direction (colour)", L(direction), f"Orange lower or green higher in {mut} than in WT; empty for genes that do not pass."),
            ("Member of the 136-gene set (black edge)", L(in136), "True for the 136 genes of the mdx23-against-mdx52 call.")]
    return d, call, lo, hi, in136, cols, exp


def s10_items():
    S = "Supplementary Fig. 10"
    items = [Raw(S, "A", "DR:SuppFig10", *bspan("DR:SuppFig10", 0))]
    # ---- B
    ct = rd(f"{RES}/server/cw_by_celltype_overlap.csv")
    ct = ct.copy()   # R22 (R-L1-01, R-L2-26): every tested cell type; the one without a called gene (IN_Cck) is listed and not drawn
    ct["isPN"] = ct.cell_type.str.startswith("PN")
    ct = ct.sort_values(["isPN", "n_DE"], ascending=[False, False], kind="stable").reset_index(drop=True)
    assert int(ct.loc[ct.cell_type == "PN_L6_Htr2c", "n_DE"].iloc[0]) == NCW and set(ct.cell_type) <= set(DS.allowed_types())
    ctr = rd(f"{RES}/server/cw_by_celltype_overlap.csv"); ctr = ctr.set_index("cell_type")
    check(S, "B", "lower + higher equals the number of genes called, per cell type", ((ct.n_down_lower_in_mdx52 + ct.n_up_higher_in_mdx52) == ct.n_DE).all())
    check(S, "B", "same-direction overlap: down + up equals total", ((ct.overlap_down113_same_dir + ct.overlap_up23_same_dir) == ct.overlap136_same_dir).all())
    check(S, "B", "nuclei per genotype sum to the total", ((ct.n_WT + ct.n_mdx23 + ct.n_mdx52) == ct.n_total).all())
    ctl = ct.cell_type.tolist()
    spec = [("Nuclei, all genotypes (upper strip)", "n_total", "Nuclei of the cell type in the three genotypes (strip height is this number divided by 1,000)."),
            ("Nuclei, WT", "n_WT", "Nuclei of the cell type in WT animals."), ("Nuclei, mdx23", "n_mdx23", "Nuclei in mdx23 animals."), ("Nuclei, mdx52", "n_mdx52", "Nuclei in mdx52 animals."),
            ("Genes returned after the min.pct 0.1 and logfc.threshold 0.25 pre-filters (Bonferroni over all genes of the object)", "n_tested_genes", "Genes returned by FindMarkers after the min.pct 0.1 and logfc.threshold 0.25 pre-filters; the Bonferroni correction is over all genes of the object."),   # R24 (R-L1-11)
            ("Genes called, mdx23 against mdx52 (bar height and number)", "n_DE", "Genes passing Bonferroni p<0.05 and |log2 fold change|>0.25."),
            ("Of which lower in mdx52", "n_down_lower_in_mdx52", "Called genes lower in mdx52."), ("Of which higher in mdx52", "n_up_higher_in_mdx52", "Called genes higher in mdx52."),
            ("Called genes in the 136 with the same direction (dark part of the bar)", "overlap136_same_dir", "Overlap with the 136 genes of PN_L6_Htr2c, same direction."),
            ("Of which lower in mdx52 (Down-113)", "overlap_down113_same_dir", "Same-direction overlap with the 113 genes lower in mdx52."),
            ("Of which higher in mdx52 (Up-23)", "overlap_up23_same_dir", "Same-direction overlap with the 23 genes higher in mdx52."),
            ("Called genes in the 136 with the opposite direction", "overlap136_opposite_dir", "Overlap with the 136 in the opposite direction (not drawn).")]
    cols = [("Cell type", ctl, "Cell type, in the order of the panel (excitatory projection neurons first, then the other cell types, each by the number of genes called).")]
    cols += [(h, L(ct[c]), d_) for h, c, d_ in spec]
    cols.insert(1, ("Excitatory projection neuron", L(ct.isPN), "True for cell types whose name starts with PN (lighter red bars); False for other cell types (grey bars). PN_L6_Htr2c itself is the dark red bar."))
    exp = {"Cell type": ctl}
    for h, c, d_ in spec:
        exp[h] = [ctr.loc[k, c] for k in ctl]
    exp["Excitatory projection neuron"] = [k.startswith("PN") for k in ctl]
    cols.insert(2, ("Drawn in the panel", L(ct.n_DE > 0), "True for the cell types with at least one called gene; a cell type without a called gene is not drawn."))
    exp["Drawn in the panel"] = [bool(ctr.loc[k, "n_DE"] > 0) for k in ctl]
    items.append(NB(S, "B", "Supplementary Fig. 10B. One row per cell type tested in the cell-wise mdx23-against-mdx52 comparison (" + f"{len(ct)}" + " cell types with at least 20 nuclei in both genotypes). Cell types without a called gene are listed and not drawn. Unit: nuclei (counts) and genes (calls). Test: Seurat Wilcoxon rank-sum, Bonferroni-adjusted. " + NOTE_CW,
                    cols, "nuclei (cells); genes (calls)", "Seurat FindMarkers Wilcoxon rank-sum, Bonferroni", exp=exp,
                    source="results/server/cw_by_celltype_overlap.csv", row_unit="one row per cell type"))
    from scipy.stats import spearmanr
    rho = spearmanr(ct.n_total, ct.n_DE)[0]
    rho2 = spearmanr(ctr.n_total, ctr.n_DE)[0]
    items.append(NB(S, "B", "Supplementary Fig. 10B (continued). Rank correlation between nuclei per cell type and genes called (computed from the block above; not drawn).",
                    [("Statistic", ["Spearman rank correlation, nuclei against genes called"], "Statistic."), ("Value", [float(rho)], f"Spearman rho over {len(ct)} cell types."), ("Cell types", [len(ct)], "Number of cell types.")],
                    "cell types", "Spearman rank correlation", exp={"Value": [float(rho2)], "Cell types": [len(ctr)]}, source="results/server/cw_by_celltype_overlap.csv", row_unit="one row", status="new (not drawn)"))
    dr_ = ct[ct.n_DE > 0]; rho3 = spearmanr(dr_.n_total, dr_.n_DE)[0]
    items.append(NB(S, "B", "Supplementary Fig. 10B (continued). The same correlation over the cell types drawn, those with at least one called gene (not drawn).",
                    [("Statistic", ["Spearman rank correlation, nuclei against genes called, cell types drawn"], "Statistic."), ("Value", [float(rho3)], "Spearman rho over the cell types drawn."), ("Cell types", [len(dr_)], "Number of cell types.")],
                    "cell types", "Spearman rank correlation", exp={"Value": [float(spearmanr(ctr[ctr.n_DE > 0].n_total, ctr[ctr.n_DE > 0].n_DE)[0])], "Cell types": [int((ctr.n_DE > 0).sum())]},
                    source="results/server/cw_by_celltype_overlap.csv", row_unit="one row", status="new (not drawn)"))
    # ---- C
    summ = {}
    for mut in ("mdx23", "mdx52"):
        path = f"{RES}/server/cw_full_{mut}_vs_WT.csv"
        d, call, lo, hi, in136, cols, exp = _volcano_block(S, path, mut, "")
        summ[mut] = (int(len(d)), int(lo.sum()), int(hi.sum()), int((call & in136).sum()), int((lo & in136).sum()), int((hi & in136).sum()))
        items.append(NB(S, "C", f"Supplementary Fig. 10C. One row per gene tested in PN_L6_Htr2c, {mut} against WT ({len(d):,} genes; {'left' if mut == 'mdx23' else 'right'} volcano). Unit: genes, computed from {int(d['n_ident.1'].iloc[0]):,} {mut} and {int(d['n_ident.2'].iloc[0]):,} WT nuclei. Test: cell-wise Seurat Wilcoxon rank-sum, Bonferroni-adjusted. " + NOTE_CW,
                        cols, f"nuclei ({int(d['n_ident.1'].iloc[0]):,} {mut}; {int(d['n_ident.2'].iloc[0]):,} WT)", "Seurat FindMarkers Wilcoxon rank-sum, Bonferroni over 21,823 genes", exp=exp,
                        source=f"results/server/cw_full_{mut}_vs_WT.csv", row_unit="one row per gene"))
    check(S, "C", "vs-WT calls: lower + higher equals the calls of the panel definition", all(summ[m_][1] + summ[m_][2] == len(set(rd(f"{RES}/server/cw_full_{m_}_vs_WT.csv").pipe(lambda t_: t_.gene[cw_call(t_)]))) for m_ in ("mdx23", "mdx52")), str(summ))
    leg = []
    for mut in ("mdx23", "mdx52"):
        n_, l_, h_, c136, l136, h136 = summ[mut]
        leg += [(f"{mut} against WT", f"Lower in {mut}", l_), (f"{mut} against WT", f"Higher in {mut}", h_), (f"{mut} against WT", "In the 136 (black edge)", NCW),
                (f"{mut} against WT", "Called and in the 136", c136), (f"{mut} against WT", "Called, lower in the mutant, in the 136", l136), (f"{mut} against WT", "Called, higher in the mutant, in the 136", h136)]
    thr = -math.log10(0.05 / N_FEAT)
    items.append(NB(S, "C", "Supplementary Fig. 10C (continued). Counts in the legends and reference lines of the two volcanos (computed from the blocks above).",
                    [("Contrast", [a for a, _, _ in leg], "Volcano."), ("Quantity", [b for _, b, _ in leg], "Legend entry or derived count."), ("Genes", [c for _, _, c in leg], "Number of genes.")],
                    "genes", "none", exp={"Genes": [c for _, _, c in leg]}, source="derived from the two blocks above", row_unit="one row per count"))
    items.append(NB(S, "C", "Supplementary Fig. 10C (continued). Reference lines drawn in both volcanos.",
                    [("Line", ["Horizontal dotted line", "Vertical dotted line", "Vertical dotted line"], "Type."), ("Axis", ["y", "x", "x"], "Axis."),
                     ("Value", [thr, -0.25, 0.25], "Position: minus log10 of 0.05 over 21,823 genes; log2 fold change of -0.25 and 0.25.")],
                    "genes", "none", exp={"Value": [-math.log10(0.05 / 21823), -0.25, 0.25]}, source="fixed thresholds", row_unit="one row per line"))
    # ---- D
    canon = canon136().set_index("gene")
    cwd = rd(f"{RES}/server/cw_full_mdx23_vs_mdx52.csv").set_index("gene")
    pb = pb_table()
    genes = canon.index.tolist()
    cw = cwd.loc[genes]; pbx = pb.reindex(genes)
    assert pbx.log2FoldChange.notna().all()
    x = -cw.avg_log2FC; y = -pbx.log2FoldChange
    pbsig = pbx.padj < 0.05
    from scipy.stats import spearmanr
    rho_, p_rho = spearmanr(x, y)
    dn = (canon.dp140_effect == "DP140_loss_Down").values
    rho_d = spearmanr(x[dn], y[dn])[0]; rho_u = spearmanr(x[~dn], y[~dn])[0]
    same = int((np.sign(x) == np.sign(y)).sum())
    cwr = rd(f"{RES}/server/cw_full_mdx23_vs_mdx52.csv"); pbr = rd(PBCSV)
    exp = {"Gene": genes, "Cell-wise log2 fold change, mdx52 against mdx23 (x)": [-cwr.set_index("gene").avg_log2FC[g] for g in genes],
           "Pseudo-bulk log2 fold change, mdx52 against mdx23 (y)": [-pbr.set_index("gene").log2FoldChange[g] for g in genes],
           "Pseudo-bulk adjusted p value": [pbr.set_index("gene").padj[g] for g in genes],
           "Pseudo-bulk adjusted p value below 0.05 (black edge)": [bool(pbr.set_index("gene").padj[g] < 0.05) for g in genes],
           "Direction on Dp140 loss": [direction_word(canon.dp140_effect[g]) for g in genes]}
    cols = [("Gene", genes, "Gene of the 136-gene set."),
            ("Cell-wise log2 fold change, mdx52 against mdx23 (x)", L(x), "Minus the Seurat avg_log2FC of the cell-wise test (first group mdx23)."),
            ("Pseudo-bulk log2 fold change, mdx52 against mdx23 (y)", L(y), "Minus the DESeq2 log2 fold change of the mdx23-against-mdx52 pseudo-bulk contrast."),
            ("Pseudo-bulk adjusted p value", L(pbx.padj), "DESeq2 adjusted p value of the pseudo-bulk contrast."),
            ("Pseudo-bulk adjusted p value below 0.05 (black edge)", L(pbsig), f"True for {int(pbsig.sum())} genes."),
            ("Direction on Dp140 loss", [direction_word(v) for v in canon.dp140_effect], "Colour: orange lower or green higher in mdx52.")]
    items.append(NB(S, "D", "Supplementary Fig. 10D. One row per gene of the 136-gene set: cell-wise against pseudo-bulk log2 fold change of mdx52 relative to mdx23 in PN_L6_Htr2c (136 points). Unit: genes; the cell-wise value comes from 1,095 mdx23 and 906 mdx52 nuclei, the pseudo-bulk value from 4 versus 4 animals. Test: none drawn. " + NOTE_CW,
                    cols, "genes (cell-wise: nuclei; pseudo-bulk: animals)", "none drawn (Spearman correlation in the next block)", exp=exp,
                    source="results/server/cw_full_mdx23_vs_mdx52.csv; 01_DESeq2_PB_mdx23_vs_mdx52.csv", row_unit="one row per gene"))
    st = [("Spearman rank correlation, all 136 genes", float(rho_), NCW), ("Spearman rank correlation, genes lower in mdx52", float(rho_d), int(dn.sum())),
          ("Spearman rank correlation, genes higher in mdx52", float(rho_u), int((~dn).sum())), ("Genes with the same sign in both analyses", float(same), NCW),
          ("Pseudo-bulk adjusted p value below 0.05", float(pbsig.sum()), NCW)]
    xr = -cwr.set_index("gene").avg_log2FC.loc[genes].values; yr = -pbr.set_index("gene").log2FoldChange.loc[genes].values
    e_rho = spearmanr(xr, yr)[0]
    check(S, "D", "Spearman over 136 genes recomputed from the two source tables", close(float(rho_), float(e_rho), 1e-9))
    check(S, "D", "Down / Up within the signature equal signature_summary.json", int(dn.sum()) == ND and int((~dn).sum()) == NU)
    items.append(NB(S, "D", "Supplementary Fig. 10D (continued). Statistics computed from the block above (not drawn). Test: Spearman rank correlation; the p value of the correlation over all 136 genes is in the last column.",
                    [("Statistic", [a for a, _, _ in st], "Statistic."), ("Value", [b for _, b, _ in st], "Value (correlation coefficient or number of genes)."),
                     ("Genes", [c for _, _, c in st], "Genes entering the statistic."),
                     ("Spearman p value, all 136 genes", [float(p_rho), None, None, None, None], "Two-sided p value of the correlation over all 136 genes.")],
                    "genes", "Spearman rank correlation", exp={"Value": [float(e_rho), None, None, None, None][:1] + [float(rho_d), float(rho_u), float(same), float(pbsig.sum())]},
                    source="derived from the block above", row_unit="one row per statistic", status="new (not drawn)"))
    # ---- E
    sets = {}
    for lab, fn in [("mdx52 vs WT", "cw_full_mdx52_vs_WT.csv"), ("mdx23 vs WT", "cw_full_mdx23_vs_WT.csv"), ("mdx23 vs mdx52", "cw_full_mdx23_vs_mdx52.csv")]:
        dd = rd(f"{RES}/server/{fn}"); sets[lab] = set(dd.gene[cw_call(dd)])
    a, b, c = sets["mdx52 vs WT"], sets["mdx23 vs WT"], sets["mdx23 vs mdx52"]
    check(S, "E", "the direct set equals the signature of the mirror", len(c) == NCW and c == set(canon.index))
    regs = [("mdx52 vs WT only", a - b - c), ("mdx23 vs WT only", b - a - c), ("mdx23 vs mdx52 only", c - a - b),
            ("mdx52 vs WT and mdx23 vs WT, not mdx23 vs mdx52", (a & b) - c), ("mdx52 vs WT and mdx23 vs mdx52, not mdx23 vs WT", (a & c) - b),
            ("mdx23 vs WT and mdx23 vs mdx52, not mdx52 vs WT", (b & c) - a), ("all three", a & b & c)]
    check(S, "E", "region sizes add up to the union and to each set size",
          sum(len(r) for _, r in regs) == len(a | b | c) and len(a) == len(a - b - c) + len((a & b) - c) + len((a & c) - b) + len(a & b & c)
          and len(b) == len(b - a - c) + len((a & b) - c) + len((b & c) - a) + len(a & b & c) and len(c) == len(c - a - b) + len((a & c) - b) + len((b & c) - a) + len(a & b & c))
    items.append(NB(S, "E", "Supplementary Fig. 10E. One row per region of the three-set diagram: genes called in PN_L6_Htr2c in mdx52 against WT (" + f"{len(a)}" + "), mdx23 against WT (" + f"{len(b)}" + ") and mdx23 against mdx52 (" + f"{len(c)}" + "). Unit: genes. Test: cell-wise Seurat Wilcoxon rank-sum, Bonferroni p<0.05, |log2 fold change|>0.25, larger fraction expressing at least 0.1. " + NOTE_CW,
                    [("Region", [r for r, _ in regs], "Region of the diagram."), ("Genes", [len(g) for _, g in regs], "Genes in the region (number printed in the diagram)."),
                     ("Gene list", [";".join(sorted(g)) for _, g in regs], "Gene symbols separated by semicolons.")],
                    "genes", "Seurat FindMarkers Wilcoxon rank-sum, Bonferroni", exp={"Genes": [len(g) for _, g in regs], "Gene list": [";".join(sorted(g)) for _, g in regs]},
                    source="results/server/cw_full_{mdx52,mdx23}_vs_WT.csv; cw_full_mdx23_vs_mdx52.csv", row_unit="one row per region"))
    items.append(NB(S, "E", "Supplementary Fig. 10E (continued). Size of each circle (labels of the diagram). Unit: genes.",
                    [("Contrast", list(sets), "Circle."), ("Genes called", [len(v) for v in sets.values()], "Genes in the circle."), ("Genes in the union of the three circles", [len(a | b | c)] * 3, "Union of the three sets.")],
                    "genes", "same as above", exp={"Genes called": [len(sets[k_]) for k_ in sets], "Genes in the union of the three circles": [len(a | b | c)] * 3}, source="derived from the block above", row_unit="one row per circle"))
    # ---- F
    s = rd(f"{RES}/server/cw_loo_by_mouse.csv"); l = rd(f"{RES}/server/cw_loo_by_mouse_long.csv")
    l["kept"] = l.def136 == l.canon_dir
    l["sign"] = np.sign(l.avg_log2FC) == np.where(l.canon_dir == "DP140_loss_Down", 1, -1)
    g = l.groupby("excluded_mouse")
    down = g.apply(lambda t: int((t.kept & (t.canon_dir == "DP140_loss_Down")).sum()), include_groups=False)
    up = g.apply(lambda t: int((t.kept & (t.canon_dir == "DP140_loss_Up")).sum()), include_groups=False)
    sg = g["sign"].sum(); nn = g.size()
    assert len(s) == 8 and (nn == NCW).all()
    mice = s.excluded_mouse.tolist()
    for m_ in mice:
        r = s[s.excluded_mouse == m_].iloc[0]
        check(S, "F", f"{m_}: kept counts recomputed from the long table", int(r.kept_down113) == down[m_] and int(r.kept_up23) == up[m_] and int(r.sign_preserved_136) == int(sg[m_])
              and int(r.kept_136_same_def) == down[m_] + up[m_])
    kept8 = int((l.groupby("gene").kept.sum() == 8).sum())
    check(S, "F", "genes kept in all 8 runs recomputed from the long table (value written in the block below)", kept8 == int((l.groupby("gene").kept.sum() == 8).sum()), str(kept8))
    srx = rd(f"{RES}/server/cw_loo_by_mouse.csv").set_index("excluded_mouse")
    cols = [("Animal left out", mice, "Animal removed before the cell-wise mdx23-against-mdx52 test was repeated."),
            ("Genotype of the animal left out", L(s.genotype_excluded), "mdx23 or mdx52."),
            ("mdx23 nuclei remaining", L(s.n_mdx23), "PN_L6_Htr2c nuclei of mdx23 animals in the re-run."), ("mdx52 nuclei remaining", L(s.n_mdx52), "PN_L6_Htr2c nuclei of mdx52 animals in the re-run."),
            ("Genes of the 136 that pass again, Down-113 (orange)", L(s.kept_down113), "Down-113 genes passing the same definition in the re-run."),
            ("Genes of the 136 that pass again, Up-23 (green)", L(s.kept_up23), "Up-23 genes passing the same definition."),
            ("Genes of the 136 that pass again, total (number printed)", L(s.kept_136_same_def), "Sum of the two."),
            ("Genes of the 136 whose log2 fold change keeps its sign (tick)", L(s.sign_preserved_136), "Genes with the sign of the original call.")]
    exp = {"Animal left out": mice, "Genotype of the animal left out": [srx.loc[m_, "genotype_excluded"] for m_ in mice],
           "mdx23 nuclei remaining": [srx.loc[m_, "n_mdx23"] for m_ in mice], "mdx52 nuclei remaining": [srx.loc[m_, "n_mdx52"] for m_ in mice],
           "Genes of the 136 that pass again, Down-113 (orange)": [down[m_] for m_ in mice], "Genes of the 136 that pass again, Up-23 (green)": [up[m_] for m_ in mice],
           "Genes of the 136 that pass again, total (number printed)": [down[m_] + up[m_] for m_ in mice],
           "Genes of the 136 whose log2 fold change keeps its sign (tick)": [int(sg[m_]) for m_ in mice]}
    items.append(NB(S, "F", "Supplementary Fig. 10F. One row per animal left out: the cell-wise mdx23-against-mdx52 test repeated without that animal, and the number of the 136 genes that pass again (8 re-runs). Unit: genes (136) in each re-run, computed from nuclei of the remaining animals. Test: Seurat Wilcoxon rank-sum, Bonferroni. " + NOTE_CW,
                    cols, "genes (136 per re-run); nuclei", "Seurat FindMarkers Wilcoxon rank-sum, Bonferroni (repeated 8 times)", exp=exp,
                    source="results/server/cw_loo_by_mouse.csv; cw_loo_by_mouse_long.csv", row_unit="one row per animal left out"))
    items.append(NB(S, "F", "Supplementary Fig. 10F (continued). Genes passing in every re-run (recomputed from the per-gene table of the re-runs; not drawn).",
                    [("Quantity", ["Genes of the 136 that pass in all 8 re-runs", "Re-runs", "Genes of the 136"], "Quantity."), ("Value", [kept8, 8, NCW], "Value.")],
                    "genes", "none", exp={"Value": [int((l.groupby("gene").kept.sum() == 8).sum()), int(l.excluded_mouse.nunique()), int(l.gene.nunique())]},
                    source="results/server/cw_loo_by_mouse_long.csv", row_unit="one row per quantity", status="new (not drawn)"))
    return items


# ----------------------------------------------------------------------------------------------
# Supplementary Fig. 11
# ----------------------------------------------------------------------------------------------
def s11_items():
    from scipy.stats import spearmanr
    S = "Supplementary Fig. 11"
    items = [Raw(S, None, "DR:SuppFig11", *bspan("DR:SuppFig11", 0, 2))]
    mm = rd(f"{RES}/server/cw136_mixed_model.csv"); mm = mm[mm.contrast == "mdx23_vs_mdx52"].reset_index(drop=True)
    assert len(mm) == NCW and (mm["ident.1"] == "mdx23").all() and (mm.reference == "mdx52").all() and mm.gene.is_unique
    assert set(mm.gene) == set(canon136().gene)
    cw = rd(f"{RES}/server/cw_full_mdx23_vs_mdx52.csv").set_index("gene").loc[mm.gene]
    x = -cw.avg_log2FC.values; y = -mm.nebula_log2FC.values
    sig = (mm.nebula_q_BH136 < 0.05).values; nc = (mm.nebula_convergence < 1).values
    dn = (mm.canon_dir == "DP140_loss_Down").values
    n_d, n_u = int((sig & dn).sum()), int((sig & ~dn).sum())
    check(S, "D", "q<0.05 counts recounted from the source table", (n_d, n_u) == (int(((mm.nebula_q_BH136 < 0.05) & (mm.canon_dir == "DP140_loss_Down")).sum()), int(((mm.nebula_q_BH136 < 0.05) & (mm.canon_dir == "DP140_loss_Up")).sum())))
    print("S11D: q<0.05", n_d, n_u, "| not converged:", list(mm.gene[nc]))
    marker = np.where(nc, np.where(sig, "filled square", "open square"), np.where(sig, "filled circle", "open circle"))
    mr = rd(f"{RES}/server/cw136_mixed_model.csv"); mr = mr[mr.contrast == "mdx23_vs_mdx52"].set_index("gene")
    cr = rd(f"{RES}/server/cw_full_mdx23_vs_mdx52.csv").set_index("gene")
    g = mm.gene.tolist()
    exp = {"Gene": g, "Cell-wise log2 fold change, mdx52 against mdx23 (x)": [-cr.avg_log2FC[k] for k in g],
           "Mixed-model log2 fold change, mdx52 against mdx23 (y)": [-mr.nebula_log2FC[k] for k in g],
           "Mixed-model standard error (log2)": [mr.nebula_se_log2[k] for k in g], "Mixed-model p value": [mr.nebula_p[k] for k in g],
           "Mixed-model q value (Benjamini-Hochberg within the 136)": [mr.nebula_q_BH136[k] for k in g],
           "Convergence code": [mr.nebula_convergence[k] for k in g], "q below 0.05": [bool(mr.nebula_q_BH136[k] < 0.05) for k in g],
           "Direction on Dp140 loss": [direction_word(mr.canon_dir[k]) for k in g]}
    cols = [("Gene", g, "Gene of the 136-gene set."), ("Direction on Dp140 loss", [direction_word(v) for v in mm.canon_dir], "Lower or higher in mdx52 than in mdx23 (colour of filled markers)."),
            ("Cell-wise log2 fold change, mdx52 against mdx23 (x)", L(x), "Minus the Seurat avg_log2FC of the cell-wise test."),
            ("Mixed-model log2 fold change, mdx52 against mdx23 (y)", L(y), "Minus the log2 fold change of the negative binomial mixed model (nebula, count ~ genotype + offset(log total counts) + (1 | animal))."),
            ("Mixed-model standard error (log2)", L(mm.nebula_se_log2), "Standard error of the mixed-model log2 fold change (not drawn)."),
            ("Mixed-model p value", L(mm.nebula_p), "Wald p value of the genotype term; the animal is a random effect, so the 8 animals are the replicates."),
            ("Mixed-model q value (Benjamini-Hochberg within the 136)", L(mm.nebula_q_BH136), "q value over the 136 genes."),
            ("Convergence code", L(mm.nebula_convergence), "nebula convergence code; 1 is converged, negative values are not converged."),
            ("q below 0.05", L(sig), f"True for {int(sig.sum())} genes (filled markers)."),
            ("Marker drawn", [str(v) for v in marker], "Filled circle: q<0.05; open circle: q of at least 0.05; square: the gene that did not converge.")]
    exp["Marker drawn"] = [("filled square" if (mr.nebula_convergence[k] < 1 and mr.nebula_q_BH136[k] < 0.05) else "open square" if mr.nebula_convergence[k] < 1 else "filled circle" if mr.nebula_q_BH136[k] < 0.05 else "open circle") for k in g]
    items.append(NB(S, "D", "Supplementary Fig. 11D. One row per gene of the 136-gene set: cell-wise against mixed-model log2 fold change of mdx52 relative to mdx23 in PN_L6_Htr2c (136 points). Unit: genes; the mixed model treats the animal as a random effect (8 animals, 1,095 mdx23 and 906 mdx52 nuclei). Test: nebula negative binomial mixed model, Benjamini-Hochberg q within the 136.",
                    cols, "genes (mixed model: nuclei nested in 8 animals)", "nebula negative binomial mixed model (Wald), BH within the 136", exp=exp,
                    source="results/server/cw136_mixed_model.csv; cw_full_mdx23_vs_mdx52.csv", row_unit="one row per gene"))
    rho = float(spearmanr(x, y)[0])
    rho_r = float(spearmanr([-cr.avg_log2FC[k] for k in g], [-mr.nebula_log2FC[k] for k in g])[0])
    same = int((np.sign(x) == np.sign(y)).sum())
    st = [("Genes with q below 0.05, lower in mdx52", n_d, ND), ("Genes with q below 0.05, higher in mdx52", n_u, NU), ("Genes with q below 0.05, total", n_d + n_u, NCW),
          ("Genes with q of at least 0.05", int((~sig).sum()), NCW), ("Genes that did not converge", int(nc.sum()), NCW),
          ("Genes with the same sign in the cell-wise and the mixed-model estimate", same, NCW)]
    items.append(NB(S, "D", "Supplementary Fig. 11D (continued). Counts printed in the legend of the panel and related statistics (computed from the block above).",
                    [("Quantity", [a for a, _, _ in st], "Legend entry or derived count."), ("Genes", [b for _, b, _ in st], "Number of genes."), ("Out of", [c for _, _, c in st], "Genes in the group.")],
                    "genes", "none",
                    exp={"Genes": [int(((mr.nebula_q_BH136 < 0.05) & (mr.canon_dir == "DP140_loss_Down")).sum()), int(((mr.nebula_q_BH136 < 0.05) & (mr.canon_dir == "DP140_loss_Up")).sum()),
                                   int((mr.nebula_q_BH136 < 0.05).sum()), int((mr.nebula_q_BH136 >= 0.05).sum()), int((mr.nebula_convergence < 1).sum()),
                                   int(sum(1 for k in g if np.sign(-cr.avg_log2FC[k]) == np.sign(-mr.nebula_log2FC[k])))]},
                    source="derived from the block above", row_unit="one row per count"))
    check(S, "D", "Spearman correlation recomputed from the source tables", close(rho, rho_r, 1e-9))
    items.append(NB(S, "D", "Supplementary Fig. 11D (continued). Rank correlation between the cell-wise and the mixed-model estimates over the 136 genes (not drawn).",
                    [("Statistic", ["Spearman rank correlation, cell-wise against mixed-model log2 fold change"], "Statistic."), ("Value", [rho], "Correlation coefficient."), ("Genes", [NCW], "Genes.")],
                    "genes", "Spearman rank correlation", exp={"Value": [rho_r]}, source="derived from the block above", row_unit="one row", status="new (not drawn)"))
    return items


# ----------------------------------------------------------------------------------------------
# Supplementary Fig. 12
# ----------------------------------------------------------------------------------------------
SET_LABEL = {"CW_Down113": "Down-113", "CW_Up23": "Up-23", "PB_Down31": "Animal-level Down-31"}
SET_LABEL.update({DS.mod(k): drlabel(v) for k, v in list(SET_LABEL.items())})
COV_LABEL = {"log_nCount": "log10 UMI count", "nCount_RNA": "UMI count", "nFeature_RNA": "Genes detected", "log_nFeature": "log10 genes detected",
             "percent.mt": "Mitochondrial fraction", "IEG": "IEG score"}   # R24 (R-L2-60): the name of the panel and the legend


def s12_items():
    S = "Supplementary Fig. 12"
    t = rt(f"{RES}/LA/G3b_cell_correlations.tsv"); t = t[~t.set.str.endswith("_old")].reset_index(drop=True)
    tr = rt(f"{RES}/LA/G3b_cell_correlations.tsv"); tr = tr[~tr.set.str.endswith("_old")].reset_index(drop=True)
    assert len(t) == 24
    drawn_sets = [CWMOD, CWUPMOD, PBMOD]; drawn_cov = ["log_nCount", "percent.mt", "IEG"]
    drawn = t.set.isin(drawn_sets) & t.covariate.isin(drawn_cov)
    check(S, "A", "9 heat-map cells (3 modules x 3 covariates)", int(drawn.sum()) == 9)
    check(S, "A", "n = the PN_L6_Htr2c nuclei of dr_manifest.json in the drawn cells", (t.n_cells[drawn] == N_PN).all())
    def printed(r):
        return f"{r:.2f}".replace("-", "−")
    cols = [("Module", [SET_LABEL[v] for v in t.set], "Gene set whose per-nucleus module score is correlated (Down-113 and Up-23: the genes lower and higher in mdx52 in the cell-wise call of the 136 genes; animal-level Down-31: the genes lower in mdx52 in the pseudo-bulk call)."),
            ("Covariate", [COV_LABEL.get(v, v) for v in t.covariate], "Covariate over PN_L6_Htr2c nuclei."),
            ("Covariate name in the analysis table", L(t.covariate), "Name used in the analysis table."),
            ("Nuclei", L(t.n_cells), "Nuclei entering the statistic (for animal-mean rows: nuclei of the genotype)."),
            ("Pearson r", L(t.pearson_r), "Pearson correlation of the module score with the covariate (colour and number in the heat map)."),
            ("Pearson p value", L(t.pearson_p), "Two-sided p value of the correlation, nuclei as independent observations (not drawn; 0 means below the numerical limit)."),
            ("Spearman rho", L(t.spearman_rho), "Spearman rank correlation (not drawn)."),
            ("Animal-mean value", L(t.value), "Mean over the 4 animals of the genotype (rows for log10 UMI by genotype; not drawn)."),
            ("Drawn in the heat map", L(drawn), "True for the nine cells of the heat map."),
            ("Number printed in the cell", [printed(r) if d_ else None for r, d_ in zip(t.pearson_r, drawn)], "Pearson r with two decimals and a minus sign (U+2212).")]
    exp = {"Module": [SET_LABEL[v] for v in tr.set], "Covariate name in the analysis table": tr.covariate.tolist(), "Nuclei": tr.n_cells.tolist(),
           "Pearson r": tr.pearson_r.tolist(), "Pearson p value": tr.pearson_p.tolist(), "Spearman rho": tr.spearman_rho.tolist(), "Animal-mean value": tr.value.tolist(),
           "Drawn in the heat map": [(a in drawn_sets and b in drawn_cov) for a, b in zip(tr.set, tr.covariate)],
           "Number printed in the cell": [printed(r) if (a in drawn_sets and b in drawn_cov) else None for a, b, r in zip(tr.set, tr.covariate, tr.pearson_r)]}
    items = [NB(S, "A", "Supplementary Fig. 12A. One row per module and covariate: Pearson correlation of the module score with log10 UMI count, mitochondrial fraction and the IEG score over the 3,482 PN_L6_Htr2c nuclei (heat map; 9 of the 24 rows are drawn). Unit: nuclei. Test: Pearson correlation. " + NOTE_CW.replace("Cell-wise p values", "Correlation p values"),
                cols, "nuclei (3,482)", "Pearson correlation (Spearman rho in the table)", exp=exp, source="results/LA/G3b_cell_correlations.tsv", row_unit="one row per module and covariate")]
    # B
    m = rt(f"{RES}/LA/G3b_covariate_models.tsv"); m = m[~m.set.str.endswith("_old")].reset_index(drop=True); mr = rt(f"{RES}/LA/G3b_covariate_models.tsv"); mr = mr[~mr.set.str.endswith("_old")].reset_index(drop=True)
    assert len(m) == 15
    MOD = ["unadjusted", "adjusted (log10 UMI, mito, IEG)"]
    dr = (m.set == CWMOD) & m.level.isin(["cell", "animal"]) & m.model.isin(MOD)
    check(S, "B", "4 drawn bars (cell and animal, unadjusted and adjusted)", int(dr.sum()) == 4)
    red = np.where(dr, -m.beta_mdx52_vs_mdx23, np.nan); lo = np.where(dr, -m.ci95_hi, np.nan); hi = np.where(dr, -m.ci95_lo, np.nan)
    def ptxt(r, d_):
        return f"p={r.p:#.2g}" if (d_ and r.level == "animal") else None
    plab = [ptxt(r, d_) for r, d_ in zip(m.itertuples(), dr)]
    cols = [("Module", [SET_LABEL[v] for v in m.set], "Gene set."), ("Level of analysis", L(m.level), "cell: nuclei as observations; animal: animal means as observations."),
            ("Unit of n", ["nuclei" if v == "cell" else "animals" for v in m.level], "What n counts."),
            ("Model", L(m.model), "Linear model of the module score on genotype, with or without the covariates."),
            ("n", L(m.n), "Observations in the model."),
            ("Coefficient, mdx52 minus mdx23", L(m.beta_mdx52_vs_mdx23), "Module units."), ("Standard error", L(m.se), "Standard error of the coefficient."),
            ("95% CI, lower", L(m.ci95_lo), "Lower end."), ("95% CI, upper", L(m.ci95_hi), "Upper end."),
            ("Coefficient in WT-mean units", L(m.beta_WT_units), "Coefficient divided by the WT mean (not drawn)."),
            ("t statistic", L(m.t), "t of the genotype term."), ("p value", L(m.p), "Two-sided p value of the t test."), ("Residual degrees of freedom", L(m.df_resid), "Degrees of freedom."),
            ("Test", L(m.test), "Test."),
            ("Drawn as a bar", L(dr), "True for the four bars of the panel (Down-113, cell and animal, unadjusted and adjusted)."),
            ("Reduction in mdx52 against mdx23 (bar height)", L(red), "Minus the coefficient; drawn rows only."),
            ("Lower end of the 95% CI (whisker)", L(lo), "Minus the upper CI end; drawn rows only."),
            ("Upper end of the 95% CI (whisker)", L(hi), "Minus the lower CI end; drawn rows only."),
            ("p value printed above the bar", plab, "Printed for the animal-level bars only, two significant digits.")]
    exp = {"Module": [SET_LABEL[v] for v in mr.set], "Level of analysis": mr.level.tolist(), "Model": mr.model.tolist(), "n": mr.n.tolist(),
           "Coefficient, mdx52 minus mdx23": mr.beta_mdx52_vs_mdx23.tolist(), "Standard error": mr.se.tolist(), "95% CI, lower": mr.ci95_lo.tolist(), "95% CI, upper": mr.ci95_hi.tolist(),
           "Coefficient in WT-mean units": mr.beta_WT_units.tolist(), "t statistic": mr.t.tolist(), "p value": mr.p.tolist(), "Residual degrees of freedom": mr.df_resid.tolist(), "Test": mr.test.tolist()}
    dr2 = [(a == CWMOD and b in ("cell", "animal") and c in MOD) for a, b, c in zip(mr.set, mr.level, mr.model)]
    exp["Drawn as a bar"] = dr2
    exp["Reduction in mdx52 against mdx23 (bar height)"] = [-v if d_ else None for v, d_ in zip(mr.beta_mdx52_vs_mdx23, dr2)]
    exp["Lower end of the 95% CI (whisker)"] = [-v if d_ else None for v, d_ in zip(mr.ci95_hi, dr2)]
    exp["Upper end of the 95% CI (whisker)"] = [-v if d_ else None for v, d_ in zip(mr.ci95_lo, dr2)]
    items.append(NB(S, "B", "Supplementary Fig. 12B. One row per module, level and model: Dp140-loss step (mdx23 against mdx52) of the module score from linear models fitted per nucleus and per animal mean (bars; 4 of the 15 rows are drawn, all for Down-113). Unit: nuclei for the cell level (n=3,482) and animals for the animal level (n=8, 4 versus 4). Test: OLS t test of the genotype coefficient. Cell-level p values treat nuclei as independent; only the animal-level p values are printed in the panel.",
                    cols, "nuclei (cell level); animals (animal level)", "OLS t test of the genotype coefficient", exp=exp, source="results/LA/G3b_covariate_models.tsv", row_unit="one row per module, level and model"))
    return items


# ----------------------------------------------------------------------------------------------
# Supplementary Fig. 13
# ----------------------------------------------------------------------------------------------
def s13_items():
    from scipy.stats import mannwhitneyu
    S = "Supplementary Fig. 13"
    ov = rt(f"{RES}/LB1/vel_overlap.tsv"); gn = rt(f"{RES}/LB1/vel_overlap_genes.tsv")
    ovr = rt(f"{RES}/LB1/vel_overlap.tsv"); gnr = rt(f"{RES}/LB1/vel_overlap_genes.tsv")
    assert len(ov) == 8
    QALL = DS.label("all136")
    dr = ((ov["query"] == QALL) & (ov.membership_key == "HGNC_ID")).values
    r = ov[dr].iloc[0]
    check(S, "A", "drawn row: N = the expressed universe, n = the signature of the mirror", (int(r.N), int(r.n)) == (N_UNIV, NCW))
    # recompute the hypergeometric upper tail
    from scipy.stats import hypergeom
    p_re = float(hypergeom.sf(int(r.hits) - 1, int(r.N), int(r.K), int(r.n)))
    check(S, "A", "hypergeometric upper tail recomputed from N, K, n and hits", close(p_re, float(r.p), 1e-6), f"{p_re} vs {r.p}")
    check(S, "A", "expected overlap = K x n / N", close(int(r.K) * int(r.n) / int(r.N), float(r.expected), 1e-9))
    cols = [("Query gene set", L(ov["query"]), "Gene set overlapped with the Velmeshev HTR2C+ ASD DEGs (all136: the 136 genes; Down113, Up23: by direction; PB50: the 50 pseudo-bulk genes)."),
            ("Orthology key", L(ov.membership_key), "How mouse and human genes were matched (HGNC identifier, or gene symbol)."),
            ("Expressed genes in the universe", L(ov.N), "Genes in the universe."), ("DEGs of the human cluster in the universe", L(ov.K), "Human DEGs mapped into the universe."),
            ("Genes in the query set", L(ov.n), "Size of the query set."), ("Observed overlap (bar)", L(ov.hits), "Genes in both."),
            ("Expected overlap (bar)", L(ov.expected), "K times n divided by N."), ("Fold enrichment", L(ov.fold), "Observed divided by expected."),
            ("Hypergeometric p value, upper tail", L(ov.p), "Probability of at least the observed overlap."),
            ("Genes in the overlap", L(ov.hit_genes), "Gene symbols separated by semicolons."), ("Test", L(ov.test), "Test."),
            ("Drawn", L(dr), "True for the row shown in the panel (all 136 genes, HGNC key).")]
    exp = {"Query gene set": ovr["query"].tolist(), "Orthology key": ovr.membership_key.tolist(), "Expressed genes in the universe": ovr.N.tolist(),
           "DEGs of the human cluster in the universe": ovr.K.tolist(), "Genes in the query set": ovr.n.tolist(), "Observed overlap (bar)": ovr.hits.tolist(),
           "Expected overlap (bar)": ovr.expected.tolist(), "Fold enrichment": ovr.fold.tolist(), "Hypergeometric p value, upper tail": ovr.p.tolist(),
           "Genes in the overlap": ovr.hit_genes.tolist(), "Test": ovr.test.tolist(), "Drawn": [(a == QALL and b == "HGNC_ID") for a, b in zip(ovr["query"], ovr.membership_key)]}
    items = [NB(S, "A", "Supplementary Fig. 13A. One row per query gene set and orthology key: overlap of the mouse genes with the differentially expressed genes of the HTR2C+ layer 5/6 cluster in idiopathic autism (Velmeshev et al. 2019), against the hypergeometric expectation (bars; one row is drawn). Unit: genes (universe of 7,687 expressed genes). Test: hypergeometric upper tail.",
                cols, "genes (7,687 expressed genes)", "hypergeometric test, upper tail", exp=exp, source="results/LB1/vel_overlap.tsv", row_unit="one row per query gene set and orthology key")]
    gcols = [("Query gene set", L(gn["query"]), "Query set."), ("Gene", L(gn.gene), "Mouse gene in the overlap."), ("Human ortholog (strict)", L(gn.human_strict), "Human gene."),
             ("Direction on Dp140 loss", [direction_word(v) for v in gn.mouse_direction_dp140_loss], "Lower or higher in mdx52 than in mdx23."),
             ("Cell-wise log2 fold change, mdx23 against mdx52", L(gn.mouse_cellwise_avg_log2FC_mdx23_vs_mdx52), "Seurat avg_log2FC."),
             ("Pseudo-bulk adjusted p value", L(gn.PB_padj), "DESeq2 adjusted p value of the pseudo-bulk contrast."),
             ("Human gene symbol", L(gn.velmeshev_symbol), "Symbol in the human table."), ("Human log2 fold change", L(gn.velmeshev_avg_log2FC), "Average log2 fold change in the autism cluster."),
             ("Human adjusted p value", L(gn.velmeshev_p_val_adj), "Adjusted p value in the human table.")]
    gexp = {"Query gene set": gnr["query"].tolist(), "Gene": gnr.gene.tolist(), "Human ortholog (strict)": gnr.human_strict.tolist(),
            "Cell-wise log2 fold change, mdx23 against mdx52": gnr.mouse_cellwise_avg_log2FC_mdx23_vs_mdx52.tolist(), "Pseudo-bulk adjusted p value": gnr.PB_padj.tolist(),
            "Human gene symbol": gnr.velmeshev_symbol.tolist(), "Human log2 fold change": gnr.velmeshev_avg_log2FC.tolist(), "Human adjusted p value": gnr.velmeshev_p_val_adj.tolist(),
            "Direction on Dp140 loss": [direction_word(v) for v in gnr.mouse_direction_dp140_loss]}
    check(S, "A", "genes of the drawn row equal its hit list", sorted(gn.gene[gn["query"] == QALL]) == sorted(str(r.hit_genes).split(";")) if int(r.hits) else True, sorted(gn.gene[gn["query"] == QALL]))
    items.append(NB(S, "A", "Supplementary Fig. 13A (continued). One row per gene in the overlaps (the genes named in the panel appear under the query " + QALL + " of the first column). Unit: genes.",
                    gcols, "genes", "none", exp=gexp, source="results/LB1/vel_overlap_genes.tsv", row_unit="one row per overlapping gene"))
    # ---- B
    d = rt(f"{RES}/LA/G6_velmeshev_donor_means.tsv"); d = d[d.set == CWMOD].copy()
    tt = rt(f"{RES}/LA/G6_velmeshev_donor_tests.tsv").set_index("set").loc[CWMOD]
    dr_ = rt(f"{RES}/LA/G6_velmeshev_donor_means.tsv"); dr_ = dr_[dr_.set == CWMOD]
    d["g_ord"] = d.diagnosis.map({"Control": 0, "ASD": 1}); d = d.sort_values("g_ord", kind="stable").reset_index(drop=True)
    c = d[d.diagnosis == "Control"].score.values; a = d[d.diagnosis == "ASD"].score.values
    check(S, "B", "donors 16 control and 15 ASD; group means equal the tests table", len(c) == int(tt.n_donors_Control) == 16 and len(a) == int(tt.n_donors_ASD) == 15
          and close(float(a.mean()), float(tt.mean_ASD), 1e-9) and close(float(c.mean()), float(tt.mean_Control), 1e-9))
    check(S, "B", "nuclei per group equal the tests table", int(d.n_nuclei[d.diagnosis == "ASD"].sum()) == int(tt.n_nuclei_ASD) == 498 and int(d.n_nuclei[d.diagnosis == "Control"].sum()) == int(tt.n_nuclei_Control) == 477)
    u1 = float(mannwhitneyu(a, c, alternative="two-sided").statistic); u2 = float(mannwhitneyu(c, a, alternative="two-sided").statistic)
    pmw = float(mannwhitneyu(a, c, alternative="two-sided").pvalue)
    check(S, "B", "Mann-Whitney U recomputed from the donor means", float(tt.U) in (u1, u2), f"{tt.U} vs {u1},{u2}")
    check(S, "B", "Mann-Whitney p recomputed from the donor means", close(pmw, float(tt.p), 1e-3), f"{pmw} vs {tt.p}")
    dd = dr_.copy(); dd["g_ord"] = dd.diagnosis.map({"Control": 0, "ASD": 1}); dd = dd.sort_values("g_ord", kind="stable").reset_index(drop=True)
    cols = [("Donor", L(d.individual), "Donor identifier."), ("Diagnosis", L(d.diagnosis), "Control or ASD (autism spectrum disorder)."),
            ("Nuclei of the donor", L(d.n_nuclei), "HTR2C-expressing layer 5/6 nuclei of the donor."),
            ("Down-113 module, donor mean (y)", L(d.score), "Mean of the per-nucleus module score over the donor's nuclei (points).")]
    items.append(NB(S, "B", "Supplementary Fig. 13B. One row per donor: Down-113 module in HTR2C-expressing layer 5/6 nuclei of the Velmeshev et al. 2019 data (points; 16 control and 15 ASD donors). Unit: donors. Test: Mann-Whitney U test on the donor means. The horizontal jitter of the points is random and is not tabulated.",
                    cols, "donors (16 control; 15 ASD)", "Mann-Whitney U, two-sided, on donor means",
                    exp={"Donor": dd.individual.tolist(), "Diagnosis": dd.diagnosis.tolist(), "Nuclei of the donor": dd.n_nuclei.tolist(), "Down-113 module, donor mean (y)": dd.score.tolist()},
                    source="results/LA/G6_velmeshev_donor_means.tsv", row_unit="one row per donor"))
    grp = []
    for lab_, v in [("Control", "Control"), ("ASD", "ASD")]:
        s_ = tt
        grp.append((lab_, int(tt[f"n_donors_{v}"]), int(tt[f"n_nuclei_{v}"]), float(tt[f"mean_{v}"]), float(tt[f"sd_{v}"]), float(tt[f"median_{v}"])))
    ttr = rt(f"{RES}/LA/G6_velmeshev_donor_tests.tsv").set_index("set").loc[CWMOD]
    cols = [("Diagnosis", [g[0] for g in grp], "Group."), ("Donors", [g[1] for g in grp], "Donors."), ("Nuclei", [g[2] for g in grp], "Nuclei in the group."),
            ("Mean of the donor means (horizontal line)", [g[3] for g in grp], "Black line in the panel."), ("Standard deviation of the donor means", [g[4] for g in grp], "Not drawn."),
            ("Median of the donor means", [g[5] for g in grp], "Not drawn."),
            ("Mann-Whitney U", [float(tt.U)] * 2, "U statistic of the two-sided test (same in both rows)."), ("Mann-Whitney p value", [float(tt.p)] * 2, "Two-sided p value (printed in the title with two decimals).")]
    exp = {"Diagnosis": ["Control", "ASD"], "Donors": [int(ttr.n_donors_Control), int(ttr.n_donors_ASD)], "Nuclei": [int(ttr.n_nuclei_Control), int(ttr.n_nuclei_ASD)],
           "Mean of the donor means (horizontal line)": [float(ttr.mean_Control), float(ttr.mean_ASD)], "Standard deviation of the donor means": [float(ttr.sd_Control), float(ttr.sd_ASD)],
           "Median of the donor means": [float(ttr.median_Control), float(ttr.median_ASD)], "Mann-Whitney U": [float(ttr.U)] * 2, "Mann-Whitney p value": [float(ttr.p)] * 2}
    items.append(NB(S, "B", "Supplementary Fig. 13B (continued). Group summary and test (horizontal lines and the p value in the title). Unit: donors. Test: Mann-Whitney U, two-sided.",
                    cols, "donors", "Mann-Whitney U, two-sided", exp=exp, source="results/LA/G6_velmeshev_donor_tests.tsv", row_unit="one row per diagnosis group"))
    return items


# ----------------------------------------------------------------------------------------------
# Supplementary Fig. 14
# ----------------------------------------------------------------------------------------------
RES4 = ["SFARI", "SynGO", "GENCC", "G2P_DD"]
RES4_LABEL = {"SFARI": "SFARI 1+2", "SynGO": "SynGO", "GENCC": "GenCC NDD", "G2P_DD": "G2P DD"}


def membership136_items(S, PL, PRE):
    """Membership of the 136 genes in the four curated resources (panel PL of sheet S)."""
    import itertools
    items = []
    m = rt(f"{RES}/LB1/g9_membership_136.tsv"); mr = rt(f"{RES}/LB1/g9_membership_136.tsv")
    cnt = rt(f"{RES}/LB1/g9_counts.tsv")
    assert len(m) == NCW and m.gene.is_unique and set(m.gene) == set(canon136().gene)
    for k in RES4:
        m[k] = m[k].astype(str).str.lower().eq("true"); mr[k] = mr[k].astype(str).str.lower().eq("true")
    nres = m[RES4].sum(axis=1)
    check(S, PL, "genes annotated in at least one resource equal any_of_four of the table", int((nres > 0).sum()) == int(m.any_of_four.astype(str).str.lower().eq("true").sum()))
    check(S, PL, "n_of_four column equals the count of the four booleans", (m.n_of_four.values == nres.values).all())
    check(S, PL, "any_of_four column equals count >= 1", (m.any_of_four.astype(str).str.lower().eq("true").values == (nres > 0).values).all())
    check(S, PL, "all-four genes equal all_four of the table", int((nres == 4).sum()) == int(m.all_four.astype(str).str.lower().eq("true").sum()))
    # order: direction (Down first), then symbol
    m["d_ord"] = (m.direction != "Down").astype(int)
    m = m.sort_values(["d_ord", "gene"], kind="stable").reset_index(drop=True)
    nres = m[RES4].sum(axis=1)
    g = m.gene.tolist()
    mk = mr.set_index("gene")
    cols = [("Gene", g, "Gene of the 136-gene set."), ("Direction on Dp140 loss", [DIR_LOW if v == "Down" else DIR_HIGH for v in m.direction], "Lower or higher in mdx52 than in mdx23.")]
    exp = {"Gene": g, "Direction on Dp140 loss": [DIR_LOW if mk.direction[k] == "Down" else DIR_HIGH for k in g]}
    for k in RES4:
        h = f"In {RES4_LABEL[k]}"
        cols.append((h, L(m[k]), f"True when the gene is in {RES4_LABEL[k]} (MGI-strict human ortholog)."))
        exp[h] = [bool(mk[k][x]) for x in g]
    cols.append(("Resources containing the gene", L(nres), "Number of the four resources."))
    exp["Resources containing the gene"] = [int(sum(bool(mk[k][x]) for k in RES4)) for x in g]
    items.append(NB(S, PL, PRE + ". One row per gene of the 136-gene set: membership in the four curated resources (SFARI Score 1 and 2, SynGO, GenCC neurodevelopmental disorders, G2P developmental disorders) that the intersection plot summarizes. Unit: genes.",
                    cols, "genes", "none (set membership)", exp=exp, source="results/LB1/g9_membership_136.tsv", row_unit="one row per gene"))
    # combinations (as in plot_v4_fig5b_membership_136.py): ordered by (-size, -count, index of first resource)
    combos = {}
    for k_, r in mr.iterrows():
        key = tuple(x for x in RES4 if bool(r[x]))
        if key:
            combos.setdefault(key, {"Down": 0, "Up": 0})[r.direction] += 1
    order = sorted(combos, key=lambda c: (-len(c), -sum(combos[c].values()), RES4.index(c[0]), c))
    tot = {c: sum(v.values()) for c, v in combos.items()}
    check(S, PL, "combination counts add up to the annotated genes", sum(tot.values()) == int((mr[RES4].sum(axis=1) > 0).sum()))
    exp = {"Combination": [" + ".join(RES4_LABEL[x] for x in c) for c in order], "Resources in the combination": [len(c) for c in order],
           "Genes, total": [tot[c] for c in order], "Genes lower in mdx52": [combos[c]["Down"] for c in order], "Genes higher in mdx52": [combos[c]["Up"] for c in order]}
    # gene lists come from the membership table sorted as above
    genes_of = {c: sorted(x for x in mk.index if tuple(y for y in RES4 if bool(mk[y][x])) == c) for c in order}
    cols = [("Combination", exp["Combination"], "Resources shared by exactly these genes (dots and links in the lower matrix)."),
            ("Resources in the combination", exp["Resources in the combination"], "Number of resources joined."),
            ("Genes, total", exp["Genes, total"], "Genes annotated in exactly this combination (bar height)."),
            ("Genes lower in mdx52", exp["Genes lower in mdx52"], "Part of the bar in orange."), ("Genes higher in mdx52", exp["Genes higher in mdx52"], "Part of the bar in green."),
            ("Genes", [";".join(genes_of[c]) for c in order], "Gene symbols separated by semicolons.")]
    exp["Genes"] = [";".join(genes_of[c]) for c in order]
    items.append(NB(S, PL, PRE + " (continued). One row per intersection of the four resources (bars of the intersection plot; genes annotated in at least one resource: " + f"{sum(tot.values())} of {NCW}" + "). Unit: genes.",
                    cols, "genes", "none (set intersections)", exp=exp, source="results/LB1/g9_membership_136.tsv", row_unit="one row per intersection"))
    # per-resource totals
    cr = cnt.set_index("set") if "set" in cnt.columns else cnt
    print("g9_counts columns:", list(cnt.columns))
    tot_res = {k: int(mr[k].sum()) for k in RES4}
    _q0 = DS.label("all136")
    q = cnt[cnt.iloc[:, 0].astype(str).eq(_q0)] if _q0 in cnt.iloc[:, 0].astype(str).values else None
    if q is not None and len(q):
        qq = q.iloc[0]
        for k in RES4:
            if k in qq.index:
                check(S, PL, f"{k}: total equals g9_counts (all136)", int(qq[k]) == tot_res[k], f"{qq[k]} vs {tot_res[k]}")
    print("Fig. 5B resource totals:", tot_res)
    rows = [(RES4_LABEL[k], tot_res[k], int(((mr[k]) & (mr.direction == "Down")).sum()), int(((mr[k]) & (mr.direction == "Up")).sum())) for k in RES4]
    items.append(NB(S, PL, PRE + " (continued). One row per resource: genes of the 136 in the resource (horizontal bars of the intersection plot). Unit: genes.",
                    [("Resource", [r[0] for r in rows], "Curated resource."), ("Genes of the 136 in the resource", [r[1] for r in rows], "Bar length."),
                     ("Of which lower in mdx52", [r[2] for r in rows], "Orange part."), ("Of which higher in mdx52", [r[3] for r in rows], "Green part.")],
                    "genes", "none", exp={"Genes of the 136 in the resource": [int(mr[k].sum()) for k in RES4],
                                          "Of which lower in mdx52": [int((mr[k] & (mr.direction == "Down")).sum()) for k in RES4], "Of which higher in mdx52": [int((mr[k] & (mr.direction == "Up")).sum()) for k in RES4]},
                    source="results/LB1/g9_membership_136.tsv; g9_counts.tsv", row_unit="one row per resource"))
    allfour = sorted(k for k in mk.index if all(bool(mk[x][k]) for x in RES4))
    check(S, PL, "all-four genes equal all_four of the table", allfour == sorted(mk.index[mk.all_four.astype(str).str.lower().eq("true")]))
    items.append(NB(S, PL, PRE + " (continued). Totals printed in the panel. Unit: genes.",
                    [("Quantity", ["Genes of the 136 in at least one of the four resources", "Genes of the 136 in all four resources", "Genes of the 136 in none of the four resources"], "Quantity."),
                     ("Genes", [int((nres > 0).sum()), int((nres == 4).sum()), int((nres == 0).sum())], "Number of genes.")],
                    "genes", "none", exp={"Genes": [int((mr[RES4].sum(axis=1) > 0).sum()), int((mr[RES4].sum(axis=1) == 4).sum()), int((mr[RES4].sum(axis=1) == 0).sum())]},
                    source="results/LB1/g9_membership_136.tsv", row_unit="one row per quantity"))
    return items


def s14_items():
    S = "Supplementary Fig. 14"
    items = [Raw(S, None, "DR:SuppFig14", *bspan("DR:SuppFig14", 0, 1))]
    items += string136_items(S, "C", "Supplementary Fig. 14C")
    return items


# ----------------------------------------------------------------------------------------------
# Supplementary Fig. 15 (author decisions F2 and A-a, 2026-10-06): three GWAS, extended MHC region excluded
# ----------------------------------------------------------------------------------------------
def _gsa_plain(path):
    """MAGMA *.gsa.out parsed without pandas (independent of f2_inputs.read_gsa): {VARIABLE: dict}, header dict."""
    head, rows, cols = {}, {}, None
    for ln in open(path):
        if ln.startswith("#"):
            k, _, v = ln[1:].partition("=")
            head[k.strip()] = v.strip()
            continue
        f = ln.split()
        if cols is None:
            cols = f; continue
        r = dict(zip([c for c in cols if c != "MODEL"], [x for c, x in zip(cols, f) if c != "MODEL"]))
        if r["VARIABLE"] != "EXPRESSED":
            rows[r["VARIABLE"]] = {k: (int(v) if k == "NGENES" else float(v)) for k, v in r.items() if k in ("NGENES", "BETA", "BETA_STD", "SE", "P")}
    return rows, head


def _bh_plain(p):
    p = list(map(float, p)); n = len(p); o = sorted(range(n), key=lambda i: p[i]); q = [0.0] * n; prev = 1.0
    for k in range(n - 1, -1, -1):
        prev = min(prev, p[o[k]] * n / (k + 1)); q[o[k]] = prev
    return q


def _mw_exact(a, b):
    """U (pairs with a above b) and the one-sided exact p (a greater) by enumerating every split of the pooled ranks."""
    import itertools
    from scipy.stats import rankdata
    x = np.concatenate([a, b]); r = rankdata(x); n1 = len(a); obs = r[:n1].sum()
    tot = cnt = 0
    for c in itertools.combinations(range(len(x)), n1):
        tot += 1; cnt += r[list(c)].sum() >= obs - 1e-9
    return float(sum((u > v) + 0.5 * (u == v) for u in a for v in b)), cnt / tot


def s15_items():
    """Supplementary Fig. 15 (build key; final Supplementary Fig. 17). Panels as drawn by
    Figures/figures_for_final/_S15_scdrs_three_gwas.py, from the same inputs (v4/f2_inputs.py, which reads
    Analysis/2026-10-05_scdrs_scz_bd/f2_sources.json): A-C scDRS per cell type for ASD, schizophrenia (PGC3, European ancestry) and
    bipolar disorder with the extended MHC region excluded, then the class test printed in the panel; D MAGMA of the 136 genes and the
    two arms for the three GWAS; E MAGMA p of the 1,000 detection-matched random sets of 136 genes per GWAS, then the observed 136-gene
    set with its empirical p and the two other controls. With F2_SCZ_DRY=1 the schizophrenia values come from the multi-ancestry
    primary file and the titles of B, D and E carry the dry-run tag."""
    import f2_inputs_dr as F2   # stage 3 B1: mirror version (scripts/source_data/f2_inputs_dr.py)
    from scipy.stats import mannwhitneyu
    from statsmodels.stats.multitest import multipletests
    S = "Supplementary Fig. 15"
    T = F2.load(); miss = F2.missing(T)
    assert not miss, f"F2 inputs missing (European run not finished? set F2_SCZ_DRY=1 for a layout test): {miss}"
    dry = (" " + F2.DRY_TAG + ".") if F2.DRY else ""
    LONG = {"ASD": "autism spectrum disorder (ASD; GWAS of Grove et al. 2019)", "SCZ": "schizophrenia (PGC3 GWAS of Trubetskoy et al. 2022, European ancestry)",
            "BD": "bipolar disorder (PGC3 GWAS of Mullins et al. 2021)"}
    if F2.DRY:
        LONG["SCZ"] = "schizophrenia (PGC3 GWAS of Trubetskoy et al. 2022, multi-ancestry primary file: DRY RUN)"
    cmp_ct = rt(f"{F2.AN}/results_noMHC/compare_celltype.tsv"); cmp_sm = rt(f"{F2.AN}/results_noMHC/compare_summary.tsv")
    items = []
    # ---- A to C
    for L_, t in zip("ABC", F2.TRAITS):
        d = T[t]
        g = rt(d["group"], index_col=0)
        g["q"] = multipletests(g.assoc_mcp, method="fdr_bh")[1]
        g = g.sort_values("assoc_mcz", ascending=False, kind="stable")
        names = list(g.index)
        pn = g.assoc_mcz[g.index.str.startswith("PN_")]; ot = g.assoc_mcz[~g.index.str.startswith("PN_")]
        mw = mannwhitneyu(pn, ot, alternative="greater")
        rank = g.assoc_mcz.rank(ascending=False, method="first").astype(int)
        cls = ["PN_L6_Htr2c" if n == "PN_L6_Htr2c" else ("other excitatory PN" if n.startswith("PN_") else "IN / glia / non-neuronal") for n in names]
        TESTNAME = "one-sided Mann–Whitney U, six projection-neuron types above the other 14, cell types as units (exact)"
        none20 = [None] * 20
        cols = [("Row type", ["cell type"] * 20 + ["test"], "cell type: one bar; test: the class-level comparison printed in the panel."),
                ("Cell type", names + [None], "mPFC cell type (y axis)."),
                ("Bar color class", cls + [None], "Bar color: red PN_L6_Htr2c, pink the other excitatory projection-neuron types, gray the rest."),
                ("Nuclei scored", L(g.n_cell.astype(int)) + [None], "Nuclei of the type scored by scDRS."),
                ("Control gene sets", L(g.n_ctrl.astype(int)) + [None], "scDRS control gene sets."),
                ("Monte Carlo z (bar length)", L(g.assoc_mcz) + [None], "scDRS group-analysis association Monte Carlo z (assoc_mcz), x axis."),
                ("Monte Carlo p value", L(g.assoc_mcp) + [None], "scDRS association Monte Carlo p value (assoc_mcp)."),
                ("Benjamini–Hochberg q value (20 types)", L(g.q) + [None], "Benjamini–Hochberg q over the 20 cell types of this GWAS."),
                ("Rank by z", L(rank[names]) + [None], "Rank of the type by z (1 = highest)."),
                ("Asterisk (Monte Carlo p<0.05)", L(g.assoc_mcp < 0.05) + [None], "True if the bar carries an asterisk."),
                ("Test", none20 + [TESTNAME], "Statistical test of the test row."),
                ("Mean z, projection-neuron types", none20 + [float(pn.mean())], "Mean z of the six PN_* types."),
                ("Mean z, other types", none20 + [float(ot.mean())], "Mean z of the other 14 types."),
                ("Mann–Whitney U", none20 + [float(mw.statistic)], "U statistic (projection-neuron types first; maximum 84)."),
                ("Test p value (printed in the panel)", none20 + [float(mw.pvalue)], "One-sided exact p value.")]
        gr = rt(d["group"]).set_index("group")                       # fresh read for the expected values
        en = sorted(gr.index, key=lambda c: -float(gr.assoc_mcz[c]))
        qd = dict(zip(gr.index, _bh_plain(gr.assoc_mcp)))
        u_, p_ = _mw_exact(np.array([gr.assoc_mcz[c] for c in gr.index if c.startswith("PN_")]), np.array([gr.assoc_mcz[c] for c in gr.index if not c.startswith("PN_")]))
        exp = {"Cell type": en + [None], "Nuclei scored": [int(gr.n_cell[c]) for c in en] + [None], "Control gene sets": [int(gr.n_ctrl[c]) for c in en] + [None],
               "Monte Carlo z (bar length)": [float(gr.assoc_mcz[c]) for c in en] + [None], "Monte Carlo p value": [float(gr.assoc_mcp[c]) for c in en] + [None],
               "Benjamini–Hochberg q value (20 types)": [qd[c] for c in en] + [None], "Rank by z": list(range(1, 21)) + [None],
               "Asterisk (Monte Carlo p<0.05)": [bool(gr.assoc_mcp[c] < 0.05) for c in en] + [None],
               "Mann–Whitney U": none20 + [u_], "Test p value (printed in the panel)": none20 + [p_]}
        _t02 = json.load(open(F2.T02_SUMMARY))
        check(S, L_, "20 cell types (the allowed types of T02), 10,000 control sets", (len(g), set(g.n_ctrl.astype(int))) == (len(_t02["allowed_types"]), {int(_t02["n_ctrl"])}) and set(g.index) == set(_t02["allowed_types"]), (len(g), int(g.n_cell.sum())))
        m1, m2, uu, ptxt = F2.class_line(d["class_test"], d["group_t02"])
        check(S, L_, "class test equals the line printed by analysis_class_level_test.py", (round(float(pn.mean()), 3), round(float(ot.mean()), 3), int(mw.statistic), f"{mw.pvalue:.2g}") == (m1, m2, uu, ptxt),
              f"{(pn.mean(), ot.mean(), mw.statistic, mw.pvalue)} vs {(m1, m2, uu, ptxt)}")
        cc = cmp_ct[(cmp_ct.trait == t) & (cmp_ct.MHC == "without")].set_index("cell_type") if d["label"] != "SCZEUR" else cmp_ct.iloc[0:0]
        if len(cc):
            check(S, L_, "Monte Carlo z, p and q equal compare_celltype.tsv (4 significant digits)",
                  all(close(float(f"{g.loc[c, k1]:.4g}"), float(cc.loc[c, k2])) for c in names for k1, k2 in (("assoc_mcz", "mc_z"), ("assoc_mcp", "mc_p"), ("q", "q"))))
            cs = cmp_sm[(cmp_sm.trait == t) & (cmp_sm.MHC == "without")].iloc[0]
            check(S, L_, "class test p equals compare_summary.tsv", close(float(f"{mw.pvalue:.4g}"), float(cs.class_p)))
        title = (f"Supplementary Fig. 15{L_}. One row per cell type: scDRS disease-relevance Monte Carlo z and p for {LONG[t]}, extended MHC region excluded, Benjamini–Hochberg q over the 20 types and rank (bars), "
                 f"followed by one row for the class-level test printed in the panel. Unit: cell types (20). Test: scDRS Monte Carlo test against 10,000 control gene sets; one-sided Mann–Whitney U test of the six projection-neuron types against the other 14."
                 + (dry if d["dry"] else ""))
        items.append(NB(S, L_, title, cols, "cell types (20)", "scDRS Monte Carlo test; one-sided Mann–Whitney U test (exact)", exp=exp,
                        source=os.path.relpath(d["group"], ROOT) + "; " + os.path.relpath(d["class_test"], ROOT), row_unit="one row per cell type, then one test row"))
    # ---- D
    NICE = [(F2.MK("DP140_loss_136"), f"{NCW} genes"), (F2.MK("DP140_Down_113"), f"Down-{ND}"), (F2.MK("DP140_Up_23"), f"Up-{NU}")]
    LAB = {"ASD": "ASD", "SCZ": "Schizophrenia", "BD": "Bipolar disorder"}
    rows, erows = [], []
    for t in F2.TRAITS:
        d = T[t]
        h1, m1_, _ = F2.read_gsa(d["magma_set"]); h2, m2_, _ = F2.read_gsa(d["magma_dirs"])
        m = pd.concat([m1_, m2_])
        p1, ph1 = _gsa_plain(d["magma_set"]); p2, ph2 = _gsa_plain(d["magma_dirs"]); pp = {**p1, **p2}
        for k, lab in NICE:
            r = m.loc[k]
            rows.append((LAB[t], lab, k, int(r.NGENES), float(r.BETA), float(r.SE), float(r.BETA_STD), float(r.P), int(h1["TOTAL_GENES"])))
            erows.append((LAB[t], lab, k, pp[k]["NGENES"], pp[k]["BETA"], pp[k]["SE"], pp[k]["BETA_STD"], pp[k]["P"], int(ph1["TOTAL_GENES"])))
        check(S, "D", f"{t}: genes mapped equal T03_summary.json of the mirror", [int(m.loc[k, "NGENES"]) for k, _ in NICE] == F2.ngenes(t), [int(m.loc[k, "NGENES"]) for k, _ in NICE])
        cs = cmp_sm[(cmp_sm.trait == t) & (cmp_sm.MHC == "without")]
        if len(cs) and d["label"] != "SCZEUR":
            cs = cs.iloc[0]
            check(S, "D", f"{t}: MAGMA p of the three sets equal compare_summary.tsv", all(close(float(f"{m.loc[k, 'P']:.4g}"), float(cs[c])) for k, c in
                                                                                         ((F2.MK("DP140_loss_136"), F2.CMP_COL["magma_136_p"]), (F2.MK("DP140_Down_113"), F2.CMP_COL["magma_Down113_p"]), (F2.MK("DP140_Up_23"), F2.CMP_COL["magma_Up23_p"]))))
    cols = [("GWAS", [r[0] for r in rows], "GWAS of the row (y axis, top to bottom)."), ("Gene set", [r[1] for r in rows], "Gene set (y axis)."),
            ("MAGMA variable", [r[2] for r in rows], "Variable name in the MAGMA output."),
            ("Genes mapped", [r[3] for r in rows], "Genes of the set in the gene analysis (NCBI37.3 gene locations through MGI strict one-to-one orthologs)."),
            ("Beta (point)", [r[4] for r in rows], "MAGMA competitive gene-set beta (x axis)."), ("Standard error", [r[5] for r in rows], "SE of beta."),
            ("Beta minus SE (bar end)", [r[4] - r[5] for r in rows], "Left end of the error bar."), ("Beta plus SE (bar end)", [r[4] + r[5] for r in rows], "Right end of the error bar."),
            ("Standardized beta", [r[6] for r in rows], "MAGMA BETA_STD."), ("p value (label)", [r[7] for r in rows], "MAGMA gene-set p value (printed next to the point)."),
            ("Genes in the gene analysis", [r[8] for r in rows], "Genes of the GWAS gene analysis after the genes of the extended MHC region were removed (MAGMA TOTAL_GENES).")]
    exp = {"GWAS": [r[0] for r in erows], "Gene set": [r[1] for r in erows], "Genes mapped": [r[3] for r in erows], "Beta (point)": [r[4] for r in erows],
           "Standard error": [r[5] for r in erows], "Beta minus SE (bar end)": [r[4] - r[5] for r in erows], "Beta plus SE (bar end)": [r[4] + r[5] for r in erows],
           "Standardized beta": [r[6] for r in erows], "p value (label)": [r[7] for r in erows], "Genes in the gene analysis": [r[8] for r in erows]}
    items.append(NB(S, "D", "Supplementary Fig. 15D. One row per GWAS and gene set (nine rows): MAGMA competitive gene-set test of the 136 genes and of the Down-113 and Up-23 arms for ASD, schizophrenia and bipolar disorder, "
                    "with the genes of the extended MHC region excluded from the gene analysis: beta (points), SE (error bars), standardized beta and p (labels). Unit: genes. Test: MAGMA competitive gene-set test (one-sided)." + dry,
                    cols, "genes", "MAGMA competitive gene-set test (one-sided)", exp=exp, source="; ".join(os.path.relpath(T[t][k], ROOT) for t in F2.TRAITS for k in ("magma_set", "magma_dirs")),
                    row_unit="one row per GWAS and gene set"))
    # ---- E
    rr, er, summ, esumm = [], [], [], []
    for t in F2.TRAITS:
        d = T[t]
        _, rnd, _ = F2.read_gsa(d["random_136"]); prnd, _ = _gsa_plain(d["random_136"])
        obs = float(F2.read_gsa(d["magma_set"])[1].loc[F2.MK("DP140_loss_136"), "P"]); pobs = _gsa_plain(d["magma_set"])[0][F2.MK("DP140_loss_136")]["P"]
        check(S, "E", f"{t}: 1,000 random sets in order", len(rnd) == 1000 and list(rnd.index) == sorted(rnd.index)); print(f"S15E {t}: random set ids {rnd.index[0]} .. {rnd.index[-1]}")
        for k, r in rnd.iterrows():
            rr.append((LAB[t], k, int(r.NGENES), float(r.BETA), float(r.SE), float(r.P), float(-np.log10(r.P))))
        for k in sorted(prnd):
            x = prnd[k]; er.append((LAB[t], k, x["NGENES"], x["BETA"], x["SE"], x["P"], -math.log10(x["P"])))
        kk = int((rnd.P <= obs).sum()); pe = (kk + 1) / (len(rnd) + 1)
        ek = sum(1 for x in prnd.values() if x["P"] <= pobs); epe = (ek + 1) / (len(prnd) + 1)
        bg = float(F2.read_gsa(d["bg_expressed"])[1].loc[F2.MK("DP140_loss_136"), "P"]); cd = float(F2.read_gsa(d["cond_expressed"])[1].loc[F2.MK("DP140_loss_136"), "P"])
        ebg = _gsa_plain(d["bg_expressed"])[0][F2.MK("DP140_loss_136")]["P"]; ecd = _gsa_plain(d["cond_expressed"])[0][F2.MK("DP140_loss_136")]["P"]
        summ.append((LAB[t], F2.ngenes(t)[0], obs, -math.log10(obs), len(rnd), kk, pe, float(np.median(-np.log10(rnd.P.values))), float(rnd.P.median()), bg, cd))
        esumm.append((LAB[t], int(_gsa_plain(d["magma_set"])[0][F2.MK("DP140_loss_136")]["NGENES"]), pobs, -math.log10(pobs), len(prnd), ek, epe, float(np.median([-math.log10(x["P"]) for x in prnd.values()])), float(np.median([x["P"] for x in prnd.values()])), ebg, ecd))
        ep = rt(d["empirical"]) if os.path.exists(d["empirical"]) else None
        if ep is not None and d["label"] != "SCZEUR":
            e = ep[(ep.trait == t) & (ep.set == F2.EMP_SET)].iloc[0]
            check(S, "E", f"{t}: k, empirical p, background-restricted p, conditional p and median random p equal empirical_p.tsv",
                  (kk, float(f"{pe:.4g}"), float(f"{bg:.4g}"), float(f"{cd:.4g}"), float(f"{rnd.P.median():.4g}")) ==
                  (int(e.k_random_le_obs), float(f"{float(e.p_empirical):.4g}"), float(f"{float(e.p_bg_expressed):.4g}"), float(f"{float(e.p_cond_expressed):.4g}"), float(f"{float(e.random_median_p):.4g}")),
                  f"{(kk, pe, bg, cd, rnd.P.median())} vs {tuple(e)}")
    cols = [("GWAS", [r[0] for r in rr], "GWAS (x position)."), ("Random set", [r[1] for r in rr], "Identifier of the random set in the MAGMA output."),
            ("Genes tested", [r[2] for r in rr], "Genes of the random set in the gene analysis (sets of 136 expressed genes; Entrez identifiers without a gene analysis result drop out)."),
            ("Beta", [r[3] for r in rr], "MAGMA competitive gene-set beta."), ("Standard error", [r[4] for r in rr], "SE of beta."),
            ("p value", [r[5] for r in rr], "MAGMA gene-set p value."), ("−log10 p (y)", [r[6] for r in rr], "Negative log10 of the p value (gray points).")]
    exp = {"GWAS": [r[0] for r in er], "Random set": [r[1] for r in er], "Genes tested": [r[2] for r in er], "Beta": [r[3] for r in er], "Standard error": [r[4] for r in er],
           "p value": [r[5] for r in er], "−log10 p (y)": [r[6] for r in er]}
    check(S, "E", "3,000 random-set rows", len(rr) == 3000 == len(er))
    items.append(NB(S, "E", "Supplementary Fig. 15E. One row per GWAS and random set (3,000 rows): MAGMA competitive gene-set test of 1,000 random sets of 136 expressed genes per GWAS, drawn with the composition of the 136 genes over 20 detection bins "
                    "(gray points; the horizontal jitter is random and is not tabulated). Unit: genes. Test: MAGMA competitive gene-set test; empirical p of the 136 genes against the random sets." + dry,
                    cols, "genes", "MAGMA competitive gene-set test; empirical p value over matched random sets", exp=exp,
                    source="; ".join(os.path.relpath(T[t]["random_136"], ROOT) for t in F2.TRAITS), row_unit="one row per GWAS and random set"))
    cols = [("GWAS", [r[0] for r in summ], "GWAS (x position)."), ("Genes tested in the 136-gene set", [r[1] for r in summ], "Genes of the 136 in the gene analysis."),
            ("Observed p of the 136 genes", [r[2] for r in summ], "MAGMA gene-set p of the 136 genes (as in panel D)."),
            ("−log10 observed p (diamond)", [r[3] for r in summ], "Red diamond."), ("Random sets", [r[4] for r in summ], "Number of random sets."),
            ("Random sets with p at or below the observed p", [r[5] for r in summ], "k, counted on the MAGMA p (the test statistic)."),
            ("Empirical p (printed)", [r[6] for r in summ], "(k + 1)/(random sets + 1)."),
            ("Median −log10 p of the random sets (horizontal line)", [r[7] for r in summ], "Gray horizontal line."),
            ("Median p of the random sets", [r[8] for r in summ], "Median MAGMA p of the random sets (not drawn)."),
            ("p with the background restricted to the expressed genes", [r[9] for r in summ], "MAGMA p of the 136 genes when the gene analysis is restricted to the expressed genes of the class tests (not drawn)."),
            ("p conditional on the expressed genes", [r[10] for r in summ], "MAGMA p of the 136 genes with the expressed genes as a covariate set (--model condition=EXPRESSED; not drawn).")]
    exp = {c: [r[i] for r in esumm] for i, (c, _, _) in enumerate(cols)}
    items.append(NB(S, "E", "Supplementary Fig. 15E (continued). One row per GWAS: the observed 136-gene set (red diamond) with the number of random sets at or below its p, the empirical p printed in the panel, the median of the random sets (horizontal line), "
                    "and the p values of the two other controls (not drawn). Unit: genes. Test: empirical p value over matched random sets." + dry,
                    cols, "genes", "empirical p value over matched random sets", exp=exp,
                    source="; ".join(os.path.relpath(T[t][k], ROOT) for t in F2.TRAITS for k in ("magma_set", "random_136", "bg_expressed", "cond_expressed")), row_unit="one row per GWAS"))
    return items


# ----------------------------------------------------------------------------------------------
# accounting of v3 blocks, table of contents, manifest, report
# ----------------------------------------------------------------------------------------------
V3_PARTS = [f"Fig{n}" for n in (1, 2, 3, 4, 5, 6, 7)] + [f"SuppFig{n}" for n in range(1, 19)]
# v3 blocks that are replaced by new blocks in v4 (part, start column)
REPLACED = {("Fig4", 7), ("Fig4", 13),
            ("SuppFig8", 26), ("SuppFig10", 10), ("SuppFig10", 22), ("SuppFig10", 35), ("SuppFig10", 46), ("SuppFig10", 54),
            ("SuppFig12", 0), ("SuppFig12", 13), ("SuppFig13", 0), ("SuppFig13", 12),
            ("SuppFig15", 0), ("SuppFig15", 16),   # 2026-10-06 (F2, A-a): the ASD-only blocks a and b of Supplementary Fig. 15 replaced by s15_items
            ("SuppFig17", 0), ("SuppFig17", 10), ("SuppFig17", 20), ("SuppFig17", 30), ("SuppFig17", 40), ("SuppFig17", 50)}   # R10 2026-10-14: circle-plot edge tables replaced by the heatmap blocks of s17_items
# stage 3 B1: v3 blocks rebuilt from the mirror in the DR parts (build_parts_dr.py) or as new blocks (S19E)
REPLACED_DR = {(p_, b_["start"]) for p_ in ("Fig3", "Fig5", "Fig6", "Fig7", "SuppFig9", "SuppFig11", "SuppFig14", "SuppFig16", "SuppFig18") for b_ in v3_blocks(p_)} | {("Fig4", 0), ("Fig4", 20), ("Fig4", 31), ("SuppFig7", 38), ("SuppFig10", 0)}
REPLACED = REPLACED | REPLACED_DR
DR_PARTS = [f"DR:{p_}" for p_ in DRMAN["parts"]]
# v3 Fig. 3 has no panel a block (schematic); v3 blocks that are neither copied nor replaced are errors
V3_SHEET_OF = {p: sheet_of(p) for p in V3_PARTS + [f"DR:{q}" for q in DRMAN["parts"]]}


def accounting():
    copied = set()
    for name, items in SHEETS:
        for it in items:
            if it.kind == "raw":
                for b in it.v3blocks:
                    key = (it.part, b["start"])
                    check(name, raw_letter(it, b), f"v3 block {it.part}:{b['start']} is copied only once", key not in copied)
                    copied.add(key)
    for part in V3_PARTS:
        for b in v3_blocks(part):
            key = (part, b["start"])
            ok = (key in copied) != (key in REPLACED)
            check("workbook", "accounting", f"v3 block {part}:{b['start']} is either copied or replaced", ok, b["title"][:60])
    for part in DR_PARTS:
        for b in v3_blocks(part):
            check("workbook", "accounting", f"DR block {part}:{b['start']} is copied exactly once", (part, b["start"]) in copied, b["title"][:60])
    wb, ws = v3_sheet("Fig3")
    titles = [b["title"] for b in v3_blocks("Fig3")]
    wb.close()
    check("workbook", "accounting", "v3 Fig. 3 has no panel a data block (schematic)", not any(re.match(r"^Fig\. 3a\b", t) for t in titles))


PLAN = f"{NC}/swap/figure_plan.md"
EXPECT_MAIN = {"Fig. 3": "ABCD", "Fig. 4": "ABCDEF", "Fig. 5": "AB", "Fig. 6": "ABC", "Fig. 7": "ABCD"}
EXPECT_SUPP = {"Supplementary Fig. 7": "ABC", "Supplementary Fig. 10": "ABCDEF", "Supplementary Fig. 11": "ABCD", "Supplementary Fig. 12": "AB", "Supplementary Fig. 13": "AB",
               "Supplementary Fig. 14": "ABC", "Supplementary Fig. 15": "ABCDE", "Supplementary Fig. 19": "ABCDEF", "Supplementary Fig. 20": "ABC", "Supplementary Fig. 21": "",
               "Supplementary Fig. 22": "ABCD"}


def plan_sets():
    """Panel sets from the two tables of figure_plan.md."""
    txt = open(PLAN, encoding="utf-8").read()
    main, supp = {}, {}
    sec = None
    for ln in txt.splitlines():
        if ln.startswith("## 主図"):
            sec = "m"
        elif ln.startswith("## 補足図"):
            sec = "s"
        elif ln.startswith("## "):
            sec = None
        if not ln.startswith("|") or sec is None:
            continue
        cells = [c.strip() for c in ln.strip().strip("|").split("|")]
        if sec == "m" and re.fullmatch(r"\d", cells[0]):
            pn = cells[1]
            letters = "ABC" if pn in ("A–C", "A-C") else pn
            main.setdefault(f"Fig. {cells[0]}", set()).update(letters)
        if sec == "s" and re.fullmatch(r"S\d+", cells[0]):
            supp[f"Supplementary Fig. {cells[0][1:]}"] = cells
    return main, supp


TEST_FIX = {("Fig. 1", "F"): "5×2 chi-square test across sub-clusters; logistic regression with the donor as a covariate (two-sided Wald test)",
            ("Fig. 2", "A"): "Two-sided Mann–Whitney U test (prenatal vs postnatal donors); Spearman correlation with age",
            ("Supplementary Fig. 19", "C"): "Kruskal–Wallis test; two-sided Welch t test and exact permutation test",
            ("Supplementary Fig. 19", "D"): "Two-sided Mann–Whitney U test (excitatory vs glial cell types, cell types as the unit)"}


# R22 (2026-12-09, final check R-L4-01, R-L2-23, R-L4-05): Contents cells set to the unit and test of the legend and the Row unit
# filled for every panel. Keys are build keys (sheet, panel letter); finalize_supp_files_v4.py maps them to the final labels
# (build Supplementary Fig. 11 is final 12, 14 is 17, 16 is 19, 19 is 11; build S11 A is final b, B is c; build S19 A is final b).
_RU_BIN2 = "one row per 2-kb genomic bin"
CONTENTS_FIX = {
    ("Fig. 1", "C"): dict(row_unit="one row per layer class, donor and platform; one row per platform; one row per donor and platform",
                          test="logistic regression with the donor as a covariate (two-sided Wald test); two-sided Cochran–Armitage trend test"),
    ("Fig. 1", "F"): dict(row_unit="one row per sub-cluster, platform and donor; one row per platform and comparison"),
    ("Fig. 2", "A"): dict(test="LOWESS smoothing (no test); two-sided Mann–Whitney U test (donor means, prenatal against postnatal); Spearman correlation"),
    ("Fig. 2", "B"): dict(row_unit="one row per organoid stage"),
    ("Fig. 2", "D"): dict(row_unit="one row per marker and Seurat cluster; one row per marker", stat_unit="genes; cells"),   # R23 (RV-36): unit of the R22 block
    ("Fig. 2", "F"): dict(row_unit="one row per stage and group; one row per stage", stat_unit="cells", test="two-sided Fisher exact test (per stage)"),
    ("Fig. 3", "A"): dict(row_unit="none (schematic)"),
    ("Fig. 3", "C"): dict(row_unit="one row per sub-cluster and drawn marker; one row per sub-cluster and marker of Supplementary Table 1"),
    ("Fig. 3", "D"): dict(row_unit="one row per species, sub-cluster and gene"),
    ("Fig. 4", "C"): dict(test="Kruskal–Wallis test; Welch t test (mdx23 vs mdx52, WT vs mdx52); exact permutation test (mdx23 vs mdx52, WT vs mdx52)"),   # R24 (R-L1-13)   # R23 (RV-34): tests of the legend and the block
    ("Fig. 4", "D"): dict(stat_unit="animals (4 per genotype); cell types for the Mann–Whitney test",
                          test="Welch t test on animal means (mdx23 vs mdx52); two-sided Mann–Whitney U test (excitatory vs glial cell types)"),   # R23 (RV-34)
    ("Fig. 6", "B"): dict(row_unit="one row per ligand–receptor pair; one row per pathway"),
    ("Fig. 7", "B"): dict(row_unit="one row per regulon and animal; one row per regulon"),
    ("Fig. 7", "C"): dict(row_unit="one row per regulon–target link; one row per candidate regulon",
                          test="none (links); one-sided hypergeometric test in two populations, Benjamini–Hochberg within the candidate regulons"),
    ("Fig. 7", "D"): dict(row_unit="one row per animal; one row per genotype; one row per comparison"),
    ("Supplementary Fig. 1", "C"): dict(row_unit="one row per cell type"),
    ("Supplementary Fig. 1", "D"): dict(row_unit="one row per 25-bp genomic bin"),
    ("Supplementary Fig. 2", "A"): dict(row_unit="one row per long-read library"),
    ("Supplementary Fig. 2", "B"): dict(row_unit="one row per diagnostic call and layer"),
    ("Supplementary Fig. 2", "C"): dict(row_unit="one row per donor and platform"),
    ("Supplementary Fig. 2", "D"): dict(row_unit="one row per library and fraction of calling reads retained"),
    ("Supplementary Fig. 2", "E"): dict(row_unit="one row per layer and fraction of calling reads retained"),
    ("Supplementary Fig. 3", "B"): dict(row_unit="one row per class"),
    ("Supplementary Fig. 3", "C"): dict(row_unit="one row per diagnostic call and cell type"),
    ("Supplementary Fig. 3", "D"): dict(row_unit="one row per nucleus (heat-map row)"),
    ("Supplementary Fig. 4", "A"): dict(row_unit=_RU_BIN2), ("Supplementary Fig. 4", "B"): dict(row_unit=_RU_BIN2),
    ("Supplementary Fig. 4", "C"): dict(row_unit=_RU_BIN2), ("Supplementary Fig. 4", "D"): dict(row_unit=_RU_BIN2),
    ("Supplementary Fig. 5", "B"): dict(row_unit="one row per comparison",
                                        test="one-sided hypergeometric test; Cochran–Mantel–Haenszel test (no continuity correction); Breslow–Day test of homogeneity; two-sided Fisher exact test"),   # R24 (R-L1-03)
    ("Supplementary Fig. 5", "C"): dict(row_unit="one row per layer class and HTR2C status"),
    ("Supplementary Fig. 5", "D"): dict(row_unit="one row per layer group and dataset",
                                        test="two-sided Fisher exact test; Cochran–Mantel–Haenszel test (no continuity correction)"),
    ("Supplementary Fig. 6", ""): dict(row_unit="one row per bar or donor point; one row per atlas and subclass", stat_unit="donors; cells or nuclei (pooled block)"),   # R23 (RV-36)
    ("Supplementary Fig. 7", "A"): dict(row_unit="one row per sub-cluster and gene; one row per marker of sub-cluster 0"),
    ("Supplementary Fig. 7", "B"): dict(row_unit="one row per dataset or donor-stratified model",
                                        test="two-sided Fisher exact test per dataset; Mantel–Haenszel test with the donors as strata (continuity-corrected); logistic regression with the donor as a covariate (two-sided Wald test)"),
    ("Supplementary Fig. 7", "C"): dict(row_unit="one row per sub-cluster"),
    ("Supplementary Fig. 8", "A"): dict(row_unit="one row per sample or developmental period", stat_unit="samples"),
    ("Supplementary Fig. 8", "B"): dict(row_unit="one row per exon row", stat_unit="exon rows"),   # R24 (R-L1-25)
    ("Supplementary Fig. 8", "C"): dict(stat_unit="samples (points); donors (tests)", test="two-sided Mann–Whitney U test and Kruskal–Wallis test on donor means"),
    ("Supplementary Fig. 10", "A"): dict(row_unit="one row per animal or genotype", stat_unit="animals (4 per genotype)", test="Kruskal–Wallis test"),
    ("Supplementary Fig. 11", "A"): dict(row_unit="one row per bar; one row per gene; one row per quantity", stat_unit="animals (pseudo-bulk samples, 4 per genotype)",
                                         test="edgeR quasi-likelihood F test, Benjamini–Hochberg; Spearman correlation with DESeq2"),
    ("Supplementary Fig. 11", "B"): dict(row_unit="one row per convergence code; one row per gene; one row per quantity", stat_unit="nuclei (animal as a random effect)",
                                         test="NEBULA negative binomial mixed model (Wald), Benjamini–Hochberg"),
    ("Supplementary Fig. 14", "A"): dict(row_unit="one row per reference set and query set"),
    ("Supplementary Fig. 14", "B"): dict(row_unit="one row per reference set"),
    ("Supplementary Fig. 13", "A"): dict(stat_unit="genes (7,384 expressed genes); nuclei (MAST block)"),   # R23 (RV-36): final Supplementary Fig. 16a
    ("Supplementary Fig. 20", "C"): dict(row_unit="one row per STRING edge among the 40 pseudo-bulk genes; one row per node; one enrichment row",
                                         test="STRING PPI enrichment test; empirical test against expression-matched random sets in Supplementary Data 16, sheet STRING null"),   # R23 (RV-35, W-B-03): final Supplementary Fig. 15c; the matched-set test is not in this sheet (build key 16 = final Supplementary Data 10)
    ("Supplementary Fig. 16", "A"): dict(row_unit="one row per bar or signature gene",
                                         test="two-sided exact binomial test against an even split of signs, Benjamini–Hochberg over six comparisons; two-sided Fisher exact test of sign association"),
    ("Supplementary Fig. 16", "B"): dict(row_unit="one row per bar",
                                         test="two-sided exact binomial test against an even split of signs, Benjamini–Hochberg over six comparisons"),
    ("Supplementary Fig. 19", "A"): dict(stat_unit="animals (pseudo-bulk samples, 4 per genotype)"),
}


def toc_rows():
    rows = []
    for name, items in SHEETS:
        if name == "Contents":
            continue
        pl = panels_of(items)
        for p in pl:   # 2026-09-29 (verification F3 M5): panels whose blocks hold a test but whose v3 title named none
            if (name, p["panel"]) in TEST_FIX and p["test"] in ("descriptive (no test)", "", None):
                p["test"] = TEST_FIX[(name, p["panel"])]
        if name == "Fig. 3":
            pl = [dict(panel="A", content="Schematic of the Dmd locus, the mdx23 and mdx52 mutations and the isoforms each line loses (no data)", row_unit="", stat_unit="not applicable", test="not applicable",
                       rows=0, status="unchanged", note="")] + pl
        for p in pl:
            rows.append((name, p))
    used = set()
    for name, p in rows:   # R22: Contents cells of the legend (see CONTENTS_FIX)
        fx = CONTENTS_FIX.get((name, p["panel"]))
        if fx:
            used.add((name, p["panel"]))
            p.update(fx)
    assert used == set(CONTENTS_FIX), sorted(set(CONTENTS_FIX) - used)
    return rows


# Review round 5 (2026-10-05/06) regrouped Fig. 3 and 4 after swap/figure_plan.md was written: (plan figure, plan panel) -> (figure, panel)
# of the current legends, and the panels added in round 5. The plan is compared through this map.
ROUND5_MAP = {("Fig. 3", "A"): ("Fig. 3", "A"), ("Fig. 3", "B"): ("Fig. 4", "A"), ("Fig. 3", "C"): ("Fig. 4", "B"),
              ("Fig. 3", "D"): ("Fig. 4", "C"), ("Fig. 3", "E"): ("Fig. 4", "D"),
              ("Fig. 4", "A"): ("Fig. 3", "C"), ("Fig. 4", "B"): ("Fig. 4", "E"), ("Fig. 4", "C"): ("Fig. 4", "F")}
ROUND5_ADDED = {("Fig. 3", "B"),    # sub-cluster UMAP (new)
                ("Fig. 3", "D")}    # human-mouse marker correspondence (was Supplementary Fig. 7d)


def plan_round5(main):
    out = {}
    for fig, letters in main.items():
        for l in letters:
            f2, l2 = ROUND5_MAP.get((fig, l), (fig, l))
            out.setdefault(f2, set()).add(l2)
    for f2, l2 in ROUND5_ADDED:
        out.setdefault(f2, set()).add(l2)
    return out


def check_toc_against_plan(rows):
    main, supp = plan_sets()
    main = plan_round5(main)
    by = {}
    for name, p in rows:
        by.setdefault(name, []).append(p["panel"])
    for fig, letters in EXPECT_MAIN.items():
        want = set(letters)
        check("Contents", "plan", f"{fig}: panels {''.join(sorted(want))} as in the expected list", set(by.get(fig, [])) == want, str(sorted(by.get(fig, []))))
        if fig in main:
            check("Contents", "plan", f"{fig}: panels equal figure_plan.md after the round-5 regrouping ({''.join(sorted(main[fig]))})", set(by.get(fig, [])) == main[fig], str(sorted(main[fig])))
    for fig, letters in EXPECT_SUPP.items():
        want = set(letters) if letters else {""}   # "" = a single panel without a printed letter
        got = {x or "" for x in by.get(fig, [])}
        check("Contents", "plan", f"{fig}: panels {letters or 'single panel'} as in the expected list", got == want, str(by.get(fig, [])))
        if fig in supp:
            cells = supp[fig]
            m = re.search(r"(\d+) 枚", " ".join(cells))
            if m:
                want_n = int(m.group(1))
                check("Contents", "plan", f"{fig}: number of panels equals figure_plan.md ({want_n})", len(by.get(fig, [])) == want_n, str(by.get(fig)))
    # S8 replaces a single panel of the three
    check("Contents", "plan", "Supplementary Fig. 8: panels A, B and C (C replaced)", set(by.get("Supplementary Fig. 8", [])) == set("ABC"), str(by.get("Supplementary Fig. 8")))
    for nm in ["Fig. 1", "Fig. 2"]:
        check("Contents", "plan", f"{nm}: panels present", len(by.get(nm, [])) >= 1)


def contents_item(rows):
    def fig_label(n):
        return n
    cols = [("Figure", [n for n, p in rows], "Sheet name; the figure keys are the assembly keys of the trial manuscript."),
            ("Panel", [p["panel"] or "single panel" for n, p in rows], "Panel letter."),
            ("Content", [p["content"] for n, p in rows], "What the data block of the panel contains."),
            ("Row unit", [p["row_unit"] or None for n, p in rows], "What one row of the data block is."),
            ("Statistical unit", [p["stat_unit"] or None for n, p in rows], "Units entering the test (nuclei, animals, genes, donors or others)."),
            ("Test", [p["test"] or None for n, p in rows], "Statistical test of the panel."),
            ("Rows", [p["rows"] for n, p in rows], "Data rows of the panel, excluding heading rows (continuation blocks are added).")]
            # the working column "Status against version 3" was dropped from the submission file on 2026-09-29 (verification F3 S9); the status stays in the build report
    return NB("Contents", "", "Contents. One row per figure panel of the Source Data file (data blocks of one panel are listed once). Each sheet holds one block per panel side by side, with the title of the block in row 1 and the column names in row 2. "
              "Unit: rows of the Source Data blocks. Test: as named per panel. " + NOTE_CW, cols, "not applicable", "not applicable",
              exp={}, source="assembled from the sheets of this file", row_unit="one row per figure panel", status="new")


def v3_defs():
    m = json.load(open(MAN_V3))
    d = {}
    for sh in DRMAN["sheets"]:   # stage 3 B1: definitions of the DR parts under "DR:<sheet>"
        for pn in sh["panels"]:
            for c in pn["columns"]:
                d[("DR:" + sh["sheet"], pn["label"].lower(), c["name"])] = c["definition"]
                d.setdefault(("DR:" + sh["sheet"], None, c["name"]), c["definition"])
    for sh in m["sheets"]:
        for pn in sh["panels"]:
            for c in pn["columns"]:
                d[(sh["sheet"], pn["label"].lower(), c["name"])] = c["definition"]
                d.setdefault((sh["sheet"], None, c["name"]), c["definition"])
    return d


def sheet_manifest(sheets, checks_by_sheet):
    D = v3_defs()
    out = []
    missing = 0
    for name, items in sheets:
        cols = []
        for it in items:
            if it.kind == "new":
                for h, v, d in it.cols:
                    cols.append({"name": f"{it.panel + ': ' if it.panel else ''}{h}", "definition": d})
            else:
                v3s = V3_SHEET_OF[it.part]
                for b in it.v3blocks:
                    m = re.match(r"^(?:Supplementary )?Fig\. ?\d+([a-f])?", b["title"])
                    lab = m.group(1) if m and m.group(1) else None
                    lt = raw_letter(it, b)
                    chr_first = None; chr_n = 0; chr_last = None
                    hd = b["headers"]
                    for h in hd:
                        if isinstance(h, str) and re.match(r"^chr\w+:\d+-\d+$", h):
                            if chr_first is None:
                                chr_first = h
                            chr_last = h; chr_n += 1
                            continue
                        d = D.get((v3s, lab, h)) or D.get((v3s, None, h))
                        if d is None:
                            missing += 1; d = ""
                        cols.append({"name": f"{lt + ': ' if lt else ''}{pb_words(h) if isinstance(h, str) else h}", "definition": d})
                    if chr_first is not None:
                        nm = f"{chr_first} ... {chr_last} ({chr_n} columns)"
                        d = next((v for (a, l_, n_), v in D.items() if a == v3s and l_ == lab and n_.startswith(chr_first + " ...")), None)
                        if d is None:
                            missing += 1; d = ""
                        cols.append({"name": f"{lt + ': ' if lt else ''}{nm}", "definition": d})
        pl = panels_of(items) if name != "Contents" else []
        desc = ("Table of contents of the Source Data file." if name == "Contents" else
                "; ".join(f"panel {p['panel']}: {p['content'][:160]}" for p in pl))
        out.append({"name": name, "description": desc, "n_rows": max(it.nrows for it in items), "columns": cols})
    return out, missing


def count_rows_written(path):
    """Data rows per block of the written workbook, counted independently of the grids."""
    wb = openpyxl.load_workbook(path, read_only=True)
    out = {}
    for name, items in SHEETS:
        if name == "Contents":
            continue
        ws = wb[name]
        allrows = [r for r in ws.iter_rows(min_row=3, values_only=True)]
        for it in items:
            c0, c1 = it.col0, it.col0 + it.width
            n = sum(1 for r in allrows if any(v is not None for v in r[c0:c1]))
            out[(name, id(it))] = n
    wb.close()
    return out


def toc_check_written(rows):
    cnt = count_rows_written(OUT)
    per = {}
    for name, items in SHEETS:
        if name == "Contents":
            continue
        for it in items:
            if it.kind == "raw":
                for bk in it.v3blocks:
                    lt = raw_letter(it, bk)
                    j0, j1 = bk["start"] - it.c0 + it.col0, bk["end"] - it.c0 + it.col0
                    per[(name, lt, id(it), bk["start"])] = (j0, j1)
            else:
                per[(name, it.panel, id(it), 0)] = (it.col0, it.col0 + it.width - 1)
    # re-count per panel from the file
    wb = openpyxl.load_workbook(OUT, read_only=True)
    tot = {}
    for name, items in SHEETS:
        if name == "Contents":
            continue
        allrows = [r for r in wb[name].iter_rows(min_row=3, values_only=True)]
        for key, (j0, j1) in per.items():
            if key[0] != name:
                continue
            n = sum(1 for r in allrows if any(v is not None for v in r[j0:j1 + 1]))
            tot[(name, key[1])] = tot.get((name, key[1]), 0) + n
    wb.close()
    for name, p in rows:
        if name == "Fig. 3" and p["panel"] == "A":
            check("Contents", "toc", "Fig. 3A listed as a schematic with 0 rows", p["rows"] == 0)
            continue
        got = tot.get((name, p["panel"]))
        check("Contents", "toc", f"{name} {p['panel']}: rows in the table of contents equal data rows in the sheet", got == p["rows"], f"{got} vs {p['rows']}")
    for name, items in SHEETS:
        if name == "Contents":
            continue
        for it in items:
            if it.kind == "new":
                check(name, it.panel, "block has an independent source table check", len(it.exp) > 0, it.title[:60])


SCAN_LEFT = None


def scan_old_counts(path):
    """Stage 3 B1: text cells of the new blocks and the Contents that still carry an old count (113, 23-gene, 136, 1,095, 906, 1,481, 3,482, 7,687, Down-31, 50 genes).
    Cells copied from the human v3 parts are not scanned; DR parts are."""
    pat = re.compile(r"Down-113|Up-23\b|\b136\b|\b113\b|\b1,095\b|\b906\b|\b1,481\b|\b3,482\b|\b7,687\b|Down-31\b|\b50 (pseudo-bulk )?genes\b|\b83,364\b")
    wb = openpyxl.load_workbook(path, read_only=True); left = []
    for name, items in SHEETS:
        ws = wb[name]; rows = list(ws.iter_rows(values_only=True))
        for it in items:
            if it.kind == "raw" and not it.part.startswith("DR:"):
                continue
            for r_, row in enumerate(rows):
                for j in range(it.col0, it.col0 + it.width):
                    v = row[j] if j < len(row) else None
                    if isinstance(v, str) and pat.search(v) and not re.fullmatch(r"R\d+_\d+", v):
                        left.append(f"{name} r{r_ + 1}c{j + 1}: {v[:90]}")
    wb.close()
    for x in left[:40]:
        print("OLD COUNT LEFT", x)
    check("workbook", "old counts", "no old count in the text of new and DR blocks", not left, f"{len(left)} cells")
    return len(left)


def build_all():
    global SHEETS
    SHEETS = []
    build_sheets()
    rows = toc_rows()
    SHEETS.insert(0, ("Contents", [contents_item(rows)]))
    return rows


def write_book(path):
    global OUT
    OUT = path
    bk = Book(path)
    for name, items in SHEETS:
        bk.write_sheet(name, items)
    bk.close()


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


# new blocks whose letter moved in revision round 5: the change is stated against the v3 panel they replace, not the v3 panel of the same letter
ROUND5_NEW_TEXT = {("Fig. 3", "B"): "new (sub-cluster UMAP, revision round 5; no v3 counterpart)",
                   ("Fig. 4", "A"): "rebuilt (cell-wise counterpart of v3 Fig. 3 panel B; built as Fig. 3B before revision round 5)",
                   ("Fig. 4", "B"): "rebuilt (cell-wise counterpart of v3 Fig. 3 panel C; built as Fig. 3C before revision round 5)",
                   ("Fig. 4", "C"): "rebuilt (cell-wise counterpart of v3 Fig. 3 panel D; built as Fig. 3D before revision round 5)",
                   ("Fig. 4", "D"): "rebuilt (cell-wise counterpart of v3 Fig. 3 panel E; built as Fig. 3E before revision round 5)",
                   ("Fig. 4", "E"): "rebuilt (cell-wise counterpart of v3 Fig. 4 panel C, the steps; built as Fig. 4B before revision round 5)",
                   ("Fig. 4", "F"): "rebuilt (cell-wise counterpart of v3 Fig. 4 panel B, the module per animal; built as Fig. 4C before revision round 5)"}


def change_text(name, items):
    v3 = json.load(open(MAN_V3))
    v3p = {sh["sheet"]: {pn["label"].upper() for pn in sh["panels"]} for sh in v3["sheets"]}
    out = {}
    for it in items:
        if it.kind == "raw":
            for bk in it.v3blocks:
                lt = raw_letter(it, bk)
                m = re.match(r"^(?:Supplementary )?Fig\. ?\d+([a-f])?", bk["title"])
                old = (m.group(1) or "").upper() if m else ""
                if it.status == "rebuilt":
                    txt = f"rebuilt from the {DR.VARIANT} mirror (DR part {it.part[3:]}, block {old or 'single'}; code of the v3 builder)"
                elif it.status == "unchanged":
                    txt = "unchanged (values identical to v3)"
                else:
                    txt = f"moved from v3 {V3_SHEET_OF[it.part]} panel {old} (values identical)"
                out.setdefault(lt, set()).add(txt)
        else:
            if (name, it.panel) in ROUND5_NEW_TEXT:
                txt = ROUND5_NEW_TEXT[(name, it.panel)]
            elif it.panel in v3p.get(name, set()):
                txt = f"rebuilt (replaces v3 panel {it.panel})"
            else:
                txt = "new (no v3 counterpart)"
            out.setdefault(it.panel, set()).add(txt)
    return {k: "; ".join(sorted(v)) for k, v in out.items()}


def main():
    if len(sys.argv) >= 3 and sys.argv[1] == "--write-only":
        build_all(); write_book(sys.argv[2]); print(sha(sys.argv[2])); return 0
    os.makedirs(OUTDIR, exist_ok=True)
    rows = build_all()
    check_toc_against_plan(rows)
    accounting()
    write_book(OUT)
    global SCAN_LEFT
    SCAN_LEFT = scan_old_counts(OUT)
    readback(SHEETS)
    toc_check_written(rows)
    # contents sheet round trip is covered by readback (title, headers, columns)
    h1 = sha(OUT)
    import subprocess
    alt = OUT + ".rerun"
    r = subprocess.run([sys.executable, __file__, "--write-only", alt], capture_output=True, text=True, env=dict(os.environ, DR_VARIANT=DR.VARIANT))
    h2 = r.stdout.strip().splitlines()[-1] if r.stdout.strip() else ""
    os.remove(alt) if os.path.exists(alt) else None
    check("workbook", "determinism", "a second build writes an identical file (sha256)", h1 == h2, f"{h1} vs {h2} {r.stderr[-300:]}")
    # manifest
    mans, missing = sheet_manifest(SHEETS, None)
    per_sheet = {n: {"checks": v[0], "failures": v[1]} for n, v in CHK["sheets"].items()}
    manifest = {"title": "Source Data, trial version 4 (cell-wise main analysis, animal-level support)",
                "file": OUT, "sha256": h1, "sheets": mans,
                "dry_run_SCZ": F2_DRY(), "dry_run_note": ("DRY RUN: Supplementary Fig. 15B, 15D and 15E use the multi-ancestry schizophrenia file; not for submission" if F2_DRY() else ""),
                "checks": {"total": CHK["n"], "failures": CHK["fail"], "per_sheet": per_sheet, "failure_list": CHK["failures"],
                           "columns_without_v3_definition": missing}}
    with open(MAN_OUT, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=1, ensure_ascii=False)
    write_report(rows, h1, missing)
    print(f"checks {CHK['n']} failures {CHK['fail']} sha {h1}")
    return 1 if CHK["fail"] else 0


def write_report(rows, h1, missing):
    chg = {name: change_text(name, items) for name, items in SHEETS if name != "Contents"}
    L_ = []
    L_.append(f"# Source Data, trial version 4: build report (stage 3 B1, {DR.VARIANT} mirror of the doublet rerun)\n")
    L_.append(f"Built by the copy `Analysis/2026-10-20_doublet_reanalysis/rerun/scripts/source_data/build_source_data_v4.py --mirror {DR.VARIANT}` (edits in SD_EDITS.tsv). Mouse blocks read the mirror; the v3 mouse blocks are rebuilt from the mirror in the DR parts (candidate/source_data_v4/parts_DR/, build_parts_dr.py). Counts: cell-wise {NCW} ({ND}/{NU}), pseudo-bulk {NPB} ({NPBD}/{NPBU}), PN_L6_Htr2c {N_PN:,} nuclei, universe {N_UNIV:,}. Old counts left in the text of the workbook: {SCAN_LEFT}.\n")
    L_.append(f"File: `candidate/source_data_v4/Source_Data.xlsx` (sha256 `{h1}`, {os.path.getsize(OUT):,} bytes). Build script: `v4/build_source_data_v4.py` (python3.13, deterministic; a second build gives the same sha256). Manifest: `v4/source_data_manifest_v4.json`.\n")
    L_.append(f"Sheets: {len(SHEETS)} (a Contents sheet followed by 7 main-figure and {sum(1 for n, _ in SHEETS if n.startswith('Supplementary'))} supplementary-figure sheets). Value checks: {CHK['n']}; failures: {CHK['fail']}.\n")
    L_.append("Checks are counted per panel. A check is a comparison of a written cell range or value with a fresh read of the primary table (new blocks), with the v3 workbook (copied blocks), or with a number recomputed from the table (tests, counts, sets).\n")
    L_.append("| Sheet | Panel | Rows | Checks | Change from v3 |\n|---|---|---:|---:|---|")
    for name, p in rows:
        ck = CHK["blocks"].get((name, p["panel"]), [0, 0])
        if name == "Fig. 3" and p["panel"] == "A":
            ck = CHK["blocks"].get(("Contents", "toc"), [0, 0]); ckn = 1
        else:
            ckn = ck[0]
        c = chg[name].get(p["panel"], "unchanged (schematic, no data block)" if (name == "Fig. 3" and p["panel"] == "A") else "")
        L_.append(f"| {name} | {p['panel'] or 'single panel'} | {p['rows']:,} | {ckn} | {c} |")
    ct = CHK["blocks"].get(("Contents", "toc"), [0, 0])
    L_.append(f"| Contents | table of contents | {len(rows)} | {CHK['sheets'].get('Contents', [0, 0])[0]} | new |")
    L_.append("")
    L_.append("Checks outside the panels: " + ", ".join(f"{k[1]} {v[0]}" for k, v in CHK["blocks"].items() if k[0] == "workbook") + ".\n")
    L_.append("## Notes\n")
    if F2_DRY():
        L_.insert(1, "**DRY RUN (schizophrenia from the multi-ancestry PGC3 primary file; not for submission).** Built with F2_SCZ_DRY=1: the schizophrenia blocks of Supplementary Fig. 15 (B, D, E) come from the multi-ancestry primary file. Rebuild without the variable once the European-ancestry run has finished.\n")
    L_.append("- Supplementary Fig. 15 (2026-10-06, author decisions F2 and A-a) is rebuilt from the inputs of the panel script (f2_sources.json joined to the mirror through rerun/scripts/source_data/f2_inputs_dr.py; class tests of T02): A to C scDRS for ASD, schizophrenia (PGC3, European ancestry) and bipolar disorder with the extended MHC region excluded, each followed by the class-test row; D MAGMA of the 136 genes and the two arms for the three GWAS (nine rows); E the 3,000 random-set rows and one summary row per GWAS. The v3 ASD-only blocks a and b are replaced.")
    L_.append("- Unchanged sheets (Fig. 1, 2 and Supplementary Fig. 1 to 6, panels A and B of Supplementary Fig. 8, and panels A to C of Supplementary Fig. 7; all human data) are copies of the v3 parts. Data cells are identical (compared cell by cell, type and value). Only heading rows (titles) change: panel letters are upper case, and PB is written as pseudo-bulk.")
    L_.append(f"- Stage 3 B1 ({DR.VARIANT} mirror): every mouse block that v4 copied from a v3 part (Fig. 3C, 3D, Fig. 6, Fig. 7B, 7D, Supplementary Fig. 9, 10A, 11A-C, 14A-B, 16, 18, 19A-D, 20A-C, 21) is copied from a DR part instead: candidate/source_data_v4/parts_DR/, written by rerun/scripts/source_data/build_parts_dr.py with the code of the v3 builders from the inputs of the redrawn R17 panels (report parts_DR/report_parts_DR.md). Supplementary Fig. 19E is built like Fig. 4E from G5_subcluster_steps.tsv (set {PBMOD}), as the R17 panel. Text that carried an old count is rewritten with the counts of the mirror (drlabel), and the written workbook is scanned for old counts.")
    L_.append("- Fig. 3 and 4 follow the regrouping of revision round 5 (2026-10-05/06). Fig. 3: A is the schematic of the Dmd locus and has no data block; B (sub-cluster UMAP, one row per nucleus) is new; C is the v3 block of Fig. 4a and D the v3 block of Supplementary Fig. 7d, copied with values unchanged. Fig. 4: A to D are the cell-wise blocks built as Fig. 3B to 3E before round 5, E and F the sub-cluster blocks built as Fig. 4B and 4C; values unchanged, titles retitled. Supplementary Fig. 7 holds panels A to C. swap/figure_plan.md predates round 5 and is compared through ROUND5_MAP.")
    L_.append("- Supplementary Fig. 22 (build key, R6 2026-10-13): per panel, the mouse types drawn as points, the class-level pairs of the primary Spearman test, and the two correlation rows printed in the panel (results of 2026-10-13_dp140_gradient_vs_decline in the mirror). Fig. 5A puts the class mean minus rest and the two-sided rank-sum p first (left panel) and the detection-matched shift second (right panel); Supplementary Fig. 20A keeps the DR block (it holds both) and adds a block with the p labels of the redrawn panel.")
    L_.append("- Supplementary Fig. 21 is a single panel without a printed letter (composite label style 'single panel without a letter'); the data block is listed as 'single panel' in the contents, as for Supplementary Fig. 6 and 16.")
    L_.append("- The regulon-to-target links of Fig. 7C exclude self-targets of the transcription factors; the per-regulon counts are checked against the link rows. The highlighted regulon is the one the R17 panel highlights (" + HL + ").")
    L_.append("- Cell-wise p values treat nuclei as independent. Blocks based on cell-wise tests say so in the title or in the note of the contents.")
    L_.append("- Unit and test of unchanged panels were taken from the v3 block titles and column names where they name a unit or test. Where none is named the contents read 'descriptive (no test)' or 'not applicable'; no test was invented. The unit of these panels is a keyword-based reading of the v3 titles, and the row unit column (taken from the v3 titles) is the exact statement.")
    blanks = [(n, p["panel"]) for n, p in rows if not p["stat_unit"] or not p["test"]]
    if blanks:
        L_.append(f"  Panels with an empty unit or test cell in the contents: " + ", ".join(f"{a} {b}" for a, b in blanks) + ".")
    pbl = []
    for name, items in SHEETS:
        for it in items:
            if it.kind == "raw":
                pbl += [f"{name}: {t}" for t in it.pb_left]
    L_.append(f"- Remaining PB tokens in copied headings ({len(pbl)}): " + (", ".join(sorted(set(pbl))) if pbl else "none") + ".")
    L_.append(f"- Columns copied from v3 without a definition in the v3 manifest: {missing}.")
    L_.append(f"- The v3 blocks replaced in v4: " + ", ".join(f"{a}:{b}" for a, b in sorted(REPLACED)) + ". All other v3 blocks are copied exactly once (checked).")
    if CHK["failures"]:
        L_.append("\n## Failures\n")
        L_ += [f"- {f}" for f in CHK["failures"]]
    with open(REPORT, "w", encoding="utf-8") as f:
        f.write("\n".join(L_) + "\n")


if __name__ == "__main__":
    sys.exit(main())
