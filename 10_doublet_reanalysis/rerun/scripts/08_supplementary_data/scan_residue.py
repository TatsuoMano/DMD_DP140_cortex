#!/usr/bin/env python3.13
"""Scan the text cells of built Supplementary Data workbooks for counts of the 2026-09 data that the rerun changed
(stage 3, B1). Prints one line per hit (file, sheet, row, column, token, context). Numeric cells are not scanned.

usage: python3.13 scan_residue.py <folder> [key ...]
A hit is not always an error (a statement about the earlier object can quote 83,364 or 3,482; "ref (23)" is a number of sites;
"the 23 lower" is the PB Down count of the rerun); each one is read and either fixed in the builder or listed in the report as intended."""
import sys, os, re, openpyxl

TOKENS = [r"(?<![\w,.\-])136(?![\d,]\d)", r"(?<![\w,.\-])113(?![\d,]\d)", r"Down-113", r"Up-23\b", r"Down-31", r"Up-19",
          r"\b3,482\b", r"\b1,095\b", r"(?<![\w,.])906(?![\d,])", r"\b1,481\b", r"\b2,001\b", r"\b7,687\b", r"\b83,364\b",
          r"\b50 genes\b", r"\bthe 50\b", r"\b31 lower\b", r"\b19 higher\b", r"\b23 higher\b", r"\b148 edges\b", r"\b2,276\b", r"\b6,702\b", r"\b9,089\b",
          r"\b4,306\b", r"\b2,358\b", r"\b13 candidates\b", r"\bthe 13\b", r"\b13 nominal\b", r"\b50 at\b", r"\b192 regulons\b(?=.*50)",
          # stage-3 audit (2026-10-22): the 2026-09 Up, PB and PB-subset counts in brackets or after "the" (no drtext rule covered "(23)")
          r"\((?:23|31|19|50)\)", r"\bthe (?:23|31|19)\b(?!,\d)", r"\b(?:23|31|19) (?:lower|higher|genes)\b"]
RX = [re.compile(t) for t in TOKENS]


def scan(folder, keys=None):
    hits = []
    for f in sorted(os.listdir(folder)):
        m = re.match(r"Supplementary_Data_(\d+)\.xlsx$", f)
        if not m or (keys and int(m.group(1)) not in keys):
            continue
        wb = openpyxl.load_workbook(os.path.join(folder, f), read_only=True)
        for ws in wb.worksheets:
            for i, row in enumerate(ws.iter_rows(values_only=True)):
                for j, v in enumerate(row):
                    if isinstance(v, str):
                        for rx in RX:
                            for mm in rx.finditer(v):
                                a = max(0, mm.start() - 50)
                                hits.append((f, ws.title, i + 1, j + 1, mm.group(0), v[a:mm.end() + 50].replace("\n", " ")))
            if ws.title not in [x.title for x in wb.worksheets]:
                pass
        wb.close()
    return hits


if __name__ == "__main__":
    folder = sys.argv[1]; keys = [int(x) for x in sys.argv[2:]] or None
    h = scan(folder, keys)
    for x in h:
        print("\t".join(str(y) for y in x))
    print(f"# {len(h)} hits", file=sys.stderr)
