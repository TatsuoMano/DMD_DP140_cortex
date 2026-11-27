#!/usr/bin/env python3.13
"""Shared helpers of the fourth-version Supplementary Data build (2026-09-29).

Ported from v3/build_supp_data_B.py (Check, bh, write_book, readme_rows, finish) and extended with a reader
of the v3 workbooks (values, number formats, column widths) so that the files that change in v4 can be
rebuilt deterministically with xlsxwriter (openpyxl saves are not byte-deterministic).
Writes only under candidate/supplementary_data_v4/ and v4/.
"""
import sys
sys.dont_write_bytecode = True
import os, json, math, datetime, collections
import numpy as np
import pandas as pd
import xlsxwriter
import openpyxl

R = (os.environ["DMD_ROOT"])
A = f"{R}/Analysis"
NR = f"{R}/Manuscript/Reviews/nc_rebuild_2026-09-28"
AN = f"{A}/2026-09-29_cellwise_primary"
CP = f"{AN}/results"
V3DIR = f"{NR}/candidate/supplementary_data"
OUTDIR = f"{NR}/candidate/supplementary_data_v4"
V4 = f"{NR}/v4"
MANIFEST = f"{V4}/supp_data_manifest_v4.json"
os.makedirs(OUTDIR, exist_ok=True)


class Check:
    def __init__(self, name):
        self.name, self.n, self.by = name, 0, collections.Counter()
        self.failures = 0

    def eq(self, label, got, exp, tol=0.0, src="primary table"):
        """Assert agreement of a written value with its source table (or with a second primary output)."""
        if tol == 0:
            ok = bool(got == exp) or (isinstance(got, float) and isinstance(exp, float) and math.isnan(got) and math.isnan(exp))
        else:
            ok = abs(float(got) - float(exp)) <= tol
        if not ok:
            self.failures += 1
        assert ok, f"[{self.name}] {label}: got {got!r}, expected {exp!r}"
        self.n += 1; self.by[src] += 1

    def series(self, label, got, exp, tol=0.0, src="primary table"):
        """Element-wise agreement of two aligned Series/arrays (counted as one check per element)."""
        g = pd.Series(np.asarray(got, dtype=object)); e = pd.Series(np.asarray(exp, dtype=object))
        assert len(g) == len(e), f"[{self.name}] {label}: length {len(g)} vs {len(e)}"
        for i, (a, b) in enumerate(zip(g, e)):
            an = a is None or (isinstance(a, float) and math.isnan(a)); bn = b is None or (isinstance(b, float) and math.isnan(b))
            if an or bn:
                ok = an and bn
            elif tol == 0:
                ok = a == b
            else:
                ok = abs(float(a) - float(b)) <= tol
            if not ok:
                self.failures += 1
            assert ok, f"[{self.name}] {label}[{i}]: got {a!r}, expected {b!r}"
        self.n += len(g); self.by[src] += len(g)


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = np.empty(n); prev = 1.0
    for i in range(n - 1, -1, -1):
        prev = min(prev, p[o[i]] * n / (i + 1)); q[o[i]] = prev
    return q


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
        assert len(sh["name"]) <= 31, sh["name"]
        ws = wb.add_worksheet(sh["name"])
        df = sh["df"]; nf = sh.get("numfmt", {})
        cols = list(df.columns)
        for j, c in enumerate(cols):
            ws.write_string(0, j, str(c), bold)
            ws.set_column(j, j, sh.get("widths", {}).get(c, max(12, min(45, len(str(c)) * 0.6 + 6))))
        for i, row in enumerate(df.itertuples(index=False, name=None), start=1):
            for j, v in enumerate(row):
                col = cols[j]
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


def readme_rows(title, sheets, unit, tests, abbrev, notes, with_rows=False):
    """Section / Item / Text rows. with_rows=True adds the per-sheet 'Rows' section of v3 files 5 and 6."""
    rows = [("Title", "", title)]
    for sh in sheets:
        rows.append(("Sheet", sh["name"], sh["description"]))
    if with_rows:
        for sh in sheets:
            rows.append(("Rows", sh["name"], str(len(sh["df"]))))
    for sh in sheets:
        for c, d in sh["columns"]:
            rows.append(("Column", f"{sh['name']}: {c}", d))
    if isinstance(unit, dict):
        for k, v in unit.items():
            rows.append(("Independent unit", k, v))
    else:
        rows.append(("Independent unit", "", unit))
    for t in tests:
        rows.append(("Test", t[0], t[1]))
    rows.append(("Abbreviations", "", abbrev))
    for i, n in enumerate(notes, 1):
        rows.append(("Note", str(i) if not isinstance(n, tuple) else n[0], n if isinstance(n, str) else n[1]))
    return rows


MAN = {"script": None, "files": []}
ADD_PATH = f"{V4}/supp_additions_CC2.json"   # part I (2026-09-29): destinations written by the second Methods pass


def _additions():
    if not os.path.exists(ADD_PATH):
        return {}
    return json.load(open(ADD_PATH, encoding="utf8"))


def extra_readme_notes(n):
    return [x["note"] for x in _additions().get("readme_notes", []) if int(x["key"]) == int(n)]


def extra_parameter_rows():
    return [{k: v for k, v in r.items() if not k.startswith("methods_")} for r in _additions().get("parameters_rows", [])]



def finish(n, title, sheets, unit, tests, abbrev, notes, ck, points, extra=None, with_rows=False):
    assert points, f"description_points missing for Supplementary Data {n}"
    for sh in sheets:
        assert list(sh["df"].columns) == [c for c, _ in sh["columns"]], (sh["name"], list(sh["df"].columns))
        assert sh["sources"], f"sheet {sh['name']} has no sources"
    add = extra_readme_notes(n)
    if add:
        notes = list(notes) + add
    path = f"{OUTDIR}/Supplementary_Data_{n}.xlsx"
    write_book(path, title, readme_rows(title, sheets, unit, tests, abbrev, notes, with_rows), sheets)
    unit_default = unit if isinstance(unit, str) else "; ".join(f"{k}: {v}" for k, v in unit.items())
    ent = dict(
        key=n, file=path, title=title, status="rebuilt in v4",
        sheets=[dict(name=sh["name"], description=sh["description"], n_rows=int(len(sh["df"])),
                     columns=[dict(name=c, definition=d) for c, d in sh["columns"]],
                     unit=sh.get("unit", unit_default), tests=sh.get("tests", [t[0] for t in tests]),
                     sources=sh["sources"], notes=sh.get("notes", [])) for sh in sheets],
        description_points=points, readme_notes=[x if isinstance(x, str) else x[1] for x in notes],
        asserts=ck.n, asserts_by_source=dict(ck.by), check_failures=ck.failures, **(extra or {}))
    if add:
        ent["v4_cc2_readme_notes"] = add
    MAN["files"].append(ent)
    print(f"Supplementary_Data_{n}.xlsx: {len(sheets)} data sheets, {ck.n} checks")
    return ent


# ---------------------------------------------------------------------------------------------
# v3 workbooks
# ---------------------------------------------------------------------------------------------
def read_v3(n):
    """Read a v3 workbook: {'title', 'readme': [(section,item,text)], 'sheets': {name: dict(df, numfmt, widths)}}."""
    wb = openpyxl.load_workbook(f"{V3DIR}/Supplementary_Data_{n}.xlsx")
    readme = [tuple("" if x is None else str(x) for x in r) for r in wb["README"].iter_rows(min_row=2, values_only=True)]
    out = {}
    for name in wb.sheetnames[1:]:
        ws = wb[name]
        rows = list(ws.iter_rows(values_only=True))
        hdr = [str(h) for h in rows[0]]
        df = pd.DataFrame(rows[1:], columns=hdr, dtype=object)
        nf = {}
        if ws.max_row >= 2:
            for j, c in enumerate(ws[2]):
                nf[hdr[j]] = c.number_format
        widths = {}
        for d in ws.column_dimensions.values():
            if d.min and d.max and d.width:
                for j in range(d.min, d.max + 1):
                    if j <= len(hdr):
                        widths[hdr[j - 1]] = d.width
        out[name] = dict(df=df, numfmt=nf, widths=widths)
    title = [r for r in readme if r[0] == "Title"][0][2]
    return dict(title=title, readme=readme, sheets=out)


def v3_manifest_entry(n):
    for fn in ("supp_data_manifest_A.json", "supp_data_manifest_B.json"):
        M = json.load(open(f"{NR}/v3/{fn}"))
        for e in M["files"]:
            if e["file"].endswith(f"Supplementary_Data_{n}.xlsx"):
                return e
    raise KeyError(n)


def yn(x):
    return "Yes" if bool(x) else "No"
