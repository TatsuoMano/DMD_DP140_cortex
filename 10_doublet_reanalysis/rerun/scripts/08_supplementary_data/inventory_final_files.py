#!/usr/bin/env python3.13
"""Inventory of the final supplementary files (stage 3, task F; 2026-10-22).

    python3.13 inventory_final_files.py [folder] [out.tsv]

Default folder: Manuscript/Reviews/nc_rebuild_2026-09-28/candidate/supplementary_files_v4/
Default output: Manuscript/Reviews/nc_rebuild_2026-09-28/v4/R17_supp_files_inventory.tsv

One row per data sheet of each Supplementary_Data_<n>.xlsx (README excluded) and one row per data block of Source_Data.xlsx
(blocks sit side by side in a sheet: title in row 1, column names in row 2). Rows = filled rows below the header (first
column of the sheet or block non-empty, or any cell non-empty for a Supplementary Data sheet); columns = filled header cells.
For Source Data the 'Rows' of the Contents sheet are given next to the counted rows (the Contents lists one entry per panel,
so a panel with several blocks has its Contents value on its first block and the sum is compared). Read-only."""
import os, re, sys, csv, json
import openpyxl

RB = (os.environ["DMD_ROOT"] + "/Manuscript/Reviews/nc_rebuild_2026-09-28")
FOLDER = sys.argv[1] if len(sys.argv) > 1 else f"{RB}/candidate/supplementary_files_v4"
OUT = sys.argv[2] if len(sys.argv) > 2 else f"{RB}/v4/R17_supp_files_inventory.tsv"
NUM = json.load(open(f"{RB}/candidate/supp_data_numbering_v4.json"))["map"]
INV = {int(v): int(k) for k, v in NUM.items()}   # final -> build key

rows = []
for f in sorted(os.listdir(FOLDER), key=lambda x: (not x.startswith("Supplementary_Data_"), int(re.sub(r"\D", "", x) or 0), x)):
    m = re.match(r"Supplementary_Data_(\d+)\.xlsx$", f)
    if not m:
        continue
    wb = openpyxl.load_workbook(os.path.join(FOLDER, f), read_only=True)
    for name in wb.sheetnames:
        if name == "README":
            continue
        data = list(wb[name].iter_rows(values_only=True))
        hdr = [c for c in (data[0] if data else []) if c not in (None, "")]
        nrow = sum(1 for r in data[1:] if any(c not in (None, "") for c in r))
        rows.append(dict(file=f, final_number=int(m.group(1)), build_key=INV.get(int(m.group(1)), ""), sheet=name, block="", block_title="",
                         rows=nrow, columns=len(hdr), contents_rows=""))
    wb.close()

sd = os.path.join(FOLDER, "Source_Data.xlsx")
wb = openpyxl.load_workbook(sd, read_only=True)
contents = {}
for r in list(wb["Contents"].iter_rows(values_only=True))[2:]:
    if r and r[0]:
        contents[(str(r[0]), str(r[1]))] = r[6]
mism = []
for name in wb.sheetnames:
    if name == "Contents":
        continue
    data = [list(r) for r in wb[name].iter_rows(values_only=True)]
    if not data:
        continue
    width = max(len(r) for r in data)
    for r in data:
        r += [None] * (width - len(r))
    starts = [j for j, c in enumerate(data[0]) if c not in (None, "")]
    for i, j0 in enumerate(starts):
        j1 = starts[i + 1] if i + 1 < len(starts) else width
        hdr = [c for c in data[1][j0:j1] if c not in (None, "")] if len(data) > 1 else []
        ncol = len(hdr)
        nrow = sum(1 for r in data[2:] if any(c not in (None, "") for c in r[j0:j0 + max(ncol, 1)]))
        title = str(data[0][j0])
        mm = re.match(r"(?:Supplementary )?Fig(?:ure|\.)?\s*S?(\d+)([A-H])?", title)
        panel = mm.group(2) if mm and mm.group(2) else ""
        rows.append(dict(file="Source_Data.xlsx", final_number="", build_key="", sheet=name, block=panel, block_title=title[:160],
                         rows=nrow, columns=ncol, contents_rows=contents.get((name, panel), "")))
wb.close()
# panel sums against the Contents rows (one Contents entry per panel)
sums = {}
for r in rows:
    if r["file"] == "Source_Data.xlsx":
        sums[(r["sheet"], r["block"])] = sums.get((r["sheet"], r["block"]), 0) + r["rows"]
seen = set()
for r in rows:
    r["panel_rows_sum"] = ""
    if r["file"] == "Source_Data.xlsx":
        k = (r["sheet"], r["block"])
        if k in seen:
            r["contents_rows"] = ""
        else:
            seen.add(k); r["panel_rows_sum"] = sums[k]
            if r["contents_rows"] != "" and int(r["contents_rows"]) != sums[k]:
                mism.append((k, r["contents_rows"], sums[k]))
print("Source Data panels whose block rows do not sum to the Contents rows:", mism or "none")

with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
    w.writeheader(); w.writerows(rows)
sdn = [r for r in rows if r["file"] != "Source_Data.xlsx"]
print(f"{OUT}: {len(sdn)} Supplementary Data sheets in {len({r['file'] for r in sdn})} files, {len(rows) - len(sdn)} Source Data blocks")
