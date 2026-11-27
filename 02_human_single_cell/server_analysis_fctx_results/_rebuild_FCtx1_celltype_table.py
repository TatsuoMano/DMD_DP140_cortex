#!/usr/bin/env python3
"""Rebuild the FCtx1 per-cell-type isoform table under the frozen data contract.

`01_FCtx1_HTR2C_DP140_celltype.csv` was derived from `09_FCtx1_meta_full.csv`, whose isoform
flags carry five calls the per-isoform barcode lists do not (one DP140, four Dp71). Those five
were tested directly against their per-cell coverage tracks and all have zero coverage in the
diagnostic window, so the barcode lists are authoritative (Manuscript/Doc/DATA_CONTRACT.md, C1).

This writes `01_FCtx1_HTR2C_DP140_celltype_frozen.csv`, identical in shape, with isoform
membership taken from the barcode lists and cell-type annotation from the metadata table.
The DP140 total moves from 192 to 191 and Dp71 from 68 to 64; the single affected DP140 cell is
an HTR2C-negative Ex_Neuron_L4, so only the L4 rate changes among the excitatory layers.
"""
import os  # code release: paths read from the environment (EDITS.md)
import csv, collections

ROOT = (os.environ["DMD_ROOT"])
META = f"{ROOT}/Analysis/2026-06-12_server_analysis/fctx_results/09_FCtx1_meta_full.csv"
BCD = f"{ROOT}/Analysis/2026-04-27_results_inventory/human_FCtx_longread"
OUT = f"{ROOT}/Analysis/2026-06-12_server_analysis/fctx_results/01_FCtx1_HTR2C_DP140_celltype_frozen.csv"

rows = list(csv.DictReader(open(META)))
for r in rows:
    r["bc"] = r[""].split("-")[0]

lists = {lab: {l.strip() for l in open(f"{BCD}/{fn}.txt") if l.strip()}
         for lab, fn in [("DMD", "barcodes_DMD_FCtx1"), ("DP427", "barcodes_Dp427_FCtx1"),
                         ("DP140", "barcodes_Dp140_FCtx1"), ("Dp71", "barcodes_Dp70_FCtx1")]}
T = lambda v: str(v).strip().upper() == "TRUE"

tot = collections.Counter(r["celltype"] for r in rows)
out = []
for ct in sorted(tot, key=lambda c: -tot[c]):
    cells = [r for r in rows if r["celltype"] == ct]
    n = len(cells)
    htr = [r for r in cells if T(r["HTR2C_pos"])]
    dp = [r for r in cells if r["bc"] in lists["DP140"]]
    dp_h = [r for r in dp if T(r["HTR2C_pos"])]
    rec = dict(
        celltype=ct, n_total=n,
        n_HTR2C_pos=len(htr),
        n_DP140=len(dp), n_DP140_HTR2C_pos=len(dp_h), n_DP140_HTR2C_neg=len(dp) - len(dp_h),
        pct_DP140=round(100 * len(dp) / n, 2),
        pct_HTR2C=round(100 * len(htr) / n, 2),
        n_DP427=sum(1 for r in cells if r["bc"] in lists["DP427"]),
        n_Dp71=sum(1 for r in cells if r["bc"] in lists["Dp71"]),
        n_DMD=sum(1 for r in cells if r["bc"] in lists["DMD"]),
    )
    rec["pct_DP427"] = round(100 * rec["n_DP427"] / n, 2)
    rec["pct_Dp71"] = round(100 * rec["n_Dp71"] / n, 2)
    rec["pct_DMD"] = round(100 * rec["n_DMD"] / n, 2)
    # DP140+ rate among HTR2C+ cells of this type, the quantity Figure 1D actually plots
    rec["pct_DP140_in_HTR2Cpos"] = round(100 * len(dp_h) / len(htr), 2) if htr else 0.0
    out.append(rec)

with open(OUT, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]))
    w.writeheader(); w.writerows(out)

print(f"wrote {OUT}")
for k in ["DMD", "DP427", "DP140", "Dp71"]:
    col = {"DMD": "n_DMD", "DP427": "n_DP427", "DP140": "n_DP140", "Dp71": "n_Dp71"}[k]
    print(f"  {k:<6} total {sum(r[col] for r in out):>5}  (barcode list {len(lists[k]):>5})")
print()
for ct in ["Ex_Neuron_L23", "Ex_Neuron_L4", "Ex_Neuron_L56"]:
    r = next(x for x in out if x["celltype"] == ct)
    print(f"  {ct:<16} DP140 {r['n_DP140']:>3}/{r['n_total']:<5} = {r['pct_DP140']:>5.2f}%   "
          f"DP140+ among HTR2C+ = {r['pct_DP140_in_HTR2Cpos']:>5.2f}%")
