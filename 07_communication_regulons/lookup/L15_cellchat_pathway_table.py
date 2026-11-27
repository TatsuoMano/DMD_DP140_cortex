#!/usr/bin/env python3
"""L15 (lookup G4): recompute the CellChat pathway table onto PN_L6_Htr2c
(Supplementary Data 8 draft) from the per-interaction receiver delta table that
Figure 6A/6B are drawn from, and check it against the undocumented 2026-06-19
A6_cellchat_signed_sensitivity.csv.

Input (read only):
  Analysis/2026-04-27_results_inventory/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv
    columns ligand,receptor,source,target,pathway_name,x52_WT,x52_mdx52,x23_WT,x23_mdx23,delta52,delta23
    (delta = genotype prob - WT prob; blank when the interaction was not retained in the genotype)
  Analysis/2026-06-19_additional_9_analyses/A6_cellchat_signed_sensitivity.csv

Definitions, as in _generate_cellchat_integration.py (Figure 6B) line 75:
  jointly scored = delta52 and delta23 both numeric
  pathway mean  = mean over jointly scored interactions of the pathway
  abs contrast  = |mean delta52| - |mean delta23|  (Dp140-specificity)
  signed diff   = mean delta52 - mean delta23
Writes lookup/L15_cellchat_pathway_table.tsv and prints checks.
"""
import csv, os, math
from collections import defaultdict
R = os.path.expanduser("~/Dropbox/Research/DMD-research")
IN = f"{R}/Analysis/2026-04-27_results_inventory/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv"
A6 = f"{R}/Analysis/2026-06-19_additional_9_analyses/A6_cellchat_signed_sensitivity.csv"
OUT = f"{R}/Manuscript/Reviews/nc_rebuild_2026-09-28/lookup/L15_cellchat_pathway_table.tsv"

def num(x):
    try:
        v = float(x); return None if math.isnan(v) else v
    except (TypeError, ValueError):
        return None

rows = list(csv.DictReader(open(IN)))
print("rows", len(rows), "targets", sorted({r["target"] for r in rows}))
d52 = [r for r in rows if num(r["delta52"]) is not None]
d23 = [r for r in rows if num(r["delta23"]) is not None]
joint = [r for r in rows if num(r["delta52"]) is not None and num(r["delta23"]) is not None]
print("delta52 scored", len(d52), "lower in mdx52", sum(num(r["delta52"]) < 0 for r in d52))
print("delta23 scored", len(d23))
print("jointly scored (Figure 6A points)", len(joint))

by = defaultdict(list)
for r in joint:
    by[r["pathway_name"]].append((num(r["delta52"]), num(r["delta23"])))
tab = []
for p, v in by.items():
    m52 = sum(a for a, b in v) / len(v); m23 = sum(b for a, b in v) / len(v)
    tab.append(dict(pathway=p, n_joint=len(v), mean_d23=m23, mean_d52=m52,
                    abs_contrast=abs(m52) - abs(m23), signed_diff=m52 - m23))
tab.sort(key=lambda t: -t["abs_contrast"])
for i, t in enumerate(tab): t["rank_abs"] = i + 1
for i, t in enumerate(sorted(tab, key=lambda t: t["signed_diff"])): t["rank_signed"] = i + 1
# n of all rows / scored per genotype per pathway, for context
allp = defaultdict(lambda: [0, 0, 0])
for r in rows:
    a = allp[r["pathway_name"]]; a[0] += 1
    a[1] += num(r["delta23"]) is not None; a[2] += num(r["delta52"]) is not None
for t in tab:
    t["n_rows"], t["n_scored_mdx23"], t["n_scored_mdx52"] = allp[t["pathway"]]
cols = ["rank_abs", "rank_signed", "pathway", "n_joint", "n_scored_mdx23", "n_scored_mdx52", "n_rows",
        "mean_d23", "mean_d52", "abs_contrast", "signed_diff"]
with open(OUT, "w") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(cols)
    for t in tab:
        w.writerow([t[c] if not isinstance(t[c], float) else f"{t[c]:.6g}" for c in cols])
print(f"pathways with >=1 jointly scored interaction: {len(tab)}")
for t in tab:
    print(f"{t['rank_abs']:>3} {t['rank_signed']:>3} {t['pathway']:<10} n={t['n_joint']:<3} d23={t['mean_d23']:+.4f} d52={t['mean_d52']:+.4f} abs={t['abs_contrast']:+.4f} signed={t['signed_diff']:+.4f}")

# compare with A6
a6 = {r["pathway"]: r for r in csv.DictReader(open(A6))}
T = {t["pathway"]: t for t in tab}
print("\nA6 pathways", len(a6), "; in recompute but not A6:", sorted(set(T) - set(a6)), "; in A6 not recompute:", sorted(set(a6) - set(T)))
mx = 0
for p, r in a6.items():
    if p in T:
        for k1, k2 in (("n", "n_joint"), ("mean52", "mean_d52"), ("mean23", "mean_d23"), ("abs_spec", "abs_contrast"), ("signed_spec", "signed_diff")):
            mx = max(mx, abs(float(r[k1]) - float(T[p][k2])))
print("max |A6 - recompute| over shared pathways and columns:", mx)

# Flrt2 -> Adgrl, Tenm -> Adgrl
fl = [r for r in rows if r["ligand"] == "Flrt2" and r["receptor"].startswith("Adgrl")]
flj = [r for r in fl if r in joint]
print(f"\nFlrt2->Adgrl rows {len(fl)}, jointly scored {len(flj)}, pathway labels {sorted({r['pathway_name'] for r in fl})}")
for r in flj:
    print("   ", r["ligand"], r["receptor"], r["source"], r["delta23"][:8], r["delta52"][:8])
if flj:
    m52 = sum(num(r["delta52"]) for r in flj) / len(flj); m23 = sum(num(r["delta23"]) for r in flj) / len(flj)
    print(f"   Flrt2->Adgrl mean d52 {m52:.4f} d23 {m23:.4f} diff {m52-m23:.4f}")
te = [r for r in joint if r["ligand"].startswith("Tenm") and r["receptor"].startswith("Adgrl")]
m52 = sum(num(r["delta52"]) for r in te) / len(te); m23 = sum(num(r["delta23"]) for r in te) / len(te)
print(f"Tenm->Adgrl jointly scored {len(te)}: mean d52 {m52:.4f} d23 {m23:.4f} diff {m52-m23:.4f}")
ad = [r for r in joint if r["receptor"].startswith("Adgrl")]
print("ADGRL-pathway joint rows by ligand:", {l: sum(r['ligand'] == l for r in [x for x in joint if x['pathway_name']=='ADGRL']) for l in sorted({x['ligand'] for x in joint if x['pathway_name']=='ADGRL'})})
nx = [r for r in joint if r["pathway_name"] == "NRXN"]
print("NRXN joint", len(nx))
