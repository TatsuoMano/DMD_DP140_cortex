#!/usr/bin/env python3
"""Class-level scDRS test: do excitatory projection neurons rank above the rest?

Review comment [27]. The manuscript reported per-cell-type Monte Carlo p values
and noted that no aggregate class test had been run. The claim the analysis
actually supports is about a class, not about one cell type, and at the class
level the 20 per-type statistics answer it directly.

The test is fixed here before it is applied to any new condition: a one-sided
Mann-Whitney rank test of the scDRS association statistic, the six PN_* cortical
excitatory projection-neuron types against the other fourteen, on both the Monte
Carlo z and the mean normalized score. One-sided because the direction is the
prior claim. Run on every condition of the sweep, reported for all of them.

Usage: analysis_class_level_test.py <group-table> [<group-table> ...]
Group tables are scDRS `ASD.scdrs_group.cell_type` files or the CSV summary.
"""
import csv, os, sys
from scipy.stats import mannwhitneyu

def load(path):
    with open(path) as fh:
        head = fh.readline()
    delim = "," if head.count(",") > head.count("\t") else "\t"
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter=delim))
    # scDRS writes the cell type in an unnamed first column
    key = next(k for k in rows[0] if k in ("cell_type", "", "group", None))
    return {(r[key] or "").strip(): r for r in rows if (r[key] or "").strip()}

def test(rows, col):
    pn = [float(r[col]) for ct, r in rows.items() if ct.startswith("PN_")]
    ot = [float(r[col]) for ct, r in rows.items() if not ct.startswith("PN_")]
    u, p = mannwhitneyu(pn, ot, alternative="greater")
    return len(pn), len(ot), sum(pn) / len(pn), sum(ot) / len(ot), u, len(pn) * len(ot), p

for path in sys.argv[1:]:
    rows = load(path)
    print(f"== {os.path.basename(path)}  ({len(rows)} cell types)")
    for col in ("assoc_mcz", "mean_norm_score"):
        if col not in next(iter(rows.values())):
            continue
        n1, n2, m1, m2, u, umax, p = test(rows, col)
        print(f"   {col:16} PN(n={n1}) {m1:+.3f}  others(n={n2}) {m2:+.3f}"
              f"   U={u:.0f}/{umax}  one-sided p={p:.2g}")
    ht = rows.get("PN_L6_Htr2c")
    if ht and "assoc_mcp" in ht:
        ranked = sorted(rows.items(), key=lambda kv: -float(kv[1]["assoc_mcz"]))
        rank = [ct for ct, _ in ranked].index("PN_L6_Htr2c") + 1
        print(f"   PN_L6_Htr2c      rank {rank}/{len(rows)}  MC z={float(ht['assoc_mcz']):.2f}"
              f"  MC p={float(ht['assoc_mcp']):.4f}")
