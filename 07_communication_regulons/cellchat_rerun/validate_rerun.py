#!/usr/bin/env python3
"""Decide whether the 2026-09-07 CellChat rerun may replace the 2025-10 panels.

The 2025-10 run saved no CellChat objects, so the 20 x 20 interaction matrices
behind Figure S10 C1-C6 could not be recovered and the panels could not be
re-rendered. This script checks that rerunning the same pipeline reproduces that
run, by comparing the regenerated per-interaction communication tables against
the archived PN-restricted tables (prob and pval per source/target/interaction).

CellChat::computeCommunProb seeds its permutation test (seed.use = 1L), so an
exact match is the expected result. Anything short of an exact match on prob
means the rerun is a different run and must not be presented as the published
one; the report below says so explicitly rather than quietly passing a tolerance.
"""
import sys, os, glob
import pandas as pd, numpy as np

ARCH = (os.environ["DMD_ROOT"] + "/Analysis/2026-04-27_results_inventory/F5_CellChat")
NEW = sys.argv[1] if len(sys.argv) > 1 else "data/tables"
KEY = ["dataset", "source", "target", "interaction_name"]

new = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f"{NEW}/communication_*.csv"))],
                ignore_index=True)
print(f"rerun: {len(new):,} interactions across {new['dataset'].nunique()} datasets")

ok = True
for f in sorted(glob.glob(f"{ARCH}/Table_*_PN_receiver.csv")) + \
         sorted(glob.glob(f"{ARCH}/Table_*_PN_sender.csv")):
    old = pd.read_csv(f)
    m = old.merge(new, on=KEY, how="left", suffixes=("_old", "_new"))
    missing = m["prob_new"].isna().sum()
    both = m.dropna(subset=["prob_new"])
    dprob = (both["prob_old"] - both["prob_new"]).abs()
    dpval = (both["pval_old"] - both["pval_new"]).abs()
    exact = (dprob < 1e-12).all() and (dpval < 1e-12).all()
    ok &= exact and missing == 0
    print(f"\n{os.path.basename(f)}")
    print(f"  archived rows {len(old):,}; matched {len(both):,}; missing from rerun {missing}")
    if len(both):
        print(f"  max |dprob| {dprob.max():.3e}   max |dpval| {dpval.max():.3e}")
        print(f"  rows with |dprob| > 1e-12: {(dprob > 1e-12).sum()}")
    print(f"  EXACT: {exact}")

print("\n" + "=" * 68)
print("VERDICT:", "rerun reproduces the archived run — safe to re-render panels"
      if ok else "rerun DIFFERS from the archived run — do NOT replace the panels")
print("=" * 68)
sys.exit(0 if ok else 1)
