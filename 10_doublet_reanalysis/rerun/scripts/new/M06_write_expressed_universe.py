#!/usr/bin/env python3
"""M06 (RERUN_PLAN.md 5-3; code release GAPS 16): writer of the expressed universe of the class tests.

Definition (the one asserted by analysis_00_orthology_map.py and used by every class test): genes of the per-animal
pseudo-bulk DESeq2 table mdx23 vs mdx52 (PN_L6_Htr2c, L03) with baseMean >= 5, uppercased, unique, sorted, one per line,
newline-terminated. Writes 2026-09-03_full_reaudit/B_expressed_universe/expressed_universe_baseMean5.txt into the mirror
of $DR_VARIANT. The 2026-09-03 file had no saved writer; the replay must reproduce its 7,687 lines byte for byte.
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import pandas as pd

pb = pd.read_csv(DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"))
expr = pb.loc[pd.to_numeric(pb.baseMean, errors="coerce") >= 5, "gene"].drop_duplicates()
genes = sorted(set(expr.str.upper()))
assert len(genes) == len(expr), "two expressed genes differ only in case"
out = DR.out("2026-09-03_full_reaudit/B_expressed_universe")
with open(f"{out}/expressed_universe_baseMean5.txt", "w") as fh:
    fh.write("\n".join(genes) + "\n")
print(f"{DR.VARIANT}: {len(genes)} expressed genes (baseMean >= 5) written to {out}/expressed_universe_baseMean5.txt")
