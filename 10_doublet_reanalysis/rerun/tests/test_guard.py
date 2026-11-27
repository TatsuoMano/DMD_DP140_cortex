#!/usr/bin/env python3
"""Negative tests of the drpaths guard: each case must be refused. Run: python3 rerun/tests/test_guard.py
Cases run in subprocesses (the guard cannot be removed once installed). Nothing is written by any case that passes."""
import os, sys, subprocess
RERUN = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AN = os.path.dirname(os.path.dirname(RERUN))
PRE = f"import sys; sys.path.insert(0, {os.path.join(RERUN, 'lib')!r}); import drpaths as DR; DR.install_guard()\n"
CASES = [
    ("replay", "read an original mouse-dependent file",
     f"open({AN + '/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv'!r}).read(10)"),
    ("replay", "pandas read of an original mouse-dependent file",
     f"import pandas as pd; pd.read_csv({AN + '/2026-09-29_cellwise_primary/results/server/cw_full_mdx23_vs_mdx52.csv'!r}, nrows=2)"),
    ("replay", "import an original script instead of its copy",
     f"sys.path.insert(0, {AN + '/2026-09-24_mgi_strict_orthology'!r}); import analysis_01_reference_sets"),
    ("replay", "write into an original folder",
     f"open({AN + '/2026-09-24_mgi_strict_orthology/results/_guard_test.tsv'!r}, 'w')"),
    ("replay", "write into the mirror outside a table prefix",
     f"open({RERUN + '/../rerun_replay/2026-09-27_r4_recompute/results/_guard_test_outside.tsv'!r}, 'w')"),   # wave 2 integration: gandal_rules.tsv is a table prefix since the local-rest rows
    ("replay", "mkdir in an original folder",
     f"os.makedirs({AN + '/2026-09-29_cellwise_primary/results/_guard_test_dir'!r})"),
    ("r05", "read another variant's mirror",
     f"open({RERUN + '/../rerun_replay/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv'!r}).read(10)"),
    ("r05", "mirror() of a file absent in the r05 mirror (no fallback)",
     "DR.mirror('2026-09-15_pt_ct_markers/results/marker_detection_by_celltype.csv')"),   # wave 2 integration: L03 tables are in rerun_r05 since the r05 core run (a full-tier slot is never in r05)
    ("replay", "orig() of a mouse-dependent path",
     "DR.orig('2026-09-03_full_reaudit/K_pb_modules/data/per_cell_modules_all_celltypes.csv')"),
    ("replay_e2e", "read the old-output replay mirror from the end-to-end mirror (integration 2026-10-21)",
     f"open({RERUN + '/../rerun_replay/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv'!r}).read(10)"),
    ("main", "write a file in rerun/scripts (main mirror root holds the tooling)",
     f"open({RERUN + '/scripts/_guard_test.py'!r}, 'w')"),
    ("main", "read the old receiver delta table (C1 item 6) as an original file (audit F08, 2026-10-21: M11 output prefix)",
     f"open({AN + '/2026-04-27_results_inventory/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv'!r}).read(10)"),
]
ok = 0
for var, name, code in CASES:
    r = subprocess.run([sys.executable, "-c", "import os\n" + PRE + code], env=dict(os.environ, DR_VARIANT=var, DR_NO_ACCESS_LOG="1"),
                       capture_output=True, text=True)
    refused = r.returncode != 0 and ("drpaths" in r.stderr or "drpaths" in r.stdout)
    ok += refused
    msg = (r.stderr.strip().splitlines() or [""])[-1][:150]
    print(f"{'REFUSED' if refused else 'NOT REFUSED'}  [{var}] {name}: {msg}")
# a positive control: the same open through the mirror works
r = subprocess.run([sys.executable, "-c", "import os\n" + PRE + "open(DR.mirror('2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv')).read(10)"],
                   env=dict(os.environ, DR_VARIANT="replay", DR_NO_ACCESS_LOG="1"), capture_output=True, text=True)
print(f"{'ALLOWED' if r.returncode == 0 else 'FAILED'}  [replay] positive control: read through DR.mirror")
print(f"{ok}/{len(CASES)} refused")
sys.exit(0 if ok == len(CASES) and r.returncode == 0 else 1)
