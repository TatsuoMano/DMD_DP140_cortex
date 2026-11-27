#!/usr/bin/env python3
"""Smoke test of the G2 settings option (audit stage-2 core review F09, 2026-10-21) on copies of the replay mirror only.

The sensitivity variants run M07g with --settings main (run_local.step_args). This builds rerun_smoke/ (variant "smoke")
from the inputs and M07 outputs of the replay mirror (rerun_replay/; the L06 gene sets of the end-to-end mirror for the new
naming), runs analysis_G2_cellwise_class_tests.py --settings main, and checks:
  - G2_class_tests_all.tsv holds the main setting only, and its 15 rows equal the main rows of the full replay run in
    every column (same seeds [20260929, 1, contrast, class], same draws), to the last digit
  - G2_reproduction_pb.tsv (R1 against M07d, R2) equals the replay file (R1 still runs, so M07d stays in the core)
  - run_local.step_args gives --settings main to M07g for r05, r15 and noreinst only
Usage: python3 rerun/tests/smoke_g2_settings.py   (rerun_smoke/ is rebuilt from scratch and removed at the end)
"""
import os, sys, shutil, hashlib, subprocess
import pandas as pd

RERUN = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DR_DIR = os.path.dirname(RERUN)
SRC = os.path.join(DR_DIR, "rerun_replay")
E2E = os.path.join(DR_DIR, "rerun_replay_e2e")
DST = os.path.join(DR_DIR, "rerun_smoke")
LD = "2026-09-29_cellwise_primary/results/LD"
MGI_RES = "2026-09-24_mgi_strict_orthology/results"
COPY = ["2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv",
        "2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_WT.csv",
        "2026-06-12_server_analysis/results/01_DESeq2_PB_mdx52_vs_WT.csv",
        "2026-09-29_cellwise_primary/results/server/cw_full_mdx23_vs_mdx52.csv",
        "2026-09-29_cellwise_primary/results/server/cw_full_mdx23_vs_WT.csv",
        "2026-09-29_cellwise_primary/results/server/cw_full_mdx52_vs_WT.csv",
        "2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv",
        "2026-09-03_full_reaudit/B_expressed_universe/expressed_universe_baseMean5.txt",
        f"{MGI_RES}/orthology_map.tsv", f"{MGI_RES}/orthology_map_summary.json", f"{MGI_RES}/class_tests_A_matched_draws20000.tsv"]
GENESETS = ["CW_Down", "CW_Up", "PB_Down", "PB_Up"]
ok_all = True


def chk(name, cond, detail=""):
    global ok_all
    ok_all &= bool(cond)
    print(f"{'PASS' if cond else 'FAIL'}  {name}{': ' + str(detail) if detail else ''}", flush=True)


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main():
    if os.path.exists(DST):
        shutil.rmtree(DST)
    led = []
    for rel in COPY:
        d = os.path.join(DST, rel); os.makedirs(os.path.dirname(d), exist_ok=True); shutil.copyfile(os.path.join(SRC, rel), d); led.append(rel)
    for g in GENESETS:   # new naming (the definition block checks its query sets against these in a non-replay mirror)
        rel = f"2026-09-03_full_reaudit/K_pb_modules/genesets/{g}.txt"
        d = os.path.join(DST, rel); os.makedirs(os.path.dirname(d), exist_ok=True); shutil.copyfile(os.path.join(E2E, rel), d); led.append(rel)
    with open(os.path.join(DST, "M00_manifest.tsv"), "w") as fh:
        fh.write("mirror_rel\tsource\tsha256\tbytes\tplaced_at\n")
        for rel in led:
            fh.write(f"{rel}\tsmoke-build (copy of rerun_replay)\t{sha(os.path.join(DST, rel))}\t{os.path.getsize(os.path.join(DST, rel))}\t-\n")
    g2 = os.path.join(RERUN, "scripts/06_gene_sets_genetics/cellwise_primary_LD/analysis_G2_cellwise_class_tests.py")
    r = subprocess.run([sys.executable, g2, "--settings", "main"], cwd=DST, capture_output=True, text=True,
                       env=dict(os.environ, DR_VARIANT="smoke", PYTHONDONTWRITEBYTECODE="1"))
    chk("G2 --settings main runs", r.returncode == 0, (r.stdout + r.stderr).strip().splitlines()[-1] if r.returncode else "")
    chk("G2 reports the settings run", "[retarget] settings run: ['main']" in r.stdout)
    if r.returncode == 0:
        new = pd.read_csv(os.path.join(DST, LD, "G2_class_tests_all.tsv"), sep="\t")
        full = pd.read_csv(os.path.join(SRC, LD, "G2_class_tests_all.tsv"), sep="\t")
        fm = full[full.setting == "main"].reset_index(drop=True)
        chk("only the main setting written", set(new.setting) == {"main"} and len(new) == 15, f"{len(new)} rows; full run {len(full)} rows")
        same = list(new.columns) == list(fm.columns) and new.equals(fm)
        chk("main rows equal the full run's main rows in every column (seeds, draws, p, q)", same,
            f"seeds {sorted(set(new.seed))[:2]} ...")
        chk("R1/R2 reproduction table equals the replay file (R1 against M07d still runs)",
            sha(os.path.join(DST, LD, "G2_reproduction_pb.tsv")) == sha(os.path.join(SRC, LD, "G2_reproduction_pb.tsv")))
    sys.path.insert(0, RERUN)
    import run_local as R
    got = {v: R.step_args("M07g", [], v) for v in ("main", "r05", "r15", "noreinst", "replay", "replay_e2e", "smoke")}
    chk("run_local.step_args: --settings main for r05, r15, noreinst only",
        all(got[v] == ["--settings", "main"] for v in ("r05", "r15", "noreinst")) and all(got[v] == [] for v in ("main", "replay", "replay_e2e", "smoke")),
        got)
    shutil.rmtree(DST)
    print("SMOKE G2 SETTINGS " + ("PASS" if ok_all else "FAIL") + " (rerun_smoke/ removed)")
    sys.exit(0 if ok_all else 1)


if __name__ == "__main__":
    main()
