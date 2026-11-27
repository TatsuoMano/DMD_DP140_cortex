#!/usr/bin/env python3
"""Smoke test of the new-data code paths on synthetic copies of the old outputs (no new data is read or created).

Builds rerun_smoke/ (variant "smoke") from the replay mirror: the module tables and gene-set files get the new naming of
RERUN_PLAN.md 3-2 (CW_Down, CW_Up, PB_Down, ... and the old sets with the suffix _old). To make column mix-ups visible, the
"new" columns are deliberately permuted: CW_Down holds the old CW_Up23 scores, CW_Up the old CW_Down113 scores, PB_Down the
old PB_Down31 scores; the _old columns hold their own old scores. The gene-set files are kept consistent with the signature
table (so check_genesets passes). pn_per_animal_modules.csv and the M04/M05 reference outputs are left out, so the
reproduction checks must report themselves as not run.

Then runs G3a (M02a), M06u, M07a and analysis_02 with its default draws (M07c) on the smoke mirror and checks:
  - G3a: CW_Down equals the old CW_Up23 row, CW_Up the old CW_Down113 row, PB_Down the old PB_Down31 row, and each *_old
    row equals its old row (every numeric column, to 1e-12); the log says the pn_per_animal reproduction was not run
  - M07c: the log says the uppercase check was not run; the A, B and C tables equal those of the replay mirror
Usage: python3 rerun/tests/smoke_new_naming.py   (rerun_smoke/ is rebuilt from scratch each time)
"""
import os, sys, shutil, hashlib, subprocess, json
import numpy as np, pandas as pd

RERUN = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DR_DIR = os.path.dirname(RERUN)
SRC = os.path.join(DR_DIR, "rerun_replay")
DST = os.path.join(DR_DIR, "rerun_smoke")
K = "2026-09-03_full_reaudit/K_pb_modules"
LA = "2026-09-29_cellwise_primary/results/LA"
MGI_RES = "2026-09-24_mgi_strict_orthology/results"
COPY = ["2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv",
        "2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_WT.csv",
        "2026-06-12_server_analysis/results/01_DESeq2_PB_mdx52_vs_WT.csv",
        "2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"]
NEW_FROM_OLD = {"CW_Down": "CW_Up23", "CW_Up": "CW_Down113", "PB_Down": "PB_Down31"}        # permuted on purpose
OLD = ["CW_Down113", "CW_Up23", "PB_Down31", "PB_step17", "PB_Up19"]
SETFILES_NEW = {"CW_Down": "CW_Down113", "CW_Up": "CW_Up23", "PB_Down": "PB_Down31", "PB_Up": "PB_Up19",
                "PB_step": "PB_step17", "PB_top12": "PB_top12_by_padj"}


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def build():
    if os.path.exists(DST):
        shutil.rmtree(DST)
    led = []
    for rel in COPY:
        d = os.path.join(DST, rel); os.makedirs(os.path.dirname(d), exist_ok=True); shutil.copyfile(os.path.join(SRC, rel), d); led.append(rel)
    os.makedirs(os.path.join(DST, K, "genesets"), exist_ok=True); os.makedirs(os.path.join(DST, K, "data"), exist_ok=True)
    for new, old in SETFILES_NEW.items():
        shutil.copyfile(os.path.join(SRC, K, "genesets", f"{old}.txt"), os.path.join(DST, K, "genesets", f"{new}.txt"))
        shutil.copyfile(os.path.join(SRC, K, "genesets", f"{old}.txt"), os.path.join(DST, K, "genesets", f"{old}_old.txt"))
        led += [f"{K}/genesets/{new}.txt", f"{K}/genesets/{old}_old.txt"]
    # L06_set_sizes.tsv as L06 writes it (audit F02, 2026-10-21): every set file with its size; none is empty here
    sz = [dict(set=n, kind=("old" if n.endswith("_old") else "new"), n_genes=len(open(os.path.join(DST, K, "genesets", f"{n}.txt")).read().split()))
          for n in list(SETFILES_NEW) + [f"{o}_old" for o in SETFILES_NEW.values()]]
    sz = pd.DataFrame(sz); sz["status"] = np.where(sz.n_genes == 0, "not scorable: empty set", "scorable")
    sz.to_csv(os.path.join(DST, K, "L06_set_sizes.tsv"), sep="\t", index=False); led.append(f"{K}/L06_set_sizes.tsv")
    for f in ["per_cell_modules_all_celltypes.csv", "per_animal_celltype_modules.csv"]:
        t = pd.read_csv(os.path.join(SRC, K, "data", f))
        for c in OLD:
            t[f"{c}_old"] = t[c]
        for new, old in NEW_FROM_OLD.items():
            t[new] = t[old]
        t = t.drop(columns=OLD)
        t.to_csv(os.path.join(DST, K, "data", f), index=False); led.append(f"{K}/data/{f}")
    m = json.load(open(os.path.join(SRC, "dr_manifest.json"))); m.update(variant="smoke", mode="smoke",
                                                                        source="tests/smoke_new_naming.py: synthetic copy of the replay mirror")
    json.dump(m, open(os.path.join(DST, "dr_manifest.json"), "w"), indent=1); led.append("dr_manifest.json")
    with open(os.path.join(DST, "M00_manifest.tsv"), "w") as fh:
        fh.write("mirror_rel\tsource\tsha256\tbytes\tplaced_at\n")
        for rel in led:
            fh.write(f"{rel}\tsmoke-build\t{sha(os.path.join(DST, rel))}\t{os.path.getsize(os.path.join(DST, rel))}\t-\n")


def run(steps):
    r = subprocess.run([sys.executable, os.path.join(RERUN, "run_local.py"), "--variant", "smoke", "--steps", steps], capture_output=True, text=True)
    print(r.stdout[-1500:], r.stderr[-1500:])
    assert r.returncode == 0, "smoke run failed"


def main():
    build()
    run("M02a,M06u,M07a,M07c")
    ok = True
    s = pd.read_csv(os.path.join(DST, LA, "G3a_pn_per_animal_summary.tsv"), sep="\t").set_index("set")
    o = pd.read_csv(os.path.join(SRC, "..", "..", LA, "G3a_pn_per_animal_summary.tsv"), sep="\t").set_index("set")
    num = [c for c in o.columns if c != "n_animals_per_group"]
    expect = {"CW_Down": "CW_Up23", "CW_Up": "CW_Down113", "PB_Down": "PB_Down31",
              "CW_Down113_old": "CW_Down113", "CW_Up23_old": "CW_Up23", "PB_Down31_old": "PB_Down31"}
    assert list(s.index) == list(expect), list(s.index)
    for new, old in expect.items():
        d = float(np.max(np.abs(s.loc[new, num].astype(float).values - o.loc[old, num].astype(float).values)))
        good = d <= 1e-12; ok &= good
        print(f"G3a {new:15s} vs old {old:11s}: max |diff| {d:.2g} {'ok' if good else 'MISMATCH'}")
    log = open(os.path.join(DST, "_run_logs", "M02a.log")).read()
    good = "reproduction check not run" in log and "reference table not built yet" in log; ok &= good
    print(f"G3a pn_per_animal reproduction reported as not run: {good}")
    log = open(os.path.join(DST, "_run_logs", "M07c.log")).read()
    good = "uppercase reproduction check NOT RUN" in log; ok &= good
    print(f"analysis_02 uppercase check reported as not run: {good}")
    for f in ["class_tests_A_matched.tsv", "class_tests_B_gsea.tsv", "class_tests_C_bin_sweep.tsv", "orthology_map.tsv"]:
        a, b = os.path.join(DST, MGI_RES, f), os.path.join(SRC, MGI_RES, f)
        if not os.path.exists(b):
            print(f"{f}: replay counterpart not yet written, skipped"); continue
        good = sha(a) == sha(b); ok &= good
        print(f"{f}: smoke == replay bytes: {good}")
    print("SMOKE PASS" if ok else "SMOKE FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
