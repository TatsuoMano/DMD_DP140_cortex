#!/usr/bin/env python3
"""Smoke test of the empty-set branch (audit stage-2 core review F02, F03, F04; 2026-10-21) on synthetic server outputs only.

Input: the server smoke run of run_smoke_fixes.sh (ncnp-linux smoke_test/stage2_core_fixes/, copied with rsync to
~/Library/Caches/dr_smoke_fixes/, outside Dropbox): synthetic subsets of the frozen old object, a signature with no
DP140_loss_Up call (CW_Up empty) and a DESeq2 table with no PB_Up gene (PB_Up empty), through the server L00, L06 and L07
(main branch). No new data is read or created.

Builds rerun_smoke/ (variant "smoke") with these files placed as M00 would place them, then:
  F02  G3a (M02a): CW_Up is recorded "not scorable: empty set" in G3a_set_status.tsv and left out of the tests; CW_Down,
       PB_Down and the three frozen _old sets are tested (finite values, 4/4/4 animals)
  F02  C1 item 4 on the same per-nucleus table: judged on the frozen CW_Down113_old; the reference column CW_Down is used
  F03  M06u, M07a, M07b (analysis_01, which executes the definition block of the enrichment family): the definition block
       checks its query sets against the L06 files of the mirror (passes with the empty CW_Up and PB_Up); mouse_query_sets()
       returns the L06 sets under names without counts (CW_Up and PB_Up empty)
  F04  G3a reproduction check: (a) pn_per_animal_modules.csv absent -> "reference table not built yet", run continues;
       (b) present with the old set names -> stops with "schema mismatch"; (c) present with the tested sets and columns ->
       every tested set compared
Usage: python3 rerun/tests/smoke_empty_set.py   (rerun_smoke/ is rebuilt from scratch and removed at the end)
"""
import os, sys, shutil, hashlib, subprocess, json
import numpy as np, pandas as pd

RERUN = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DR_DIR = os.path.dirname(RERUN)
SRC = os.path.expanduser("~/Library/Caches/dr_smoke_fixes")
DST = os.path.join(DR_DIR, "rerun_smoke")
K = "2026-09-03_full_reaudit/K_pb_modules"
LA = "2026-09-29_cellwise_primary/results/LA"
F3 = "2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"
PB = "2026-06-12_server_analysis/results"
ok_all = True


def chk(name, cond, detail=""):
    global ok_all
    ok_all &= bool(cond)
    print(f"{'PASS' if cond else 'FAIL'}  {name}{': ' + str(detail) if detail else ''}", flush=True)


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def build():
    if os.path.exists(DST):
        shutil.rmtree(DST)
    place = {f"{SRC}/inputs/L02w/F3_dr_DP140_effect.csv": F3,
             f"{SRC}/inputs/L02w/signature_summary.json": os.path.dirname(F3) + "/signature_summary.json",
             f"{SRC}/main/L00/dr_manifest.json": "dr_manifest.json",
             f"{SRC}/main/L06/L06_set_sizes.tsv": f"{K}/L06_set_sizes.tsv",
             f"{SRC}/main/L07/L07_set_status.tsv": f"{K}/data/L07_set_status.tsv"}
    for k in ("mdx23_vs_mdx52", "mdx52_vs_WT", "mdx23_vs_WT"):
        place[f"{SRC}/inputs/L03/01_DESeq2_PB_{k}.csv"] = f"{PB}/01_DESeq2_PB_{k}.csv"
    for f in os.listdir(f"{SRC}/main/L06/genesets"):
        place[f"{SRC}/main/L06/genesets/{f}"] = f"{K}/genesets/{f}"
    for f in ("per_cell_modules_all_celltypes.csv", "per_animal_celltype_modules.csv", "PN_L6_Htr2c_subclusters_markers_modules.csv"):
        place[f"{SRC}/main/L07/{f}"] = f"{K}/data/{f}"
    with_led = []
    for src, rel in place.items():
        d = os.path.join(DST, rel); os.makedirs(os.path.dirname(d), exist_ok=True); shutil.copyfile(src, d); with_led.append(rel)
    with open(os.path.join(DST, "M00_manifest.tsv"), "w") as fh:
        fh.write("mirror_rel\tsource\tsha256\tbytes\tplaced_at\n")
        for rel in with_led:
            fh.write(f"{rel}\tsmoke-build (server smoke_test/stage2_core_fixes)\t{sha(os.path.join(DST, rel))}\t{os.path.getsize(os.path.join(DST, rel))}\t-\n")


def run_local(steps, redo=False):
    r = subprocess.run([sys.executable, os.path.join(RERUN, "run_local.py"), "--variant", "smoke", "--steps", steps] + (["--redo"] if redo else []),
                       capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def log(step):
    return open(os.path.join(DST, "_run_logs", f"{step}.log")).read()


def main():
    if not os.path.isdir(SRC):
        raise SystemExit(f"{SRC} missing: rsync ncnp-linux:.../smoke_test/stage2_core_fixes/ there first")
    build()
    sz = pd.read_csv(os.path.join(DST, K, "L06_set_sizes.tsv"), sep="\t")
    chk("input: L06 marks CW_Up and PB_Up empty", set(sz.set[sz.n_genes == 0]) == {"CW_Up", "PB_Up"})

    # F02 + F04(a): G3a with the reference table absent
    rc, out = run_local("M02a")
    chk("F02 G3a runs with an empty new set (exit 0)", rc == 0, out.strip().splitlines()[-1] if rc else "")
    if rc == 0:
        st = pd.read_csv(os.path.join(DST, LA, "G3a_set_status.tsv"), sep="\t").set_index("set")
        chk("F02 G3a_set_status: CW_Up not scorable (empty set), the five others tested",
            st.loc["CW_Up", "status"] == "not scorable: empty set" and (st.drop("CW_Up").status == "tested").all() and len(st) == 6,
            "; ".join(f"{k}={v}" for k, v in st.status.items()))
        sm = pd.read_csv(os.path.join(DST, LA, "G3a_pn_per_animal_summary.tsv"), sep="\t")
        chk("F02 G3a summary: tested sets only, frozen _old sets kept, all finite",
            list(sm.set) == ["CW_Down", "PB_Down", "CW_Down113_old", "CW_Up23_old", "PB_Down31_old"]
            and np.isfinite(sm.drop(columns=["set", "n_animals_per_group"]).to_numpy(float)).all(), ",".join(sm.set))
        vals = pd.read_csv(os.path.join(DST, LA, "G3a_pn_per_animal_values.tsv"), sep="\t")
        chk("F02 G3a values: 12 animals per tested set, CW_Up absent", "CW_Up" not in set(vals.set) and (vals.groupby("set").size() == 12).all())
        lg = log("M02a")
        chk("F02 G3a log names the empty set", "CW_Up: not scorable: empty set" in lg)
        chk("F04(a) absent reference table reported as not built yet", "reference table not built yet" in lg)

    # F04(b): reference table with the old set names -> schema mismatch
    old_ref = pd.DataFrame(dict(set=["CW_Down113", "CW_Up23", "PB_Down31"], mdx23=1.0, mdx52=1.0, step140=0.0,
                                welch_p_23_vs_52=1.0, exact_p_23_vs_52=1.0, kruskal_p=1.0))
    old_ref.to_csv(os.path.join(DST, K, "pn_per_animal_modules.csv"), index=False)
    rc, out = run_local("M02a", redo=True)
    chk("F04(b) reference table with other set names stops (schema mismatch)", rc != 0 and "schema mismatch" in log("M02a"),
        [l for l in log("M02a").splitlines() if "schema mismatch" in l][:1])

    # F04(c): reference table built from the tested sets (as the rerun M02 would write it) -> every tested set compared
    os.remove(os.path.join(DST, K, "pn_per_animal_modules.csv"))
    rc, out = run_local("M02a", redo=True)
    sm = pd.read_csv(os.path.join(DST, LA, "G3a_pn_per_animal_summary.tsv"), sep="\t")
    ref = sm.rename(columns={"mdx23_mean": "mdx23", "mdx52_mean": "mdx52", "step140_mdx23_minus_mdx52": "step140",
                             "exact_perm_p_23_vs_52": "exact_p_23_vs_52"})[["set", "mdx23", "mdx52", "step140", "welch_p_23_vs_52",
                                                                         "exact_p_23_vs_52", "kruskal_p"]]
    ref.to_csv(os.path.join(DST, K, "pn_per_animal_modules.csv"), index=False)
    rc, out = run_local("M02a", redo=True)
    lg = log("M02a")
    line = [l for l in lg.splitlines() if "reproduction of K_pb_modules/pn_per_animal_modules.csv" in l]
    chk("F04(c) reference table with the tested sets: every tested set compared", rc == 0 and line and all(s in line[0] for s in sm.set), line[:1])
    os.remove(os.path.join(DST, K, "pn_per_animal_modules.csv"))

    # F03: M06u, M07a, M07b (definition block check) and mouse_query_sets()
    rc, out = run_local("M06u,M07a,M07b")
    chk("F03 M06u, M07a, M07b run on the empty-set mirror (definition block query sets equal the L06 sets)", rc == 0,
        out.strip().splitlines()[-1] if rc else "")
    code = ("import sys; sys.path.insert(0, %r); import analysis_01_reference_sets as A; q = A.mouse_query_sets(); "
            "import json; print('Q=' + json.dumps({k: len(v) for k, v in q.items()}))"
            % os.path.join(RERUN, "scripts/06_gene_sets_genetics/mgi_strict_orthology"))
    r = subprocess.run([sys.executable, "-c", code], env=dict(os.environ, DR_VARIANT="smoke"), capture_output=True, text=True, cwd=DST)
    q = json.loads([l for l in r.stdout.splitlines() if l.startswith("Q=")][0][2:]) if r.returncode == 0 else {}
    n = lambda k: int(sz.set_index("set").loc[k, "n_genes"])
    chk("F03 mouse_query_sets(): L06 sets under names without counts, CW_Up and PB_Up empty",
        r.returncode == 0 and set(q) == {"CW", "CW_Down", "CW_Up", "PB", "PB_Down", "PB_Up"} and q["CW_Up"] == 0 and q["PB_Up"] == 0
        and q["CW_Down"] == n("CW_Down") and q["PB_Down"] == n("PB_Down"), json.dumps(q) if q else r.stderr.strip()[-300:])

    # F02/F07: C1 item 4 on the empty-set per-nucleus table (judged on the frozen set; the reference column is there)
    c1 = os.path.join(DR_DIR, "c1_comparison")
    tab = os.path.join(os.path.expanduser("~/Library/Caches/dr_smoke_fixes"), "c1_item4_inputs.tsv")
    rows = [l for l in open(os.path.join(c1, "inputs_old_vs_old.tsv")) if l.startswith("key") or "\told\t" in l]
    rows += [f"module_cells\tnew\t{os.path.join(DST, K, 'data/per_cell_modules_all_celltypes.csv')}\t\tscore_col=CW_Down113_old;celltype_col=celltype42;ref_score_col=CW_Up\tsmoke\n",
             f"down113_set\tnew\t{os.path.join(DST, K, 'genesets/CW_Down113_old.txt')}\t\t\tsmoke\n"]
    open(tab, "w").write("".join(rows))
    outd = os.path.join(os.path.expanduser("~/Library/Caches/dr_smoke_fixes"), "c1_item4_out")
    shutil.rmtree(outd, ignore_errors=True)
    r = subprocess.run([sys.executable, os.path.join(c1, "c1_compare.py"), "--inputs", tab, "--out", outd, "--label", "smoke_empty_set"],
                       capture_output=True, text=True)
    it4 = next(i for i in json.load(open(os.path.join(outd, "c1_result.json")))["items"] if i["item"] == 4) if r.returncode == 0 else {}
    chk("F02/F07 C1 item 4 judged on CW_Down113_old with the empty CW_Up as reference column (no reference evaluation)",
        r.returncode == 0 and it4.get("verdict") in ("PASS", "FAIL") and "not finite" in str(it4["reference"].get("new_signature_score", {}).get("status", "")),
        f"verdict {it4.get('verdict')}, p {it4.get('value')}; values are synthetic" if it4 else r.stderr.strip()[-300:])

    shutil.rmtree(DST)
    print("SMOKE EMPTY-SET " + ("PASS" if ok_all else "FAIL") + " (rerun_smoke/ removed)")
    sys.exit(0 if ok_all else 1)


if __name__ == "__main__":
    main()
