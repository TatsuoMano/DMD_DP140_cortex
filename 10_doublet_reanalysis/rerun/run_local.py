#!/usr/bin/env python3
"""run_local.py: run the retargeted local steps of the rerun core on the mirror of a variant (RERUN_PLAN.md 5-3, 7).

Steps (order = dependencies; each runs one retargeted copy under rerun/scripts/ with DR_VARIANT set):
  M06u  new/M06_write_expressed_universe.py                         expressed universe (baseMean >= 5)
  M07a  mgi_strict_orthology/analysis_00_orthology_map.py            orthology map of the variant's DESeq2 gene list
  M07b  mgi_strict_orthology/analysis_01_reference_sets.py           reference-set sizes (summary)
  M07c  mgi_strict_orthology/analysis_02_class_tests.py              animal-level class tests, default draws (A 1,000, B 2,000, C 10,000)
  M07d  analysis_02 --draws 20000 --draws-b 20000                    animal-level class tests, 20,000 draws (input of G2 R1 and bh5)
  M07e  analysis_02 --sweep-draws 100000                              bin sweep, 100,000 draws (input of bh5)
  M07f  r4_recompute/analysis_bh_five_classes.py                     BH over five classes (Supplementary Table 2 q columns)
  M07g  cellwise_primary_LD/analysis_G2_cellwise_class_tests.py      cell-wise class tests, main and ten sensitivity settings (C1 item 5)
  M02a  cellwise_primary_LA/analysis_G3a_pn_per_animal.py            PN_L6_Htr2c per-animal module tests (C1 item 4)
  M11   new/M11_receiver_delta.py                                    PN_L6_Htr2c receiver delta table from the L10 CellChat tables
                                                                     (C1 item 6; Figure 6a-c) and the pathway table (wave 2)
  M12a  cellwise_primary_LC/analysis_lc_regulon_cellwise.py          cell-wise regulon tests G11a from the L11 tables (C1 item 7
                                                                     reference); run with python3.13 (statsmodels 0.14.6, as on
                                                                     2026-09-29: with statsmodels 0.15 only the lmm_warnings
                                                                     labels differ) (wave 2)
  M12b-M12e2 (stage 3, rerun/w2_local_rest/spec.py, review record stage3_regulon_followups): regulon target overlap
                                                                     G11b, pre-specified 13-factor test, depth as covariate,
                                                                     mouse C2 permutation table, MGI cross-species comparison
  M12t  new/M12t_lmm_seed_sweep.py (stage 3, review record stage3_lmm_seeds): M12a unchanged on each of the ten AUCell
                                                                     seeds of L11s (main mirror only; tier tag main_only, so it
                                                                     runs only when named: --variant main --steps M12t)
Tiers: core = M06u M07a M07b M07d M07g M02a (the sensitivity variants r05, r15, noreinst: RERUN_PLAN 7 "M02 G3a and the
cell-wise main class test of M07"); full = all nine and M11, M12a (main and replay).
Sensitivity variants (audit stage-2 core review F09, 2026-10-21): M07g runs with --settings main, i.e. the cell-wise main
setting only, with the seed and draw rule it has in the full run (its index in the settings list); the R1 check against
M07d still runs, so M07d stays in the core. main, replay, replay_e2e and smoke run all eleven settings as before.

Sensitivity variants (audit wave-2 review F01, 2026-10-21): r05, r15 and noreinst run the core tier only. A selection with any
step outside the core (--tier full, or --steps naming one) is refused as a whole before any folder, log or ledger row is
created (addendum 1 A6 D-e; heavier analyses for a sensitivity variant need their own decision and a change of CORE_ONLY).

Analysis status apart from execution (audit recheck R04, 2026-10-22): a step can exit 0 and write that an item was "not
computed" (rerun/lib/drstatus.py; declared items and later-wave analyses in w2_local_rest/spec.py). After the steps of a call
run, run_local.py prints the execution result and, on separate lines, the analysis status of those steps (ANALYSIS STATUS:
not_computed, undeclared, not_registered), and appends the items to <mirror>/_run_logs/run_local_not_computed.tsv (step,
variant, end, output, sha256 of the output, where, value, declared). --status runs nothing and prints, for the tier, the last
run of every step and the analysis status of their current outputs (read only).

A step whose outputs already exist in the mirror is refused unless --redo, which moves them to
<mirror>/_run_logs/_superseded/<time>/ first. Logs: <mirror>/_run_logs/<step>.log and run_local_steps.tsv (start, end,
seconds, exit code, sha256 of each output). Usage:
  python3 rerun/run_local.py --variant replay --tier full
  python3 rerun/run_local.py --variant replay --steps M07g --redo
  python3 rerun/run_local.py --variant main --tier full --status
"""
import os, sys, time, json, shutil, hashlib, argparse, subprocess

RERUN = os.path.dirname(os.path.abspath(__file__))
S = os.path.join(RERUN, "scripts")
MGI = "06_gene_sets_genetics/mgi_strict_orthology"
MGI_RES = "2026-09-24_mgi_strict_orthology/results"
STEPS = [  # id, script, args, outputs (relative to the mirror), tiers
    ("M06u", "new/M06_write_expressed_universe.py", [],
     ["2026-09-03_full_reaudit/B_expressed_universe/expressed_universe_baseMean5.txt"], {"core", "full"}),
    ("M07a", f"{MGI}/analysis_00_orthology_map.py", [],
     [f"{MGI_RES}/orthology_map.tsv", f"{MGI_RES}/orthology_map_summary.json"], {"core", "full"}),
    ("M07b", f"{MGI}/analysis_01_reference_sets.py", [], [f"{MGI_RES}/reference_sets_summary.tsv"], {"core", "full"}),
    ("M07c", f"{MGI}/analysis_02_class_tests.py", [],
     [f"{MGI_RES}/class_tests_A_matched.tsv", f"{MGI_RES}/class_tests_B_gsea.tsv", f"{MGI_RES}/class_tests_C_bin_sweep.tsv",
      f"{MGI_RES}/stats_class_tests.tsv"], {"full"}),
    ("M07d", f"{MGI}/analysis_02_class_tests.py", ["--draws", "20000", "--draws-b", "20000"],
     [f"{MGI_RES}/class_tests_A_matched_draws20000.tsv", f"{MGI_RES}/class_tests_B_gsea_draws20000.tsv",
      f"{MGI_RES}/stats_class_tests_draws20000.tsv"], {"core", "full"}),
    ("M07e", f"{MGI}/analysis_02_class_tests.py", ["--sweep-draws", "100000"],
     [f"{MGI_RES}/class_tests_C_bin_sweep_sweep100000.tsv", f"{MGI_RES}/stats_class_tests_sweep100000.tsv"], {"full"}),
    ("M07f", "06_gene_sets_genetics/r4_recompute/analysis_bh_five_classes.py", [],
     ["2026-09-27_r4_recompute/results/bh5_main.tsv", "2026-09-27_r4_recompute/results/bh5_sweep.tsv"], {"full"}),
    ("M07g", "06_gene_sets_genetics/cellwise_primary_LD/analysis_G2_cellwise_class_tests.py", [],
     ["2026-09-29_cellwise_primary/results/LD/G2_reproduction_pb.tsv", "2026-09-29_cellwise_primary/results/LD/G2_class_tests_all.tsv",
      "2026-09-29_cellwise_primary/results/LD/G2_class_tests_main_summary.tsv"], {"core", "full"}),
    ("M02a", "05_mouse_differential/cellwise_primary_LA/analysis_G3a_pn_per_animal.py", [],
     ["2026-09-29_cellwise_primary/results/LA/G3a_pn_per_animal_summary.tsv", "2026-09-29_cellwise_primary/results/LA/G3a_pn_per_animal_values.tsv"],
     {"core", "full"}),
    # stage 2 wave 2 (2026-10-21, review record stage2_wave2_cellchat_aucell); inputs placed by M00 from L10 and L11
    ("M11", "new/M11_receiver_delta.py", [],
     ["2026-04-27_results_inventory/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv",
      "2026-09-07_cellchat_rerun/data/M11_pathway_table_PN_L6_Htr2c.tsv", "2026-09-07_cellchat_rerun/data/M11_receiver_delta_summary.json"],
     {"full"}),
    ("M12a", "07_communication_regulons/cellwise_primary_LC/analysis_lc_regulon_cellwise.py", [],
     ["2026-09-29_cellwise_primary/results/LC/G11a_regulon_cellwise_all.tsv", "2026-09-29_cellwise_primary/results/LC/G11a_regulon_cellwise_candidates13.tsv",
      "2026-09-29_cellwise_primary/results/LC/G11a_log.txt"], {"full"}),
]
# interpreter per step (default: the one running run_local.py). M12a reproduces the 2026-09-29 G11a tables byte for byte with
# python3.13 + statsmodels 0.14.6; statsmodels 0.15 (python3.14 here) renames the singular-matrix warning class in lmm_warnings.
PYTHON = {"M12a": "python3.13",
          # stage 3, M12 rest (review record stage3_regulon_followups): M12b is the 2026-09-29 G11b script (run with python3.13
          # then, as its docstring says); M12c-M12e2 run with the default interpreter (their replay is exact with it)
          "M12b": "python3.13",
          # stage 3, M12t (review record stage3_lmm_seeds): runs M12a per seed, so the same interpreter as M12a
          "M12t": "python3.13"}


# wave 2, local rest (rerun/w2_local_rest/spec.py): the remaining local steps of RERUN_PLAN 5-3 (tier full), merged with the
# steps above in dependency order (spec.ORDER_FULL); report review record stage2_wave2_local_rest
sys.path.insert(0, os.path.join(RERUN, "w2_local_rest"))
import spec as _W2  # noqa: E402
STEPS = _W2.merge_steps(STEPS)

SENSITIVITY = ("r05", "r15", "noreinst")


def step_args(sid, args, variant):
    """audit F09: M07g of a sensitivity variant runs the cell-wise main setting only (RERUN_PLAN 7)."""
    return list(args) + ["--settings", "main"] if sid == "M07g" and variant in SENSITIVITY else list(args)


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--variant", required=True, choices=["replay", "main", "r05", "r15", "noreinst", "smoke", "replay_e2e"])
    ap.add_argument("--tier", choices=["core", "full"], default="core")
    ap.add_argument("--steps", default="", help="comma-separated step ids (overrides --tier)")
    ap.add_argument("--redo", action="store_true")
    ap.add_argument("--status", action="store_true", help="run nothing; print the last run and the analysis status (R04)")
    a = ap.parse_args()
    os.environ["DR_VARIANT"] = a.variant
    sys.path.insert(0, os.path.join(RERUN, "lib"))
    import drpaths as DR
    mirror = DR.mirror_root(a.variant)
    if not os.path.exists(os.path.join(mirror, "M00_manifest.tsv")):
        raise SystemExit(f"{mirror} has no M00_manifest.tsv: run M00 first")
    want = [s for s in a.steps.split(",") if s]
    sel = [st for st in STEPS if (st[0] in want if want else a.tier in st[4])]
    if want and len(sel) != len(want):
        raise SystemExit(f"unknown step in {want}")
    if a.variant in SENSITIVITY:   # F01: before any folder, log or ledger row
        outside = [st[0] for st in sel if "core" not in st[4]]
        if a.tier != "core" and not want or outside:
            raise SystemExit(f"variant {a.variant} is a sensitivity variant: it runs the core tier only "
                             f"({', '.join(st[0] for st in STEPS if 'core' in st[4])}); refused: "
                             f"{outside or ['--tier ' + a.tier]}")
    import drstatus
    if a.status:   # R04: read only
        return print_status(mirror, sel, a.variant, "core" if (a.tier == "core" and not want) else "full", drstatus)
    logs = os.path.join(mirror, "_run_logs"); os.makedirs(logs, exist_ok=True)
    tsv = os.path.join(logs, "run_local_steps.tsv")
    if not os.path.exists(tsv):
        open(tsv, "w").write("step\tvariant\tstart\tend\tseconds\texit\tscript\targs\toutputs_sha256\n")
    env = dict(os.environ, DR_VARIANT=a.variant, PYTHONDONTWRITEBYTECODE="1", DMD_ROOT=DR.DMD_ROOT)
    ran = []
    for sid, script, args, outs, _ in sel:
        args = step_args(sid, args, a.variant)
        present = [o for o in outs if os.path.exists(os.path.join(mirror, o))]
        if present:
            if not a.redo:
                raise SystemExit(f"{sid}: outputs already in the mirror ({present}); use --redo to supersede them")
            sup = os.path.join(logs, "_superseded", time.strftime("%Y%m%d_%H%M%S"))
            for o in present:
                d = os.path.join(sup, o); os.makedirs(os.path.dirname(d), exist_ok=True)
                shutil.move(os.path.join(mirror, o), d)
            print(f"{sid}: {len(present)} earlier outputs moved to {sup}")
        t0 = time.time(); start = time.strftime("%Y-%m-%d %H:%M:%S")
        print(f"== {sid} {script} {' '.join(args)}  ({start})", flush=True)
        with open(os.path.join(logs, f"{sid}.log"), "w") as lf:
            py = (shutil.which(PYTHON[sid]) or PYTHON[sid]) if sid in PYTHON else sys.executable
            r = subprocess.run([py, os.path.join(S, script)] + args, cwd=mirror, env=env, stdout=lf, stderr=subprocess.STDOUT)
        secs = time.time() - t0
        hs = {o: (sha(os.path.join(mirror, o)) if os.path.exists(os.path.join(mirror, o)) else "MISSING") for o in outs}
        with open(tsv, "a") as fh:
            fh.write(f"{sid}\t{a.variant}\t{start}\t{time.strftime('%Y-%m-%d %H:%M:%S')}\t{secs:.0f}\t{r.returncode}\t{script}\t{' '.join(args)}\t{json.dumps(hs)}\n")
        print(f"   exit {r.returncode} in {secs:.0f} s; log {logs}/{sid}.log", flush=True)
        if r.returncode != 0 or "MISSING" in hs.values():
            os.system(f"tail -20 '{logs}/{sid}.log'")
            raise SystemExit(f"{sid} failed")
        nc = drstatus.scan_step(mirror, sid, outs)   # R04: analysis status of this run, recorded apart from the exit code
        if nc:
            ncf = os.path.join(logs, "run_local_not_computed.tsv")
            if not os.path.exists(ncf):
                open(ncf, "w").write("step\tvariant\tend\toutput\toutput_sha256\twhere\tvalue\tdeclared\n")
            with open(ncf, "a") as fh:
                for i in nc:
                    fh.write("\t".join([sid, a.variant, time.strftime("%Y-%m-%d %H:%M:%S"), i["output"], hs[i["output"]],
                                        i["where"], i["value"].replace("\t", " "), str(i["declared"])]) + "\n")
            print(f"   {sid}: {len(nc)} item(s) not computed (analysis status, not an execution failure)", flush=True)
        ran.append((sid, nc))
    print(f"EXECUTION: {len(ran)} step(s) run in this call, each exit 0 with its outputs present")
    items = [i for _, nc in ran for i in nc]
    for line in drstatus.report(items, "full" if any("full" in st[4] and "core" not in st[4] for st in sel) else "core"):
        print(line)


def print_status(mirror, sel, variant, tier, drstatus):
    """R04 (--status): the last run of every selected step and the analysis status of the current outputs. Writes nothing."""
    import csv
    last = {}
    lf = os.path.join(mirror, "_run_logs", "run_local_steps.tsv")
    if os.path.exists(lf):
        for r in csv.DictReader(open(lf), delimiter="\t"):
            last[r["step"]] = r
    ok, bad = 0, []
    for sid, _, _, outs, _ in sel:
        r = last.get(sid)
        try:
            hs = json.loads(r["outputs_sha256"]) if r else {}
        except ValueError:
            hs = {}
        cur = all(os.path.exists(os.path.join(mirror, o)) and hs.get(o) == sha(os.path.join(mirror, o)) for o in outs)
        if r is not None and str(r.get("exit")) == "0" and cur:
            ok += 1
        else:
            bad.append(f"{sid}: " + ("not run" if r is None else f"last exit {r.get('exit')}" if str(r.get('exit')) != "0" else "outputs changed or missing since its last run"))
    print(f"EXECUTION ({tier}, {variant}): {ok}/{len(sel)} steps with a successful last run whose outputs are the current files")
    for b in bad:
        print(f"  not done: {b}")
    for line in drstatus.report(drstatus.scan_steps(mirror, sel), tier):
        print(line)
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main() or 0)
