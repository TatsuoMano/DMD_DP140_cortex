#!/usr/bin/env python3
"""Tests of the shared semantic checks of M00 (audit stage-2 core review F05, 2026-10-21) on synthetic fetch folders.

No new data exists yet, so a main-shaped and an r05-shaped fetch are synthesised from the server replay outputs fetched into
rerun_replay_e2e/_fetched/ (read only): the manifests, steps.tsv rows, signature summary and L06 rules are rewritten to the
variant and to the approved 06 manifest (md5 and object md5 from the local copy stage1b_results/06_manifest.json). The
synthesised folders live in ~/Library/Caches/dr_m00_semantic_test/ (outside Dropbox) and are rebuilt on every run.
Expected: the clean main and r05 cases give 0 problems and 0 deferred checks; each perturbation is caught by its own check;
a fetch without L02 defers the source check; the replay_e2e mirror itself passes (replay-only checks included).
Usage: python3 rerun/tests/test_m00_semantic.py
"""
import os, sys, json, shutil, csv, hashlib
import pandas as pd

RERUN = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DR_DIR = os.path.dirname(RERUN)
sys.path.insert(0, RERUN)
os.environ.setdefault("DR_VARIANT", "replay")
import M00_fetch as M   # noqa: E402

SRC = os.path.join(DR_DIR, "rerun_replay_e2e")
WORK = os.path.expanduser("~/Library/Caches/dr_m00_semantic_test")
ROWS = M.load_map()
DM = json.load(open(M.DESIGN_MANIFEST_COPY))
SIG_REL = "2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def make(case, variant, mutate=None, drop=()):
    """A mirror-shaped folder for <variant> from the replay fetch, rewritten as the server would have written it."""
    d = os.path.join(WORK, case); shutil.rmtree(d, ignore_errors=True)
    st = os.path.join(d, "_fetched")
    # wave 2 integration (2026-10-21): the e2e fetch now also holds the wave-2 steps (L04old8, L05*, L08-L11, T03 with
    # steps_trx40.tsv); these cases test the core checks, so only the core folders and steps.tsv are synthesised
    core = {"L00", "L01", "L02", "L02w", "L03", "L06", "L07", "steps.tsv"}
    shutil.copytree(os.path.join(SRC, "_fetched"), st, ignore=lambda dd, names: [x for x in names if dd == os.path.join(SRC, "_fetched") and x not in core])
    for x in drop:
        shutil.rmtree(os.path.join(st, x))
    mode = M.MODE_OF[variant]
    a = DM["variants"][DM["objects"][variant]]["md5"]; al = DM["variants"][DM["objects_all"][variant]]["md5"]
    m = json.load(open(f"{st}/L00/dr_manifest.json"))
    m.update(variant=variant, mode=mode, smoke=False, design_manifest=dict(path="06_manifest.json", md5=M.APPROVED_06_MANIFEST_MD5))
    m["objects"] = dict(analysis=dict(md5=a), all=dict(md5=al))
    if mode == "sensitivity":
        m["allowed_cell_types"] = "PN_L6_Htr2c"
    json.dump(m, open(f"{st}/L00/dr_manifest.json", "w"))
    ss = json.load(open(f"{st}/L02w/signature_summary.json")); ss.update(variant=variant, mode=mode)
    json.dump(ss, open(f"{st}/L02w/signature_summary.json", "w"))
    if os.path.exists(f"{st}/L06"):
        ru = json.load(open(f"{st}/L06/L06_rules.json")); ru.update(variant=variant, mode=mode)
        json.dump(ru, open(f"{st}/L06/L06_rules.json", "w"))
    rows = [r for r in csv.DictReader(open(f"{st}/steps.tsv"), delimiter="\t") if r["step"] in core]   # wave 2 integration
    for r in rows:
        r["object_md5"] = al if r["object"].startswith("all:") else a
        r["design_manifest_md5"] = M.APPROVED_06_MANIFEST_MD5
        if mode == "sensitivity":
            r["allowed_types"] = "PN_L6_Htr2c"
    if mutate:
        mutate(st, rows)
    with open(f"{st}/steps.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    os.makedirs(os.path.join(d, os.path.dirname(SIG_REL)))
    shutil.copyfile(f"{st}/L00/dr_manifest.json", os.path.join(d, "dr_manifest.json"))
    if os.path.exists(f"{st}/L02w"):
        shutil.copyfile(f"{st}/L02w/F3_dr_DP140_effect.csv", os.path.join(d, SIG_REL))
    return d


def jset(st, f, **kw):
    j = json.load(open(f"{st}/{f}")); j.update(kw); json.dump(j, open(f"{st}/{f}", "w"))


def last(rows, step):
    return [r for r in rows if r["step"] == step and r["status"] == "ok"][-1]


CASES = [  # name, variant, mutate, drop, expected substring of a problem (None = no problem), expect deferred
    ("clean_main", "main", None, (), None, False),
    ("clean_r05", "r05", None, (), None, False),
    ("smoke_true", "main", lambda st, rows: jset(st, "L00/dr_manifest.json", smoke=True), (), "variant/mode/smoke", False),
    ("design_md5_unapproved", "main", lambda st, rows: jset(st, "L00/dr_manifest.json", design_manifest=dict(md5="0" * 32)), (),
     "is not the approved 06 manifest", False),
    ("object_md5_other_variant", "main", lambda st, rows: jset(st, "L00/dr_manifest.json", objects=dict(
        analysis=dict(md5=DM["variants"]["DF05"]["md5"]), all=dict(md5=DM["variants"]["DF05"]["md5"]))), (),
     "differ from the approved 06 manifest's objects", False),
    ("step_object_md5", "main", lambda st, rows: last(rows, "L07").update(object_md5="f" * 32), (), "L07: steps.tsv object_md5", False),
    ("step_design_md5", "main", lambda st, rows: last(rows, "L03").update(design_manifest_md5="e" * 32), (), "L03: steps.tsv design_manifest_md5", False),
    ("mixed_runs", "main", lambda st, rows: last(rows, "L02w").update(start="2026-10-21 08:00:00"), (), "L02w started", False),
    ("signature_counts", "main", lambda st, rows: jset(st, "L02w/signature_summary.json", n_down=112), (), "signature counts", False),
    ("signature_other_source", "main", lambda st, rows: jset(st, "L02w/signature_summary.json", source_md5="1" * 32), (), "source_md5", False),
    ("L06_other_signature", "main", lambda st, rows: jset(st, "L06/L06_rules.json", signature_md5="2" * 32), (), "another signature", False),
    ("L07_status_sizes", "main", lambda st, rows: pd.read_csv(f"{st}/L07/L07_set_status.tsv", sep="\t").assign(
        n_genes=lambda t: t.n_genes.where(t.set != "CW_Up", 22)).to_csv(f"{st}/L07/L07_set_status.tsv", sep="\t", index=False), (),
     "L07 set sizes differ", False),
    ("sensitivity_types", "r05", lambda st, rows: last(rows, "L02").update(allowed_types="PN_L6_Htr2c,Astrocyte"), (), "sensitivity row allows", False),
    ("L02_not_fetched", "main", None, ("L02",), None, True),
]


def main():
    os.makedirs(WORK, exist_ok=True)
    ok_n = 0
    for name, variant, mut, drop, want, want_def in CASES:
        d = make(name, variant, mut, drop)
        probs, done, deferred = M.semantic_checks(d, variant, ROWS)
        if want is None:
            good = not probs and (bool(deferred) == want_def)
        else:
            good = any(want in p for p in probs)
        ok_n += good
        print(f"{'ok  ' if good else 'FAIL'} {name:<26} problems {len(probs)} deferred {len(deferred)} done {len(done)}"
              + (f" | {probs[0][:110]}" if probs else "") + (f" | deferred: {deferred[0][:80]}" if deferred else ""))
    probs, done, deferred = M.semantic_checks(SRC, "replay_e2e", ROWS)
    good = not probs and not deferred; ok_n += good
    print(f"{'ok  ' if good else 'FAIL'} {'replay_e2e mirror':<26} problems {len(probs)} deferred {len(deferred)} done {len(done)}"
          + (f" | {probs[0][:110]}" if probs else ""))
    shutil.rmtree(WORK)
    print(f"{ok_n}/{len(CASES) + 1} cases as expected")
    sys.exit(0 if ok_n == len(CASES) + 1 else 1)


if __name__ == "__main__":
    main()
