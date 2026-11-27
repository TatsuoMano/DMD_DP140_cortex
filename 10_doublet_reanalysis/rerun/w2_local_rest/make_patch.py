#!/usr/bin/env python3
"""make_patch.py (stage 2 wave 2, local rest): write the patch of the shared local files and check that it applies and that the
patched retarget_local.py writes the same copies as build.py.

Shared files patched (review record stage2_wave2_local_rest_driver_patch, unified diffs against the current files):
  rerun/dr_paths.tsv          rows of spec.py (PATH_ROWS, REPLACE_PREFIX, SCOPE_W2)
  rerun/dr_fetch_map.tsv      rows of spec.py (FETCH_ROWS)
  rerun/retarget_local.py     includes spec.py (apply_w2: new SPEC entries, the changed enrichment-family entry, NEW), reads
                              the project-only sources (SRC_W2: N2, N3), and compiles each copy
  rerun/run_local.py          STEPS merged with STEPS_W2 in dependency order (spec.merge_steps)
  rerun/compare_replay.py     wave-2 comparisons: gz content, renamed tables and text in replay_e2e, new writers, known differences
Check (sandbox in ~/Library/Caches/dr_w2_localrest/sandbox/, outside Dropbox): the shared files are copied, the patch is applied
with `patch -p1`, and the patched retarget_local.py runs there (the code-release package and the two project folders with
N2/N3 sources are symlinked read-only); every copy it writes for a wave-2 entry must have the sha256 of the copy build.py wrote.
Usage: python3 rerun/w2_local_rest/make_patch.py [--check]
"""
import os, sys, difflib, shutil, subprocess, hashlib

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import w2common as W  # noqa: E402
import spec as SP  # noqa: E402

OUT = os.path.join(W.DR_DIR, "review_records", "stage2_wave2_local_rest_driver_patch.txt")
SANDBOX = os.path.expanduser("~/Library/Caches/dr_w2_localrest/sandbox")

RL_INCLUDE_AFTER = 'NEW = ["new/M06_write_expressed_universe.py"]\n'
RL_INCLUDE = ('\n# wave 2, local rest (2026-10-21): the copies of rerun/w2_local_rest/spec.py (new SPEC entries, the changed full\n'
              '# enrichment-family entry, project-only sources N2/N3 in SRC_W2, the new writer M15); report:\n'
              '# review record stage2_wave2_local_rest\n'
              'sys.path.insert(0, os.path.join(RERUN, "w2_local_rest"))\n'
              'import spec as _W2  # noqa: E402\n'
              'SRC_W2 = _W2.apply_w2(SPEC, NEW)\n')
RL_SRC_OLD = '        src_path = os.path.join(PKG, rel)\n'
RL_SRC_NEW = '        src_path = os.path.join(ANALYSIS, SRC_W2[rel]) if rel in SRC_W2 else os.path.join(PKG, rel)   # wave 2: N2/N3 sources\n'
RL_PARSE_OLD = '        ast.parse(text)\n        os.makedirs(os.path.dirname(dst), exist_ok=True)\n'
RL_PARSE_NEW = ('        ast.parse(text); compile(text, dst, "exec")   # wave 2: compile also catches a __future__ import after the preamble\n'
                '        os.makedirs(os.path.dirname(dst), exist_ok=True)\n')
RL_LABEL_OLD = '                               before=f"package/{rel} sha256 {sha256(src.encode())}",'
RL_LABEL_NEW = '                               before=f"{SRC_W2[rel] if rel in SRC_W2 else \'package/\' + rel} sha256 {sha256(src.encode())}",'

RUN_AFTER = 'SENSITIVITY = ("r05", "r15", "noreinst")\n'
RUN_INCLUDE = ('# wave 2, local rest (rerun/w2_local_rest/spec.py): the remaining local steps of RERUN_PLAN 5-3 (tier full), merged with the\n'
               '# steps above in dependency order (spec.ORDER_FULL); report review record stage2_wave2_local_rest\n'
               'sys.path.insert(0, os.path.join(RERUN, "w2_local_rest"))\n'
               'import spec as _W2  # noqa: E402\n'
               'STEPS = _W2.merge_steps(STEPS)\n\n')

CR_OLD_NOOLD = ('            if not os.path.exists(old):\n'
                '                rows.append(dict(step=sid, file=o, status="NO_OLD_FILE", detail="", max_abs_diff=np.nan)); continue\n')
CR_NEW_NOOLD = ('            if not os.path.exists(old):\n'
                '                if sid in _W2.NO_OLD_OK:   # wave 2: a new writer (checked inside the script in the replay mirrors)\n'
                '                    rows.append(dict(step=sid, file=o, status="NEW_OUTPUT_CHECKED", detail=_W2.NO_OLD_OK[sid], max_abs_diff=np.nan)); continue\n'
                '                rows.append(dict(step=sid, file=o, status="NO_OLD_FILE", detail="", max_abs_diff=np.nan)); continue\n')
CR_OLD_JSON = ('            elif o.endswith(".json"):\n                st, det, m = cmp_json(new, old)\n')
CR_NEW_JSON = ('            elif o.endswith(".gz"):   # wave 2: gzip headers carry the write time\n'
               '                import gzip\n'
               '                same = gzip.open(new).read() == gzip.open(old).read()\n'
               '                st, det, m = ("IDENTICAL_CONTENT", "decompressed bytes identical", 0.0) if same else ("DIFFERENT", "decompressed content differs", np.nan)\n'
               '            elif o.endswith(".json") and o in _W2.KNOWN_DIFF:   # wave 2: a reference that changed after the old run\n'
               '                import json as _j\n'
               '                ign, why = _W2.KNOWN_DIFF[o]; a_, b_ = _j.load(open(new)), _j.load(open(old))\n'
               '                same = {k: v for k, v in a_.items() if k not in ign} == {k: v for k, v in b_.items() if k not in ign}\n'
               '                st, det, m = ("EQUAL_EXCEPT_KNOWN", f"keys {ign} left out: {why}", 0.0) if same else ("DIFFERENT", "json differs", np.nan)\n'
               '            elif o.endswith(".json"):\n                st, det, m = cmp_json(new, old)\n'
               '            elif _V == "replay_e2e" and o.endswith((".md", ".txt")):   # wave 2: report text in the new naming\n'
               '                st, det, m = _C2.cmp_text_renamed(new, old)\n')
CR_OLD_TABLE = ('            elif o.endswith((".tsv", ".csv")):\n'
                '                st, det, m = cmp_table(new, old, "\\t" if o.endswith(".tsv") else ",", a.tol)\n')
CR_NEW_TABLE = ('            elif o.endswith((".tsv", ".csv")):\n'
                '                st, det, m = cmp_table(new, old, "\\t" if o.endswith(".tsv") else ",", a.tol)\n'
                '                if _V == "replay_e2e" and st == "DIFFERENT" and sid in {s[0] for s in _W2.STEPS_W2}:   # wave 2: new set names\n'
                '                    st, det, m = _C2.cmp_renamed(new, old, a.tol)\n')
CR_OLD_IMPORT = 'from run_local import STEPS  # noqa: E402\n'
CR_NEW_IMPORT = ('from run_local import STEPS  # noqa: E402\n'
                 'sys.path.insert(0, os.path.join(RERUN, "w2_local_rest"))\n'
                 'import spec as _W2  # noqa: E402  (wave 2, local rest: NO_OLD_OK, KNOWN_DIFF, STEPS_W2)\n'
                 'import compare_w2 as _C2  # noqa: E402  (renamed-table and renamed-text comparisons of replay_e2e)\n')
CR_OLD_GOOD = '    good = ["IDENTICAL_BYTES", "EQUAL_WITHIN_TOL", "EQUAL_EXCEPT_PATHS", "EQUAL_RENAMED"]\n'
CR_NEW_GOOD = ('    good = ["IDENTICAL_BYTES", "EQUAL_WITHIN_TOL", "EQUAL_EXCEPT_PATHS", "EQUAL_RENAMED",\n'
               '            "IDENTICAL_CONTENT", "EQUAL_EXCEPT_KNOWN", "NEW_OUTPUT_CHECKED"]   # wave 2\n')


def sub1(text, old, new, what):
    if text.count(old) != 1:
        raise SystemExit(f"{what}: expected one match of {old[:70]!r}, found {text.count(old)}")
    return text.replace(old, new)


def patched():
    out = {}
    out["rerun/dr_paths.tsv"] = W.patched_paths_text()
    out["rerun/dr_fetch_map.tsv"] = W.patched_map_text()
    t = open(os.path.join(W.RERUN, "retarget_local.py")).read()
    t = sub1(t, RL_INCLUDE_AFTER, RL_INCLUDE_AFTER + RL_INCLUDE, "retarget_local include")
    t = sub1(t, RL_SRC_OLD, RL_SRC_NEW, "retarget_local source"); t = sub1(t, RL_PARSE_OLD, RL_PARSE_NEW, "retarget_local compile")
    t = sub1(t, RL_LABEL_OLD, RL_LABEL_NEW, "retarget_local label")
    out["rerun/retarget_local.py"] = t
    t = open(os.path.join(W.RERUN, "run_local.py")).read()
    out["rerun/run_local.py"] = sub1(t, RUN_AFTER, RUN_INCLUDE + RUN_AFTER, "run_local include")
    t = open(os.path.join(W.RERUN, "compare_replay.py")).read()
    for o, n, w in [(CR_OLD_IMPORT, CR_NEW_IMPORT, "import"), (CR_OLD_NOOLD, CR_NEW_NOOLD, "no old"), (CR_OLD_JSON, CR_NEW_JSON, "json"),
                    (CR_OLD_TABLE, CR_NEW_TABLE, "table"), (CR_OLD_GOOD, CR_NEW_GOOD, "good")]:
        t = sub1(t, o, n, f"compare_replay {w}")
    out["rerun/compare_replay.py"] = t
    return out


def write_patch(p):
    rel_base = "Analysis/2026-10-20_doublet_reanalysis"
    parts = []
    for rel, new in p.items():
        old = open(os.path.join(W.DR_DIR, rel)).read()
        d = difflib.unified_diff(old.splitlines(True), new.splitlines(True), f"a/{rel}", f"b/{rel}")
        parts.append("".join(d))
    md5 = {rel: hashlib.md5(open(os.path.join(W.DR_DIR, rel), "rb").read()).hexdigest() for rel in p}
    head = ["# Stage 2 wave 2, local rest: patch of the shared local files (written by rerun/w2_local_rest/make_patch.py, 2026-10-21).",
            f"# Apply from {rel_base}/ after the running chain has finished and no other process is editing these files:",
            "#   patch -p1 --dry-run < review record stage2_wave2_local_rest_driver_patch && patch -p1 < review record stage2_wave2_local_rest_driver_patch",
            "#   python3 rerun/retarget_local.py      (rewrites every copy and rerun/EDITS.tsv; the wave-2 copies equal those already written by build.py)",
            "# No server file is changed: wave 2 local rest adds no step to server_scripts/run_downstream.sh.",
            "# md5 of the files this patch was made against (another patch to the same file must be merged first):"]
    head += [f"#   {rel}  {h}" for rel, h in md5.items()]
    open(OUT, "w").write("\n".join(head) + "\n\n" + "".join(parts))
    print(f"patch written: {OUT} ({sum(x.count(chr(10)) for x in parts)} lines of diff)")


def check(p):
    if os.path.exists(SANDBOX):
        shutil.rmtree(SANDBOX)
    root = os.path.join(SANDBOX, "DMD"); an = os.path.join(root, "Analysis"); dr = os.path.join(an, "2026-10-20_doublet_reanalysis")
    os.makedirs(dr)
    for d in ["2026-10-14_code_release", "2026-09-03_full_reaudit", "2026-09-24_mgi_strict_orthology"]:
        os.symlink(os.path.join(W.ANALYSIS, d), os.path.join(an, d))
    rr = os.path.join(dr, "rerun")
    for f in ["retarget_local.py", "run_local.py", "compare_replay.py", "dr_paths.tsv", "dr_fetch_map.tsv"]:
        os.makedirs(rr, exist_ok=True); shutil.copyfile(os.path.join(W.RERUN, f), os.path.join(rr, f))
    shutil.copytree(os.path.join(W.RERUN, "lib"), os.path.join(rr, "lib"), ignore=shutil.ignore_patterns("__pycache__"), copy_function=shutil.copyfile)
    shutil.copytree(HERE, os.path.join(rr, "w2_local_rest"), ignore=shutil.ignore_patterns("__pycache__", "staged"), copy_function=shutil.copyfile)
    os.makedirs(os.path.join(rr, "scripts", "new"))
    for n in ["M06_write_expressed_universe.py", "M15_supp_table1_mouse_footnote.py"]:
        shutil.copyfile(os.path.join(W.RERUN, "scripts", "new", n), os.path.join(rr, "scripts", "new", n))
    r = subprocess.run(["patch", "-p1", "-i", OUT], cwd=dr, capture_output=True, text=True)
    print(r.stdout.strip()); assert r.returncode == 0, r.stderr
    for rel, new in p.items():
        assert open(os.path.join(dr, rel)).read() == new, f"{rel}: applied patch differs from the intended text"
    env = {k: v for k, v in os.environ.items() if k not in ("DMD_ROOT", "DR_VARIANT")}
    r = subprocess.run([sys.executable, os.path.join(rr, "retarget_local.py")], cwd=dr, capture_output=True, text=True, env=env)
    print(r.stdout.strip()[-400:]); assert r.returncode == 0, r.stderr[-3000:]
    bad, n = [], 0
    rels = list(SP.SPEC_W2) + list(SP.SHARED_OVERRIDE)
    for rel in rels:
        mine = os.path.join(HERE, "staged", rel) if rel in SP.SHARED_OVERRIDE else os.path.join(W.RERUN, "scripts", rel)
        theirs = os.path.join(rr, "scripts", rel)
        n += 1
        if hashlib.sha256(open(mine, "rb").read()).digest() != hashlib.sha256(open(theirs, "rb").read()).digest():
            bad.append(rel)
    # wave-1 copies must be unchanged except the overridden enrichment-family copy
    import importlib.util
    w1 = []
    spec_rl = importlib.util.spec_from_file_location("rl_orig", os.path.join(W.RERUN, "retarget_local.py"))
    rl = importlib.util.module_from_spec(spec_rl); spec_rl.loader.exec_module(rl)
    for rel in rl.SPEC:
        if rel in SP.SHARED_OVERRIDE:
            continue
        a = open(os.path.join(W.RERUN, "scripts", rel), "rb").read(); b = open(os.path.join(rr, "scripts", rel), "rb").read()
        if a != b:
            w1.append(rel)
    # the patched run_local.py: step order and ids
    r2 = subprocess.run([sys.executable, "-c", "import sys; sys.path.insert(0, 'rerun'); import run_local as R; print(','.join(s[0] for s in R.STEPS))"],
                        cwd=dr, capture_output=True, text=True, env=dict(env, DR_VARIANT="replay"))
    print("patched run_local.py steps:", r2.stdout.strip() or r2.stderr[-500:])
    print(f"sandbox check: {n} wave-2 copies compared, {len(bad)} differ {bad}; wave-1 copies changed: {w1 or 'none'}")
    if bad or w1 or r2.returncode:
        raise SystemExit(1)


if __name__ == "__main__":
    p = patched()
    write_patch(p)
    if "--check" in sys.argv:
        check(p)
