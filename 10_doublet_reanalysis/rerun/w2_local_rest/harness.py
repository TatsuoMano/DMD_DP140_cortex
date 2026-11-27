#!/usr/bin/env python3
"""harness.py (stage 2 wave 2, local rest): replay of the wave-2 local steps on copies of the two replay mirrors, before the
patch to the shared files is applied.

Mirrors (new folders next to the shared ones; the shared rerun_replay/ and rerun_replay_e2e/ are only read):
  replay      -> rerun_replay_w2lr/       copy of rerun_replay/ (old outputs + wave-1 local outputs) plus the rows of the
                                          patched dr_fetch_map.tsv not placed there yet: every row with an old output
                                          (old_rel), tier core and full (as `M00 --variant replay --source old --tier full`)
  replay_e2e  -> rerun_replay_e2e_w2lr/   copy of rerun_replay_e2e/ (server replay outputs + wave-1 local outputs) plus the
                                          wave-2 rows whose server step output exists in rerun_replay_e2e/_fetched/<step>/,
                                          and the local_ref rows (old outputs read only as reproduction references). Rows of
                                          server steps that have not run yet (L04, L05a-d, L08-L11, T01-T03, L14) are NOT
                                          stood in by old files: those slots stay empty and their steps are listed as
                                          awaiting server steps
  smoke       -> rerun_smoke_w2lr/        synthetic new-data mirror (see smoke.py)
Each step runs in a subprocess through `--boot`: drpaths is imported, given the patched path table in memory, its mirror
is redirected to the w2lr mirror (the shared mirror of the same variant is then treated as another variant's mirror by
the guard, so reading it is refused), and the retargeted copy is run with runpy (sys.path[0] = its folder, as python
does for a script). The guard of drpaths is unchanged otherwise.

Usage:
  python3 rerun/w2_local_rest/harness.py mirrors [--variant replay|replay_e2e|all]
  python3 rerun/w2_local_rest/harness.py run --variant replay --steps M02p,M01a [--redo]
  python3 rerun/w2_local_rest/harness.py compare --variant replay [--steps ...]
"""
import os, sys, glob, json, time, shutil, hashlib, argparse, subprocess, runpy

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import w2common as W  # noqa: E402
import spec as SP  # noqa: E402

LIB = os.path.join(W.RERUN, "lib")
SCRIPTS = os.path.join(W.RERUN, "scripts")
STAGED = os.path.join(HERE, "staged")
MIRRORS = {"replay": os.path.join(W.DR_DIR, "rerun_replay_w2lr"), "replay_e2e": os.path.join(W.DR_DIR, "rerun_replay_e2e_w2lr"),
           "smoke": os.path.join(W.DR_DIR, "rerun_smoke_w2lr")}
BASE = {"replay": os.path.join(W.DR_DIR, "rerun_replay"), "replay_e2e": os.path.join(W.DR_DIR, "rerun_replay_e2e")}
SKIP = {"_access_logs", "_run_logs", "_compare", "_superseded"}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def build_mirror(variant, update=False):
    m = MIRRORS[variant]; base = BASE[variant]
    if os.path.exists(m) and not update:
        raise SystemExit(f"{m} exists; move it to _superseded/ first, or use --update to place new rows only")
    ledger = []
    for root, dirs, files in ([] if update else os.walk(base)):
        dirs[:] = [d for d in dirs if d not in SKIP]
        for f in files:
            s = os.path.join(root, f); d = os.path.join(m, os.path.relpath(s, base))
            os.makedirs(os.path.dirname(d), exist_ok=True); shutil.copyfile(s, d)
            ledger.append((os.path.relpath(d, m), f"copy:{os.path.relpath(s, W.DR_DIR)}", sha(d)))
    awaiting = []
    for r in W.patched_map_rows():
        rel = r["mirror_rel"]
        if rel == "dr_manifest.json":
            continue
        if variant == "replay":
            if r["old_rel"] in ("-", ""):
                continue
            hits = sorted(glob.glob(os.path.join(W.ANALYSIS, r["old_rel"])))
            if not hits:
                raise SystemExit(f"old output missing: {r['old_rel']}")
            for h in hits:
                d = os.path.join(m, rel + os.path.basename(h)) if rel.endswith("/") else os.path.join(m, rel)
                if not os.path.exists(d):
                    os.makedirs(os.path.dirname(d), exist_ok=True); shutil.copyfile(h, d)
                    ledger.append((os.path.relpath(d, m), f"old:{os.path.relpath(h, W.ANALYSIS)}", sha(d)))
        else:
            if r["step"] == "local_ref":
                hits = sorted(glob.glob(os.path.join(W.ANALYSIS, r["old_rel"])))
                assert hits, r["old_rel"]
                d = os.path.join(m, rel)
                if not os.path.exists(d):
                    os.makedirs(os.path.dirname(d), exist_ok=True); shutil.copyfile(hits[0], d)
                    ledger.append((rel, f"local_ref:{r['old_rel']}", sha(d)))
                continue
            if r["step"] == "replay_input":   # old inputs for the replay mirror built from old outputs only
                continue
            src = sorted(glob.glob(os.path.join(base, "_fetched", r["step"], r["server_file"])))
            if not src:
                awaiting.append((r["step"], r["server_file"], rel)); continue
            for h in src:
                d = os.path.join(m, rel + os.path.basename(h)) if rel.endswith("/") else os.path.join(m, rel)
                if not os.path.exists(d):
                    os.makedirs(os.path.dirname(d), exist_ok=True); shutil.copyfile(h, d)
                    ledger.append((os.path.relpath(d, m), f"server_replay:{os.path.relpath(h, base)}", sha(d)))
    pl = os.path.join(m, "W2_placed.tsv")
    with open(pl, "a" if update else "w") as fh:
        if not update:
            fh.write("mirror_rel\tsource\tsha256\n")
        fh.write("".join(f"{a}\t{b}\t{c}\n" for a, b, c in ledger))
    with open(os.path.join(m, "W2_awaiting.tsv"), "w") as fh:
        fh.write("step\tserver_file\tmirror_rel\n" + "".join(f"{a}\t{b}\t{c}\n" for a, b, c in awaiting))
    print(f"{variant}: {m} built, {len(ledger)} files; {len(awaiting)} rows await server steps "
          f"({sorted({a for a, _, _ in awaiting})})")


def script_path(sid):
    w2 = {s[0]: s for s in SP.STEPS_W2}
    if sid not in w2:   # a wave-1 step of rerun/run_local.py (its copy unchanged), e.g. to rebuild the chain on the smoke mirror
        sys.path.insert(0, W.RERUN)
        import run_local
        st = {s[0]: s for s in run_local.STEPS}[sid]
        return os.path.join(SCRIPTS, st[1]), st
    st = w2[sid]
    rel = st[1]
    p = os.path.join(STAGED, rel) if rel in SP.SHARED_OVERRIDE else os.path.join(SCRIPTS, rel)
    return p, st


def boot(mirror, variant, script, args):
    """Runs inside the step subprocess."""
    os.environ["DR_VARIANT"] = variant
    sys.path.insert(0, LIB)
    import drpaths as DR
    W.apply_to_drpaths(DR)
    base = os.path.realpath(DR.mirror_root(variant))
    DR.MIRROR = mirror; DR._MIR_R = os.path.realpath(mirror)
    if base != DR._MIR_R:
        DR._OTHER_MIRRORS.append(base)
    for v, mm in MIRRORS.items():
        if os.path.realpath(mm) != DR._MIR_R:
            DR._OTHER_MIRRORS.append(os.path.realpath(mm))
    sys.argv = [script] + list(args)
    sys.path.insert(0, os.path.dirname(script))
    runpy.run_path(script, run_name="__main__")


def run(variant, steps, redo):
    m = MIRRORS[variant]
    if not os.path.exists(m):
        raise SystemExit(f"{m} missing: run `harness.py mirrors --variant {variant}` first")
    logs = os.path.join(m, "_run_logs"); os.makedirs(logs, exist_ok=True)
    tsv = os.path.join(logs, "w2_steps.tsv")
    if not os.path.exists(tsv):
        open(tsv, "w").write("step\tvariant\tstart\tend\tseconds\texit\tscript\targs\toutputs_sha256\n")
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", DMD_ROOT=os.path.dirname(W.ANALYSIS))
    env.pop("DR_VARIANT", None)
    for sid in steps:
        script, st = script_path(sid)
        args, outs = list(st[2]), st[3]
        present = [o for o in outs if os.path.exists(os.path.join(m, o))]
        if present:
            if not redo:
                raise SystemExit(f"{sid}: outputs already in the mirror ({present}); use --redo")
            sup = os.path.join(logs, "_superseded", time.strftime("%Y%m%d_%H%M%S"))
            for o in present:
                d = os.path.join(sup, o); os.makedirs(os.path.dirname(d), exist_ok=True); shutil.move(os.path.join(m, o), d)
        t0 = time.time(); start = time.strftime("%Y-%m-%d %H:%M:%S")
        print(f"== {variant} {sid} {os.path.relpath(script, W.DR_DIR)} {' '.join(args)}  ({start})", flush=True)
        with open(os.path.join(logs, f"{sid}.log"), "w") as lf:
            r = subprocess.run([sys.executable, os.path.abspath(__file__), "--boot", m, variant, script] + args, cwd=m, env=env,
                               stdout=lf, stderr=subprocess.STDOUT)
        secs = time.time() - t0
        hs = {o: (sha(os.path.join(m, o)) if os.path.exists(os.path.join(m, o)) else "MISSING") for o in outs}
        with open(tsv, "a") as fh:
            fh.write(f"{sid}\t{variant}\t{start}\t{time.strftime('%Y-%m-%d %H:%M:%S')}\t{secs:.0f}\t{r.returncode}\t"
                     f"{os.path.relpath(script, W.DR_DIR)}\t{' '.join(args)}\t{json.dumps(hs)}\n")
        print(f"   exit {r.returncode} in {secs:.0f} s; log {os.path.relpath(logs, W.DR_DIR)}/{sid}.log", flush=True)
        if r.returncode != 0 or "MISSING" in hs.values():
            os.system(f"tail -25 '{logs}/{sid}.log'")
            raise SystemExit(f"{sid} failed")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--boot":
        boot(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5:])
        sys.exit(0)
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["mirrors", "run", "compare"])
    ap.add_argument("--variant", default="replay")
    ap.add_argument("--steps", default="")
    ap.add_argument("--redo", action="store_true")
    ap.add_argument("--update", action="store_true", help="mirrors: place rows not placed yet (no base copy)")
    ap.add_argument("--tol", type=float, default=1e-12)
    a = ap.parse_args()
    if a.cmd == "mirrors":
        for v in (["replay", "replay_e2e"] if a.variant == "all" else [a.variant]):
            build_mirror(v, a.update)
    elif a.cmd == "run":
        run(a.variant, [s for s in a.steps.split(",") if s], a.redo)
    else:
        import compare_w2
        sys.exit(compare_w2.main(a.variant, [s for s in a.steps.split(",") if s], a.tol))
