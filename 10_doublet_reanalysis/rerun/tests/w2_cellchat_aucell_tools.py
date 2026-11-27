#!/usr/bin/env python3
"""w2_cellchat_aucell_tools.py: test harness of the stage-2 wave-2 local steps M11 and M12 (2026-10-21).

The shared rerun files (dr_paths.tsv, dr_fetch_map.tsv, retarget_local.py, run_local.py, M00_fetch.py, lib/drpaths.py) are
not edited by wave 2: the changes are in review record stage2_wave2_cellchat_aucell_local_patch, applied to copies under
rerun_replay_w2/cellchat_aucell/_w2_tools/b/. This harness runs the wave-2 scripts against those patched copies, in local mirrors under
rerun_replay_w2/ only:
  rerun_replay_w2/cellchat_aucell/old_inputs/     the 2026-04/2026-09 outputs copied from the original folders (the role of the replay mirror)
  rerun_replay_w2/cellchat_aucell/server_replay/  the server replay of L10 and L11 (downstream/replay_w2/L10, L11_fin on ncnp-linux, run by
                                  wave2/run_replay_w2_cellchat_aucell.sh on the frozen old object), placed with the patched map
Subcommands:
  retarget                 write the M12 copy (rerun/scripts/07_communication_regulons/cellwise_primary_LC/...) exactly as
                           the patched retarget_local.py would, run its residue check on the copy and the new scripts with the
                           patched path table, and write the EDITS rows to rerun_replay_w2/cellchat_aucell/_w2_tools/EDITS_w2_fragment.tsv
  build-old                fill old_inputs/ from the original folders (read only) + dr_manifest.json of the replay mirror
  fetch                    rsync the server replay folders into server_replay/_fetched/ (CellChat objects and looms left on
                           the server), check outputs.sha256, place the files with the patched map, copy dr_manifest.json
  run --mirror M --variant V script [args...]   run a script with drpaths pointed at mirror M under variant name V (the guard
                           of drpaths is installed by the script itself, against the patched table)
"""
import os, sys, csv, json, glob, shutil, hashlib, subprocess, runpy, argparse, importlib

HERE = os.path.dirname(os.path.abspath(__file__))
RERUN = os.path.dirname(HERE)
DR_DIR = os.path.dirname(RERUN)
ANALYSIS = os.path.dirname(DR_DIR)
W2 = os.path.join(DR_DIR, "rerun_replay_w2", "cellchat_aucell")
TOOLS = os.path.join(W2, "_w2_tools", "b")
PATCHED_TABLE = os.path.join(TOOLS, "rerun", "dr_paths.tsv")
PATCHED_MAP = os.path.join(TOOLS, "rerun", "dr_fetch_map.tsv")
SERVER = "ncnp-linux"
SERVER_W2 = (os.environ["DMD_SCI3_ROOT"] + "/doublet_reanalysis_2026-10-20/downstream/replay_w2")
FETCH_STEPS = {"L10": "L10", "L11": "L11_fin"}   # map step -> server folder of the replay


def sha256f(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def load_dr(mirror, vname):
    """Import rerun/lib/drpaths.py and point it at the patched table, the mirror and the variant name."""
    os.environ["DR_VARIANT"] = "replay"            # a valid name for the import; replaced below
    sys.path.insert(0, os.path.join(RERUN, "lib"))
    import drpaths as DR
    DR.TABLE_FILE = PATCHED_TABLE
    DR.TABLE = DR._read_table(); DR.PREFIXES = [r["prefix"] for r in DR.TABLE]
    DR.VARIANT = vname
    DR.MIRROR = os.path.realpath(mirror); DR._MIR_R = DR.MIRROR
    others = [os.path.realpath(DR.mirror_root(v)) for v in DR.VARIANTS] + [os.path.realpath(os.path.join(W2, d)) for d in ("old_inputs", "server_replay")]
    DR._OTHER_MIRRORS = [o for o in others if o != DR._MIR_R]
    if vname not in DR.VARIANTS:
        DR.VARIANTS = DR.VARIANTS + (vname,)
    os.environ["DR_VARIANT"] = vname
    return DR


def cmd_run(a):
    DR = load_dr(a.mirror, a.variant)
    script = os.path.realpath(a.script)
    sys.argv = [script] + a.args
    os.chdir(DR.MIRROR)
    runpy.run_path(script, run_name="__main__")


def cmd_retarget(a):
    src = open(os.path.join(TOOLS, "rerun", "retarget_local.py")).read()
    ns = {"__file__": os.path.join(RERUN, "retarget_local.py"), "__name__": "w2_retarget"}
    os.environ.setdefault("DR_VARIANT", "replay")
    exec(compile(src, ns["__file__"], "exec"), ns)
    DR = load_dr(os.path.join(W2, "old_inputs"), "replay")
    rel = "07_communication_regulons/cellwise_primary_LC/analysis_lc_regulon_cellwise.py"
    edits = ns["SPEC"][rel]
    text = srcf = open(os.path.join(ns["PKG"], rel)).read()
    rows = []
    for old, new, n, kind, reason in edits:
        c = text.count(old)
        if c != n:
            raise SystemExit(f"{rel}: expected {n} match(es) of {old[:80]!r}, found {c}")
        line = text[:text.index(old)].count("\n") + 1
        text = text.replace(old, new)
        rows.append(dict(script=rel, line_in_source=line, matches=n, kind=kind, before=old, after=new, reason=reason))
    dst = os.path.join(ns["SCRIPTS"], rel)
    rel_lib = os.path.relpath(os.path.join(RERUN, "lib"), os.path.dirname(dst))
    lines = text.split("\n"); k = ns["docstring_end"](text)
    text = "\n".join(lines[:k] + ns["preamble"](rel_lib).rstrip("\n").split("\n") + lines[k:])
    rows.append(dict(script=rel, line_in_source=k + 1, matches=1, kind="preamble", before="", after=ns["preamble"](rel_lib),
                     reason="import rerun/lib/drpaths.py (path table, mirror of $DR_VARIANT) and install its run-time guard"))
    import ast; ast.parse(text)
    if os.path.exists(dst) and open(dst).read() != text:
        raise SystemExit(f"{dst} exists with other content; not overwritten")
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    open(dst, "w").write(text)
    rows.append(dict(script=rel, line_in_source="", matches="", kind="source",
                     before=f"package/{rel} sha256 {hashlib.sha256(srcf.encode()).hexdigest()}",
                     after=f"rerun/scripts/{rel} sha256 {hashlib.sha256(text.encode()).hexdigest()}", reason="copy made from the code-release package"))
    probs = []
    for r in [rel] + ns["NEW"]:
        for ln, s in ns["residue"](os.path.join(ns["SCRIPTS"], r), DR.PREFIXES):
            probs.append(f"{r}:{ln}: {s}")
        ast.parse(open(os.path.join(ns["SCRIPTS"], r)).read())
    for r in ns["NEW"][1:]:
        p = os.path.join(ns["SCRIPTS"], r)
        rows.append(dict(script=r, line_in_source="", matches="", kind="new", before="",
                         after=f"rerun/scripts/{r} sha256 {sha256f(p)}", reason="new script written for the rerun"))
    if probs:
        raise SystemExit("residue check failed:\n  " + "\n  ".join(probs))
    f = os.path.join(W2, "_w2_tools", "EDITS_w2_fragment.tsv")
    with open(f, "w", newline="") as fh:
        w = csv.DictWriter(fh, ["script", "line_in_source", "matches", "kind", "before", "after", "reason"], delimiter="\t",
                           quoting=csv.QUOTE_MINIMAL, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (str(v).replace("\n", "\\n") if isinstance(v, str) else v) for k, v in r.items()})
    print(f"M12 copy written: {dst} (sha256 {sha256f(dst)}); residue check clean for it and {ns['NEW']}; EDITS fragment {f}")


def copy_in(src, dest):
    if os.path.exists(dest):
        if sha256f(dest) != sha256f(src):
            raise SystemExit(f"{dest} holds another file")
        return "same"
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    shutil.copyfile(src, dest)
    return "copied"


def cmd_build_old(a):
    m = os.path.join(W2, "old_inputs")
    rels = ["2026-09-07_cellchat_rerun/data/tables/communication_WT.csv", "2026-09-07_cellchat_rerun/data/tables/communication_mdx23.csv",
            "2026-09-07_cellchat_rerun/data/tables/communication_mdx52.csv",
            "2026-09-28_r4_unverifiable/data/mouse_auc_matrix_with_loom_counts.csv.gz",
            "2026-04-27_results_inventory/F6_SCENIC/F6C_per_mouse_AUC.csv", "2026-04-27_results_inventory/F6_SCENIC/F6_limma_dp140_regulon_stats.csv"]
    led = []
    for r in rels:
        st = copy_in(os.path.join(ANALYSIS, r), os.path.join(m, r)); led.append((r, sha256f(os.path.join(m, r)), st))
    st = copy_in(os.path.join(DR_DIR, "rerun_replay_e2e", "dr_manifest.json"), os.path.join(m, "dr_manifest.json"))
    led.append(("dr_manifest.json (server replay L00, via rerun_replay_e2e)", sha256f(os.path.join(m, "dr_manifest.json")), st))
    with open(os.path.join(m, "W2_inputs.tsv"), "w") as fh:
        fh.write("mirror_rel\tsha256\tstatus\n")
        for r in led:
            fh.write("\t".join(r) + "\n")
    print(f"old_inputs: {len(led)} files ({m})")


def cmd_fetch(a):
    m = os.path.join(W2, "server_replay"); stage = os.path.join(m, "_fetched")
    os.makedirs(stage, exist_ok=True)
    rows = []
    with open(PATCHED_MAP) as fh:
        lines = [l.rstrip("\n") for l in fh if l.strip() and not l.startswith("#")]
    head = lines[0].split("\t")
    for l in lines[1:]:
        f = l.split("\t"); rows.append(dict(zip(head, f + [""] * (len(head) - len(f)))))
    DR = load_dr(m, "replay_w2")
    bad = [r for r in rows if r["mirror_rel"] != "dr_manifest.json" and DR.table_prefix(r["mirror_rel"].rstrip("/") + ("/x" if r["mirror_rel"].endswith("/") else "")) is None]
    if bad:
        raise SystemExit(f"patched map rows outside the patched path table: {[r['mirror_rel'] for r in bad]}")
    print(f"patched map: {len(rows)} rows, all under a prefix of the patched dr_paths.tsv")
    led = []
    for st, folder in FETCH_STEPS.items():
        if a.steps and st not in a.steps.split(","):
            continue
        d = os.path.join(stage, st)
        subprocess.run(["rsync", "-a", "--exclude", "objects/", "--exclude", "*.loom", f"{SERVER}:{SERVER_W2}/{folder}/", f"{d}/"], check=True)
        listed = {}
        for l in open(os.path.join(d, "outputs.sha256")):
            h, n = l.rstrip("\n").split(None, 1); listed[n.lstrip("*").removeprefix("./")] = h
        present = {os.path.relpath(os.path.join(dp, f), d) for dp, _, fs in os.walk(d) for f in fs if not f.endswith(".sha256")}
        skipped = sorted(n for n in listed if n.startswith("objects/") or n.endswith(".loom"))
        if present != set(listed) - set(skipped):
            raise SystemExit(f"{st}: present files differ from outputs.sha256 (minus the objects and looms left on the server): {sorted(present ^ (set(listed) - set(skipped)))[:5]}")
        for n in present:
            if sha256f(os.path.join(d, n)) != listed[n]:
                raise SystemExit(f"{st}/{n}: sha256 differs from outputs.sha256")
        print(f"  {st} ({folder}): {len(present)} files match outputs.sha256; left on the server: {len(skipped)} ({', '.join(skipped)})")
        for r in [r for r in rows if r["step"] == st and r["server_file"] not in ("-", "")]:
            hits = sorted(glob.glob(os.path.join(d, r["server_file"])))
            if not hits:
                raise SystemExit(f"{st}: {r['server_file']} not in the step output")
            for src in hits:
                dest = os.path.join(m, r["mirror_rel"] + os.path.basename(src) if r["mirror_rel"].endswith("/") else r["mirror_rel"])
                led.append((os.path.relpath(dest, m), f"server:{SERVER_W2}/{folder}/{os.path.relpath(src, d)}", sha256f(src), copy_in(src, dest)))
    man = os.path.join(DR_DIR, "rerun_replay_e2e", "dr_manifest.json")
    if os.path.exists(os.path.join(m, "W2_M00_manifest.tsv")):
        led = [tuple(l.rstrip("\n").split("\t")) for l in open(os.path.join(m, "W2_M00_manifest.tsv")).readlines()[1:]
               if not l.startswith("dr_manifest.json")] + led
    led.append(("dr_manifest.json", "rerun_replay_e2e/dr_manifest.json (server replay L00)", sha256f(man), copy_in(man, os.path.join(m, "dr_manifest.json"))))
    with open(os.path.join(m, "W2_M00_manifest.tsv"), "w") as fh:
        fh.write("mirror_rel\tsource\tsha256\tstatus\n")
        for r in led:
            fh.write("\t".join(r) + "\n")
    print(f"placed {len(led)} files into {m}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    sp.add_parser("retarget"); sp.add_parser("build-old")
    fe = sp.add_parser("fetch"); fe.add_argument("--steps", default="")
    r = sp.add_parser("run"); r.add_argument("--mirror", required=True); r.add_argument("--variant", required=True)
    r.add_argument("script"); r.add_argument("args", nargs=argparse.REMAINDER)
    a = ap.parse_args()
    {"retarget": cmd_retarget, "build-old": cmd_build_old, "fetch": cmd_fetch, "run": cmd_run}[a.cmd](a)


if __name__ == "__main__":
    main()
