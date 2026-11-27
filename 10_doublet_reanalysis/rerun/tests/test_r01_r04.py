#!/usr/bin/env python3
"""Tests of the fixes of audit's deferred findings R01-R04 (review record stage2_wave2_recheck section 3; report
review record stage3_r01_r04_fixes), local part. Synthetic or tampered copies only, in ~/Library/Caches/dr_r01r04_tests
(outside Dropbox); the mirrors are read, never written.
  R01  M00 l08_problems / semantic_checks on copies of the rerun_replay_e2e fetch: a zero-row L08 table is accepted only for a
       PB_top12 set that L06 recorded empty, with the set sha256 of the fetched L06 file
  R02  M00 L15 check: marker columns, rows = the sum of the per-group markers (0 rows allowed)
  R03  server_scripts/downstream/trx40/T_inputs_check.py --same-inputs-as on a synthetic replay relay: a re-verified relay
       record (time, verify_record_only, another folder relayed, more rows in steps.tsv) passes; another L12 file, another L12
       ok row or a missing reference record stops
  R04  rerun/lib/drstatus.py on the main and replay_e2e mirrors (read only), an undeclared item, run_local.py --status and
       M00 --check --require-computed on main (read only)
Usage: python3 rerun/tests/test_r01_r04.py"""
import os, sys, json, csv, shutil, hashlib, subprocess

R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.environ["DR_VARIANT"] = "replay_e2e"
sys.path.insert(0, R + "/rerun"); sys.path.insert(0, R + "/rerun/lib")
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"; sys.dont_write_bytecode = True
import M00_fetch as M
import drstatus
W = os.path.expanduser("~/Library/Caches/dr_r01r04_tests"); shutil.rmtree(W, ignore_errors=True); os.makedirs(W)
SRC = R + "/rerun_replay_e2e"; rows = M.load_map()
res = []


def rec(name, ok, detail=""):
    res.append(ok); print(("ok   " if ok else "FAIL ") + f"{name:44s} {detail}"[:260], flush=True)


def sha256(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
def md5(p): return hashlib.md5(open(p, "rb").read()).hexdigest()


def mirror_copy(name):
    d = f"{W}/m_{name}"; shutil.copytree(SRC + "/_fetched", d + "/_fetched")
    shutil.copyfile(SRC + "/dr_manifest.json", d + "/dr_manifest.json")
    q = "2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"
    os.makedirs(os.path.dirname(f"{d}/{q}")); shutil.copyfile(f"{SRC}/{q}", f"{d}/{q}")
    return d


def sem(name, mut, expect):
    """expect None: no problem; else a substring of one problem"""
    d = mirror_copy(name)
    if mut: mut(d + "/_fetched")
    p, dn, df = M.semantic_checks(d, "replay_e2e", rows)
    ok = (not p) if expect is None else any(expect in x for x in p)
    rec(name, ok, f"problems {len(p)} {p[:1] if p else ''}")


def rd_tsv(f): return list(csv.DictReader(open(f), delimiter="\t"))


def wr_tsv(f, rr, cols=None):
    cols = cols or list(rr[0].keys())
    with open(f, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rr)


def rewrite(f, fn):
    t = open(f).read(); open(f, "w").write(fn(t))


def header_only(f):
    h = open(f).readline(); open(f, "w").write(h)


def set_status(st, k, **kw):
    f = f"{st}/L08/L08_set_status.tsv"; rr = rd_tsv(f)
    for r in rr:
        if r["set"] == k: r.update({a: str(b) for a, b in kw.items()})
    cols = list(rr[0].keys()) + [c for c in kw if c not in rr[0]]
    wr_tsv(f, rr, cols)


def make_l06_empty(st):
    """L06 records PB_top12 with size 0 (empty file), L07 marks it not scorable"""
    g = f"{st}/L06/genesets/PB_top12.txt"; open(g, "w").close()
    rr = rd_tsv(f"{st}/L06/L06_set_sizes.tsv")
    for r in rr:
        if r["set"] == "PB_top12": r["n_genes"] = "0"; r["status"] = "not scorable: empty set"
    wr_tsv(f"{st}/L06/L06_set_sizes.tsv", rr)
    rr = rd_tsv(f"{st}/L07/L07_set_status.tsv")
    for r in rr:
        if r["set"] == "PB_top12": r["n_genes"] = "0"; r["n_in_matrix"] = "0"; r["status"] = "not scorable: empty set"
    wr_tsv(f"{st}/L07/L07_set_status.tsv", rr)
    return sha256(g)


def l08_empty_ok(st):
    shutil.rmtree(f"{st}/T04", ignore_errors=True)   # the stage-3 step T04 reads L06 too; its inputs record would flag the edited L06
    h = make_l06_empty(st); header_only(f"{st}/L08/PB_top12_per_mouse_cpm.csv")
    set_status(st, "PB_top12", sha256=h, n_genes=0, n_in_matrix=0, status="not scorable: empty set", rows=0)


# ---------------------------------------------------------------- R01 (L08)
print("== R01: L08 zero-row table only for an empty L06 set")
sem("R01 clean e2e (status without rows column)", None, None)
sem("R01 empty L06 set, zero-row table: accepted", l08_empty_ok, None)
sem("R01 zero-row table of a non-empty set", lambda st: header_only(f"{st}/L08/PB_top12_per_mouse_cpm.csv"), "L08 PB_top12: written with 0 rows")
sem("R01 empty status but L06 size 12", lambda st: (header_only(f"{st}/L08/PB_top12_per_mouse_cpm.csv"),
    set_status(st, "PB_top12", n_genes=0, n_in_matrix=0, status="not scorable: empty set", rows=0)), "L08 PB_top12: 0 genes, L06_set_sizes.tsv 12")
sem("R01 empty set, sha256 not the L06 file", lambda st: (l08_empty_ok(st), set_status(st, "PB_top12", sha256="0" * 64)), "set sha256")
sem("R01 empty status on the frozen old set", lambda st: (header_only(f"{st}/L08/PB_top12_per_mouse_cpm_old.csv"),
    set_status(st, "PB_top12_by_padj_old", n_genes=0, n_in_matrix=0, status="not scorable: empty set", rows=0)), "PB_top12_by_padj_old")
sem("R01 schema changed (cpm -> CPM)", lambda st: rewrite(f"{st}/L08/PB_top12_per_mouse_cpm.csv", lambda t: t.replace('"cpm"', '"CPM"', 1)), "columns ['Sample'")
sem("R01 rows column disagrees with the table", lambda st: set_status(st, "PB_top12", rows=143), "status rows 143")
sem("R01 a row missing (143 of 144)", lambda st: rewrite(f"{st}/L08/PB_top12_per_mouse_cpm.csv", lambda t: "".join(t.splitlines(True)[:-1])), "written with 143 rows")


# ---------------------------------------------------------------- R02 (L15)
def l15_all_zero(st):
    header_only(f"{st}/L15/cluster_marker_table.csv")
    rr = rd_tsv(f"{st}/L15/L15_group_status.tsv")
    for r in rr: r["markers"] = "0"; r["status"] = "zero: No features pass logfc.threshold threshold"
    wr_tsv(f"{st}/L15/L15_group_status.tsv", rr)
    j = json.load(open(f"{st}/L15/L15_summary.json")); j.update(markers=0, groups_with_markers=0, groups_zero_markers=len(rr))
    json.dump(j, open(f"{st}/L15/L15_summary.json", "w"))


print("== R02: L15 marker table")
sem("R02 every group zero, zero-row table: accepted", l15_all_zero, None)
sem("R02 a table row dropped", lambda st: rewrite(f"{st}/L15/cluster_marker_table.csv", lambda t: "".join(t.splitlines(True)[:-1])), "marker rows 10738, group status sum 10739")
sem("R02 cluster_gene column missing", lambda st: rewrite(f"{st}/L15/cluster_marker_table.csv",
    lambda t: "".join(",".join(l.split(",")[:-1]) + "\n" for l in t.splitlines())), "columns ['p_val'")
sem("R02 zero-row table but groups with markers", lambda st: header_only(f"{st}/L15/cluster_marker_table.csv"), "marker rows 0")

# ---------------------------------------------------------------- R03 (T_inputs_check.py --same-inputs-as), synthetic replay relay
print("== R03: T02 compares a normalized fingerprint of the T00 inputs")
TIC = R + "/server_scripts/downstream/trx40/T_inputs_check.py"
OLD = "38dfa88e2069746d178433025d5785f3"
COLS = ["step", "start", "end", "minutes", "status", "threads", "workers", "blas", "object", "object_md5", "design_manifest_md5", "allowed_types", "excluded_types"]


def relay(inp, extra_rows=(), time_="2026-10-21 16:07:00 JST", verify=False, folders=("L00", "L12")):
    """(re)write steps_replay.tsv, outputs.sha256 of each folder and RELAY_replay.json from the files present"""
    st = [dict(step="L00", start="2026-10-21 08:00:00", end="2026-10-21 08:05:00", minutes="5", status="ok", threads="1", workers="1", blas="1",
               object="both:/x", object_md5=OLD, design_manifest_md5="", allowed_types="PN_L6_Htr2c", excluded_types=""),
          dict(step="L12", start="2026-10-21 12:00:00", end="2026-10-21 12:10:00", minutes="10", status="ok", threads="1", workers="1", blas="1",
               object="analysis:/x", object_md5=OLD, design_manifest_md5="", allowed_types="PN_L6_Htr2c", excluded_types="")] + list(extra_rows)
    wr_tsv(f"{inp}/steps_replay.tsv", st, COLS)
    files = {}
    for s in folders:
        d = f"{inp}/{s}_replay"; names = sorted(n for n in os.listdir(d) if n != "outputs.sha256")
        open(f"{d}/outputs.sha256", "w").write("".join(f"{sha256(f'{d}/{n}')}  ./{n}\n" for n in names))
        files.update({f"{s}_replay/{n}": md5(f"{d}/{n}") for n in names})
    json.dump({"variant": "replay", "time": time_, "from": "ncnp-linux:x", "design_manifest_md5": "", "steps": ",".join(folders),
               "folders": list(folders), "verify_record_only": verify, "steps_tsv": {"file": "steps_replay.tsv", "md5": md5(f"{inp}/steps_replay.tsv")},
               "files_md5": files}, open(f"{inp}/RELAY_replay.json", "w"), indent=1)


def base_inputs(name):
    inp = f"{W}/r03_{name}/inputs"; os.makedirs(f"{inp}/L00_replay"); os.makedirs(f"{inp}/L12_replay")
    json.dump({"variant": "replay", "mode": "replay", "smoke": False, "objects": {"analysis": {"md5": OLD}, "all": {"md5": OLD}}},
              open(f"{inp}/L00_replay/dr_manifest.json", "w"))
    open(f"{inp}/L12_replay/barcodes.tsv", "w").write("c1\nc2\n"); open(f"{inp}/L12_replay/L12_summary.json", "w").write('{"nuclei": 2}\n')
    relay(inp)
    return inp


def tic(inp, step, out, ref=None):
    a = [sys.executable, TIC, "--step", step, "--variant", "replay", "--mode", "replay", "--inputs", inp, "--steps", "L00,L12", "--out", out]
    if ref: a += ["--same-inputs-as", ref]
    p = subprocess.run(a, capture_output=True, text=True)
    return p.returncode, (p.stdout + p.stderr).strip()


def r03(name, change, want_ok, expect=""):
    inp = base_inputs(name); t00 = f"{W}/r03_{name}/T00/T00_inputs.json"
    rc0, o0 = tic(inp, "T00", t00)
    rel0 = md5(f"{inp}/RELAY_replay.json")
    change(inp)
    rc, o = tic(inp, "T02", f"{W}/r03_{name}/T02/T02_inputs.json", ref=t00)
    j = json.load(open(f"{W}/r03_{name}/T02/T02_inputs.json")) if os.path.exists(f"{W}/r03_{name}/T02/T02_inputs.json") else {}
    relay_changed = md5(f"{inp}/RELAY_replay.json") != rel0
    ok = rc0 == 0 and ((rc == 0) if want_ok else (rc != 0 and expect in o))
    rec(f"R03 {name}", ok, f"T00 exit {rc0}; relay md5 changed {relay_changed}; T02 exit {rc}; "
        f"equal {j.get('same_inputs_as', {}).get('equal')}; {o.splitlines()[-1] if o else ''}")


def reverify(inp):   # what T00s_relay_via_mac.sh --verify-record --run does to the record, plus a later relay of L06 (T04)
    os.makedirs(f"{inp}/L06_replay"); open(f"{inp}/L06_replay/PB_top12.txt", "w").write("Gene1\n")
    relay(inp, extra_rows=[dict(step="L13", start="2026-10-21 20:00:00", end="2026-10-21 20:30:00", minutes="30", status="ok", threads="1", workers="1",
                                blas="1", object="all:/x", object_md5=OLD, design_manifest_md5="", allowed_types="", excluded_types="")],
          time_="2026-10-22 02:47:00 JST", verify=True, folders=("L00", "L06", "L12"))


def l12_changed(inp):
    open(f"{inp}/L12_replay/L12_summary.json", "w").write('{"nuclei": 2, "rerun": true}\n'); relay(inp)


def l12_rerun_row(inp):
    relay(inp, extra_rows=[dict(step="L12", start="2026-10-22 01:00:00", end="2026-10-22 01:10:00", minutes="10", status="ok", threads="1", workers="1",
                                blas="1", object="analysis:/x", object_md5=OLD, design_manifest_md5="", allowed_types="PN_L6_Htr2c", excluded_types="")])


r03("relay_reverified_same_inputs", reverify, True)
r03("relay_unchanged", lambda inp: None, True)
r03("L12_file_changed", l12_changed, False, "L12/L12_summary.json")
r03("L12_rerun_ok_row", l12_rerun_row, False, "L12 ok row in steps.tsv")
inp = base_inputs("ref_missing"); rc, o = tic(inp, "T02", f"{W}/r03_ref_missing/T02_inputs.json", ref=f"{W}/r03_ref_missing/none.json")
rec("R03 reference record missing", rc != 0 and "reference inputs record" in o, o.splitlines()[-1] if o else "")
inp = base_inputs("no_ref_given"); rc, o = tic(inp, "T00", f"{W}/r03_no_ref_given/T00_inputs.json")
j = json.load(open(f"{W}/r03_no_ref_given/T00_inputs.json"))
rec("R03 T00 record carries inputs_fingerprint", rc == 0 and len(j.get("inputs_fingerprint", {}).get("sha256", "")) == 64, str(j.get("inputs_fingerprint")))

# ---------------------------------------------------------------- R04 (analysis status apart from execution)
print("== R04: not computed reported apart from execution and tier completion")
sys.path.insert(0, R + "/rerun")
from run_local import STEPS
os.environ["DR_VARIANT"] = "main"
full = [s for s in STEPS if "full" in s[4]]
it = drstatus.scan_steps(R + "/rerun", full)
# (main changes while stage 3 runs: M07h and M08e were rescored with T04 on 2026-10-22; only declared steps may report items)
nmain = len(it); smain = sorted({i["step"] for i in it})
rec("R04 main mirror: every item in a declared step", nmain > 0 and set(smain) <= {"M07h", "M08e", "M13a"} and all(i["declared"] for i in it),
    f"{nmain} items in {smain}")
it = drstatus.scan_steps(R + "/rerun_replay_e2e", full)
rec("R04 replay_e2e mirror: none", it == [], f"{len(it)} items")
d = f"{W}/r04_undeclared"; os.makedirs(d)
open(f"{d}/x.tsv", "w").write("set\tstatus\nA\tnot computed: test\nB\tcomputed\n"); json.dump({"a": {"b": "Not computed (x)"}}, open(f"{d}/y.json", "w"))
it = drstatus.scan_steps(d, [("MX99", "-", [], ["x.tsv", "y.json", "missing.tsv"], {"full"})])
rep = drstatus.report(it, "full")
rec("R04 undeclared item flagged", len(it) == 2 and not any(i["declared"] for i in it) and "undeclared=2" in rep[0] and "UNDECLARED" in rep[1], rep[0][:90])
env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
p = subprocess.run([sys.executable, R + "/rerun/run_local.py", "--variant", "main", "--tier", "full", "--status"], capture_output=True, text=True, env=env)
rec("R04 run_local --status main", "EXECUTION (full, main): " in p.stdout and f"not_computed={nmain} in_steps={','.join(smain)} undeclared=0" in p.stdout
    and p.returncode == (0 if "not done:" not in p.stdout else 1),
    f"exit {p.returncode}; {[l for l in p.stdout.splitlines() if l.startswith(('EXECUTION', 'ANALYSIS'))]}")
p = subprocess.run([sys.executable, R + "/rerun/M00_fetch.py", "--variant", "main", "--check", "--tier", "full"], capture_output=True, text=True, env=env)
q = subprocess.run([sys.executable, R + "/rerun/M00_fetch.py", "--variant", "main", "--check", "--tier", "full", "--require-computed"], capture_output=True, text=True, env=env)
comp = "TIER COMPLETION (full): complete" in p.stdout   # (the stage-3 step T04 is in the map since 2026-10-22 02:51: INCOMPLETE until it runs)
tl = [l for l in p.stdout.splitlines() if l.startswith("TIER COMPLETION")]
rec("R04 M00 --check main: completion verdict, items listed apart", p.returncode == (0 if comp and "FETCHED-FILE HEALTH: ok" in p.stdout else 1)
    and f"ANALYSIS STATUS (full): not_computed={nmain} " in p.stdout
    and p.stdout.index("TIER COMPLETION") < p.stdout.index("ANALYSIS STATUS"), f"exit {p.returncode}; {tl}")
rec("R04 M00 --check --require-computed main fails", q.returncode == 1 and tl and tl[0] in q.stdout, f"exit {q.returncode}")
p = subprocess.run([sys.executable, R + "/rerun/M00_fetch.py", "--variant", "replay_e2e", "--check", "--tier", "core", "--require-computed"], capture_output=True, text=True, env=env)
rec("R04 M00 --check replay_e2e core: nothing not computed", p.returncode == 0 and "ANALYSIS STATUS (core): not_computed=0" in p.stdout and "not registered" not in p.stdout,
    f"exit {p.returncode}")
# run_local.py after a real (synthetic) step run: a fake step in a scratch mirror writes a "not computed" status; the run exits 0,
# prints EXECUTION and ANALYSIS STATUS apart, and appends the item to _run_logs/run_local_not_computed.tsv
import io, contextlib, importlib
import drpaths, run_local
sm = f"{W}/r04_runlocal_mirror"; sc = f"{W}/r04_runlocal_scripts"; os.makedirs(sm); os.makedirs(sc)
open(f"{sm}/M00_manifest.tsv", "w").write("mirror_rel\tsha256\tsource\n")
open(f"{sc}/fake_step.py", "w").write("open('out.tsv', 'w').write('set\\tstatus\\nA\\tnot computed: fake reason\\n')\n")
_mr, _S, _ST = drpaths.mirror_root, run_local.S, run_local.STEPS
drpaths.mirror_root = lambda v: sm; run_local.S = sc; run_local.STEPS = [("MZ01", "fake_step.py", [], ["out.tsv"], {"full"})]
buf = io.StringIO(); argv = sys.argv
try:
    sys.argv = ["run_local.py", "--variant", "smoke", "--steps", "MZ01"]
    with contextlib.redirect_stdout(buf):
        rc = run_local.main() or 0
finally:
    sys.argv = argv; drpaths.mirror_root, run_local.S, run_local.STEPS = _mr, _S, _ST
out = buf.getvalue(); nct = f"{sm}/_run_logs/run_local_not_computed.tsv"
rows_nc = rd_tsv(nct) if os.path.exists(nct) else []
rec("R04 run_local run: not computed recorded apart", rc == 0 and "EXECUTION: 1 step(s) run" in out and "not_computed=1 in_steps=MZ01 undeclared=1" in out
    and len(rows_nc) == 1 and rows_nc[0]["output_sha256"] == sha256(f"{sm}/out.tsv") and rows_nc[0]["declared"] == "False",
    f"exit {rc}; {[l for l in out.splitlines() if l.startswith(('EXECUTION', 'ANALYSIS'))]}; ledger rows {len(rows_nc)}")
print(f"{sum(res)}/{len(res)} cases as expected")
sys.exit(0 if all(res) else 1)
