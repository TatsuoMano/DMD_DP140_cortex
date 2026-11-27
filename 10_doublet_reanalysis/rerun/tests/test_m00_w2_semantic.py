#!/usr/bin/env python3
"""Negative tests of the wave-2 M00 semantic checks (integration 2026-10-21): copies of the real rerun_replay_e2e fetch, one field
tampered per case, in ~/Library/Caches/dr_w2_integration_pre/semneg (outside Dropbox). Usage: python3 rerun/tests/test_m00_w2_semantic.py"""
import os, sys, json, shutil
os.environ["DR_VARIANT"]="replay_e2e"; R=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0,R+"/rerun"); import M00_fetch as M
SRC=R+"/rerun_replay_e2e"; W=os.path.expanduser("~/Library/Caches/dr_w2_integration_pre/semneg"); rows=M.load_map()
def run(name, mut, expect):
    d=f"{W}/{name}"; shutil.rmtree(d, ignore_errors=True); shutil.copytree(SRC+"/_fetched", d+"/_fetched")
    shutil.copyfile(SRC+"/dr_manifest.json", d+"/dr_manifest.json"); os.makedirs(d+"/2026-04-27_results_inventory/F3_DP140_effect_genes")
    shutil.copyfile(SRC+"/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv", d+"/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv")
    if mut: mut(d+"/_fetched")
    p,dn,df=M.semantic_checks(d,"replay_e2e",rows)
    ok = (not p) if expect is None else any(expect in x for x in p)
    print("ok  " if ok else "FAIL", name, len(p), (p[:1] if p else ""))
def js(f, **kw):
    def m(st):
        j=json.load(open(f"{st}/{f}")); j.update(kw); json.dump(j, open(f"{st}/{f}","w"))
    return m
run("clean", None, None)
run("L05a_other_set", js("L05a/L05_set_used.json", set_md5="0"*32), "L05a: the run used another set")
run("L05b_old136_not_frozen", js("L05b_old136/L05_set_used.json", n_down=112), "L05b_old136: the run did not use the frozen old 136")
run("L05c_wrong_step", js("L05c/L05_set_used.json", step="L05d"), "L05c: L05_set_used.json belongs to")
run("L04old8_one_input", lambda st: js("L04old8/L04old8_manifest.json", summary={"counts":{}})(st), "both inputs")
run("L10_other_variant", js("L10/L10_run.json", variant="main"), "L10_run.json belongs to")
run("L10_types_differ", js("L10/L10_run.json", allowed_cell_types=["PN_L6_Htr2c","Astrocyte"]), "L10 fitted the types")
run("L11_seed", js("L11/L11_aucell_run.json", seed=1), "AUCell seed")
run("L11_nuclei", js("L11/L11_aucell_run.json", n_nuclei=3481), "L11 scored 3481 nuclei")

# ---- wave-2 fixes (2026-10-21, audit F05, F10, F11): L12/L13/L15 summaries, the T steps' inputs records, the replay L15 object,
# the fetched-folder check shared with --check, the local_ref exemption tied to run_local_steps.tsv, unknown --steps
import csv as _csv, subprocess as _sp
def tsvrow(step, **kw):
    def m(st):
        rows = list(_csv.DictReader(open(f"{st}/steps.tsv"), delimiter="\t")); fn = rows[0].keys()
        for r in rows:
            if r["step"] == step and r["status"] == "ok": r.update(kw)
        w = _csv.DictWriter(open(f"{st}/steps.tsv", "w"), fieldnames=fn, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    return m
def inputs_rec(tst, ls, n, h):
    def m(st):
        j = json.load(open(f"{st}/{tst}/{tst}_inputs.json")); j["folders"][ls]["files_md5"][n] = h; json.dump(j, open(f"{st}/{tst}/{tst}_inputs.json", "w"))
    return m
run("L15_replay_obj_is_frozen", tsvrow("L15", object_md5="38dfa88e2069746d178433025d5785f3"), "L15: steps.tsv object_md5")
run("L15_groups_failed", js("L15/L15_summary.json", groups_failed=1), "L15: not every group tested")
run("L15_test_hook", js("L15/L15_summary.json", test_hook_groups=["1"]), "L15: not every group tested")
run("L12_other_object", js("L12/L12_summary.json", object={"md5": "0"*32}), "L12: L12_summary.json object md5")
run("L13_other_variant", js("L13/L13_summary.json", variant="main"), "L13: L13_summary.json belongs to")
run("T03_read_other_L02", inputs_rec("T03", "L02", "cw_full_mdx23_vs_mdx52.csv", "f"*32), "T03: read L02/cw_full_mdx23_vs_mdx52.csv")
run("T03_inputs_problems", js("T03/T03_inputs.json", problems=["x"]), "T03: inputs record")
run("T01_read_other_L12", inputs_rec("T01", "L12", "L12_summary.json", "e"*32), "T01: read L12/L12_summary.json")
run("T00_other_inputs_record", js("T00/T00_summary.json", inputs_record_md5="0"*32), "T00_summary.json names another inputs record")
run("T00_no_inputs_record", lambda st: os.remove(f"{st}/T00/T00_inputs.json"), "T00: T00_inputs.json missing")
def tamper(st):
    p = f"{st}/T03/T03_summary.json"; open(p, "a").write(" ")
d = f"{W}/fetched_tamper"; shutil.rmtree(d, ignore_errors=True); shutil.copytree(SRC + "/_fetched", d + "/_fetched"); tamper(d + "/_fetched")
pb, _ = M.verify_fetched_dir(d + "/_fetched", "T03"); pc, _ = M.verify_fetched_dir(SRC + "/_fetched", "T03")
print("ok  " if (pb and not pc) else "FAIL", "verify_fetched_dir (shared with --check): tampered T03 file caught, real fetch clean", pb[:1])
rh = M.local_run_hashes(SRC); rel = "2026-09-03_full_reaudit/K_pb_modules/pn_per_animal_modules.csv"
cur = M.sha256f(os.path.join(SRC, rel)) if os.path.exists(os.path.join(SRC, rel)) else None
print("ok  " if (cur and M.rewritten_by_local_step(SRC, rel, cur) and not M.rewritten_by_local_step(SRC, rel, "0"*64)) else "FAIL",
      "local_ref exemption tied to the run_local_steps.tsv hash (M02p pn_per_animal_modules.csv; a changed file is not exempt)")
r = _sp.run([sys.executable, R + "/rerun/M00_fetch.py", "--variant", "replay_e2e", "--source", "server", "--tier", "full", "--steps", "L99", "--dry-run"], capture_output=True, text=True)
print("ok  " if r.returncode != 0 and "no server row" in (r.stdout + r.stderr) else "FAIL", "unknown --steps refused:", (r.stdout + r.stderr).strip().splitlines()[-1][:120])
r = _sp.run([sys.executable, R + "/rerun/M00_fetch.py", "--variant", "replay_e2e", "--source", "server", "--tier", "core", "--steps", "L15", "--dry-run"], capture_output=True, text=True)
print("ok  " if r.returncode != 0 and "no server row of tier core" in (r.stdout + r.stderr) else "FAIL", "--tier core --steps L15 refused (not silently empty)")
