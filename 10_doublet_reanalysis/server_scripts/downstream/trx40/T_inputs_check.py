#!/usr/bin/env python3
"""T_inputs_check.py: derivation check of the inputs a T step reads on ncnp-trx40 (audit wave-2 review F05, 2026-10-21).

The T steps read folders of L steps that ran on ncnp-linux and were relayed through the Mac (rerun/relay/T00s_relay_via_mac.sh)
into <DR_ROOT>/inputs/ (L00_<v>/, L02_<v>/, L02w_<v>/, L03_<v>/, L06_<v>/, L12_<v>/), with the relay record RELAY_<v>.json and the
ncnp-linux steps.tsv of the variant (steps_<v>.tsv). The driver's object check does not cover them (object column "-"), so
every T step calls this script before it computes anything. It checks, and stops on any failure:
  1. variant and mode: main or replay only (the sensitivity variants run no T step, addendum 1 A6 D-e)
  2. the relay record: its variant; main: its 06 manifest md5 = the relayed 06_manifest.json = the md5 in the relayed
     GATE_DESIGN_A6_APPROVED, and the 06 manifest is complete, not a smoke run (smoke false, no smoke_reasons) with an
     addendum-2 commit; replay: no 06 manifest
  3. the relayed steps.tsv: present, md5 = the relay record's; for every L step read, the last ok row: object md5 = the L00
     manifest's md5 of the object the step read (all-nuclei for role all, analysis otherwise), 06 manifest md5 = the relayed
     manifest (main) or empty (replay), and its start after the end of the last ok row of each step it reads (L00 for every
     step, L02 for L02w, L02w and L03 for L06): no outputs of separate runs
  4. every relayed folder read: passes its outputs.sha256 and holds exactly the files of the relay record, each with the md5
     the relay record took on ncnp-linux
  5. the L00 manifest: variant and mode, smoke false; main: its 06 manifest md5 = the relayed manifest and its analysis and
     all-nuclei objects = the 06 manifest's objects of main; replay: both objects = the frozen old object (38dfa88e...)
  6. optional --allowed-types / --h5ad-allowed: the step's DR_ALLOWED_TYPES from the current driver run (never the h5ad);
     the h5ad's allowed_type must give the same set, else the h5ad is stale
  7. optional --same-inputs-as <T00_inputs.json> (audit recheck R03, 2026-10-22; used by T02): the inputs this step reads now
     must be the inputs T00 was built from, compared as a normalized fingerprint (fingerprint() below: variant, mode, the L00
     manifest's object md5, the 06 manifest and gate md5, and for each L step that T00 read (L00, L12) the md5 of every
     relayed file and its ok row in steps.tsv). The relay record itself (its time, verify_record_only, the folders relayed for
     other steps) and the md5 of the whole relayed steps.tsv are not part of it, so re-verifying the relay (--verify-record) or
     relaying the T03 inputs later does not refuse a T00 built from the same files; another L00 or L12 file, another ok row
     (a rerun) or another 06 manifest does. The relay record md5 stays in both inputs records (history).
Writes --out (<DR_STEP_OUT>/<step>_inputs.json): every check, the md5 of every file consumed (relayed files, relay record,
steps.tsv, 06 manifest and gate, extra files given with --consumed), the L steps' rows and the fingerprint of the L steps read
(inputs_fingerprint). Read only apart from --out."""
import argparse, csv, hashlib, json, os, re, sys, time

OLD_OBJECT_MD5 = "38dfa88e2069746d178433025d5785f3"
DEPS = {"L00": [], "L01": ["L00"], "L02": ["L00"], "L02w": ["L00", "L02"], "L03": ["L00"], "L06": ["L00", "L02w", "L03"], "L12": ["L00"]}   # L06: T04 (stage 3, D3)
ap = argparse.ArgumentParser()
ap.add_argument("--step", required=True); ap.add_argument("--variant", required=True); ap.add_argument("--mode", required=True)
ap.add_argument("--inputs", required=True); ap.add_argument("--steps", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--consumed", nargs="*", default=[], help="extra files read by the step (md5 recorded)")
ap.add_argument("--allowed-types", default=None, help="DR_ALLOWED_TYPES of the driver run (comma-separated)")
ap.add_argument("--h5ad-allowed", default=None, help="h5ad whose obs allowed_type must give the same set")
ap.add_argument("--same-inputs-as", default=None, help="an inputs record (T00_inputs.json) whose L-step inputs must equal this step's (R03)")
A = ap.parse_args()


def fingerprint(rec, steps):
    """R03: normalized fingerprint of the L-step inputs in an inputs record (no time, no relay-record md5, no other steps)."""
    fo = rec.get("folders") or {}
    comp = {"variant": rec.get("variant"), "mode": rec.get("mode"), "object_md5": rec.get("object_md5"),
            "design_manifest_md5": (rec.get("design_manifest") or {}).get("md5"), "gate_md5": (rec.get("gate") or {}).get("md5"),
            "folders": {s: {"files_md5": (fo.get(s) or {}).get("files_md5"), "steps_row": (fo.get(s) or {}).get("steps_row")} for s in sorted(steps)}}
    return hashlib.sha256(json.dumps(comp, sort_keys=True).encode()).hexdigest(), comp


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


bad, rec = [], {"step": A.step, "variant": A.variant, "mode": A.mode, "checked_at": time.strftime("%Y-%m-%d %H:%M:%S %z"),
                "inputs_dir": A.inputs, "folders": {}, "consumed": {}}
V, IN = A.variant, A.inputs
steps = [s for s in A.steps.split(",") if s]
if A.mode not in ("main", "replay") or (A.mode == "main") != (V == "main") or (A.mode == "replay") != (V == "replay"):
    sys.exit(f"STOP: {A.step} runs for main and replay only (variant {V}, mode {A.mode})")
if "L00" not in steps:
    steps = ["L00"] + steps

# ---- 2. relay record (and 06 manifest + gate for main)
relf = os.path.join(IN, f"RELAY_{V}.json")
if not os.path.exists(relf):
    sys.exit(f"STOP: {relf} missing: relay the inputs first (rerun/relay/T00s_relay_via_mac.sh --variant {V} --run)")
R = json.load(open(relf)); rec["relay_record"] = {"file": relf, "md5": md5(relf)}
files_md5 = R.get("files_md5", {})
if R.get("variant") != V:
    bad.append(f"relay record is for {R.get('variant')}")
dm5 = None
if A.mode == "main":
    dm, gate = os.path.join(IN, "06_manifest.json"), os.path.join(IN, "GATE_DESIGN_A6_APPROVED")
    if not (os.path.exists(dm) and os.path.exists(gate)):
        bad.append("06_manifest.json or GATE_DESIGN_A6_APPROVED not relayed")
    else:
        dm5 = md5(dm); D = json.load(open(dm))
        g = [l.split("=", 1)[1].strip() for l in open(gate) if l.startswith("manifest_md5=")]
        if not g or g[0] != dm5: bad.append("the relayed gate does not name the relayed 06 manifest")
        if R.get("design_manifest_md5") != dm5: bad.append("the relay record names another 06 manifest")
        if files_md5.get("06_manifest.json") != dm5: bad.append("relayed 06 manifest differs from the md5 taken on ncnp-linux")
        if D.get("schema") != "design_A_06" or D.get("complete") is not True or D.get("smoke") is not False or D.get("smoke_reasons") != [] \
                or not re.fullmatch(r"[0-9a-f]{7,40}", str(D.get("addendum2_commit"))):
            bad.append("06 manifest is not a complete, non-smoke design-A manifest")
        rec["design_manifest"] = {"file": dm, "md5": dm5}; rec["gate"] = {"file": gate, "md5": md5(gate)}
else:
    if R.get("design_manifest_md5"): bad.append("replay relay record names a 06 manifest")

# ---- 3. relayed steps.tsv of the variant
st_info = R.get("steps_tsv") or {}
stf = os.path.join(IN, st_info.get("file", f"steps_{V}.tsv"))
rows = {}
if not st_info or not os.path.exists(stf):
    bad.append(f"relayed steps.tsv missing ({stf}); relay again with the current T00s_relay_via_mac.sh (it relays steps.tsv since 2026-10-21)")
else:
    if md5(stf) != st_info.get("md5"): bad.append("relayed steps.tsv differs from the relay record")
    rec["steps_tsv"] = {"file": stf, "md5": md5(stf)}
    for r in csv.DictReader(open(stf), delimiter="\t"):
        if r.get("status") == "ok":
            rows[r["step"]] = r

# ---- 4. relayed folders
for s in steps:
    d = os.path.join(IN, f"{s}_{V}"); pre = f"{s}_{V}/"
    if not os.path.isdir(d) or not os.path.exists(os.path.join(d, "outputs.sha256")):
        bad.append(f"{d} not relayed (no outputs.sha256)"); continue
    listed = {}
    for l in open(os.path.join(d, "outputs.sha256")):
        if l.strip():
            h, n = l.rstrip("\n").split(None, 1); listed[n.lstrip("*").removeprefix("./")] = h
    present = {os.path.relpath(os.path.join(dp, f), d) for dp, _, fs in os.walk(d) for f in fs if f != "outputs.sha256"}
    if present != set(listed):
        bad.append(f"{d}: files present differ from outputs.sha256 ({sorted(present ^ set(listed))[:3]})")
    relayed = {k[len(pre):]: v for k, v in files_md5.items() if k.startswith(pre)}
    if set(relayed) != present:
        bad.append(f"{d}: files present differ from the relay record ({sorted(set(relayed) ^ present)[:3]})")
    fm = {}
    for n in sorted(present):
        p = os.path.join(d, n); h5 = md5(p); fm[n] = h5
        if n in listed and sha256(p) != listed[n]: bad.append(f"{d}/{n}: sha256 differs from outputs.sha256")
        if relayed.get(n) != h5: bad.append(f"{d}/{n}: md5 differs from the relay record (ncnp-linux)")
    rec["folders"][s] = {"dir": d, "files_md5": fm, "outputs_sha256_md5": md5(os.path.join(d, "outputs.sha256"))}

# ---- 5. L00 manifest
mf = os.path.join(IN, f"L00_{V}", "dr_manifest.json")
M = json.load(open(mf)) if os.path.exists(mf) else {}
if not M:
    bad.append(f"{mf} missing")
else:
    rec["l00_manifest"] = {"file": mf, "md5": md5(mf)}
    if M.get("variant") != V or M.get("mode") != A.mode or M.get("smoke") is not False:
        bad.append(f"L00 manifest is {M.get('variant')}/{M.get('mode')} smoke {M.get('smoke')}")
    objs = {k: (M.get("objects") or {}).get(k, {}).get("md5") for k in ("analysis", "all")}
    rec["object_md5"] = objs
    if A.mode == "main" and dm5:
        D = json.load(open(os.path.join(IN, "06_manifest.json")))
        if (M.get("design_manifest") or {}).get("md5") != dm5: bad.append("L00 ran under another 06 manifest")
        want = {"analysis": D["variants"][D["objects"]["main"]]["md5"], "all": D["variants"][D["objects_all"]["main"]]["md5"]}
        if objs != want: bad.append(f"L00 objects {objs} are not the 06 manifest's objects of main {want}")
    if A.mode == "replay" and objs != {"analysis": OLD_OBJECT_MD5, "all": OLD_OBJECT_MD5}:
        bad.append(f"replay L00 objects {objs} are not the frozen old object")
    # ---- 3 (rows), now that the object md5 are known
    for s in steps:
        r = rows.get(s)
        if r is None:
            bad.append(f"{s}: no ok row in the relayed steps.tsv"); continue
        role = r.get("object", "").split(":", 1)[0]
        want = objs["all"] if role == "all" else objs["analysis"]
        if r.get("object_md5") != want: bad.append(f"{s}: steps.tsv object_md5 {r.get('object_md5')} is not the L00 manifest's {role} object")
        if (r.get("design_manifest_md5") or "") != (dm5 or ""): bad.append(f"{s}: steps.tsv 06 manifest md5 {r.get('design_manifest_md5')!r}")
        for dep in DEPS.get(s, ["L00"]):
            if dep in rows and r["start"] < rows[dep]["end"]:
                bad.append(f"{s} started {r['start']} before the last ok {dep} ended {rows[dep]['end']}")
        rec["folders"].setdefault(s, {})["steps_row"] = {k: r.get(k) for k in ("start", "end", "status", "object", "object_md5", "design_manifest_md5", "allowed_types")}

# ---- 6. allowed types from the current driver run
if A.allowed_types is not None:
    al = sorted(t for t in A.allowed_types.split(",") if t)
    rec["allowed_types"] = al
    if not al: bad.append("DR_ALLOWED_TYPES is empty")
    if A.h5ad_allowed:
        import h5py, numpy as np
        f = h5py.File(A.h5ad_allowed, "r")
        dec = lambda a: np.array([x.decode() if isinstance(x, bytes) else x for x in a])
        ct = dec(f["obs/cell_type/categories"][:])[f["obs/cell_type/codes"][:]]; flag = f["obs/allowed_type"][:].astype(bool)
        h5al = sorted(set(ct[flag]))
        rec["h5ad_allowed_types"] = h5al
        if h5al != al: bad.append(f"the h5ad's allowed_type gives {h5al}, the driver allows {al}: the h5ad is stale")
for p in A.consumed:
    rec["consumed"][p] = md5(p) if os.path.exists(p) else "MISSING"
    if not os.path.exists(p): bad.append(f"consumed file {p} missing")
rec["inputs_fingerprint"] = {"steps": sorted(steps), "sha256": fingerprint(rec, steps)[0]}
# ---- 7. R03: the L-step inputs of this step = those of the reference record (T00), by normalized fingerprint
if A.same_inputs_as:
    ref = json.load(open(A.same_inputs_as)) if os.path.exists(A.same_inputs_as) else None
    if ref is None:
        bad.append(f"reference inputs record {A.same_inputs_as} missing")
    else:
        rs = sorted(s for s in (ref.get("folders") or {}) if s.startswith("L"))
        if ref.get("problems"): bad.append(f"the reference inputs record lists problems: {ref.get('problems')}")
        if not set(rs) <= set(steps): bad.append(f"the reference read {rs}, this step checked {sorted(steps)}")
        fr, cr = fingerprint(ref, rs); fc, cc = fingerprint(rec, rs)
        diff = [k for k in ("variant", "mode", "object_md5", "design_manifest_md5", "gate_md5") if cr[k] != cc[k]]
        for s in rs:
            a, b = cr["folders"][s], cc["folders"][s]
            fa, fb = a["files_md5"] or {}, b["files_md5"] or {}
            diff += [f"{s}/{n}" for n in sorted(set(fa) | set(fb)) if fa.get(n) != fb.get(n)]
            if a["steps_row"] != b["steps_row"]: diff.append(f"{s} ok row in steps.tsv")
        rec["same_inputs_as"] = {"record": A.same_inputs_as, "record_md5": md5(A.same_inputs_as), "steps": rs,
                                 "fingerprint_reference": fr, "fingerprint_now": fc, "equal": fr == fc, "differences": diff}
        if fr != fc:
            bad.append(f"the inputs differ from those of {os.path.basename(A.same_inputs_as)} (fingerprint): {diff[:5] or 'see record'}")
rec["problems"] = bad
os.makedirs(os.path.dirname(os.path.abspath(A.out)), exist_ok=True)
if os.path.exists(A.out):
    sys.exit(f"STOP: {A.out} exists (never overwritten)")
json.dump(rec, open(A.out, "w"), indent=1)
print("\n".join("STOP: " + b for b in bad) if bad else f"inputs ok ({A.step}): relay record, steps.tsv rows, relayed files, L00 manifest"
      + (", 06 manifest and gate" if A.mode == "main" else ", frozen old object"))
sys.exit(1 if bad else 0)
