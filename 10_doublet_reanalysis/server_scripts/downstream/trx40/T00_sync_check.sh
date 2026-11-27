#!/usr/bin/env bash
# T00: check the inputs relayed to ncnp-trx40 and assemble the scDRS h5ad (RERUN_PLAN.md 5-2 T00; GAPS 31). Stage 2 wave 2,
# 2026-10-21. T00 copies nothing: the hand-over (T00s) is done from the Mac by rerun/relay/T00s_relay_via_mac.sh, because
# ncnp-trx40 cannot reach ncnp-linux (the driver's --sync assumes it can; see the driver patch).
# Checks, in order (each failure stops the step):
#   1. RAM: the bad pages are retired (_trx40_env.sh trx40_ram_check); load average recorded
#   2. the relay record RELAY_<variant>.json: variant, the 06 manifest md5 (main: equal to the gate and the synced manifest),
#      and every relayed folder against its outputs.sha256
#   3. L00_<variant>/dr_manifest.json: variant and mode; main: object md5 = the 06 manifest's analysis object md5
#   4. L12_<variant>/L12_summary.json: variant, mode, object md5 = the run manifest's analysis object, nuclei = analysis_total,
#      md5 of every part
#   5. assembly: T00_assemble_h5ad.py in the scDRS environment -> dr_<variant>.h5ad (X = counts as float64 CSR, cells x genes,
#      obs from obs.csv, var = genes), then h5ad_digest.py of the h5ad and of the parts must agree
# Wave-2 fixes (audit review F05, 2026-10-21): checks 2-3 now run through T_inputs_check.py (relay record, relayed steps.tsv
# rows of L00 and L12 with their object md5 and run order, every relayed file against the relay record, L00 manifest against
# the approved 06 manifest and gate or the frozen old object), which writes T00_inputs.json (hashes of every file consumed);
# T00_summary.json records the md5 of the relay record and of T00_inputs.json. T02 checks the md5 of T00_inputs.json and,
# since the audit recheck R03 (2026-10-22), compares the normalized fingerprint of its L00/L12 inputs with the relay of the day
# (T_inputs_check.py --same-inputs-as); the relay record md5 is kept as history only.
# Outputs (DR_STEP_OUT): dr_<variant>.h5ad, digest_h5ad.json, digest_parts.json, T00_inputs.json, T00_summary.json
set -Eeuo pipefail
export TZ=Asia/Tokyo
HERE=$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")
source "$HERE/_trx40_env.sh"
: "${DR_STEP_OUT:?run through run_downstream.sh}" "${VARIANT:?}" "${DR_MODE:?}"
IN=$(trx40_inputs); OUT=$DR_STEP_OUT; mkdir -p "$OUT"
[[ -e $OUT/T00_summary.json ]] && { echo "$OUT already holds a T00 run" >&2; exit 65; }
log() { echo "$(date '+%F %T') | T00 | $*"; }
case "$DR_MODE" in main|replay) ;; *) echo "T00 assembles the scDRS h5ad for main and replay only (mode $DR_MODE)" >&2; exit 64 ;; esac
trx40_ram_check
log "load average: $(cut -d' ' -f1-3 /proc/loadavg), cores $(nproc)"

REL=$IN/RELAY_$VARIANT.json
[[ -r $REL ]] || { echo "STOP: $REL missing: relay the inputs first (rerun/relay/T00s_relay_via_mac.sh --variant $VARIANT)" >&2; exit 66; }
for d in L00 L12; do trx40_check_dir_sha "$IN/${d}_$VARIANT"; done
trx40_check_inputs T00 L00,L12 || { echo "STOP: T00 inputs do not derive from the approved inputs (see above)" >&2; exit 66; }   # F05
RM=$(trx40_run_manifest)
[[ $RM == "$IN/L00_$VARIANT/dr_manifest.json" ]] || cmp -s "$RM" "$IN/L00_$VARIANT/dr_manifest.json" || { echo "STOP: the run manifest $RM is not the relayed L00 manifest" >&2; exit 66; }
python3 - "$REL" "$RM" "$IN/L12_$VARIANT/L12_summary.json" "$VARIANT" "$DR_MODE" "$IN" <<'PY'
import hashlib, json, os, sys
rel, rm, l12, var, mode, inp = sys.argv[1:]
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
R = json.load(open(rel)); M = json.load(open(rm)); S = json.load(open(l12))
bad = []
if R.get("variant") != var: bad.append(f"relay record is for {R.get('variant')}")
if M.get("variant") != var or M.get("mode") != mode: bad.append(f"run manifest is {M.get('variant')}/{M.get('mode')}")
if M.get("smoke") is not False: bad.append("run manifest smoke is not false")
if S.get("variant") != var or S.get("mode") != mode: bad.append(f"L12 summary is {S.get('variant')}/{S.get('mode')}")
if S["object"]["md5"] != M["objects"]["analysis"]["md5"]: bad.append("L12 read another object than L00's analysis object")
if S["nuclei"] != M["nuclei"]["analysis_total"]: bad.append("L12 nuclei differ from analysis_total")
for k, v in S["parts"].items():
    p = os.path.join(inp, f"L12_{var}", v["file"])
    if md5(p) != v["md5"]: bad.append(f"L12 part {v['file']} md5 differs from the summary")
if mode == "main":
    dm = os.path.join(inp, "06_manifest.json"); gate = os.path.join(inp, "GATE_DESIGN_A6_APPROVED")
    D = json.load(open(dm)); g = [l.split("=", 1)[1].strip() for l in open(gate) if l.startswith("manifest_md5=")]
    if not g or g[0] != md5(dm): bad.append("gate does not match the synced 06 manifest")
    if R.get("design_manifest_md5") != md5(dm): bad.append("relay record names another 06 manifest")
    if M["design_manifest"]["md5"] != md5(dm): bad.append("L00 ran under another 06 manifest")
    if D["variants"][D["objects"]["main"]]["md5"] != M["objects"]["analysis"]["md5"]: bad.append("L00 analysis object is not the 06 manifest's")
for k, v in R.get("files_md5", {}).items():
    p = os.path.join(inp, k)
    if not os.path.exists(p) or md5(p) != v: bad.append(f"relayed {k} differs from the md5 on ncnp-linux")
print("\n".join("STOP: " + b for b in bad) if bad else "inputs ok: relay record, run manifest, L12 summary and parts")
sys.exit(1 if bad else 0)
PY

trx40_scdrs_env
H5=$OUT/dr_$VARIANT.h5ad
OMP_NUM_THREADS=1 python "$HERE/T00_assemble_h5ad.py" "$IN/L12_$VARIANT" "$H5"
OMP_NUM_THREADS=1 python "$HERE/../compare/h5ad_digest.py" h5ad "$H5" > "$OUT/digest_h5ad.json"
OMP_NUM_THREADS=1 python "$HERE/../compare/h5ad_digest.py" parts "$IN/L12_$VARIANT" > "$OUT/digest_parts.json"
cmp -s "$OUT/digest_h5ad.json" "$OUT/digest_parts.json" || { echo "STOP: the assembled h5ad differs from its parts" >&2; exit 67; }
python - "$OUT" "$VARIANT" "$DR_MODE" "$H5" "$REL" <<'PY'
import hashlib, json, os, sys
out, var, mode, h5, rel = sys.argv[1:]
h = hashlib.md5()
with open(h5, "rb") as f:
    for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
json.dump({"step": "T00", "variant": var, "mode": mode, "h5ad": os.path.basename(h5), "h5ad_md5": h.hexdigest(),
           "digest": json.load(open(os.path.join(out, "digest_h5ad.json"))), "relay_record": rel, "relay_record_md5": md5(rel),
           "inputs_record_md5": md5(os.path.join(out, "T00_inputs.json"))}, open(os.path.join(out, "T00_summary.json"), "w"), indent=1)
PY
log "T00 COMPLETE: $H5"
