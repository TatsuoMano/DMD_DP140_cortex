#!/usr/bin/env bash
# T00s relay (stage 2 wave 2, 2026-10-21; RERUN_PLAN.md 5-2 T00s, audit C06-03). Runs on the Mac.
# ncnp-trx40 cannot reach ncnp-linux (hostname not resolved, no key accepted; wave-1 report, open issue 3), so the driver's
# `--sync` (rsync from ncnp-trx40 to ncnp-linux) cannot work. This script streams the hand-over through the Mac instead
# (ssh ncnp-linux tar | ssh ncnp-trx40 tar; nothing is stored on the Mac) and computes nothing.
#
# What is relayed to ncnp-trx40 ~/projects/DMD-research/doublet_reanalysis_2026-10-20/inputs/ (the driver's DESIGN_DIR and
# STAGE1_DIR there):
#   main:   stage1b_designA/06_manifest.json and GATE_DESIGN_A6_APPROVED (validated on the Mac first: schema, complete, smoke
#           false, empty smoke_reasons, addendum2_commit, gate md5 = manifest md5) and the 04 manifest it names (md5 checked)
#   every variant (main, replay): the step folders downstream/<variant>/{L00,L02,L02w,L03,L06,L12} as L00_<variant>/ ... ;
#           (stage 3, D3, 2026-10-22: L06, the gene sets that T04 scores in the Velmeshev nuclei)
#           each must have an ok row in downstream/<variant>/steps.tsv (main) and its outputs.sha256, which is checked again
#           on ncnp-trx40 after the copy. The full RDS objects are NOT relayed: T00 and T01 read the L12 parts and the
#           PN_L6_Htr2c subset that L12 writes (the link from ncnp-linux to the Mac ran at about 0.1 MB/s on 2026-10-21).
#   RELAY_<variant>.json: what was relayed, from where, with the md5 on ncnp-linux, the 06 manifest md5, and the time.
#   replay: the step folders come from downstream/replay/ (L00, L02, L02w, L03) and, for L12, from --l12-dir (the wave-2
#           replay ran L12 directly into downstream/replay_w2/L12_v2/ while the driver was held by the core chain).
# Never overwrites: a target folder that exists stops the run (REDO=1 moves it to inputs/_superseded/<name>_<time>).
# Usage: bash T00s_relay_via_mac.sh --variant main|replay [--steps L00,L02,L02w,L03,L06,L12] [--l12-dir <linux path>] [--stage-dir <Mac dir>] [--run]
#        --stage-dir (integration 2026-10-21): copy through a cache folder on the Mac with resumable rsync instead of the
#        direct tar stream (which broke twice for the L12 parts); the cache must lie outside Dropbox, e.g. ~/Library/Caches/dr_relay/stage
#        default: dry run (prints the plan and the sizes; copies nothing)
#        --deploy-scripts: copy the trx40 step scripts (server_scripts/downstream/trx40/, _dr_env.R, compare/h5ad_digest.py,
#        run_downstream.sh, _notify.sh) to ncnp-trx40 scripts/ and check md5 (no relay of data)
#        --verify-record (wave-2 fixes, 2026-10-21): copy no step folder; check that every folder already relayed for the
#        variant (L00, L02, L02w, L03, L06, L12 present in inputs/) holds the same files with the same md5 as on ncnp-linux now,
#        relay steps.tsv, and write a complete RELAY_<variant>.json (the previous one is kept with a time suffix). Since the
#        audit recheck R03 (2026-10-22) T02 compares a normalized fingerprint of the L00/L12 inputs with T00's, not the md5
#        of this record, so re-verifying or relaying the T03 inputs later does not force T00 to be rebuilt
# Records (audit wave-2 review F05, 2026-10-21): every --run also relays downstream/<variant>/steps.tsv as inputs/steps_<variant>.tsv
# (the T steps check the ok rows of the L steps they read: object md5, 06 manifest md5, run order) and writes a relay record
# that covers every relayed folder of the variant present on ncnp-trx40, not only the ones copied in this call: a folder not
# copied now is checked file by file (md5 on ncnp-linux = md5 on ncnp-trx40) before it is listed.
# written for the macOS bash 3.2 (no associative arrays)
set -Eeuo pipefail
LINUX=ncnp-linux; TRX=ncnp-trx40
LROOT=${DMD_SCI3_ROOT}/doublet_reanalysis_2026-10-20
TROOT='~/projects/DMD-research/doublet_reanalysis_2026-10-20'
HERE=$(cd "$(dirname "$0")" && pwd); SS=$(cd "$HERE/../../server_scripts" && pwd)
VARIANT=""; STEPS=L00,L02,L02w,L03,L06,L12; L12DIR=""; RUN=0; DEPLOY=0; STAGE=""; VERIFY=0; ALLSTEPS="L00 L02 L02w L03 L06 L12"   # L06: stage 3 (D3)
while [[ $# -gt 0 ]]; do case "$1" in
  --variant) VARIANT=$2; shift 2 ;; --steps) STEPS=$2; shift 2 ;; --l12-dir) L12DIR=$2; shift 2 ;;
  --run) RUN=1; shift ;; --deploy-scripts) DEPLOY=1; shift ;; --stage-dir) STAGE=$2; shift 2 ;; --verify-record) VERIFY=1; shift ;; *) echo "unknown argument $1" >&2; exit 64 ;; esac; done
md5l() { /sbin/md5 -q "$1"; }
if [[ $DEPLOY == 1 ]]; then
  FILES=(run_downstream.sh _notify.sh downstream/_dr_env.R downstream/compare/h5ad_digest.py $(cd "$SS" && ls downstream/trx40/* | grep -v __pycache__))
  for f in "${FILES[@]}"; do
    ssh "$TRX" "mkdir -p $TROOT/scripts/$(dirname "$f")"
    scp -q "$SS/$f" "$TRX:${TROOT#\~/}/scripts/$f"
    r=$(ssh "$TRX" "md5sum $TROOT/scripts/$f" | cut -d' ' -f1); [[ $r == "$(md5l "$SS/$f")" ]] || { echo "md5 differs after copy: $f" >&2; exit 1; }
    echo "deployed $f ($r)"
  done
  exit 0
fi
case "$VARIANT" in main|replay) ;; *) echo "--variant main or replay (sensitivity variants do not run trx40 steps)" >&2; exit 64 ;; esac
CACHE=$HOME/Library/Caches/dr_relay; mkdir -p "$CACHE"
SRC=$LROOT/downstream/$VARIANT
IFS=, read -r -a SL <<< "$STEPS"
[[ $VERIFY == 0 ]] || SL=()   # --verify-record copies no folder
if [[ -n $L12DIR && $VARIANT != replay ]]; then echo "--l12-dir is for replay only" >&2; exit 64; fi
from_dir() { if [[ $1 == L12 && -n $L12DIR ]]; then echo "$L12DIR"; else echo "$SRC/$1"; fi; }
DM5=""
if [[ $VARIANT == main ]]; then
  scp -q "$LINUX:$LROOT/stage1b_designA/06_manifest.json" "$LINUX:$LROOT/stage1b_designA/GATE_DESIGN_A6_APPROVED" "$CACHE/" \
    || { echo "STOP: 06 manifest or the approved gate is missing on ncnp-linux" >&2; exit 2; }
  python3 - "$CACHE/06_manifest.json" "$CACHE/GATE_DESIGN_A6_APPROVED" <<'PY' || exit 2
import hashlib, json, re, sys
m, g = sys.argv[1:]; d = json.load(open(m)); md5 = hashlib.md5(open(m, "rb").read()).hexdigest()
bad = [x for x, ok in [("schema", d.get("schema") == "design_A_06"), ("complete", d.get("complete") is True), ("smoke", d.get("smoke") is False),
       ("smoke_reasons", d.get("smoke_reasons") == []), ("commit", bool(re.fullmatch(r"[0-9a-f]{7,40}", str(d.get("addendum2_commit")))))] if not ok]
gm = [l.split("=", 1)[1].strip() for l in open(g) if l.startswith("manifest_md5=")]
if not gm or gm[0] != md5: bad.append("gate md5 != manifest md5")
print("06 manifest", md5, "ok" if not bad else "REFUSED: " + ", ".join(bad)); sys.exit(1 if bad else 0)
PY
  DM5=$(md5l "$CACHE/06_manifest.json")
  M04=$(python3 -c "import json;d=json.load(open('$CACHE/06_manifest.json'));print(d['stage1_verdict']['manifest_04']['path'], d['stage1_verdict']['manifest_04']['md5'])")
fi
echo "relay variant $VARIANT (run=$RUN) from $LINUX to $TRX:$TROOT/inputs"
for s in ${SL[@]+"${SL[@]}"}; do
  d=$(from_dir "$s")
  info=$(ssh "$LINUX" "test -r $d/outputs.sha256 && du -sb $d | cut -f1 && md5sum $d/outputs.sha256 | cut -d' ' -f1" 2>/dev/null) || { echo "STOP: $d has no outputs.sha256 (step not run?)" >&2; exit 3; }
  if [[ $VARIANT == main ]]; then
    ssh "$LINUX" "awk -F'\t' '\$1==\"$s\" && \$5==\"ok\"' $SRC/steps.tsv | tail -1 | grep -q ok" || { echo "STOP: no ok row for $s in $SRC/steps.tsv" >&2; exit 3; }
  fi
  echo "  $s: $d ($(awk 'NR==1{printf "%.1f MB", $1/1e6}' <<< "$info")) -> inputs/${s}_$VARIANT/   ~ $(awk 'NR==1{printf "%.0f", $1/1e5/60}' <<< "$info") min at 0.1 MB/s"
done
[[ $RUN == 1 ]] || { echo "dry run: nothing copied (give --run)"; exit 0; }
md5list_linux() { ssh "$LINUX" "cd $1 && find . -type f ! -name outputs.sha256 | sort | xargs -r md5sum" | sed 's#  \./#  #'; }
md5list_trx() { ssh "$TRX" "cd $1 && find . -type f ! -name outputs.sha256 | sort | xargs -r md5sum" | sed 's#  \./#  #'; }
ssh "$TRX" "mkdir -p $TROOT/inputs"
MD5F=$CACHE/relay_md5_$VARIANT.txt; : > "$MD5F"
if [[ $VARIANT == main ]]; then
  read -r m04p m04m <<< "$M04"
  scp -q "$LINUX:$m04p" "$CACHE/04_manifest.json"; [[ $(md5l "$CACHE/04_manifest.json") == "$m04m" ]] || { echo "STOP: 04 manifest md5" >&2; exit 4; }
  # (the cmp below refuses a different file already in inputs/; an identical one is copied over itself)
  for f in 06_manifest.json GATE_DESIGN_A6_APPROVED 04_manifest.json; do
    ssh "$TRX" "test ! -e $TROOT/inputs/$f || cmp -s - $TROOT/inputs/$f" < "$CACHE/$f" || { echo "STOP: a different $f is already in inputs/" >&2; exit 4; }
    scp -q "$CACHE/$f" "$TRX:${TROOT#\~/}/inputs/$f"; echo "$f $(md5l "$CACHE/$f")" >> "$MD5F"
  done
fi
for s in ${SL[@]+"${SL[@]}"}; do
  d=$(from_dir "$s"); t=$TROOT/inputs/${s}_$VARIANT
  if ssh "$TRX" "test -e $t"; then
    [[ ${REDO:-0} == 1 ]] || { echo "STOP: $t exists (REDO=1 moves it to inputs/_superseded/)" >&2; exit 5; }
    ssh "$TRX" "mkdir -p $TROOT/inputs/_superseded && mv $t $TROOT/inputs/_superseded/${s}_${VARIANT}_$(date +%Y%m%d_%H%M%S)"
  fi
  t0=$SECONDS
  if [[ -n $STAGE ]]; then   # integration 2026-10-21: resumable copy through a cache on the Mac (outside Dropbox) when the
    # direct tar stream breaks (it broke twice for the 281 MB L12 parts at about 0.14 MB/s); rsync --partial, retried
    sd=$STAGE/${s}_$VARIANT; mkdir -p "$sd"
    for i in 1 2 3 4 5 6; do rsync -a --partial --timeout=120 "$LINUX:$d/" "$sd/" && break; echo "  retry $i (ncnp-linux -> Mac)"; sleep 10; done
    ( cd "$sd" && shasum -a 256 -c --quiet outputs.sha256 ) || { echo "STOP: staged $sd fails outputs.sha256" >&2; exit 6; }
    ssh "$TRX" "mkdir -p $t"
    for i in 1 2 3 4 5 6; do rsync -a --partial --timeout=120 "$sd/" "$TRX:${t#\~/}/" && break; echo "  retry $i (Mac -> ncnp-trx40)"; sleep 10; done
  else
    ssh "$LINUX" "tar -C $d -cf - ." | ssh "$TRX" "mkdir -p $t && tar -C $t -xf -"
  fi
  ssh "$TRX" "cd $t && sha256sum -c --quiet outputs.sha256" || { echo "STOP: $t fails outputs.sha256 after the copy" >&2; exit 6; }
  for f in $(ssh "$LINUX" "cd $d && find . -type f ! -name outputs.sha256 | sort"); do
    echo "${s}_$VARIANT/${f#./} $(ssh "$LINUX" "md5sum $d/$f" | cut -d' ' -f1)" >> "$MD5F"
  done
  echo "  relayed $s ($(( SECONDS - t0 )) s), sha256 ok on ncnp-trx40"
done
# folders of the variant already on ncnp-trx40 but not copied in this call (F05): listed only after a file-by-file md5 check
COPIED=" ${SL[*]+${SL[*]}} "; RECORDED=""
for s in $ALLSTEPS; do
  t=$TROOT/inputs/${s}_$VARIANT
  if [[ $COPIED == *" $s "* ]]; then RECORDED="$RECORDED $s"; continue; fi
  ssh "$TRX" "test -d $t" || continue
  d=$(from_dir "$s")
  a=$(md5list_linux "$d") || { echo "STOP: cannot list $d on ncnp-linux" >&2; exit 7; }
  b=$(md5list_trx "$t") || { echo "STOP: cannot list $t on ncnp-trx40" >&2; exit 7; }
  [[ -n $a && $a == "$b" ]] || { echo "STOP: relayed ${s}_$VARIANT differs from $d on ncnp-linux (relay it again)" >&2; exit 7; }
  while read -r h f; do echo "${s}_$VARIANT/$f $h" >> "$MD5F"; done <<< "$a"
  RECORDED="$RECORDED $s"; echo "  checked ${s}_$VARIANT already on ncnp-trx40: $(wc -l <<< "$a" | tr -d ' ') files equal to ncnp-linux"
done
if [[ $VARIANT == main && $VERIFY == 1 ]]; then   # --verify-record: the relayed manifests and gate must equal ncnp-linux
  for f in 06_manifest.json GATE_DESIGN_A6_APPROVED 04_manifest.json; do
    ssh "$TRX" "cmp -s - $TROOT/inputs/$f" < "$CACHE/$f" || { echo "STOP: inputs/$f on ncnp-trx40 differs from ncnp-linux" >&2; exit 7; }
    echo "$f $(md5l "$CACHE/$f")" >> "$MD5F"
  done
fi
# steps.tsv of the variant (F05): the ok rows of the relayed L steps
scp -q "$LINUX:$SRC/steps.tsv" "$CACHE/steps_$VARIANT.tsv"
STM=$(md5l "$CACHE/steps_$VARIANT.tsv")
ssh "$TRX" "test ! -e $TROOT/inputs/steps_$VARIANT.tsv || mv $TROOT/inputs/steps_$VARIANT.tsv $TROOT/inputs/steps_$VARIANT.tsv.$(date +%Y%m%d_%H%M%S)"
scp -q "$CACHE/steps_$VARIANT.tsv" "$TRX:${TROOT#\~/}/inputs/steps_$VARIANT.tsv"
[[ $(ssh "$TRX" "md5sum $TROOT/inputs/steps_$VARIANT.tsv" | cut -d' ' -f1) == "$STM" ]] || { echo "STOP: steps_$VARIANT.tsv md5 after the copy" >&2; exit 7; }
python3 - "$MD5F" "$CACHE/RELAY_$VARIANT.json" "$VARIANT" "$(date '+%F %T %Z')" "$LINUX:$SRC" "$DM5" "$STEPS" "$(from_dir L12)" "steps_$VARIANT.tsv" "$STM" "$RECORDED" "$VERIFY" <<'PY'
import json, sys
m, out, var, t, src, dm5, steps, l12, stf, stm, recorded, verify = sys.argv[1:]
files = dict(l.split() for l in open(m) if l.strip())
json.dump({"variant": var, "time": t, "from": src, "design_manifest_md5": dm5, "steps": steps, "l12_dir": l12,
           "folders": recorded.split(), "verify_record_only": verify == "1",
           "steps_tsv": {"file": stf, "md5": stm, "from": src + "/steps.tsv"}, "files_md5": files}, open(out, "w"), indent=1)
PY
python3 -m json.tool "$CACHE/RELAY_$VARIANT.json" > /dev/null
ssh "$TRX" "test ! -e $TROOT/inputs/RELAY_$VARIANT.json || mv $TROOT/inputs/RELAY_$VARIANT.json $TROOT/inputs/RELAY_$VARIANT.json.$(date +%Y%m%d_%H%M%S)"
scp -q "$CACHE/RELAY_$VARIANT.json" "$TRX:${TROOT#\~/}/inputs/RELAY_$VARIANT.json"
echo "relay done: $TRX:$TROOT/inputs/RELAY_$VARIANT.json; next on ncnp-trx40: run_downstream.sh --variant $VARIANT --steps T00 --run"
