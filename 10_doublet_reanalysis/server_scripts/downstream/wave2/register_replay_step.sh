#!/usr/bin/env bash
# register_replay_step.sh: register a wave-2 replay step folder, run outside the driver with the driver's --variant replay
# environment, as the replay step of run_downstream.sh (stage 2 wave 2 integration, 2026-10-21;
# review record stage2_wave2_integration). Written for L10: its replay (downstream/replay_w2/L10, 2 h 15 min, run by
# wave2/run_replay_w2_cellchat_aucell.sh) reproduces the 2026-09-07 CellChat tables byte for byte, and recomputing it
# through the driver would only repeat the same 2 h of CellChat.
#
#   bash register_replay_step.sh <step> <source folder under downstream/replay_w2/> <runner record tsv> [--run]
#   e.g. bash register_replay_step.sh L10 L10 steps_replay_w2.tsv --run      (default: dry run, prints the checks only)
#
# What it does (replay only; nothing is recomputed, the source is not modified):
#   1. the source folder must lie under downstream/replay_w2/, hold outputs.sha256 written by the runner, and every file
#      must match it (sha256sum -c) and every file present must be listed (no extra, no missing)
#   2. the runner's record (downstream/replay_w2/<record tsv>) must hold exactly one ok row of the source folder, with the
#      frozen old object md5 (38dfa88e...); its start and end times are taken over
#   3. the step's run record must name variant and mode replay (L10: L10_run.json, the 20 old types as the permission list)
#   4. the target downstream/replay/<step>/ must not exist (REDO=1 moves it to downstream/replay/_superseded/ as the driver does)
#   5. copy (cp -a; ncnp-linux, outside Dropbox), check the copy against outputs.sha256 again
#   6. append the driver's steps.tsv row (same 13 columns, status ok, object analysis:<frozen old object>, its md5, empty
#      06 manifest md5, the old 20 types) under the driver's steps.tsv lock, and one line to downstream/replay/registered_steps.tsv
#      naming the source, the runner, the record row and the time of registration
# M00 then fetches the step like any driver-run step (outputs.sha256 and the last ok row of steps.tsv).
# Lock (audit wave-2 review F17, 2026-10-21): a --run takes the driver's own non-waiting step lock
# ($DR_ROOT/locks/downstream_replay_<step>.lock, the lock run_downstream.sh takes for variant replay and that step) before it
# inspects or changes the target and holds it until the steps.tsv row is written; the copy goes to a temporary name next to
# the target, is checked against outputs.sha256 there, and only then renamed to the target.
set -Eeuo pipefail
export TZ=Asia/Tokyo
STEP=${1:?usage: register_replay_step.sh <step> <source folder> <record tsv> [--run]}
SRCNAME=${2:?source folder name under downstream/replay_w2/}
RECORD=${3:?runner record tsv under downstream/replay_w2/}
RUN=0; [[ ${4:-} == --run ]] && RUN=1
PROJ=${DMD_SCI3_ROOT}
DR_ROOT=$PROJ/doublet_reanalysis_2026-10-20
OLD_OBJ=$PROJ/R_output/seurat_object_withCelltype.rds
OLD_OBJ_MD5=38dfa88e2069746d178433025d5785f3
OLD_TYPES=Astrocyte,Endothelial,Ependymal,Fibroblast,IN_Cck,IN_Lamp5,IN_Pvalb,IN_Sst,IN_Vip,Meningeal,Microglia,ODC,OPC,PN_L23_IT,PN_L4_IT,PN_L5_IT,PN_L6_CT,PN_L6_Htr2c,PN_L6_IT,Pericyte
W2=$DR_ROOT/downstream/replay_w2
DR_OUT=$DR_ROOT/downstream/replay
SRC=$(realpath -m "$W2/$SRCNAME"); TGT=$DR_OUT/$STEP
die() { echo "STOP: $*" >&2; exit 2; }
case "$STEP" in L10) ;; *) die "only L10 is registered this way (the other wave-2 replay steps run through the driver)" ;; esac
if [[ $RUN == 1 ]]; then   # F17: the driver's step lock, held to the end of the registration
  mkdir -p "$DR_ROOT/locks"
  exec {LFD}>"$DR_ROOT/locks/downstream_replay_${STEP}.lock"
  flock -n "$LFD" || die "another run holds variant replay step $STEP (driver or registration)"
fi
case "$SRC" in "$W2"/*) ;; *) die "source $SRC is not under $W2" ;; esac
[[ -d $SRC && -s $SRC/outputs.sha256 ]] || die "$SRC has no outputs.sha256"
( cd "$SRC" && sha256sum -c --quiet outputs.sha256 ) || die "$SRC fails its outputs.sha256"
listed=$(sed 's/^[0-9a-f]* [ *]//; s#^\./##' "$SRC/outputs.sha256" | sort)
present=$(cd "$SRC" && find . -type f ! -name '*.sha256' | sed 's#^\./##' | sort)
[[ $listed == "$present" ]] || die "files present in $SRC differ from its outputs.sha256"
echo "source $SRC: $(wc -l < "$SRC/outputs.sha256") files match outputs.sha256"
rows=$(awk -F'\t' -v s="$SRCNAME" '$1 == s && $5 == "ok"' "$W2/$RECORD")
[[ $(printf '%s\n' "$rows" | grep -c .) == 1 ]] || die "the record $W2/$RECORD holds $(printf '%s\n' "$rows" | grep -c .) ok rows of $SRCNAME (need exactly 1)"
IFS=$'\t' read -r _ T0 T1 MINS _ RMD5 <<< "$rows"
[[ $RMD5 == "$OLD_OBJ_MD5" ]] || die "the record row names object md5 $RMD5, not the frozen old object"
echo "record row: $SRCNAME $T0 - $T1 ($MINS min), object md5 $RMD5"
if [[ $STEP == L10 ]]; then
  python3 - "$SRC/L10_run.json" "$OLD_TYPES" <<'PY' || die "L10_run.json is not a replay run with the old 20 types"
import json, sys
r = json.load(open(sys.argv[1])); al = r.get("allowed_cell_types"); al = [al] if isinstance(al, str) else list(al or [])
ok = r.get("variant") == "replay" and r.get("mode") == "replay" and sorted(al) == sorted(sys.argv[2].split(",")) and not r.get("excluded_cell_types")
print("L10_run.json: variant %s mode %s, %d types, excluded %r" % (r.get("variant"), r.get("mode"), len(al), r.get("excluded_cell_types")))
sys.exit(0 if ok else 1)
PY
fi
if [[ -e $TGT ]]; then
  [[ ${REDO:-0} == 1 ]] || die "$TGT exists (REDO=1 moves it to $DR_OUT/_superseded/)"
fi
if [[ $RUN == 0 ]]; then echo "dry run: would copy $SRC -> $TGT and append the steps.tsv row (give --run)"; exit 0; fi
TMP=$DR_OUT/.${STEP}.registering.$$
[[ ! -e $TMP ]] || die "$TMP exists"
mkdir -p "$DR_OUT"
cp -a "$SRC" "$TMP"
( cd "$TMP" && sha256sum -c --quiet outputs.sha256 ) || { rm -rf "$TMP"; die "copy $TMP fails outputs.sha256"; }
if [[ -e $TGT ]]; then mkdir -p "$DR_OUT/_superseded"; mv "$TGT" "$DR_OUT/_superseded/${STEP}_$(date +%Y%m%d_%H%M%S)"; fi
mv "$TMP" "$TGT"
( cd "$TGT" && sha256sum -c --quiet outputs.sha256 ) || die "registered $TGT fails outputs.sha256"
exec {fd}>>"$DR_OUT/steps.tsv.lock"
flock -w 60 "$fd" || die "steps.tsv lock timeout"
[[ -s $DR_OUT/steps.tsv ]] || printf "step\tstart\tend\tminutes\tstatus\tthreads\tworkers\tblas\tobject\tobject_md5\tdesign_manifest_md5\tallowed_types\texcluded_types\n" > "$DR_OUT/steps.tsv"
printf "%s\t%s\t%s\t%s\tok\t8\t8\t1\tanalysis:%s\t%s\t\t%s\t\n" "$STEP" "$T0" "$T1" "$MINS" "$OLD_OBJ" "$OLD_OBJ_MD5" "$OLD_TYPES" >> "$DR_OUT/steps.tsv"
[[ -s $DR_OUT/registered_steps.tsv ]] || printf "step\tsource\trunner\trecord\trecord_row_start\trecord_row_end\tregistered_at\tfiles\n" > "$DR_OUT/registered_steps.tsv"
printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$STEP" "$SRC" "downstream/wave2/run_replay_w2_cellchat_aucell.sh" "$W2/$RECORD" "$T0" "$T1" "$(date '+%F %T')" "$(wc -l < "$TGT/outputs.sha256")" >> "$DR_OUT/registered_steps.tsv"
exec {fd}>&-
echo "registered $STEP: $TGT (steps.tsv row $T0 - $T1; registered_steps.tsv)"
