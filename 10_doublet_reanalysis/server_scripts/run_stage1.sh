#!/usr/bin/env bash
# Stage 1 of the doublet reanalysis (2026-10-20): 00 probe -> 01 doublet calls -> 02 label transfer -> 03 singlet objects
# -> 04 stability check, preregistered rules and 04_manifest.json. Runs on ncnp-linux, 8 threads at most.
# Revised after the audit script review (F14, F16, F17, F19; changelog review record fixes_2026-10-20).
#
#   nohup bash ${DMD_SCI3_ROOT}/scripts/doublet_reanalysis_2026-10-20/run_stage1.sh \
#     > ${DMD_SCI3_ROOT}/doublet_reanalysis_2026-10-20/stage1_nohup.log 2>&1 &
#
# Optional first argument: output folder (default .../doublet_reanalysis_2026-10-20/stage1). The path is normalized
# (realpath -m) and must lie under the reanalysis root before anything is created. The run refuses to start when that
# folder holds any file; FORCE=1 moves the folder to <parent>/_superseded/<name>_<timestamp> (nothing is overwritten or
# deleted). A non-waiting lock (<parent>/.stage1_<name>.lock, next to the output folder, taken before the folder is
# checked or moved) stops a second run on it.
#
# Threads (F14): step 01 runs paramSweep_v3 with 6 fork workers, so BLAS/OpenMP get 1 thread there; the other steps are one
# process each and get 8.
# Telegram (F16), through _notify.sh: start and end of every step, progress every 30 minutes inside every step, messages
# between 23:00 and 06:00 JST held in the shared queue and sent at 06:00 by an independent sender (it also sends when the
# run ended at night), errors at once at any hour. NOTIFY_CMD overrides the notifier (default ~/bin/notify_telegram.sh).
# DRY_RUN=1 (F17) tests the control flow only: R is replaced by echo, nothing is sent, no sender is started and the real
# queue is not touched (the would-be messages go to <out>/logs/dry_notify.log). DRY_FAIL_STEP=<n> makes step n fail.
# Test-only clock: NOTIFY_CLOCK_FILE=<file holding HH:MM> replaces the JST clock of the notification code.
# Cleanup (audit R11): the error and signal handlers stop only the progress watchdog and its own sleep (PIDs recorded by
# _notify.sh), never the independent sender, and make sure a live sender remains when held messages are in the queue.
set -Eeuo pipefail   # -E: the ERR trap also fires inside functions
export TZ=Asia/Tokyo

PROJ=${DMD_SCI3_ROOT}
SD=$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")
ROOT=$(realpath -m "$PROJ/doublet_reanalysis_2026-10-20")
OUT=$(realpath -m "${1:-$ROOT/stage1}")
case "$OUT" in "$ROOT"/*) ;; *) echo "output must be under $ROOT (got $OUT)" >&2; exit 1 ;; esac
case "$OUT" in */R_output|*/R_output/*|/tmp/*) echo "output path $OUT is forbidden" >&2; exit 1 ;; esac
PARENT=$(dirname "$OUT")
mkdir -p "$PARENT"
LOCKF=$PARENT/.stage1_$(basename "$OUT").lock
exec 9>"$LOCKF"
flock -n 9 || { echo "another run_stage1.sh is running on $OUT" >&2; exit 1; }
if [[ -e $OUT && -n $(ls -A "$OUT" 2>/dev/null) ]]; then
  if [[ ${FORCE:-0} == 1 ]]; then
    mkdir -p "$PARENT/_superseded"
    DEST=$PARENT/_superseded/$(basename "$OUT")_$(date +%Y%m%d_%H%M%S)
    mv "$OUT" "$DEST"
    echo "FORCE=1: moved the earlier $OUT to $DEST"
  else
    echo "$OUT already holds output; it is not overwritten (FORCE=1 moves it to $PARENT/_superseded/)" >&2; exit 1
  fi
fi
LOG=$OUT/logs
mkdir -p "$LOG"

THREADS=8
NSTEP=5
TAG="[DMD-research]"
STEP_FILE=$LOG/current_step
if [[ ${DRY_RUN:-0} == 1 ]]; then export NOTIFY_DRY=1 NOTIFY_DRY_LOG=$LOG/dry_notify.log; fi
# shellcheck source=_notify.sh
source "$SD/_notify.sh"
notify() { nt_notify "$TAG $1"; }       # normal messages: held between 23:00 and 06:00
notify_now() { nt_error "$TAG $1"; }    # errors: sent at any hour

T0=$(date +%s)
on_error() {
  local rc=$? line=${1:-?}
  trap - ERR; set +e
  nt_watch_stop
  notify_now "$(cat "$STEP_FILE" 2>/dev/null || echo 'stage 1') FAILED (exit $rc, line $line), see $LOG"
  nt_ensure_sender || true   # held messages keep a live sender after the job ends (R11)
  exit "$rc"
}
on_signal() {
  trap - ERR; set +e
  nt_watch_stop
  notify_now "$(cat "$STEP_FILE" 2>/dev/null || echo 'stage 1') interrupted by signal $1, see $LOG"
  nt_ensure_sender || true
  exit "$2"
}
trap 'on_error $LINENO' ERR
trap 'on_signal TERM 143' TERM
trap 'on_signal INT 130' INT
trap 'nt_watch_stop' EXIT

run_step() {   # run_step <n> <label> <log name> <BLAS threads> <command...>
  local n=$1 label=$2 name=$3 blas=$4; shift 4
  local t; t=$(date +%s)
  echo "Step $n/$NSTEP: $label" > "$STEP_FILE"
  notify "Step $n/$NSTEP: $label (started)"
  nt_watch_start "$TAG Step $n/$NSTEP: $label" $$
  if [[ ${DRY_RUN:-0} == 1 ]]; then
    if [[ ${DRY_FAIL_STEP:-0} == "$n" ]]; then echo "dry failure" > "$LOG/$name.stdout"; false; fi
    echo "DRY (BLAS threads $blas): $*" > "$LOG/$name.stdout"
  else
    OMP_NUM_THREADS=$blas OPENBLAS_NUM_THREADS=$blas MKL_NUM_THREADS=$blas OMP_THREAD_LIMIT=$blas "$@" > "$LOG/$name.stdout" 2>&1
  fi
  nt_watch_stop
  notify "Step $n/$NSTEP: $label (done, $(( ($(date +%s) - t) / 60 )) min)"
}

# record exactly which scripts ran
md5sum "$SD"/_common.R "$SD"/_notify.sh "$SD"/0*.R "$SD"/run_stage1.sh > "$LOG/scripts_md5.txt"
{ hostname; date '+%F %T %Z'; echo "out=$OUT dry_run=${DRY_RUN:-0} queue=$NOTIFY_QUEUE notifier=$NOTIFY_CMD"; /usr/bin/Rscript --version 2>&1; } > "$LOG/run_info.txt"

R=/usr/bin/Rscript
run_step 1 "00 input probe" 00_probe 8 "$R" "$SD/00_probe_inputs.R" --out "$OUT/probe"
run_step 2 "01 doublet calls per animal (DoubletFinder 5/10/15%, scDblFinder)" 01_doublet_calls 1 \
  "$R" "$SD/01_doublet_calls.R" --out "$OUT" --threads "$THREADS"
run_step 3 "02 label transfer of the 793 nuclei" 02_label_transfer 8 \
  "$R" "$SD/02_label_transfer_793.R" --out "$OUT"
run_step 4 "03 singlet objects (DF10, DF05, DF15, DF10_no793, scDbl, scDbl_no793)" 03_build_singlet_object 8 \
  "$R" "$SD/03_build_singlet_object.R" --calls "$OUT/01_doublet_calls_per_nucleus.tsv" \
  --per_animal "$OUT/01_doublet_calls_per_animal.tsv" --transfer "$OUT/02_label_transfer_793.tsv" --out "$OUT"
run_step 5 "04 stability check, preregistered rules and manifest" 04_stability_check 8 \
  "$R" "$SD/04_stability_check.R" --calls "$OUT/01_doublet_calls_per_nucleus.tsv" \
  --per_animal "$OUT/01_doublet_calls_per_animal.tsv" --transfer "$OUT/02_label_transfer_793.tsv" \
  --objects "$OUT" --out "$OUT"

SUMMARY=$(grep -h "rule 3-1:" "$OUT/04_stability_check.log" 2> /dev/null | tail -1 | sed 's/^.*| //' || true)
echo "stage 1 done" > "$STEP_FILE"
notify "Stage 1 ALL COMPLETE ($(( ($(date +%s) - T0) / 60 )) min): ${SUMMARY:-dry run}"
nt_ensure_sender || true
