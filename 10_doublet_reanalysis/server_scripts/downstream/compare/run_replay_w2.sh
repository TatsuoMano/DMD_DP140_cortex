#!/usr/bin/env bash
# run_replay_w2.sh: run one wave-2 step script directly on the frozen old object with the environment run_downstream.sh
# exports for --variant replay (stage 2 wave 2, 2026-10-21). Used while the stage-2 core chain holds run_downstream.sh, so
# that the driver is neither edited nor called. Output: downstream/replay_w2/<step>[_<tag>]/ (never overwritten; the step
# scripts refuse existing files). Reads only: the frozen old object, inputs_frozen/, stage1/ tables, downstream/replay/L00.
#
#   bash run_replay_w2.sh <step> <script relative to scripts/> [threads] [mode w|b] [tag]
#   extra environment passed through: DR_OBJ_OVERRIDE (a read-only object other than the frozen old object, e.g. the old
#   afterQC object for L15), DR_L15_TEST_GROUPS, DR_L14_* (L14 test hooks)
# Telegram (_notify.sh): errors at once; with LONG=1 (jobs expected to exceed 30 min) also start, end and progress every
# 30 min, held 23:00-06:00.
set -Eeuo pipefail
export TZ=Asia/Tokyo
STEP=${1:?step}; SCR=${2:?script}; THR=${3:-1}; MODE=${4:-b}; TAG=${5:-}
[[ $THR =~ ^[1-8]$ ]] || { echo "threads must be 1-8" >&2; exit 64; }
HERE=$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")
SCRIPTS=$(readlink -f "$HERE/../..")
PROJ=${DMD_SCI3_ROOT}
DR_ROOT=$PROJ/doublet_reanalysis_2026-10-20
OLD_OBJ=$PROJ/R_output/seurat_object_withCelltype.rds
OLD_OBJ_MD5=38dfa88e2069746d178433025d5785f3
OLD_TYPES=Astrocyte,Endothelial,Ependymal,Fibroblast,IN_Cck,IN_Lamp5,IN_Pvalb,IN_Sst,IN_Vip,Meningeal,Microglia,ODC,OPC,PN_L23_IT,PN_L4_IT,PN_L5_IT,PN_L6_CT,PN_L6_Htr2c,PN_L6_IT,Pericyte
OUT=$DR_ROOT/downstream/replay_w2/$STEP${TAG:+_$TAG}
[[ -e $OUT && -n $(ls -A "$OUT" 2>/dev/null) ]] && { echo "$OUT already holds files" >&2; exit 65; }
mkdir -p "$OUT" "$DR_ROOT/downstream/replay_w2/logs"
LOG=$DR_ROOT/downstream/replay_w2/logs/$STEP${TAG:+_$TAG}.log
source "$SCRIPTS/_notify.sh"
OBJ=${DR_OBJ_OVERRIDE:-$OLD_OBJ}
case "$OBJ" in "$PROJ"/R_output/*.rds) ;; *) echo "object must be a read-only R_output object" >&2; exit 64 ;; esac
if [[ $OBJ == "$OLD_OBJ" ]]; then [[ $(md5sum "$OLD_OBJ" | cut -d' ' -f1) == "$OLD_OBJ_MD5" ]] || { echo "old object md5 differs" >&2; exit 66; }; fi
( cd "$DR_ROOT/inputs_frozen" && sha256sum -c --quiet SHA256SUMS ) > /dev/null || { echo "frozen inputs fail SHA256SUMS" >&2; exit 66; }
if [[ $MODE == w ]]; then W=$THR; B=1; else W=1; B=$THR; fi
export DR_ROOT VARIANT=replay DR_MODE=replay DR_STEP=$STEP DR_STEP_OUT=$OUT DR_OBJ=$OBJ DR_OBJ_ALL=$OBJ DR_OBJ_ANALYSIS=$OBJ \
  DR_OBJ_ROLE=replay_w2 DR_ALLOWED_TYPES=$OLD_TYPES DR_EXCLUDED_TYPES= DR_TYPES_ZERO_ANIMAL= DR_CELLTYPE_COL=cell_type \
  FROZEN=$DR_ROOT/inputs_frozen DR_CANON_OLD=$DR_ROOT/inputs_frozen/F3_v5_DP140_effect_136.csv \
  DR_OLD_GENESETS=$DR_ROOT/inputs_frozen/genesets_K_pb_modules DR_OLD_SUBCLUSTERS=$DR_ROOT/inputs_frozen/PN_L6_Htr2c_subclusters_markers_modules.csv \
  DR_C2C=$DR_ROOT/inputs_frozen/Cluster2Celltype_HDD1_2025-10-23.csv DR_RUN_MANIFEST=$DR_ROOT/downstream/replay/L00/dr_manifest.json \
  DR_STAGE1_DIR=$DR_ROOT/stage1 DR_DESIGN_MANIFEST= DR_OUT=$DR_ROOT/downstream/replay_w2 \
  DR_CW_DIR=$DR_ROOT/downstream/replay/L02 DR_SIGNATURE=$DR_ROOT/downstream/replay/L02w/F3_dr_DP140_effect.csv \
  DR_PB_DIR=$DR_ROOT/downstream/replay/L03 DR_GENESETS=$DR_ROOT/downstream/replay/L06/genesets \
  DR_THREADS=$THR DR_WORKERS=$W DR_BLAS=$B
export OMP_NUM_THREADS=$B OPENBLAS_NUM_THREADS=$B MKL_NUM_THREADS=$B OMP_THREAD_LIMIT=$B VECLIB_MAXIMUM_THREADS=$B NUMEXPR_NUM_THREADS=$B
LABEL="[DMD-research] DR replay_w2 $STEP${TAG:+ $TAG}"
on_err() { local rc=$?; trap - ERR; nt_watch_stop; nt_error "$LABEL: ERROR (exit $rc), see $LOG"; nt_ensure_sender || true; exit $rc; }
trap on_err ERR
LONG=${LONG:-0}
if [[ $LONG == 1 ]]; then nt_notify "$LABEL: started ($SCR, $THR threads)"; nt_watch_start "$LABEL" $$; fi
s0=$SECONDS
echo "$(date '+%F %T') start $SCR obj=$OBJ threads=$THR mode=$MODE out=$OUT" >> "$LOG"
case "$SCR" in
  *.R)  /usr/bin/Rscript "$SCRIPTS/$SCR" >> "$LOG" 2>&1 ;;
  *.sh) bash "$SCRIPTS/$SCR" >> "$LOG" 2>&1 ;;
  *.py) python3 "$SCRIPTS/$SCR" >> "$LOG" 2>&1 ;;
esac
nt_watch_stop
( cd "$OUT" && find . -type f ! -name '*.sha256' -print0 | sort -z | xargs -0 -r sha256sum > outputs.sha256 )
echo "$(date '+%F %T') end $(( (SECONDS - s0) / 60 )) min" >> "$LOG"
[[ $LONG == 1 ]] && nt_notify "$LABEL: complete ($(( (SECONDS - s0) / 60 )) min)"
nt_ensure_sender || true
