#!/usr/bin/env bash
# run_replay_w2_cellchat_aucell.sh: replay of the stage-2 wave-2 steps L10 (CellChat) and L11 (AUCell + limma) on the FROZEN OLD object,
# outside run_downstream.sh (2026-10-21). The driver is running the main and sensitivity core chain and must not be edited
# while it runs, and its replay variant writes to downstream/replay/, which belongs to wave 1. This runner calls the step
# scripts directly with the environment the driver would export for "--variant replay" (run_downstream.sh lines 384-398,
# 562-566: DR_MODE=replay, VARIANT=replay, the old 20 types as DR_ALLOWED_TYPES, the step's threads as workers with 1
# BLAS thread, DR_RUN_MANIFEST = the wave-1 replay L00 manifest, read only), but writes to downstream/replay_w2/<out>/.
# Usage (on ncnp-linux, from anywhere):
#   setsid nohup bash run_replay_w2_cellchat_aucell.sh L10 L10       > <root>/downstream/replay_w2/logs/L10.nohup.log 2>&1 < /dev/null &
#   setsid nohup bash run_replay_w2_cellchat_aucell.sh L11 L11       > ... (first AUCell replay)
#   setsid nohup bash run_replay_w2_cellchat_aucell.sh L11 L11_run2  > ... (second AUCell replay with the same seed: exact reproduction)
# Rules kept: the old object is read only and checked against its frozen md5 first; the frozen inputs are checked against
# SHA256SUMS; an output folder that holds files is refused; 8 threads; Telegram through _notify.sh (start, end, progress
# every 30 min, errors at once, 23:00-06:00 held to 06:00), prefixed [DMD-research]; nothing under /tmp.
set -Eeuo pipefail
export TZ=Asia/Tokyo
STEP=${1:?usage: run_replay_w2_cellchat_aucell.sh <L10|L11> <output folder name>}
OUTNAME=${2:?usage: run_replay_w2_cellchat_aucell.sh <L10|L11> <output folder name>}
[[ $STEP == L10 || $STEP == L11 ]] || { echo "step must be L10 or L11" >&2; exit 64; }
[[ $OUTNAME =~ ^${STEP}(_[A-Za-z0-9]+)?$ ]] || { echo "output folder must be $STEP or ${STEP}_<tag>" >&2; exit 64; }
PROJ=${DMD_SCI3_ROOT}
SCRIPTS=$PROJ/scripts/doublet_reanalysis_2026-10-20
DR_ROOT=$PROJ/doublet_reanalysis_2026-10-20
OLD_OBJ=$PROJ/R_output/seurat_object_withCelltype.rds
OLD_OBJ_MD5=38dfa88e2069746d178433025d5785f3
OLD_TYPES=Astrocyte,Endothelial,Ependymal,Fibroblast,IN_Cck,IN_Lamp5,IN_Pvalb,IN_Sst,IN_Vip,Meningeal,Microglia,ODC,OPC,PN_L23_IT,PN_L4_IT,PN_L5_IT,PN_L6_CT,PN_L6_Htr2c,PN_L6_IT,Pericyte
W2=$DR_ROOT/downstream/replay_w2
OUT=$W2/$OUTNAME
LOGDIR=$W2/logs
mkdir -p "$LOGDIR"
LOG=$LOGDIR/$OUTNAME.log

source "$SCRIPTS/_notify.sh"
notify() { nt_notify "[DMD-research] DR replay_w2 $OUTNAME: $1"; }
fail() { local rc=$1 msg=$2; trap - ERR; set +e; echo "STOP: $msg" >&2; nt_watch_stop; nt_error "[DMD-research] DR replay_w2 $OUTNAME ERROR: $msg; see $LOG"; nt_ensure_sender || true; exit "$rc"; }
trap 'fail $? "failed at line $LINENO"' ERR
trap 'fail 143 "interrupted by SIGTERM"' TERM
trap 'fail 130 "interrupted by SIGINT"' INT

[[ -d $OUT && -n $(ls -A "$OUT" 2>/dev/null) ]] && fail 2 "$OUT already holds files; never overwritten"
[[ $(md5sum "$OLD_OBJ" | cut -d' ' -f1) == "$OLD_OBJ_MD5" ]] || fail 2 "old object differs from the frozen md5"
( cd "$DR_ROOT/inputs_frozen" && sha256sum -c --quiet SHA256SUMS ) > /dev/null 2>&1 || fail 2 "frozen inputs fail their SHA256SUMS"
mkdir -p "$OUT"

export DR_ROOT VARIANT=replay DR_MODE=replay DR_STEP=$STEP DR_STEP_OUT=$OUT
export DR_OBJ=$OLD_OBJ DR_OBJ_ANALYSIS=$OLD_OBJ DR_OBJ_ALL=$OLD_OBJ DR_OBJ_ROLE=analysis
export DR_DESIGN_MANIFEST=$DR_ROOT/stage1b_designA/06_manifest.json DR_CELLTYPE_COL=cell_type
export FROZEN=$DR_ROOT/inputs_frozen DR_RUN_MANIFEST=$DR_ROOT/downstream/replay/L00/dr_manifest.json DR_STAGE1_DIR=$DR_ROOT/stage1
export DR_ALLOWED_TYPES=$([[ $STEP == L10 ]] && echo "$OLD_TYPES" || echo PN_L6_Htr2c) DR_EXCLUDED_TYPES= DR_TYPES_ZERO_ANIMAL=
export DR_THREADS=8 DR_WORKERS=8 DR_BLAS=1 SV3_CORES=8
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_THREAD_LIMIT=1
[[ -r $DR_RUN_MANIFEST ]] || fail 2 "replay run manifest missing: $DR_RUN_MANIFEST"

t0=$(date '+%F %T'); s0=$SECONDS
notify "started (replay on the frozen old object; $STEP, 8 workers)"
nt_watch_start "[DMD-research] DR replay_w2 $OUTNAME" $$
{
  echo "$(date '+%F %T') replay_w2 $OUTNAME start; env:"; env | grep -E '^(DR_|VARIANT=|FROZEN=|OMP_NUM_THREADS=)' | sort
  if [[ $STEP == L10 ]]; then
    for g in WT mdx23 mdx52; do
      notify "CellChat $g (started)"
      /usr/bin/Rscript "$SCRIPTS/downstream/cellchat/cellchat_one_genotype.R" "$g"
      notify "CellChat $g (complete)"
    done
    /usr/bin/Rscript "$SCRIPTS/downstream/cellchat/cellchat_merge_export.R"
    /usr/bin/Rscript "$SCRIPTS/downstream/cellchat/S11_cellchat_LR_dotplot.R"
  else
    bash "$SCRIPTS/downstream/scenic/L11_scenic_aucell.sh"
    /usr/bin/Rscript "$SCRIPTS/downstream/scenic/F6_limma_dp140.R"
  fi
  echo "$(date '+%F %T') replay_w2 $OUTNAME end"
} >> "$LOG" 2>&1
nt_watch_stop
( cd "$OUT" && find . -type f ! -name '*.sha256' -print0 | sort -z | xargs -0 -r sha256sum > "$OUT/outputs.sha256" )
mins=$(( (SECONDS - s0) / 60 ))
printf "%s\t%s\t%s\t%s\tok\t%s\n" "$OUTNAME" "$t0" "$(date '+%F %T')" "$mins" "$OLD_OBJ_MD5" >> "$W2/steps_replay_w2.tsv"
notify "complete ($mins min)"
nt_ensure_sender || true
