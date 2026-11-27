#!/usr/bin/env bash
# run_replay_w2_de_extras.sh: replay of the stage-2 wave-2 DE-extra steps on the FROZEN OLD object (doublet reanalysis,
# 2026-10-21). The steps are L05a-L05d (sv2-sv5), their frozen-136 tracking runs (L05a_old136 ... L05d_old136), L08, L09 and
# L04old8. run_downstream.sh cannot run them yet (the chain is using it and its step table is extended only by the patch
# review record stage2_wave2_de_extras_driver_patch after the chain), so this runner calls the step scripts directly with
# the environment the driver exports for `--variant replay` (run_downstream.sh lines 395-410, 564-577 and step_env):
#   VARIANT=replay DR_MODE=replay, DR_OBJ = DR_OBJ_ANALYSIS = DR_OBJ_ALL = the frozen old object (md5 checked here first),
#   DR_OUT = downstream/replay (the wave-1 replay outputs of L00, L02, L02w, L03, L06, L07 are the inputs, read only),
#   DR_CW_DIR, DR_SIGNATURE, DR_PB_DIR, DR_GENESETS, DR_CANON_OLD, DR_OLD_GENESETS, DR_OLD_SUBCLUSTERS, DR_C2C,
#   DR_RUN_MANIFEST, DR_STAGE1_DIR, DR_DESIGN_MANIFEST, DR_CELLTYPE_COL=cell_type, DR_ALLOWED_TYPES (the old 20 for steps of
#   type "all", PN_L6_Htr2c otherwise), empty DR_EXCLUDED_TYPES and DR_TYPES_ZERO_ANIMAL, DR_OBJ_ROLE, and the thread
#   variables of the step (workers x BLAS threads <= 8).
# The only difference from the driver: DR_STEP_OUT = downstream/replay_w2/<step>/ (never downstream/replay/). A step folder
# that already holds files stops the run. After each step: outputs.sha256 and a row in replay_w2/steps_de_extras.tsv, as
# the driver writes them. Telegram through _notify.sh (start and end of the job and of every step, progress every 30 min,
# held 23:00-06:00, errors at once), prefixed [DMD-research].
# Usage (on ncnp-linux): bash run_replay_w2_de_extras.sh <job label> <step> [<step> ...]
set -Eeuo pipefail
export TZ=Asia/Tokyo
SELF=$(readlink -f "${BASH_SOURCE[0]}")
SCRIPTS=${DMD_SCI3_ROOT}/scripts/doublet_reanalysis_2026-10-20
[[ $SELF == "$SCRIPTS/downstream/replay_w2/"* ]] || { echo "run the deployed copy under $SCRIPTS/downstream/replay_w2/" >&2; exit 64; }
DR_ROOT=${DMD_SCI3_ROOT}/doublet_reanalysis_2026-10-20
OLD_OBJ=${DMD_SCI3_ROOT}/R_output/seurat_object_withCelltype.rds
OLD_OBJ_MD5=38dfa88e2069746d178433025d5785f3
OLD_TYPES=Astrocyte,Endothelial,Ependymal,Fibroblast,IN_Cck,IN_Lamp5,IN_Pvalb,IN_Sst,IN_Vip,Meningeal,Microglia,ODC,OPC,PN_L23_IT,PN_L4_IT,PN_L5_IT,PN_L6_CT,PN_L6_Htr2c,PN_L6_IT,Pericyte
OUTROOT=$DR_ROOT/downstream/replay_w2
JOB=${1:?job label}; shift
(( $# > 0 )) || { echo "give at least one step" >&2; exit 64; }
# id|threads|mode (w workers / b BLAS)|types (all or PN_L6_Htr2c)|object role|scripts relative to $SCRIPTS
TABLE=$(cat <<'EOF'
L05a|2|w|PN_L6_Htr2c|analysis|downstream/cellwise/sv2_cw_loo_by_mouse.R
L05b|8|w|PN_L6_Htr2c|analysis|downstream/cellwise/sv3_cw136_mixed_model.R
L05c|2|w|all|analysis|downstream/cellwise/sv4_cw_by_celltype.R
L05d|1|b|PN_L6_Htr2c|analysis|downstream/cellwise/sv5_cw_top12_per_mouse.R
L05a_old136|2|w|PN_L6_Htr2c|analysis|downstream/cellwise/sv2_cw_loo_by_mouse_old136.R
L05b_old136|8|w|PN_L6_Htr2c|analysis|downstream/cellwise/sv3_cw136_mixed_model_old136.R
L05c_old136|2|w|all|analysis|downstream/cellwise/sv4_cw_by_celltype_old136.R
L05d_old136|1|b|PN_L6_Htr2c|analysis|downstream/cellwise/sv5_cw_top12_per_mouse_old136.R
L08|1|b|PN_L6_Htr2c|analysis|downstream/pb_top12_per_mouse.R
L09|1|b|all|analysis|downstream/analysis_pt_ct_markers.R downstream/pn_extra_genes.R
L04old8|8|w|PN_L6_Htr2c|analysis|downstream/L04old8_edger_nebula_8animals.R
EOF
)
source "$SCRIPTS/_notify.sh"
note() { nt_notify "[DMD-research] DR replay_w2 de_extras $JOB: $1"; }
CUR=none
fail() { local rc=$1; trap - ERR; set +e; nt_watch_stop; echo "STOP: $2" >&2
  nt_error "[DMD-research] DR replay_w2 de_extras $JOB ERROR: $2 (logs $OUTROOT/logs)"; nt_ensure_sender || true; exit "$rc"; }
trap 'fail $? "step $CUR failed (line $LINENO)"' ERR
trap 'fail 143 "interrupted (SIGTERM) in step $CUR"' TERM
trap 'fail 130 "interrupted (SIGINT) in step $CUR"' INT

[[ $(md5sum "$OLD_OBJ" | cut -d' ' -f1) == "$OLD_OBJ_MD5" ]] || fail 2 "old object md5 differs from $OLD_OBJ_MD5"
( cd "$DR_ROOT/inputs_frozen" && sha256sum -c --quiet SHA256SUMS ) > /dev/null 2>&1 || fail 2 "inputs_frozen fail their SHA256SUMS"
for s in L00 L02 L02w L03 L06 L07; do
  [[ -s $DR_ROOT/downstream/replay/$s/outputs.sha256 ]] || fail 2 "wave-1 replay step $s has no outputs.sha256"
  ( cd "$DR_ROOT/downstream/replay/$s" && sha256sum -c --quiet outputs.sha256 ) > /dev/null 2>&1 || fail 2 "wave-1 replay step $s fails its outputs.sha256"
done
mkdir -p "$OUTROOT/logs"

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_THREAD_LIMIT=1
export VARIANT=replay DR_MODE=replay DR_ROOT
export DR_OBJ=$OLD_OBJ DR_OBJ_ANALYSIS=$OLD_OBJ DR_OBJ_ALL=$OLD_OBJ
export DR_OUT=$DR_ROOT/downstream/replay FROZEN=$DR_ROOT/inputs_frozen
export DR_DESIGN_MANIFEST=$DR_ROOT/stage1b_designA/06_manifest.json DR_CELLTYPE_COL=cell_type
export DR_CW_DIR=$DR_OUT/L02 DR_SIGNATURE=$DR_OUT/L02w/F3_dr_DP140_effect.csv DR_PB_DIR=$DR_OUT/L03 DR_GENESETS=$DR_OUT/L06/genesets
export DR_CANON_OLD=$FROZEN/F3_v5_DP140_effect_136.csv DR_OLD_GENESETS=$FROZEN/genesets_K_pb_modules
export DR_OLD_SUBCLUSTERS=$FROZEN/PN_L6_Htr2c_subclusters_markers_modules.csv DR_C2C=$FROZEN/Cluster2Celltype_HDD1_2025-10-23.csv
export DR_RUN_MANIFEST=$DR_OUT/L00/dr_manifest.json DR_STAGE1_DIR=$DR_ROOT/stage1
unset DR_SET_FILE

note "job started: $*"
[[ -f $OUTROOT/steps_de_extras.tsv ]] || printf "step\tstart\tend\tminutes\tstatus\tthreads\tworkers\tblas\tobject\tobject_md5\tjob\n" > "$OUTROOT/steps_de_extras.tsv"
for ID in "$@"; do
  row=$(echo "$TABLE" | awk -F'|' -v id="$ID" '$1 == id')
  [[ -n $row ]] || fail 64 "unknown step $ID"
  IFS='|' read -r _ THR SMODE TYPES ROLE SCR <<< "$row"
  CUR=$ID
  if [[ $SMODE == w ]]; then W=$THR; B=1; else W=1; B=$THR; fi
  export DR_STEP=$ID DR_STEP_OUT=$OUTROOT/$ID DR_OBJ_ROLE=$ROLE DR_EXCLUDED_TYPES= DR_TYPES_ZERO_ANIMAL=
  export DR_ALLOWED_TYPES=$([[ $TYPES == all ]] && echo "$OLD_TYPES" || echo "$TYPES")
  export DR_THREADS=$THR DR_WORKERS=$W DR_BLAS=$B SV3_CORES=$W
  export OMP_NUM_THREADS=$B OPENBLAS_NUM_THREADS=$B MKL_NUM_THREADS=$B OMP_THREAD_LIMIT=$B
  if [[ -d $DR_STEP_OUT && -n $(ls -A "$DR_STEP_OUT" 2>/dev/null) ]]; then fail 2 "$DR_STEP_OUT already holds files (not overwritten)"; fi
  mkdir -p "$DR_STEP_OUT"
  t0=$(date '+%F %T'); s0=$SECONDS
  note "step $ID started ($THR threads)"
  nt_watch_start "[DMD-research] DR replay_w2 de_extras $JOB step $ID" $$
  for f in $SCR; do
    echo "$(date '+%F %T') $ID: /usr/bin/Rscript $SCRIPTS/$f" >> "$OUTROOT/logs/$ID.log"
    /usr/bin/Rscript "$SCRIPTS/$f" >> "$OUTROOT/logs/$ID.log" 2>&1
  done
  nt_watch_stop
  ( cd "$DR_STEP_OUT" && find . -type f ! -name '*.sha256' -print0 | sort -z | xargs -0 -r sha256sum > "$DR_STEP_OUT/outputs.sha256" )
  mins=$(( (SECONDS - s0) / 60 ))
  printf "%s\t%s\t%s\t%s\tok\t%s\t%s\t%s\t%s\t%s\t%s\n" "$ID" "$t0" "$(date '+%F %T')" "$mins" "$THR" "$W" "$B" "$ROLE:$OLD_OBJ" "$OLD_OBJ_MD5" "$JOB" >> "$OUTROOT/steps_de_extras.tsv"
  note "step $ID complete (${mins} min)"
done
CUR=none
note "job complete: $*"
nt_ensure_sender || true
