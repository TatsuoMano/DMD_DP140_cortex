#!/usr/bin/env bash
# L11_seed_sweep_replay.sh: AUCell seed sensitivity on the REPLAY loom (stage 2 wave 2, 2026-10-21). Not a step of the plan:
# a record for the replay report. The 2026-04-28 AUCell had no seed and pySCENIC breaks rank ties at random; in this sparse
# data most of the 6,339 features of a nucleus are zero, so the tie-breaking moves the per-nucleus AUC. This runs the same
# aucell call as L11 on the same input loom (replay_w2/L11_fin/mouse_full_new.loom, equal to the frozen 2026-04-28 loom) with
# ten seeds (20261020 = the preregistered seed, and 20261021-20261029), exports per-nucleus and per-animal tables with
# L11_export_auc.py --selfcheck, and runs the Fig. 7 limma on each (L11_seed_sweep_limma.R). Only the replay object's data;
# nothing of main, r05, r15 or noreinst is read. 8 workers, one job; outputs under downstream/replay_w2/L11_seedsweep/.
set -Eeuo pipefail
export TZ=Asia/Tokyo
PROJ=${DMD_SCI3_ROOT}
S=$PROJ/scripts/doublet_reanalysis_2026-10-20
W=$PROJ/doublet_reanalysis_2026-10-20/downstream/replay_w2
FROZEN=$PROJ/doublet_reanalysis_2026-10-20/inputs_frozen
OUT=$W/L11_seedsweep
LOOM=$W/L11_fin/mouse_full_new.loom
[[ -r $LOOM ]] || { echo "missing $LOOM" >&2; exit 2; }
[[ ! -e $OUT ]] || { echo "$OUT exists; never overwritten" >&2; exit 2; }
mkdir -p "$OUT"
source "$S/_notify.sh"
nt_notify "[DMD-research] DR replay_w2 L11 seed sweep (10 seeds, replay loom): started"
trap 'nt_error "[DMD-research] DR replay_w2 L11 seed sweep ERROR at line $LINENO; see $OUT/sweep.log"' ERR
PYENV=$HOME/anaconda3/envs/pyscenic_env
SHIM=$OUT/_pyshim; mkdir "$SHIM"
find "$HOME/.local/lib/python3.10/site-packages" -mindepth 1 -maxdepth 1 ! -newermt "2026-04-28 14:58" ! -name __pycache__ ! -name '*.pth' -exec ln -s {} "$SHIM/" \;
export PYTHONNOUSERSITE=1 PYTHONPATH=$SHIM PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
{
  for seed in 20261020 20261021 20261022 20261023 20261024 20261025 20261026 20261027 20261028 20261029; do
    echo "$(date '+%F %T') seed $seed"
    "$PYENV/bin/pyscenic" aucell "$LOOM" "$FROZEN/scenic/mouse_regulons.csv" --output "$OUT/auc_seed$seed.loom" \
      --num_workers 8 --seed "$seed" --transpose 2>&1 | tail -2
    "$PYENV/bin/python" "$S/downstream/scenic/L11_export_auc.py" --auc "$OUT/auc_seed$seed.loom" --full "$LOOM" --out "$OUT/seed$seed"
  done
  /usr/bin/Rscript "$S/downstream/wave2/L11_seed_sweep_limma.R" "$OUT"
} > "$OUT/sweep.log" 2>&1
find "$SHIM" -mindepth 1 -maxdepth 1 -type l -delete; rmdir "$SHIM"
nt_notify "[DMD-research] DR replay_w2 L11 seed sweep: complete"
