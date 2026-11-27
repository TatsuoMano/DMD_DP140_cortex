#!/usr/bin/env bash
# L11s: AUCell seed sweep on the L11 loom of the variant (stage 3, 2026-10-22; review record stage3_aucell_seeds).
# Why: PREREGISTRATION.md addendum 5. pySCENIC AUCell breaks rank ties at random, so the AUC depends on the seed. The ten-seed
# sweep of stage 2 (wave2/L11_seed_sweep_replay.sh) was run on the OLD PN_L6_Htr2c set (3,482 nuclei, doublets included); the
# main run scores the new set with the single preregistered seed 20261020. This step repeats that sweep, with the same ten
# seeds and the same calls, on the variant's own L11 loom (main: 3,298 nuclei), so the manuscript can quote the seed range of
# the data it reports. Record step: it does not replace L11 and never writes into it.
# Called by run_downstream.sh (step L11s, 8 threads, mode w: AUCell workers = DR_WORKERS, BLAS threads 1). Reads only:
#   $DR_OUT/L11/mouse_full_new.loom   the input loom of L11 (6,339 frozen features, PN_L6_Htr2c of the variant), read only;
#                                     its md5 must equal the one L11 recorded in L11_aucell_run.json
#   $DR_OUT/L11/                      outputs.sha256 (checked) and L11_aucell_run.json; L11 must have an ok row in steps.tsv
#   $FROZEN/scenic/mouse_regulons.csv the frozen 192 regulons (sha256 from SHA256SUMS; md5 must equal L11's record)
# Per seed (20261020-20261029, the seeds of addendum 5 and of the stage-2 sweep):
#   1. pyscenic aucell, the call of L11 (same CLI, --transpose, --num_workers DR_WORKERS, --seed <seed>) -> auc_seed<seed>.loom
#   2. L11_export_auc.py --auc/--full/--out (export-only mode, the export code of L11) -> seed<seed>/
#      mouse_auc_matrix_with_loom_counts.csv.gz (per nucleus) and F6C_per_mouse_AUC.csv (per-animal means)
# Then wave2/L11_seed_sweep_limma.R (the Fig. 7 limma of F6_limma_dp140.R on every seed; the script of the stage-2 sweep) ->
# seed<seed>/F6_limma_dp140_regulon_stats.csv and seed_sweep_limma_long.tsv, and L11s_sweep_check.py -> L11s_sweep.json
# (per-seed nominal counts; reproduction of L11 by seed 20261020: per-nucleus, per-animal and limma tables must equal L11's,
# else the step stops). Python environment: the same check and shim as L11 (L11_env_snapshot.py against L11_env_reference.json).
# Nothing under /tmp; outputs only under DR_STEP_OUT, never overwritten.
set -Eeuo pipefail
HERE=$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")
: "${DR_STEP_OUT:?run through run_downstream.sh}" "${FROZEN:?}" "${DR_WORKERS:?}" "${DR_OUT:?}" "${VARIANT:?}"
[[ $DR_WORKERS =~ ^[1-8]$ ]] || { echo "L11s: DR_WORKERS must be 1-8 (got $DR_WORKERS)" >&2; exit 2; }
SEEDS="20261020 20261021 20261022 20261023 20261024 20261025 20261026 20261027 20261028 20261029"
PYENV=$HOME/anaconda3/envs/pyscenic_env
USERSITE=$HOME/.local/lib/python3.10/site-packages
CUTOFF="2026-04-28 14:58"
REG=$FROZEN/scenic/mouse_regulons.csv
L11=$DR_OUT/L11
LOOM=$L11/mouse_full_new.loom
log() { echo "$(date '+%F %T') | L11s | $*"; }

# 0. inputs: the frozen regulons, the L11 step folder of this variant (ok row, outputs.sha256), its loom and run record
( cd "$FROZEN" && grep -E '  (\./)?scenic/(mouse_regulons\.csv|mouse_full_loom_features\.txt)$' SHA256SUMS | sha256sum -c --quiet - ) \
  || { echo "L11s: frozen SCENIC inputs fail their sha256" >&2; exit 2; }
awk -F'\t' '$1 == "L11" && $5 == "ok"' "$DR_OUT/steps.tsv" | grep -q . || { echo "L11s: L11 has no ok row in $DR_OUT/steps.tsv" >&2; exit 2; }
( cd "$L11" && sha256sum -c --quiet outputs.sha256 ) || { echo "L11s: $L11 fails its outputs.sha256" >&2; exit 2; }
[[ -r $LOOM && -r $L11/L11_aucell_run.json ]] || { echo "L11s: $LOOM or L11_aucell_run.json missing" >&2; exit 2; }
for f in L11s_inputs.json L11s_env_snapshot.json L11s_sweep.json seed_sweep_limma_long.tsv _pyshim; do
  [[ ! -e $DR_STEP_OUT/$f ]] || { echo "L11s: $DR_STEP_OUT/$f exists; outputs are never overwritten" >&2; exit 2; }
done
/usr/bin/python3 - "$L11/L11_aucell_run.json" "$LOOM" "$REG" "$FROZEN/scenic/mouse_full_loom_features.txt" "$VARIANT" "$SEEDS" \
  "$DR_STEP_OUT/L11s_inputs.json" <<'PY' || { echo "L11s: the inputs differ from the L11 run record" >&2; exit 2; }
import hashlib, json, sys
runf, loom, reg, feat, var, seeds, out = sys.argv[1:]
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
r = json.load(open(runf)); bad = []
got = dict(loom=md5(loom), regulons=md5(reg), features=md5(feat))
if r.get("variant") != var: bad.append(f"L11 run record variant {r.get('variant')}, not {var}")
if r.get("seed") != 20261020: bad.append(f"L11 seed {r.get('seed')}")
if r["files"]["mouse_full_new.loom"] != got["loom"]: bad.append("loom md5 differs from the L11 record")
if r["regulons"]["md5"] != got["regulons"] or r["regulons"]["n"] != 192: bad.append("regulon file differs from the L11 record")
if r["features"]["md5"] != got["features"] or r["features"]["n"] != 6339: bad.append("feature list differs from the L11 record")
rec = dict(step="L11s", variant=var, seeds=[int(s) for s in seeds.split()], l11_run_record=runf, l11_seed=r.get("seed"),
           md5=got, n_nuclei=r["n_nuclei"], nuclei_per_animal=r["nuclei_per_animal"], problems=bad)
json.dump(rec, open(out, "x"), indent=1)
print("L11s inputs:", "ok" if not bad else bad, got)
sys.exit(1 if bad else 0)
PY

# 0b. the Python environment against the replay reference (as L11, F18); stops on any difference
/usr/bin/python3 "$HERE/L11_env_snapshot.py" --pyenv "$PYENV" --usersite "$USERSITE" --cutoff "$CUTOFF" \
  --reference "$HERE/L11_env_reference.json" --out "$DR_STEP_OUT/L11s_env_snapshot.json" \
  || { echo "L11s: the Python environment differs from the replay reference (see $DR_STEP_OUT/L11s_env_snapshot.json)" >&2; exit 2; }
SHIM=$DR_STEP_OUT/_pyshim
mkdir "$SHIM"
find "$USERSITE" -mindepth 1 -maxdepth 1 ! -newermt "$CUTOFF" ! -name __pycache__ ! -name '*.pth' -exec ln -s {} "$SHIM/" \;
/usr/bin/python3 - "$DR_STEP_OUT/L11s_env_snapshot.json" "$SHIM" <<'PY' || { echo "L11s: shim entries differ from the environment snapshot" >&2; exit 2; }
import json, os, sys
s = json.load(open(sys.argv[1])); names = sorted(e["name"] for e in s["entries"]); shim = sorted(os.listdir(sys.argv[2]))
print("shim entries = snapshot entries:", names == shim); sys.exit(0 if names == shim else 1)
PY
export PYTHONNOUSERSITE=1 PYTHONPATH=$SHIM PYTHONDONTWRITEBYTECODE=1

# 1-2. AUCell and export per seed
for seed in $SEEDS; do
  log "seed $seed: pyscenic aucell ($DR_WORKERS workers)"
  "$PYENV/bin/pyscenic" aucell "$LOOM" "$REG" --output "$DR_STEP_OUT/auc_seed$seed.loom" \
    --num_workers "$DR_WORKERS" --seed "$seed" --transpose 2>&1 | tail -2
  "$PYENV/bin/python" "$HERE/L11_export_auc.py" --auc "$DR_STEP_OUT/auc_seed$seed.loom" --full "$LOOM" --out "$DR_STEP_OUT/seed$seed"
done

# 3. Fig. 7 limma per seed (the stage-2 sweep script), then the summary and the reproduction check of L11
log "limma per seed"
/usr/bin/Rscript "$HERE/../wave2/L11_seed_sweep_limma.R" "$DR_STEP_OUT"
log "summary and reproduction of L11 by seed 20261020"
"$PYENV/bin/python" "$HERE/L11s_sweep_check.py" --l11 "$L11" --sweep "$DR_STEP_OUT" --seeds $SEEDS

find "$SHIM" -mindepth 1 -maxdepth 1 -type l -delete
rmdir "$SHIM" || { echo "L11s: $SHIM holds more than the links" >&2; exit 2; }
log "done"
