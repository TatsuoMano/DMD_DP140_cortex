#!/usr/bin/env bash
# L11: AUCell of the frozen 192 regulons on the frozen 6,339 features, for the PN_L6_Htr2c nuclei of the step's object
# (RERUN_PLAN.md 5-1 L11; author decision D3: regulons not re-inferred; addendum 1 A6 D-g: --seed 20261020).
# Called by run_downstream.sh (step L11, 8 threads, mode w: AUCell workers = DR_WORKERS, BLAS threads 1); the step's
# second script, F6_limma_dp140.R, then tests the per-animal means.
# DR (doublet reanalysis, stage 2 wave 2, 2026-10-21): written from the 2026-04-28 production script as logged
# (code release 07_communication_regulons/lookup_L20_scenic_commands/F6_production_mouse_as_logged.sh, Step 1 lines 15-37
# and Step 4 lines 64-68; GAPS 29, 30; copy in downstream/_orig/scenic/). Steps 2 and 3 (GRNBoost2, cisTarget) are not run.
#   1. L11_export_loom.R: the loom of the step object's PN_L6_Htr2c nuclei restricted to the frozen features (Step 1)
#   2. pyscenic aucell, as Step 4 (same CLI, --transpose kept although it applies to csv input only) with
#      --seed 20261020 (D-g; the 2026-04-28 run had no seed) and --num_workers DR_WORKERS (2026-04-28: 16)
#   3. L11_export_auc.py: per-nucleus AUCell table and per-animal means (the former inline heredoc, GAPS 30)
# Python environment: pyscenic_env (pyscenic 0.12.1). Since 2026-05-22 the user site (~/.local) holds numpy 2.2.6, which
# breaks dask 2023.4.1 and so the pyscenic CLI, and the env's own setuptools 82 has no pkg_resources (ctxcore needs it).
# The step therefore runs with PYTHONNOUSERSITE=1 and PYTHONPATH = a folder of links to the user-site entries that are
# not newer than the 2026-04-28 run (14:58 JST; pkg_resources of setuptools 57.5 among them), which reconstructs the
# import set of that run as far as the files allow. The links and every package version are recorded in the step output.
# PYTHONDONTWRITEBYTECODE=1 keeps the linked user-site folders unmodified (their mtimes define the reconstruction).
# Environment check (audit wave-2 review F18, 2026-10-21): before anything is computed, L11_env_snapshot.py records the Python
# version, every selected user-site entry (content sha256 of its files), and the distributions of the env and of the selected
# entries into L11_env_snapshot.json, and compares them with L11_env_reference.json next to this script (the environment of the
# approved replay of 2026-10-21, checked against that run's L11_pyshim_links.txt and L11_python_env.txt). Any difference stops
# the step; the shim is then checked to hold exactly the snapshot's entries, and L11_export_auc.py copies the snapshot's
# digest and verdict into L11_aucell_run.json.
# Nothing under /tmp; outputs only under DR_STEP_OUT, never overwritten.
set -Eeuo pipefail
HERE=$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")
: "${DR_STEP_OUT:?run through run_downstream.sh}" "${FROZEN:?}" "${DR_WORKERS:?}" "${DR_RUN_MANIFEST:?}"
[[ $DR_WORKERS =~ ^[1-8]$ ]] || { echo "L11: DR_WORKERS must be 1-8 (got $DR_WORKERS)" >&2; exit 2; }
export L11_SEED=20261020
PYENV=$HOME/anaconda3/envs/pyscenic_env
USERSITE=$HOME/.local/lib/python3.10/site-packages
CUTOFF="2026-04-28 14:58"
REG=$FROZEN/scenic/mouse_regulons.csv
log() { echo "$(date '+%F %T') | L11 | $*"; }

# 0. the two frozen SCENIC inputs against their sha256 (the driver checks all of FROZEN before --run; repeated here
#    because this step reads them directly)
( cd "$FROZEN" && grep -E '  (\./)?scenic/(mouse_regulons\.csv|mouse_full_loom_features\.txt)$' SHA256SUMS | sha256sum -c --quiet - ) \
  || { echo "L11: frozen SCENIC inputs fail their sha256" >&2; exit 2; }
[[ $(grep -cE '  (\./)?scenic/(mouse_regulons\.csv|mouse_full_loom_features\.txt)$' "$FROZEN/SHA256SUMS") == 2 ]] \
  || { echo "L11: SHA256SUMS does not list both frozen SCENIC inputs" >&2; exit 2; }
for f in mouse_full_new.loom mouse_auc_new.loom _pyshim; do
  [[ ! -e $DR_STEP_OUT/$f ]] || { echo "L11: $DR_STEP_OUT/$f exists; outputs are never overwritten" >&2; exit 2; }
done

# 0b. the Python environment against the replay reference (F18); stops on any difference
"$PYENV/bin/python" -c "pass" || { echo "L11: $PYENV/bin/python not runnable" >&2; exit 2; }
/usr/bin/python3 "$HERE/L11_env_snapshot.py" --pyenv "$PYENV" --usersite "$USERSITE" --cutoff "$CUTOFF" \
  --reference "$HERE/L11_env_reference.json" --out "$DR_STEP_OUT/L11_env_snapshot.json" \
  || { echo "L11: the Python environment differs from the replay reference (see $DR_STEP_OUT/L11_env_snapshot.json)" >&2; exit 2; }

# 1. loom with the frozen features
log "export loom (R)"
/usr/bin/Rscript "$HERE/L11_export_loom.R"

# 2. python environment of the 2026-04-28 run, then AUCell
SHIM=$DR_STEP_OUT/_pyshim
mkdir "$SHIM"
find "$USERSITE" -mindepth 1 -maxdepth 1 ! -newermt "$CUTOFF" ! -name __pycache__ ! -name '*.pth' -exec ln -s {} "$SHIM/" \;
ls -l --time-style=long-iso "$SHIM" | awk 'NR>1 {print $NF}' > "$DR_STEP_OUT/L11_pyshim_links.txt"
# F18: the shim holds exactly the entries of the snapshot that matched the reference
/usr/bin/python3 - "$DR_STEP_OUT/L11_env_snapshot.json" "$SHIM" <<'PY' || { echo "L11: shim entries differ from the environment snapshot" >&2; exit 2; }
import json, os, sys
s = json.load(open(sys.argv[1])); names = sorted(e["name"] for e in s["entries"]); shim = sorted(os.listdir(sys.argv[2]))
print("shim entries = snapshot entries:", names == shim); sys.exit(0 if names == shim else 1)
PY
export PYTHONNOUSERSITE=1 PYTHONPATH=$SHIM PYTHONDONTWRITEBYTECODE=1   # no .pyc written through the links into ~/.local (would move the mtimes the cutoff reads)
"$PYENV/bin/python" -c "import sys, numpy, pandas, scipy, dask, loompy, pyscenic, ctxcore, numba
for m in (numpy, pandas, scipy, dask, loompy, pyscenic, ctxcore, numba): print(m.__name__, getattr(m, '__version__', '?'), m.__file__)
print('python', sys.version.split()[0])" > "$DR_STEP_OUT/L11_python_env.txt"
log "pyscenic aucell (seed $L11_SEED, $DR_WORKERS workers)"
"$PYENV/bin/pyscenic" aucell "$DR_STEP_OUT/mouse_full_new.loom" "$REG" \
  --output "$DR_STEP_OUT/mouse_auc_new.loom" \
  --num_workers "$DR_WORKERS" \
  --seed "$L11_SEED" \
  --transpose 2>&1 | tail -20

# 3. per-nucleus and per-animal tables
log "export AUCell tables"
"$PYENV/bin/python" "$HERE/L11_export_auc.py"
# the links (recorded in L11_pyshim_links.txt) are removed so the step folder holds regular files only: outputs.sha256 lists
# regular files, and M00 compares that list with every file it fetches (a link to ~/.local would dangle on the Mac)
find "$SHIM" -mindepth 1 -maxdepth 1 -type l -delete
rmdir "$SHIM" || { echo "L11: $SHIM holds more than the links (files written through the links?)" >&2; exit 2; }
log "done"
