#!/usr/bin/env bash
# T02: scDRS on the h5ad of the analysis-eligible nuclei (RERUN_PLAN.md 5-2 T02). Stage 2 wave 2, 2026-10-21.
# Retargeted from 06_gene_sets_genetics/scdrs_magma_mgi/run_scdrs_magma_mgi.sh (ASD with the MHC region, 2026-09-24),
# scdrs_scz_bd/run_scdrs_noMHC.sh (ASD, SCZ and BD without the MHC region, 2026-10-05) and run_scdrs_scz_eur.sh (SCZ European,
# without MHC, 2026-10-06) on ncnp-trx40. The gene sets are fixed (GWAS-derived, MGI strict 1:1, top 500, munged on those
# dates; md5 pinned below) and do not depend on the mouse data; only the h5ad changes (T00 dr_<variant>.h5ad instead of
# tl0234.h5ad). Settings unchanged: scDRS 1.0.2 (random_seed 0 inside), --n-ctrl 10000, mean_var matching, vs weights,
# flag-filter-data and flag-raw-count True, group analysis by cell_type.
#
# Runs (one trait each; the 2026-10-05 three-trait gene-set file is split by trait, which does not change the scores, since
# compute-score scores every trait separately with the same internal seed): ASD_MHC, ASD, SCZ, BD, SCZEUR. They run in
# parallel, min(DR_WORKERS, runs) at a time, each with DR_WORKERS / that many BLAS threads (8 threads in all; the 2026-09/10
# runs used 48 threads but most of scDRS is single-threaded sparse work).
# Per-type tests (2-1, C06-02): the h5ad holds every analysis-eligible nucleus; the group tables are filtered to the types with
# allowed_type == TRUE in the h5ad (L12; DR_ALLOWED_TYPES) and the excluded types are written out. The class-level test
# (analysis_class_level_test.py of 2026-09-24, unchanged) runs on the filtered table; with excluded types its group sizes
# change, which the output records (the local M13 repeats it).
# Outputs (DR_STEP_OUT/<run>/): <trait>.score.gz, <trait>.full_score.gz (several GB, kept until the results are accepted),
# group_<run>.tsv (all types), group_<run>_allowed.tsv, class_level_test_<run>.txt, logs; T02_summary.json.
# Test hooks (replay only): DR_T02_RUNS (subset of runs), DR_T02_NCTRL (fewer control sets), DR_T02_SKIP_DOWNSTREAM=1.
#   A short replay: DR_T02_RUNS=ASD_MHC DR_T02_NCTRL=20 DR_T02_SKIP_DOWNSTREAM=1 on the replay h5ad gives raw_score per cell,
#   which does not depend on the control sets and must equal raw_score of ASD_g500_c10000_mgi.score.gz (2026-09-24);
#   T02 compares it when DR_MODE=replay (and every column when the full settings are used).
# DR_T02_DRYRUN=1 checks the inputs and prints the plan only; it writes nothing.
# Wave-2 fixes (audit review, 2026-10-21): the test hooks and the dry run are refused in a driver run (DR_DRIVER_RUN=1, F03);
# the dry run exits before anything is written (F03); T00 is checked as the source of the h5ad (T00_summary.json variant and
# mode, h5ad md5, the relay record and T00_inputs.json it was built from, the T00 ok row) and the relayed L00/L12 chain through
# T_inputs_check.py, which writes T02_inputs.json (F05); the allowed types come from the driver's DR_ALLOWED_TYPES and the
# h5ad's allowed_type must agree (F05); a failing scDRS command or class-level test stops the step (exit codes propagated,
# F15); T02_summary.json records class_test_returncode per run and skip_downstream.
# audit recheck R03 (2026-10-22): the relay record is no longer compared as a whole file (its md5 changed with every
# --verify-record or later relay of the T03 inputs, which refused a T00 built from the same files). T_inputs_check.py
# --same-inputs-as T00_inputs.json compares a normalized fingerprint of the L00 and L12 inputs instead (relayed file md5,
# their ok rows, the objects and the 06 manifest and gate); the relay record md5 stays recorded in both inputs records.
set -Eeuo pipefail
export TZ=Asia/Tokyo
HERE=$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")
source "$HERE/_trx40_env.sh"
: "${DR_STEP_OUT:?run through run_downstream.sh}" "${VARIANT:?}" "${DR_MODE:?}" "${DR_OUT:?}"
P=$HOME/projects/DMD-research
MGI=$P/server_analysis_2026-09-24_scdrs_mgi; SB=$P/server_analysis_2026-10-05_scdrs_scz_bd
declare -A GS=( [ASD_MHC]=$MGI/results/asd_top500_mgi.gs:711943e68c05dcf70387d40317dbef2b:ASD
                [ASD]=$SB/results_noMHC/asd_scz_bd_top500_mgi_noMHC.gs:d2526b929a8259b39057308c25460bbe:ASD
                [SCZ]=$SB/results_noMHC/asd_scz_bd_top500_mgi_noMHC.gs:d2526b929a8259b39057308c25460bbe:SCZ
                [BD]=$SB/results_noMHC/asd_scz_bd_top500_mgi_noMHC.gs:d2526b929a8259b39057308c25460bbe:BD
                [SCZEUR]=$SB/results_scz_eur/scz_eur_top500_mgi_noMHC.gs:c75ad7949c87cf65177d789c8a96d4e3:SCZEUR )
declare -A OLD_SCORE=( [ASD_MHC]=$MGI/results/ASD_g500_c10000_mgi.score.gz [ASD]=$SB/results_noMHC/ASD_g500_c10000_mgi_noMHC.score.gz
                       [SCZ]=$SB/results_noMHC/SCZ_g500_c10000_mgi_noMHC.score.gz [BD]=$SB/results_noMHC/BD_g500_c10000_mgi_noMHC.score.gz
                       [SCZEUR]=$SB/results_scz_eur/SCZEUR_g500_c10000_mgi_noMHC.score.gz )
CLASS_TEST=$MGI/scripts/analysis_class_level_test.py; CLASS_TEST_MD5=109acb32646d6592c859bfe0633004c1
RUNS=${DR_T02_RUNS:-ASD_MHC,ASD,SCZ,BD,SCZEUR}; N_CTRL=${DR_T02_NCTRL:-10000}
for h in DR_T02_RUNS DR_T02_NCTRL DR_T02_SKIP_DOWNSTREAM; do [[ -z ${!h:-} || $DR_MODE == replay ]] || { echo "test hook $h is replay-only" >&2; exit 64; }; done
trx40_no_hooks_in_driver_run DR_T02_RUNS DR_T02_NCTRL DR_T02_SKIP_DOWNSTREAM DR_T02_DRYRUN || exit 64   # F03
case "$DR_MODE" in main|replay) ;; *) echo "T02 runs for main and replay only" >&2; exit 64 ;; esac
WORKERS=${DR_WORKERS:-8}; IFS=, read -r -a RL <<< "$RUNS"; NR=${#RL[@]}
PAR=$(( WORKERS < NR ? WORKERS : NR )); TPR=$(( WORKERS / PAR )); (( TPR >= 1 )) || TPR=1
OUT=$DR_STEP_OUT
[[ -e $OUT/T02_summary.json ]] && { echo "$OUT already holds a T02 run" >&2; exit 65; }
H5=$DR_OUT/T00/dr_$VARIANT.h5ad
log() { echo "$(date '+%F %T') | T02 | $*"; }
trx40_ram_check
[[ -r $H5 && -r $DR_OUT/T00/T00_summary.json ]] || { echo "STOP: $H5 missing: run T00 first" >&2; exit 66; }
[[ $(md5sum "$CLASS_TEST" | cut -d' ' -f1) == "$CLASS_TEST_MD5" ]] || { echo "STOP: class-level test script changed" >&2; exit 66; }
for r in "${RL[@]}"; do
  [[ -n ${GS[$r]:-} ]] || { echo "unknown run $r" >&2; exit 64; }
  IFS=: read -r f m t <<< "${GS[$r]}"
  [[ $(md5sum "$f" | cut -d' ' -f1) == "$m" ]] || { echo "STOP: gene-set file $f changed" >&2; exit 66; }
  (( $(awk -F'\t' -v t="$t" 'NR > 1 && $1 == t' "$f" | wc -l) == 1 )) || { echo "STOP: trait $t not found once in $f" >&2; exit 66; }
done
log "variant $VARIANT mode $DR_MODE h5ad $H5 runs ${RUNS} n_ctrl $N_CTRL; $PAR in parallel x $TPR threads"
if [[ ${DR_T02_DRYRUN:-0} == 1 ]]; then   # writes nothing (F03)
  cat <<EOP
T02 DRY RUN: $NR runs (${RUNS}), $PAR at a time with $TPR thread(s) each, n_ctrl $N_CTRL, h5ad $(du -h "$H5" | cut -f1)
  2026-09/10 at 48 threads, 83,364 cells: compute-score 1.25 h per trait, perform-downstream 1.6 h per trait (logs/timing.txt)
  estimate here: about 3-5 h wall if the five runs scale in parallel (2.9 h per run at 48 threads, most of it single-threaded),
  up to about 14-20 h if they do not (all runs one after another); full_score.gz files several GB each in $OUT
EOP
  exit 0
fi
# ---- T00 as the source of the h5ad (F05): its summary, h5ad md5, inputs record and ok row (the inputs themselves: R03 below)
python3 - "$DR_OUT/T00" "$H5" "$VARIANT" "$DR_MODE" "$DR_OUT/steps.tsv" <<'PYT'
import csv, hashlib, json, os, sys
t00, h5, var, mode, stf = sys.argv[1:]
def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()
S = json.load(open(os.path.join(t00, "T00_summary.json"))); bad = []
if (S.get("variant"), S.get("mode")) != (var, mode): bad.append(f"T00 summary is {S.get('variant')}/{S.get('mode')}")
if S.get("h5ad") != os.path.basename(h5) or S.get("h5ad_md5") != md5(h5): bad.append("the h5ad differs from the md5 in T00_summary.json")
if S.get("inputs_record_md5") != md5(os.path.join(t00, "T00_inputs.json")): bad.append("T00_inputs.json differs from T00_summary.json")
if not os.path.exists(os.path.join(t00, "outputs.sha256")): bad.append("T00 has no outputs.sha256 (not completed)")
ok = [r for r in csv.DictReader(open(stf), delimiter="\t") if r["step"] == "T00" and r["status"] == "ok"] if os.path.exists(stf) else []
if not ok: bad.append("no ok row of T00 in steps.tsv")
print("\n".join("STOP: " + b for b in bad) if bad else "T00 source ok: summary, h5ad md5, inputs record, ok row")
sys.exit(1 if bad else 0)
PYT
mkdir -p "$OUT/inputs"
for r in "${RL[@]}"; do
  IFS=: read -r f m t <<< "${GS[$r]}"
  [[ -e $OUT/inputs/$r.gs ]] || awk -F'\t' -v t="$t" 'NR == 1 || $1 == t' "$f" > "$OUT/inputs/$r.gs"
  (( $(wc -l < "$OUT/inputs/$r.gs") == 2 )) || { echo "STOP: trait $t not found once in $f" >&2; exit 66; }
done
trx40_scdrs_env
python -c "import scdrs; assert scdrs.__version__ == '1.0.2', scdrs.__version__"
# relayed L00/L12 chain and the allowed types of this driver run (F05); the same L00/L12 inputs as T00 by normalized fingerprint
# (R03); in the scDRS environment for h5py
python "$HERE/T_inputs_check.py" --step T02 --variant "$VARIANT" --mode "$DR_MODE" --inputs "$(trx40_inputs)" --steps L00,L12 \
  --out "$OUT/T02_inputs.json" --allowed-types "${DR_ALLOWED_TYPES:-}" --h5ad-allowed "$H5" --same-inputs-as "$DR_OUT/T00/T00_inputs.json" \
  --consumed "$H5" "$DR_OUT/T00/T00_summary.json" "$DR_OUT/T00/T00_inputs.json" "$CLASS_TEST" $(for r in "${RL[@]}"; do echo "${GS[$r]%%:*}"; done | sort -u) \
  || { echo "STOP: T02 inputs do not derive from the approved inputs (see above)" >&2; exit 66; }
export H5 OUT N_CTRL TPR DR_MODE
run_one() {   # run_one <run>
  local r=$1 t D; t=$(awk -F'\t' 'NR==2{print $1}' "$OUT/inputs/$r.gs"); D=$OUT/$r; mkdir -p "$D"
  export OMP_NUM_THREADS=$TPR OPENBLAS_NUM_THREADS=$TPR MKL_NUM_THREADS=$TPR NUMEXPR_NUM_THREADS=$TPR NUMEXPR_MAX_THREADS=$TPR NUMBA_NUM_THREADS=$TPR
  echo "$(date '+%F %T') $r compute-score start" >> "$OUT/timing.txt"
  # explicit "|| return 1" (F15): run_one runs inside "run_one {} || exit 255", where set -e is off
  scdrs compute-score --h5ad-file "$H5" --h5ad-species mouse --cov-file None --gs-file "$OUT/inputs/$r.gs" --gs-species mouse \
    --ctrl-match-opt mean_var --weight-opt vs --adj-prop None --flag-filter-data True --flag-raw-count True --n-ctrl "$N_CTRL" \
    --flag-return-ctrl-raw-score False --flag-return-ctrl-norm-score True --out-folder "$D" > "$D/compute.log" 2>&1 \
    || { echo "compute-score failed for $r (see $D/compute.log)" >&2; return 1; }
  [[ -s $D/$t.score.gz ]] || { echo "no score file for $r" >&2; return 1; }
  echo "$(date '+%F %T') $r compute-score done" >> "$OUT/timing.txt"
  if [[ ${DR_T02_SKIP_DOWNSTREAM:-0} != 1 ]]; then
    scdrs perform-downstream --h5ad-file "$H5" --score-file "$D/$t.full_score.gz" --group-analysis cell_type \
      --flag-filter-data True --flag-raw-count True --out-folder "$D" > "$D/downstream.log" 2>&1 \
      || { echo "perform-downstream failed for $r (see $D/downstream.log)" >&2; return 1; }
    [[ -s $D/$t.scdrs_group.cell_type ]] || { echo "no group table for $r" >&2; return 1; }
    cp "$D/$t.scdrs_group.cell_type" "$OUT/group_$r.tsv"
    echo "$(date '+%F %T') $r perform-downstream done" >> "$OUT/timing.txt"
  fi
}
export -f run_one
printf '%s\n' "${RL[@]}" | xargs -P "$PAR" -I{} bash -c 'run_one {} || exit 255'
# allowed types, class-level test, replay comparison, summary
python - "$OUT" "$H5" "$VARIANT" "$DR_MODE" "$RUNS" "$N_CTRL" "$CLASS_TEST" "${DR_T02_SKIP_DOWNSTREAM:-0}" "${DR_ALLOWED_TYPES:-}" <<PY
import json, os, subprocess, sys
import numpy as np, pandas as pd, h5py
out, h5, var, mode, runs, nctrl, ctest, skip, allowed_env = sys.argv[1:]
f = h5py.File(h5, "r")
dec = lambda a: np.array([x.decode() if isinstance(x, bytes) else x for x in a])
ct = dec(f["obs/cell_type/categories"][:])[f["obs/cell_type/codes"][:]]
# F05: the allowed types are the driver's DR_ALLOWED_TYPES of this run (T_inputs_check.py has checked that the h5ad agrees)
allowed = sorted(t for t in allowed_env.split(",") if t); excluded = sorted(set(ct) - set(allowed))
assert allowed, "DR_ALLOWED_TYPES is empty"
OLD = {"ASD_MHC": "${OLD_SCORE[ASD_MHC]}", "ASD": "${OLD_SCORE[ASD]}", "SCZ": "${OLD_SCORE[SCZ]}", "BD": "${OLD_SCORE[BD]}", "SCZEUR": "${OLD_SCORE[SCZEUR]}"}
S = {"step": "T02", "variant": var, "mode": mode, "h5ad": h5, "n_ctrl": int(nctrl), "allowed_types": allowed, "excluded_types": excluded,
     "skip_downstream": skip == "1", "allowed_types_source": "DR_ALLOWED_TYPES", "runs": {}}
for r in runs.split(","):
    gs = open(os.path.join(out, "inputs", r + ".gs")).read().split("\n")[1].split("\t")[0]
    R = {"trait": gs}
    if skip != "1":
        g = pd.read_csv(os.path.join(out, f"group_{r}.tsv"), sep="\t", index_col=0)
        g.loc[[x for x in g.index if x in allowed]].to_csv(os.path.join(out, f"group_{r}_allowed.tsv"), sep="\t")
        R["types_in_group_table"] = len(g); R["types_allowed"] = int(sum(x in allowed for x in g.index))
        cp = subprocess.run([sys.executable, ctest, os.path.join(out, f"group_{r}_allowed.tsv")], capture_output=True, text=True)
        R["class_test_returncode"] = cp.returncode
        if cp.returncode != 0 or not cp.stdout.strip():   # F15: a failed class-level test stops the step
            open(os.path.join(out, f"class_level_test_{r}.stderr.txt"), "w").write(cp.stderr)
            sys.exit(f"class-level test of {r} failed (exit {cp.returncode}); stderr in class_level_test_{r}.stderr.txt")
        open(os.path.join(out, f"class_level_test_{r}.txt"), "w").write(cp.stdout); R["class_level_test"] = cp.stdout
    if mode == "replay":
        new = pd.read_csv(os.path.join(out, r, gs + ".score.gz"), sep="\t", index_col=0)
        old = pd.read_csv(OLD[r], sep="\t", index_col=0)
        same_cells = list(new.index) == list(old.index)
        cols = ["raw_score"] if int(nctrl) != 10000 else list(old.columns)
        R["replay"] = {"old": OLD[r], "same_cells_in_order": same_cells,
                       "max_abs_diff": {c: (float(np.max(np.abs(new[c].values - old[c].values))) if same_cells else None) for c in cols}}
    S["runs"][r] = R
json.dump(S, open(os.path.join(out, "T02_summary.json"), "w"), indent=1)
print(json.dumps({r: v.get("replay", "-") for r, v in S["runs"].items()}, indent=1))
PY
log "T02 COMPLETE"
