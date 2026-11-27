#!/usr/bin/env bash
# run_T02_short_replay.sh: short replay tests of T02_scdrs.sh outside the driver (wave-2 fixes, 2026-10-21; audit F03, F05, F15).
# The driver refuses the T02 test hooks in --run (F03), so the short replay that checks the scDRS path runs here, with the
# driver's replay environment, into downstream/replay_w2fix/<name>/ on ncnp-trx40 (never downstream/replay/T02, never a ledger
# row). Cases:
#   short_ok        DR_T02_RUNS=ASD_MHC DR_T02_NCTRL=20: input derivation (T_inputs_check.py), T00 as the source of the h5ad,
#                   compute-score, perform-downstream, class-level test with its exit code; raw_score compared with 2026-09-24
#   stale_types     DR_ALLOWED_TYPES without Pericyte: T_inputs_check.py must stop (the h5ad's allowed_type gives 20 types)
#   child_fails     DR_T02_NCTRL=notanumber: scdrs compute-score fails; T02 must exit non-zero (F15) and write no summary
# Usage on ncnp-trx40: bash run_T02_short_replay.sh   (8 threads at most; RAM unit checked by T02 itself)
set -uo pipefail
export TZ=Asia/Tokyo
HERE=$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")
ROOT=$HOME/projects/DMD-research/doublet_reanalysis_2026-10-20
OLD_TYPES=Astrocyte,Endothelial,Ependymal,Fibroblast,IN_Cck,IN_Lamp5,IN_Pvalb,IN_Sst,IN_Vip,Meningeal,Microglia,ODC,OPC,PN_L23_IT,PN_L4_IT,PN_L5_IT,PN_L6_CT,PN_L6_Htr2c,PN_L6_IT,Pericyte
W=$ROOT/downstream/replay_w2fix; mkdir -p "$W"
T=$(date +%Y%m%d_%H%M%S)
base() { env -u DR_DRIVER_RUN VARIANT=replay DR_MODE=replay DR_OUT=$ROOT/downstream/replay DR_STAGE1_DIR=$ROOT/inputs \
         DR_RUN_MANIFEST=$ROOT/inputs/L00_replay/dr_manifest.json DR_WORKERS=8 DR_THREADS=8 OMP_NUM_THREADS=1 "$@"; }
res=0
run_case() {   # run_case <name> <expect ok|fail> <env assignments...>
  local name=$1 want=$2; shift 2; local out=$W/${name}_$T; mkdir -p "$out"
  base DR_STEP_OUT="$out" "$@" bash "$HERE/../trx40/T02_scdrs.sh" > "$out.log" 2>&1; local rc=$?
  if [[ $want == ok && $rc -eq 0 && -s $out/T02_summary.json ]] || [[ $want == fail && $rc -ne 0 && ! -e $out/T02_summary.json ]]; then
    echo "PASS $name (exit $rc)"; else echo "FAIL $name (exit $rc)"; tail -5 "$out.log"; res=1; fi
}
run_case short_ok ok DR_ALLOWED_TYPES=$OLD_TYPES DR_T02_RUNS=ASD_MHC DR_T02_NCTRL=20
run_case stale_types fail DR_ALLOWED_TYPES=${OLD_TYPES%,Pericyte} DR_T02_RUNS=ASD_MHC DR_T02_NCTRL=20
run_case child_fails fail DR_ALLOWED_TYPES=$OLD_TYPES DR_T02_RUNS=ASD_MHC DR_T02_NCTRL=notanumber
~/bin/notify_telegram.sh "[DMD-research] DR replay T02 short tests (wave-2 fixes): $([[ $res == 0 ]] && echo all passed || echo FAILED) ($W)" > /dev/null 2>&1 || true
exit $res
