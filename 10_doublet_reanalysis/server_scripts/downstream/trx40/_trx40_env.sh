# _trx40_env.sh: shared checks of the ncnp-trx40 steps T00-T03 (stage 2 wave 2, 2026-10-21). Sourced, not run.
# RERUN_PLAN.md 1 and 5-2: before any job on ncnp-trx40 the retirement of the known bad RAM pages must be in effect.
#
# RAM rule (audit wave-2 review F09, 2026-10-21; RERUN_PLAN.md 1): the 40 bad 4-KiB pages are retired when
# /proc/meminfo HardwareCorrupted >= 160 kB, and ram-offline.service (oneshot, RemainAfterExit) re-applies the retirement at
# boot. Every check requires all three: HardwareCorrupted >= 160 kB, the unit enabled (it runs at the next boot) and the unit
# active (the plan's literal rule; the unit was started on 2026-10-21 12:26). The former opt-in TRX40_RAM_STRICT=1 is now the
# only mode; the variable is no longer read.
trx40_ram_check() {
  local hc st en
  hc=$(awk '/HardwareCorrupted/{print $2}' /proc/meminfo); st=$(systemctl is-active ram-offline.service 2>/dev/null || true)
  en=$(systemctl is-enabled ram-offline.service 2>/dev/null || true)
  echo "ram check: HardwareCorrupted=${hc:-?} kB, ram-offline.service is-active=$st is-enabled=$en, boot $(uptime -s)"
  [[ ${hc:-0} -ge 160 ]] || { echo "STOP: bad RAM pages not retired (HardwareCorrupted ${hc:-0} kB < 160): run ram-offline.service first" >&2; return 1; }
  [[ $en == enabled ]] || { echo "STOP: ram-offline.service is not enabled" >&2; return 1; }
  [[ $st == active ]] || { echo "STOP: ram-offline.service is $st, not active (RERUN_PLAN.md 1; start it before any job)" >&2; return 1; }
  return 0
}
# the scDRS environment of 2026-09-24/10-05 (scdrs 1.0.2, numpy 1.26.4; user site off, since ~/.local holds numpy 2)
trx40_scdrs_env() {
  # shellcheck disable=SC1090
  source ~/miniforge3/etc/profile.d/conda.sh && conda activate scdrs
  export PYTHONNOUSERSITE=1
  python -c "import numpy,sys; sys.exit(numpy.__version__.startswith('2.'))" || { echo "numpy 2.x on the path" >&2; return 1; }
}
# inputs relayed from ncnp-linux (rerun/relay/T00s_relay_via_mac.sh) live in $DR_STAGE1_DIR (= $DR_ROOT/inputs on trx40):
#   L00_<variant>/dr_manifest.json, L12_<variant>/ (parts, outputs.sha256), L02_<variant>/, L03_<variant>/, L02w_<variant>/,
#   RELAY_<variant>.json (what was relayed, with the md5 on ncnp-linux)
trx40_inputs() { echo "${DR_STAGE1_DIR:?}"; }
trx40_run_manifest() {   # the L00 manifest of the variant: the driver's DR_RUN_MANIFEST when present, else the relayed copy
  if [[ -n ${DR_RUN_MANIFEST:-} && -r $DR_RUN_MANIFEST ]]; then echo "$DR_RUN_MANIFEST"; else echo "$(trx40_inputs)/L00_${VARIANT:?}/dr_manifest.json"; fi
}
trx40_check_dir_sha() {   # trx40_check_dir_sha <dir>: the relayed folder against its outputs.sha256 (written on ncnp-linux)
  [[ -r $1/outputs.sha256 ]] || { echo "STOP: $1/outputs.sha256 missing (not relayed?)" >&2; return 1; }
  ( cd "$1" && sha256sum -c --quiet outputs.sha256 ) || { echo "STOP: $1 fails its outputs.sha256" >&2; return 1; }
}
# Derivation of the relayed inputs of a T step (audit wave-2 review F05, 2026-10-21): T_inputs_check.py checks the relay record,
# the relayed steps.tsv rows of the L steps, the L00 manifest against the approved 06 manifest and gate (main) or the frozen old
# object (replay), every relayed file against the relay record and its outputs.sha256, and writes the hashes of every file
# the step consumes to <DR_STEP_OUT>/<step>_inputs.json. trx40_check_inputs <step> <L steps, comma-separated> [extra args]
trx40_check_inputs() {
  local st=$1 steps=$2; shift 2
  python3 "$(dirname "${BASH_SOURCE[0]}")/T_inputs_check.py" --step "$st" --variant "${VARIANT:?}" --mode "${DR_MODE:?}" \
    --inputs "$(trx40_inputs)" --steps "$steps" --out "${DR_STEP_OUT:?}/${st}_inputs.json" "$@"
}
# the step scripts refuse their test hooks when the driver runs them with --run (DR_DRIVER_RUN=1; F03)
trx40_no_hooks_in_driver_run() {
  local h; [[ ${DR_DRIVER_RUN:-0} == 1 ]] || return 0
  for h in "$@"; do [[ -z ${!h:-} ]] || { echo "STOP: $h is a test hook; refused in a driver run (--run)" >&2; return 1; }; done
}
