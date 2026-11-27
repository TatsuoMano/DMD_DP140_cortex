#!/usr/bin/env bash
# T03: MAGMA gene-set tests of the re-derived signature and its controls (RERUN_PLAN.md 5-2 T03). Stage 2 wave 2, 2026-10-21.
# Retargeted from the MAGMA parts of run_scdrs_magma_mgi.sh (2026-09-24), run_scdrs_noMHC.sh (2026-10-05),
# run_magma_controls_noMHC.sh (2026-10-06) and run_scdrs_scz_eur.sh (2026-10-06) on ncnp-trx40. The GWAS gene analyses
# (genes.raw of ASD, SCZ, BD, SCZ European) and the MHC list are reused unchanged (md5 pinned); only the sets change.
# Sets: T03_build_sets.py from the variant's L02 cell-wise table, L03 DESeq2 table and L02w signature, relayed from ncnp-linux
# to $DR_STAGE1_DIR/{L02,L03,L02w}_<variant>/ (checked against their outputs.sha256). Orthology map: the MGI strict map of
# 2026-09-24 (server_analysis_2026-09-24_scdrs_mgi/inputs/orthology_map.tsv; the same md5 as the local
# 2026-09-24_mgi_strict_orthology/results/orthology_map.tsv that build_magma_control_sets.py read).
# Tests per trait T in ASD, SCZ, BD, SCZEUR (MAGMA v1.10, the static binary of 2026-06-12):
#   default background:      sig_mgi.set and sig_dirs_mgi.set, with and without gene-exclude=MHC (ASD with MHC = the 2026-09-24
#                            asd_136set_mgi / asd_136dirs_mgi; without MHC = results_noMHC and results_scz_eur)
#   controls (MHC excluded): sets_observed.set with gene-include=expressed_entrez.txt (bgExpressed), with --model
#                            condition=EXPRESSED (condExpressed), and the random sets (sets_random_all.set, sets_random_down.set)
#   controls WITH the MHC region (audit wave-2 review F07, 2026-10-21; ASD, SCZ and BD, as run_magma_controls.sh of 2026-10-05
#                            wrote ctrl/): T03_build_sets.py --exclude-entrez none --controls-only -> sets_MHC/ (same universe,
#                            bins, seed 20261005 and draw order, nothing excluded); sets_observed.set with
#                            gene-include=sets_MHC/expressed_entrez.txt (bgExpressed_MHC), --model condition=EXPRESSED
#                            (condExpressed_MHC), random sets without gene-exclude (random_all_MHC, random_down_MHC); M13c reads them
# The empirical p (analysis_magma_controls_empirical.py) is computed locally in M13 from these outputs.
# Wave-2 fixes (2026-10-21): DR_T03_TRAITS and DR_T03_DRYRUN are refused in a driver run and the dry run writes nothing (F03);
# T_inputs_check.py checks the relayed L00, L02, L02w and L03 (relay record, the ok rows of the relayed steps.tsv with the
# object md5 of the L00 manifest, the 06 manifest and gate or the frozen old object) and writes T03_inputs.json (F05).
# Threads: MAGMA set tests are single-threaded; up to DR_WORKERS run at a time (the whole step takes minutes).
# Outputs (DR_STEP_OUT): sets/ (T03_build_sets.py), magma/<T>_<test>.gsa.out and logs, T03_summary.json.
set -Eeuo pipefail
export TZ=Asia/Tokyo
HERE=$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")
source "$HERE/_trx40_env.sh"
: "${DR_STEP_OUT:?run through run_downstream.sh}" "${VARIANT:?}" "${DR_MODE:?}"
P=$HOME/projects/DMD-research; B1=$P/server_analysis_2026-06-19/B1_scDRS_MAGMA; SB=$P/server_analysis_2026-10-05_scdrs_scz_bd
MGI=$P/server_analysis_2026-09-24_scdrs_mgi
MAGMA=$B1/magma/magma; MAGMA_MD5=cd606493fbdce8c6c9e7374725b7d72d
LOC=$B1/magma/NCBI37.3.gene.loc; LOC_MD5=7f6ffd6abb0b02c94a629e74c036d5f6
MAP=$MGI/inputs/orthology_map.tsv; MAP_MD5=5519cbb6bdd9dd6fb9a76b6e238feb0a
MHC=$SB/work_noMHC/ASD_mhc_entrez.txt; MHC_MD5=be0f81502316b5b9ef8bcdeecb18a175
declare -A RAW=( [ASD]=$B1/asd_gene.genes.raw:6bb0418a946f4e74328183e3e7c81d3c [SCZ]=$SB/work/SCZ_gene.genes.raw:bbbbe1e0ddca22e4dc198c92dc4d26da
                 [BD]=$SB/work/BD_gene.genes.raw:f4bf7233b4d1311631073565dcb4f864 [SCZEUR]=$SB/results_scz_eur/SCZEUR_gene.genes.raw:b5ffa3c0aad073013a9b1e6548c3622e )
TRAITS=${DR_T03_TRAITS:-ASD,SCZ,BD,SCZEUR}
case "$DR_MODE" in main|replay) ;; *) echo "T03 runs for main and replay only" >&2; exit 64 ;; esac
[[ -z ${DR_T03_TRAITS:-} || $DR_MODE == replay ]] || { echo "DR_T03_TRAITS is replay-only" >&2; exit 64; }
trx40_no_hooks_in_driver_run DR_T03_TRAITS DR_T03_DRYRUN || exit 64   # F03
OUT=$DR_STEP_OUT; IN=$(trx40_inputs)
[[ -e $OUT/T03_summary.json ]] && { echo "$OUT already holds a T03 run" >&2; exit 65; }
log() { echo "$(date '+%F %T') | T03 | $*"; }
trx40_ram_check
for f in "$MAGMA:$MAGMA_MD5" "$LOC:$LOC_MD5" "$MAP:$MAP_MD5" "$MHC:$MHC_MD5"; do
  [[ $(md5sum "${f%%:*}" | cut -d' ' -f1) == "${f##*:}" ]] || { echo "STOP: ${f%%:*} changed" >&2; exit 66; }
done
IFS=, read -r -a TL <<< "$TRAITS"
for t in "${TL[@]}"; do r=${RAW[$t]}; [[ $(md5sum "${r%%:*}" | cut -d' ' -f1) == "${r##*:}" ]] || { echo "STOP: ${r%%:*} changed" >&2; exit 66; }; done
for d in L02 L03 L02w; do trx40_check_dir_sha "$IN/${d}_$VARIANT"; done
python3 - "$IN/L02w_$VARIANT/signature_summary.json" "$IN/L02_$VARIANT/cw_full_mdx23_vs_mdx52.csv" "$IN/L02w_$VARIANT/F3_dr_DP140_effect.csv" "$VARIANT" "$DR_MODE" <<'PY'
import hashlib, json, sys
s, cw, sig, var, mode = sys.argv[1:]; S = json.load(open(s)); md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
bad = [m for m, ok in [("signature_summary variant/mode", (S.get("variant"), S.get("mode")) == (var, mode)),
                       ("signature md5", S["signature_md5"] == md5(sig)), ("signature source = relayed L02 table", S["source_md5"] == md5(cw))] if not ok]
print("STOP: " + "; ".join(bad) if bad else "signature inputs ok"); sys.exit(1 if bad else 0)
PY
if [[ ${DR_T03_DRYRUN:-0} == 1 ]]; then { log "dry run: inputs ok; would build the sets and run $(( ${#TL[@]} * 8 + 12 )) MAGMA tests (minutes); nothing written"; exit 0; }; fi
mkdir -p "$OUT/magma"
consumed=("$MAGMA" "$LOC" "$MAP" "$MHC"); for t in "${TL[@]}"; do consumed+=("${RAW[$t]%%:*}"); done
trx40_check_inputs T03 L00,L02,L02w,L03 --consumed "${consumed[@]}" || { echo "STOP: T03 inputs do not derive from the approved inputs (see above)" >&2; exit 66; }   # F05
trx40_scdrs_env
OMP_NUM_THREADS=1 python "$HERE/T03_build_sets.py" --cw "$IN/L02_$VARIANT/cw_full_mdx23_vs_mdx52.csv" \
  --pb "$IN/L03_$VARIANT/01_DESeq2_PB_mdx23_vs_mdx52.csv" --signature "$IN/L02w_$VARIANT/F3_dr_DP140_effect.csv" \
  --summary "$IN/L02w_$VARIANT/signature_summary.json" --map "$MAP" --gene-loc "$LOC" --exclude-entrez "$MHC" --mode "$DR_MODE" --out "$OUT/sets"
OMP_NUM_THREADS=1 python "$HERE/T03_build_sets.py" --cw "$IN/L02_$VARIANT/cw_full_mdx23_vs_mdx52.csv" \
  --pb "$IN/L03_$VARIANT/01_DESeq2_PB_mdx23_vs_mdx52.csv" --signature "$IN/L02w_$VARIANT/F3_dr_DP140_effect.csv" \
  --summary "$IN/L02w_$VARIANT/signature_summary.json" --map "$MAP" --gene-loc "$LOC" --exclude-entrez none --controls-only \
  --mode "$DR_MODE" --out "$OUT/sets_MHC"   # F07: the controls WITH the MHC region (ctrl/ of 2026-10-05)
S=$OUT/sets; SM=$OUT/sets_MHC; M=$OUT/magma; MHC_TRAITS=()
JOBS=$OUT/magma_jobs.txt; : > "$JOBS"
for t in "${TL[@]}"; do
  raw=${RAW[$t]%%:*}
  echo "$t sig_default --gene-results $raw --set-annot $S/sig_mgi.set --out $M/${t}_sig" >> "$JOBS"
  echo "$t dirs_default --gene-results $raw --set-annot $S/sig_dirs_mgi.set --out $M/${t}_dirs" >> "$JOBS"
  echo "$t sig_noMHC --gene-results $raw --set-annot $S/sig_mgi.set --settings gene-exclude=$MHC --out $M/${t}_sig_noMHC" >> "$JOBS"
  echo "$t dirs_noMHC --gene-results $raw --set-annot $S/sig_dirs_mgi.set --settings gene-exclude=$MHC --out $M/${t}_dirs_noMHC" >> "$JOBS"
  echo "$t bgExpressed --gene-results $raw --set-annot $S/sets_observed.set --settings gene-include=$S/expressed_entrez.txt --out $M/${t}_observed_bgExpressed" >> "$JOBS"
  echo "$t condExpressed --gene-results $raw --set-annot $S/sets_observed.set --model condition=EXPRESSED --settings gene-exclude=$MHC --out $M/${t}_observed_condExpressed" >> "$JOBS"
  if [[ -s $S/sets_random_all.set ]]; then echo "$t random_all --gene-results $raw --set-annot $S/sets_random_all.set --settings gene-exclude=$MHC --out $M/${t}_random_all" >> "$JOBS"; fi
  if [[ -s $S/sets_random_down.set ]]; then echo "$t random_down --gene-results $raw --set-annot $S/sets_random_down.set --settings gene-exclude=$MHC --out $M/${t}_random_down" >> "$JOBS"; fi
  case "$t" in ASD|SCZ|BD) ;; *) continue ;; esac   # F07: controls WITH the MHC region, as run_magma_controls.sh (ASD, SCZ, BD)
  MHC_TRAITS+=("$t")
  echo "$t bgExpressed_MHC --gene-results $raw --set-annot $SM/sets_observed.set --settings gene-include=$SM/expressed_entrez.txt --out $M/${t}_observed_bgExpressed_MHC" >> "$JOBS"
  echo "$t condExpressed_MHC --gene-results $raw --set-annot $SM/sets_observed.set --model condition=EXPRESSED --out $M/${t}_observed_condExpressed_MHC" >> "$JOBS"
  if [[ -s $SM/sets_random_all.set ]]; then echo "$t random_all_MHC --gene-results $raw --set-annot $SM/sets_random_all.set --out $M/${t}_random_all_MHC" >> "$JOBS"; fi
  if [[ -s $SM/sets_random_down.set ]]; then echo "$t random_down_MHC --gene-results $raw --set-annot $SM/sets_random_down.set --out $M/${t}_random_down_MHC" >> "$JOBS"; fi
done
log "$(wc -l < "$JOBS") MAGMA tests, ${DR_WORKERS:-8} at a time"
export MAGMA
xargs -P "${DR_WORKERS:-8}" -L 1 bash -c 'n=$1; shift 2; o=${@: -1}; "$MAGMA" "$@" > "$o.stdout.log" 2>&1 || { echo "MAGMA $n failed" >&2; exit 255; }' _ < "$JOBS"
for o in $(awk '{print $NF}' "$JOBS"); do [[ -s $o.gsa.out ]] || { echo "STOP: $o.gsa.out missing" >&2; exit 67; }; done
python3 - "$OUT" "$VARIANT" "$DR_MODE" "$TRAITS" "$(IFS=,; echo "${MHC_TRAITS[*]}")" <<'PY'
import glob, json, os, sys
out, var, mode, traits, mhc_traits = sys.argv[1:]
res = {}
for f in sorted(glob.glob(os.path.join(out, "magma", "*.gsa.out"))):
    rows = [l.split() for l in open(f) if not l.startswith("#")]
    h = rows[0]; res[os.path.basename(f)[:-8]] = [dict(zip(h, r)) for r in rows[1:] if not r[h.index("VARIABLE")].startswith("R")]
json.dump({"step": "T03", "variant": var, "mode": mode, "traits": traits.split(","), "observed": res,
           "controls_with_MHC_traits": [t for t in mhc_traits.split(",") if t],
           "sets": json.load(open(os.path.join(out, "sets", "control_build_summary.json"))),
           "sets_MHC": json.load(open(os.path.join(out, "sets_MHC", "control_build_summary.json")))}, open(os.path.join(out, "T03_summary.json"), "w"), indent=1)
PY
log "T03 COMPLETE"
