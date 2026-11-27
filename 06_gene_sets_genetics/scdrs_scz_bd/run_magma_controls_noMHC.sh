#!/usr/bin/env bash
# MAGMA controls for the 136-gene set with the extended MHC region excluded (author decision A-a, 2026-10-06), as
# run_magma_controls.sh otherwise: (1) background restricted to the expressed universe (which already lacks the 40 MHC-region
# genes), (2) conditional on the EXPRESSED set with the 266 MHC-region genes excluded, (3) 1,000 detection-matched random sets
# of the 136 and of the Down-113 with the MHC-region genes excluded (empirical p computed locally). Sets from
# build_magma_control_sets.py --exclude-entrez results_noMHC/mhc_entrez_266.txt --out ctrl_noMHC.
set -Eeuo pipefail
PROJ=$HOME/projects/DMD-research; HERE=$PROJ/server_analysis_2026-10-05_scdrs_scz_bd; C=$HERE/ctrl_noMHC
M=$PROJ/server_analysis_2026-06-19/B1_scDRS_MAGMA/magma/magma; MHC=$HERE/work_noMHC/ASD_mhc_entrez.txt
declare -A RAW=( [ASD]=$PROJ/server_analysis_2026-06-19/B1_scDRS_MAGMA/asd_gene.genes.raw [SCZ]=$HERE/work/SCZ_gene.genes.raw [BD]=$HERE/work/BD_gene.genes.raw )
cd "$C"; md5sum sets_observed.set sets_random_136.set sets_random_113.set expressed_entrez.txt "$MHC" > ctrl_inputs_md5.txt
for T in ASD SCZ BD; do
  echo "== $T $(date '+%T')"
  "$M" --gene-results "${RAW[$T]}" --set-annot sets_observed.set --settings gene-include="$C/expressed_entrez.txt" --out "${T}_observed_bgExpressed" > "${T}_observed_bgExpressed.log" 2>&1
  "$M" --gene-results "${RAW[$T]}" --set-annot sets_observed.set --model condition=EXPRESSED --settings gene-exclude="$MHC" --out "${T}_observed_condExpressed" > "${T}_observed_condExpressed.log" 2>&1
  "$M" --gene-results "${RAW[$T]}" --set-annot sets_random_136.set --settings gene-exclude="$MHC" --out "${T}_random_136" > "${T}_random_136.log" 2>&1
  "$M" --gene-results "${RAW[$T]}" --set-annot sets_random_113.set --settings gene-exclude="$MHC" --out "${T}_random_113" > "${T}_random_113.log" 2>&1
  for f in "${T}"_observed_bgExpressed "${T}"_observed_condExpressed; do echo "--- $f"; grep -E "^(# TOTAL|DP140|EXPRESSED)" "$f.gsa.out"; done
  echo "random 136 sets tested: $(grep -c '^R136_' ${T}_random_136.gsa.out)  random 113: $(grep -c '^R113_' ${T}_random_113.gsa.out)"
done
echo "ALL CONTROLS DONE $(date -Is)"
