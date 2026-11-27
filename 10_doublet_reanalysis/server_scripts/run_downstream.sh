#!/usr/bin/env bash
# run_downstream.sh: driver skeleton for the downstream rerun of the mouse sci-RNA-seq3 analyses on the corrected singlet object
# (doublet reanalysis, 2026-10-20). Plan: Analysis/2026-10-20_doublet_reanalysis/RERUN_PLAN.md (step IDs match).
# Revised after the audit script review (F13-F18, F20; changelog review record fixes_2026-10-20), and for the mixed design of
# PREREGISTRATION.md addendum 2 (B5-B7; 2026-10-20): rule 3-2 failed for six cell types, 06_design_A_labels.R relabelled them
# from the frozen stage-1 re-clustering (design A) and kept the 14 others (design B). The gate now reads the 06 manifest.
#
# Status: SKELETON (stage 0). Not run. The per-step scripts it calls are prepared in stage 2 prep as retargeted copies of the
# code-release scripts (RERUN_PLAN.md section 3); a step whose script is missing stops with exit 2, names the file and
# sends the error at once.
# Stage 2 wave 1 (2026-10-21, server core): scripts of L00, L01, L02 (cellwise/_common.R + sv1), L02w, L06, L07 written under
# downstream/ (new scripts source downstream/_dr_env.R); L03 and L04 call the stage-0 05 scripts. Added: DR_RUN_MANIFEST
# (the variant's L00/dr_manifest.json, read by every later step for its expected counts), DR_STAGE1_DIR, and a check of
# $FROZEN/SHA256SUMS (P1) in --run and --gate-check for every variant. Only the replay variant has been run.
# Stage 2 wave 2 (2026-10-21, DE extras; review record stage2_wave2_de_extras): scripts of L05a-L05d (cellwise/sv2-sv5,
# with cellwise/_w2_extras.R), L08 (pb_top12_per_mouse.R), L09 (analysis_pt_ct_markers.R, pn_extra_genes.R) written under
# downstream/; new steps L05a_old136-L05d_old136 (the same sv2-sv5 with DR_SET_FILE = DR_CANON_OLD set by the *_old136.R
# wrappers: the frozen old 136 scored on the variant, own output folders) and L04old8 (the old 8-animal edgeR + NEBULA
# design with the old fixed 20-nucleus NEBULA filter, separate script, output and manifest; addendum 1 A6 D-h, RERUN_PLAN
# 11-4; L04 and its 12-animal asserts are unchanged). All replayed on the frozen old object before this patch.
# Stage 2 wave 2 (2026-10-21, review record stage2_wave2_cellchat_aucell): L10 scripts in downstream/cellchat/
# (cellchat_one_genotype.R per genotype, cellchat_merge_export.R, S11_cellchat_LR_dotplot.R) and L11 scripts in
# downstream/scenic/ (L11_scenic_aucell.sh, F6_limma_dp140.R) written and replayed on the frozen old object outside this
# driver (downstream/wave2/run_replay_w2_cellchat_aucell.sh, same environment as --variant replay). L10 stays in the full
# tier only (integration decision, review record stage2_wave2_integration: the replay tier stays short; the L10 replay of
# 2026-10-21, byte-identical to the 2026-09-07 CellChat tables, is registered into downstream/replay/L10 by
# downstream/wave2/register_replay_step.sh instead of being recomputed).
# Stage 2 wave 2 (2026-10-21, review record stage2_wave2_export_trx40): L12, L13, L15, L14 (background/) and the
# ncnp-trx40 steps T00-T03 (downstream/trx40/) written; L14 lists its .sh only (it calls the two R scripts itself); T00 and
# T01 read the L12 parts and the PN subset relayed through the Mac (object "-"); --sync on ncnp-trx40 is replaced by the
# Mac relay rerun/relay/T00s_relay_via_mac.sh (ncnp-trx40 cannot reach ncnp-linux); --run and --gate-check on ncnp-trx40
# check the RAM page retirement (downstream/trx40/_trx40_env.sh trx40_ram_check).
# Stage 2 wave 2 integration (2026-10-21, review record stage2_wave2_integration): the three patches merged; replay only:
# L15 reads the old afterQC object (REPLAY_OBJ_L15, md5 pinned), as 040 did, so that its replay reproduces the 2025-10-15
# cluster marker table; L15 passes the LogNormalize fold-change mean explicitly (fix of 2026-10-21, cellwise/_common.R).
# Wave-2 fixes (2026-10-21, review record stage2_wave2_review F01-F18; changelog review record stage2_wave2_fixes):
# sensitivity variants are refused any step outside the core (F01); --run refuses every test, dry-run, shortcut and path
# override variable and exports DR_DRIVER_RUN=1 (F03); a step gets outputs.sha256 and an ok row only when its required
# outputs (REQUIRED_TABLE) exist and its scope check passes (F03); NOTIFY_QUEUE is set per host before _notify.sh is sourced
# (F06); the ncnp-trx40 RAM check requires ram-offline.service active (F09). T outputs stay on ncnp-trx40 and are fetched
# from there by M00 (F12: the official path; nothing copies them to ncnp-linux). One driver at a time per host (F16).
# Stage 3, decision D3 (2026-10-22, review record stage3_velmeshev): new ncnp-trx40 step T04 rescores the Velmeshev 2019
# L5/6 nuclei with the L06 gene sets of the variant (new sets, and the frozen old sets with the suffix _old) by part 3 of
# extract_panel_data.R (downstream/trx40/T04_velmeshev_modules.R); it reads the relayed L00 and L06 folders (the Mac relay
# now carries L06) and its scope check requires that the old sets reproduce the 2026-09-04 table byte for byte.
# Stage 3 (2026-10-22, review record stage3_aucell_seeds): new record step L11s (full tier, main): the AUCell seed sweep of
# addendum 5 (ten seeds 20261020-20261029, wave2/L11_seed_sweep_limma.R for the limma) repeated on the L11 loom of the
# variant (downstream/scenic/L11s_seed_sweep.sh, read only on L11); its scope check requires that seed 20261020 reproduces L11.
#
# Usage (on the host the steps belong to):
#   bash run_downstream.sh --list                                   # print the step table and stop
#   bash run_downstream.sh --variant main --steps all               # dry run (default): print what would run
#   bash run_downstream.sh --variant main --steps L02,L02w --run    # execute the named steps
#   bash run_downstream.sh --variant r05 --steps core --run         # sensitivity variants (r05, r15, noreinst) run the core tier only
#                                                                   # (addendum 1 A6 D-e, addendum 2 B6)
#   bash run_downstream.sh --variant replay --steps replay --run    # retargeted scripts on the OLD object: must reproduce old outputs
#   bash run_downstream.sh --variant main --steps L03 --gate-check  # every check of --run, then stop: no lock, no output, no step
#   bash run_downstream.sh --variant main --sync [--run]            # ncnp-trx40 only: copy the inputs from ncnp-linux (no computation)
#
# Rules enforced here (RERUN_PLAN.md section 1, audit review, addendum 2 B7):
#   - gate (F20, B7): a --run of any variant but replay needs $DESIGN_DIR/06_manifest.json (written by 06_design_A_labels.R)
#     and the hand-written gate $DESIGN_DIR/GATE_DESIGN_A6_APPROVED holding the line manifest_md5=<md5 of that manifest>,
#     placed by the author after reading the 06 results (06 never writes it). The run stops when the gate is missing, when
#     its md5 differs from the current 06 manifest, when the 06 manifest is a smoke run or incomplete, when the 04 manifest
#     it names has another md5 than recorded, or when a design-A type carries design_B_ok true (the 04 verdict is never
#     flipped). The old gate GATE_DESIGN_B_PASSED and 04_manifest.json are no longer read for the gate.
#     The object of each variant comes from the 06 manifest: main = objects.main (06 designA_analysis: analysis_eligible
#     nuclei of the scDblFinder singlets, design A for six types), noreinst = scDbl_no793, r05 = DF05, r15 = DF15 (stage-1
#     objects with their own stage-1 labels and nucleus sets, B6); DR_OBJ_ALL = objects_all.<variant> (main: the 06
#     designA_all object of all 73,336 nuclei). The step table names the object each step reads (B5, audit AR02): all
#     (L00 with both, L01, L13, L14; NA in cell_type allowed), analysis (per-type analyses, 05 PN_L6_Htr2c, L15 by
#     display_cluster; NA forbidden), or - (reads other steps' outputs). DR_OBJ is set per step to that object; the md5
#     of every object the selected steps read is checked against the 06 manifest before any lock or output. The former
#     variant scdbl (stage-1 scDbl object with the old labels of the six failed types) is retired.
#   - the old objects and every existing output are read only; outputs go under $DR_ROOT/downstream/<variant>/<step>/ only,
#     and DR_ROOT must lie under the fixed root of the host (realpath -m)
#   - a step directory that already holds files is never overwritten (REDO=1 moves it to _superseded/<step>_<time>)
#   - locks (F18): a --run takes a non-waiting flock per variant and step before preparing or moving any output and holds it
#     to the end; steps.tsv is appended under its own lock; the notification queue has its own lock (_notify.sh)
#   - threads (F14): 1-8 per job on every host (MAX_THREADS defaults to 8 and is validated). A step marked w (worker
#     parallelism: NEBULA ncore, fgsea nproc, CellChat, AUCell workers, ...) runs its workers with 1 BLAS/OpenMP thread each;
#     a step marked b is one process and gets the step's threads as BLAS threads. So workers x BLAS threads <= 8.
#   - Telegram (F16), through _notify.sh: start and end of every step, progress every 30 min inside every step (no LONG
#     flag), held 23:00-06:00 JST and sent at 06:00 by an independent sender, errors at once. NOTIFY_CMD overrides the notifier.
#   - errors (F15): set -Eeuo pipefail; one handler for ERR, die, TERM and INT keeps the original exit code, sends the error,
#     and stops the progress watchdog with its sleep child.
#   - dry runs (F17) send nothing, start no sender, take no lock, create nothing and never read or modify the real queue.
#   - nothing under /tmp
# Modes (audit C06-01): dry run (default), --run, --gate-check, --sync. --gate-check runs every check of --run (paths, gate,
# strict manifest, objects and the smoke flag stored inside each RDS, cell types), lists every failure, sends nothing, takes
# no lock, creates nothing and never reaches the step loop, so it cannot start an analysis script. Test-only hooks
# (DR_TEST_STEP_TYPES, NOTIFY_CLOCK_FILE) are honoured only in --gate-check and dry runs; --run refuses to start while any
# is set. The former DR_TEST_FAIL_STEP hook is removed. In --run and --gate-check, the root, DESIGN_DIR, the 06 manifest,
# the gate, the 04 manifest and every RDS a selected step reads are refused when their normalized path lies under
# smoke_test/ (or holds a smoke_test component); the 06 manifest is parsed once and must have smoke = JSON false, an empty
# smoke_reasons, complete = true and an addendum2_commit (7-40 hex); each RDS must carry smoke = FALSE in its own @misc
# record (06: design_A_06, with the same addendum2_commit; stage 1: doublet_reanalysis). Do not rely on test clean-up.
# Cell-type check (audit R02, addendum 2 B7): every step lists the cell types it uses. A --run is allowed per step from the
# per-type status of the 06 manifest, not from the global 3-2 verdict: each named type must be in the variant's
# allowed_cell_types (main: the usable types; noreinst, r05, r15: PN_L6_Htr2c only, independent of the six-type status,
# addendum 2 B5/B6); a pending or unevaluated type, or a
# named type with an animal at zero eligible nuclei, stops the run. A step marked "all" takes only the allowed types,
# exported as DR_ALLOWED_TYPES, and prints the excluded ones (DR_EXCLUDED_TYPES); types with an animal at zero nuclei are
# exported as DR_TYPES_ZERO_ANIMAL so that animal-level step scripts stop for them instead of dropping animals (B5).
# DR_ALLOWED_TYPES is a permission list for per-type aggregation and tests only (audit C06-02). It is never a load-time
# filter: a step that reads the all-nuclei object (DR_OBJ_ROLE = all or both: L00 full side, L01 per-nucleus metadata and
# global UMAP, L13 annotations onto all of S, L14 whitelist) keeps every nucleus of S, NA in cell_type included.
# Modes of the inputs (DR_MODE, audit C06-04): main (06 objects, usable types), sensitivity (r05, r15, noreinst: the
# variant's own stage-1 object and labels, PN_L6_Htr2c only), replay (the frozen old object, old labels, the old 20 types
# passed explicitly as DR_ALLOWED_TYPES).
# Test-only hook (--gate-check and dry runs only): DR_TEST_STEP_TYPES="<ID>=<types>" replaces the cell types of one step.
set -Eeuo pipefail
export TZ=Asia/Tokyo
SELF_DIR=$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")

# ------------------------------------------------------------------ configuration
HOST_SHORT=$(hostname -s 2>/dev/null || hostname)
case "${HOST_SHORT,,}" in   # lower case (integration 2026-10-21): the host name is the trx40 server
  *trx40*) HOST_ROLE=trx40 ;;
  *)       HOST_ROLE=linux ;;
esac
if [[ $HOST_ROLE == linux ]]; then
  PROJ=${DMD_SCI3_ROOT}
  FIXED_ROOT=$(realpath -m "$PROJ/doublet_reanalysis_2026-10-20")
  DR_ROOT=${DR_ROOT:-$FIXED_ROOT}
  DEF_SCRIPTS=$PROJ/scripts/doublet_reanalysis_2026-10-20
  OLD_OBJ=$PROJ/R_output/seurat_object_withCelltype.rds
  DEF_STAGE1_DIR=$DR_ROOT/stage1                  # written by the stage-1 scripts (RERUN_PLAN.md section 2), read only
  DEF_DESIGN_DIR=$DR_ROOT/stage1b_designA         # written by 06_design_A_labels.R (addendum 2)
else
  PROJ=$HOME/projects/DMD-research
  FIXED_ROOT=$(realpath -m "$PROJ/doublet_reanalysis_2026-10-20")
  DR_ROOT=${DR_ROOT:-$FIXED_ROOT}
  DEF_SCRIPTS=$DR_ROOT/scripts
  OLD_OBJ=${SERVER_MNT}/NAS/tmp/R_output/seurat_object_withCelltype.rds
  DEF_STAGE1_DIR=$DR_ROOT/inputs                  # relayed copy of the 06 and 04 manifests, gate and the L step folders (T00s)
  DEF_DESIGN_DIR=$DR_ROOT/inputs
fi
SCRIPTS=${SCRIPTS:-$DEF_SCRIPTS}
STAGE1_DIR=${STAGE1_DIR:-$DEF_STAGE1_DIR}
DESIGN_DIR=${DESIGN_DIR:-$DEF_DESIGN_DIR}
# notification queue of this host, passed to _notify.sh explicitly (review of 2026-10-21): the helper's own
# host detection is only a fallback for the 05 scripts that call it as a command
NOTIFY_QUEUE=${NOTIFY_QUEUE:-$FIXED_ROOT/logs/notify_queue.txt}
export NOTIFY_QUEUE
MAX_THREADS=${MAX_THREADS:-8}
DEF_FROZEN=$DR_ROOT/inputs_frozen
FROZEN=${FROZEN:-$DEF_FROZEN}                     # copies of old reference inputs (old 136, gene sets, labels, regulons), sha256-listed
DRY_RUN=1
MODE=dry                                          # dry | run | gatecheck | sync
VARIANT=main
OLD_OBJ_MD5=38dfa88e2069746d178433025d5785f3      # frozen 83,364-nucleus object (_common.R OBJ_OLD_MD5)
OLD_TYPES=Astrocyte,Endothelial,Ependymal,Fibroblast,IN_Cck,IN_Lamp5,IN_Pvalb,IN_Sst,IN_Vip,Meningeal,Microglia,ODC,OPC,PN_L23_IT,PN_L4_IT,PN_L5_IT,PN_L6_CT,PN_L6_Htr2c,PN_L6_IT,Pericyte
# replay only (integration 2026-10-21): L15 reads the old afterQC object, the object 040_marker_identification.R ran on for
# the 2025-10-15 cluster marker table (read only, md5 pinned; checked by the replay gate like the frozen object)
REPLAY_OBJ_L15=${PROJ}/R_output/seurat_object_afterQC.rds
REPLAY_OBJ_L15_MD5=41ac8d9155813c6ed05be8d7f9369df7
SYNC_FROM=${SYNC_FROM:-ncnp-linux:${DMD_SCI3_ROOT}/doublet_reanalysis_2026-10-20}   # source of --sync
STEPS_ARG=""
REDO=${REDO:-0}

# step table: id|host|tiers|threads|long(0/1, info only)|mode (w = worker parallel, b = one process)|cell types the step uses
# (PN_L6_Htr2c, all = every allowed cell type, - = none; audit R02)|object the step reads (addendum 2 B5, audit AR02:
# analysis = the analysis_eligible object, NA in cell_type forbidden; all = the all-nuclei object, NA allowed; both;
# - = none, reads other steps' outputs)|description|script(s) relative to $SCRIPTS
STEP_TABLE=$(cat <<'EOF'
L00|linux|core,replay,full|1|0|b|all|both|preflight: all of S on the full side (no type filter), correspondence with the analysis object, NA/eligible consistency, 14-type barcode sets; replay branch for the old object; dr_manifest.json|downstream/L00_preflight.R
L01|linux|core,replay,full|1|0|b|all|all|per-nucleus metadata and global UMAP of all of S (no type filter); separate per-type counts over eligible nuclei and allowed types (S9, SD4, SD5 inputs)|downstream/L01_export_metadata.R
L02|linux|core,replay,full|2|0|w|PN_L6_Htr2c|analysis|cell-wise Wilcoxon, PN_L6_Htr2c, 3 contrasts, all genes (sv1)|downstream/cellwise/sv1_cw_full_3contrasts.R
L02w|linux|core,replay,full|1|0|b|PN_L6_Htr2c|-|write the re-derived signature in the canonical 136 format (same definition)|downstream/L02w_write_signature.R
L03|linux|core,replay,full|1|0|b|PN_L6_Htr2c|analysis|per-animal pseudo-bulk DESeq2, 12 animals, 3 groups (pipeline.R step 1 only)|05_pseudobulk_deseq2_12animals.R
L04|linux|full|8|0|w|PN_L6_Htr2c|analysis|edgeR QLF and genome-wide NEBULA, 12 animals, 3 groups, mdx23 vs mdx52; fgsea on the edgeR ranking|05_pseudobulk_edger_nebula_12animals.R
L04old8|linux|replay,full|8|0|w|PN_L6_Htr2c|analysis|tracking only (A6 D-h, 11-4): the old 8-animal edgeR QLF and NEBULA design (mdx23 vs mdx52, fixed 20-nucleus filter) on counts and on the data slot as the 2026-09-01 run did; own manifest|downstream/L04old8_edger_nebula_8animals.R
L05a|linux|replay,full|2|0|w|PN_L6_Htr2c|analysis|cell-wise leave-one-animal-out (sv2)|downstream/cellwise/sv2_cw_loo_by_mouse.R
L05b|linux|replay,full|8|0|w|PN_L6_Htr2c|analysis|mixed models of the signature genes (sv3, lme4 + NEBULA)|downstream/cellwise/sv3_cw136_mixed_model.R
L05c|linux|replay,full|2|0|w|all|analysis|cell-wise DE by cell type (sv4)|downstream/cellwise/sv4_cw_by_celltype.R
L05d|linux|replay,full|1|0|b|PN_L6_Htr2c|analysis|top-12 genes per mouse, CPM (sv5)|downstream/cellwise/sv5_cw_top12_per_mouse.R
L05a_old136|linux|replay,full|2|0|w|PN_L6_Htr2c|analysis|frozen old 136 tracking of L05a (sv2 with DR_SET_FILE = DR_CANON_OLD)|downstream/cellwise/sv2_cw_loo_by_mouse_old136.R
L05b_old136|linux|replay,full|8|0|w|PN_L6_Htr2c|analysis|frozen old 136 tracking of L05b (sv3 with DR_SET_FILE = DR_CANON_OLD)|downstream/cellwise/sv3_cw136_mixed_model_old136.R
L05c_old136|linux|replay,full|2|0|w|all|analysis|frozen old 136 tracking of L05c (sv4 with DR_SET_FILE = DR_CANON_OLD)|downstream/cellwise/sv4_cw_by_celltype_old136.R
L05d_old136|linux|replay,full|1|0|b|PN_L6_Htr2c|analysis|frozen old 136 tracking of L05d (sv5 with DR_SET_FILE = DR_CANON_OLD)|downstream/cellwise/sv5_cw_top12_per_mouse_old136.R
L06|linux|core,replay,full|1|0|b|PN_L6_Htr2c|-|write module gene sets (CW down/up, PB down/up, PB step, PB top12) by the fixed rules|downstream/L06_write_genesets.R
L07|linux|core,replay,full|1|0|b|all|analysis|module scores per nucleus, per animal x cell type, per kept sub-cluster (new and frozen old sets)|downstream/L07_module_scores.R
L08|linux|replay,full|1|0|b|PN_L6_Htr2c|analysis|pseudo-bulk top-12 CPM per mouse (Fig S11a)|downstream/pb_top12_per_mouse.R
L09|linux|replay,full|1|0|b|all|analysis|layer/projection marker detection by cell type; PN_L6_Htr2c extra genes (Fig 3c, SD4)|downstream/analysis_pt_ct_markers.R downstream/pn_extra_genes.R
L10|linux|full|8|1|w|all|analysis|CellChat one fit per genotype (sequential), merge/export, LR dot-plot data|downstream/cellchat/cellchat_one_genotype.R downstream/cellchat/cellchat_merge_export.R downstream/cellchat/S11_cellchat_LR_dotplot.R
L11|linux|replay,full|8|0|w|PN_L6_Htr2c|analysis|AUCell with the frozen 192 regulons and frozen feature list on the new PN set; per-cell export; limma per animal|downstream/scenic/L11_scenic_aucell.sh downstream/scenic/F6_limma_dp140.R
L11s|linux|full|8|0|w|PN_L6_Htr2c|-|record (stage 3): AUCell seed sweep, the ten seeds of addendum 5 on the L11 loom of the variant; per-seed export and Fig. 7 limma; seed 20261020 must reproduce L11|downstream/scenic/L11s_seed_sweep.sh
L12|linux|replay,full|1|0|b|all|analysis|export counts, obs and var for the scDRS h5ad of the eligible nuclei (assembled on trx40) and the PN_L6_Htr2c subset for T01|downstream/L12_export_h5ad_parts.R
L13|linux|full|1|0|b|all|all|GEO processed files: MEX of all barcoded nuclei and per-nucleus metadata with the corrected flags and the 06 labels on all of S (no type filter)|downstream/L13_geo_export_processed.R
L14|linux|full|8|1|w|all|all|genetic background: whitelist of all of S (no type filter), RG-tagged BAMs, allele pileup in chunks, pseudo-bulk by animal (the .sh calls both R scripts)|downstream/background/L14_allele_pileup.sh
L15|linux|full|8|1|w|all|analysis|cluster markers of the eligible nuclei by display_cluster (A<new> for the six design-A types, old 42 for the 14; old-cluster NA left out of this table only; 040 FindAllMarkers; SD4 sheet)|downstream/L15_cluster_markers.R
T00|trx40|full|1|0|b|-|-|verify the relayed inputs (RAM pages retired, relay record, L00 and L12 against ncnp-linux md5 and sha256) and assemble the h5ad|downstream/trx40/T00_sync_check.sh
T01|trx40|full|1|0|b|PN_L6_Htr2c|-|PN_L6_Htr2c UMAP of the new PN set (Seurat 5.3.1) from the L12 PN subset; kept sub-cluster labels written beside it|downstream/trx40/T01_subcluster_umap.R
T02|trx40|full|8|1|w|all|-|scDRS on the T00 h5ad: ASD with MHC, ASD, SCZ, BD and SCZ (EUR) without MHC, one run per trait in parallel; group tables filtered to the allowed types; class-level test|downstream/trx40/T02_scdrs.sh
T03|trx40|full|8|0|w|PN_L6_Htr2c|-|MAGMA gene-set tests of the new signature (with and without MHC), expressed background, conditional, 1,000 detection-matched controls without and with the MHC region; ASD, SCZ, BD, SCZ (EUR)|downstream/trx40/T03_magma_sets.sh
T04|trx40|full|1|0|b|-|-|module scores of the relayed L06 gene sets (new, and the frozen old sets as _old) in the Velmeshev 2019 L5/6 nuclei (part 3 of extract_panel_data.R; D3); the old sets must reproduce the 2026-09-04 table|downstream/trx40/T04_velmeshev_modules.R
EOF
)
# Required outputs of each step (audit wave-2 review F03, 2026-10-21): after the step's scripts exit 0, every path (relative
# to the step folder; {V} = the variant, globs allowed and must match at least one file) must exist, and the scope check of
# check_scope() must pass, before outputs.sha256 and the ok row are written. A step that ends early (a dry run, a subset)
# therefore never gets an ok row. audit recheck R01/R02 (2026-10-22): a legitimately empty result is a table with its columns
# and no row, never a missing file (L08: a new set that L06 recorded with size 0; L15: every group a genuine zero), and
# the scope check of check_outputs() accepts it only under those conditions (L08: L06 size 0 and the set sha256 of L06; L15: rows = the sum of the
# per-group markers).
REQUIRED_TABLE=$(cat <<'EOF'
L00|dr_manifest.json L00_animal_by_type_analysis.tsv
L01|L01_counts_animal_by_type.csv L01_denominators_by_animal.csv L01_nuclei_metadata.csv.gz L01_scope.json mouse_umap.csv S4_PN_L6_Htr2c_per_mouse_counts.csv
L02|cw_full_mdx23_vs_mdx52.csv cw_full_mdx23_vs_WT.csv cw_full_mdx52_vs_WT.csv sv1_repro_136_genewise.csv sv1_repro_summary.csv
L02w|F3_dr_DP140_effect.csv signature_summary.json
L03|01_DESeq2_PB_mdx23_vs_mdx52.csv 01_DESeq2_PB_mdx23_vs_WT.csv 01_DESeq2_PB_mdx52_vs_WT.csv
L04|A1_edgeR_QLF_mdx23_vs_mdx52_12animals.csv A2_NEBULA_mdx23_vs_mdx52_12animals.csv A3_fgsea_GOBP_mouse_12animals.csv
L04old8|A1_edgeR_QLF_mdx23_vs_mdx52_8animals_counts.csv A1_edgeR_QLF_mdx23_vs_mdx52_8animals_dataAsOld.csv A2_NEBULA_mdx23_vs_mdx52_8animals_counts.csv A2_NEBULA_mdx23_vs_mdx52_8animals_dataAsOld.csv L04old8_manifest.json L04old8_summary.tsv
L05a|cw_loo_by_mouse.csv cw_loo_by_mouse_long.csv L05_set_used.json
L05b|cw136_mixed_model.csv cw136_mixed_model_summary.csv cw136_mixed_model_A6_reference_summary.csv L05_set_used.json
L05c|cw_by_celltype_DE_genes.csv cw_by_celltype_overlap.csv cw_by_celltype_scope.csv L05_set_used.json
L05d|cw_top12_per_mouse_cpm.csv L05_set_used.json
L05a_old136|cw_loo_by_mouse.csv cw_loo_by_mouse_long.csv L05_set_used.json
L05b_old136|cw136_mixed_model.csv cw136_mixed_model_summary.csv cw136_mixed_model_A6_reference_summary.csv L05_set_used.json
L05c_old136|cw_by_celltype_DE_genes.csv cw_by_celltype_overlap.csv cw_by_celltype_scope.csv L05_set_used.json
L05d_old136|cw_top12_per_mouse_cpm.csv L05_set_used.json
L06|L06_rules.json L06_set_sizes.tsv L06_rule_audit.tsv genesets/CW_Down.txt genesets/CW_Up.txt genesets/PB_Down.txt genesets/PB_Up.txt genesets/PB_step.txt genesets/PB_top12.txt genesets/CW_Down113_old.txt genesets/CW_Up23_old.txt genesets/PB_Down31_old.txt genesets/PB_Up19_old.txt genesets/PB_step17_old.txt genesets/PB_top12_by_padj_old.txt
L07|L07_set_status.tsv per_animal_celltype_modules.csv per_cell_modules_all_celltypes.csv PN_L6_Htr2c_subclusters_markers_modules.csv
L08|L08_set_status.tsv PB_top12_per_mouse_cpm.csv PB_top12_per_mouse_cpm_old.csv
L09|Htr2c_by_celltype42.csv L09_celltype_scope.csv marker_detection_by_celltype.csv median_umi_by_celltype.csv PN_L6_Htr2c_extra_genes.csv
L10|L10_run.json L10_types.tsv L10_types_WT.tsv L10_types_mdx23.tsv L10_types_mdx52.tsv objects/cellchat_WT.rds objects/cellchat_mdx23.rds objects/cellchat_mdx52.rds objects/cellchat_merged.rds tables/communication_WT.csv tables/communication_mdx23.csv tables/communication_mdx52.csv matrices/net_WT_weight.csv matrices/net_mdx23_weight.csv matrices/net_mdx52_weight.csv matrices/diff_mdx52_vs_mdx23_weight.csv results_S11/S11_LR_dotdata_PN_L6_Htr2c_by_genotype.csv results_S11/S11_ligand_dotdata_by_celltype.csv
L11|L11_aucell_run.json L11_env_snapshot.json mouse_full_new.loom mouse_auc_new.loom mouse_auc_matrix_with_loom_counts.csv.gz F6C_per_mouse_AUC.csv F6_limma_dp140_regulon_stats.csv
L11s|L11s_inputs.json L11s_env_snapshot.json L11s_sweep.json seed_sweep_limma_long.tsv seed*/mouse_auc_matrix_with_loom_counts.csv.gz seed*/F6C_per_mouse_AUC.csv seed*/F6_limma_dp140_regulon_stats.csv
L12|L12_summary.json barcodes.tsv genes.tsv obs.csv counts.mtx.gz PN_L6_Htr2c_subset.rds
L13|L13_summary.json DMD_mPFC_sci3_barcodes.tsv.gz DMD_mPFC_sci3_cell_metadata.csv.gz DMD_mPFC_sci3_features.tsv.gz DMD_mPFC_sci3_matrix.mtx.gz processed_md5.txt
L14|L14_summary.json cells_animal.tsv bams.txt allele_pileup.vcf.gz allele_pileup.vcf.gz.csi pb_counts_all.tsv.gz pb_counts_PN_L6_Htr2c.tsv.gz pb_all_mdx52_vs_mdx23.tsv pb_all_mdx23_vs_WT.tsv pb_all_mdx52_vs_WT.tsv
L15|L15_summary.json L15_groups.tsv L15_group_status.tsv cluster_marker_table.csv
T00|T00_summary.json T00_inputs.json dr_{V}.h5ad digest_h5ad.json digest_parts.json
T01|T01_inputs.json PN_L6_Htr2c_subcluster_umap.csv PN_L6_Htr2c_subcluster_labels.csv
T02|T02_summary.json T02_inputs.json group_ASD_MHC_allowed.tsv group_ASD_allowed.tsv group_SCZ_allowed.tsv group_BD_allowed.tsv group_SCZEUR_allowed.tsv class_level_test_ASD_MHC.txt class_level_test_ASD.txt class_level_test_SCZ.txt class_level_test_BD.txt class_level_test_SCZEUR.txt
T03|T03_summary.json T03_inputs.json sets/sig_mgi.set sets/sig_dirs_mgi.set sets/sets_observed.set sets/expressed_entrez.txt sets_MHC/sets_observed.set sets_MHC/expressed_entrez.txt magma/*_sig.gsa.out magma/*_sig_noMHC.gsa.out magma/*_observed_bgExpressed.gsa.out magma/*_observed_bgExpressed_MHC.gsa.out magma/*_observed_condExpressed_MHC.gsa.out
T04|T04_summary.json T04_inputs.json T04_set_status.tsv T04_gene_presence.tsv velmeshev_L56_features.txt velmeshev_L56_modules.csv sessionInfo_T04.txt
EOF
)

# ------------------------------------------------------------------ arguments
while [[ $# -gt 0 ]]; do
  case "$1" in
    --variant) VARIANT=$2; shift 2 ;;
    --steps)   STEPS_ARG=$2; shift 2 ;;
    --run)     DRY_RUN=0; [[ $MODE == sync ]] || MODE=run; shift ;;
    --gate-check) MODE=gatecheck; shift ;;
    --sync)    MODE=sync; shift ;;
    --list)    echo "$STEP_TABLE" | awk -F'|' '{printf "%-5s %-6s %-20s thr=%-3s mode=%s types=%-11s obj=%-8s  %s\n", $1, $2, $3, $4, $6, $7, $8, $9}'; exit 0 ;;
    -h|--help) sed -n '2,60p' "$0"; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 64 ;;
  esac
done
case "$VARIANT" in main|r05|r15|noreinst|replay) ;; scdbl) echo "variant scdbl is retired (addendum 2): main is the scDblFinder object with design A for six types" >&2; exit 64 ;;
  *) echo "variant must be main, r05, r15, noreinst or replay" >&2; exit 64 ;; esac
if [[ $MODE == gatecheck ]]; then DRY_RUN=1; fi    # --gate-check wins over --run: nothing is executed
[[ $MODE == sync && $VARIANT == replay ]] && { echo "--sync does not apply to replay" >&2; exit 64; }
[[ $MODE == sync || -n $STEPS_ARG ]] || { echo "give --steps (IDs separated by commas, or all, core, replay)" >&2; exit 64; }
if [[ $MODE == run ]]; then   # test hooks never reach a real run (audit C06-01)
  # audit wave-2 review F03 (2026-10-21): every test, dry-run or shortcut variable of the driver and of the step scripts is
  # refused, in every variant (grep of Sys.getenv / ${...} / os.environ over server_scripts/downstream): a shortened or dry step
  # must never write a step folder with outputs.sha256 and an ok row. DR_SET_FILE is set by the *_old136.R wrappers inside R
  # only; from outside it would swap the gene set of L05a-d. PILEUP_CHUNKS (L14) only changes how the site list is split, not
  # the sites, and stays allowed.
  for h in DR_TEST_STEP_TYPES DR_TEST_FAIL_STEP NOTIFY_CLOCK_FILE SV3_TEST_NGENES DR_SET_FILE DR_SMOKE DR_OBJ_OVERRIDE \
           DR_L14_DRYRUN DR_L14_STAGES DR_L14_TEST_WELLS DR_L14_BAMS_DIR DR_L14_TEST_SITES DR_L15_TEST_GROUPS \
           DR_T02_DRYRUN DR_T02_RUNS DR_T02_NCTRL DR_T02_SKIP_DOWNSTREAM DR_T03_DRYRUN DR_T03_TRAITS; do
    [[ -z ${!h:-} ]] || { echo "refusing --run: test or shortcut variable $h is set (allowed only with --gate-check, a dry run, or a step script run outside the driver)" >&2; exit 64; }
  done
  # path overrides are test devices too: a real run reads the scripts, frozen inputs, manifests and root of the host
  for v in SCRIPTS:DEF_SCRIPTS FROZEN:DEF_FROZEN STAGE1_DIR:DEF_STAGE1_DIR DESIGN_DIR:DEF_DESIGN_DIR DR_ROOT:FIXED_ROOT; do
    a=${v%%:*}; b=${v##*:}
    [[ $(realpath -m "${!a}") == "$(realpath -m "${!b}")" ]] || { echo "refusing --run: $a is overridden (${!a}; the host default is ${!b})" >&2; exit 64; }
  done
  [[ $(realpath -m "$NOTIFY_QUEUE") == "$FIXED_ROOT/logs/notify_queue.txt" ]] || { echo "refusing --run: NOTIFY_QUEUE is overridden ($NOTIFY_QUEUE)" >&2; exit 64; }
  export DR_DRIVER_RUN=1   # the step scripts refuse their own test hooks when they see it (second line of defence)
fi
case "$VARIANT" in main) DR_MODE=main ;; replay) DR_MODE=replay ;; *) DR_MODE=sensitivity ;; esac
[[ $MAX_THREADS =~ ^[1-8]$ ]] || { echo "MAX_THREADS must be 1-8 (got $MAX_THREADS)" >&2; exit 64; }

DR_ROOT=$(realpath -m "$DR_ROOT")
DR_OUT=$DR_ROOT/downstream/$VARIANT
LOGDIR=$DR_OUT/logs
MANIFEST=$DESIGN_DIR/06_manifest.json
GATE=$DESIGN_DIR/GATE_DESIGN_A6_APPROVED

# ------------------------------------------------------------------ notification and the one error path (F15, F16, F17)
if [[ $DRY_RUN == 1 ]]; then export NOTIFY_DRY=1; fi
# shellcheck source=_notify.sh
source "$SELF_DIR/_notify.sh"
notify() { nt_notify "[DMD-research] DR ${VARIANT} $1"; }
CUR=""
FAILED=0
fail() {   # fail <exit code> <message>: the single exit path for errors, die and signals
  local rc=$1 msg=$2
  trap - ERR; set +e
  FAILED=1
  echo "STOP: $msg" >&2
  nt_watch_stop
  nt_error "[DMD-research] DR ${VARIANT} ERROR: $msg${LOGDIR:+; see $LOGDIR}"
  nt_ensure_sender || true   # held messages keep a live sender after the job ends (R11)
  exit "$rc"
}
die() { fail 2 "$*"; }
on_err() { local rc=$? line=$1; fail "$rc" "step ${CUR:-none} failed (exit $rc, line $line)"; }
cleanup() { nt_watch_stop; }
trap 'on_err $LINENO' ERR
trap 'fail 143 "interrupted by SIGTERM in step ${CUR:-none}"' TERM
trap 'fail 130 "interrupted by SIGINT in step ${CUR:-none}"' INT
trap cleanup EXIT

# ------------------------------------------------------------------ guards
case "$DR_ROOT" in "$FIXED_ROOT"|"$FIXED_ROOT"/*) ;; *) die "DR_ROOT $DR_ROOT is not under the fixed root $FIXED_ROOT" ;; esac
case "$DR_OUT" in */R_output/*|/tmp/*) die "output path $DR_OUT is forbidden" ;; esac

manifest_get() {   # manifest_get <dotted key>: prints a value of 06_manifest.json (booleans as true/false), or
                   # __MISSING__; always exits 0, so that it never trips the ERR trap inside a command substitution
  python3 - "$MANIFEST" "$1" <<'PY' || echo __MISSING__
import json, sys
try:
    d = json.load(open(sys.argv[1]))
    for k in sys.argv[2].split("."):
        d = d[k]
    print(str(d).lower() if isinstance(d, bool) else ("__MISSING__" if d is None else d))
except Exception:
    print("__MISSING__")
PY
}
# cell-type check of a step (audit R02, addendum 2 B7): type_check <cell types of the step> <variant>. Prints one line,
# "ok|<types>|<excluded>|<zero-animal types>" or "refuse|<reason>"; always exits 0. "all" = the variant's allowed types,
# "-" = none. Also refuses a manifest that is not a complete 06 manifest or that shows a design-A type with design_B_ok true.
type_check() {
  python3 - "$MANIFEST" "$1" "$2" <<'PY' || echo "refuse|manifest unreadable"
import json, sys
try:
    d = json.load(open(sys.argv[1])); want = sys.argv[2]; var = sys.argv[3]
    if d.get("schema") != "design_A_06" or d.get("complete") is not True:
        print("refuse|not a complete 06 design-A manifest"); sys.exit(0)
    v04 = {r.get("cell_type"): r.get("design_B_ok") for r in d["stage1_verdict"]["cell_type_verdicts"]}
    ct = {r["cell_type"]: r for r in d["cell_types"]}
    if len(v04) != 20 or len(ct) != 20:
        print("refuse|the manifest does not hold 20 cell types"); sys.exit(0)
    flipped = [t for t, r in ct.items() if r["design"] == "A" and v04.get(t) is not False]
    if flipped:
        print("refuse|design_B_ok is not false for design-A types: " + ",".join(sorted(flipped))); sys.exit(0)
    wrong = [t for t, r in ct.items() if r["design"] == "B" and (v04.get(t) is not True or r["status"] != "usable")]
    if wrong:
        print("refuse|design-B types without a passed 04 verdict or not usable: " + ",".join(sorted(wrong))); sys.exit(0)
    vkey = d["objects"][var]; allowed = d["variants"][vkey]["allowed_cell_types"]
    allowed = [t for t in allowed if (t in ct and (ct[t]["design"] == "B" or ct[t]["status"] == "usable"))] if var == "main" else \
              [t for t in allowed if t in ct and ct[t]["design"] == "B"]
    zero = sorted(t for t in allowed if ct[t]["animals_with_zero_eligible"])
    if want == "-":
        print("ok|||"); sys.exit(0)
    if want == "all":
        if not allowed:
            print("refuse|no allowed cell type for variant " + var); sys.exit(0)
        excl = [t for t in sorted(ct) if t not in allowed]
        print("ok|%s|%s|%s" % (",".join(sorted(allowed)), ",".join(excl), ",".join(zero))); sys.exit(0)
    types = want.split(",")
    bad = ["%s (%s)" % (t, ct[t]["status"] if t in ct and var == "main" else ("unknown type" if t not in ct else "not allowed in " + var))
           for t in types if t not in allowed]
    if bad:
        print("refuse|cell types not usable for this step: " + ", ".join(bad)); sys.exit(0)
    z = [t for t in types if t in zero]
    if z:
        print("refuse|animals with zero eligible nuclei in: " + ", ".join("%s (%s)" % (t, ",".join(ct[t]["animals_with_zero_eligible"])) for t in z)); sys.exit(0)
    print("ok|%s||" % ",".join(types))
except Exception as e:
    print("refuse|manifest unreadable: %s" % e)
PY
}
# strict validation of the 06 manifest (audit C06-01): parsed once; prints one line per failure, nothing when valid
manifest_validate() {
  python3 - "$MANIFEST" "$VARIANT" <<'PY' || echo "manifest unreadable"
import json, re, sys
try:
    d = json.load(open(sys.argv[1])); var = sys.argv[2]
except Exception as e:
    print("manifest unreadable: %s" % e); sys.exit(0)
bad = []
if d.get("schema") != "design_A_06": bad.append("schema is %r, not design_A_06" % d.get("schema"))
if d.get("complete") is not True: bad.append("complete is %r, not the JSON boolean true" % (d.get("complete"),))
if d.get("smoke") is not False: bad.append("smoke is %r, not the JSON boolean false" % (d.get("smoke"),))
if d.get("smoke_reasons") != []: bad.append("smoke_reasons is not empty: %r" % (d.get("smoke_reasons"),))
c = d.get("addendum2_commit")
if not (isinstance(c, str) and re.fullmatch(r"[0-9a-f]{7,40}", c)): bad.append("addendum2_commit is %r, not a git commit" % (c,))
try:
    for key in ("objects", "objects_all"):
        v = d["variants"][d[key][var]]
        if not (isinstance(v.get("md5"), str) and re.fullmatch(r"[0-9a-f]{32}", v["md5"])): bad.append("%s.%s has no md5 (object not saved)" % (key, var))
except Exception as e:
    bad.append("objects of variant %s missing: %s" % (var, e))
for b in bad: print(b)
PY
}
# smoke flag stored inside an RDS (audit C06-01): rds_flag_check <file> <design|stage1> <commit>; prints ok or the reason.
# A check, not an analysis step: it only reads the @misc record written by 06 (design_A_06) or 03 (doublet_reanalysis).
rds_flag_check() {
  OMP_NUM_THREADS=1 /usr/bin/Rscript --vanilla -e '
a <- commandArgs(TRUE); suppressMessages(requireNamespace("SeuratObject", quietly = TRUE))
o <- tryCatch(readRDS(a[1]), error = function(e) NULL)
if (is.null(o)) { cat("unreadable\n"); quit(save = "no") }
m <- if (a[2] == "design") o@misc$design_A_06 else o@misc$doublet_reanalysis
if (is.null(m)) { cat("no provenance record in @misc\n"); quit(save = "no") }
if (!identical(m$smoke, FALSE)) { cat("smoke flag inside the RDS is", deparse(m$smoke), "\n"); quit(save = "no") }
if (a[2] == "design" && !identical(m$addendum2_commit, a[3])) { cat("addendum2_commit inside the RDS (", deparse(m$addendum2_commit), ") differs from the manifest\n"); quit(save = "no") }
cat("ok\n")' "$1" "$2" "${3:-}" 2>/dev/null || echo "rds check failed to run"
}
in_smoke() {   # in_smoke <path>: true when the normalized path lies under smoke_test/ or holds a smoke_test component
  local r; r=$(realpath -m "$1")
  [[ $r == "$FIXED_ROOT/smoke_test" || $r == "$FIXED_ROOT/smoke_test/"* || $r == */smoke_test || $r == */smoke_test/* ]]
}
# object of each variant (F20): from the manifest; replay reads the frozen old object, read only.
OBJ_MD5=""; OBJ_ALL_MD5=""; M04_PATH=""; M04_MD5=""
if [[ $VARIANT == replay ]]; then
  S1V=""; DR_OBJ=$OLD_OBJ; S1A=""; DR_OBJ_ALL=$OLD_OBJ
  # the md5 recorded in steps.tsv for replay rows (audit stage-2 core review F05, 2026-10-21): the frozen value, which the
  # gate below checks against the file before --run proceeds; M00 compares it with the L00 manifest of the fetched run
  OBJ_MD5=$OLD_OBJ_MD5; OBJ_ALL_MD5=$OLD_OBJ_MD5
else
  [[ -z ${DR_OBJ:-} && -z ${DR_OBJ_ALL:-} ]] || die "DR_OBJ and DR_OBJ_ALL cannot be overridden: the objects of variant $VARIANT come from $MANIFEST"
  if [[ -f $MANIFEST ]]; then
    S1V=$(manifest_get "objects.$VARIANT"); [[ $S1V != __MISSING__ ]] || die "$MANIFEST has no objects.$VARIANT"
    DR_OBJ=$(manifest_get "variants.$S1V.file"); [[ $DR_OBJ != __MISSING__ ]] || die "$MANIFEST has no file for $S1V"
    OBJ_MD5=$(manifest_get "variants.$S1V.md5"); [[ $OBJ_MD5 != __MISSING__ ]] || die "$MANIFEST has no md5 for $S1V"
    S1A=$(manifest_get "objects_all.$VARIANT"); [[ $S1A != __MISSING__ ]] || die "$MANIFEST has no objects_all.$VARIANT"
    DR_OBJ_ALL=$(manifest_get "variants.$S1A.file"); [[ $DR_OBJ_ALL != __MISSING__ ]] || die "$MANIFEST has no file for $S1A"
    OBJ_ALL_MD5=$(manifest_get "variants.$S1A.md5"); [[ $OBJ_ALL_MD5 != __MISSING__ ]] || die "$MANIFEST has no md5 for $S1A"
    M04_PATH=$(manifest_get "stage1_verdict.manifest_04.path"); M04_MD5=$(manifest_get "stage1_verdict.manifest_04.md5")
    if [[ $HOST_ROLE != linux ]]; then
      DR_OBJ=$DESIGN_DIR/$(basename "$DR_OBJ"); DR_OBJ_ALL=$DESIGN_DIR/$(basename "$DR_OBJ_ALL"); M04_PATH=$DESIGN_DIR/$(basename "$M04_PATH")
    fi
  else
    S1V="(from 06_manifest.json, not written yet)"; DR_OBJ="(from 06_manifest.json)"; S1A=$S1V; DR_OBJ_ALL=$DR_OBJ
  fi
fi
# ------------------------------------------------------------------ --sync: hand-over to ncnp-trx40 (audit C06-03)
# Copy only, no computation: the 06 manifest and the approved gate first (validated before anything large is copied), then
# the 04 manifest, the objects of the chosen variant (objects and objects_all) with their barcode lists, and the L12 parts
# of the variant; every copy is checked against the md5 in the 06 manifest (L12 against its outputs.sha256). T00 then only
# verifies and assembles the h5ad. On ncnp-linux, --sync prints the plan and refuses --run.
sync_plan() {   # prints "<remote absolute path>|<md5 or ->" lines from the 06 manifest at $1
  python3 - "$1" "$VARIANT" <<'PY'
import json, sys
d = json.load(open(sys.argv[1])); var = sys.argv[2]
print("%s|%s" % (d["stage1_verdict"]["manifest_04"]["path"], d["stage1_verdict"]["manifest_04"]["md5"]))
seen = set()
for key in ("objects", "objects_all"):
    v = d["variants"][d[key][var]]
    for f, m in ((v["file"], v.get("md5")), (v["barcodes_file"], v.get("barcodes_md5"))):
        if f not in seen:
            seen.add(f); print("%s|%s" % (f, m or "-"))
PY
}
if [[ $MODE == sync ]]; then
  REMOTE_HOST=${SYNC_FROM%%:*}; REMOTE_ROOT=${SYNC_FROM#*:}
  echo "sync: from $SYNC_FROM to $DESIGN_DIR (variant $VARIANT, run=$((1 - DRY_RUN)))"
  in_smoke "$DESIGN_DIR" && [[ $DRY_RUN == 0 ]] && die "--sync --run refuses a DESIGN_DIR under smoke_test/"
  if [[ $HOST_ROLE == linux ]]; then
    [[ $DRY_RUN == 1 ]] || die "--sync --run runs on ncnp-trx40 only (the objects already live here)"
    [[ -f $MANIFEST ]] || die "no 06 manifest at $MANIFEST to plan from"
    # stage 2 wave 2 (export/trx40 patch D): T00s is relayed from the Mac
    echo "  T00s is relayed from the Mac (ncnp-trx40 cannot reach ncnp-linux):"
    echo "    bash rerun/relay/T00s_relay_via_mac.sh --variant $VARIANT [--run]"
    echo "  it copies stage1b_designA/06_manifest.json, GATE_DESIGN_A6_APPROVED and the 04 manifest (main), and downstream/$VARIANT/{L00,L02,L02w,L03,L06,L12}"
    echo "  (no RDS object; T00/T01 read the L12 parts and the PN subset) to ncnp-trx40 inputs/, with sha256 checked on arrival"
    sync_plan "$MANIFEST" | sed 's/^/     (not relayed) /'
    exit 0
  fi
  [[ $DRY_RUN == 0 ]] || { echo "  dry: --sync is replaced by the Mac relay rerun/relay/T00s_relay_via_mac.sh (give --run to see the refusal)"; exit 0; }
  # stage 2 wave 2 (export/trx40 patch D): the former rsync/ssh from ncnp-trx40 to ncnp-linux cannot work (no route)
  die "--sync cannot run on ncnp-trx40 (no route to ncnp-linux). On the Mac: bash Analysis/2026-10-20_doublet_reanalysis/rerun/relay/T00s_relay_via_mac.sh --variant $VARIANT --run (relays the 06 manifest, the approved gate, the 04 manifest and downstream/$VARIANT/{L00,L02,L02w,L03,L06,L12}; validates and checks sha256 on arrival); then --steps T00 --run here"
fi

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_THREAD_LIMIT=1
DR_OBJ_ANALYSIS=$DR_OBJ
export DR_ROOT DR_OBJ DR_OBJ_ANALYSIS DR_OBJ_ALL DR_OUT FROZEN VARIANT
export DR_DESIGN_MANIFEST=$MANIFEST DR_CELLTYPE_COL=cell_type   # cell_type: NA = unassigned or pending (06, B5)
# inputs shared between steps (set here so that every retargeted script reads one variable, never an old path)
export DR_CW_DIR=$DR_OUT/L02            # cw_full_*.csv
export DR_SIGNATURE=$DR_OUT/L02w/F3_dr_DP140_effect.csv
export DR_PB_DIR=$DR_OUT/L03            # 01_DESeq2_PB_*.csv
export DR_GENESETS=$DR_OUT/L06/genesets
export DR_CANON_OLD=$FROZEN/F3_v5_DP140_effect_136.csv   # the frozen old 136 (F13)
export DR_OLD_GENESETS=$FROZEN/genesets_K_pb_modules
export DR_OLD_SUBCLUSTERS=$FROZEN/PN_L6_Htr2c_subclusters_markers_modules.csv
export DR_C2C=$FROZEN/Cluster2Celltype_HDD1_2025-10-23.csv
export DR_RUN_MANIFEST=$DR_OUT/L00/dr_manifest.json   # written by L00 of this variant; later steps take their expected counts from it
export DR_STAGE1_DIR=$STAGE1_DIR                       # stage-1 calls (01_doublet_calls_per_nucleus.tsv), read by L00
if [[ $HOST_ROLE == trx40 ]]; then   # stage 2 wave 2 (export/trx40 patch B)
  # L00 runs on ncnp-linux; its manifest reaches ncnp-trx40 through the relay (rerun/relay/T00s_relay_via_mac.sh)
  export DR_RUN_MANIFEST=$DESIGN_DIR/L00_$VARIANT/dr_manifest.json
fi

# ------------------------------------------------------------------ step execution
select_steps() {
  local sel=$1
  echo "$STEP_TABLE" | awk -F'|' -v sel="$sel" -v host="$HOST_ROLE" '
    BEGIN { n = split(sel, s, ","); for (i = 1; i <= n; i++) want[s[i]] = 1 }
    $2 != host { next }
    (sel == "all") || ($1 in want) || ((sel == "core" || sel == "replay") && index($3, sel)) { print }'
}
require_scripts() {
  local f missing=0
  for f in "$@"; do [[ -r $SCRIPTS/$f ]] || { echo "  MISSING script: $SCRIPTS/$f (prepare it in stage 2 prep, RERUN_PLAN.md section 3)" >&2; missing=1; }; done
  return $missing
}
prepare_outdir() {
  local d=$1
  if [[ -d $d && -n $(ls -A "$d" 2>/dev/null) ]]; then
    [[ $REDO == 1 ]] || die "$d already holds files; it is not overwritten (REDO=1 moves it to _superseded/)"
    mkdir -p "$DR_OUT/_superseded"; mv "$d" "$DR_OUT/_superseded/$(basename "$d")_$(date +%Y%m%d_%H%M%S)"
  fi
  mkdir -p "$d"
}
step_env() {   # step_env <threads> <mode>: workers x BLAS threads <= 8 (F14)
  local thr=$1 mode=$2
  if [[ $mode == w ]]; then DR_WORKERS=$thr; DR_BLAS=1; else DR_WORKERS=1; DR_BLAS=$thr; fi
  export DR_THREADS=$thr DR_WORKERS DR_BLAS SV3_CORES=$DR_WORKERS
  export OMP_NUM_THREADS=$DR_BLAS OPENBLAS_NUM_THREADS=$DR_BLAS MKL_NUM_THREADS=$DR_BLAS OMP_THREAD_LIMIT=$DR_BLAS
}
run_one() {   # run_one <script> : R, shell or python by extension, with the step environment
  local f=$1
  # the two 12-animal DE scripts written in stage 0 take arguments instead of environment variables
  case "$f" in
    05_pseudobulk_deseq2_12animals.R)
      /usr/bin/Rscript "$SCRIPTS/$f" --obj="$DR_OBJ" --out="$DR_STEP_OUT" --tag="$VARIANT" --notify=FALSE; return ;;
    05_pseudobulk_edger_nebula_12animals.R)
      /usr/bin/Rscript "$SCRIPTS/$f" --obj="$DR_OBJ" --out="$DR_STEP_OUT" --threads="$DR_WORKERS" \
        --set_old136="$DR_CANON_OLD" --set_new="$DR_SIGNATURE" \
        --deseq2_ref="$DR_PB_DIR/01_DESeq2_PB_mdx23_vs_mdx52.csv" --tag="$VARIANT" --notify=FALSE; return ;;
  esac
  case "$f" in
    *.R)  /usr/bin/Rscript "$SCRIPTS/$f" ;;
    *.sh) bash "$SCRIPTS/$f" ;;
    *.py) python3 "$SCRIPTS/$f" ;;
    *) die "unknown script type $f" ;;
  esac
}
check_outputs() {   # check_outputs <ID> <step folder>: required outputs and declared scope (audit wave-2 review F03, 2026-10-21).
                    # Prints one line per problem; returns 1 on any. Called after the step's scripts exit 0 and before
                    # outputs.sha256 and the ok row are written.
  local id=$1 d=$2 req p pat bad=0
  req=$(echo "$REQUIRED_TABLE" | awk -F'|' -v s="$id" '$1 == s {print $2}')
  [[ -n $req ]] || { echo "  no required-output list for step $id (add it to REQUIRED_TABLE)"; return 1; }
  for p in $req; do
    pat=${p//\{V\}/$VARIANT}
    compgen -G "$d/$pat" > /dev/null || { echo "  required output missing: $id/$pat"; bad=1; }
  done
  python3 - "$id" "$d" "$VARIANT" "$DR_MODE" <<'PY' || bad=1
import csv, json, os, sys
sid, d, var, mode = sys.argv[1:]
J = lambda f: json.load(open(os.path.join(d, f)))
bad = []
try:
    if sid == "L14":
        s = J("L14_summary.json")
        if s.get("stages") != ["whitelist", "tag", "pileup", "pb"]: bad.append(f"L14 stages {s.get('stages')} (all four required)")
        if any((s.get("test_hooks") or {}).values()): bad.append(f"L14 test hooks used: {s.get('test_hooks')}")
        if s.get("wells") != 96: bad.append(f"L14 tagged {s.get('wells')} wells, not 96")
    elif sid == "L15":
        s = J("L15_summary.json")
        if s.get("groups_tested") != s.get("groups_total") or s.get("test_hook_groups"): bad.append("L15 did not test every group")
        if s.get("groups_failed", 1) != 0: bad.append(f"L15 groups_failed = {s.get('groups_failed')}")
        # audit recheck R02 (2026-10-22): the marker table has the marker columns, also with no row (every group a genuine
        # zero), and its rows are the sum of the per-group markers in L15_group_status.tsv (and the summary's markers)
        tab = list(csv.reader(open(os.path.join(d, "cluster_marker_table.csv"))))
        cols = ["p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "cluster", "gene", "cluster_gene"]
        if not tab or tab[0] != cols: bad.append(f"L15 cluster_marker_table.csv columns {tab[0] if tab else None}, not {cols}")
        gs = list(csv.DictReader(open(os.path.join(d, "L15_group_status.tsv")), delimiter="\t"))
        n_tab, n_gs = len(tab) - 1, sum(int(r["markers"]) for r in gs)
        if n_tab != n_gs or s.get("markers") != n_tab: bad.append(f"L15 marker rows {n_tab}, group status sum {n_gs}, summary {s.get('markers')}")
        if len(gs) != s.get("groups_tested"): bad.append(f"L15 group status rows {len(gs)}, groups tested {s.get('groups_tested')}")
    elif sid == "L08":
        # audit recheck R01 (2026-10-22): both CPM tables exist with the schema; a zero-row table only for a set that L06 recorded
        # with size 0, with status "not scorable: empty set", and the set file's sha256 equal to the one in L06's outputs.sha256
        cols = ["Sample", "Condition", "n_cells", "gene", "cpm"]
        out_of = {"PB_top12": "PB_top12_per_mouse_cpm.csv", "PB_top12_by_padj_old": "PB_top12_per_mouse_cpm_old.csv"}
        st = list(csv.DictReader(open(os.path.join(d, "L08_set_status.tsv")), delimiter="\t"))
        if {r["set"]: r["output"] for r in st} != out_of: bad.append(f"L08 set status lists {[(r['set'], r['output']) for r in st]}")
        l06 = os.path.join(os.path.dirname(d), "L06")
        sz = {r["set"]: int(r["n_genes"]) for r in csv.DictReader(open(os.path.join(l06, "L06_set_sizes.tsv")), delimiter="\t")}
        listed = {}
        for l in open(os.path.join(l06, "outputs.sha256")):
            if l.strip():
                h, n = l.rstrip("\n").split(None, 1); listed[n.lstrip("*").removeprefix("./")] = h
        for r in st:
            k = r["set"]; tab = list(csv.reader(open(os.path.join(d, r["output"])))); n = len(tab) - 1
            if not tab or tab[0] != cols: bad.append(f"L08 {r['output']}: columns {tab[0] if tab else None}, not {cols}")
            if listed.get(f"genesets/{k}.txt") != r["sha256"]: bad.append(f"L08 {k}: set sha256 differs from L06 outputs.sha256")
            if sz.get(k) != int(r["n_genes"]): bad.append(f"L08 {k}: {r['n_genes']} genes, L06_set_sizes.tsv {sz.get(k)}")
            if "rows" in r and int(r["rows"]) != n: bad.append(f"L08 {k}: status rows {r['rows']}, table {n}")
            if r["status"] == "written":
                ns = len({x[0] for x in tab[1:]})
                if not (int(r["n_genes"]) > 0 and int(r["n_in_matrix"]) > 0 and ns == 12 and n == ns * int(r["n_in_matrix"])):
                    bad.append(f"L08 {k}: written with {n} rows, {ns} animals, {r['n_in_matrix']} genes in the matrix")
            elif r["status"] == "not scorable: empty set":
                if k != "PB_top12" or sz.get(k) != 0 or int(r["n_genes"]) != 0 or n != 0:
                    bad.append(f"L08 {k}: empty-set status without an empty L06 set and a zero-row table (L06 {sz.get(k)}, rows {n})")
            else:
                bad.append(f"L08 {k}: status {r['status']!r}")
    elif sid == "T02":
        s = J("T02_summary.json")
        if s.get("n_ctrl") != 10000: bad.append(f"T02 n_ctrl {s.get('n_ctrl')}, not 10000")
        if sorted(s.get("runs", {})) != sorted(["ASD_MHC", "ASD", "SCZ", "BD", "SCZEUR"]): bad.append(f"T02 runs {sorted(s.get('runs', {}))}")
        for r, v in s.get("runs", {}).items():
            if v.get("class_test_returncode") != 0 or not str(v.get("class_level_test", "")).strip(): bad.append(f"T02 {r}: class-level test missing or failed")
        if s.get("skip_downstream"): bad.append("T02 skipped perform-downstream")
    elif sid == "T03":
        s = J("T03_summary.json")
        if s.get("traits") != ["ASD", "SCZ", "BD", "SCZEUR"]: bad.append(f"T03 traits {s.get('traits')}")
        if s.get("controls_with_MHC_traits") != ["ASD", "SCZ", "BD"]: bad.append(f"T03 with-MHC controls for {s.get('controls_with_MHC_traits')}")
    elif sid == "T04":   # stage 3 (D3, 2026-10-22): the sets of the mode, and the old sets reproduce the 2026-09-04 table
        s = J("T04_summary.json")
        old = ["CW_Down113", "CW_Up23", "PB_Down31", "PB_step17", "PB_top12_by_padj", "PB_Up19"]
        want = old if mode == "replay" else ["CW_Down", "CW_Up", "PB_Down", "PB_Up", "PB_step", "PB_top12"] + [o + "_old" for o in old]
        if (s.get("variant"), s.get("mode")) != (var, mode): bad.append(f"T04 summary belongs to {s.get('variant')}/{s.get('mode')}")
        if list(s.get("sets", {})) != want: bad.append(f"T04 scored {list(s.get('sets', {}))}, not {want}")
        if s.get("old_sets_reproduce_old_table") is not True: bad.append("T04: the old sets do not reproduce the 2026-09-04 table")
        if mode == "main" and not os.path.exists(os.path.join(d, "velmeshev_L56_modules_old_format.csv")): bad.append("T04: velmeshev_L56_modules_old_format.csv missing")
    elif sid in ("L05b", "L05b_old136"):
        u = J("L05_set_used.json"); rows = list(csv.DictReader(open(os.path.join(d, "cw136_mixed_model.csv"))))
        need = int(u["n_down"]) + int(u["n_up"])
        if not 0 < len(rows) <= 2 * need: bad.append(f"{sid}: {len(rows)} rows for {need} genes x 2 contrasts")
        if {r["contrast"] for r in rows} != {"mdx23_vs_mdx52", "mdx23_vs_WT"}: bad.append(f"{sid}: contrasts {sorted({r['contrast'] for r in rows})}")
        for c in ("nebula_algorithm", "nebula_LN_convergence", "nebula_LN_algorithm", "nebula_A6_converged", "nebula_q_BH_A6"):
            if rows and c not in rows[0]: bad.append(f"{sid}: column {c} missing (addendum 6)")
    elif sid == "L11":
        s = J("L11_env_snapshot.json")
        if s.get("matches_reference") is not True: bad.append("L11 Python environment differs from the replay reference")
    elif sid == "L11s":   # stage 3 (2026-10-22): the ten seeds, the environment, and L11 reproduced by seed 20261020
        s = J("L11s_sweep.json"); e = J("L11s_env_snapshot.json"); i = J("L11s_inputs.json")
        want = list(range(20261020, 20261030))
        if s.get("seeds") != want or sorted(s.get("per_seed", {})) != [str(x) for x in want]: bad.append(f"L11s seeds {s.get('seeds')}, not {want}")
        if e.get("matches_reference") is not True: bad.append("L11s Python environment differs from the replay reference")
        if i.get("problems") or i.get("variant") != var: bad.append(f"L11s inputs: {i.get('problems')} (variant {i.get('variant')})")
        if (s.get("reproduces_L11") or {}).get("ok") is not True: bad.append("L11s: seed 20261020 does not reproduce L11")
        if any(v.get("n_regulons") != 192 for v in s.get("per_seed", {}).values()): bad.append("L11s: a seed without 192 regulons")
except Exception as e:
    bad.append(f"{sid} scope check failed to run: {e!r}")
for b in bad: print("  " + b)
sys.exit(1 if bad else 0)
PY
  return $bad
}
append_steps_tsv() {   # under its own lock (F18)
  local fd
  exec {fd}>>"$DR_OUT/steps.tsv.lock"
  flock -w 60 "$fd" || die "steps.tsv lock timeout"
  [[ -s $DR_OUT/steps.tsv ]] || printf "step\tstart\tend\tminutes\tstatus\tthreads\tworkers\tblas\tobject\tobject_md5\tdesign_manifest_md5\tallowed_types\texcluded_types\n" > "$DR_OUT/steps.tsv"
  printf "%s\n" "$1" >> "$DR_OUT/steps.tsv"
  exec {fd}>&-
}

mapfile -t SEL < <(select_steps "$STEPS_ARG")
(( ${#SEL[@]} > 0 )) || die "no step of host $HOST_ROLE matches --steps $STEPS_ARG"
# audit wave-2 review F01 (2026-10-21): the sensitivity variants run the core steps only (addendum 1 A6 D-e, addendum 2 B6,
# RERUN_PLAN 7). Checked in every mode, before any check, lock or output folder: a selection with any other step is refused
# as a whole. Heavier analyses for a sensitivity variant need their own decision (D-e) and a change of this list.
SENS_CORE=" L00 L01 L02 L02w L03 L06 L07 "
if [[ $DR_MODE == sensitivity ]]; then
  bad=(); for row in "${SEL[@]}"; do r=${row%%|*}; [[ $SENS_CORE == *" $r "* ]] || bad+=("$r"); done
  (( ${#bad[@]} == 0 )) || die "variant $VARIANT is a sensitivity variant: it runs the core steps only (${SENS_CORE# }); refused: ${bad[*]}"
fi
N=${#SEL[@]}; k=0
echo "host=$HOST_ROLE variant=$VARIANT object=$S1V ($DR_OBJ) object_all=$S1A ($DR_OBJ_ALL) out=$DR_OUT steps=$N dry_run=$DRY_RUN max_threads=$MAX_THREADS"
step_types() {   # step_types <ID> <types of the table>: the test hook DR_TEST_STEP_TYPES="<ID>=<types>" replaces them
  if [[ $MODE != run && -n ${DR_TEST_STEP_TYPES:-} && ${DR_TEST_STEP_TYPES%%=*} == "$1" ]]; then echo "${DR_TEST_STEP_TYPES#*=}"; else echo "$2"; fi
}
declare -A ALLOWED_OF EXCLUDED_OF ZERO_OF
FAILS=()
gate_fail() { FAILS+=("$*"); echo "  CHECK FAILED: $*"; }
if [[ $VARIANT == replay ]]; then   # replay (C06-04): the old labels and the old 20 types, passed explicitly
  for row in "${SEL[@]}"; do
    IFS='|' read -r ID _ _ _ _ _ CTYPES _ _ <<< "$row"
    case "$CTYPES" in all) ALLOWED_OF[$ID]=$OLD_TYPES ;; -) ALLOWED_OF[$ID]="" ;; *) ALLOWED_OF[$ID]=$CTYPES ;; esac
  done
else   # cell-type check per step, before any lock or output (R02, addendum 2 B7)
  for row in "${SEL[@]}"; do
    IFS='|' read -r ID _ _ _ _ _ CTYPES _ _ <<< "$row"
    CTYPES=$(step_types "$ID" "$CTYPES")
    if [[ -f $MANIFEST ]]; then res=$(type_check "$CTYPES" "$VARIANT"); else res="refuse|no 06 manifest yet"; fi
    IFS='|' read -r verdict a_types x_types z_types <<< "$res"
    if [[ $verdict == ok ]]; then
      ALLOWED_OF[$ID]=$a_types; EXCLUDED_OF[$ID]=$x_types; ZERO_OF[$ID]=$z_types
      echo "  cell-type check $ID (step types: $CTYPES): ok; uses: ${a_types:-none}${x_types:+; EXCLUDED (not usable for $VARIANT): $x_types}${z_types:+; animals with zero nuclei in: $z_types (animal-level parts must stop for these)}"
    else
      echo "  cell-type check $ID (step types: $CTYPES): REFUSED: $a_types"
      [[ $MODE == dry ]] || gate_fail "step $ID refused: $a_types"
    fi
  done
fi
# objects the selected steps actually read (addendum 2 B5, AR02): checked against the 06 manifest before any lock or output
NEED_ANALYSIS=0; NEED_ALL=0
for row in "${SEL[@]}"; do
  IFS='|' read -r _ _ _ _ _ _ _ OBJK _ <<< "$row"
  case "$OBJK" in analysis) NEED_ANALYSIS=1 ;; all) NEED_ALL=1 ;; both) NEED_ANALYSIS=1; NEED_ALL=1 ;; -) ;; *) die "step table: bad object column $OBJK" ;; esac
done
echo "  objects read by the selected steps: analysis=$NEED_ANALYSIS ($DR_OBJ) all=$NEED_ALL ($DR_OBJ_ALL)"
if [[ $MODE == run || $MODE == gatecheck ]]; then
  # the gate (addendum 2 B7, audit C06-01). Every check is evaluated and listed; any failure stops before a lock or output.
  # The gate file is written by hand only after the author read the 06 results; the driver and 06 never write it.
  in_smoke "$DR_ROOT" && gate_fail "DR_ROOT $DR_ROOT lies under smoke_test/"
  # frozen old reference inputs (P1, RERUN_PLAN.md 3-1): every file must still match its sha256
  if [[ -r $FROZEN/SHA256SUMS ]]; then
    ( cd "$FROZEN" && sha256sum -c --quiet SHA256SUMS ) > /dev/null 2>&1 || gate_fail "frozen inputs $FROZEN fail their SHA256SUMS"
  else gate_fail "frozen inputs missing: $FROZEN/SHA256SUMS (P1)"; fi
  if [[ $VARIANT == replay ]]; then
    if (( NEED_ANALYSIS || NEED_ALL )); then
      if [[ -r $OLD_OBJ ]]; then [[ $(md5sum "$OLD_OBJ" | cut -d' ' -f1) == "$OLD_OBJ_MD5" ]] || gate_fail "old object $OLD_OBJ differs from the frozen md5"
      else gate_fail "old object $OLD_OBJ not found"; fi
    fi
    SEL_L15=0; for row in "${SEL[@]}"; do if [[ ${row%%|*} == L15 ]]; then SEL_L15=1; fi; done
    if (( SEL_L15 )); then   # integration 2026-10-21: the afterQC object of L15
      if [[ -r $REPLAY_OBJ_L15 ]]; then [[ $(md5sum "$REPLAY_OBJ_L15" | cut -d' ' -f1) == "$REPLAY_OBJ_L15_MD5" ]] || gate_fail "afterQC object $REPLAY_OBJ_L15 differs from the pinned md5"
      else gate_fail "afterQC object $REPLAY_OBJ_L15 not found"; fi
    fi
  else
    for pth in "$DESIGN_DIR" "$MANIFEST" "$GATE" "$M04_PATH"; do in_smoke "$pth" && gate_fail "$pth lies under smoke_test/"; done
    if [[ ! -f $MANIFEST ]]; then gate_fail "$MANIFEST is missing: 06_design_A_labels.R has not finished"
    else
      while IFS= read -r m; do [[ -n $m ]] && gate_fail "06 manifest: $m"; done < <(manifest_validate)
      MF_MD5=$(md5sum "$MANIFEST" | cut -d' ' -f1)
      if [[ ! -f $GATE ]]; then gate_fail "$GATE is missing: the author has not approved the 06 design-A labels"
      else
        GATE_MD5=$(sed -n 's/^manifest_md5=\([0-9a-f]\{32\}\)[[:space:]]*$/\1/p' "$GATE" | head -1)
        [[ -n $GATE_MD5 ]] || gate_fail "$GATE holds no manifest_md5=<md5> line"
        [[ -z $GATE_MD5 || $GATE_MD5 == "$MF_MD5" ]] || gate_fail "$GATE was written for manifest md5 $GATE_MD5, the current 06 manifest has $MF_MD5"
      fi
      if [[ -r $M04_PATH ]]; then [[ $(md5sum "$M04_PATH" | cut -d' ' -f1) == "$M04_MD5" ]] || gate_fail "04 manifest $M04_PATH differs from the md5 recorded in the 06 manifest"
      else gate_fail "04 manifest $M04_PATH named by the 06 manifest not found"; fi
      COMMIT=$(manifest_get addendum2_commit)
      KIND=$([[ $VARIANT == main ]] && echo design || echo stage1)
      check_obj() {   # check_obj <file> <md5>
        in_smoke "$1" && gate_fail "object $1 lies under smoke_test/"
        if [[ ! -r $1 ]]; then gate_fail "object $1 not found"; return 0; fi
        [[ $(md5sum "$1" | cut -d' ' -f1) == "$2" ]] || gate_fail "object $1 differs from the md5 in the 06 manifest"
        local r; r=$(rds_flag_check "$1" "$KIND" "$COMMIT"); [[ $r == ok ]] || gate_fail "object $1: $r"
      }
      (( NEED_ANALYSIS )) && check_obj "$DR_OBJ" "$OBJ_MD5"
      if (( NEED_ALL )) && [[ $DR_OBJ_ALL != "$DR_OBJ" || $NEED_ANALYSIS == 0 ]]; then check_obj "$DR_OBJ_ALL" "$OBJ_ALL_MD5"; fi
    fi
  fi
  if [[ $HOST_ROLE == trx40 ]]; then   # RERUN_PLAN.md 1: bad RAM pages must be retired before any job (stage 2 wave 2, patch C)
    # shellcheck source=downstream/trx40/_trx40_env.sh
    source "$SCRIPTS/downstream/trx40/_trx40_env.sh"
    trx40_ram_check || gate_fail "ncnp-trx40 RAM check failed (see the line above)"
  fi
  if (( ${#FAILS[@]} )); then
    msg="${#FAILS[@]} check(s) failed: $(printf '%s; ' "${FAILS[@]}")"
    if [[ $MODE == gatecheck ]]; then echo "GATE-CHECK: REFUSED (${#FAILS[@]} failures)"; fi
    die "${msg%; }"
  fi
  if [[ $MODE == gatecheck ]]; then echo "GATE-CHECK: all checks passed; nothing was run (--run would proceed to the locks and the steps)"; exit 0; fi
fi
if [[ $DRY_RUN == 0 ]]; then
  mkdir -p "$LOGDIR" "$DR_ROOT/locks"
  # one non-waiting lock per variant and step, taken before any output is prepared or moved, held to the end (F18)
  for row in "${SEL[@]}"; do
    IFS='|' read -r ID _ <<< "$row"
    exec {LFD}>"$DR_ROOT/locks/downstream_${VARIANT}_${ID}.lock"
    flock -n "$LFD" || die "another run holds variant $VARIANT step $ID"
  done
fi

for row in "${SEL[@]}"; do
  IFS='|' read -r ID HOSTR TIERS THR LONG MODE CTYPES OBJK DESC SCR <<< "$row"
  k=$((k + 1)); CUR=$ID
  [[ $THR =~ ^[0-9]+$ ]] && (( THR >= 1 )) || die "step $ID: bad thread count $THR"
  (( THR <= MAX_THREADS )) || THR=$MAX_THREADS
  read -r -a FILES <<< "$SCR"
  case "$OBJK" in all) DR_OBJ=$DR_OBJ_ALL; STEP_OBJ_MD5=$OBJ_ALL_MD5 ;; *) DR_OBJ=$DR_OBJ_ANALYSIS; STEP_OBJ_MD5=$OBJ_MD5 ;; esac
  if [[ $VARIANT == replay && $ID == L15 ]]; then DR_OBJ=$REPLAY_OBJ_L15; STEP_OBJ_MD5=$REPLAY_OBJ_L15_MD5; fi   # integration 2026-10-21
  export DR_OBJ   # the object this step reads; DR_OBJ_ANALYSIS and DR_OBJ_ALL stay exported for steps that read both
  echo "[$k/$N] $ID ($THR threads, mode=$MODE, object=$OBJK: $DR_OBJ): $DESC"
  for f in "${FILES[@]}"; do echo "       $SCRIPTS/$f"; done
  if [[ $DRY_RUN == 1 ]]; then
    echo "       DR_MODE=$DR_MODE DR_OBJ_ROLE=$OBJK DR_ALLOWED_TYPES=${ALLOWED_OF[$ID]:-} DR_EXCLUDED_TYPES=${EXCLUDED_OF[$ID]:-}"
    require_scripts "${FILES[@]}" || true; notify "Step $k/$N $ID: (would start)"; continue
  fi
  require_scripts "${FILES[@]}" || die "step $ID cannot run: script missing"
  export DR_STEP=$ID DR_STEP_OUT=$DR_OUT/$ID
  # DR_ALLOWED_TYPES: permission list for per-type aggregation and tests; never a load-time filter of the all-nuclei object
  export DR_ALLOWED_TYPES=${ALLOWED_OF[$ID]:-} DR_EXCLUDED_TYPES=${EXCLUDED_OF[$ID]:-} DR_TYPES_ZERO_ANIMAL=${ZERO_OF[$ID]:-}
  export DR_OBJ_ROLE=$OBJK DR_MODE
  step_env "$THR" "$MODE"
  prepare_outdir "$DR_STEP_OUT"
  t0=$(date '+%F %T'); s0=$SECONDS
  notify "Step $k/$N $ID: $DESC (started)"
  nt_watch_start "[DMD-research] DR $VARIANT step $ID" $$
  for f in "${FILES[@]}"; do
    if [[ $ID == L10 && $f == */cellchat_one_genotype.R ]]; then
      # one genotype at a time, so the step stays within DR_THREADS (the 2026-09 run used three concurrent processes)
      for g in WT mdx23 mdx52; do
        notify "Step $ID: CellChat $g (started)"
        /usr/bin/Rscript "$SCRIPTS/$f" "$g" >> "$LOGDIR/$ID.log" 2>&1
        notify "Step $ID: CellChat $g (complete)"
      done
    else
      run_one "$f" >> "$LOGDIR/$ID.log" 2>&1
    fi
  done
  nt_watch_stop
  mins=$(( (SECONDS - s0) / 60 ))
  # F03 (2026-10-21): no outputs.sha256 and no ok row unless the required outputs exist and the declared scope was completed
  if ! check_outputs "$ID" "$DR_STEP_OUT" >> "$LOGDIR/$ID.log" 2>&1; then
    tail -5 "$LOGDIR/$ID.log" >&2
    die "step $ID: its scripts exited 0 but required outputs or the declared scope are missing (see $LOGDIR/$ID.log); no ok row written"
  fi
  ( cd "$DR_STEP_OUT" && find . -type f ! -name '*.sha256' -print0 | sort -z | xargs -0 -r sha256sum > "$DR_STEP_OUT/outputs.sha256" )
  append_steps_tsv "$(printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s" "$ID" "$t0" "$(date '+%F %T')" "$mins" ok "$THR" "$DR_WORKERS" "$DR_BLAS" "$OBJK:$DR_OBJ" "${STEP_OBJ_MD5:-}" "${MF_MD5:-}" "$DR_ALLOWED_TYPES" "$DR_EXCLUDED_TYPES")"
  notify "Step $k/$N $ID: complete (${mins} min)"
done
CUR=""
[[ $DRY_RUN == 1 ]] || nt_ensure_sender || true
echo "done (dry_run=$DRY_RUN)"
