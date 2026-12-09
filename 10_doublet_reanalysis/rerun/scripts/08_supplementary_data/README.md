# Supplementary Data build of the doublet rerun (stage 3, B1; 2026-10-22)

Copies of `Manuscript/Reviews/nc_rebuild_2026-09-28/v4/build_supp_data_v4.py` and its parts, pointed at the mirror of the
doublet rerun, plus new parts for the files that the v4 build copied from v3 or read from the 2026-10-05 server runs. The
originals are not edited. Report: review record stage3_supp_data.

| File | Role |
|---|---|
| `make_supp_copies.py`, `supp_recipes.py`, `recipes_{c,e,f,g,build}.py`, `_supp_patch.py` | Make the copies (preamble + exact replacements, each with its reason); every replacement is logged in `SUPP_EDITS.tsv` (reset on a full run). Also makes `../04_mouse_processing/mouse_genetic_background/analysis_snp_origin.py` (parts 1, 2, 4 of the original; writes the `snp_6N_*`, `snp_segment_strain_match.tsv`, `snp_coverage_dense_bins.tsv` of the mirror). |
| `drsupp.py` | `DR_VARIANT` (no default), drpaths guard with the write rule widened to `candidate/supplementary_data_v4/` and the three v4 files (manifest, report, numbers); `DRSUPP_SINK=1` or a non-main variant writes to `<mirror>/_run_logs/supp_data/` instead. Counts of the mirror (`counts()`), module labels, `drtext()` (count-bearing phrases of the 2026-09 text rewritten at write time, site by site as decided in `DRTEXT_DECISIONS.tsv`; since the audit of 2026-10-22, see below), `old()` and `asis()` (texts never rewritten), `cc2_note()` (second-Methods-pass notes on the earlier object), `oldkeys()` (count-free labels of the retargeted analysis tables mapped back to the builder keys). |
| `sd4_dr_3.py` | Key 3 (final Supplementary Data 4): doublet calls, doublet fraction per group, label transfer, relabeled types, re-clustered clusters, display clusters and their markers (L15), marker detection (L09), genetic background (M14 and `analysis_snp_origin.py`). |
| `sd4_dr_4.py`, `sd4_dr_8.py` | Keys 4 and 8: ports of the v3 builders on the mirror (M01; M11). |
| `sd4_dr_56.py` | Base sheets of keys 5 and 6 (the v3 sheets held the 2026-09 genes). |
| `sd4_dr_7.py` | Key 7 and the MAGMA and scDRS rows of key 12, from T02 and T03 of the rerun (fetched files checked against `outputs.sha256`). |
| `sd4_dr_11_13.py` | Keys 11 and 13: the mouse-dependent cells recomputed. |
| `sd4_dr_12.py` | Key 12 rows of the rerun and the sheets AUCell seeds (D1), Earlier 8-animal design (D2), Rerun comparison (preregistration 3-4). |
| `sd4_dr_9.py` | Key 9 (final Supplementary Data 13; stage-3 F): port of v3 `sd9()` (eight sheets) and of the two sheets of `sd4_d` plus the Test family rows of `sd4_g.patch9`, from L11 and M12a-M12e2 of the mirror; counts asserted against the step logs and summaries (G11a_log, G11b_log, regulon_depth/summary.txt, S3, crossspecies summary). Replaces `sd4_d` in the driver. Frozen regulons read through `drsupp.regulons_file()` (md5 of L11). |
| `inventory_final_files.py` | Sheets, rows and columns of the final files (`candidate/supplementary_files_v4/`) to `v4/R17_supp_files_inventory.tsv`; Source Data per block, with the panel sums checked against the Contents rows. |
| `scan_residue.py` | Scan of the text cells of built workbooks for counts of the 2026-09 data (since the audit also "(23)", "the 31", "19 higher" and the like). |
| `DRTEXT_DECISIONS.tsv` | The reviewed sites of `drtext()`: one row per place, rule and masked context, with the decision (rewrite or keep) and the reason. |
| `new_part_edits.py` | The changes to the new parts (no recipe), appended to `SUPP_EDITS.tsv` by `make_supp_copies.py`. |
| `sd4_dr_r22.py` | R22 (2026-12-09): the changes of the final pre-submission check applied to the built workbooks of keys 1, 2, 3, 7, 9 to 16 (texts, the stale Supplementary Fig. 7 d row of key 10, run labels and two sheets of key 15 with the second animal-level run and the sweep of Supplementary Table 2, citation column of key 11, note order of key 13); called by the driver after `sd4_h` (recipe in `recipes_build.py`); every change logged in the manifest (`r22_patches`). |

Run (main): `DR_VARIANT=main python3.13 build_supp_data_v4.py` (after `python3 make_supp_copies.py`). Since stage-3 F (2026-10-22)
key 9 is built by `sd4_dr_9.py` and a failure stops the build (no deferred keys).

## Count phrases of the 2026-09 text (audit of 2026-10-22)

Report: review record stage3_supp_data_audit. The first `drtext()` rewrote every match of
its rules, including statements about the earlier data, a donor count and a number of sites. Since the audit:

1. A text that states a fact of the earlier data (the old 136 genes, the old Down-113 module, the earlier 3,482 nuclei, the seven GO
   terms selected from the old 113 lower genes) is written through `drsupp.old()`; a value copied from a computed table (the C1
   verdicts, the L04old8 values, a genotype status such as `ref (50)`) through `drsupp.asis()`. `drtext()` leaves both as written.
2. Every other match is a site (place, rule, and the text around the match with the other digits masked). It is rewritten only if
   `DRTEXT_DECISIONS.tsv` says `rewrite`, kept if it says `keep`; a site without a row is left as written, listed in the manifest
   (`text_sites`), and the driver stops (`DRTEXT_ALLOW_UNREVIEWED=1` only for a review run in the sink, which lists the new sites).
   A new sentence with a 2026-09 count is therefore read by a person before it reaches a workbook.
3. All rules are matched on the input string at once, phrases with several counts first, and a span already claimed is never
   matched again (the first version applied the rules one after the other and lost the second count of `113 and 23`).
4. The driver checks that no `old()` mark reaches a cell.

To add a decision: run `DR_VARIANT=main DRSUPP_SINK=1 DRTEXT_ALLOW_UNREVIEWED=1 python3.13 build_supp_data_v4.py`, read the
`unreviewed` sites in `<mirror>/_run_logs/supp_data/supp_data_manifest_v4.json` (`text_sites`), and add one row per site.

## Final adjustments of stage 3 (2026-10-22)

Report: review record stage3_supp_data_final.

- Key 12 (final Supplementary Data 14), sheet AUCell seeds: one row per AUCell seed (20261020-20261029; 20261020 is the fixed seed of
  the primary analysis) from `F6_SCENIC/L11s/seeds_new_nuclei.json` and `.tsv` of the mirror (L11s, M12s), with the analyzed nuclei
  and, as reference columns named by the set, the earlier nucleus set. The Parameters SCENIC row lists the seeds.
  Since preregistration addendum 8 (2026-10-22, `review record stage3_lmm_seeds`) the sheet also has, for the analyzed nuclei, the
  regulons at mixed-model Wald q<0.05 and the Wald and 6-df t q of Elk4 per seed, from `F6_SCENIC/L11s/lmm_seeds_summary.json` and
  `lmm_seed<seed>.tsv` of the mirror (M12t: M12a run unchanged on each seed), with one more README note.
- Key 12, sheet Rerun comparison: the seven items followed by descriptive rows (microglial median UMI count; genes called per cell
  type), earlier values from the tables of the original folder through `drsupp.earlier()` (md5 checked against
  `v4/R17_numbers_provenance.tsv`). The notes of the two sheets are README notes (recipe in `recipes_e.py`).
- Key 5 (final Supplementary Data 8): Resources of the four (n) counts the Gene2Phenotype DD panel, as the redrawn Figure S20B, Figure
  5B and key 6.

## Wording pass (2026-10-22)

Report: review record stage3_supp_data_tone. Wording rule: the paper and the submitted
supplement state the final procedure and its results (annotation clustering, doublet calls, label transfer to the 793 nuclei
not in the annotation clustering, re-clustering after doublet removal); the correction of the DoubletFinder step is described in
the repository README (Doublet reanalysis). Key 12 (final Supplementary Data 14) keeps the sheets Parameters and AUCell seeds
(3,298 analyzed nuclei only); the sheets Earlier 8-animal design and Rerun comparison and the Parameters row of the superseded
eight-animal runs are no longer written. Key 3 (final Supplementary Data 4) renames its columns and values to the procedure
("annotation clustering", "labeled by transfer and retained") and drops the two zero "awaiting a decision" columns. Workbook text
uses the terms of the final procedure; the changes are in `new_part_edits.py` and
in the recipes (`recipes_e.py`, `recipes_g.py`, `supp_recipes.py`).

## Final pre-submission check (R22, 2026-12-09)

Tables: the reconciled tables of the final pre-submission check of 2026-12-09; diff of the rebuilt files against the package:
the cell-by-cell diff kept with the project records. Builder changes: `sd4_dr_3.py` (barcoded nuclei per animal from
the L13 cell metadata; the agreement of the re-clustering as a README note), `sd4_dr_4.py` (all-zero awaiting column dropped), `sd4_dr_12.py`
(per-seed Fos, Hdac2 and Klf7), `sd4_dr_r22.py` (the rest). The presentation of the final files (article figure names and lower-case panel
letters, en dashes in two-person test names and two-entity compounds, American spelling, presynaptic and postsynaptic) is applied by
`Manuscript/Reviews/nc_rebuild_2026-09-28/v4/finalize_supp_files_v4.py` (`present()`).

## Re-verification of R22 (R23, 2026-12-09)

Table: the reconciled table of the re-verification of 2026-12-09; diff of the rebuilt files against the package:
`r22/workbook_diff_R23.md`. `sd4_dr_r22.py`: the run of the sheet Animal-level GSEA is "the seed-11 run of the animal-level class tests"
(README rows, sweep column, a note that it is not Run 2 of the sheet Animal-level ranking), "the animal-level sheets", README item Reference
of key 11, author-year references of key 13 (`k13_ref`), numbered notes of key 3 before the sheet-named notes (`k3_notes`), and ≥, ≤, ×, 0–1,
×10⁻ⁿ in the README text column of every file (`notation_all`). `sd4_dr_56.py`: S100b and Npy (markers of the retrograde-profiled types named
in the Discussion) left out of the text check of key 5. Source Data (`v4/build_source_data_v4.py`): Contents units and tests (Fig. 2d, 4c,
4d, Supplementary Figs. 6, 15c, 16a), Welch–Satterthwaite, the STRING API p below 1×10⁻¹⁶, epoch names and en-dash ranges of the
Supplementary Fig. 8c donor blocks.

Second pass (R23, items 3 to 7 of the R23 verification of the workbooks): `notation_all` writes ≥ and ≤ in every text cell of every file
(headers, values, README items; manifest sheet entries follow); the seed-11 note names section B of the class-test script. Source Data:
Contents F88 says where the matched-set test of Supplementary Fig. 15c is (Supplementary Data 10, sheet STRING null); the Fig. 4c and 4d
block titles (and so Contents column C) name the tests of column F; `period_dash()` gives every period or age range of the sheets Fig. 2
and Supplementary Fig. 8 an en dash, in the copied v3 blocks (`Raw`, checked by `verify_raw` through the same function) and the new ones (`NB`).

## Night check of 2026-12-09 (R24, 2026-12-10)

Tables: the reconciled tables of the second full check of 2026-12-09 (kept with the project records)
`RECONCILED_G4_journal_code_public.md` (action fix-workbook, and the workbook halves of R-L4-08, R-L9-02, R-L7-33, R-L2-06, R-L7-03) and the
workbook rows of the R24 re-verification; diff of the rebuilt files against the package: the cell-by-cell diff kept with the project records. Builders changed (each
a backup of each kept beside it): `sd4_dr_r22.py` (functions `r24_*`, run after the R22/R23 functions and before `notation_all`),
`new_part_edits.py` (log), `../source_data/build_parts_dr.py` (Fig. 7b and 7d block titles), `../source_data/verify_sd.py` (the Fig. 7b title it
looks up), `Manuscript/Reviews/nc_rebuild_2026-09-28/v4/build_source_data_v4.py` (`R24_RAW_TITLES`, `r24_rows`, `_r24_perm`, `r24_s5b`, `R24_EXTRA`,
three `CONTENTS_FIX` rows, block titles and one header).

The sheet Sensitivity of key 15 (final Supplementary Data 9) has three more settings, from the class-test tables of the doublet-call sensitivity
runs (variants r05, r15 and noreinst). The drpaths guard refuses reads of another variant's mirror, so the two tables of each run were copied
unchanged to `rerun/_fetched_sensitivity/doublet_call_sets/<variant>/` with `outputs.sha256` and `SOURCE.md` (source paths
`Analysis/2026-10-20_doublet_reanalysis/rerun_<variant>/2026-09-29_cellwise_primary/results/LD/`); `r24_k15_sens` checks the sha256, the
agreement of each table with its main summary, and the mapping of the columns on the main rows of the sheet.

SEA-AD object (key 11, final Supplementary Data 15): the server copy `home-linux:${SERVER_MNT}/HDD1/data/sea-ad/SEAAD_MTG_whole_taxonomy.h5ad` was
downloaded on 2026-04-10 with wget from `https://datasets.cellxgene.cziscience.com/92b37feb-aa2c-40d7-bd90-0a9b5ddb3b27.h5ad` (`wget.log` beside
it; uns title "Whole Taxonomy - MTG: Seattle Alzheimer's Disease Atlas (SEA-AD)", schema 7.0.0); the CELLxGENE versions API gives dataset
c2876b1b-06d8-4d96-a56b-5304f815b99a, version 92b37feb published 2025-10-24 (current version 732b4aa7, 2026-06-11). ASD reference: the files read
by `autism_scRNA.Rmd` are on `ncnp-trx40:${AUCELL_ROOT}/autism_Science_2019/Data/` and came from `downlord.sh` there
(`wget https://cells.ucsc.edu/autism/rawMatrix.zip`; 755,433,624 bytes, file date 2022-11-14 equal to the public Last-Modified,
md5 1b8c6d7ef3a18022dba7defd55f0c177).

R24 second pass (2026-12-10, verification of R24, lenses A and B): `r24b_pass2` in `sd4_dr_r22.py` (note 3 of key 11 with the 17 rows
named; "detection-matched" in key 15 README C3 and the matched-test row and in key 12 Parameters D8; "per-animal" in the key 9
README; the UMAP of Fig. 3b on all 3,298 retained nuclei and the ten smallest-p GO terms in key 12 Parameters); key 15 C4 "(210 data rows
below the header row)". Source Data: `r24_rows` also labels the Dp140 and Dp71 first-exon rows of Supplementary Fig. 8b (the Dp71 first exon is shared with Dp40, RefSeq NM_004019, so its label is "Dp71 first exon (Dp71, Dp40)"); `build_parts_dr.py` "per-animal
pseudo-bulk" in the two titles of final Supplementary Fig. 11. Backups of the pass-1 state are kept beside the builders.
