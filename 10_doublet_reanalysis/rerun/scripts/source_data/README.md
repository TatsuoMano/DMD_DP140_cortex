# Source Data from a mirror of the doublet rerun (stage 3 B1, 2026-10-22)

The v4 Source Data builder (`Manuscript/Reviews/nc_rebuild_2026-09-28/v4/build_source_data_v4.py`) is not edited. This folder
holds a copy that reads a mirror of the rerun, and the scripts around it. Report: `review record stage3_source_data`.

| File | Role |
|---|---|
| `run_b1.sh VARIANT` | Runs the three steps below; log in `rerun/_run_logs/B1_source_data_<variant>_<time>.log`. |
| `make_copy.py` | Writes `build_source_data_v4.py` (the copy) from the original: `_drsd` preamble plus exact replacements, each logged to `SD_EDITS.tsv` (columns of `rerun/EDITS.tsv`: script, line_in_source, matches, kind, before, after, reason). |
| `build_parts_dr.py` | Mouse blocks of the v3 layout, rebuilt from the mirror with the code of `v3/build_source_data_a.py`, `_b.py`, `_c.py`, from the inputs the R17 panels read. Writes `candidate/source_data_v4/parts_DR/` (12 parts, `source_data_manifest_DR.json`, `report_parts_DR.md`). |
| `build_source_data_v4.py` | The copy (generated). `--mirror VARIANT` is required. Copies the human v3 blocks as before and the mouse blocks from the DR parts; new blocks read the mirror; old counts in text are replaced by the mirror's (`drlabel`) and the written workbook is scanned for old counts. Writes `candidate/source_data_v4/Source_Data.xlsx`, `v4/source_data_manifest_v4.json`, `v4/report_source_data_v4.md`. |
| `f2_inputs_dr.py` | Mirror version of `v4/f2_inputs.py` (scDRS and MAGMA inputs of T02, T03, M13; T02 class tests and summaries from `_fetched/` after the sha256 check). |
| `_drsd.py` | `--mirror` handling, drpaths guard with the write rule widened to the Source Data outputs only, `fixed()` (md5-checked frozen regulons), `fetched()` (sha256-checked `_fetched/` files without a fetch-map row). |
| `verify_sd.py` | Read-only checks: R17 sidecar inputs against the Source Data inputs per panel, human sheets unchanged against `candidate/source_data_v4.bak_before_DR/`, rows per panel, spot checks against R17_figures_report.md section 4. Writes `rerun/_run_logs/B1_verify_<variant>.json`. |

Before the first run the outputs were copied to `candidate/source_data_v4.bak_before_DR/` (workbook, manifest, report).
The next steps of RERUN_PLAN 5-4 B1 (`assemble_candidate_v4.py`, `finalize_supp_files_v4.py`) read `candidate/source_data_v4/Source_Data.xlsx` as before.

Stage 3, 2026-10-22 (`review record stage3_supp_data_final`): the S20B blocks (v3 Fig. 5b of `build_parts_dr.py`) take the
resources and the membership rule of Fig. 5B, as the redrawn panel does: SFARI Score 1+2, SynGO, GenCC and the Gene2Phenotype
developmental-disorder (DD) panel, matched on the HGNC ID of the MGI strict one-to-one ortholog (the g9 rule of LB1; was uppercase
symbols and Gene2Phenotype all panels). The column G2P became G2P_DD. `verify_sd.py` lists the new inputs of the panel and compares
the annotated genes and combinations with the panel's sidecar note.

Wording pass (2026-10-22, `review record stage3_supp_data_tone`): the Supplementary Fig. 9 flag column "reinstated nucleus (black
overlay)" is now "nucleus labeled by transfer (black overlay)" (two header cells; values unchanged; verify_sd.py follows the name).

Final pre-submission check (R22, 2026-12-09): `v4/build_source_data_v4.py` (the original) has a `CONTENTS_FIX` table (units, tests and row
units of the Contents as the legends state them) and `r22_extend()` with new blocks (Fig. 2d marker means of the organoid annotation, Fig. 3c
detection of every mouse marker of Supplementary Table 1, Fig. 4d per-animal module means and Welch tests, Supplementary Fig. 6 HTR2C
counts per 10,000 and TSHZ2 and FEZF2 detection, Supplementary Fig. 8c donor means and donor-level tests, Supplementary Fig. 12b and 12c
edgeR and mixed-model calls with the correlation and counts of the legend, Supplementary Fig. 16a the 63 ASD genes, Supplementary Fig. 17c
the STRING API enrichment); in-place changes: Supplementary Fig. 10f all 19 tested cell types, Fig. 7c population A, Fig. 4c Welch degrees of
freedom, Fig. 5a p labels as drawn. `build_parts_dr.py`: Fig. 6a without the stale top-15 column, Fig. 6b asterisks by complex subunit,
Fig. 3d mouse Htr2c cells, Supplementary Fig. 11c test statistics and degrees of freedom, Supplementary Fig. 19 margin-expected values for
the three disorders, Supplementary Fig. 22 target-count header. `make_copy.py` was not changed.

Night check of 2026-12-09 (R24, 2026-12-10): `v4/build_source_data_v4.py` (the original): Fig. 4c test block with the WT-against-mdx52 exact
permutation test (`_r24_perm`, which reproduces the mdx23-against-mdx52 p of the summary table); Supplementary Fig. 5b Breslow–Day block
(`r24_s5b`, in `R24_EXTRA`); copied blocks: the Supplementary Fig. 9b title (`R24_RAW_TITLES`) and the region labels of the Supplementary Fig. 8b
exon rows from the hg19 Dp260 first exons (`r24_rows`, applied to the copied grid and to the fresh read of `verify_raw`); titles of Fig. 5a
(continued), Supplementary Figs. 6, 13a, 14a–d and 16a (continued), the Supplementary Fig. 10f header and the covariate label of Supplementary
Fig. 13a; `CONTENTS_FIX` for Fig. 4c, Supplementary Figs. 5b and 8b. `build_parts_dr.py`: Fig. 7b and 7d titles "Per-animal mean AUCell activity".
`verify_sd.py`: the Fig. 7b title it looks up. `make_copy.py` was not changed (159 replacements, all matched). Diff:
the cell-by-cell diff of round R24 kept with the project records.
R24 second pass: `r24_rows` also sets the Supplementary Fig. 8b labels of the Dp140 first exon ("Dp140 first exon (Dp140 only)") and of the Dp71
first exon ("Dp71 first exon (Dp71, Dp40)"; RefSeq NM_004015 to NM_004018 and Dp40 NM_004019 share it); `build_parts_dr.py`: "per-animal pseudo-bulk"
in the titles of final Supplementary Fig. 11a and 11b.

Band removal (R26, 2026-12-10, author decision): the shaded 8 to 24 post-conception-week band is no longer drawn in Supplementary
Fig. 8a and 8c, so `v4/build_source_data_v4.py` (the original) no longer writes the two shaded-interval rows of the Supplementary Fig. 8c
reference-mark block; the block keeps the dashed birth line (40 post-conception weeks) and the horizontal line at a score of zero, and
the expected positions of its check follow. `make_copy.py` was not changed (159 replacements, all matched); the copy was regenerated by
`run_b1.sh main`, then `finalize_supp_files_v4.py` and `verify_sd.py` were run. The rebuilt workbook differs from the previous one in the
Supplementary Fig. 8 sheet only in that block (two rows removed, the two remaining rows moved up) and in the Contents row count of
Supplementary Fig. 8c (763 to 761); `verify_sd.py` gives the same output as for round R24. The row in `SD_EDITS.tsv` that records the
change is rewritten away by the next run of `make_copy.py`, which logs only its own replacements.
