# DMD Dp140 cortex: analysis code

Analysis code for: Deep-layer projection neurons expressing dystrophin Dp140 as a candidate cellular basis for Duchenne-associated neurodevelopmental comorbidities.

Nomenclature: the dystrophin isoforms are written Dp140, Dp71, Dp427 and Dp260 for transcripts and proteins of both species
(RefSeq, UniProt and the Leiden DMD pages; unified on 2026-11-04). Older scripts, file names and column
names in this repository still write DP140 for the human calls; the two spellings denote the same isoform.

This repository holds code only. The human long-read and short-read single-nucleus data are those of Hardwick et al. (GEO
GSE178175; the FCtx2 short-read count matrix was provided by the authors of that study); the mouse sci-RNA-seq3 data are in GEO
(GSE354801); the public reference datasets are listed
in Supplementary Data 15; result tables are the Supplementary Data and Source Data files of the article. One data file is included,
`06_gene_sets_genetics/sysndd_sensitivity/sysndd_definitive_2026-11-04.tsv`: the SysNDD Definitive gene list as exported on 2026-11-04
(sysndd.dbmr.unibe.ch, Popp et al.; data released by its authors under CC BY 4.0), kept as the exact input of the sensitivity analysis.

## Layout

| folder | content | files |
|---|---|---|
| `01_long_read/` | long-read processing of the human frontal cortex libraries (FCtx1, FCtx2; PacBio and Nanopore), cell-barcode recovery, and isoform calling (junction rule and window rule) | 23 |
| `02_human_single_cell/` | short-read Seurat analysis and cell-type annotation of FCtx1 and FCtx2, sub-clustering of the deep-layer nuclei, HTR2C in reference atlases, and the human Dp140 detection against the mouse module step | 17 |
| `03_development_organoids/` | BrainSpan trajectories and the cerebral organoid reanalysis: the long-read DP140 calls, the regional check of the six organoid runs of the source study, and the clustering of the three organoids kept after 28126_D84 was excluded as not telencephalic (`organoid_regional_reanalysis/`, 2026-12-08) | 25 |
| `04_mouse_processing/` | mouse sci-RNA-seq3 processing (project scripts and the local changes to the sci-RNA-seq3 pipeline), cell types, proportions and the PN_L6_Htr2c sub-clusters | 24 |
| `05_mouse_differential/` | cell-wise and per-animal differential expression, mixed models, leave-one-animal-out, power, and module scores | 38 |
| `06_gene_sets_genetics/` | class-level tests, resource overlaps, GO, STRING, cross-disorder concordance, the idiopathic ASD reference, MAGMA and scDRS | 47 |
| `07_communication_regulons/` | CellChat and SCENIC regulon analyses | 17 |
| `08_figures_tables/` | figure panel scripts (the exact versions recorded by the panels' provenance sidecars), composite layouts, and the builders of the Supplementary Data and Source Data files | 142 |
| `09_shared/` | shared helpers imported by several scripts (figure saving with provenance, plotting style) | 5 |
| `10_doublet_reanalysis/` | the doublet reanalysis of the mouse data (2026-10-20 to 2026-10-22): server scripts (doublet calls, relabeling, downstream steps L00-L15 and T00-T04), the local mirror tools and the copies of the local analyses, figure panels, Supplementary Data and Source Data run on the new data, and the comparison with the earlier analysis; the folder layout of the project is kept | 271 |
| `environment/` | R sessionInfo of the mouse pipeline and of the CellChat runs, the Python package versions recorded by the figure provenance sidecars, and the Python and R versions of the organoid reanalysis (`organoid_reanalysis_versions.txt`) | |
| `MANIFEST.tsv` | path, sha256, status (current, replaced, partly replaced) and the replacing files, Methods step, figure or table served, source path in the project (folder names after the renaming described in EDITS.md), evidence that the file is the version used | |
| `EDITS.md` | every path replacement and wording edit made in the copies | |
| `GAPS.md` | steps whose code is missing or only partly recoverable | |

Subfolders group scripts by the analysis folder they come from. A file name of the form `name.<8 hex>.ext` is one recorded
version of a figure script (the version whose sha256 the panel's provenance sidecar records); several versions of one script are
kept when different panels were drawn by different versions. `version_source` in MANIFEST.tsv says whether a figure script is the
current project file with the recorded sha256 or the snapshot that the provenance tool saved at the run.

## How the scripts were run

- Long-read processing and the short-read Seurat analysis ran on the two Linux analysis servers (R 4.3.2, Seurat 4.3.0.1;
  minimap2 2.24, SAMtools 1.13); package versions are in the Methods and Supplementary Data 14, and the saved sessionInfo and
  package records are in `environment/`.
- The PN_L6_Htr2c sub-clustering and UMAP (`10_doublet_reanalysis/server_scripts/downstream/trx40/T01_subcluster_umap.R`) and the
  module scores of the idiopathic ASD reference (`T04_velmeshev_modules.R` in the same folder) ran in a second R environment
  (R 4.5.2, Seurat 5.3.1, SeuratObject 5.2.0, uwot 0.2.4), as the script headers record. The MAST comparison of the ASD reference
  (06_gene_sets_genetics/velmeshev2019/rerun_mast_htr2c_subcluster.R) ran through Seurat FindMarkers in R 4.3.2 with Seurat 4.3.0.1 and MAST 1.28.0;
  the reported 63-gene list is written from its full table by filter_significant_noMT.R in the same folder (Bonferroni p < 0.05,
  |log2FC| > 0.25, mitochondrial genes excluded) and equals the gene list that autism_scRNA.Rmd wrote in 2024.
- The mouse reads were processed with the sci-RNA-seq3 pipeline (github.com/JunyueC/sci-RNA-seq3_pipeline, commit f8f34970) with
  the local changes in `04_mouse_processing/sci3_pipeline_local_changes/`, driven by `04_mouse_processing/sci3_project/020_sci3_main.sh`;
  QC, integration, markers and cell-type labels are `030` to `050` in the same folder. CellChat was re-run in 2026-09
  (`07_communication_regulons/cellchat_rerun/`), which replaced the CellChat step of the original 060_DEG.R (a server script not included here).
- Figure panels were drawn on the local workstation (Python 3, matplotlib) and saved with `09_shared/helpers/figprov.py`, which writes
  a provenance sidecar per panel (script sha256, input sha256, package versions).
- Put `09_shared/figure_helpers` and `09_shared/helpers` on `PYTHONPATH` before running a figure script. The scripts also add
  paths relative to the home directory (`~/bin`, `~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final`), which point at
  the authors' layout and were kept as they are (EDITS.md).
- Paths: see EDITS.md for the environment variables that replace the absolute paths.
- The composite layouts (`08_figures_tables/composites/`) carry in `target:` the page profile of the journal they were laid out for,
  a parameter of the layout tool. The supplementary composites are named by their working number; the article numbers them by
  first citation. Working name -> article figure: FigureS1 -> Supplementary Fig. 1, FigureS2 -> Supplementary Fig. 2, FigureS3 -> Supplementary Fig. 3, FigureS4 -> Supplementary Fig. 4, FigureS5 -> Supplementary Fig. 5, FigureS6 -> Supplementary Fig. 6, FigureS7 -> Supplementary Fig. 7, FigureS8 -> Supplementary Fig. 8, FigureS9 -> Supplementary Fig. 9, FigureS10 -> Supplementary Fig. 10, FigureS11 -> Supplementary Fig. 12, FigureS12 -> Supplementary Fig. 13, FigureS13 -> Supplementary Fig. 16, FigureS14 -> Supplementary Fig. 17, FigureS15 -> Supplementary Fig. 18, FigureS16 -> Supplementary Fig. 19, FigureS17 -> Supplementary Fig. 20, FigureS18 -> Supplementary Fig. 21, FigureS19 -> Supplementary Fig. 11, FigureS20 -> Supplementary Fig. 15, FigureS21 -> Supplementary Fig. 22, FigureS22 -> Supplementary Fig. 14.
- The mouse results of the article come from the doublet reanalysis (next section). Scripts of the earlier mouse analysis that it
  replaced stay in the numbered folders for the record and are marked `replaced` or `partly replaced` in MANIFEST.tsv, with the
  replacing files in `replaced_by`.

## Doublet reanalysis (2026-10-20 to 2026-10-22)

### The error
In the first processing of the mouse data, the DoubletFinder step of
`04_mouse_processing/sci3_project/030_gene_count_processing_sciRNAseq_DbFinder.R` received pK as the index of the selected value
(33) instead of the value. Every nucleus then had the same pANN, and the step removed the first 793 nuclei of the count matrix
(84,157 after quality control, 83,364 analyzed) instead of doublet candidates. The earlier figures and tables rested on these 83,364
nuclei, which still contained the doublets.

### What was done
- Settings and decision rules were fixed before any call was run and recorded in a dated plan kept with the project
  (DoubletFinder 2.0.3 per animal, pN 0.25, PCs 1-50, pK as the value at the BCmvn maximum, expected rate 10%, homotypic
  adjustment, `set.seed(20261020 + animal number)`; scDblFinder 1.16.0 as the second caller; nine dated addenda record every later
  reading or change, with the original text kept). The plan made DoubletFinder the primary call only if its validity criteria
  held, among them the BCmvn maximum inside the searched pK range in at least 10 of the 12 animals. The maximum lay at an end
  of the range in eight animals, so, as the plan specified, scDblFinder became the primary call and DoubletFinder was used only
  in sensitivity analyses (Methods; Supplementary Data 14).
- Stage 1 (`server_scripts/00`-`04`, driver `run_stage1.sh`): per-animal calls, label transfer for the 793 wrongly removed nuclei
  (reinstated), singlet objects, and the label-stability check. Stage 1b (`06_design_A_labels.R`): 14 of the 20 cell types kept the
  earlier labels; six types, in which doublets had concentrated in particular clusters, were relabeled after re-clustering.
  The new objects hold 73,336 nuclei, 70,722 of them with a cell type.
- Stage 2 (`server_scripts/run_downstream.sh`, steps L00-L15 on ncnp-linux and T00-T04 on ncnp-trx40, and `rerun/run_local.py`,
  steps M00-M16 on the workstation): every mouse-dependent analysis was run again. Each local script is a copy of the earlier one
  with its inputs pointed at a mirror of the new results (`rerun/dr_paths.tsv`, `rerun/dr_fetch_map.tsv`); every replaced line is
  listed in `rerun/EDITS.tsv`, `rerun/w2_local_rest/EDITS_w2_local_rest.tsv`, `rerun/scripts/figures/FIG_EDITS.tsv`,
  `rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` and `rerun/scripts/source_data/SD_EDITS.tsv`. Before the new data were
  used, the retargeted scripts were run on the earlier object (replay) and had to reproduce the earlier outputs.
- The comparison with the earlier analysis is `c1_comparison/c1_compare.py`; its output is a working table of the reanalysis and
  is not part of the article's files.
- Stage 3: figure panels (`rerun/scripts/figures/`), Supplementary Data and Source Data (`rerun/scripts/08_supplementary_data/`,
  `rerun/scripts/source_data/`) were built from the new results, and the manuscript numbers were extracted from them
  (the extraction scripts are working files of the manuscript and are not included).

### Earlier 8-animal edgeR and NEBULA read log-normalized values (addendum 4)
The earlier edgeR (`05_mouse_differential/server_analysis_2026_09_01/PassA_123_de_methods.R`) and NEBULA (`PassA_23_retry.R`) runs
called `GetAssayData(sub, assay = "RNA", layer = "counts")`. SeuratObject 4.1.3 on the server has no `layer` argument, so the
argument was dropped (both logs warn about it) and the log-normalized `data` slot was returned instead of counts. The earlier numbers
(edgeR 5 genes; NEBULA 4,783 of 9,089 genes not converged and none significant) rest on that input. The reanalysis runs edgeR and
NEBULA on counts with the 12 animals and three genotypes of DESeq2 (`server_scripts/05_pseudobulk_edger_nebula_12animals.R`);
the earlier 8-animal design is followed on the new object with both inputs (`server_scripts/downstream/L04old8_edger_nebula_8animals.R`,
whose output is a working table of the reanalysis, not part of the article's files). The cell-wise test, DESeq2 and the per-animal CPM were not affected.

### AUCell seeds (addenda 5 and 7)
pySCENIC AUCell breaks the ties of the gene ranking at random, so the same input gives different AUC values for different seeds
(median per-nucleus correlation 0.89 between seeds; the earlier unseeded run lies within that spread). The main analysis fixes
seed 20261020 (`server_scripts/downstream/scenic/L11_scenic_aucell.sh`); reproducibility is checked by an identical loom and
frozen regulons, identical AUC on repeating the seed, and the direction of the prespecified regulons over ten seeds. Addendum 7
moved the ten-seed sweep (20261020 to 20261029) to the analyzed nuclei of the main analysis (`server_scripts/downstream/scenic/
L11s_seed_sweep.sh`, `L11s_sweep_check.py`, summary `rerun/scripts/new/M12s_aucell_seed_summary.py`): 7 to 12 regulons at nominal
p<0.05 per seed and 41 to 57 differing across nuclei (sheet AUCell seeds of Supplementary Data 14). GRNBoost2 and cisTarget were
not rerun; the regulons are those of the 2026-04-28 run.

### Running it
The scripts read their paths from the environment (EDITS.md) and from `rerun/dr_paths.tsv`; the local scripts need `DR_VARIANT`
(`main` for the article). The server outputs are not in this repository; `rerun/M00_fetch.py` fetches them into a mirror
according to `rerun/dr_fetch_map.tsv`, checking each file against the step's `outputs.sha256`. The M00 check and the builders of
Supplementary Data 4 and 14 also read the stage-1 outputs, which are not in the repository (GAPS.md).

## Organoid reanalysis without 28126_D84 (2026-12-08)

The organoid 28126_D84 of the source study is not telencephalic: it had no FOXG1-positive cell, and 89.8% of its cells mapped to
the cerebellum or hindbrain of a first-trimester whole-brain atlas (Braun et al. 2023). It was excluded, and the 13,292 cells of the
other three organoids (21792_D89, 19101_D137, 21792_D145) were clustered again with the procedure of the earlier analysis; 69 of the
10,971 cells with isoform data carry the DP140 call. The scripts are in `03_development_organoids/organoid_regional_reanalysis/`, in the order they ran:

1. `joint_six_runs/composition.py`, `joint_six_runs/summarize.py`: the six runs of the source study processed together from the
   Cell Ranger matrices (Leiden clusters on the cells passing a lenient quality control, at least 300 detected genes and a
   mitochondrial fraction below 20%, with categories written by hand in `joint_six_runs/annotation.tsv`; 44,542 cells pass the strict
   quality control, 300 to 5,000 detected genes and below 5%, used for the regional marker detection and the projection), and the
   regional marker detection per run. The composition summary and the figure that `summarize.py` also writes are not part of the article.
2. `d84_regional_check.py`: regional marker detection over the cells of the earlier four-run analysis per stage (the per-cell export
   of `03_development_organoids/full_reaudit_L_panel_data/export_organoid_umap.R`), joined to the categories of step 1.
3. `project_to_braun.py`: every cell of the six runs projected onto 218,505 cells of the atlas (CELLxGENE Census release
   2025-11-08), with the region of the 30 nearest atlas cells in a 50-component space learned on the atlas alone.
4. `rerun_noD84_step1.R`: quality control, integration, 30 principal components, clustering at resolution 0.7 (19 clusters) and
   UMAP of the three organoids, with the DP140 call of each cell carried over from the earlier object (same barcodes; the calls are
   those of `03_development_organoids/organoid_longread/`), and the review table of each cluster (marker-panel scores, regional
   markers, projected region).
5. `rerun_noD84_step2.R`: the labels of the 19 clusters (18 cell types; the rationale of each label is in the script) and the tables
   that the Fig. 2b–f panel scripts, `build_supp_data_A.py` (Supplementary Data 3) and `build_source_data_a.py` (Source Data of
   Figure 2) read.

Settings are listed in Supplementary Data 14 and the regional check in Supplementary Data 3 (sheet Regional check). The four-run
versions of the organoid scripts and of the Figure 2 panel scripts stay in the package, marked `replaced` or `partly replaced` in
MANIFEST.tsv with the replacing files. The software versions are in `environment/organoid_reanalysis_versions.txt`.

### Running it

The joint processing reads the Cell Ranger 8.0.1 output (refdata-gex-GRCh38-2020-A) of the six runs of the source study
(BioProject PRJNA947248): SRR23933209 (28126_D84), SRR23933208 (28126_D154), SRR23933211 (19101_D81), SRR23933210 (19101_D137), SRR25656343 (21792_D89), SRR25656344 (21792_D145). The three-organoid
analysis uses SRR23933210, SRR25656343 and SRR25656344; SRR23933209 (28126_D84) enters only the regional check.

1. Set `ORGANOID_LR_ROOT` (holds `cellranger_output/<SRR>/outs/` and `F2_annotation_20260428/` with the earlier four-run object
   `combined_seurat_FINAL.rds`, written by `03_development_organoids/results_inventory_F2_organoid_annotation/F2_final_annotation_script.R`,
   and its per-cell export `F2_UMAP_coords_for_python.csv`, written by `03_development_organoids/full_reaudit_L_panel_data/export_organoid_umap.R`)
   and `ORGANOID_JOINT_ROOT` (an empty working folder for the joint processing).
2. Copy `joint_six_runs/composition.py`, `joint_six_runs/summarize.py` and `joint_six_runs/annotation.tsv` to
   `$ORGANOID_JOINT_ROOT/scripts/`, and run `python scripts/composition.py` and then `python scripts/summarize.py` from
   `$ORGANOID_JOINT_ROOT` (they write `results/` and `figures/` there; summarize.py reads annotation.tsv beside itself and imports
   `figprov` from `09_shared/helpers`, see the PYTHONPATH note above).
3. Create `$ORGANOID_LR_ROOT/2026-12-07_D84_regional` with a `logs/` subfolder and, with that folder as the working directory, run
   `d84_regional_check.py`, then `project_to_braun.py` with its output written to `logs/projection.log` (stdout and stderr; the
   Supplementary Data 3 builder reads this log), then `rerun_noD84_step1.R` and `rerun_noD84_step2.R` with Rscript. The two Python
   scripts write `results/` and `results/projection/` in the working directory; the R steps write `F2_noD84/` in the same folder.
4. The Fig. 2b–f panel scripts and the builders `build_supp_data_A.py` and `build_source_data_a.py` read `F2_noD84/`, `results/`,
   `logs/` and `scripts/` (copies of the scripts of this folder, whose settings the Supplementary Data 3 builder asserts) under
   `$DMD_ROOT/Analysis/2026-12-07_organoid_D84_regional`; copy or link them there. The Supplementary Data 3 builder also reads
   `$ORGANOID_JOINT_ROOT/results/` and the per-cell export of the earlier four-run analysis at
   `$DMD_ROOT/Analysis/2026-09-03_full_reaudit/L_panel_data/data/organoid_umap_coords.csv` (written by `export_organoid_umap.R`),
   and both builders read a summary document of the reanalysis that is not included (GAPS.md).
5. The builders number the Supplementary Data files by build key; `finalize_supp_files_v4.py` maps the keys to the numbers of the
   article (build key 2 is Supplementary Data 3, key 11 is Supplementary Data 15, key 12 is Supplementary Data 14).

The outputs are not in the repository; the article's values are in Supplementary Data 3 and the Source Data of Figure 2.

## Figure panels and their scripts

| panel | script |
|---|---|
| Fig. 1a | `08_figures_tables/panels/_UMAP_pair.77e3d504.py` |
| Fig. 1b | `08_figures_tables/panels/_UMAP_pair.6e03ba25.py` |
| Fig. 1c | `08_figures_tables/panels/_F1CDEF_deep_layer_panels.4132c764.py` |
| Fig. 1d | `08_figures_tables/panels/_UMAP_pair.b388b9da.py` |
| Fig. 1e | `08_figures_tables/panels/_UMAP_pair.b388b9da.py` |
| Fig. 1f | `08_figures_tables/panels/_F1CDEF_deep_layer_panels.28cf56e9.py` |
| Fig. 2a | `03_development_organoids/full_reaudit_E_brainspan_exon/analysis_brainspan_dp140_exon.py` |
| Fig. 2b | `08_figures_tables/panels/_F2C_dp140_by_timepoint.25d6a3f9.py` |
| Fig. 2c | `08_figures_tables/panels/_F2A_organoid_umap.66a201c9.py` |
| Fig. 2d | `08_figures_tables/panels/_F2B_marker_dotplot.da9593db.py` |
| Fig. 2e | `08_figures_tables/panels/_UMAP_pair.110959a3.py` |
| Fig. 2f | `08_figures_tables/panels/_F2D_newbornn_vs_others.025e9469.py` |
| Fig. 3a | `09_shared/cellwise_primary/plot_v4_fig3a_schematic.py` |
| Fig. 3b | `10_doublet_reanalysis/rerun/scripts/figures/plot_subcluster_umap.py` |
| Fig. 3c | `10_doublet_reanalysis/rerun/scripts/figures/_F7_subcluster_PB.py` |
| Fig. 3d | `10_doublet_reanalysis/rerun/scripts/figures/_S13S14S15_supp_panels.py` |
| Fig. 4a | `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_fig3b_cw_volcano.py` |
| Fig. 4b | `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_fig3c_cw_top12_per_mouse.py` |
| Fig. 4c | `10_doublet_reanalysis/rerun/scripts/figures/plot_fig3d_cw_down113_per_animal.py` |
| Fig. 4d | `10_doublet_reanalysis/rerun/scripts/figures/plot_fig3e_cw_step_by_celltype.py` |
| Fig. 4e | `10_doublet_reanalysis/rerun/scripts/figures/plot_fig4b_cw_subcluster_steps.py` |
| Fig. 4f | `10_doublet_reanalysis/rerun/scripts/figures/plot_fig4c_cw_subcluster_per_animal.52e2fa6a.py` |
| Fig. 5a | `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_fig5a_cw_class_shift_universe.py` |
| Fig. 5b | `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_fig5b_membership_136.py` |
| Fig. 6a | `10_doublet_reanalysis/rerun/scripts/figures/_F5A_cellchat_receiver.py` |
| Fig. 6b | `10_doublet_reanalysis/rerun/scripts/figures/_generate_cellchat_integration.py` |
| Fig. 6c | `10_doublet_reanalysis/rerun/scripts/figures/_A3_tenm_adgrl.py` |
| Fig. 7a | `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_fig7a_regulon_cellwise.py` |
| Fig. 7b | `10_doublet_reanalysis/rerun/scripts/figures/_F6_panels_PB50.py` |
| Fig. 7c | `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_fig7b_targets_136.py` |
| Fig. 7d | `10_doublet_reanalysis/rerun/scripts/figures/_F6_v4_fig7d_hivep2.py` |
| Supplementary Fig. 1a | `08_figures_tables/panels/_S1F_fctx_umap.eb7aa417.py` |
| Supplementary Fig. 1b | `08_figures_tables/panels/_S1F_fctx_umap.eb7aa417.py` |
| Supplementary Fig. 1c | `08_figures_tables/panels/_F1C_celltype_rate.dc441667.py` |
| Supplementary Fig. 1d | `08_figures_tables/panels/_S1E_dp140_zoom.39cbe212.py` |
| Supplementary Fig. 2a | `08_figures_tables/panels/_S13_technology_comparison.bb55fa40.py` |
| Supplementary Fig. 2b | `08_figures_tables/panels/_S13S14S15_supp_panels.6c0b348e.py` |
| Supplementary Fig. 2c | `08_figures_tables/panels/_S13_technology_comparison.dc0b1f0d.py` |
| Supplementary Fig. 2d | `08_figures_tables/panels/_S4DE_saturation.bcd7bee0.py` |
| Supplementary Fig. 2e | `08_figures_tables/panels/_S4DE_saturation.bcd7bee0.py` |
| Supplementary Fig. 3a | `08_figures_tables/panels/_S1AB_locus_coverage.61557f60.py` |
| Supplementary Fig. 3b | `08_figures_tables/panels/_S1D_isoform_composition.55c01667.py` |
| Supplementary Fig. 3c | `08_figures_tables/panels/_S1C_isoform_rates.641bf091.py` |
| Supplementary Fig. 3d | `08_figures_tables/panels/_S1AB_locus_coverage.f447240a.py` |
| Supplementary Fig. 4a | `08_figures_tables/panels/_S17_dataset_coverage.2684cba7.py` |
| Supplementary Fig. 4b | `08_figures_tables/panels/_S17_dataset_coverage.2684cba7.py` |
| Supplementary Fig. 4c | `08_figures_tables/panels/_S17_dataset_coverage.2684cba7.py` |
| Supplementary Fig. 4d | `08_figures_tables/panels/_S17_dataset_coverage.2684cba7.py` |
| Supplementary Fig. 5a | `08_figures_tables/panels/_F1B_umap_htr2c.4105603f.py` |
| Supplementary Fig. 5b | `08_figures_tables/panels/_F1_panels_DE.eed41a72.py` |
| Supplementary Fig. 5c | `08_figures_tables/panels/_F1_panels_DE.eed41a72.py` |
| Supplementary Fig. 5d | `08_figures_tables/panels/_S13S14S15_supp_panels.34b6242c.py` |
| Supplementary Fig. 6 | `02_human_single_cell/full_reaudit_F_allen_htr2c/analysis_plot_htr2c_subclass.py` |
| Supplementary Fig. 7a | `08_figures_tables/panels/_F1CDEF_deep_layer_panels.ba4a83f7.py` |
| Supplementary Fig. 7b | `08_figures_tables/panels/_S13S14S15_supp_panels.acbfca0f.py` |
| Supplementary Fig. 7c | `08_figures_tables/panels/_S13S14S15_supp_panels.e9bbe133.py` |
| Supplementary Fig. 8a | `08_figures_tables/panels/_B2_brainspan_PB.0b7e199c.py` |
| Supplementary Fig. 8b | `08_figures_tables/panels/_S9C_dmd_exon_profile.21783bb7.py` |
| Supplementary Fig. 8c | `10_doublet_reanalysis/rerun/scripts/figures/plot_s8_brainspan_cw_module.py` |
| Supplementary Fig. 9a | `10_doublet_reanalysis/rerun/scripts/figures/_S2_mouse_umaps.py` |
| Supplementary Fig. 9b | `10_doublet_reanalysis/rerun/scripts/figures/_S2_mouse_umaps.py` |
| Supplementary Fig. 10a | `10_doublet_reanalysis/rerun/scripts/figures/_S3F_per_mouse_pn_counts.py` |
| Supplementary Fig. 10b | `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_s10c_cw_vsWT_volcanos.py` |
| Supplementary Fig. 10c | `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_s10e_cw_3set.py` |
| Supplementary Fig. 10d | `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_s10d_cw_vs_pb_log2fc.py` |
| Supplementary Fig. 10e | `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_s10f_cw_loo.py` |
| Supplementary Fig. 10f | `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_s10b_celltype_landscape.py` |
| Supplementary Fig. 11a | `10_doublet_reanalysis/rerun/scripts/figures/_F3C_per_mouse_PB_top12.py` |
| Supplementary Fig. 11b | `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_s19a_pb_volcano.py` |
| Supplementary Fig. 11c | `10_doublet_reanalysis/rerun/scripts/figures/analysis_pb_modules_panels.py` |
| Supplementary Fig. 11d | `10_doublet_reanalysis/rerun/scripts/figures/analysis_pb_modules_panels.py` |
| Supplementary Fig. 11e | `10_doublet_reanalysis/rerun/scripts/figures/plot_fig4b_cw_subcluster_steps.py` |
| Supplementary Fig. 11f | `10_doublet_reanalysis/rerun/scripts/figures/plot_fig4c_cw_subcluster_per_animal.py` |
| Supplementary Fig. 12a | `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_s11d_mixed_model.py` |
| Supplementary Fig. 12b | `10_doublet_reanalysis/rerun/scripts/figures/_S12_de_method_sensitivity.py` |
| Supplementary Fig. 12c | `10_doublet_reanalysis/rerun/scripts/figures/_S12_de_method_sensitivity.py` |
| Supplementary Fig. 12d | `10_doublet_reanalysis/rerun/scripts/figures/_S12_de_method_sensitivity.py` |
| Supplementary Fig. 13a | `10_doublet_reanalysis/rerun/scripts/figures/plot_s12a_cw_qc_corr.py` |
| Supplementary Fig. 13b | `10_doublet_reanalysis/rerun/scripts/figures/plot_s12b_cw_qc_models.py` |
| Supplementary Fig. 14a | `10_doublet_reanalysis/rerun/scripts/figures/plot_s22_gradient_panels.py` |
| Supplementary Fig. 14b | `10_doublet_reanalysis/rerun/scripts/figures/plot_s22_gradient_panels.py` |
| Supplementary Fig. 14c | `10_doublet_reanalysis/rerun/scripts/figures/plot_s22_gradient_panels.py` |
| Supplementary Fig. 14d | `10_doublet_reanalysis/rerun/scripts/figures/plot_s22_gradient_panels.py` |
| Supplementary Fig. 15a | `10_doublet_reanalysis/rerun/scripts/figures/_F4A_ranked_shift_universe_primary.py` |
| Supplementary Fig. 15b | `10_doublet_reanalysis/rerun/scripts/figures/_F4B_membership_PB50.py` |
| Supplementary Fig. 15c | `10_doublet_reanalysis/rerun/scripts/figures/_F4C_string_PB50.py` |
| Supplementary Fig. 16a | `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_s13a_overlap_136.py` |
| Supplementary Fig. 16b | `10_doublet_reanalysis/rerun/scripts/figures/plot_s13b_cw_down113_donor.py` |
| Supplementary Fig. 17a | `10_doublet_reanalysis/rerun/scripts/figures/_C1_enrichment_sensitivity.py` |
| Supplementary Fig. 17b | `10_doublet_reanalysis/rerun/scripts/figures/_C1_enrichment_sensitivity.py` |
| Supplementary Fig. 17c | `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_fig5c_string_136.py` |
| Supplementary Fig. 18a | `10_doublet_reanalysis/rerun/scripts/figures/_S15_scdrs_three_gwas.py` |
| Supplementary Fig. 18b | `10_doublet_reanalysis/rerun/scripts/figures/_S15_scdrs_three_gwas.py` |
| Supplementary Fig. 18c | `10_doublet_reanalysis/rerun/scripts/figures/_S15_scdrs_three_gwas.py` |
| Supplementary Fig. 18d | `10_doublet_reanalysis/rerun/scripts/figures/_S15_scdrs_three_gwas.py` |
| Supplementary Fig. 18e | `10_doublet_reanalysis/rerun/scripts/figures/_S15_scdrs_three_gwas.py` |
| Supplementary Fig. 19a | `10_doublet_reanalysis/rerun/scripts/figures/_A6_gandal_crossdisorder.py` |
| Supplementary Fig. 19b | `10_doublet_reanalysis/rerun/scripts/figures/_A6_gandal_crossdisorder.py` |
| Supplementary Fig. 20a | `10_doublet_reanalysis/rerun/scripts/figures/plot_S20_diff_heatmap.py` |
| Supplementary Fig. 20b | `10_doublet_reanalysis/rerun/scripts/figures/plot_S20_diff_heatmap.py` |
| Supplementary Fig. 20c | `10_doublet_reanalysis/rerun/scripts/figures/plot_S20_diff_heatmap.py` |
| Supplementary Fig. 20d | `10_doublet_reanalysis/rerun/scripts/figures/plot_S20_diff_heatmap.py` |
| Supplementary Fig. 20e | `10_doublet_reanalysis/rerun/scripts/figures/plot_S20_diff_heatmap.py` |
| Supplementary Fig. 20f | `10_doublet_reanalysis/rerun/scripts/figures/plot_S20_diff_heatmap.py` |
| Supplementary Fig. 21a | `10_doublet_reanalysis/rerun/scripts/figures/_S10AB_LR_dotplots.py` |
| Supplementary Fig. 21b | `10_doublet_reanalysis/rerun/scripts/figures/_S10AB_LR_dotplots.py` |
| Supplementary Fig. 22 | `10_doublet_reanalysis/rerun/scripts/figures/_F6_panels_PB50.ab2f4bee.py` |

## Random seeds set as literals in the scripts

Seeds passed through variables or command-line arguments (for example the AUCell seed sweep) are described in the Methods and in the scripts themselves.

| file | line | seed |
|---|---|---|
| `02_human_single_cell/dp140_gradient_vs_decline/analysis_dp140_gradient_vs_decline.py` | 39 | 20261013 |
| `02_human_single_cell/fctx_analysis_2026_06_12/pipeline.R` | 14 | 42 |
| `02_human_single_cell/full_reaudit_F_allen_htr2c/analysis_plot_htr2c_subclass.py` | 59 | 11 |
| `03_development_organoids/organoid_regional_reanalysis/joint_six_runs/composition.py` | 104 | 0 |
| `03_development_organoids/organoid_regional_reanalysis/joint_six_runs/composition.py` | 128 | 0 |
| `03_development_organoids/organoid_regional_reanalysis/joint_six_runs/composition.py` | 129 | 0 |
| `03_development_organoids/organoid_regional_reanalysis/joint_six_runs/composition.py` | 130 | 0 |
| `03_development_organoids/organoid_regional_reanalysis/joint_six_runs/composition.py` | 132 | 0 |
| `03_development_organoids/organoid_regional_reanalysis/project_to_braun.py` | 104 | 0 |
| `03_development_organoids/organoid_regional_reanalysis/project_to_braun.py` | 106 | 0 |
| `03_development_organoids/organoid_regional_reanalysis/project_to_braun.py` | 108 | 1 |
| `03_development_organoids/organoid_regional_reanalysis/project_to_braun.py` | 170 | 0 |
| `03_development_organoids/organoid_regional_reanalysis/rerun_noD84_step1.R` | 15 | 0 |
| `04_mouse_processing/htr2c_subcluster_umap/plot_subcluster_umap.py` | 26 | 0 |
| `05_mouse_differential/cellwise_primary/plot_fig3d_cw_down113_per_animal.py` | 11 | 1 |
| `05_mouse_differential/cellwise_primary/plot_fig4c_cw_subcluster_per_animal.py` | 19 | 3 |
| `05_mouse_differential/cellwise_primary/plot_v4_fig3c_cw_top12_per_mouse.py` | 21 | 3 |
| `05_mouse_differential/cellwise_primary/sv1_cw_full_3contrasts.R` | 8 | 42 |
| `05_mouse_differential/cellwise_primary/sv2_cw_loo_by_mouse.R` | 5 | 42 |
| `05_mouse_differential/cellwise_primary/sv3_cw136_mixed_model.R` | 10 | 42 |
| `05_mouse_differential/cellwise_primary/sv4_cw_by_celltype.R` | 6 | 42 |
| `05_mouse_differential/cellwise_primary_LA/_la_common.py` | 12 | 20260929 |
| `05_mouse_differential/figure_helpers/_F3_repro_check.R` | 6 | 42 |
| `05_mouse_differential/full_reaudit_K_pb_modules/analysis_pb_modules.py` | 102 | 1 |
| `05_mouse_differential/full_reaudit_audit_pb/analysis_audit_pb.py` | 450 | 20260903 |
| `05_mouse_differential/full_reaudit_audit_pb/analysis_audit_pb.py` | 451 | 20260904 |
| `05_mouse_differential/server_analysis_2026_06_12/pipeline.R` | 18 | 42 |
| `05_mouse_differential/server_analysis_2026_06_19/F3_repro_check.R` | 6 | 42 |
| `05_mouse_differential/server_analysis_2026_09_01/PassA3_mouse.R` | 3 | 42 |
| `05_mouse_differential/server_analysis_2026_09_01/PassA_123_de_methods.R` | 16 | 42 |
| `05_mouse_differential/server_analysis_2026_09_01/PassA_23_retry.R` | 12 | 42 |
| `06_gene_sets_genetics/cellwise_primary/plot_s13b_cw_down113_donor.py` | 10 | 2 |
| `06_gene_sets_genetics/cellwise_primary/plot_v4_fig5c_string_136.py` | 33 | 20260929 |
| `06_gene_sets_genetics/cellwise_primary_LB1/analysis_g13_go.py` | 22 | 3 |
| `06_gene_sets_genetics/cellwise_primary_LB1/analysis_g9_memberships.py` | 25 | 20260903 |
| `06_gene_sets_genetics/cellwise_primary_LB2/analysis_lb2_02_local_network_null.py` | 16 | 20260929 |
| `06_gene_sets_genetics/cellwise_primary_LD/analysis_G2_cellwise_class_tests.py` | 43 | 20260929 |
| `06_gene_sets_genetics/cellwise_primary_LD/analysis_G2_cellwise_class_tests.py` | 132 | 5 |
| `06_gene_sets_genetics/cellwise_primary_LD/analysis_G2_cellwise_class_tests.py` | 160 | 1 |
| `06_gene_sets_genetics/cellwise_primary_LD/analysis_G2_cellwise_class_tests.py` | 161 | 1 |
| `06_gene_sets_genetics/full_reaudit_B_expressed_universe/analysis_expressed_universe.py` | 63 | 20260903 |
| `06_gene_sets_genetics/mgi_strict_orthology/analysis_02_class_tests.py` | 31 | 11 |
| `06_gene_sets_genetics/mgi_strict_orthology/analysis_02_class_tests.py` | 94 | 5 |
| `06_gene_sets_genetics/mgi_strict_orthology/analysis_02_class_tests.py` | 124 | 11 |
| `06_gene_sets_genetics/mgi_strict_orthology/analysis_02_class_tests.py` | 125 | 11 |
| `06_gene_sets_genetics/mgi_strict_orthology/analysis_03_composition_overlaps.py` | 115 | 20260903 |
| `06_gene_sets_genetics/mgi_strict_orthology/run_analysis.py` | 70 | 5 |
| `06_gene_sets_genetics/mgi_strict_orthology/run_analysis.py` | 82 | 11 |
| `06_gene_sets_genetics/mgi_strict_orthology/run_analysis.py` | 103 | 11 |
| `06_gene_sets_genetics/mgi_strict_orthology/run_analysis.py` | 161 | 20261000 |
| `06_gene_sets_genetics/mgi_strict_orthology/run_analysis.py` | 210 | 20260903 |
| `06_gene_sets_genetics/mgi_strict_orthology/run_analysis.py` | 217 | 20260903 |
| `06_gene_sets_genetics/mgi_strict_orthology/run_analysis.py` | 228 | 20260903 |
| `06_gene_sets_genetics/scdrs_scz_bd/build_magma_control_sets.py` | 48 | 20261005 |
| `06_gene_sets_genetics/sysndd_sensitivity/analysis_sysndd_class_tests.py` | 33 | 20261104 |
| `06_gene_sets_genetics/sysndd_sensitivity/analysis_sysndd_class_tests.py` | 64 | 20261104 |
| `06_gene_sets_genetics/sysndd_sensitivity/analysis_sysndd_class_tests.py` | 271 | 5 |
| `06_gene_sets_genetics/velmeshev2019/rerun_mast_htr2c_subcluster.R` | 13 | 1 |
| `07_communication_regulons/cellchat_rerun/cellchat_one_genotype.R` | 31 | 1 |
| `07_communication_regulons/results_inventory_F6_SCENIC/F6_cross_species_fix.py` | 39 | 42 |
| `07_communication_regulons/server_analysis_2026_06_19/S11_cellchat_LR_dotplot.R` | 7 | 42 |
| `08_figures_tables/panels/_F2A_organoid_umap.66a201c9.py` | 96 | 0 |
| `08_figures_tables/panels/_F2A_organoid_umap.py` | 88 | 0 |
| `08_figures_tables/panels/_F3C_per_mouse_PB_top12.py` | 14 | 3 |
| `08_figures_tables/panels/_F4C_string_PB50.py` | 59 | 7 |
| `08_figures_tables/panels/_F7_subcluster_PB.py` | 54 | 3 |
| `08_figures_tables/panels/_S15_scdrs_three_gwas.0f534e2c.py` | 127 | 0 |
| `08_figures_tables/panels/_S15_scdrs_three_gwas.8d0f9009.py` | 128 | 0 |
| `08_figures_tables/panels/_S1F_fctx_umap.5397b9c4.py` | 54 | 0 |
| `08_figures_tables/panels/_S1F_fctx_umap.8f5cdec1.py` | 54 | 0 |
| `08_figures_tables/panels/_S1F_fctx_umap.cfc1bbb8.py` | 53 | 0 |
| `08_figures_tables/panels/_S1F_fctx_umap.eb7aa417.py` | 54 | 0 |
| `08_figures_tables/panels/_S2_mouse_umaps.py` | 17 | 0 |
| `08_figures_tables/panels/_S4DE_saturation.8ed10fee.py` | 49 | 20260909 |
| `08_figures_tables/panels/_S4DE_saturation.a184b72d.py` | 49 | 20260909 |
| `08_figures_tables/panels/_S4DE_saturation.bcd7bee0.py` | 49 | 20260909 |
| `08_figures_tables/supplementary_data_builders/build_source_data_b.py` | 497 | 20260909 |
| `08_figures_tables/supplementary_data_builders/build_source_data_b.py` | 613 | 20260909 |
| `08_figures_tables/supplementary_data_builders/sd4_b.py` | 126 | 3 |
| `08_figures_tables/supplementary_data_builders/sd4_e.py` | 257 | 20260929 |
| `08_figures_tables/supplementary_data_builders/sd4_f2.py` | 424 | 20261005 |
| `10_doublet_reanalysis/c1_comparison/tests/run_tests.py` | 101 | 20261021 |
| `10_doublet_reanalysis/rerun/scripts/02_human_single_cell/dp140_gradient_vs_decline/analysis_dp140_gradient_vs_decline.py` | 47 | 20261013 |
| `10_doublet_reanalysis/rerun/scripts/05_mouse_differential/cellwise_primary_LA/_la_common.py` | 19 | 20260929 |
| `10_doublet_reanalysis/rerun/scripts/05_mouse_differential/full_reaudit_K_pb_modules/analysis_pb_modules.py` | 116 | 1 |
| `10_doublet_reanalysis/rerun/scripts/05_mouse_differential/full_reaudit_audit_pb/analysis_audit_pb.py` | 490 | 20260903 |
| `10_doublet_reanalysis/rerun/scripts/05_mouse_differential/full_reaudit_audit_pb/analysis_audit_pb.py` | 491 | 20260904 |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/cellwise_primary_LB1/analysis_g13_go.py` | 29 | 3 |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/cellwise_primary_LB1/analysis_g9_memberships.py` | 32 | 20260903 |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/cellwise_primary_LB2/analysis_lb2_02_local_network_null.py` | 24 | 20260929 |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/cellwise_primary_LD/analysis_G2_cellwise_class_tests.py` | 51 | 20260929 |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/cellwise_primary_LD/analysis_G2_cellwise_class_tests.py` | 140 | 5 |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/cellwise_primary_LD/analysis_G2_cellwise_class_tests.py` | 168 | 1 |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/cellwise_primary_LD/analysis_G2_cellwise_class_tests.py` | 169 | 1 |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/full_reaudit_J_pseudobulk_primary/analysis_pseudobulk_primary.py` | 74 | 11 |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/full_reaudit_J_pseudobulk_primary/analysis_ranked_control_contrasts.py` | 18 | 5 |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/analysis_02_class_tests.py` | 31 | 11 |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/analysis_02_class_tests.py` | 102 | 5 |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/analysis_02_class_tests.py` | 132 | 11 |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/analysis_02_class_tests.py` | 133 | 11 |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/analysis_03_composition_overlaps.py` | 127 | 20260903 |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/run_analysis.py` | 78 | 5 |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/run_analysis.py` | 90 | 11 |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/run_analysis.py` | 111 | 11 |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/run_analysis.py` | 169 | 20261000 |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/run_analysis.py` | 218 | 20260903 |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/run_analysis.py` | 225 | 20260903 |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/run_analysis.py` | 236 | 20260903 |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 129 | 20261020 |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_b.py` | 134 | 3 |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_r22.py` | 691 | 20261020 |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_r22.py` | 694 | 20261020 |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_e.py` | 247 | 20260929 |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_f2.py` | 430 | 20261005 |
| `10_doublet_reanalysis/rerun/scripts/figures/_F3C_per_mouse_PB_top12.py` | 20 | 3 |
| `10_doublet_reanalysis/rerun/scripts/figures/_F4C_string_PB50.py` | 61 | 7 |
| `10_doublet_reanalysis/rerun/scripts/figures/_F7_subcluster_PB.py` | 64 | 3 |
| `10_doublet_reanalysis/rerun/scripts/figures/_S15_scdrs_three_gwas.py` | 145 | 0 |
| `10_doublet_reanalysis/rerun/scripts/figures/_S2_mouse_umaps.py` | 24 | 0 |
| `10_doublet_reanalysis/rerun/scripts/figures/analysis_pb_modules_panels.py` | 112 | 1 |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 962 | 7 |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 1021 | 0 |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 1022 | 0 |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 1051 | 0 |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_fig3d_cw_down113_per_animal.py` | 17 | 1 |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_fig4c_cw_subcluster_per_animal.52e2fa6a.py` | 25 | 3 |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_fig4c_cw_subcluster_per_animal.py` | 25 | 3 |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_s13b_cw_down113_donor.py` | 16 | 2 |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_subcluster_umap.py` | 32 | 0 |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_fig3c_cw_top12_per_mouse.py` | 27 | 3 |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_fig5c_string_136.py` | 40 | 20260929 |
| `10_doublet_reanalysis/rerun/scripts/new/M12e1_c2_mouse_diff.py` | 8 | 42 |
| `10_doublet_reanalysis/rerun/scripts/new/M12e1_c2_mouse_diff.py` | 16 | 42 |
| `10_doublet_reanalysis/rerun/tests/test_m00_w2_semantic.py` | 26 | 1 |
| `10_doublet_reanalysis/server_scripts/05_pseudobulk_deseq2_12animals.R` | 30 | 42 |
| `10_doublet_reanalysis/server_scripts/05_pseudobulk_edger_nebula_12animals.R` | 193 | 42 |
| `10_doublet_reanalysis/server_scripts/05_pseudobulk_edger_nebula_12animals.R` | 278 | 42 |
| `10_doublet_reanalysis/server_scripts/05_pseudobulk_edger_nebula_12animals.R` | 328 | 42 |
| `10_doublet_reanalysis/server_scripts/downstream/L00_preflight.R` | 32 | 20261021 |
| `10_doublet_reanalysis/server_scripts/downstream/L04old8_edger_nebula_8animals.R` | 33 | 42 |
| `10_doublet_reanalysis/server_scripts/downstream/L04old8_edger_nebula_8animals.R` | 77 | 42 |
| `10_doublet_reanalysis/server_scripts/downstream/L04old8_edger_nebula_8animals.R` | 105 | 42 |
| `10_doublet_reanalysis/server_scripts/downstream/cellchat/S11_cellchat_LR_dotplot.R` | 17 | 42 |
| `10_doublet_reanalysis/server_scripts/downstream/cellchat/cellchat_merge_export.R` | 44 | 1 |
| `10_doublet_reanalysis/server_scripts/downstream/cellchat/cellchat_one_genotype.R` | 36 | 1 |
| `10_doublet_reanalysis/server_scripts/downstream/cellchat/cellchat_one_genotype.R` | 56 | 1 |
| `10_doublet_reanalysis/server_scripts/downstream/cellwise/sv1_cw_full_3contrasts.R` | 10 | 42 |
| `10_doublet_reanalysis/server_scripts/downstream/cellwise/sv2_cw_loo_by_mouse.R` | 15 | 42 |
| `10_doublet_reanalysis/server_scripts/downstream/cellwise/sv3_cw136_mixed_model.R` | 29 | 42 |
| `10_doublet_reanalysis/server_scripts/downstream/cellwise/sv4_cw_by_celltype.R` | 26 | 42 |
| `10_doublet_reanalysis/server_scripts/downstream/scenic/L11_scenic_aucell.sh` | 3 | 20261020 |
| `10_doublet_reanalysis/server_scripts/downstream/scenic/L11_scenic_aucell.sh` | 11 | 20261020 |
| `10_doublet_reanalysis/server_scripts/downstream/trx40/T03_build_sets.py` | 9 | 20261005 |
| `10_doublet_reanalysis/server_scripts/downstream/trx40/T03_build_sets.py` | 92 | 20261005 |

## License

MIT (LICENSE).
