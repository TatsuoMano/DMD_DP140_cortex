# Edits made to the copied scripts

The files are copies of the project files named in MANIFEST.tsv (`source_in_project`), with four kinds of edit. (1) Absolute paths
of the analysis servers and of the local workstation were replaced by environment variables (first table). (2) Wording edits
(816 lines in 229 files, listed in the last table by kind): names of internal audit folders in paths and comments, references to
review records and to the review tooling, wording-pass, manuscript-round and review remarks, the journal's name, another project's
name, local tool paths and logs, host and machine names, a temporary path, two sentences of a report and a comment on how an
analysis was commissioned, internal decision labels and references to working documents of the organoid reanalysis, and Japanese
comments translated into English. (3) 134 lines of a sensitivity analysis that is not part of the article were removed from
6 files (its sheet builder, changelog entries and configuration rows; kind 'removed: analysis outside the article' in the last table).
(4) The header comments or docstrings of 6 scripts of the organoid reanalysis, working notes in Japanese, were
rewritten as English descriptions of the method (inputs, procedure, outputs); the last table gives the source line range of each
rewritten block (kind 'header rewritten as an English method description'). No other line was changed.
Set the variables before running a script.

| variable | stands for |
|---|---|
| `AUCELL_ROOT` | idiopathic-ASD reference (Velmeshev et al. 2019) analysis folder on the second analysis server |
| `DMD_ROOT` | project root on the local workstation (Analysis/, Manuscript/) |
| `DMD_SCI3_ROOT` | mouse sci-RNA-seq3 project folder on the Linux analysis server |
| `DMD_SERVER_ROOT` | DMD analysis folder in the home directory of an analysis server |
| `ISOFORM_BRAIN_ROOT` | long-read processing folder of the FCtx1/FCtx2 PacBio data on the Linux analysis server |
| `ISOFORM_BRAIN_TRX_ROOT` | FCtx short-read and Nanopore folder on the second analysis server |
| `LOCAL_HOME` | home directory of the local workstation (any other path) |
| `ORGANOID_JOINT_ROOT` | working folder of the joint processing of the six cerebral organoid runs (holds results/ and scripts/annotation.tsv) |
| `ORGANOID_LR_ROOT` | cerebral organoid long-read folder on the Linux analysis server |
| `SCI3_PIPELINE_ROOT` | the sci-RNA-seq3 processing pipeline (shared application folder) |
| `SERVER_HOME` | home directory on an analysis server (any other path) |
| `SERVER_MNT` | any other server mount point |

How the replacement was written in each language:

- shell: `/mnt/HDD1/sciRNA-seq3_DMD_20251006/x` became `${DMD_SCI3_ROOT}/x`.
- R: a string literal `"/mnt/.../x"` became `paste0(Sys.getenv("VAR"), "/x")`; comments were written as in shell.
- Python: a string became `(os.environ["VAR"] + "/x")`, an f-string received `{os.environ['VAR']}`, a literal joined to its neighbour by implicit concatenation received an explicit `+`, and `import os` was added where the module did not import it; comments and docstrings were written as in shell.
- R Markdown notebooks, Jupyter notebooks and text files: the prefix was written as `${VAR}` as in shell. These files do not expand the variable; set the path in the notebook before running it.

Checks after editing: every Python file parses (`ast.parse`), every R file parses (`parse()` in R 4.3.2 on the Linux analysis server), every shell file passes `bash -n`, and every notebook is valid JSON.

Files edited: 280; replacements: 613; `import os` added: 16.

| file | line (source numbering) | replaced prefix | variable | note |
|---|---|---|---|---|
| `04_mouse_processing/sci3_project/020_sci3_main.sh` | 8 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `04_mouse_processing/sci3_project/020_sci3_main.sh` | 25 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `04_mouse_processing/sci3_project/020_sci3_main.sh` | 28 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `04_mouse_processing/sci3_project/020_sci3_main.sh` | 34 | `${SCI3_PIPELINE_ROOT}` | `SCI3_PIPELINE_ROOT` |  |
| `05_mouse_differential/server_analysis_2026_06_19/F3_repro_check.R` | 7 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | R string |
| `05_mouse_differential/figure_helpers/_F3_repro_check.R` | 7 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | R string |
| `05_mouse_differential/cellwise_primary/_common.R` | 6 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | R string |
| `05_mouse_differential/server_analysis_2026_06_12/pipeline.R` | 20 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | R string |
| `05_mouse_differential/server_analysis_2026_06_12/pipeline.R` | 116 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | R string |
| `05_mouse_differential/server_analysis_2026_09_01/PassA_123_de_methods.R` | 18 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | R string |
| `05_mouse_differential/server_analysis_2026_09_01/PassA_23_retry.R` | 14 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | R string |
| `05_mouse_differential/full_reaudit_K_pb_modules/pb_modules.R` | 6 | `${SERVER_MNT}/` | `SERVER_MNT` | R string |
| `05_mouse_differential/full_reaudit_K_pb_modules/pb_top12_per_mouse.R` | 4 | `${SERVER_MNT}/` | `SERVER_MNT` | R string |
| `03_development_organoids/reaudit_2026_09_03/pn_extra_genes.R` | 3 | `${SERVER_MNT}/` | `SERVER_MNT` | R string |
| `04_mouse_processing/full_reaudit_L_panel_data/extract_panel_data.R` | 6 | `${ISOFORM_BRAIN_TRX_ROOT}` | `ISOFORM_BRAIN_TRX_ROOT` | R string |
| `04_mouse_processing/full_reaudit_L_panel_data/extract_panel_data.R` | 17 | `${SERVER_MNT}/` | `SERVER_MNT` | R string |
| `04_mouse_processing/full_reaudit_L_panel_data/extract_panel_data.R` | 24 | `${AUCELL_ROOT}` | `AUCELL_ROOT` | R string |
| `04_mouse_processing/htr2c_subcluster_umap/subcluster_umap.R` | 10 | `${SERVER_MNT}/` | `SERVER_MNT` | R string |
| `04_mouse_processing/htr2c_subcluster_umap/plot_subcluster_umap.py` | 11 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `05_mouse_differential/cellwise_primary/plot_v4_fig3b_cw_volcano.py` | 18 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `05_mouse_differential/cellwise_primary/plot_v4_fig3c_cw_top12_per_mouse.py` | 15 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `05_mouse_differential/cellwise_primary/plot_v4_s10c_cw_vsWT_volcanos.py` | 16 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `05_mouse_differential/cellwise_primary/plot_v4_s10e_cw_3set.py` | 16 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `05_mouse_differential/cellwise_primary/plot_v4_s10d_cw_vs_pb_log2fc.py` | 19 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `05_mouse_differential/cellwise_primary/plot_v4_s10f_cw_loo.py` | 18 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `05_mouse_differential/cellwise_primary/plot_v4_s10b_celltype_landscape.py` | 26 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `05_mouse_differential/cellwise_primary/plot_v4_s19a_pb_volcano.py` | 18 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `05_mouse_differential/cellwise_primary/plot_v4_s11d_mixed_model.py` | 19 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `09_shared/cellwise_primary/plot_fb_common.py` | 9 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `05_mouse_differential/cellwise_primary_LA/_la_common.py` | 4 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `05_mouse_differential/cellwise_primary_LA/_la_common.py` | 3 | `(import)` | `os` | added 'import os' for os.environ |
| `05_mouse_differential/cellwise_primary_LD/analysis_G16_step_decomposition.py` | 22 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `05_mouse_differential/full_reaudit_K_pb_modules/analysis_pb_modules.py` | 91 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `04_mouse_processing/pt_ct_markers/analysis_pt_ct_markers.R` | 9 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | R string |
| `04_mouse_processing/pt_ct_markers/analysis_pt_ct_markers.R` | 10 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | R string |
| `01_long_read/pacbio_isoform_brain/011_downlord_LR.sh` | 2 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `01_long_read/pacbio_isoform_brain/011_downlord_LR.sh` | 48 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `01_long_read/pacbio_isoform_brain/060_mapping.sh` | 5 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `01_long_read/pacbio_isoform_brain/060_mapping.sh` | 20 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `02_human_single_cell/fctx_shortread/030_SR_annotation.Rmd` | 30 | `${ISOFORM_BRAIN_TRX_ROOT}` | `ISOFORM_BRAIN_TRX_ROOT` | notebook or text: written as ${VAR} |
| `02_human_single_cell/fctx_shortread/030_SR_annotation.Rmd` | 31 | `${ISOFORM_BRAIN_TRX_ROOT}` | `ISOFORM_BRAIN_TRX_ROOT` | notebook or text: written as ${VAR} |
| `02_human_single_cell/fctx_shortread/030_SR_annotation.Rmd` | 103 | `${ISOFORM_BRAIN_TRX_ROOT}` | `ISOFORM_BRAIN_TRX_ROOT` | notebook or text: written as ${VAR} |
| `02_human_single_cell/fctx_shortread/030_SR_annotation.Rmd` | 403 | `${ISOFORM_BRAIN_TRX_ROOT}` | `ISOFORM_BRAIN_TRX_ROOT` | notebook or text: written as ${VAR} |
| `02_human_single_cell/fctx_analysis_2026_06_12/pipeline.R` | 19 | `${ISOFORM_BRAIN_TRX_ROOT}` | `ISOFORM_BRAIN_TRX_ROOT` | R string |
| `02_human_single_cell/fctx_analysis_2026_06_12/pipeline.R` | 20 | `${AUCELL_ROOT}` | `AUCELL_ROOT` | R string |
| `02_human_single_cell/fctx_analysis_2026_06_12/pipeline.R` | 21 | `${AUCELL_ROOT}` | `AUCELL_ROOT` | R string |
| `02_human_single_cell/fctx_analysis_2026_06_12/pipeline.R` | 22 | `${ISOFORM_BRAIN_TRX_ROOT}` | `ISOFORM_BRAIN_TRX_ROOT` | R string |
| `02_human_single_cell/server_analysis_fctx_results/_rebuild_FCtx1_celltype_table.py` | 16 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `02_human_single_cell/server_analysis_fctx_results/_rebuild_FCtx1_celltype_table.py` | 14 | `(import)` | `os` | added 'import os' for os.environ |
| `01_long_read/full_reaudit_N_fctx_ont/ont_dmd_pipeline_v3.sh` | 17 | `${ISOFORM_BRAIN_TRX_ROOT}` | `ISOFORM_BRAIN_TRX_ROOT` |  |
| `01_long_read/full_reaudit_N_fctx_ont/ont_dmd_pipeline_v3.sh` | 18 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `01_long_read/full_reaudit_N_fctx_ont/pacbio_dmd_pipeline.sh` | 5 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `01_long_read/full_reaudit_N_fctx_ont/pacbio_dmd_pipeline.sh` | 12 | `${ISOFORM_BRAIN_TRX_ROOT}` | `ISOFORM_BRAIN_TRX_ROOT` |  |
| `01_long_read/full_reaudit_N_fctx_ont/pacbio_dmd_pipeline.sh` | 13 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `01_long_read/full_reaudit_N_fctx_ont/pacbio_dmd_pipeline.sh` | 14 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `01_long_read/full_reaudit_N_fctx_ont/pacbio_dmd_pipeline.sh` | 15 | `${ISOFORM_BRAIN_TRX_ROOT}` | `ISOFORM_BRAIN_TRX_ROOT` |  |
| `01_long_read/full_reaudit_N_fctx_ont/verify_ont_completeness.sh` | 8 | `${ISOFORM_BRAIN_TRX_ROOT}` | `ISOFORM_BRAIN_TRX_ROOT` |  |
| `01_long_read/full_reaudit_N_fctx_ont/analysis_technology_comparison.py` | 18 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `02_human_single_cell/full_reaudit_N_fctx_ont/analysis_htr2c_within_layer.py` | 15 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `01_long_read/full_reaudit_N_fctx_ont/analysis_ont_calls_qc.py` | 19 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `01_long_read/full_reaudit_N_fctx_ont/analysis_ont_final.py` | 16 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `02_human_single_cell/full_reaudit_N_fctx_ont/analysis_dp140_hierarchy.py` | 12 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `01_long_read/full_reaudit_N_fctx_ont/verify_percell2.py` | 11 | `${ISOFORM_BRAIN_ROOT}` | `ISOFORM_BRAIN_ROOT` | Python f-string |
| `01_long_read/full_reaudit_N_fctx_ont/verify_filtertest.py` | 10 | `${ISOFORM_BRAIN_ROOT}` | `ISOFORM_BRAIN_ROOT` | Python f-string |
| `01_long_read/full_reaudit_N_fctx_ont/verify_dist.py` | 15 | `${ISOFORM_BRAIN_ROOT}` | `ISOFORM_BRAIN_ROOT` | Python f-string |
| `01_long_read/full_reaudit_N_fctx_ont/verify_dist.py` | 4 | `(import)` | `os` | added 'import os' for os.environ |
| `02_human_single_cell/full_reaudit_N_fctx_ont/fctx_deep_subcluster.R` | 10 | `${ISOFORM_BRAIN_TRX_ROOT}` | `ISOFORM_BRAIN_TRX_ROOT` | R string |
| `02_human_single_cell/full_reaudit_N_fctx_ont/fctx_deep_subcluster.R` | 11 | `${ISOFORM_BRAIN_TRX_ROOT}` | `ISOFORM_BRAIN_TRX_ROOT` | R string |
| `02_human_single_cell/full_reaudit_M_fctx2_depth/fctx_shortread_depth.R` | 3 | `${ISOFORM_BRAIN_TRX_ROOT}` | `ISOFORM_BRAIN_TRX_ROOT` | R string |
| `02_human_single_cell/full_reaudit_M_fctx2_depth/fctx_shortread_depth.R` | 9 | `${ISOFORM_BRAIN_TRX_ROOT}` | `ISOFORM_BRAIN_TRX_ROOT` | R string |
| `01_long_read/full_reaudit_M_fctx2_depth/fctx_longread_depth.sh` | 5 | `${ISOFORM_BRAIN_TRX_ROOT}` | `ISOFORM_BRAIN_TRX_ROOT` |  |
| `01_long_read/full_reaudit_M_fctx2_depth/fctx_longread_depth.sh` | 6 | `${ISOFORM_BRAIN_TRX_ROOT}` | `ISOFORM_BRAIN_TRX_ROOT` |  |
| `02_human_single_cell/lookup/g1_L1_layer_step_refit.py` | 12 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `02_human_single_cell/lookup/g1_L1_layer_step_refit.py` | 10 | `(import)` | `os` | added 'import os' for os.environ |
| `02_human_single_cell/r4_recompute/analysis_umi_adjusted_layer_or.py` | 20 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `02_human_single_cell/full_reaudit/audit_human_organoid.py` | 25 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `02_human_single_cell/full_reaudit/audit_human_organoid.py` | 10 | `(import)` | `os` | added 'import os' for os.environ |
| `02_human_single_cell/full_reaudit_F_allen_htr2c/extract_genes.py` | 62 | `${SERVER_MNT}/` | `SERVER_MNT` | Python string |
| `02_human_single_cell/full_reaudit_F_allen_htr2c/extract_genes.py` | 67 | `${SERVER_MNT}/` | `SERVER_MNT` | Python string |
| `02_human_single_cell/full_reaudit_F_allen_htr2c/aggregate_htr2c.py` | 29 | `${SERVER_MNT}/` | `SERVER_MNT` | Python string |
| `02_human_single_cell/full_reaudit_F_allen_htr2c/analysis_plot_htr2c_subclass.py` | 79 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `03_development_organoids/organoid_longread/cellranger.sh` | 8 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `03_development_organoids/organoid_longread/030_long-read_organoid.Rmd` | 12 | `${ISOFORM_BRAIN_TRX_ROOT}` | `ISOFORM_BRAIN_TRX_ROOT` | notebook or text: written as ${VAR} |
| `03_development_organoids/organoid_longread/030_long-read_organoid.Rmd` | 241 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | notebook or text: written as ${VAR} |
| `03_development_organoids/organoid_longread/030_long-read_organoid.Rmd` | 250 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | notebook or text: written as ${VAR} |
| `03_development_organoids/organoid_longread/030_long-read_organoid.Rmd` | 261 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | notebook or text: written as ${VAR} |
| `03_development_organoids/organoid_longread/030_long-read_organoid.Rmd` | 271 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | notebook or text: written as ${VAR} |
| `03_development_organoids/organoid_longread/030_long-read_organoid.Rmd` | 281 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | notebook or text: written as ${VAR} |
| `03_development_organoids/organoid_longread/030_long-read_organoid.Rmd` | 319 | `${SERVER_MNT}/` | `SERVER_MNT` | notebook or text: written as ${VAR} |
| `03_development_organoids/organoid_longread/040_scisorseqr.Rmd` | 28 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | notebook or text: written as ${VAR} |
| `03_development_organoids/organoid_longread/04_tag_read_fastq.py` | 7 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | Python string |
| `03_development_organoids/organoid_longread/04_tag_read_fastq.py` | 11 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | Python string |
| `03_development_organoids/organoid_longread/060_mapping.sh` | 8 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `03_development_organoids/organoid_longread/split_bam_single_cell.py` | 12 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | Python string |
| `03_development_organoids/results_inventory_F2_organoid_annotation/F2_annotation_script.R` | 7 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | R string |
| `03_development_organoids/results_inventory_F2_organoid_annotation/F2_final_annotation_script.R` | 7 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | R string |
| `03_development_organoids/full_reaudit_L_panel_data/export_organoid_umap.R` | 4 | `${SERVER_MNT}/` | `SERVER_MNT` | comment |
| `03_development_organoids/full_reaudit_L_panel_data/export_organoid_umap.R` | 6 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | R string |
| `03_development_organoids/full_reaudit_L_panel_data/export_organoid_umap.R` | 7 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | R string |
| `03_development_organoids/lookup/L9_organoid_htr2c_by_cluster_stage.R` | 6 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | comment |
| `03_development_organoids/lookup/L9_organoid_htr2c_by_cluster_stage.R` | 8 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | comment |
| `03_development_organoids/lookup/L9_organoid_htr2c_by_cluster_stage.R` | 12 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | R string |
| `03_development_organoids/lookup/L9_organoid_cluster_by_stage.py` | 14 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `02_human_single_cell/dp140_gradient_vs_decline/analysis_dp140_gradient_vs_decline.py` | 35 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `02_human_single_cell/dp140_gradient_vs_decline/plot_s22_gradient_panels.py` | 26 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/supplementary_data_builders/build_supp_data_A.py` | 27 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `06_gene_sets_genetics/cellwise_primary_LD/analysis_G2_cellwise_class_tests.py` | 34 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `06_gene_sets_genetics/cellwise_primary/plot_v4_fig5a_cw_class_shift_universe.py` | 27 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `06_gene_sets_genetics/mgi_strict_orthology/analysis_00_orthology_map.py` | 40 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `06_gene_sets_genetics/mgi_strict_orthology/analysis_01_reference_sets.py` | 22 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `06_gene_sets_genetics/enrichment_rebuild/analysis_rebuild_enrichment_family.py` | 25 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `06_gene_sets_genetics/mgi_strict_orthology/analysis_02_class_tests.py` | 51 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `06_gene_sets_genetics/r4_recompute/analysis_bh_five_classes.py` | 16 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `06_gene_sets_genetics/mgi_strict_orthology/analysis_03_composition_overlaps.py` | 27 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `06_gene_sets_genetics/mgi_strict_orthology/analysis_04_gandal.py` | 32 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `06_gene_sets_genetics/cellwise_primary_LB1/_lb1_common.py` | 12 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `06_gene_sets_genetics/cellwise_primary/plot_v4_fig5b_membership_136.py` | 20 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `06_gene_sets_genetics/cellwise_primary/plot_v4_s13a_overlap_136.py` | 19 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `06_gene_sets_genetics/cellwise_primary/plot_v4_fig5c_string_136.py` | 25 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `06_gene_sets_genetics/velmeshev2019/autism_scRNA.Rmd` | 28 | `${SERVER_MNT}/` | `SERVER_MNT` | notebook or text: written as ${VAR} |
| `07_communication_regulons/lookup_L20_scenic_commands/F6_production_mouse_as_logged.sh` | 11 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `07_communication_regulons/lookup_L20_scenic_commands/F6_production_mouse_as_logged.sh` | 18 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `07_communication_regulons/lookup_L20_scenic_commands/F6_production_mouse_as_logged.sh` | 29 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `07_communication_regulons/lookup_L20_scenic_commands/F6_production_mouse_as_logged.sh` | 40 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `07_communication_regulons/lookup_L20_scenic_commands/F6_production_mouse_as_logged.sh` | 47 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `07_communication_regulons/lookup_L20_scenic_commands/F6_production_mouse_as_logged.sh` | 55 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `07_communication_regulons/lookup_L20_scenic_commands/F6_production_mouse_as_logged.sh` | 56 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `07_communication_regulons/lookup_L20_scenic_commands/F6_production_human_as_logged.sh` | 10 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `07_communication_regulons/lookup_L20_scenic_commands/F6_production_human_as_logged.sh` | 17 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `07_communication_regulons/lookup_L20_scenic_commands/F6_production_human_as_logged.sh` | 25 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `07_communication_regulons/lookup_L20_scenic_commands/F6_production_human_as_logged.sh` | 31 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `07_communication_regulons/lookup_L20_scenic_commands/F6_production_human_as_logged.sh` | 36 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `07_communication_regulons/lookup_L20_scenic_commands/F6_production_human_as_logged.sh` | 37 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `07_communication_regulons/lookup_L20_scenic_commands/F6_production_human_as_logged.sh` | 38 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `07_communication_regulons/results_inventory_F6_SCENIC/F6_cross_species_fix.py` | 7 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | Python string |
| `07_communication_regulons/results_inventory_F6_SCENIC/F6_cross_species_fix.py` | 8 | `${SERVER_MNT}/` | `SERVER_MNT` | Python string |
| `07_communication_regulons/results_inventory_F6_SCENIC/F6_cross_species_fix.py` | 9 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | Python string |
| `07_communication_regulons/results_inventory_F6_SCENIC/F6_cross_species_fix.py` | 1 | `(import)` | `os` | added 'import os' for os.environ |
| `07_communication_regulons/crossspecies_mgi/analysis_mgi_crossspecies.py` | 18 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `07_communication_regulons/scenic_power/analysis_scenic_power.py` | 20 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `07_communication_regulons/regulon_depth/analysis_regulon_depth.py` | 5 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | comment |
| `07_communication_regulons/cellwise_primary_LC/analysis_lc_regulon_cellwise.py` | 22 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `07_communication_regulons/cellwise_primary_LC/analysis_lc_regulon_cellwise.py` | 14 | `(import)` | `os` | added 'import os' for os.environ |
| `07_communication_regulons/cellwise_primary_LC/analysis_lc_target_overlap.py` | 22 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `07_communication_regulons/cellwise_primary_LC/analysis_lc_target_overlap.py` | 16 | `(import)` | `os` | added 'import os' for os.environ |
| `07_communication_regulons/cellwise_primary/plot_v4_fig7a_regulon_cellwise.py` | 15 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `07_communication_regulons/cellwise_primary/plot_v4_fig7b_targets_136.py` | 24 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `06_gene_sets_genetics/scdrs_scz_bd/build_magma_control_sets.py` | 19 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `06_gene_sets_genetics/r4_unverifiable/scdrs_contrib_depth.py` | 5 | `${DMD_SERVER_ROOT}` | `DMD_SERVER_ROOT` | Python string |
| `06_gene_sets_genetics/r4_unverifiable/scdrs_contrib_depth.py` | 1 | `(import)` | `os` | added 'import os' for os.environ |
| `07_communication_regulons/cellchat_rerun/cellchat_one_genotype.R` | 23 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | R string |
| `07_communication_regulons/cellchat_rerun/cellchat_one_genotype.R` | 24 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | R string |
| `07_communication_regulons/cellchat_rerun/cellchat_one_genotype.R` | 25 | `${SERVER_HOME}/` | `SERVER_HOME` | R string |
| `07_communication_regulons/cellchat_rerun/cellchat_merge_export.R` | 6 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | R string |
| `07_communication_regulons/cellchat_rerun/cellchat_merge_export.R` | 7 | `${SERVER_HOME}/` | `SERVER_HOME` | R string |
| `07_communication_regulons/cellchat_rerun/validate_rerun.py` | 18 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `07_communication_regulons/server_analysis_2026_06_19/S11_cellchat_LR_dotplot.R` | 8 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | R string |
| `04_mouse_processing/mouse_genetic_background/allele_pileup_per_animal.sh` | 6 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `04_mouse_processing/mouse_genetic_background/allele_pileup_per_animal.sh` | 8 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | inside single quotes: not expanded by the shell; set the path before running |
| `04_mouse_processing/mouse_genetic_background/allele_pileup_per_animal.sh` | 13 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `04_mouse_processing/mouse_genetic_background/allele_pileup_by_chr.sh` | 7 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `04_mouse_processing/mouse_genetic_background/allele_pileup_chr4_split.sh` | 17 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `04_mouse_processing/mouse_genetic_background/pb_all_nuclei_positions.R` | 6 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | R string |
| `04_mouse_processing/mouse_genetic_background/pb_per_animal_segment_genes.R` | 6 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | R string |
| `08_figures_tables/supplementary_data_builders/build_source_data_a.py` | 32 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/supplementary_data_builders/build_source_data_b.py` | 33 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/supplementary_data_builders/build_source_data_c.py` | 30 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/supplementary_data_builders/build_supp_data_B.py` | 22 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/supplementary_data_builders/build_source_data_v4.py` | 26 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/supplementary_data_builders/sd4_common.py` | 17 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_A3_tenm_adgrl.py` | 44 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_A6_gandal_crossdisorder.py` | 36 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_A6_gandal_crossdisorder.py` | 39 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_A6_gandal_crossdisorder.py` | 43 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_A6_gandal_crossdisorder.py` | 51 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_A6_gandal_crossdisorder.py` | 66 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_B2_brainspan_PB.py` | 23 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_B2_brainspan_PB.py` | 24 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_B2_brainspan_PB.py` | 25 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_B2_brainspan_PB.py` | 48 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_B2_brainspan_PB.py` | 152 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_C1_enrichment_sensitivity.6fab3902.py` | 50 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_C1_enrichment_sensitivity.6fab3902.py` | 53 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_C1_enrichment_sensitivity.6fab3902.py` | 55 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_C1_enrichment_sensitivity.6fab3902.py` | 62 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_C1_enrichment_sensitivity.6fab3902.py` | 65 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_C1_enrichment_sensitivity.6fab3902.py` | 67 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_C1_enrichment_sensitivity.6fab3902.py` | 70 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_C1_enrichment_sensitivity.6fab3902.py` | 72 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_C1_enrichment_sensitivity.cfc81946.py` | 50 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_C1_enrichment_sensitivity.cfc81946.py` | 53 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_C1_enrichment_sensitivity.cfc81946.py` | 55 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_C1_enrichment_sensitivity.cfc81946.py` | 62 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_C1_enrichment_sensitivity.cfc81946.py` | 65 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_C1_enrichment_sensitivity.cfc81946.py` | 67 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_C1_enrichment_sensitivity.cfc81946.py` | 70 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_C1_enrichment_sensitivity.cfc81946.py` | 72 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F1B_umap_htr2c.py` | 8 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F1CDEF_deep_layer_panels.a3deee0a.py` | 26 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F1CDEF_deep_layer_panels.b3f6248a.py` | 26 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F1C_celltype_rate.py` | 21 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F1_panels_DE.py` | 28 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F1_panels_DE.py` | 29 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F1_panels_DE.py` | 10 | `(import)` | `os` | added 'import os' for os.environ |
| `08_figures_tables/panels/_F2A_organoid_umap.py` | 29 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F2B_marker_dotplot.py` | 18 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F2C_dp140_by_timepoint.py` | 29 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F3C_per_mouse_PB_top12.py` | 8 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F4A_ranked_shift_universe_primary.py` | 26 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F4B_membership_PB50.py` | 24 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F4C_string_PB50.py` | 20 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F4C_string_PB50.py` | 4 | `(import)` | `os` | added 'import os' for os.environ |
| `08_figures_tables/panels/_F5A_cellchat_receiver.py` | 16 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F6_panels_PB50.38c43b28.py` | 33 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F6_panels_PB50.38c43b28.py` | 35 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F6_panels_PB50.38c43b28.py` | 40 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F6_panels_PB50.38c43b28.py` | 41 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F6_panels_PB50.38c43b28.py` | 70 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F6_panels_PB50.38c43b28.py` | 71 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F6_panels_PB50.38c43b28.py` | 17 | `(import)` | `os` | added 'import os' for os.environ |
| `08_figures_tables/panels/_F6_panels_PB50.adc74128.py` | 33 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F6_panels_PB50.adc74128.py` | 35 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F6_panels_PB50.adc74128.py` | 40 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F6_panels_PB50.adc74128.py` | 41 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F6_panels_PB50.adc74128.py` | 70 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F6_panels_PB50.adc74128.py` | 71 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F6_panels_PB50.adc74128.py` | 17 | `(import)` | `os` | added 'import os' for os.environ |
| `08_figures_tables/panels/_F7_subcluster_PB.py` | 13 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S10AB_LR_dotplots.27f89362.py` | 14 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S10AB_LR_dotplots.3bddb48a.py` | 14 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S12_de_method_sensitivity.f3a0ac74.py` | 26 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S12_de_method_sensitivity.f5e3372f.py` | 26 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S13S14S15_supp_panels.44fdab78.py` | 30 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S13S14S15_supp_panels.67166028.py` | 30 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S13S14S15_supp_panels.82220b71.py` | 30 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S15_scdrs_three_gwas.0f534e2c.py` | 33 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S15_scdrs_three_gwas.8d0f9009.py` | 33 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S17_dataset_coverage.9a76eb48.py` | 21 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S17_dataset_coverage.f7a8c99a.py` | 21 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S1AB_locus_coverage.py` | 22 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S1C_isoform_rates.py` | 25 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S1D_isoform_composition.py` | 27 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S1E_dp140_zoom.py` | 24 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S1F_fctx_umap.8f5cdec1.py` | 20 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S1F_fctx_umap.cfc1bbb8.py` | 20 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S2_mouse_umaps.py` | 15 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S3F_per_mouse_pn_counts.py` | 12 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S4DE_saturation.8ed10fee.py` | 34 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S4DE_saturation.a184b72d.py` | 34 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S9C_dmd_exon_profile.py` | 17 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_UMAP_pair.4254c3f7.py` | 24 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_UMAP_pair.6a240c7b.py` | 24 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_UMAP_pair.6eeade04.py` | 24 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_generate_cellchat_integration.py` | 26 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_generate_cellchat_integration.py` | 27 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_generate_cellchat_integration.py` | 7 | `(import)` | `os` | added 'import os' for os.environ |
| `08_figures_tables/panels/_F1C_celltype_rate.d9ba41c8.py` | 21 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F2C_dp140_by_timepoint.1576dc74.py` | 29 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S17_dataset_coverage.5b3e1352.py` | 21 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S1C_isoform_rates.2060a5d3.py` | 25 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S1D_isoform_composition.f1be5c92.py` | 27 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S1E_dp140_zoom.4f91c1e4.py` | 24 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S1F_fctx_umap.5397b9c4.py` | 20 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S9C_dmd_exon_profile.7ea23172.py` | 17 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_UMAP_pair.f1cdf7fc.py` | 24 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/server_scripts/00_probe_inputs.R` | 9 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | comment |
| `10_doublet_reanalysis/server_scripts/05_pseudobulk_deseq2_12animals.R` | 51 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | R string |
| `10_doublet_reanalysis/server_scripts/05_pseudobulk_edger_nebula_12animals.R` | 99 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | R string |
| `10_doublet_reanalysis/server_scripts/_common.R` | 4 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | comment |
| `10_doublet_reanalysis/server_scripts/_common.R` | 9 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | R string |
| `10_doublet_reanalysis/server_scripts/_common.R` | 26 | `${DMD_SERVER_ROOT}` | `DMD_SERVER_ROOT` | R string |
| `10_doublet_reanalysis/server_scripts/_notify.sh` | 43 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/server_scripts/downstream/L13_geo_export_processed.R` | 33 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | R string |
| `10_doublet_reanalysis/server_scripts/downstream/_dr_env.R` | 39 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | R string |
| `10_doublet_reanalysis/server_scripts/downstream/background/L14_allele_pileup.sh` | 39 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/server_scripts/downstream/background/L14_allele_pileup.sh` | 42 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `10_doublet_reanalysis/server_scripts/downstream/cellchat/cellchat_merge_export.R` | 6 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | comment |
| `10_doublet_reanalysis/server_scripts/downstream/cellchat/cellchat_one_genotype.R` | 18 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | comment |
| `10_doublet_reanalysis/server_scripts/downstream/cellwise/_common.R` | 14 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | comment |
| `10_doublet_reanalysis/server_scripts/downstream/compare/replay_compare_core.py` | 2 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | docstring or multi-line text: left as ${VAR} |
| `10_doublet_reanalysis/server_scripts/downstream/compare/replay_compare_w2_L11.py` | 35 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | Python string |
| `10_doublet_reanalysis/server_scripts/downstream/compare/replay_compare_w2_L11.py` | 36 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | Python string |
| `10_doublet_reanalysis/server_scripts/downstream/compare/replay_compare_w2_de_extras.py` | 16 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | Python string |
| `10_doublet_reanalysis/server_scripts/downstream/compare/replay_compare_w2_de_extras.py` | 21 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | Python string |
| `10_doublet_reanalysis/server_scripts/downstream/compare/replay_compare_w2_export.py` | 15 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | Python string |
| `10_doublet_reanalysis/server_scripts/downstream/compare/replay_compare_w2_export.py` | 17 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | Python string |
| `10_doublet_reanalysis/server_scripts/downstream/compare/replay_compare_w2_export.py` | 18 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | Python string |
| `10_doublet_reanalysis/server_scripts/downstream/compare/replay_compare_w2int.py` | 17 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | Python string |
| `10_doublet_reanalysis/server_scripts/downstream/compare/replay_compare_w2int.py` | 20 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | Python string |
| `10_doublet_reanalysis/server_scripts/downstream/compare/run_replay_w2.sh` | 18 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/server_scripts/downstream/replay_w2/run_replay_w2_de_extras.sh` | 21 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/server_scripts/downstream/replay_w2/run_replay_w2_de_extras.sh` | 23 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/server_scripts/downstream/replay_w2/run_replay_w2_de_extras.sh` | 24 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/server_scripts/downstream/scenic/L11_env_reference.json` | 3 | `${SERVER_HOME}/` | `SERVER_HOME` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/server_scripts/downstream/scenic/L11_env_reference.json` | 4 | `${SERVER_HOME}/` | `SERVER_HOME` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/server_scripts/downstream/scenic/L11_env_reference.json` | 7 | `${SERVER_HOME}/` | `SERVER_HOME` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/server_scripts/downstream/scenic/L11_env_reference.json` | 8 | `${SERVER_HOME}/` | `SERVER_HOME` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/server_scripts/downstream/trx40/T04_velmeshev_modules.R` | 41 | `${AUCELL_ROOT}` | `AUCELL_ROOT` | R string |
| `10_doublet_reanalysis/server_scripts/downstream/wave2/L11_seed_sweep_replay.sh` | 11 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/server_scripts/downstream/wave2/register_replay_step.sh` | 33 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/server_scripts/downstream/wave2/run_replay_w2_cellchat_aucell.sh` | 21 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/server_scripts/rerun_after_fc_fix_2026-10-21.sh` | 6 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/server_scripts/rerun_after_fc_fix_2026-10-21.sh` | 7 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 123 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 135 | `${SERVER_MNT}/` | `SERVER_MNT` |  |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 158 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/server_scripts/run_stage1.sh` | 6 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/server_scripts/run_stage1.sh` | 7 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/server_scripts/run_stage1.sh` | 28 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/server_scripts/run_stage2_core_chain.sh` | 8 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/server_scripts/run_stage2_core_chain.sh` | 9 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/server_scripts/run_stage2_sensitivity_chain.sh` | 5 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/server_scripts/run_stage2_sensitivity_chain.sh` | 6 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/server_scripts/run_stage2_wave2_chain.sh` | 8 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/server_scripts/run_stage2_wave2_chain.sh` | 9 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/rerun/M00_fetch.py` | 93 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 2 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 3 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 4 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 5 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 6 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 7 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 8 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 9 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 10 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 11 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 12 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 13 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 14 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 15 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 16 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 17 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 18 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 19 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 20 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 21 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 22 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 23 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 24 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 25 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 26 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 27 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 28 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 29 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 30 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 31 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 32 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 33 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 34 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 35 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 36 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 37 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 38 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 39 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 40 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 41 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 42 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 43 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 44 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 45 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 46 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 47 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 48 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 49 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 50 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 51 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 52 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 53 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 54 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 55 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 56 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 57 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 58 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 59 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 60 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 61 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 62 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 63 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 64 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 65 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 66 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 67 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 68 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 69 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 70 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 71 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 72 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 73 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 74 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 75 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 76 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 77 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 78 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 79 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 80 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 81 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 82 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 83 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 84 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 85 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 86 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 87 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 88 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 89 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 90 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 91 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 92 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 93 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 94 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 95 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 96 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 97 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 98 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 99 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 100 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 101 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 102 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 148 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 149 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 150 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 151 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 152 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 153 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 154 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 155 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 156 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 177 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 178 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 179 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 180 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 181 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 182 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 183 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 184 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 185 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 186 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 187 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 188 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 189 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 190 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 191 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 192 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 193 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 194 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 195 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 196 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 197 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 198 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 199 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 200 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 201 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 202 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 203 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 204 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 205 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 206 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 207 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 208 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 209 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/relay/T00s_relay_via_mac.sh` | 38 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/rerun/relay/night_main_trx40.sh` | 7 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` |  |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/_supp_patch.py` | 11 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/f2_inputs.py` | 22 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/inventory_final_files.py` | 17 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/make_supp_copies.py` | 18 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/r17m_notes.py` | 17 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_common.py` | 23 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 125 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 126 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 210 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 211 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 212 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 216 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 217 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 338 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 341 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 343 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 344 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 438 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 563 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 587 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 592 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 602 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 614 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 615 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 616 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 622 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 856 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 861 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 924 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 929 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 998 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1182 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1185 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1187 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1188 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1220 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1223 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1225 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1226 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1269 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1380 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1393 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1394 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1395 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1399 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1400 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1437 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1445 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1452 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1464 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1472 | `${DMD_ROOT}` | `DMD_ROOT` | notebook or text: written as ${VAR} |
| `10_doublet_reanalysis/rerun/scripts/figures/M12b_analysis_lc_target_overlap.py` | 28 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/_A3_tenm_adgrl.py` | 50 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/_A6_gandal_crossdisorder.py` | 42 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/_A6_gandal_crossdisorder.py` | 54 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/_A6_gandal_crossdisorder.py` | 69 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/_C1_enrichment_sensitivity.py` | 60 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/_C1_enrichment_sensitivity.py` | 68 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/_C1_enrichment_sensitivity.py` | 71 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/_C1_enrichment_sensitivity.py` | 73 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/_F3C_per_mouse_PB_top12.py` | 14 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/_F4A_ranked_shift_universe_primary.py` | 32 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/_F4B_membership_PB50.py` | 30 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/_F4C_string_PB50.py` | 26 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/_F5A_cellchat_receiver.py` | 22 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/_F6_panels_PB50.py` | 39 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/_F6_v4_fig7d_hivep2.py` | 51 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/_F7_subcluster_PB.py` | 19 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/_S12_de_method_sensitivity.py` | 32 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/_S13S14S15_supp_panels.py` | 36 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/_S15_scdrs_three_gwas.py` | 39 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/_S3F_per_mouse_pn_counts.py` | 18 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/_patch.py` | 12 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 17 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 222 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 223 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 348 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 349 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 351 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 356 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 357 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 554 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 564 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 570 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 573 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 575 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 577 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 720 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 924 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 969 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 972 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 995 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 1028 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 1030 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 1032 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_fb_common.py` | 15 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_pair_log2fc.py` | 11 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_s13b_cw_down113_donor.py` | 23 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_s22_gradient_panels.py` | 32 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_subcluster_umap.py` | 17 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_fig3b_cw_volcano.py` | 24 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_fig3c_cw_top12_per_mouse.py` | 21 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_fig5a_cw_class_shift_universe.py` | 33 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_fig5b_membership_136.py` | 26 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_fig5c_string_136.py` | 31 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_fig7a_regulon_cellwise.py` | 21 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_fig7a_regulon_cellwise.py` | 36 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_fig7b_targets_136.py` | 30 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_s10b_celltype_landscape.py` | 32 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_s10c_cw_vsWT_volcanos.py` | 22 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_s10d_cw_vs_pb_log2fc.py` | 25 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_s10e_cw_3set.py` | 22 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_s10f_cw_loo.py` | 24 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_s11d_mixed_model.py` | 25 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_s13a_overlap_136.py` | 25 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_s13a_overlap_136.py` | 62 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_s19a_pb_volcano.py` | 24 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/figures/run_panels.py` | 13 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/source_data/_drsd.py` | 23 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/source_data/build_source_data_v4.py` | 33 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/source_data/make_copy.py` | 19 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/scripts/source_data/verify_sd.py` | 21 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `10_doublet_reanalysis/rerun/tests/w2_cellchat_aucell_tools.py` | 32 | `${DMD_SCI3_ROOT}` | `DMD_SCI3_ROOT` | Python string |
| `03_development_organoids/organoid_regional_reanalysis/d84_regional_check.py` | 26 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | Python string |
| `03_development_organoids/organoid_regional_reanalysis/d84_regional_check.py` | 27 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | Python string |
| `03_development_organoids/organoid_regional_reanalysis/d84_regional_check.py` | 28 | `${ORGANOID_JOINT_ROOT}` | `ORGANOID_JOINT_ROOT` | Python string |
| `03_development_organoids/organoid_regional_reanalysis/project_to_braun.py` | 30 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | Python string |
| `03_development_organoids/organoid_regional_reanalysis/project_to_braun.py` | 31 | `${ORGANOID_JOINT_ROOT}` | `ORGANOID_JOINT_ROOT` | Python string |
| `03_development_organoids/organoid_regional_reanalysis/project_to_braun.py` | 32 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | Python string |
| `03_development_organoids/organoid_regional_reanalysis/rerun_noD84_step1.R` | 10 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | R string |
| `03_development_organoids/organoid_regional_reanalysis/rerun_noD84_step2.R` | 7 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | R string |
| `03_development_organoids/organoid_regional_reanalysis/joint_six_runs/composition.py` | 22 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | Python string |
| `03_development_organoids/organoid_regional_reanalysis/joint_six_runs/summarize.py` | 23 | `${ORGANOID_LR_ROOT}` | `ORGANOID_LR_ROOT` | Python string |
| `08_figures_tables/panels/_UMAP_pair.110959a3.py` | 25 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_UMAP_pair.6e03ba25.py` | 25 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F1CDEF_deep_layer_panels.4132c764.py` | 26 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F1CDEF_deep_layer_panels.28cf56e9.py` | 26 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F2C_dp140_by_timepoint.25d6a3f9.py` | 34 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F2C_dp140_by_timepoint.25d6a3f9.py` | 38 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F2A_organoid_umap.66a201c9.py` | 31 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F2B_marker_dotplot.da9593db.py` | 22 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F2D_newbornn_vs_others.72e26723.py` | 30 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F2D_newbornn_vs_others.72e26723.py` | 12 | `(import)` | `os` | added 'import os' for os.environ |
| `10_doublet_reanalysis/rerun/scripts/figures/_F6_panels_PB50.b2dfdfee.py` | 39 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S1F_fctx_umap.a2ee86d1.py` | 20 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F1C_celltype_rate.dc441667.py` | 21 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S1E_dp140_zoom.8921496c.py` | 24 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S13_technology_comparison.4a82caf2.py` | 19 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S13S14S15_supp_panels.acbfca0f.py` | 30 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S13_technology_comparison.dc0b1f0d.py` | 19 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S4DE_saturation.bcd7bee0.py` | 34 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S1AB_locus_coverage.f447240a.py` | 22 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S1D_isoform_composition.ae249d22.py` | 27 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S1C_isoform_rates.bb436f04.py` | 25 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S17_dataset_coverage.d4fe6489.py` | 21 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F1B_umap_htr2c.cef35fc1.py` | 8 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F1_panels_DE.1296ba4a.py` | 28 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F1_panels_DE.1296ba4a.py` | 29 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F1_panels_DE.1296ba4a.py` | 10 | `(import)` | `os` | added 'import os' for os.environ |
| `08_figures_tables/panels/_S13S14S15_supp_panels.d684521f.py` | 30 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_F1CDEF_deep_layer_panels.6bb6f3c8.py` | 26 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S13S14S15_supp_panels.e9bbe133.py` | 29 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_B2_brainspan_PB.38c65fa8.py` | 23 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_B2_brainspan_PB.38c65fa8.py` | 24 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_B2_brainspan_PB.38c65fa8.py` | 25 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_B2_brainspan_PB.38c65fa8.py` | 48 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_B2_brainspan_PB.38c65fa8.py` | 152 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |
| `08_figures_tables/panels/_S9C_dmd_exon_profile.aa00c1ad.py` | 17 | `${DMD_ROOT}` | `DMD_ROOT` | Python string |

Paths written relative to the home directory (`~/Dropbox/Research/DMD-research/...`) were kept as they are; replace that prefix
with the value of `DMD_ROOT` before running.

Two kinds of text were kept on purpose (rule of 2026-11-27). The analysis servers are named by generic labels (`ncnp-linux`,
`ncnp-trx40`, `home-linux`) in comments, logs and documents; they are the authors' SSH aliases, not host names, and the scripts that
copy files from a server or start a step there (for example `10_doublet_reanalysis/rerun/M00_fetch.py` and the relay scripts) need
SSH aliases of the same names, or edits of those lines.
The figure scripts import their helpers through paths relative to the home directory of the authors' layout
(`sys.path.insert(0, os.path.expanduser("~/bin"))` and `~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final`);
these lines were not changed. Put `09_shared/figure_helpers` and `09_shared/helpers` of this repository on `PYTHONPATH` instead.

One file name is written differently from the project: the summary document of the organoid reanalysis that
`08_figures_tables/supplementary_data_builders/build_supp_data_A.py` and `build_source_data_a.py` read (not included) appears as
organoid_reanalysis_summary.md.

Wording edits, rewritten headers and removed lines: 816 edited lines, 6 rewritten header blocks and 134 removed lines in 232 files (one row per line, or per block, and kind).

| file | line (source numbering) | kind |
|---|---|---|
| `01_long_read/full_reaudit_N_fctx_ont/analysis_ont_calls_qc.py` | 16 | audit folder name |
| `01_long_read/full_reaudit_N_fctx_ont/analysis_ont_calls_qc.py` | 17 | audit folder name |
| `01_long_read/full_reaudit_N_fctx_ont/analysis_ont_calls_qc.py` | 18 | audit folder name |
| `01_long_read/full_reaudit_N_fctx_ont/analysis_ont_final.py` | 31 | audit folder name |
| `01_long_read/full_reaudit_N_fctx_ont/analysis_ont_final.py` | 38 | audit folder name |
| `01_long_read/full_reaudit_N_fctx_ont/analysis_technology_comparison.py` | 36 | audit folder name |
| `01_long_read/full_reaudit_N_fctx_ont/analysis_technology_comparison.py` | 43 | audit folder name |
| `01_long_read/full_reaudit_N_fctx_ont/dataset_coverage.py` | 4 | review remark |
| `01_long_read/full_reaudit_N_fctx_ont/ont_dmd_barcodes_v2.py` | 4 | audit folder name |
| `01_long_read/full_reaudit_N_fctx_ont/ont_dmd_barcodes_v2.py` | 4 | review tooling |
| `01_long_read/full_reaudit_audit_human_check/audit_alignments.py` | 1 | temporary path |
| `02_human_single_cell/dp140_gradient_vs_decline/analysis_dp140_gradient_vs_decline.py` | 4 | manuscript-round remark |
| `02_human_single_cell/dp140_gradient_vs_decline/plot_s22_gradient_panels.py` | 4 | internal review file |
| `02_human_single_cell/dp140_gradient_vs_decline/plot_s22_gradient_panels.py` | 17 | journal name |
| `02_human_single_cell/dp140_gradient_vs_decline/plot_s22_gradient_panels.py` | 35 | journal name |
| `02_human_single_cell/full_reaudit/audit_human_organoid.py` | 26 | audit folder name |
| `02_human_single_cell/full_reaudit_N_fctx_ont/analysis_dp140_hierarchy.py` | 24 | audit folder name |
| `02_human_single_cell/full_reaudit_N_fctx_ont/analysis_htr2c_within_layer.py` | 28 | audit folder name |
| `02_human_single_cell/lookup/g1_L1_layer_step_refit.py` | 5 | audit folder name |
| `02_human_single_cell/r4_recompute/analysis_umi_adjusted_layer_or.py` | 6 | audit folder name |
| `02_human_single_cell/r4_recompute/analysis_umi_adjusted_layer_or.py` | 107 | audit folder name |
| `03_development_organoids/cellwise_primary_LB1/analysis_g14_brainspan.py` | 4 | audit folder name |
| `03_development_organoids/cellwise_primary_LB1/analysis_g14_brainspan.py` | 13 | audit folder name |
| `03_development_organoids/cellwise_primary_LB1/analysis_g14_brainspan.py` | 26 | audit folder name |
| `03_development_organoids/cellwise_primary_LB1/analysis_g14_brainspan.py` | 89 | audit folder name |
| `03_development_organoids/cellwise_primary_LB1/analysis_g14_brainspan.py` | 157 | audit folder name |
| `03_development_organoids/cellwise_primary_LB1/analysis_g14_brainspan.py` | 163 | audit folder name |
| `03_development_organoids/full_reaudit/audit_brainspan_136_module.py` | 5 | audit folder name |
| `03_development_organoids/full_reaudit/audit_brainspan_136_module.py` | 23 | audit folder name |
| `03_development_organoids/organoid_regional_reanalysis/d84_regional_check.py` | 2-14 | header rewritten as an English method description |
| `03_development_organoids/organoid_regional_reanalysis/d84_regional_check.py` | 58 | other project name |
| `03_development_organoids/organoid_regional_reanalysis/d84_regional_check.py` | 63 | other project name |
| `03_development_organoids/organoid_regional_reanalysis/joint_six_runs/composition.py` | 2-14 | header rewritten as an English method description |
| `03_development_organoids/organoid_regional_reanalysis/joint_six_runs/composition.py` | 55 | comment translated |
| `03_development_organoids/organoid_regional_reanalysis/joint_six_runs/composition.py` | 132 | comment translated |
| `03_development_organoids/organoid_regional_reanalysis/joint_six_runs/composition.py` | 133 | comment translated |
| `03_development_organoids/organoid_regional_reanalysis/joint_six_runs/summarize.py` | 2-8 | header rewritten as an English method description |
| `03_development_organoids/organoid_regional_reanalysis/project_to_braun.py` | 2-15 | header rewritten as an English method description |
| `03_development_organoids/organoid_regional_reanalysis/rerun_noD84_step1.R` | 2-7 | header rewritten as an English method description |
| `03_development_organoids/organoid_regional_reanalysis/rerun_noD84_step1.R` | 48 | other project name |
| `03_development_organoids/organoid_regional_reanalysis/rerun_noD84_step2.R` | 2-5 | header rewritten as an English method description |
| `03_development_organoids/organoid_regional_reanalysis/rerun_noD84_step2.R` | 37 | other project name |
| `04_mouse_processing/htr2c_subcluster_umap/subcluster_umap.R` | 2 | review remark |
| `04_mouse_processing/sci3_project/040_marker_identification.R` | 112 | comment wording |
| `05_mouse_differential/cellwise_primary/plot_v4_s10b_celltype_landscape.py` | 91 | journal name |
| `05_mouse_differential/cellwise_primary_LD/analysis_G16_step_decomposition.py` | 13 | audit folder name |
| `05_mouse_differential/cellwise_primary_LD/analysis_G16_step_decomposition.py` | 27 | audit folder name |
| `05_mouse_differential/full_reaudit_audit_pb/analysis_audit_pb.py` | 5 | audit folder name |
| `05_mouse_differential/server_analysis_2026_06_12/pipeline.R` | 3 | review tooling |
| `05_mouse_differential/server_analysis_2026_06_12/pipeline.R` | 50 | review tooling |
| `05_mouse_differential/server_analysis_2026_06_12/pipeline.R` | 156 | review tooling |
| `05_mouse_differential/server_analysis_2026_06_12/pipeline.R` | 194 | review tooling |
| `05_mouse_differential/server_analysis_2026_06_12/pipeline.R` | 238 | review tooling |
| `05_mouse_differential/server_analysis_2026_06_12/pipeline.R` | 261 | review tooling |
| `05_mouse_differential/server_analysis_2026_06_12/pipeline.R` | 330 | review tooling |
| `06_gene_sets_genetics/cellwise_primary/plot_v4_fig5a_cw_class_shift_universe.py` | 3 | internal review file |
| `06_gene_sets_genetics/cellwise_primary/plot_v4_fig5a_cw_class_shift_universe.py` | 94 | journal name |
| `06_gene_sets_genetics/cellwise_primary/plot_v4_fig5b_membership_136.py` | 106 | journal name |
| `06_gene_sets_genetics/cellwise_primary/plot_v4_fig5c_string_136.py` | 177 | journal name |
| `06_gene_sets_genetics/cellwise_primary/plot_v4_s13a_overlap_136.py` | 57 | journal name |
| `06_gene_sets_genetics/cellwise_primary_LA/analysis_G6_velmeshev_donor.py` | 4 | audit folder name |
| `06_gene_sets_genetics/cellwise_primary_LB1/_lb1_common.py` | 6 | audit folder name |
| `06_gene_sets_genetics/cellwise_primary_LB1/_lb1_common.py` | 18 | audit folder name |
| `06_gene_sets_genetics/cellwise_primary_LB1/analysis_g9_memberships.py` | 8 | audit folder name |
| `06_gene_sets_genetics/cellwise_primary_LB1/analysis_vel_overlap.py` | 10 | audit folder name |
| `06_gene_sets_genetics/mgi_strict_orthology/analysis_02_class_tests.py` | 16 | audit folder name |
| `06_gene_sets_genetics/mgi_strict_orthology/analysis_02_class_tests.py` | 354 | audit folder name |
| `06_gene_sets_genetics/mgi_strict_orthology/analysis_04_gandal.py` | 5 | audit folder name |
| `06_gene_sets_genetics/mgi_strict_orthology/analysis_04_gandal.py` | 190 | audit folder name |
| `06_gene_sets_genetics/scdrs_scz_bd/run_scdrs_scz_bd.sh` | 6 | review remark |
| `06_gene_sets_genetics/sysndd_sensitivity/REPORT.md` | 3 | report wording |
| `07_communication_regulons/cellwise_primary/plot_v4_fig7b_targets_136.py` | 86 | journal name |
| `07_communication_regulons/cellwise_primary_LC/analysis_lc_target_overlap.py` | 4 | audit folder name |
| `07_communication_regulons/cellwise_primary_LC/analysis_lc_target_overlap.py` | 28 | audit folder name |
| `07_communication_regulons/lookup_L20_scenic_commands/F6_production_human_as_logged.sh` | 1 | local tool log |
| `07_communication_regulons/lookup_L20_scenic_commands/F6_production_mouse_as_logged.sh` | 1 | local tool log |
| `07_communication_regulons/server_analysis_2026_06_19/S11_cellchat_LR_dotplot.R` | 2 | review tooling |
| `08_figures_tables/composites/Figure2.yaml` | 9 | journal name |
| `08_figures_tables/composites/FigureS1.yaml` | 9 | journal name |
| `08_figures_tables/composites/FigureS15.yaml` | 9 | local tool path |
| `08_figures_tables/composites/FigureS3.yaml` | 9 | journal name |
| `08_figures_tables/composites/FigureS5.yaml` | 9 | journal name |
| `08_figures_tables/composites/FigureS7.yaml` | 9 | local tool path |
| `08_figures_tables/panels/_C1_enrichment_sensitivity.6fab3902.py` | 5 | review tooling |
| `08_figures_tables/panels/_C1_enrichment_sensitivity.cfc81946.py` | 5 | review tooling |
| `08_figures_tables/panels/_F1CDEF_deep_layer_panels.28cf56e9.py` | 20 | review remark |
| `08_figures_tables/panels/_F1CDEF_deep_layer_panels.4132c764.py` | 20 | review remark |
| `08_figures_tables/panels/_F1CDEF_deep_layer_panels.6bb6f3c8.py` | 20 | review remark |
| `08_figures_tables/panels/_F1CDEF_deep_layer_panels.a3deee0a.py` | 20 | review remark |
| `08_figures_tables/panels/_F1CDEF_deep_layer_panels.b3f6248a.py` | 20 | review remark |
| `08_figures_tables/panels/_F1_panels_DE.1296ba4a.py` | 13 | review remark |
| `08_figures_tables/panels/_F1_panels_DE.py` | 13 | review remark |
| `08_figures_tables/panels/_F2A_organoid_umap.66a201c9.py` | 5 | internal document reference |
| `08_figures_tables/panels/_F2A_organoid_umap.66a201c9.py` | 73 | review remark |
| `08_figures_tables/panels/_F2A_organoid_umap.py` | 71 | review remark |
| `08_figures_tables/panels/_F2C_dp140_by_timepoint.1576dc74.py` | 56 | review remark |
| `08_figures_tables/panels/_F2C_dp140_by_timepoint.25d6a3f9.py` | 7 | internal document reference |
| `08_figures_tables/panels/_F2C_dp140_by_timepoint.25d6a3f9.py` | 70 | review remark |
| `08_figures_tables/panels/_F2C_dp140_by_timepoint.py` | 56 | review remark |
| `08_figures_tables/panels/_F2D_newbornn_vs_others.72e26723.py` | 15 | review remark |
| `08_figures_tables/panels/_F2D_newbornn_vs_others.72e26723.py` | 26 | internal document reference |
| `08_figures_tables/panels/_F2D_newbornn_vs_others.92af6164.py` | 4 | comment wording |
| `08_figures_tables/panels/_F2D_newbornn_vs_others.92af6164.py` | 16 | review remark |
| `08_figures_tables/panels/_F2D_newbornn_vs_others.py` | 4 | comment wording |
| `08_figures_tables/panels/_F2D_newbornn_vs_others.py` | 16 | review remark |
| `08_figures_tables/panels/_F4A_ranked_shift_universe_primary.py` | 4 | internal review file |
| `08_figures_tables/panels/_F4C_string_PB50.py` | 7 | review remark |
| `08_figures_tables/panels/_F5A_cellchat_receiver.py` | 14 | review remark |
| `08_figures_tables/panels/_F5A_cellchat_receiver.py` | 46 | review remark |
| `08_figures_tables/panels/_F7_subcluster_PB.py` | 19 | review remark |
| `08_figures_tables/panels/_S13S14S15_supp_panels.44fdab78.py` | 24 | review remark |
| `08_figures_tables/panels/_S13S14S15_supp_panels.44fdab78.py` | 40 | audit folder name |
| `08_figures_tables/panels/_S13S14S15_supp_panels.67166028.py` | 24 | review remark |
| `08_figures_tables/panels/_S13S14S15_supp_panels.67166028.py` | 40 | audit folder name |
| `08_figures_tables/panels/_S13S14S15_supp_panels.82220b71.py` | 24 | review remark |
| `08_figures_tables/panels/_S13S14S15_supp_panels.82220b71.py` | 40 | audit folder name |
| `08_figures_tables/panels/_S13S14S15_supp_panels.acbfca0f.py` | 24 | review remark |
| `08_figures_tables/panels/_S13S14S15_supp_panels.acbfca0f.py` | 40 | audit folder name |
| `08_figures_tables/panels/_S13S14S15_supp_panels.d684521f.py` | 24 | review remark |
| `08_figures_tables/panels/_S13S14S15_supp_panels.d684521f.py` | 40 | audit folder name |
| `08_figures_tables/panels/_S13S14S15_supp_panels.e9bbe133.py` | 39 | audit folder name |
| `08_figures_tables/panels/_S1F_fctx_umap.5397b9c4.py` | 4 | review remark |
| `08_figures_tables/panels/_S1F_fctx_umap.8f5cdec1.py` | 4 | review remark |
| `08_figures_tables/panels/_S1F_fctx_umap.a2ee86d1.py` | 4 | review remark |
| `08_figures_tables/panels/_S1F_fctx_umap.cfc1bbb8.py` | 4 | review remark |
| `08_figures_tables/panels/_S4DE_saturation.8ed10fee.py` | 4 | review remark |
| `08_figures_tables/panels/_S4DE_saturation.a184b72d.py` | 4 | review remark |
| `08_figures_tables/panels/_S4DE_saturation.bcd7bee0.py` | 4 | review remark |
| `08_figures_tables/panels/_S9C_dmd_exon_profile.7ea23172.py` | 58 | manuscript-round remark |
| `08_figures_tables/panels/_S9C_dmd_exon_profile.aa00c1ad.py` | 58 | manuscript-round remark |
| `08_figures_tables/panels/_UMAP_pair.110959a3.py` | 41 | comment translated |
| `08_figures_tables/panels/_UMAP_pair.6a240c7b.py` | 38 | comment translated |
| `08_figures_tables/panels/_UMAP_pair.6e03ba25.py` | 41 | comment translated |
| `08_figures_tables/panels/_UMAP_pair.6eeade04.py` | 38 | comment translated |
| `08_figures_tables/panels/_UMAP_pair.f1cdf7fc.py` | 38 | comment translated |
| `08_figures_tables/supplementary_data_builders/apply_edits.py` | 2 | journal name |
| `08_figures_tables/supplementary_data_builders/build_source_data_a.py` | 2 | journal name |
| `08_figures_tables/supplementary_data_builders/build_source_data_a.py` | 385 | comment wording |
| `08_figures_tables/supplementary_data_builders/build_source_data_a.py` | 459 | comment wording |
| `08_figures_tables/supplementary_data_builders/build_source_data_a.py` | 460 | audit folder name |
| `08_figures_tables/supplementary_data_builders/build_source_data_a.py` | 473 | audit folder name |
| `08_figures_tables/supplementary_data_builders/build_source_data_a.py` | 497 | internal decision wording |
| `08_figures_tables/supplementary_data_builders/build_source_data_a.py` | 501 | internal document reference |
| `08_figures_tables/supplementary_data_builders/build_source_data_a.py` | 516 | internal document reference |
| `08_figures_tables/supplementary_data_builders/build_source_data_a.py` | 521 | internal document reference |
| `08_figures_tables/supplementary_data_builders/build_source_data_a.py` | 573 | internal document reference |
| `08_figures_tables/supplementary_data_builders/build_source_data_a.py` | 628 | internal document reference |
| `08_figures_tables/supplementary_data_builders/build_source_data_a.py` | 1124 | comment wording |
| `08_figures_tables/supplementary_data_builders/build_source_data_a.py` | 1125 | comment wording |
| `08_figures_tables/supplementary_data_builders/build_source_data_a.py` | 1126 | comment wording |
| `08_figures_tables/supplementary_data_builders/build_source_data_a.py` | 1127 | comment wording |
| `08_figures_tables/supplementary_data_builders/build_source_data_b.py` | 2 | journal name |
| `08_figures_tables/supplementary_data_builders/build_source_data_b.py` | 65 | audit folder name |
| `08_figures_tables/supplementary_data_builders/build_source_data_b.py` | 987 | audit folder name |
| `08_figures_tables/supplementary_data_builders/build_source_data_b.py` | 1210 | comment wording |
| `08_figures_tables/supplementary_data_builders/build_source_data_c.py` | 2 | journal name |
| `08_figures_tables/supplementary_data_builders/build_source_data_v4.py` | 925 | review remark |
| `08_figures_tables/supplementary_data_builders/build_source_data_v4.py` | 1539 | review remark |
| `08_figures_tables/supplementary_data_builders/build_source_data_v4.py` | 1545 | review remark |
| `08_figures_tables/supplementary_data_builders/build_source_data_v4.py` | 1601 | review remark |
| `08_figures_tables/supplementary_data_builders/build_source_data_v4.py` | 1610 | review remark |
| `08_figures_tables/supplementary_data_builders/build_source_data_v4.py` | 3053 | review remark |
| `08_figures_tables/supplementary_data_builders/build_source_data_v4.py` | 3054 | review remark |
| `08_figures_tables/supplementary_data_builders/build_source_data_v4.py` | 3055 | review remark |
| `08_figures_tables/supplementary_data_builders/build_source_data_v4.py` | 3056 | review remark |
| `08_figures_tables/supplementary_data_builders/build_source_data_v4.py` | 3057 | review remark |
| `08_figures_tables/supplementary_data_builders/build_source_data_v4.py` | 3058 | review remark |
| `08_figures_tables/supplementary_data_builders/build_source_data_v4.py` | 3059 | review remark |
| `08_figures_tables/supplementary_data_builders/build_source_data_v4.py` | 3060 | review remark |
| `08_figures_tables/supplementary_data_builders/build_source_data_v4.py` | 3147 | review remark |
| `08_figures_tables/supplementary_data_builders/build_supp_data_A.py` | 2 | journal name |
| `08_figures_tables/supplementary_data_builders/build_supp_data_A.py` | 7 | internal document reference |
| `08_figures_tables/supplementary_data_builders/build_supp_data_A.py` | 48 | comment wording |
| `08_figures_tables/supplementary_data_builders/build_supp_data_A.py` | 49 | internal document reference |
| `08_figures_tables/supplementary_data_builders/build_supp_data_A.py` | 200 | audit folder name |
| `08_figures_tables/supplementary_data_builders/build_supp_data_A.py` | 359 | comment wording |
| `08_figures_tables/supplementary_data_builders/build_supp_data_A.py` | 399 | comment wording |
| `08_figures_tables/supplementary_data_builders/build_supp_data_A.py` | 534 | internal decision wording |
| `08_figures_tables/supplementary_data_builders/build_supp_data_A.py` | 536 | internal document reference |
| `08_figures_tables/supplementary_data_builders/build_supp_data_A.py` | 541 | other project name |
| `08_figures_tables/supplementary_data_builders/build_supp_data_A.py` | 744 | other project name |
| `08_figures_tables/supplementary_data_builders/build_supp_data_A.py` | 915 | internal decision wording |
| `08_figures_tables/supplementary_data_builders/build_supp_data_A.py` | 1082 | audit folder name |
| `08_figures_tables/supplementary_data_builders/build_supp_data_A.py` | 1083 | audit folder name |
| `08_figures_tables/supplementary_data_builders/build_supp_data_A.py` | 1144 | comment wording |
| `08_figures_tables/supplementary_data_builders/build_supp_data_A.py` | 1153 | audit folder name |
| `08_figures_tables/supplementary_data_builders/build_supp_data_A.py` | 1185 | comment wording |
| `08_figures_tables/supplementary_data_builders/build_supp_data_A.py` | 1229 | audit folder name |
| `08_figures_tables/supplementary_data_builders/build_supp_data_A.py` | 1341 | internal document reference |
| `08_figures_tables/supplementary_data_builders/build_supp_data_B.py` | 2 | journal name |
| `08_figures_tables/supplementary_data_builders/build_supp_data_B.py` | 795 | audit folder name |
| `08_figures_tables/supplementary_data_builders/build_supp_data_B.py` | 1211 | audit folder name |
| `08_figures_tables/supplementary_data_builders/build_supp_data_B.py` | 1278 | audit folder name |
| `08_figures_tables/supplementary_data_builders/build_supp_data_B.py` | 1407 | audit folder name |
| `08_figures_tables/supplementary_data_builders/build_supp_data_B.py` | 1409 | audit folder name |
| `08_figures_tables/supplementary_data_builders/finalize_supp_files_v4.py` | 2 | journal name |
| `08_figures_tables/supplementary_data_builders/finalize_supp_files_v4.py` | 82 | review tooling |
| `08_figures_tables/supplementary_data_builders/finalize_supp_files_v4.py` | 89 | review tooling |
| `08_figures_tables/supplementary_data_builders/sd4_c.py` | 270 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_c.py` | 271 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_c.py` | 272 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_c.py` | 300 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_c.py` | 301 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_f.py` | 20 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_f.py` | 116 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_f.py` | 119 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_f.py` | 121 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_f.py` | 122 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_f.py` | 124 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_f.py` | 135 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_f.py` | 138 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_f.py` | 139 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_f.py` | 140 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_f2.py` | 36 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_g.py` | 20 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_g.py` | 320 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_g.py` | 331 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_g.py` | 452 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_g.py` | 453 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_g.py` | 466 | audit folder name |
| `08_figures_tables/supplementary_data_builders/sd4_j.py` | 2 | comment wording |
| `09_shared/cellwise_primary/plot_v4_fig3a_schematic.py` | 6 | comment wording |
| `09_shared/figure_helpers/_cell.py` | 14 | local tool path |
| `09_shared/figure_helpers/_pfmt.py` | 15 | review remark |
| `09_shared/helpers/figprov.py` | 4 | other project name |
| `09_shared/helpers/figprov.py` | 27 | local tool path |
| `09_shared/helpers/figprov.py` | 48 | other project name |
| `09_shared/helpers/figprov.py` | 49 | other project name |
| `09_shared/helpers/figprov.py` | 50 | other project name |
| `09_shared/helpers/figprov.py` | 52 | other project name |
| `09_shared/helpers/figprov.py` | 55 | other project name |
| `09_shared/helpers/figprov.py` | 56 | other project name |
| `09_shared/helpers/figprov.py` | 103 | local tool path |
| `09_shared/helpers/figprov.py` | 162 | other project name |
| `09_shared/helpers/figprov.py` | 731 | local tool path |
| `10_doublet_reanalysis/c1_comparison/c1_compare.py` | 443 | review tooling |
| `10_doublet_reanalysis/c1_comparison/c1_compare.py` | 528 | review tooling |
| `10_doublet_reanalysis/c1_comparison/c1_compare.py` | 562 | review tooling |
| `10_doublet_reanalysis/c1_comparison/c1_compare.py` | 598 | review tooling |
| `10_doublet_reanalysis/c1_comparison/c1_compare.py` | 756 | review tooling |
| `10_doublet_reanalysis/c1_comparison/c1_compare.py` | 802 | review tooling |
| `10_doublet_reanalysis/c1_comparison/inputs_main_template.tsv` | 4 | review record reference |
| `10_doublet_reanalysis/c1_comparison/inputs_main_template.tsv` | 25 | review tooling |
| `10_doublet_reanalysis/c1_comparison/tests/run_tests.py` | 282 | review tooling |
| `10_doublet_reanalysis/c1_comparison/tests/run_tests.py` | 325 | review tooling |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 6 | review tooling |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 7 | review tooling |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 8 | review tooling |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 9 | review tooling |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 27 | review tooling |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 32 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 34 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 47 | review tooling |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 55 | review tooling |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 58 | review tooling |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 60 | review tooling |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 61 | review tooling |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 75 | review tooling |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 109 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 129 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 130 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 131 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 132 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 133 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 134 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 135 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 136 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 137 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 138 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 139 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 140 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 141 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 142 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 156 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 157 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 164 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 165 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 172 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 186 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 189 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 255 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 265 | audit folder name |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 344 | review record reference |
| `10_doublet_reanalysis/rerun/EDITS.tsv` | 345 | review record reference |
| `10_doublet_reanalysis/rerun/M00_fetch.py` | 29 | review tooling |
| `10_doublet_reanalysis/rerun/M00_fetch.py` | 48 | review record reference |
| `10_doublet_reanalysis/rerun/M00_fetch.py` | 54 | review record reference |
| `10_doublet_reanalysis/rerun/M00_fetch.py` | 54 | review tooling |
| `10_doublet_reanalysis/rerun/M00_fetch.py` | 67 | review record reference |
| `10_doublet_reanalysis/rerun/M00_fetch.py` | 73 | review record reference |
| `10_doublet_reanalysis/rerun/M00_fetch.py` | 73 | review tooling |
| `10_doublet_reanalysis/rerun/M00_fetch.py` | 96 | review tooling |
| `10_doublet_reanalysis/rerun/M00_fetch.py` | 107 | review record reference |
| `10_doublet_reanalysis/rerun/M00_fetch.py` | 120 | review record reference |
| `10_doublet_reanalysis/rerun/M00_fetch.py` | 150 | review record reference |
| `10_doublet_reanalysis/rerun/M00_fetch.py` | 358 | review tooling |
| `10_doublet_reanalysis/rerun/M00_fetch.py` | 478 | review tooling |
| `10_doublet_reanalysis/rerun/M00_fetch.py` | 706 | review tooling |
| `10_doublet_reanalysis/rerun/M00_fetch.py` | 717 | review tooling |
| `10_doublet_reanalysis/rerun/M00_fetch.py` | 797 | review tooling |
| `10_doublet_reanalysis/rerun/M00_fetch.py` | 948 | review tooling |
| `10_doublet_reanalysis/rerun/M00_fetch.py` | 960 | review tooling |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 210 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 211 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 212 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 213 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 214 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 215 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 216 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 217 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 218 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 219 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 220 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 221 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 222 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 223 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 224 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 225 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 226 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 227 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 228 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/M00_manifest.tsv` | 229 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 30 | review tooling |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 34 | review tooling |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 67 | audit folder name |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 83 | audit folder name |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 88 | review record reference |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 105 | review tooling |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 106 | review tooling |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 107 | review tooling |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 108 | review tooling |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 115 | review tooling |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 116 | review tooling |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 117 | review tooling |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 118 | review tooling |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 127 | review tooling |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 128 | review tooling |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 129 | review tooling |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 130 | review tooling |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 168 | review record reference |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 187 | review tooling |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 195 | review record reference |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 195 | review tooling |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 200 | review tooling |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 206 | review tooling |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 208 | review record reference |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 214 | review record reference |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 215 | review record reference |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 216 | review record reference |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 217 | review record reference |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 218 | review record reference |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 219 | review record reference |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 220 | review record reference |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 221 | review record reference |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 222 | review record reference |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 223 | review record reference |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 258 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 259 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 260 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 261 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 262 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 263 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 264 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 265 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 266 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 267 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 268 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 269 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 270 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 271 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 272 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 273 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 274 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 275 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 276 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 277 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 278 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 279 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_fetch_map.tsv` | 280 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/dr_paths.tsv` | 7 | review record reference |
| `10_doublet_reanalysis/rerun/dr_paths.tsv` | 19 | review tooling |
| `10_doublet_reanalysis/rerun/dr_paths.tsv` | 28 | audit folder name |
| `10_doublet_reanalysis/rerun/dr_paths.tsv` | 31 | audit folder name |
| `10_doublet_reanalysis/rerun/dr_paths.tsv` | 54 | audit folder name |
| `10_doublet_reanalysis/rerun/dr_paths.tsv` | 58 | audit folder name |
| `10_doublet_reanalysis/rerun/dr_paths.tsv` | 67 | review record reference |
| `10_doublet_reanalysis/rerun/dr_paths.tsv` | 70 | review tooling |
| `10_doublet_reanalysis/rerun/dr_paths.tsv` | 72 | review record reference |
| `10_doublet_reanalysis/rerun/dr_paths.tsv` | 77 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/lib/drsets.py` | 73 | review tooling |
| `10_doublet_reanalysis/rerun/lib/drsets.py` | 151 | review tooling |
| `10_doublet_reanalysis/rerun/lib/drsets.py` | 216 | review tooling |
| `10_doublet_reanalysis/rerun/lib/drstatus.py` | 1 | review tooling |
| `10_doublet_reanalysis/rerun/relay/T00s_relay_via_mac.sh` | 2 | review tooling |
| `10_doublet_reanalysis/rerun/relay/T00s_relay_via_mac.sh` | 29 | review tooling |
| `10_doublet_reanalysis/rerun/relay/T00s_relay_via_mac.sh` | 31 | review tooling |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 6 | comment wording |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 67 | review tooling |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 72 | review tooling |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 75 | review tooling |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 80 | review tooling |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 82 | review tooling |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 87 | review tooling |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 121 | review tooling |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 139 | review tooling |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 149 | audit folder name |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 161 | audit folder name |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 162 | audit folder name |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 184 | review tooling |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 194 | review tooling |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 238 | review tooling |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 263 | review tooling |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 273 | review tooling |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 278 | review tooling |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 283 | review tooling |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 302 | review tooling |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 318 | review tooling |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 323 | review record reference |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 343 | review tooling |
| `10_doublet_reanalysis/rerun/retarget_local.py` | 362 | review record reference |
| `10_doublet_reanalysis/rerun/run_local.py` | 20 | review record reference |
| `10_doublet_reanalysis/rerun/run_local.py` | 23 | review record reference |
| `10_doublet_reanalysis/rerun/run_local.py` | 28 | review tooling |
| `10_doublet_reanalysis/rerun/run_local.py` | 32 | review tooling |
| `10_doublet_reanalysis/rerun/run_local.py` | 36 | review tooling |
| `10_doublet_reanalysis/rerun/run_local.py` | 78 | review record reference |
| `10_doublet_reanalysis/rerun/run_local.py` | 90 | review record reference |
| `10_doublet_reanalysis/rerun/run_local.py` | 93 | review record reference |
| `10_doublet_reanalysis/rerun/run_local.py` | 98 | review record reference |
| `10_doublet_reanalysis/rerun/run_local.py` | 107 | review tooling |
| `10_doublet_reanalysis/rerun/scripts/02_human_single_cell/dp140_gradient_vs_decline/analysis_dp140_gradient_vs_decline.py` | 4 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/03_development_organoids/cellwise_primary_LB1/analysis_g14_brainspan.py` | 4 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/03_development_organoids/cellwise_primary_LB1/analysis_g14_brainspan.py` | 13 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/03_development_organoids/cellwise_primary_LB1/analysis_g14_brainspan.py` | 34 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/03_development_organoids/cellwise_primary_LB1/analysis_g14_brainspan.py` | 97 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/03_development_organoids/cellwise_primary_LB1/analysis_g14_brainspan.py` | 165 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/03_development_organoids/cellwise_primary_LB1/analysis_g14_brainspan.py` | 171 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/03_development_organoids/full_reaudit/audit_brainspan_136_module.py` | 5 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/03_development_organoids/full_reaudit/audit_brainspan_136_module.py` | 29 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/05_mouse_differential/cellwise_primary_LA/_la_common.py` | 48 | review tooling |
| `10_doublet_reanalysis/rerun/scripts/05_mouse_differential/cellwise_primary_LA/analysis_G3a_pn_per_animal.py` | 25 | review tooling |
| `10_doublet_reanalysis/rerun/scripts/05_mouse_differential/cellwise_primary_LA/analysis_G3a_pn_per_animal.py` | 53 | review tooling |
| `10_doublet_reanalysis/rerun/scripts/05_mouse_differential/cellwise_primary_LA/analysis_G3a_pn_per_animal.py` | 75 | review tooling |
| `10_doublet_reanalysis/rerun/scripts/05_mouse_differential/cellwise_primary_LD/analysis_G16_step_decomposition.py` | 13 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/05_mouse_differential/cellwise_primary_LD/analysis_G16_step_decomposition.py` | 35 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/05_mouse_differential/full_reaudit_audit_pb/analysis_audit_pb.py` | 5 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/05_mouse_differential/full_reaudit_audit_pb/analysis_audit_pb.py` | 43 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/cellwise_primary_LA/analysis_G6_velmeshev_donor.py` | 4 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/cellwise_primary_LB1/_lb1_common.py` | 6 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/cellwise_primary_LB1/_lb1_common.py` | 28 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/cellwise_primary_LB1/analysis_g9_memberships.py` | 8 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/cellwise_primary_LB1/analysis_vel_overlap.py` | 10 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/cellwise_primary_LD/analysis_G2_cellwise_class_tests.py` | 197 | review tooling |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/enrichment_rebuild/analysis_rebuild_enrichment_family.py` | 92 | review tooling |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/enrichment_rebuild/analysis_rebuild_enrichment_family.py` | 103 | review tooling |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/enrichment_rebuild/analysis_rebuild_enrichment_family.py` | 171 | review tooling |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/analysis_01_reference_sets.py` | 169 | review tooling |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/analysis_02_class_tests.py` | 16 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/analysis_02_class_tests.py` | 350 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/analysis_02_class_tests.py` | 371 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/analysis_04_gandal.py` | 5 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/analysis_04_gandal.py` | 202 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/common.py` | 18 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/common.py` | 22 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/06_gene_sets_genetics/mgi_strict_orthology/run_analysis.py` | 18 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/DRTEXT_DECISIONS.tsv` | 1 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/DRTEXT_DECISIONS.tsv` | 330 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/DRTEXT_DECISIONS.tsv` | 331 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/README.md` | 5 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/README.md` | 29 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/README.md` | 48 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/README.md` | 53 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/README.md` | 62 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/README.md` | 64 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/README.md` | 64 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/README.md` | 65 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/README.md` | 66 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/README.md` | 67 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/README.md` | 71 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 154 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 155 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 156 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 157 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 158 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 159 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 220 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 377 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 378 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 380 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 384 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 385 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 424 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 425 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 458 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 490 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 530 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 531 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 532 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 769 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 771 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 788 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 789 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 790 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 791 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 792 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 793 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 794 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 795 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 796 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 798 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 799 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 800 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 801 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/SUPP_EDITS.tsv` | 805 | internal decision wording |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/drsupp.py` | 174 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/drsupp.py` | 312 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 3 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 28 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 46 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 56 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 56 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 57 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 58 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 61 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 64 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 67 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 70 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 72 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 73 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 76 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 77 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 78 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 79 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 80 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 81 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 84 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 87 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 90 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 93 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 94 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 95 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 96 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 107 | internal decision wording |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/new_part_edits.py` | 110 | internal decision wording |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/r17m_notes.py` | 2 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/r17m_notes.py` | 6 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/r17m_notes.py` | 10 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/r17m_notes.py` | 11 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/r17m_notes.py` | 12 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/r17m_notes.py` | 13 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/r17m_notes.py` | 19 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/r17m_notes.py` | 20 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/recipes_c.py` | 20 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/recipes_c.py` | 21 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/recipes_c.py` | 63 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/recipes_c.py` | 114 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/recipes_e.py` | 62 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/recipes_e.py` | 251 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/recipes_e.py` | 255 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/recipes_f.py` | 35 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/recipes_f.py` | 37 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/recipes_f.py` | 40 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/recipes_f.py` | 41 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/recipes_f.py` | 46 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/recipes_f.py` | 47 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/recipes_g.py` | 8 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/recipes_g.py` | 8 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/recipes_g.py` | 10 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_c.py` | 67 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_c.py` | 68 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_c.py` | 157 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_c.py` | 284 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_c.py` | 285 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_c.py` | 318 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_c.py` | 319 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_11_13.py` | 57 | internal decision wording |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_11_13.py` | 73 | internal document reference |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_11_13.py` | 94 | internal document reference |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_11_13.py` | 112 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_11_13.py` | 161 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_11_13.py` | 182 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_12.py` | 10 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_12.py` | 17 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_12.py` | 17 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_12.py` | 18 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_12.py` | 19 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_12.py` | 20 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_12.py` | 21 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_12.py` | 143 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_12.py` | 176 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_12.py` | 197 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_12.py` | 257 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_12.py` | 277 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_12.py` | 288 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 12 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 12 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 14 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 15 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 85 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 243 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 299 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 545 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 546 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 547 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 548 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 549 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 550 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 551 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 552 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 553 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 554 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 555 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 556 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 557 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 558 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 559 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 560 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 561 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 562 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 563 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 564 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 565 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 566 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 567 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 568 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 569 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 570 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 571 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 572 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 573 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 574 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 575 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 576 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 577 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 578 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 579 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 580 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 581 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 582 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 583 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 584 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 585 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 586 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 587 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 588 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 589 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 590 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 591 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 592 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 593 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 594 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 595 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 596 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 597 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 598 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 599 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 600 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 601 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 602 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 603 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 604 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 605 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 606 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 607 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 608 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 609 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 610 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 611 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 612 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 613 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 614 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 615 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 616 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 617 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 618 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 619 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 620 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 621 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 622 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 623 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 624 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 625 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 639 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_3.py` | 640 | removed: analysis outside the article |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_56.py` | 64 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_dr_56.py` | 89 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_f.py` | 27 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_f.py` | 133 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_f.py` | 136 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_f.py` | 138 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_f.py` | 139 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_f.py` | 141 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_f.py` | 152 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_f.py` | 155 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_f.py` | 156 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_f2.py` | 42 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_g.py` | 26 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_g.py` | 202 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_g.py` | 332 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_g.py` | 343 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_g.py` | 461 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_g.py` | 462 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_g.py` | 475 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/sd4_j.py` | 2 | comment wording |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/supp_recipes.py` | 19 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/supp_recipes.py` | 20 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/supp_recipes.py` | 21 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/supp_recipes.py` | 22 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/supp_recipes.py` | 23 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/supp_recipes.py` | 24 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/supp_recipes.py` | 25 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/supp_recipes.py` | 166 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/supp_recipes.py` | 167 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/supp_recipes.py` | 168 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/supp_recipes.py` | 169 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 87 | journal name |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 104 | journal name |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 151 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 207 | journal name |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 292 | journal name |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 332 | journal name |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 380 | journal name |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1435 | journal name |
| `10_doublet_reanalysis/rerun/scripts/figures/FIG_EDITS.tsv` | 1462 | journal name |
| `10_doublet_reanalysis/rerun/scripts/figures/M12b_analysis_lc_target_overlap.py` | 4 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/figures/M12b_analysis_lc_target_overlap.py` | 34 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/figures/_C1_enrichment_sensitivity.py` | 5 | review tooling |
| `10_doublet_reanalysis/rerun/scripts/figures/_F4A_ranked_shift_universe_primary.py` | 4 | internal review file |
| `10_doublet_reanalysis/rerun/scripts/figures/_F4C_string_PB50.py` | 13 | review remark |
| `10_doublet_reanalysis/rerun/scripts/figures/_F5A_cellchat_receiver.py` | 20 | review remark |
| `10_doublet_reanalysis/rerun/scripts/figures/_F5A_cellchat_receiver.py` | 52 | review remark |
| `10_doublet_reanalysis/rerun/scripts/figures/_F6_v4_fig7d_hivep2.py` | 4 | manuscript-round remark |
| `10_doublet_reanalysis/rerun/scripts/figures/_F6_v4_fig7d_hivep2.py` | 157 | comment wording |
| `10_doublet_reanalysis/rerun/scripts/figures/_F7_subcluster_PB.py` | 25 | review remark |
| `10_doublet_reanalysis/rerun/scripts/figures/_S13S14S15_supp_panels.py` | 30 | review remark |
| `10_doublet_reanalysis/rerun/scripts/figures/_S13S14S15_supp_panels.py` | 48 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 158 | journal name |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 181 | journal name |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 261 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 262 | audit folder name |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 339 | journal name |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 482 | journal name |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 551 | journal name |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 618 | journal name |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 739 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/figures/make_copies.py` | 778 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_s22_gradient_panels.py` | 4 | internal review file |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_s22_gradient_panels.py` | 17 | journal name |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_s22_gradient_panels.py` | 42 | journal name |
| `10_doublet_reanalysis/rerun/scripts/figures/plot_v4_fig5a_cw_class_shift_universe.py` | 3 | internal review file |
| `10_doublet_reanalysis/rerun/scripts/new/M11_receiver_delta.py` | 2 | review tooling |
| `10_doublet_reanalysis/rerun/scripts/new/M12_followup_values.py` | 2 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/new/M12e1_c2_mouse_diff.py` | 2 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/new/M12e1_c2_mouse_diff.py` | 15 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/new/M12s_aucell_seed_summary.py` | 2 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/new/M12t_lmm_seed_sweep.py` | 3 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/source_data/README.md` | 4 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/source_data/README.md` | 19 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/source_data/README.md` | 25 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/source_data/README.md` | 25 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/source_data/_drsd.py` | 1 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/source_data/build_parts_dr.py` | 404 | review record reference |
| `10_doublet_reanalysis/rerun/scripts/source_data/build_parts_dr.py` | 736 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/source_data/build_parts_dr.py` | 746 | wording-pass note |
| `10_doublet_reanalysis/rerun/scripts/source_data/build_source_data_v4.py` | 974 | review remark |
| `10_doublet_reanalysis/rerun/scripts/source_data/build_source_data_v4.py` | 1608 | review remark |
| `10_doublet_reanalysis/rerun/scripts/source_data/build_source_data_v4.py` | 1614 | review remark |
| `10_doublet_reanalysis/rerun/scripts/source_data/build_source_data_v4.py` | 1671 | review remark |
| `10_doublet_reanalysis/rerun/scripts/source_data/build_source_data_v4.py` | 1680 | review remark |
| `10_doublet_reanalysis/rerun/scripts/source_data/build_source_data_v4.py` | 3159 | review remark |
| `10_doublet_reanalysis/rerun/scripts/source_data/build_source_data_v4.py` | 3160 | review remark |
| `10_doublet_reanalysis/rerun/scripts/source_data/build_source_data_v4.py` | 3161 | review remark |
| `10_doublet_reanalysis/rerun/scripts/source_data/build_source_data_v4.py` | 3162 | review remark |
| `10_doublet_reanalysis/rerun/scripts/source_data/build_source_data_v4.py` | 3163 | review remark |
| `10_doublet_reanalysis/rerun/scripts/source_data/build_source_data_v4.py` | 3164 | review remark |
| `10_doublet_reanalysis/rerun/scripts/source_data/build_source_data_v4.py` | 3165 | review remark |
| `10_doublet_reanalysis/rerun/scripts/source_data/build_source_data_v4.py` | 3166 | review remark |
| `10_doublet_reanalysis/rerun/scripts/source_data/build_source_data_v4.py` | 3259 | review remark |
| `10_doublet_reanalysis/rerun/tests/smoke_empty_set.py` | 2 | review tooling |
| `10_doublet_reanalysis/rerun/tests/smoke_g2_settings.py` | 2 | review tooling |
| `10_doublet_reanalysis/rerun/tests/smoke_new_naming.py` | 52 | review tooling |
| `10_doublet_reanalysis/rerun/tests/test_guard.py` | 31 | review tooling |
| `10_doublet_reanalysis/rerun/tests/test_m00_semantic.py` | 2 | review tooling |
| `10_doublet_reanalysis/rerun/tests/test_m00_w2_semantic.py` | 29 | review tooling |
| `10_doublet_reanalysis/rerun/tests/test_r01_r04.py` | 2 | review record reference |
| `10_doublet_reanalysis/rerun/tests/test_r01_r04.py` | 2 | review tooling |
| `10_doublet_reanalysis/rerun/tests/test_r01_r04.py` | 3 | review record reference |
| `10_doublet_reanalysis/rerun/tests/w2_cellchat_aucell_tools.py` | 5 | review record reference |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 3 | review tooling |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 37 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 57 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 58 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 59 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 60 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 61 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 62 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 63 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 64 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 65 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 66 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 67 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 68 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 69 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 70 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 84 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 85 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 92 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 93 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 100 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 114 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 117 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 183 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 193 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 248 | review tooling |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 249 | review tooling |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 250 | review tooling |
| `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv` | 251 | review tooling |
| `10_doublet_reanalysis/rerun/w2_local_rest/make_patch.py` | 5 | review record reference |
| `10_doublet_reanalysis/rerun/w2_local_rest/make_patch.py` | 24 | review record reference |
| `10_doublet_reanalysis/rerun/w2_local_rest/make_patch.py` | 30 | review record reference |
| `10_doublet_reanalysis/rerun/w2_local_rest/make_patch.py` | 44 | review record reference |
| `10_doublet_reanalysis/rerun/w2_local_rest/make_patch.py` | 118 | comment wording |
| `10_doublet_reanalysis/rerun/w2_local_rest/make_patch.py` | 119 | review record reference |
| `10_doublet_reanalysis/rerun/w2_local_rest/make_patch.py` | 122 | comment wording |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 5 | review record reference |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 74 | review tooling |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 207 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 223 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 296 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 302 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 308 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 309 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 311 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 320 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 329 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 342 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 496 | review tooling |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 500 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 505 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 513 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 526 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 529 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 546 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 547 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 548 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 567 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 617 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 688 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 701 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 718 | review tooling |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 723 | review tooling |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 767 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 969 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 988 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 1038 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 1040 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 1151 | review tooling |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 1308 | audit folder name |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 1316 | review tooling |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 1322 | review record reference |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 1330 | review record reference |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 1333 | review record reference |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 1351 | review record reference |
| `10_doublet_reanalysis/rerun/w2_local_rest/spec.py` | 1423 | review record reference |
| `10_doublet_reanalysis/rerun/w2_local_rest/w2common.py` | 2 | review record reference |
| `10_doublet_reanalysis/server_scripts/01_doublet_calls.R` | 9 | review tooling |
| `10_doublet_reanalysis/server_scripts/01_doublet_calls.R` | 26 | review tooling |
| `10_doublet_reanalysis/server_scripts/04_stability_check.R` | 3 | review tooling |
| `10_doublet_reanalysis/server_scripts/04_stability_check.R` | 33 | review tooling |
| `10_doublet_reanalysis/server_scripts/04_stability_check.R` | 233 | review tooling |
| `10_doublet_reanalysis/server_scripts/05_pseudobulk_deseq2_12animals.R` | 11 | review tooling |
| `10_doublet_reanalysis/server_scripts/05_pseudobulk_deseq2_12animals.R` | 15 | review tooling |
| `10_doublet_reanalysis/server_scripts/05_pseudobulk_deseq2_12animals.R` | 20 | review tooling |
| `10_doublet_reanalysis/server_scripts/05_pseudobulk_edger_nebula_12animals.R` | 18 | review tooling |
| `10_doublet_reanalysis/server_scripts/05_pseudobulk_edger_nebula_12animals.R` | 22 | review tooling |
| `10_doublet_reanalysis/server_scripts/05_pseudobulk_edger_nebula_12animals.R` | 26 | review tooling |
| `10_doublet_reanalysis/server_scripts/05_pseudobulk_edger_nebula_12animals.R` | 32 | review tooling |
| `10_doublet_reanalysis/server_scripts/05_pseudobulk_edger_nebula_12animals.R` | 37 | review tooling |
| `10_doublet_reanalysis/server_scripts/05_pseudobulk_edger_nebula_12animals.R` | 42 | review tooling |
| `10_doublet_reanalysis/server_scripts/05_pseudobulk_edger_nebula_12animals.R` | 46 | review tooling |
| `10_doublet_reanalysis/server_scripts/06_design_A_labels.R` | 16 | review tooling |
| `10_doublet_reanalysis/server_scripts/_common.R` | 6 | review record reference |
| `10_doublet_reanalysis/server_scripts/_common.R` | 6 | review tooling |
| `10_doublet_reanalysis/server_scripts/_common.R` | 7 | review record reference |
| `10_doublet_reanalysis/server_scripts/_common.R` | 72 | review tooling |
| `10_doublet_reanalysis/server_scripts/_common.R` | 225 | review tooling |
| `10_doublet_reanalysis/server_scripts/_notify.sh` | 2 | review tooling |
| `10_doublet_reanalysis/server_scripts/_notify.sh` | 13 | review tooling |
| `10_doublet_reanalysis/server_scripts/_notify.sh` | 16 | review tooling |
| `10_doublet_reanalysis/server_scripts/_notify.sh` | 21 | review tooling |
| `10_doublet_reanalysis/server_scripts/_notify.sh` | 41 | host name |
| `10_doublet_reanalysis/server_scripts/_notify.sh` | 41 | review tooling |
| `10_doublet_reanalysis/server_scripts/_notify.sh` | 65 | review tooling |
| `10_doublet_reanalysis/server_scripts/_notify.sh` | 204 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/L00_preflight.R` | 6 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/L01_export_metadata.R` | 20 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/L01_export_metadata.R` | 99 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/L06_write_genesets.R` | 5 | review record reference |
| `10_doublet_reanalysis/server_scripts/downstream/L06_write_genesets.R` | 22 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/L07_module_scores.R` | 23 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/L12_export_h5ad_parts.R` | 14 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/L13_geo_export_processed.R` | 4 | machine name |
| `10_doublet_reanalysis/server_scripts/downstream/L15_cluster_markers.R` | 27 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/L15_cluster_markers.R` | 32 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/_dr_env.R` | 89 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/analysis_pt_ct_markers.R` | 9 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/background/L14_allele_pileup.sh` | 28 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/cellchat/S11_cellchat_LR_dotplot.R` | 2 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/cellchat/cellchat_one_genotype.R` | 25 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/cellwise/sv3_cw136_mixed_model.R` | 19 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/cellwise/sv4_cw_by_celltype.R` | 10 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/compare/replay_compare_w2int.py` | 2 | review record reference |
| `10_doublet_reanalysis/server_scripts/downstream/compare/replay_compare_w2int.py` | 5 | comment wording |
| `10_doublet_reanalysis/server_scripts/downstream/pb_top12_per_mouse.R` | 13 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/pb_top12_per_mouse.R` | 14 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/pn_extra_genes.R` | 14 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/replay_w2/run_replay_w2_de_extras.sh` | 5 | review record reference |
| `10_doublet_reanalysis/server_scripts/downstream/scenic/L11_env_snapshot.py` | 3 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/scenic/L11_export_auc.py` | 122 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/scenic/L11_scenic_aucell.sh` | 19 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/scenic/L11s_seed_sweep.sh` | 2 | review record reference |
| `10_doublet_reanalysis/server_scripts/downstream/trx40/T00_sync_check.sh` | 14 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/trx40/T00_sync_check.sh` | 18 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/trx40/T01_subcluster_umap.R` | 20 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/trx40/T02_scdrs.sh` | 25 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/trx40/T02_scdrs.sh` | 31 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/trx40/T03_build_sets.py` | 18 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/trx40/T03_magma_sets.sh` | 15 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/trx40/T_inputs_check.py` | 2 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/trx40/T_inputs_check.py` | 22 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/trx40/_trx40_env.sh` | 4 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/trx40/_trx40_env.sh` | 37 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/wave2/register_replay_step.sh` | 4 | review record reference |
| `10_doublet_reanalysis/server_scripts/downstream/wave2/register_replay_step.sh` | 23 | review tooling |
| `10_doublet_reanalysis/server_scripts/downstream/wave2/run_T02_short_replay.sh` | 2 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 4 | review record reference |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 4 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 15 | review record reference |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 21 | review record reference |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 25 | review record reference |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 28 | review record reference |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 33 | review record reference |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 36 | review record reference |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 42 | review record reference |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 46 | review record reference |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 60 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 70 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 89 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 98 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 105 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 108 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 118 | host name |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 142 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 163 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 200 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 203 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 260 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 261 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 330 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 374 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 398 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 419 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 439 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 542 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 567 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 577 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 659 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_downstream.sh` | 703 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_stage1.sh` | 4 | review record reference |
| `10_doublet_reanalysis/server_scripts/run_stage1.sh` | 4 | review tooling |
| `10_doublet_reanalysis/server_scripts/run_stage1.sh` | 23 | review tooling |

The sha256 values that `10_doublet_reanalysis/rerun/EDITS.tsv` and `10_doublet_reanalysis/rerun/w2_local_rest/EDITS_w2_local_rest.tsv`
record for the package files they copied are those of the package of 2026-10-21, before the wording edits; the files they name are
the same files.

Folder names in project paths (the `source_in_project` column of MANIFEST.tsv and paths inside the code) are written after the
renaming of the internal audit folders and differ in that respect from the names in the authors' project. One file name is written
the same way: the Methods edit list that `10_doublet_reanalysis/rerun/scripts/08_supplementary_data/r17m_notes.py` reads (not included)
appears as edits_R17m_A.json.
