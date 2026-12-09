#!/usr/bin/env python3
"""R17 figures (stage 3 section 2, 2026-10-22): draw every mouse-data panel of the v4 composites from a mirror.

Runs the copies made by make_copies.py (and the Figure 7d hook) with --mirror VARIANT, in the order below, from the
project root. Every copy writes to Manuscript/Figures/composite_nc_trial_v4/panels/ under its v4_* name with
figprov.save_figure. A failing step stops the run unless --keep-going.

usage: python3 run_panels.py --mirror main [--only KEY ...] [--keep-going]
"""
import os, sys, subprocess, argparse, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = (os.environ["DMD_ROOT"])
PY = "python3.13"

# key, copy (in this folder), arguments
STEPS = [
    ("4a", "plot_v4_fig3b_cw_volcano.py", []),
    ("4b", "plot_v4_fig3c_cw_top12_per_mouse.py", []),
    ("4c", "plot_fig3d_cw_down113_per_animal.py", []),
    ("4d", "plot_fig3e_cw_step_by_celltype.py", []),
    ("4e", "plot_fig4b_cw_subcluster_steps.py", []),
    ("S19E", "plot_fig4b_cw_subcluster_steps.py", ["--module", "PB_Down31"]),
    ("4f", "plot_fig4c_cw_subcluster_per_animal.py", []),
    ("S19F", "plot_fig4c_cw_subcluster_per_animal.py", ["--module", "PB_Down31"]),
    ("5a", "plot_v4_fig5a_cw_class_shift_universe.py", []),
    ("5b", "plot_v4_fig5b_membership_136.py", []),
    ("3b", "plot_subcluster_umap.py", ["--figsize", "2.205", "2.767", "--out", "v4_fig3b_subcluster_umap"]),
    ("3d", "_S13S14S15_supp_panels.py", ["--panel", "S15A", "--figsize", "2.205", "2.767", "--out", "v4_fig3d_human_mouse_correspondence"]),
    ("3c", "_F7_subcluster_PB.py", ["--figsize", "6.851", "2.767", "--no-ref-rows", "--only", "a", "--out", "v4_fig3b_subcluster_markers"]),    ("6a", "_F5A_cellchat_receiver.py", ["--figsize", "4.528", "2.767", "--panel", "scatter", "--out", "v4_fig6a_cellchat_scatter"]),
    ("6b", "_generate_cellchat_integration.py", ["--figsize", "4.685", "2.846", "--out", "v4_fig6b_dp140_specific_lr_pairs"]),
    ("6c", "_A3_tenm_adgrl.py", ["--figsize", "2.283", "5.983", "--out", "v4_fig6c_tenm_adgrl_focused"]),    ("7a", "plot_v4_fig7a_regulon_cellwise.py", []),
    ("M12b", "M12b_analysis_lc_target_overlap.py", []),          # analysis step: G11b tables of the mirror (input of 7c)
    ("7c", "plot_v4_fig7b_targets_136.py", []),
    ("7b+S21", "_F6_panels_PB50.py", ["--heatmap-figsize", "4.52755905511811", "2.204724409448819", "--heatmap-out", "v4_fig7b_regulon_heatmap"]),
    ("7d", "_F6_v4_fig7d_hivep2.py", ["--out", "v4_fig7d_hivep2_per_mouse"]),   # stage 3 (2026-10-22): the copy (p and q to two significant digits); was ../new/M12_fig7d_hivep2_hook.py --final
    ("S10A", "_S3F_per_mouse_pn_counts.py", ["--figsize", "3.034", "1.871", "--out", "v4_s10a_per_mouse_pn_counts"]),
    ("S10B", "plot_v4_s10c_cw_vsWT_volcanos.py", ["--width-in", "3.934", "--out", "v4_s10_cw_vsWT_volcanos_w100"]),
    ("S10C", "plot_v4_s10e_cw_3set.py", []),
    ("S10D", "plot_v4_s10d_cw_vs_pb_log2fc.py", []),
    ("S10E", "plot_v4_s10f_cw_loo.py", []),
    ("S10F", "plot_v4_s10b_celltype_landscape.py", ["--width-in", "3.484", "--out", "v4_s10_celltype_landscape_w88"]),
    ("S11A", "plot_v4_s11d_mixed_model.py", []),    ("S11B", "_S12_de_method_sensitivity.py", ["--panel", "A", "--figsize", "2.205", "2.205", "--out", "v4_s11b_edger"]),
    ("S11C", "_S12_de_method_sensitivity.py", ["--panel", "B", "--figsize", "2.205", "2.205", "--out", "v4_s11c_nebula"]),
    ("S11D", "_S12_de_method_sensitivity.py", ["--panel", "C", "--figsize", "2.205", "2.205", "--out", "v4_s11d_fgsea"]),    ("S12A", "plot_s12a_cw_qc_corr.py", []),
    ("S12B", "plot_s12b_cw_qc_models.py", []),
    ("S13A", "plot_v4_s13a_overlap_136.py", []),
    ("S13B", "plot_s13b_cw_down113_donor.py", []),    ("S14A", "_C1_enrichment_sensitivity.py", ["--panel", "A", "--figsize", "3.366", "2.392", "--out", "v4_s14a_enrichment"]),
    ("S14B", "_C1_enrichment_sensitivity.py", ["--panel", "B", "--figsize", "3.366", "2.392", "--out", "v4_s14b_matched_null"]),
    ("S14C", "plot_v4_fig5c_string_136.py", []),    ("S15", "_S15_scdrs_three_gwas.py", ["--panel", "all"]),    ("S17", "plot_S20_diff_heatmap.py", []),    ("S19A", "_F3C_per_mouse_PB_top12.py", ["--figsize", "2.884", "2.846", "--out", "v4_s19a_pb_top12_per_mouse"]),
    ("S19B", "plot_v4_s19a_pb_volcano.py", []),
    ("S19C", "analysis_pb_modules_panels.py", ["--figsize", "1.683", "2.846", "--out", "v4_s19c_pb_down31_per_animal", "--panel", "D", "--set-name", "auto", "--set-qual", " (animal-level)", "--axes-rect", "0.30062", "0.06988", "0.67462", "0.78851"]),
    ("S19D", "analysis_pb_modules_panels.py", ["--figsize", "2.283", "2.846", "--out", "v4_s19d_pb_step_by_celltype", "--panel", "E", "--set-name", "auto", "--set-qual", " (animal-level)", "--axes-rect", "0.2804", "0.15757", "0.70135", "0.70083"]),    ("S20A", "_F4A_ranked_shift_universe_primary.py", []),
    ("S20B", "_F4B_membership_PB50.py", ["--figsize", "4.528", "2.205", "--out", "v4_s20b_pb_membership"]),
    ("S20C", "_F4C_string_PB50.py", ["--out", "v4_s20c_pb_string"]),    ("S22", "plot_s22_gradient_panels.py", []),
    ("S8C", "plot_s8_brainspan_cw_module.py", []),    ("S9", "_S2_mouse_umaps.py", []),    ("S16", "_A6_gandal_crossdisorder.py", ["--figsize", "6.85", "2.205", "--out", "v4_s16_gandal_concordance"]),
    ("S18A", "_S10AB_LR_dotplots.py", ["--figsize", "2.205", "2.785", "--out", "v4_s18a_lr_dotplot_genotype", "--panel", "A"]),
    ("S18B", "_S10AB_LR_dotplots.py", ["--figsize", "4.528", "2.785", "--out", "v4_s18b_ligand_dotplot_by_celltype", "--panel", "B"]),   # R24 (R-L2-53, 2026-12-10): S18A and S18B 2.205 to 2.785 in tall (cells 4x5 and 8x5 of a 12-column grid), the 22 gene rows of A no longer touch
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mirror", required=True)
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--keep-going", action="store_true")
    a = ap.parse_args()
    fails = []
    for key, script, args in STEPS:
        if a.only and key not in a.only:
            continue
        # copies take --mirror; the M12 hook (rerun/scripts/new/) reads DR_VARIANT
        cmd = [PY, os.path.join(HERE, script), *args] + (["--mirror", a.mirror] if os.path.dirname(script) == "" else [])
        print(f"##### {key}: {script} {' '.join(args)}", flush=True)
        t = time.time()
        r = subprocess.run(cmd, cwd=ROOT, env=dict(os.environ, DR_VARIANT=a.mirror))
        print(f"##### {key}: exit {r.returncode} ({time.time() - t:.1f} s)", flush=True)
        if r.returncode:
            fails.append(key)
            if not a.keep_going:
                break
    print("failed:", fails or "none")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
