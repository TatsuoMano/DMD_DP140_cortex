#!/usr/bin/env python3
"""M12 hook for Figure 7d (RERUN_PLAN.md 5-3 M12, F1): run Manuscript/Figures/figures_for_final/_F6_v4_fig7d_hivep2.py on
the L11 tables of the mirror of $DR_VARIANT.

The panel script already takes --auc (per-animal AUCell, Sample, Condition, one column per regulon) and --limma (the R/limma
table used as a cross-check of its own moderated p and BH q over the 192 regulons; the script stops when they disagree).
This hook only resolves the two inputs through the path table, never from the original folders:
  --auc   2026-04-27_results_inventory/F6_SCENIC/F6C_per_mouse_AUC.csv           (L11, fetched by M00)
  --limma 2026-04-27_results_inventory/F6_SCENIC/F6_limma_dp140_regulon_stats.csv (L11 F6_limma_dp140.R)
and passes --out unchanged. --out is required: the hook has no default, refuses the Illustrator-linked fixed-name panel
(the panel script refuses it too) and refuses the current v4 panel composite_nc_trial_v4/panels/v4_fig7d_hivep2_per_mouse
unless --final is given (F1 copies the panels folder to _before_DR_<date>/ before any final redraw, RERUN_PLAN.md section 1).
Usage:
  DR_VARIANT=main python3 rerun/scripts/new/M12_fig7d_hivep2_hook.py --out <dir>/v4_fig7d_hivep2_per_mouse
  DR_VARIANT=main python3 rerun/scripts/new/M12_fig7d_hivep2_hook.py --final --out <Manuscript>/.../panels/v4_fig7d_hivep2_per_mouse
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../lib')))
import drpaths as DR
# --- end of retargeting preamble ---
import os, sys, argparse, subprocess

ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("--out", required=True, help="output stem (no extension) of the panel")
ap.add_argument("--final", action="store_true", help="allow the current v4 panel path (F1 only, after the _before_DR_ copy)")
ap.add_argument("--dry", action="store_true", help="print the command and stop")
a = ap.parse_args()
panel = os.path.join(DR.DMD_ROOT, "Manuscript", "Figures", "figures_for_final", "_F6_v4_fig7d_hivep2.py")
fixed = os.path.realpath(os.path.join(DR.DMD_ROOT, "Manuscript", "Figures", "figures_for_final", "Fig06", "fig6b_hivep2_per_mouse"))
v4 = os.path.realpath(os.path.join(DR.DMD_ROOT, "Manuscript", "Figures", "composite_nc_trial_v4", "panels", "v4_fig7d_hivep2_per_mouse"))
out = os.path.realpath(os.path.splitext(a.out)[0])
if out == fixed:
    raise SystemExit("refusing the Illustrator-linked fixed-name panel")
if out == v4 and not a.final:
    raise SystemExit("the current v4 panel is written only with --final (F1, after copying panels/ to _before_DR_<date>/)")
auc = DR.mirror("2026-04-27_results_inventory/F6_SCENIC/F6C_per_mouse_AUC.csv")
limma = DR.mirror("2026-04-27_results_inventory/F6_SCENIC/F6_limma_dp140_regulon_stats.csv")
cmd = [sys.executable, panel, "--auc", auc, "--limma", limma, "--out", out]
print(f"{DR.VARIANT}: " + " ".join(cmd), flush=True)
if not a.dry:
    raise SystemExit(subprocess.run(cmd).returncode)
