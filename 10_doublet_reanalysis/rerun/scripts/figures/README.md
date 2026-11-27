# R17 figure copies (stage 3 section 2, 2026-10-22)

Every mouse-data panel of the v4 composites, drawn from a mirror of the doublet rerun. The original panel scripts
(`Analysis/<old folder>/plot_*.py`, `Manuscript/Figures/figures_for_final/_*.py`) are not edited.

| File | Role |
|---|---|
| `make_copies.py` | Recipes: original script + exact replacements (inputs through `DR.mirror()`, set sizes and labels from the mirror, output to `composite_nc_trial_v4/panels/`). `python3 make_copies.py` rebuilds every copy and rewrites `FIG_EDITS.tsv`. |
| `_patch.py` | Inserts the drfig preamble after the module docstring and applies the replacements (each must match the stated number of times). |
| `FIG_EDITS.tsv` | Every replacement of every copy (copy, source, old, new, count). |
| `run_panels.py` | Runs the copies (and the Fig. 7d hook `../new/M12_fig7d_hivep2_hook.py --final`) in order: `python3 run_panels.py --mirror main [--only KEY ...] [--keep-going]`. |
| `M12b_analysis_lc_target_overlap.py` | Analysis step needed by Fig. 7c (G11b target overlap of the candidate regulons with the signature of the mirror); writes `results/LC/G11b_*` of the mirror. Not in `run_local.py`. |
| `../../lib/drfig.py` | `--mirror VARIANT` (no default), drpaths guard with the write rule widened to the panel folder only, `fixed()` (md5-checked original input: the frozen regulons), `fetched()` (sha256-checked file of `<mirror>/_fetched/` without a fetch-map row), `counts()`, `panel()`; `DRFIG_SINK=1` sends panels to `<mirror>/_run_logs/R17_panels/` (check runs). |

Check run on the replay mirror (old object): `DRFIG_SINK=1 python3 run_panels.py --mirror replay_e2e --only <all but 7d> --keep-going`
(log `rerun_replay_e2e/_run_logs/R17_panels_replay_e2e.log`). Report:
`Manuscript/Reviews/nc_rebuild_2026-09-28/v4/R17_figures_report.md`.
