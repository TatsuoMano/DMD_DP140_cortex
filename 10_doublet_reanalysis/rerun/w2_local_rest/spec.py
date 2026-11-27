"""Stage 2, wave 2, local rest: SPEC entries, path-table rows, placement rows and local steps for the remaining local steps of
RERUN_PLAN.md 5-3 (M01, M02 rest, M03, M04, M05, M07 rest, M08, M09, M10, M13, M14, M15).

Written so that rerun/retarget_local.py, rerun/dr_paths.tsv, rerun/dr_fetch_map.tsv and rerun/run_local.py can include it
with a small patch (review record stage2_wave2_local_rest_driver_patch): retarget_local.py calls apply_w2(SPEC, NEW)
and reads the source of a copy from SRC_W2 when the script is not in the code-release package; dr_paths.tsv and
dr_fetch_map.tsv get the rows below; run_local.py appends STEPS_W2. Until the patch is applied, rerun/w2_local_rest/build.py
writes the copies and rerun/w2_local_rest/harness.py runs them with the rows below added to the path table in memory.

Each SPEC edit: (old, new, count, kind, reason) as in retarget_local.py.
"""
import os

# ---------------------------------------------------------------- path table rows (dr_paths.tsv)
# (prefix, producer, scope, note). REPLACE_PREFIX: rows of the current table replaced by finer rows.
REPLACE_PREFIX = {
    "2026-09-03_full_reaudit/B_expressed_universe/": [
        ("2026-09-03_full_reaudit/B_expressed_universe/expressed_universe_baseMean5.txt", "M06", "wave1",
         "file-level since wave 2 (local rest): the expressed universe written by M06u; the folder also holds the public GO BP gmt "
         "(m5.go.bp.v2023.2.Mm.symbols.gmt, read by M08 g13 from the original folder) and old outputs listed below"),
        ("2026-09-03_full_reaudit/B_expressed_universe/GO_BP_by_universe.csv", "local_ref", "w2", "old output; reproduction reference of M08 g13 (replay mirrors only)"),
        ("2026-09-03_full_reaudit/B_expressed_universe/GO_BP_expression_matched_null.csv", "local_ref", "w2", "old output; reproduction reference of M08 g13 (replay mirrors only)"),
        ("2026-09-03_full_reaudit/B_expressed_universe/expression_matched_null.csv", "local_ref", "w2", "old output; reproduction reference of M07i analysis_03 (replay mirrors only)"),
        ("2026-09-03_full_reaudit/B_expressed_universe/expression_matched_null_robustness.csv", "none", "w2", "old output of the 136 set; not read by any retargeted script (listed so that it is never read from the original folder)"),
        ("2026-09-03_full_reaudit/B_expressed_universe/enrichment_by_universe.csv", "none", "w2", "old output of the 136 set; not read by any retargeted script"),
    ],
}
PATH_ROWS = [
    ("2026-09-25_celltype_proportions/", "M01", "w2", "cell-type proportions per animal (M01a)"),
]
# rows whose scope changes from planned to w2 (now read or written by a retargeted script)
SCOPE_W2 = []


# ---------------------------------------------------------------- placement rows (dr_fetch_map.tsv)
# (step, tier, server_file, mirror_rel, old_rel, note); step local_ref = old output used only as a reproduction reference
FETCH_ROWS = [
    ("L01", "full", "L01_denominators_by_animal.csv", "2026-04-27_results_inventory/S4_scCODA/L01_denominators_by_animal.csv", "-",
     "per animal: all, analysis-eligible, eligible of allowed types, unassigned, pending nuclei (RERUN_PLAN 2-1); read by M01a in new-data mirrors"),
    ("local_ref", "full", "-", "2026-09-03_full_reaudit/K_pb_modules/S4_covariate_sensitivity_PB.csv", "2026-09-03_full_reaudit/K_pb_modules/S4_covariate_sensitivity_PB.csv",
     "G3b reproduction reference (written by the panel script _S4_qc_sensitivity_PB.py; replay mirrors only)"),
]


# ---------------------------------------------------------------- local steps (run_local.py STEPS format)
# (id, script, args, outputs relative to the mirror, tiers); tier w2 = run by the wave-2 harness; full = main and replay
KP = "2026-09-03_full_reaudit/K_pb_modules"
LA = "2026-09-29_cellwise_primary/results/LA"
STEPS_W2 = [
    ("M02p", "05_mouse_differential/full_reaudit_K_pb_modules/analysis_pb_modules.py", [],
     [f"{KP}/pn_per_animal_modules.csv", f"{KP}/celltype_step_effects.csv", f"{KP}/subcluster_marker_scores.csv",
      f"{KP}/subcluster_marker_fractions.csv", f"{KP}/subcluster_genotype_steps.csv", f"{KP}/RESULTS.md"], {"full"}),
    ("M01a", "04_mouse_processing/celltype_proportions/analysis_celltype_proportions.py", [],
     ["2026-09-25_celltype_proportions/celltype_proportions_by_genotype.csv", "2026-09-25_celltype_proportions/nuclei_counts_per_animal.csv",
      "2026-09-25_celltype_proportions/RESULTS.md"], {"full"}),
    ("M02b", "05_mouse_differential/cellwise_primary_LA/analysis_G3b_covariate_sensitivity.py", [],
     [f"{LA}/G3b_covariate_models.tsv", f"{LA}/G3b_cell_correlations.tsv"], {"full"}),
    ("M02c", "05_mouse_differential/cellwise_primary_LA/analysis_G4_celltype_steps.py", [],
     [f"{LA}/G4_celltype_steps.tsv", f"{LA}/G4_exc_vs_glia.tsv", f"{LA}/G4_excluded_celltypes.tsv"], {"full"}),
    ("M02d", "05_mouse_differential/cellwise_primary_LA/analysis_G5_subcluster_steps.py", [],
     [f"{LA}/G5_subcluster_steps.tsv", f"{LA}/G5_subcluster_per_animal.tsv", f"{LA}/G5_small_pairs.tsv"], {"full"}),
]


# ---------------------------------------------------------------- SPEC entries
SPEC_W2 = {
    "05_mouse_differential/full_reaudit_K_pb_modules/analysis_pb_modules.py": [
        ('HERE = os.path.dirname(os.path.abspath(__file__)); D = f"{HERE}/data"',
         'import drsets as DS   # retargeted (wave 2): variant-aware set names and sizes (rerun/lib/drsets.py)\n'
         f'HERE = DR.out("{KP}"); D = DR.mirror("{KP}/data")', 1, "input",
         "module tables of the variant (L07) from the mirror; the tables of this step written into the mirror's K_pb_modules/ (the original wrote next to the script)"),
        ('SETS = ["PB_Down31", "PB_Up19", "PB_step17", "CW_Down113", "CW_Up23"]',
         'SETS = DS.scorable(DS.mod_with_old(["PB_Down31", "PB_Up19", "PB_step17", "CW_Down113", "CW_Up23"]))', 1, "semantic",
         "set list follows the naming of the mirror: old names (replay mirror, identical to the original list) or the new names plus the frozen _old sets (RERUN_PLAN 3-2, 5-3 M02); an empty new set is left out (audit F02); G3a's reproduction check in a new-data mirror needs every tested set here"),
        ('ok = agg.groupby("celltype").n_cells.min(); cts = [c for c in ok.index if ok[c] >= 20 and agg[agg.celltype == c].Sample.nunique() == 12]',
         'ok = agg.groupby("celltype").n_cells.min(); cts = [c for c in ok.index if ok[c] >= 20 and agg[agg.celltype == c].Sample.nunique() == 12]\n'
         'assert set(agg.celltype) <= set(DS.allowed_types()), "retargeted: a cell type of the module table is not an allowed type (RERUN_PLAN 2-1)"\n'
         'S2 = DS.scorable([DS.mod("PB_Down31"), DS.mod("CW_Down113")])   # retargeted: section-2 sets in the naming of the mirror',
         1, "semantic", "section 2 runs over the cell types of the L07 table, which holds the allowed types only (checked); its two sets are named in the naming of the mirror"),
        ('    for s in ["PB_Down31", "CW_Down113"]:\n        wt = sub.loc', '    for s in S2:\n        wt = sub.loc', 1, "semantic", "section-2 sets (S2)"),
        ('ct = pd.DataFrame(ct_rows).sort_values("PB_Down31_step140", ascending=False)',
         'ct = pd.DataFrame(ct_rows).sort_values(f"{S2[0]}_step140", ascending=False)', 1, "semantic", "sort column in the naming of the mirror (identical in the replay mirror)"),
        ('p_(ct[["celltype", "n_cells_total", "PB_Down31_step140", "PB_Down31_welch_p", "CW_Down113_step140", "CW_Down113_welch_p", "PB_Down31_baseline_WT"]].to_string(index=False, float_format=lambda x: f"{x:.3f}"))',
         'p_(ct[["celltype", "n_cells_total"] + [f"{s}_{x}" for s in S2 for x in ("step140", "welch_p")] + [f"{S2[0]}_baseline_WT"]].to_string(index=False, float_format=lambda x: f"{x:.3f}"))',
         1, "semantic", "printed columns in the naming of the mirror (same columns and order in the replay mirror)"),
        ('for s in ["PB_Down31", "CW_Down113"]:\n    p_(f"  {s}: median DP140 step', 'for s in S2:\n    p_(f"  {s}: median DP140 step', 1, "semantic", "section-2 sets (S2)"),
        ('    for s in ["PB_Down31", "CW_Down113", "PB_step17"]:', '    for s in DS.scorable([DS.mod("PB_Down31"), DS.mod("CW_Down113"), DS.mod("PB_step17")]):', 1, "semantic",
         "section-3 sets in the naming of the mirror"),
        ('ap = argparse.ArgumentParser(); ap.add_argument("--panel", default="both", choices=["D", "E", "both"])',
         'ap = argparse.ArgumentParser(); ap.add_argument("--panel", default="none", choices=["D", "E", "both", "none"])', 1, "semantic",
         "retargeted: the analysis step (M02p) draws no panel (default none); panels are F1's (RERUN_PLAN 5-4, N8), drawn with --panel into the mirror"),
        ('FIGD = (os.environ["DMD_ROOT"] + "/Manuscript/Figures/figures_for_final/Fig03")',
         'if A_.panel == "none":   # retargeted: tables only (M02p); RESULTS.md as at the end of the original\n'
         '    open(f"{HERE}/RESULTS.md", "w").write("\\n".join(out) + "\\n"); raise SystemExit(0)\n'
         'if DS.naming() == "new":\n'
         '    raise SystemExit("[retarget] the Fig 3D/E panels of this script name the old columns (PB_Down31); draw them in F1 from a copy that names the new sets")\n'
         f'FIGD = DR.out("{KP}/_panels_rerun")   # retargeted (N8): never figures_for_final', 1, "output",
         "panels never go to the Illustrator-linked figures_for_final (N8); without --panel the step writes the tables and RESULTS.md only"),
    ],
    "04_mouse_processing/celltype_proportions/analysis_celltype_proportions.py": [
        ('HERE = os.path.dirname(os.path.abspath(__file__))\n'
         'd = pd.read_csv(f"{HERE}/../2026-09-03_full_reaudit/K_pb_modules/data/per_cell_modules_all_celltypes.csv", usecols=["Sample", "Condition", "celltype42"])',
         'import drsets as DS   # retargeted (wave 2)\n'
         'HERE = DR.out("2026-09-25_celltype_proportions")\n'
         f'd = pd.read_csv(DR.mirror("{KP}/data/per_cell_modules_all_celltypes.csv"), usecols=["Sample", "Condition", "celltype42"])\n'
         '_allowed = DS.allowed_types()\n'
         'assert set(d.celltype42) <= set(_allowed), "retargeted: a nucleus of a type outside the allowed types (RERUN_PLAN 2-1)"',
         1, "input", "per-nucleus module table of the variant (L07; the analysis nuclei of the allowed types) from the mirror; outputs in the mirror's 2026-09-25_celltype_proportions/"),
        ('counts = pd.crosstab(d.Sample, d.celltype42)',
         'counts = pd.crosstab(d.Sample, d.celltype42)\n'
         'counts = counts.reindex(columns=[c for c in sorted(counts.columns) if c in _allowed] + [c for c in sorted(_allowed) if c not in counts.columns], fill_value=0)\n'
         'if not DS.replay():   # retargeted (RERUN_PLAN 2-1): denominators per animal from L01, unassigned and pending listed alongside\n'
         '    _den = pd.read_csv(DR.mirror("2026-04-27_results_inventory/S4_scCODA/L01_denominators_by_animal.csv")).set_index("Sample")\n'
         '    assert (counts.sum(axis=1) == _den.loc[counts.index, "n_eligible_allowed_types"]).all(), "nuclei per animal differ from L01 (eligible, allowed types)"\n'
         '    _den.loc[counts.index].to_csv(f"{HERE}/denominators_by_animal.csv")',
         1, "semantic",
         "the type columns are the allowed types (an allowed type without nuclei is a zero column, never dropped; identical columns in the replay mirror); in new-data mirrors the per-animal denominator (analysis-eligible nuclei of the allowed types) is checked against L01 and the L01 table (all, eligible, unassigned, pending) is written next to the results"),
    ],
    "05_mouse_differential/cellwise_primary_LA/analysis_G3b_covariate_sensitivity.py": [
        ('from _la_common import *', 'from _la_common import *\nimport drsets as DS   # retargeted (wave 2)', 1, "import", "variant-aware set names (rerun/lib/drsets.py)"),
        ('d = d[d.celltype42 == "PN_L6_Htr2c"].copy(); assert len(d) == 3482',
         'd = d[d.celltype42 == "PN_L6_Htr2c"].copy(); assert len(d) == DR.expected_n("PN_L6_Htr2c")', 1, "assert", "3482 replaced by the PN_L6_Htr2c count of dr_manifest.json"),
        ('for s in ["CW_Down113", "CW_Up23", "PB_Down31"]:', 'for s in DS.scorable(DS.mod_with_old(["CW_Down113", "CW_Up23", "PB_Down31"])):', 1, "semantic",
         "sets in the naming of the mirror (new sets and the frozen _old sets in the new naming); empty new sets left out"),
        ('old = pd.read_csv(f"{K}/S4_covariate_sensitivity_PB.csv"); pr = res[(res.set == "PB_Down31") & (res.level == "cell")]\n'
         'assert np.allclose(pr.beta_mdx52_vs_mdx23.values, old.beta_mdx52_vs_mdx23.values) and np.allclose(pr.se.values, old.se.values)',
         f'_ref = DS.old_reference(DR.mirror("{KP}/S4_covariate_sensitivity_PB.csv", must_exist=False), "G3b PB Down cell-level models")\n'
         'if _ref is not None:   # retargeted: the old S4 table is an old output (replay mirrors only)\n'
         '    old = pd.read_csv(_ref); pr = res[(res.set == DS.mod("PB_Down31")) & (res.level == "cell")]\n'
         '    assert np.allclose(pr.beta_mdx52_vs_mdx23.values, old.beta_mdx52_vs_mdx23.values) and np.allclose(pr.se.values, old.se.values)',
         1, "semantic", "reproduction of the old S4 table in the replay mirrors only (old reference placed by M00 as local_ref); never compared with old values on new data"),
    ],
    "05_mouse_differential/cellwise_primary_LA/analysis_G4_celltype_steps.py": [
        ('from _la_common import *', 'from _la_common import *\nimport drsets as DS   # retargeted (wave 2)\n'
         'SETS3 = DS.scorable(DS.mod_with_old(["CW_Down113", "CW_Up23", "PB_Down31"]))', 1, "import", "variant-aware set names"),
        ('cts = [c for c in ok.index if ok[c] >= 20 and nan_[c] == 12]',
         'cts = [c for c in ok.index if ok[c] >= 20 and nan_[c] == 12]\n'
         'assert set(ok.index) <= set(DS.allowed_types()), "retargeted: a cell type of the module table is not an allowed type (RERUN_PLAN 2-1)"',
         1, "semantic", "cell types of the L07 table are the allowed types (checked); the >= 20 nuclei in all 12 animals rule unchanged (a zero-animal type is listed as excluded)"),
        ('    for s in ["CW_Down113", "CW_Up23", "PB_Down31"]:\n        s140, s427', '    for s in SETS3:\n        s140, s427', 1, "semantic", "sets (SETS3)"),
        ('old = pd.read_csv(f"{K}/celltype_step_effects.csv").set_index("celltype")\nfor s in ["CW_Down113", "PB_Down31"]:\n',
         f'_ref = DS.same_mirror_reference(DR.mirror("{KP}/celltype_step_effects.csv", must_exist=False), "G4 vs analysis_pb_modules.py (M02p)")\n'
         'old = pd.read_csv(_ref).set_index("celltype") if _ref else None\n'
         'for s in (DS.scorable([DS.mod("CW_Down113"), DS.mod("PB_Down31")]) if _ref else []):\n',
         1, "semantic", "consistency with celltype_step_effects.csv of the same mirror (M02p; in the replay mirror the M02p rerun, byte-identical to the old file)"),
        ('for s in ["CW_Down113", "CW_Up23", "PB_Down31"]:\n    r = res[res.set == s]', 'for s in SETS3:\n    r = res[res.set == s]', 1, "semantic", "sets (SETS3)"),
    ],
    "05_mouse_differential/cellwise_primary_LA/analysis_G5_subcluster_steps.py": [
        ('from _la_common import *', 'from _la_common import *\nimport drsets as DS   # retargeted (wave 2)', 1, "import", "variant-aware set names"),
        ('pm = pd.read_csv(f"{KD}/PN_L6_Htr2c_subclusters_markers_modules.csv"); assert len(pm) == 3482',
         'pm = pd.read_csv(f"{KD}/PN_L6_Htr2c_subclusters_markers_modules.csv")\n'
         '_sc = DR.manifest().get("PN_L6_Htr2c", {}).get("subclusters")   # retargeted: nuclei with a kept sub-cluster label (L00), or the old 3,482\n'
         'assert len(pm) == (sum(_sc.values()) if _sc else DR.expected_n("PN_L6_Htr2c")), (len(pm), _sc)',
         1, "assert", "3482 replaced by the number of PN_L6_Htr2c nuclei with a kept sub-cluster label in dr_manifest.json (L00; the old 3,482 in the replay mirror built from old outputs)"),
        ('SUB = sorted(pm.subcluster.unique()); SETS = ["CW_Down113", "CW_Up23", "PB_Down31"]',
         'SUB = sorted(pm.subcluster.unique()); SETS = DS.scorable(DS.mod_with_old(["CW_Down113", "CW_Up23", "PB_Down31"]))', 1, "semantic",
         "sets in the naming of the mirror; empty new sets left out"),
        ('pb = res[res.set == "PB_Down31"]\nassert [round(float(v), 2) for v in pb.eqwt_step140] == [0.38, 0.27, 0.45, 0.28], pb.eqwt_step140.tolist()\n'
         'old = pd.read_csv(f"{K}/subcluster_genotype_steps.csv")\nfor s in ["CW_Down113", "PB_Down31"]:\n',
         'if DS.replay():   # retargeted: the old values asserted against _F7_subcluster_PB.py hold on the old object only\n'
         '    pb = res[res.set == DS.mod("PB_Down31")]\n'
         '    assert [round(float(v), 2) for v in pb.eqwt_step140] == [0.38, 0.27, 0.45, 0.28], pb.eqwt_step140.tolist()\n'
         f'_ref = DS.same_mirror_reference(DR.mirror("{KP}/subcluster_genotype_steps.csv", must_exist=False), "G5 pooled steps vs analysis_pb_modules.py (M02p)")\n'
         'old = pd.read_csv(_ref) if _ref else None\n'
         'for s in (DS.scorable([DS.mod("CW_Down113"), DS.mod("PB_Down31")]) if _ref else []):\n',
         1, "semantic", "the 0.38/0.27/0.45/0.28 assert (old values) in the replay mirrors only; the pooled steps checked against subcluster_genotype_steps.csv of the same mirror (M02p)"),
    ],
}

# scripts whose source is not in the code-release package (6 N2, N3): package path of the copy -> source relative to Analysis/
SRC_W2 = {}

# new scripts written for wave 2 (no package source; preamble in the file), relative to rerun/scripts/
NEW_W2 = []

# edits of SPEC entries that already exist in retarget_local.py (shared copies): rel -> list of (match on the old text of
# an existing edit -> replacement edit tuple, or None to drop it), and edits appended after the existing ones
SHARED_OVERRIDE = {}


def apply_w2(spec, new):
    """Merge the wave-2 entries into retarget_local.py's SPEC and NEW (in place) and return the source table."""
    for rel, edits in SPEC_W2.items():
        if rel in spec:
            raise SystemExit(f"[w2] {rel} is already in SPEC; use SHARED_OVERRIDE")
        spec[rel] = list(edits)
    for rel, ov in SHARED_OVERRIDE.items():
        cur = spec[rel]
        for match, repl in ov.get("replace", []):
            hits = [i for i, e in enumerate(cur) if e[0].startswith(match) or e[1].startswith(match)]
            if len(hits) != 1:
                raise SystemExit(f"[w2] override of {rel}: {len(hits)} edits match {match[:60]!r}")
            if repl is None:
                cur.pop(hits[0])
            else:
                cur[hits[0]] = repl
        cur.extend(ov.get("append", []))
    for n in NEW_W2:
        if n not in new:
            new.append(n)
    return dict(SRC_W2)


# ================================================================ M03: G16 step decomposition, SV report numbers
LD = "2026-09-29_cellwise_primary/results/LD"
SV = "2026-09-29_cellwise_primary/results/server"
CP = "2026-09-03_full_reaudit/audit_pb/data"
F3_REL = "2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"
STEPS_W2 += [
    ("M03a", "05_mouse_differential/cellwise_primary_LD/analysis_G16_step_decomposition.py", [],
     [f"{LD}/G16_genewise_136.tsv", f"{LD}/G16_summary.tsv", f"{LD}/G16_pattern_genes.tsv"], {"full"}),
    ("M03b", "05_mouse_differential/cellwise_primary_server/analysis_sv_report_numbers.py", [], [f"{SV}/sv_report_numbers.json"], {"full"}),
]
FETCH_ROWS += [
    ("local_ref", "full", "-", "2026-06-12_server_analysis/results/03_cell_type_specificity.csv", "2026-06-12_server_analysis/results/03_cell_type_specificity.csv",
     "pipeline.R step 3 output (old 8-animal design, not rerun: L03 runs step 1 only); M03b reproduction reference (replay mirrors only)"),
]
SPEC_W2["05_mouse_differential/cellwise_primary_LD/analysis_G16_step_decomposition.py"] = [
    ('OUT = os.path.dirname(os.path.abspath(__file__))\n'
     'PB = f"{ROOT}/Analysis/2026-06-12_server_analysis/results"\n'
     'CW = f"{ROOT}/Analysis/2026-09-29_cellwise_primary/results/server"\n'
     'G136 = f"{ROOT}/Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"\n'
     'PAT = f"{ROOT}/Analysis/2026-09-03_full_reaudit/audit_pb/data/04_three_contrast_gene_patterns.csv"',
     'import drsets as DS   # retargeted (wave 2)\n'
     f'OUT = DR.out("{LD}")\n'
     'PB = DR.mirror("2026-06-12_server_analysis/results")\n'
     f'CW = DR.mirror("{SV}")\n'
     f'G136 = DR.mirror("{F3_REL}")\n'
     f'PAT = DR.mirror("{CP}/04_three_contrast_gene_patterns.csv", must_exist=False)   # M04 output of the same mirror',
     1, "input", "DESeq2 (L03), cell-wise tables (L02), signature (L02w) of the variant and M04's pattern table of the same mirror; outputs in the mirror's LD/"),
    ('    assert (g.dp140_effect == "DP140_loss_Down").sum() == 113 and (g.dp140_effect == "DP140_loss_Up").sum() == 23\n'
     '    grp = dict(zip(g.gene, g.dp140_effect.map({"DP140_loss_Down": "Down-113", "DP140_loss_Up": "Up-23"})))',
     '    _sig, _n = DS.signature()   # retargeted: counts of the mirror (the old 113/23 asserted in the replay mirrors)\n'
     '    assert (g.dp140_effect == "DP140_loss_Down").sum() == _n["down"] and (g.dp140_effect == "DP140_loss_Up").sum() == _n["up"]\n'
     '    GD, GU = DS.label("Down-113"), DS.label("Up-23")   # retargeted: group labels without the old counts in new-data mirrors\n'
     '    grp = dict(zip(g.gene, g.dp140_effect.map({"DP140_loss_Down": GD, "DP140_loss_Up": GU})))',
     1, "assert", "113/23 from the signature of the mirror (signature_summary.json; asserted as 113/23 in the replay mirrors); group labels Down/Up in new-data mirrors"),
    ('        for G in ["Down-113", "Up-23"]:', '        for G in [GD, GU]:', 1, "semantic", "group labels (GD, GU)"),
    ('    d31 = pb[(pb.direct_sig) & (pb.direct_lfc > 0)]',
     '    d31 = pb[pb.index.isin(DS.pb_sets()[1])]   # retargeted: the PB Down set of the mirror (padj < 0.05 and log2FC > 0 in the replay mirrors, the L06 rule elsewhere)',
     1, "semantic", "PB Down set by the rule of the mirror (same rows and order as the original mask in the replay mirrors; checked equal to L06 PB_Down in new-data mirrors)"),
    ('group="PB Down-31 (direct padj<0.05, higher in mdx23)"', 'group=DS.label("PB Down-31 (direct padj<0.05, higher in mdx23)")', 1, "semantic", "label without the count in new-data mirrors"),
    ('add(unit="cell-wise avg_log2FC", group="all 21,823 genes", n=len(cw),', 'add(unit="cell-wise avg_log2FC", group=f"all {len(cw):,} genes", n=len(cw),', 1, "semantic",
     "gene count of the cell-wise table of the mirror (21,823 in the replay mirrors)"),
    ('    ref = pd.read_csv(PAT); ref17 = set(ref.direct_gene[ref.three_contrast_FDR_supported_candidate])\n'
     '    assert set(pbpat.index[pbpat]) == ref17 and len(ref17) == 17, (sorted(set(pbpat.index[pbpat]) ^ ref17))',
     '    _pat = DS.same_mirror_reference(PAT, "G16 animal-level pattern vs M04 04_three_contrast_gene_patterns.csv")\n'
     '    if _pat:   # retargeted: the same mirror\'s M04 table; 17 asserted in the replay mirrors only\n'
     '        ref = pd.read_csv(_pat); ref17 = set(ref.direct_gene[ref.three_contrast_FDR_supported_candidate])\n'
     '        assert set(pbpat.index[pbpat]) == ref17 and (len(ref17) == 17 or not DS.replay()), (sorted(set(pbpat.index[pbpat]) ^ ref17))\n'
     '    else:\n'
     '        ref17 = set(pbpat.index[pbpat])',
     1, "semantic", "pattern genes checked against M04 of the same mirror (17 asserted in the replay mirrors); without M04 the pattern set computed here is used"),
    ('    for uni_lab, t in [("PB baseMean>=5 (7,687)", cw.loc[cw.index.isin(expr5)]), ("all genes (21,823)", cw)]:',
     '    for uni_lab, t in [(f"PB baseMean>=5 ({len(expr5):,})", cw.loc[cw.index.isin(expr5)]), (f"all genes ({len(cw):,})", cw)]:', 1, "semantic",
     "universe labels with the sizes of the mirror (7,687 and 21,823 in the replay mirrors)"),
    ('("BH FDR<0.05 on Wilcoxon p (all 21,823 genes)", lambda k, t=t: t[f"{k}_fdr"])', '(f"BH FDR<0.05 on Wilcoxon p (all {len(cw):,} genes)", lambda k, t=t: t[f"{k}_fdr"])', 1, "semantic",
     "gene count of the mirror"),
    ('                             n_Down113=sum(grp.get(x) == "Down-113" for x in gl), n_Up23=sum(grp.get(x) == "Up-23" for x in gl),',
     '                             n_Down113=sum(grp.get(x) == GD for x in gl), n_Up23=sum(grp.get(x) == GU for x in gl),', 1, "semantic", "group labels (GD, GU)"),
    ('    gw.reset_index().to_csv(f"{OUT}/G16_genewise_136.tsv", sep="\\t", index=False)',
     '    DS.relabel_frame(gw.reset_index()).to_csv(f"{OUT}/G16_genewise_136.tsv", sep="\\t", index=False)', 1, "semantic",
     "labels without the old counts in new-data mirrors (identity in the replay mirrors; the file keeps its name for the builders)"),
    ('    S.to_csv(f"{OUT}/G16_summary.tsv", sep="\\t", index=False)\n    P.to_csv(f"{OUT}/G16_pattern_genes.tsv", sep="\\t", index=False)',
     '    S = DS.relabel_frame(S); P = DS.relabel_frame(P)   # retargeted: labels without the old counts in new-data mirrors\n'
     '    S.to_csv(f"{OUT}/G16_summary.tsv", sep="\\t", index=False)\n    P.to_csv(f"{OUT}/G16_pattern_genes.tsv", sep="\\t", index=False)', 1, "semantic",
     "labels and column names (n_Down113 -> n_Down ...) without the old counts in new-data mirrors"),
]
SPEC_W2["05_mouse_differential/cellwise_primary_server/analysis_sv_report_numbers.py"] = [
    ('R = pathlib.Path(__file__).resolve().parent\nA = R.parents[2]  # .../Analysis\ncan = pd.read_csv(A / "2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv")',
     'import drsets as DS   # retargeted (wave 2)\n'
     f'R = pathlib.Path(DR.mirror("{SV}"))   # L02 and L05a-d tables of the variant; the json is written here\n'
     f'can = pd.read_csv(DR.mirror("{F3_REL}"))',
     1, "input", "server tables (L02, L05a-d) and signature (L02w) of the variant from the mirror; the json in the mirror's results/server/"),
    ('old = pd.read_csv(A / "2026-06-12_server_analysis/results/03_cell_type_specificity.csv")\nm = ct.merge(old, on="cell_type", how="outer")\n'
     'out["celltype"]["vs_03_table_nDE_equal"] = int((m.n_DE == m.n_sig_DEG).sum()); out["celltype"]["vs_03_rows"] = len(m)\n'
     'out["celltype"]["vs_03_mismatch"] = m.loc[m.n_DE != m.n_sig_DEG, ["cell_type", "n_DE", "n_sig_DEG"]].to_dict("records")',
     '_ref = DS.old_reference(DR.mirror("2026-06-12_server_analysis/results/03_cell_type_specificity.csv", must_exist=False), "SV4 vs pipeline.R step 3 table")\n'
     'if _ref is not None:   # retargeted: the old pipeline.R step-3 table exists for the old object only (L03 runs step 1)\n'
     '    old = pd.read_csv(_ref)\n'
     '    m = ct.merge(old, on="cell_type", how="outer")\n'
     '    out["celltype"]["vs_03_table_nDE_equal"] = int((m.n_DE == m.n_sig_DEG).sum()); out["celltype"]["vs_03_rows"] = len(m)\n'
     '    out["celltype"]["vs_03_mismatch"] = m.loc[m.n_DE != m.n_sig_DEG, ["cell_type", "n_DE", "n_sig_DEG"]].to_dict("records")',
     1, "semantic", "comparison with the old 03_cell_type_specificity.csv in the replay mirrors only"),
    ('pb = pd.read_csv(A / "2026-09-03_full_reaudit/K_pb_modules/data/PB_top12_per_mouse_cpm.csv")',
     f'pb = pd.read_csv(DR.mirror("{KP}/data/PB_top12_per_mouse_cpm.csv"))', 1, "input", "L08 table of the variant"),
    ('print(json.dumps(out, indent=1, default=str))',
     'if not DS.replay():   # retargeted: keys without the old counts (down113_* -> Down_* ...) in new-data mirrors\n'
     '    def _rk(o):\n'
     '        return {DS.label_key(k): _rk(v) for k, v in o.items()} if isinstance(o, dict) else o\n'
     '    out = _rk(out)\n'
     'print(json.dumps(out, indent=1, default=str))', 1, "semantic", "json keys without the old counts in new-data mirrors (identity in the replay mirrors)"),
]


# ================================================================ M04: audit_pb (animal-level auxiliary analyses)
PASSA = "2026-06-19_additional_9_analyses/passA"
A5_REL = "2026-06-19_additional_9_analyses/results/A5_per_mouse_modules.csv"
LOMO_REL = "2026-04-27_results_inventory/F3_DP140_effect_genes/F3_leave_one_mouse_out.csv"
PATH_ROWS += [
    (A5_REL, "local_ref", "w2", "file-level; old per-animal module table (A4_A5.R, 2026-06-19, not in the package, N1): read as the module input of M04/M05 in the replay mirrors only, where it must equal the PN_L6_Htr2c rows of the L07 per-animal table; new-data mirrors use those L07 rows"),
    ("2026-09-03_full_reaudit/audit_pb/", "M04", "w2", "analysis_audit_pb.py outputs (data/)"),
    ("2026-09-03_full_reaudit/J_pseudobulk_primary/", "M05", "w2", "(was wave1: reference copies only) analysis_pseudobulk_primary.py and analysis_ranked_control_contrasts.py outputs (N2)"),
]
REPLACE_PREFIX.update({
    "2026-09-03_full_reaudit/J_pseudobulk_primary/": [("2026-09-03_full_reaudit/J_pseudobulk_primary/", "M05", "w2",
        "M05a analysis_pseudobulk_primary.py and M05b analysis_ranked_control_contrasts.py (N2; sources in the project folder, not in the package); read by analysis_02 check_uppercase")],
    "2026-09-03_full_reaudit/audit_pb/": [("2026-09-03_full_reaudit/audit_pb/", "M04", "w2",
        "M04 analysis_audit_pb.py (data/); read by analysis_02 check_uppercase and M03a G16")],
})
PATH_ROWS[:] = [r for r in PATH_ROWS if r[0] not in ("2026-09-03_full_reaudit/audit_pb/", "2026-09-03_full_reaudit/J_pseudobulk_primary/")]
FETCH_ROWS += [
    ("replay_input", "full", "-", f"{PASSA}/A1_edgeR_QLF_mdx23_vs_mdx52.csv", f"{PASSA}/A1_edgeR_QLF_mdx23_vs_mdx52.csv",
     "old 8-animal edgeR (PassA_123_de_methods.R): the input of M04/M05 in the replay mirror built from old outputs only (M00 --source old places it; the server L04 is the 12-animal design and has no replay counterpart; the replay_e2e slot waits for L04 or the 8-animal tracking step of D-h)"),
    ("replay_input", "full", "-", f"{PASSA}/A3_fgsea_GOBP_mouse.csv", f"{PASSA}/A3_fgsea_GOBP_mouse.csv", "old fgsea on the 8-animal edgeR ranking (PassA3_mouse.R); as above"),
    ("local_ref", "full", "-", A5_REL, A5_REL, "N1: old per-animal modules; module input of M04/M05 in the replay mirrors, checked equal to the L07 PN_L6_Htr2c rows"),
    ("local_ref", "full", "-", LOMO_REL, LOMO_REL, "N7: 2026-04 one-animal-out table (12 top genes, 12 subsets); M04 replay mirrors only (new-data mirrors summarise L05a cw_loo_by_mouse.csv)"),
]
STEPS_W2 += [
    ("M04", "05_mouse_differential/full_reaudit_audit_pb/analysis_audit_pb.py", [],
     [f"{CP}/{f}" for f in ["00_input_audit.csv", "01_gene_hierarchy_membership.csv", "01_gene_hierarchy_summary.csv", "01_overlap_metrics.csv",
                           "02_hierarchy_enrichment.csv", "02_hierarchy_enrichment_directional.csv", "03_rank_competitive_tests.csv",
                           "03_expression_match_bin_sensitivity.csv", "03_cellwise_rank_concentration.csv", "03_cellwise_direction_concordance.csv",
                           "04_three_contrast_gene_patterns.csv", "04_three_contrast_summary.csv", "04_three_contrast_enrichment.csv",
                           "04_lfc_concordance.csv", "05_module_exact_permutation.csv", "05_module_group_summary.csv", "06_required_n_by_gene.csv",
                           "06_power_projection.csv", "06_required_n_summary.csv", "07_fgsea_summary.csv", "07_fgsea_synaptic_top30.csv",
                           "07_named_claim_gene_retention.csv", "07_leave_one_mouse_out_summary.csv", "run_summary.json"]], {"full"}),
]
SPEC_W2["05_mouse_differential/full_reaudit_audit_pb/analysis_audit_pb.py"] = [
    ('from __future__ import annotations\n\n', '', 1, "semantic",
     "removed so that the retargeting preamble can follow the docstring (a __future__ import must come first); the annotations of the script are evaluated lazily in Python 3.14 (PEP 649), so nothing changes"),
    ('SCRIPT = Path(__file__).resolve()\nROOT = SCRIPT.parents[4]\nOUT = SCRIPT.parents[1] / "data"\n',
     'import os, drsets as DS   # retargeted (wave 2)\n'
     'SCRIPT = Path(__file__).resolve()\nROOT = Path(os.environ["DMD_ROOT"])\n'
     f'OUT = Path(DR.out("{CP}"))   # retargeted: outputs in the mirror\n'
     '\n\ndef _rel(p):\n'
     '    """retargeted: label of an input = its path relative to the project as in the original run (the slot of the mirror\n'
     '    stands for the same Analysis/ path)."""\n'
     '    p = Path(p)\n'
     '    try:\n        return "Analysis/" + str(p.relative_to(DR.MIRROR))\n'
     '    except ValueError:\n        return str(p.relative_to(ROOT))\n',
     1, "output", "outputs in the mirror's audit_pb/data/; input labels keep the Analysis/ path of the slot"),
    ('DIRECT_FILE = ROOT / "Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"\n'
     'M23WT_FILE = ROOT / "Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_WT.csv"\n'
     'M52WT_FILE = ROOT / "Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx52_vs_WT.csv"\n'
     'EDGE_FILE = ROOT / "Analysis/2026-06-19_additional_9_analyses/passA/A1_edgeR_QLF_mdx23_vs_mdx52.csv"\n'
     'FGSEA_FILE = ROOT / "Analysis/2026-06-19_additional_9_analyses/passA/A3_fgsea_GOBP_mouse.csv"\n'
     'MODULE_FILE = ROOT / "Analysis/2026-06-19_additional_9_analyses/results/A5_per_mouse_modules.csv"\n'
     'CELLWISE_FILE = ROOT / "Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"\n'
     'LOMO_FILE = ROOT / "Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_leave_one_mouse_out.csv"\n'
     'UNIVERSE_FILE = ROOT / "Analysis/2026-09-03_full_reaudit/B_expressed_universe/expressed_universe_baseMean5.txt"\n'
     'REF_ROOT = ROOT / "Analysis/2026-04-27_results_inventory/public_gene_lists"',
     'DIRECT_FILE = Path(DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"))\n'
     'M23WT_FILE = Path(DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_WT.csv"))\n'
     'M52WT_FILE = Path(DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx52_vs_WT.csv"))\n'
     f'EDGE_FILE = Path(DR.mirror("{PASSA}/A1_edgeR_QLF_mdx23_vs_mdx52.csv"))   # L04 (12 animals); replay mirror: the old 8-animal table\n'
     f'FGSEA_FILE = Path(DR.mirror("{PASSA}/A3_fgsea_GOBP_mouse.csv"))\n'
     f'MODULE_FILE = Path(DR.mirror("{A5_REL}") if DS.replay() else DR.mirror("{KP}/data/per_animal_celltype_modules.csv"))   # N1\n'
     f'L07_FILE = Path(DR.mirror("{KP}/data/per_animal_celltype_modules.csv"))\n'
     f'CELLWISE_FILE = Path(DR.mirror("{F3_REL}"))\n'
     f'LOMO_FILE = Path(DR.mirror("{LOMO_REL}") if DS.replay() else DR.mirror("{SV}/cw_loo_by_mouse.csv"))   # N7\n'
     'UNIVERSE_FILE = Path(DR.mirror("2026-09-03_full_reaudit/B_expressed_universe/expressed_universe_baseMean5.txt"))\n'
     'REF_ROOT = Path(DR.orig("2026-04-27_results_inventory/public_gene_lists"))',
     1, "input",
     "DESeq2 (L03), edgeR and fgsea (L04; the replay mirror holds the old 8-animal tables), signature (L02w), universe (M06u) of the variant; N1: the per-animal modules are the old A5 table in the replay mirrors (checked equal to the L07 PN rows) and the L07 PN rows elsewhere; N7: the 2026-04 one-animal-out table in the replay mirrors and L05a cw_loo_by_mouse.csv elsewhere; public lists from the original folder"),
    ('    modules = pd.read_csv(MODULE_FILE)\n',
     '    modules = _modules()   # retargeted (N1)\n', 1, "semantic", "per-animal module table: see _modules()"),
    ('    if len(universe) != 7687:\n        raise ValueError(f"Expected 7,687 expressed genes, found {len(universe)}")',
     '    if len(universe) != 7687 and DS.replay():   # retargeted: the old 7,687 in the replay mirrors only\n        raise ValueError(f"Expected 7,687 expressed genes, found {len(universe)}")',
     1, "assert", "7,687 asserted in the replay mirrors only; elsewhere the universe of the mirror (M06u)"),
    ('def audit_inputs(', '''def _modules():
    """retargeted (N1, RERUN_PLAN 6): Sample, Condition, DP140_Down, DP140_Up per animal of PN_L6_Htr2c. New-data mirrors: the
    PN_L6_Htr2c rows of the L07 per-animal table (DP140_Down = CW_Down, DP140_Up = CW_Up; the same per-animal means of the
    signature's Down and Up sets that A5_per_mouse_modules.csv held). Replay mirrors: the old A5 table, checked equal to the
    L07 rows (the old Down-113 / Up-23 sets), so that the replacement is verified on the old object."""
    l7 = pd.read_csv(L07_FILE)
    l7 = l7[l7["celltype"] == "PN_L6_Htr2c"].copy()
    dn, up = DS.mod("CW_Down113"), DS.mod("CW_Up23")
    order = {"WT": 0, "mdx23": 1, "mdx52": 2}
    l7 = l7.assign(_o=l7["Condition"].map(order)).sort_values(["_o", "Sample"]).reset_index(drop=True)
    new = pd.DataFrame({"Sample": l7["Sample"], "Condition": l7["Condition"], "n": l7["n_cells"],
                        "DP140_Down": l7[dn], "DP140_Up": l7[up]})
    if not DS.replay():
        return new
    old = pd.read_csv(MODULE_FILE)
    o = old.set_index("Sample").loc[new["Sample"]]
    assert (o["Condition"].values == new["Condition"].values).all() and (o["n"].values == new["n"].values).all()
    assert np.allclose(o["DP140_Down"].values, new["DP140_Down"].values, rtol=0, atol=1e-12) and \\
        np.allclose(o["DP140_Up"].values, new["DP140_Up"].values, rtol=0, atol=1e-12), "A5 and the L07 PN_L6_Htr2c rows differ"
    print(f"[retarget] N1: A5_per_mouse_modules.csv equals the L07 PN_L6_Htr2c rows ({dn}, {up}) for all {len(new)} animals")
    return old


def audit_inputs(''', 1, "semantic", "N1: the module table and its equality check (replay mirrors)"),
    ('                "source_file": str(path.relative_to(ROOT)),', '                "source_file": _rel(path),', 1, "output", "input label (_rel)"),
    ('            "source_file": str(UNIVERSE_FILE.relative_to(ROOT)),', '            "source_file": _rel(UNIVERSE_FILE),', 1, "output", "input label (_rel)"),
    ('                "source_file": str(FGSEA_FILE.relative_to(ROOT)),', '                "source_file": _rel(FGSEA_FILE),', 1, "output", "input label (_rel)"),
    ('''    lomo = pd.read_csv(LOMO_FILE)
    pd.DataFrame(
        [
            {
                "source_file": str(LOMO_FILE.relative_to(ROOT)),
                "subsets": len(lomo),
                "min_consistent_of_12": int(lomo["n_consistent"].min()),
                "median_consistent_of_12": float(lomo["n_consistent"].median()),
                "max_consistent_of_12": int(lomo["n_consistent"].max()),
            }
        ]
    ).to_csv(OUT / "07_leave_one_mouse_out_summary.csv", index=False)''',
     '''    lomo = pd.read_csv(LOMO_FILE)
    if DS.replay():   # the 2026-04 table (12 top genes, 12 one-animal-out subsets); old object only
        row = {
                "source_file": _rel(LOMO_FILE),
                "subsets": len(lomo),
                "min_consistent_of_12": int(lomo["n_consistent"].min()),
                "median_consistent_of_12": float(lomo["n_consistent"].median()),
                "max_consistent_of_12": int(lomo["n_consistent"].max()),
            }
    else:   # retargeted (N7): one-animal-out re-calls of the signature (L05a, mdx23 and mdx52 animals)
        n_sig = DS.signature()[1]["called"]
        row = {"source_file": _rel(LOMO_FILE), "subsets": len(lomo), "signature_n": n_sig,
               "min_kept_same_definition": int(lomo["kept_136_same_def"].min()),
               "median_kept_same_definition": float(lomo["kept_136_same_def"].median()),
               "max_kept_same_definition": int(lomo["kept_136_same_def"].max())}
    pd.DataFrame([row]).to_csv(OUT / "07_leave_one_mouse_out_summary.csv", index=False)''', 1, "semantic",
     "N7: the 2026-04 table cannot be rebuilt from L05a (12 top genes in 12 subsets vs the signature in 8 mdx subsets); replay mirrors keep the old table and output, new-data mirrors write the L05a summary under its own column names"),
    ('            str(p.relative_to(ROOT))\n', '            _rel(p)\n', 1, "output", "input labels (_rel)"),
    ('    (OUT / "run_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\\n")',
     '    if not DS.replay():   # retargeted: labels and keys without the old counts in new-data mirrors\n'
     '        def _rk(o):\n'
     '            return {DS.label_key(k): _rk(v) for k, v in o.items()} if isinstance(o, dict) else o\n'
     '        summary = _rk(summary)\n'
     '        for f in sorted(OUT.glob("*.csv")):\n'
     '            if f.name != "05_module_group_summary.csv":   # two header rows and no labels\n'
     '                DS.relabel_frame(pd.read_csv(f, low_memory=False)).to_csv(f, index=False)\n'
     '    (OUT / "run_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\\n")',
     1, "semantic", "new-data mirrors: every table and the json of this step lose the old counts in labels (cellwise136_Down113 -> cellwise_Down, DESeq2_FDR50 -> DESeq2_FDR ...)"),
]

# ================================================================ M05: J_pseudobulk_primary (N2; sources in the project folder)
JP = "2026-09-03_full_reaudit/J_pseudobulk_primary"
JP_PKG = "06_gene_sets_genetics/full_reaudit_J_pseudobulk_primary"
SRC_W2.update({f"{JP_PKG}/analysis_pseudobulk_primary.py": f"{JP}/analysis_pseudobulk_primary.py",
               f"{JP_PKG}/analysis_ranked_control_contrasts.py": f"{JP}/analysis_ranked_control_contrasts.py"})
STEPS_W2 += [
    ("M05a", f"{JP_PKG}/analysis_pseudobulk_primary.py", [],
     [f"{JP}/pb_tiers.csv", f"{JP}/enrichment_by_tier.csv", f"{JP}/ranked_tests_pb.csv", f"{JP}/RESULTS.md"], {"full"}),
    ("M05b", f"{JP_PKG}/analysis_ranked_control_contrasts.py", [], [f"{JP}/ranked_tests_control_contrasts.csv"], {"full"}),
]
_EXEC = ('HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.expanduser("~/Dropbox/Research/DMD-research")\n'
         'R = f"{ROOT}/Analysis/2026-06-12_server_analysis/results"')
SPEC_W2[f"{JP_PKG}/analysis_pseudobulk_primary.py"] = [
    ('HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.expanduser("~/Dropbox/Research/DMD-research")\n'
     'R = f"{ROOT}/Analysis/2026-06-12_server_analysis/results"; RI = f"{ROOT}/Analysis/2026-04-27_results_inventory"\n'
     'REBUILD = f"{ROOT}/Analysis/2026-09-01_enrichment_rebuild/analysis_rebuild_enrichment_family.py"',
     'import drsets as DS   # retargeted (wave 2)\n'
     f'HERE = DR.out("{JP}"); ROOT = os.environ["DMD_ROOT"]\n'
     'R = DR.mirror("2026-06-12_server_analysis/results")\n'
     'REBUILD = DR.script("06_gene_sets_genetics/enrichment_rebuild/analysis_rebuild_enrichment_family.py")',
     1, "input", "DESeq2 tables of the variant; the definition block is exec'd from the retargeted copy (universe M06u, signature L02w, PB sets of the mirror); outputs in the mirror's J_pseudobulk_primary/"),
    ('PB50 = set(pb.loc[pb.padj < 0.05, "SYM"]); PB_down = set(pb.loc[(pb.padj < 0.05) & (pb.log2FoldChange > 0), "SYM"]); PB_up = PB50 - PB_down',
     '_m = DS.pb_mask(pb)   # retargeted: padj < 0.05 (replay mirrors) or the L06 rule (padj < 0.05 and |log2FC| > 0.25)\n'
     'PB50 = set(pb.loc[_m, "SYM"]); PB_down = set(pb.loc[_m & (pb.log2FoldChange > 0), "SYM"]); PB_up = PB50 - PB_down\n'
     'if not DS.replay():\n'
     '    assert PB_down == {g.upper() for g in DS.pb_sets()[1]} & U and PB_up == {g.upper() for g in DS.pb_sets()[2]} & U, "PB sets differ from L06"',
     1, "semantic", "PB tier rule of the mirror (identical sets in the replay mirrors; checked equal to L06 PB_Down/PB_Up in new-data mirrors)"),
    ('ed = pd.read_csv(f"{ROOT}/Analysis/2026-06-19_additional_9_analyses/passA/A1_edgeR_QLF_mdx23_vs_mdx52.csv")',
     f'ed = pd.read_csv(DR.mirror("{PASSA}/A1_edgeR_QLF_mdx23_vs_mdx52.csv"))', 1, "input", "edgeR of the variant (L04; replay mirror: the old 8-animal table)"),
    ('cw = pd.read_csv(f"{RI}/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv")', f'cw = pd.read_csv(DR.mirror("{F3_REL}"))', 1, "input", "signature of the variant (L02w)"),
    ('pd.DataFrame(rows).to_csv(f"{HERE}/enrichment_by_tier.csv", index=False)', 'DS.relabel_frame(pd.DataFrame(rows)).to_csv(f"{HERE}/enrichment_by_tier.csv", index=False)', 1, "semantic",
     "tier labels without the old counts in new-data mirrors"),
    ('pd.DataFrame([r for r in rk if r]).to_csv(f"{HERE}/ranked_tests_pb.csv", index=False)', 'DS.relabel_frame(pd.DataFrame([r for r in rk if r])).to_csv(f"{HERE}/ranked_tests_pb.csv", index=False)', 1, "semantic",
     "set labels without the old counts in new-data mirrors (the reference sets keep their names, which analysis_02 check_uppercase reads)"),
    ('mod = pd.read_csv(f"{ROOT}/Analysis/2026-06-19_additional_9_analyses/results/A5_per_mouse_modules.csv")',
     f'if DS.replay():   # N1: the old A5 table (checked equal to the L07 PN rows by M04)\n'
     f'    mod = pd.read_csv(DR.mirror("{A5_REL}"))\n'
     'else:   # the PN_L6_Htr2c rows of the L07 per-animal table (DP140_Down = CW_Down)\n'
     f'    _l7 = pd.read_csv(DR.mirror("{KP}/data/per_animal_celltype_modules.csv")); _l7 = _l7[_l7.celltype == "PN_L6_Htr2c"]\n'
     '    mod = pd.DataFrame({"Sample": _l7.Sample, "Condition": _l7.Condition, "DP140_Down": _l7[DS.mod("CW_Down113")]})',
     1, "semantic", "N1: per-animal Down module from L07 in new-data mirrors"),
    ('open(f"{HERE}/RESULTS.md", "w").write("\\n".join(out) + "\\n")', 'open(f"{HERE}/RESULTS.md", "w").write("\\n".join(DS.label(l) for l in out) + "\\n")', 1, "semantic",
     "report lines without the old count-bearing labels in new-data mirrors"),
]
SPEC_W2[f"{JP_PKG}/analysis_ranked_control_contrasts.py"] = [
    ('HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.expanduser("~/Dropbox/Research/DMD-research")\n'
     'R = f"{ROOT}/Analysis/2026-06-12_server_analysis/results"\n'
     'exec(open(f"{ROOT}/Analysis/2026-09-01_enrichment_rebuild/analysis_rebuild_enrichment_family.py").read().split("# The BH family is the one A5 declared")[0])',
     f'HERE = DR.out("{JP}"); ROOT = os.environ["DMD_ROOT"]\n'
     'R = DR.mirror("2026-06-12_server_analysis/results")\n'
     'exec(open(DR.script("06_gene_sets_genetics/enrichment_rebuild/analysis_rebuild_enrichment_family.py")).read().split("# The BH family is the one A5 declared")[0])',
     1, "input", "DESeq2 tables of the variant; definition block from the retargeted copy; output in the mirror"),
]


# ================================================================ M07 rest: run_analysis.py + common.py (N3), analysis_03, analysis_04,
# and the full enrichment-family script (count-bearing query names, audit F03)
MGI = "06_gene_sets_genetics/mgi_strict_orthology"
MGI_RES = "2026-09-24_mgi_strict_orthology/results"
MGI_DATA = "2026-09-24_mgi_strict_orthology/data"
CXR = "2026-09-24_mgi_strict_orthology/audit/results"
VEL_REL = "2026-09-03_full_reaudit/L_panel_data/data/velmeshev_L56_modules.csv"
VEL_GP_REL = "2026-09-03_full_reaudit/L_panel_data/data/velmeshev_L56_gene_presence.tsv"   # stage 3 (D3): T04 outputs
VEL_FT_REL = "2026-09-03_full_reaudit/L_panel_data/data/velmeshev_L56_features.txt"
ENR = "2026-09-01_enrichment_rebuild/results"
SCOPE_W2 += ["2026-09-24_mgi_strict_orthology/audit/results/"]
PATH_ROWS += [
    (VEL_REL, "T04", "w2",
     "file-level; human Velmeshev 2019 L5/6 nuclei scored with the mouse gene sets (part 3 of extract_panel_data.R on ncnp-trx40): mouse-set dependent, "
     "so read from the mirror. Stage 3 (D3, 2026-10-22): T04 rescores them with the L06 sets of the variant (new sets, and the frozen old sets as _old); "
     "the replay mirror holds the 2026-09-04 table (old_rel), which T04 replay reproduces byte for byte; read by M07h (S13B) and M08e (G6)"),
    (VEL_GP_REL, "T04", "w2", "file-level; T04 per set and gene: upper-cased symbol and presence in the Velmeshev L5/6 object (read by M08e G6)"),
    (VEL_FT_REL, "T04", "w2", "file-level; T04: the rownames of the Velmeshev L5/6 object (read by M08e G6 for the strict-ortholog symbols)"),
    ("2026-09-03_full_reaudit/audit/data/downstream_gandal_tests.csv", "local_ref", "w2", "file-level; old Gandal tests (audit_downstream_recompute.py); reproduction reference of M07j (replay mirrors only)"),
    ("2026-09-01_enrichment_rebuild/results/A5_", "M07k", "w2", "file-level: the outputs of the full enrichment-family script (A5_enrichment_BH_family_rebuilt.csv, A5_synGO_polarity.csv)"),
    ("2026-09-01_enrichment_rebuild/results/synGO_compartment_focused.csv", "M07k", "w2", "file-level: output of the full enrichment-family script"),
]
FETCH_ROWS += [
    ("T04", "full", "velmeshev_L56_modules.csv", VEL_REL, VEL_REL,
     "T04 (ncnp-trx40; stage 3, D3): Velmeshev L5/6 module scores; main: new sets and the frozen old sets as _old; replay: the old sets, byte-identical to the 2026-09-04 table (also the replay mirror's old_rel); read by M07h (S13B) and M08e (G6)"),
    ("T04", "full", "T04_gene_presence.tsv", VEL_GP_REL, "-", "T04: per set and gene, the upper-cased symbol and its presence in the Velmeshev object (M08e G6 mapping audit)"),
    ("T04", "full", "velmeshev_L56_features.txt", VEL_FT_REL, "-", "T04: rownames of the Velmeshev object (M08e G6: presence of the strict-ortholog symbols)"),
    ("T04", "full", "T04_summary.json", "-", "-", "provenance only: sets with md5 and genes present, object md5, old-set check against the 2026-09-04 table"),
    ("T04", "full", "T04_inputs.json", "-", "-", "provenance only: derivation of the relayed L00/L06 inputs (T_inputs_check.py)"),
    ("local_ref", "full", "-", "2026-09-03_full_reaudit/B_expressed_universe/expression_matched_null.csv", "2026-09-03_full_reaudit/B_expressed_universe/expression_matched_null.csv",
     "M07i reproduction reference (replay mirrors only)"),
    ("local_ref", "full", "-", "2026-09-03_full_reaudit/audit/data/downstream_gandal_tests.csv", "2026-09-03_full_reaudit/audit/data/downstream_gandal_tests.csv",
     "M07j reproduction reference (replay mirrors only)"),
]
SRC_W2[f"{MGI}/common.py"] = "2026-09-24_mgi_strict_orthology/audit/scripts/common.py"
_CX_OUT = ["class_tests.tsv", "legacy_ranked.tsv", "bin_sweep.tsv", "enrichment.tsv", "S17B_matched_null.tsv", "S17B_robustness.tsv", "gandal.tsv",
           "universe_sizes.tsv", "PB50_memberships.tsv", "gandal_gene_joins.tsv", "mapping_audit.tsv", "duplicate_mouse_identity_resolution.tsv",
           "mgi_candidate_pairs.tsv", "excluded_duplicate_homology_classes.tsv", "reference_sizes.tsv", "reference_memberships.tsv",
           "S13B_module_identity.json"]
STEPS_W2 += [
    ("M07h", f"{MGI}/run_analysis.py", [], [f"{CXR}/{f}" for f in _CX_OUT], {"full"}),
    ("M07i", f"{MGI}/analysis_03_composition_overlaps.py", [],
     [f"{MGI_RES}/{f}" for f in ["composition_50.tsv", "enrichment_hypergeom.tsv", "s17b_matched_null.tsv", "s13b_down31_orthologs.tsv",
                                 "stats_composition_overlaps.tsv"]], {"full"}),
    ("M07j", f"{MGI}/analysis_04_gandal.py", [], [f"{MGI_RES}/{f}" for f in ["gandal_tests.tsv", "gandal_gene_table.tsv", "stats_gandal.tsv"]], {"full"}),
    ("M07k", "06_gene_sets_genetics/enrichment_rebuild/analysis_rebuild_enrichment_family.py", [],
     [f"{ENR}/A5_enrichment_BH_family_rebuilt.csv", f"{ENR}/A5_synGO_polarity.csv", f"{ENR}/synGO_compartment_focused.csv"], {"full"}),
]
SPEC_W2[f"{MGI}/common.py"] = [
    ('import pandas as pd\n\nBASE = Path(__file__).resolve().parents[1]\nROOT = BASE.parents[2]\n',
     'import pandas as pd\nimport drsets as DS   # retargeted (wave 2)\n\n'
     'BASE = Path(DR.orig("2026-09-24_mgi_strict_orthology/audit"))   # retargeted: inputs/ (MGI downloads) read from the original folder\n'
     'ROOT = BASE.parents[2]\n', 1, "orig", "the audit folder of the original run holds the MGI downloads (inputs/), which do not depend on the mouse data"),
    ("OUT = BASE / 'results'", f"OUT = Path(DR.out('{CXR}'))   # retargeted: outputs in the mirror", 1, "output", "audit/results in the mirror"),
    ("    folder = ROOT / 'Analysis/2026-06-12_server_analysis/results'", "    folder = Path(DR.mirror('2026-06-12_server_analysis/results'))", 1, "input", "DESeq2 tables of the variant (L03)"),
    ("    u = set(use(RA / 'B_expressed_universe/expressed_universe_baseMean5.txt').read_text().split())\n"
     "    assert len(u) == 7687 and u == set(direct.loc[direct.baseMean >= 5, 'gene'].str.upper())",
     "    u = set(use(Path(DR.mirror('2026-09-03_full_reaudit/B_expressed_universe/expressed_universe_baseMean5.txt'))).read_text().split())\n"
     "    assert (len(u) == 7687 or not DS.replay()) and u == set(direct.loc[direct.baseMean >= 5, 'gene'].str.upper())",
     1, "assert", "universe of the variant (M06u); 7,687 asserted in the replay mirrors only"),
    ("    cw = read_csv(RI / 'F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv')", f"    cw = read_csv(Path(DR.mirror('{F3_REL}')))", 1, "input", "signature of the variant (L02w)"),
    ("    pb50 = set(direct.loc[direct.padj < .05, 'gene'])\n    assert len(cw) == 136 and len(pb50) == 50",
     "    pb50 = DS.pb_sets(direct)[0]   # retargeted: padj < .05 (replay mirrors; 50 asserted there) or the L06 rule\n"
     "    assert (len(cw) == 136 and len(pb50) == 50) or not DS.replay()\n"
     "    if not DS.replay():\n        assert len(cw) == DS.signature()[1]['called']",
     1, "assert", "PB set by the rule of the mirror; the old 136/50 asserted in the replay mirrors only"),
    ("    folder = RI / 'public_gene_lists'", "    folder = Path(DR.orig('2026-04-27_results_inventory/public_gene_lists'))", 1, "orig", "public gene lists"),
]
SPEC_W2[f"{MGI}/run_analysis.py"] = [
    ("BASE = Path(__file__).resolve().parents[1]\nos.environ.setdefault('MPLCONFIGDIR', str(BASE/'.cache/matplotlib'))\nos.environ.setdefault('TMPDIR', str(BASE/'tmp'))",
     f"BASE = Path(DR.out('{CXR}/_runtmp'))   # retargeted: caches and temporary files inside the mirror\n"
     "os.environ.setdefault('MPLCONFIGDIR', str(BASE/'.cache/matplotlib'))\nos.environ.setdefault('TMPDIR', str(BASE/'tmp'))",
     1, "output", "MPLCONFIGDIR and TMPDIR inside the mirror (the original pointed them at the audit folder)"),
    ("from common import (ROOT, RI, RA, OUT, MODES, KEYS, SIX, FILES, use, read_csv,",
     "import drsets as DS   # retargeted (wave 2)\nfrom common import (ROOT, RI, RA, OUT, MODES, KEYS, SIX, FILES, use, read_csv,", 1, "import", "variant-aware sets and labels"),
    ("    for threshold,t in [(1,t1),(5,t5)]:\n        for bins in [10,20]:\n            for label,q in [('cellwise136',query),('Down113',down),('PB50',pb50)]:",
     "    for threshold,t in [(1,t1),(5,t5)]:\n        for bins in [10,20]:\n            for label,q in [(DS.label('cellwise136'),query),(DS.label('Down113'),down),(DS.label('PB50'),pb50)]:",
     1, "semantic", "query labels without the old counts in new-data mirrors"),
    ("    for label, query in [('PB50', pb50), ('cellwise136', cwset)]:", "    for label, query in [(DS.label('PB50'), pb50), (DS.label('cellwise136'), cwset)]:", 1, "semantic",
     "query labels without the old counts in new-data mirrors"),
    ("    audit['PB50'] = audit.gene.isin(pb50)\n    audit['cellwise136'] = audit.gene.isin(cw.gene)",
     "    audit[DS.label('PB50')] = audit.gene.isin(pb50)\n    audit[DS.label('cellwise136')] = audit.gene.isin(cw.gene)", 1, "semantic", "column names without the old counts in new-data mirrors"),
    ("        sizes.append(dict(mode=mode,baseMean5=len(t),baseMean1=len(t1),PB50=int(t.gene.isin(pb50).sum()),\n"
     "                          cellwise136=int(t.gene.isin(cw.gene).sum()),",
     "        sizes.append(dict(mode=mode,baseMean5=len(t),baseMean1=len(t1),**{DS.label('PB50'): int(t.gene.isin(pb50).sum()),\n"
     "                          DS.label('cellwise136'): int(t.gene.isin(cw.gene).sum())},",
     1, "semantic", "column names without the old counts in new-data mirrors"),
    ("    v = read_csv(RA/'L_panel_data/data/velmeshev_L56_modules.csv')\n"
     "    donors = v[v.HTR2C>0].groupby(['individual','diagnosis']).PB_Down31.mean().reset_index()\n"
     "    a = donors.loc[donors.diagnosis=='ASD','PB_Down31']\n"
     "    c = donors.loc[donors.diagnosis=='Control','PB_Down31']\n"
     "    module = {'all_31_strict_targets_identical_to_uppercase':down_equal,'ASD_mean':a.mean(),'Control_mean':c.mean(),\n"
     "              'ASD_n':len(a),'Control_n':len(c),'p':stats.mannwhitneyu(a,c).pvalue,\n"
     "              'scoring':'not rerun: mapping identity checked and saved donor scores reused'}",
     "    if DS.replay():   # the saved Velmeshev donor scores are of the old PB Down-31 set (N10)\n"
     f"        v = read_csv(Path(DR.mirror('{VEL_REL}')))\n"
     "        donors = v[v.HTR2C>0].groupby(['individual','diagnosis']).PB_Down31.mean().reset_index()\n"
     "        a = donors.loc[donors.diagnosis=='ASD','PB_Down31']\n"
     "        c = donors.loc[donors.diagnosis=='Control','PB_Down31']\n"
     "        module = {'all_31_strict_targets_identical_to_uppercase':down_equal,'ASD_mean':a.mean(),'Control_mean':c.mean(),\n"
     "                  'ASD_n':len(a),'Control_n':len(c),'p':stats.mannwhitneyu(a,c).pvalue,\n"
     "                  'scoring':'not rerun: mapping identity checked and saved donor scores reused'}\n"
     "    else:   # retargeted (stage 3, D3): the Velmeshev nuclei rescored on ncnp-trx40 (T04) with the PB Down set of the mirror\n"
     f"        _vf = Path(DR.mirror('{VEL_REL}', must_exist=False))\n"
     "        if _vf.exists():\n"
     "            v = read_csv(_vf); vh = v[v.HTR2C>0]\n"
     "            def _donor_test(col):\n"
     "                donors = vh.groupby(['individual','diagnosis'])[col].mean().reset_index()\n"
     "                a = donors.loc[donors.diagnosis=='ASD',col]; c = donors.loc[donors.diagnosis=='Control',col]\n"
     "                return {'ASD_mean':a.mean(),'Control_mean':c.mean(),'ASD_n':len(a),'Control_n':len(c),'p':stats.mannwhitneyu(a,c).pvalue}\n"
     "            old = _donor_test('PB_Down31_old')   # the frozen old set in the same table must give the 2026-09 test\n"
     "            assert round(old['ASD_mean'],3)==0.808 and round(old['Control_mean'],3)==0.825 and round(old['p'],2)==0.31 and (old['ASD_n'],old['Control_n'])==(15,16), old\n"
     "            module = {'all_strict_targets_identical_to_uppercase':down_equal,'n_PB_Down':int(len(down31)),**_donor_test('PB_Down'),\n"
     "                      'old_set_PB_Down31_old':old,\n"
     "                      'scoring':'rescored on ncnp-trx40 (T04, stage 3 D3): mean log-normalised expression of the upper-cased PB Down genes in the Velmeshev L5/6 object; donor means of HTR2C>0 nuclei'}\n"
     "        else:   # T04 not fetched into this mirror\n"
     "            module = {'all_strict_targets_identical_to_uppercase':down_equal,'n_PB_Down':int(len(down31)),\n"
     "                      'scoring':'not computed: no Velmeshev module table in this mirror (T04 not fetched)'}\n"
     "            print('[retarget] S13B donor test NOT RUN: no Velmeshev module table in this mirror (T04 not fetched)')",
     1, "semantic", "the S13B donor test: replay mirrors reuse the saved scores of the old set; new-data mirrors use the T04 scores of the mirror's PB Down set (stage 3, D3), and the frozen old set in the same table must give the 2026-09 values"),
    ("    for path in (BASE/'scripts').glob('*.py'): use(path)",
     "    for path in Path(os.path.dirname(os.path.abspath(__file__))).glob('*.py'): use(path)   # retargeted: the copies run", 1, "output",
     "input_manifest.tsv hashes the retargeted copies (the original hashed audit/scripts/*.py)"),
    ("    print('All calculations saved.',flush=True)",
     "    if not DS.replay():   # retargeted: string cells without the old count-bearing labels\n"
     "        for f in OUT.glob('*.tsv'):\n"
     "            DS.relabel_frame(pd.read_csv(f, sep='\\t', low_memory=False)).to_csv(f, sep='\\t', index=False)\n"
     "    print('All calculations saved.',flush=True)", 1, "semantic", "new-data mirrors: labels without the old counts in every table of the step"),
]
SPEC_W2[f"{MGI}/analysis_03_composition_overlaps.py"] = [
    ('ROOT = (os.environ["DMD_ROOT"])\nDIRECT = pd.read_csv(f"{ROOT}/Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")',
     'import drsets as DS   # retargeted (wave 2)\nROOT = (os.environ["DMD_ROOT"])\n'
     'DIRECT = pd.read_csv(DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"))\n'
     f'RES = DR.out("{MGI_RES}")   # retargeted: outputs in the mirror', 1, "input", "DESeq2 of the variant (L03); outputs in the mirror"),
    ('Q = mouse_query_sets()\n',
     'Q = mouse_query_sets()\n'
     'if not DS.replay():   # retargeted: the new-data query sets (L06; names without counts) under the keys this script uses\n'
     '    Q = {"PB50": Q["PB"], "PB50_Down": Q["PB_Down"], "PB50_Up": Q["PB_Up"], "cellwise136": Q["CW"], "cellwise_Down": Q["CW_Down"], "cellwise_Up": Q["CW_Up"]}\n',
     1, "semantic", "new-data mirrors: mouse_query_sets() returns the L06 sets under count-free names; they are mapped to the keys of the script and relabelled at output"),
    ('            rows_hyp.append(dict(mode=mode, query=qn, reference=rn, **h,', '            rows_hyp.append(dict(mode=mode, query=DS.label(qn), reference=rn, **h,', 1, "semantic", "query labels without the old counts in new-data mirrors"),
    ('    H = pd.DataFrame([r for r in rows_hyp if r["mode"] == mode]).set_index(["query", "reference"])',
     '    H = pd.DataFrame([r for r in rows_hyp if r["mode"] == mode]).set_index(["query", "reference"])\n'
     '    H.index = pd.MultiIndex.from_tuples([({DS.label(k): k for k in Q}.get(q, q), r) for q, r in H.index], names=H.index.names)', 1, "semantic",
     "lookups below use the keys of the script"),
    ('        "31/31" if col is None else f"{int(s13b[col].sum())}/31")', '        f"{len(down31)}/{len(down31)}" if col is None else f"{int(s13b[col].sum())}/{len(down31)}")', 1, "semantic",
     "size of the PB Down set of the mirror (31 in the replay mirrors)"),
    ('    pd.DataFrame(rows_comp).to_csv(f"{HERE}/results/composition_50.tsv", sep="\\t", index=False)\n'
     '    pd.DataFrame(rows_hyp).to_csv(f"{HERE}/results/enrichment_hypergeom.tsv", sep="\\t", index=False)\n'
     '    null = pd.DataFrame(rows_null); null.to_csv(f"{HERE}/results/s17b_matched_null.tsv", sep="\\t", index=False)\n'
     '    D = pd.DataFrame(L)\n'
     '    D["manuscript"] = [MS.get((a, s), ("", ""))[0] for a, s in zip(D.analysis, D.statistic)]\n'
     '    D["location"] = [MS.get((a, s), ("", ""))[1] for a, s in zip(D.analysis, D.statistic)]\n'
     '    D.to_csv(f"{HERE}/results/stats_composition_overlaps.tsv", sep="\\t", index=False)\n'
     '    # reproduction check of S17B against the archived table\n'
     '    ref = pd.read_csv(f"{ROOT}/Analysis/2026-09-03_full_reaudit/B_expressed_universe/expression_matched_null.csv")\n'
     '    mine = null[(null["mode"] == "uppercase") & (null.universe_thr == 1)].reset_index(drop=True)\n'
     '    assert np.allclose(mine.empirical_p.values, ref.empirical_p.values, atol=1e-12) and \\\n'
     '        np.allclose(mine.null_mean.values, ref.null_mean.values, atol=1e-12), "S17B uppercase does not reproduce"\n'
     '    print("uppercase S17B reproduces expression_matched_null.csv exactly")',
     '    pd.DataFrame(rows_comp).to_csv(f"{RES}/composition_50.tsv", sep="\\t", index=False)\n'
     '    pd.DataFrame(rows_hyp).to_csv(f"{RES}/enrichment_hypergeom.tsv", sep="\\t", index=False)\n'
     '    null = pd.DataFrame(rows_null); null.to_csv(f"{RES}/s17b_matched_null.tsv", sep="\\t", index=False)\n'
     '    D = pd.DataFrame(L)\n'
     '    D["manuscript"] = [MS.get((a, s), ("", ""))[0] if DS.replay() else "" for a, s in zip(D.analysis, D.statistic)]   # retargeted: the old manuscript values only beside the old object\n'
     '    D["location"] = [MS.get((a, s), ("", ""))[1] if DS.replay() else "" for a, s in zip(D.analysis, D.statistic)]\n'
     '    D = DS.relabel_frame(D, cols=["analysis", "statistic"])\n'
     '    D.to_csv(f"{RES}/stats_composition_overlaps.tsv", sep="\\t", index=False)\n'
     '    # reproduction check of S17B against the archived table (retargeted: replay mirrors only)\n'
     '    _ref = DS.old_reference(DR.mirror("2026-09-03_full_reaudit/B_expressed_universe/expression_matched_null.csv", must_exist=False), "S17B uppercase")\n'
     '    if _ref is not None:\n'
     '        ref = pd.read_csv(_ref)\n'
     '        mine = null[(null["mode"] == "uppercase") & (null.universe_thr == 1)].reset_index(drop=True)\n'
     '        assert np.allclose(mine.empirical_p.values, ref.empirical_p.values, atol=1e-12) and \\\n'
     '            np.allclose(mine.null_mean.values, ref.null_mean.values, atol=1e-12), "S17B uppercase does not reproduce"\n'
     '        print("uppercase S17B reproduces expression_matched_null.csv exactly")',
     1, "semantic", "outputs in the mirror; manuscript values (of the old analysis) written beside the replay mirrors only; labels without old counts in new-data mirrors; the S17B reproduction check in the replay mirrors only"),
    ('s13b.to_csv(f"{HERE}/results/s13b_down31_orthologs.tsv", sep="\\t")', 's13b.to_csv(f"{RES}/s13b_down31_orthologs.tsv", sep="\\t")', 1, "output", "in the mirror (file name kept for the builders)"),
]
SPEC_W2[f"{MGI}/analysis_04_gandal.py"] = [
    ('ROOT = (os.environ["DMD_ROOT"])\n'
     'GANDAL = f"{ROOT}/Analysis/2026-06-19_additional_9_analyses/gandal_2022/Gandal2018_TableS1_Microarray_MetaAnalyses.csv"\n'
     'F3 = f"{ROOT}/Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"\n'
     'HGNC = f"{HERE}/data/hgnc_complete_set.txt"',
     'import drsets as DS   # retargeted (wave 2)\nROOT = (os.environ["DMD_ROOT"])\n'
     'GANDAL = DR.orig("2026-06-19_additional_9_analyses/gandal_2022/Gandal2018_TableS1_Microarray_MetaAnalyses.csv")\n'
     f'F3 = DR.mirror("{F3_REL}")\n'
     f'HGNC = DR.orig("{MGI_DATA}/hgnc_complete_set.txt")\n'
     f'RES = DR.out("{MGI_RES}")   # retargeted: outputs in the mirror',
     1, "input", "signature of the variant (L02w); Gandal and HGNC tables (public) from the original folders; outputs in the mirror"),
    ('    T = pd.concat(allT); T.to_csv(f"{HERE}/results/gandal_tests.tsv", sep="\\t", index=False)\n'
     '    pd.concat(genes).to_csv(f"{HERE}/results/gandal_gene_table.tsv", sep="\\t", index=False)\n'
     '    D = pd.DataFrame(L); D.to_csv(f"{HERE}/results/stats_gandal.tsv", sep="\\t", index=False)\n'
     '    # reproduction check\n'
     '    ref = pd.read_csv(f"{ROOT}/Analysis/2026-09-03_full_reaudit/audit/data/downstream_gandal_tests.csv")\n'
     '    up = T[T["mode"] == "uppercase"].reset_index(drop=True)\n'
     '    assert (up.n.values == ref.n.values).all() and (up.concordant.values == ref.concordant.values).all()\n'
     '    assert np.allclose(up.binom_p.values, ref.binomial_two_sided_p_vs_half.values)\n'
     '    assert np.allclose(up.BH_q_6.dropna().values, ref.BH_q_full_plus_SFARI_6.dropna().values)\n'
     '    print("uppercase Gandal reproduces downstream_gandal_tests.csv exactly")',
     '    T = pd.concat(allT); T.to_csv(f"{RES}/gandal_tests.tsv", sep="\\t", index=False)\n'
     '    pd.concat(genes).to_csv(f"{RES}/gandal_gene_table.tsv", sep="\\t", index=False)\n'
     '    D = pd.DataFrame(L)\n'
     '    if not DS.replay():   # retargeted: the manuscript values belong to the old analysis; labels without the old counts\n'
     '        D["manuscript"] = ""; D["location"] = ""; D = DS.relabel_frame(D, cols=["analysis", "statistic"])\n'
     '    D.to_csv(f"{RES}/stats_gandal.tsv", sep="\\t", index=False)\n'
     '    # reproduction check (retargeted: replay mirrors only)\n'
     '    _ref = DS.old_reference(DR.mirror("2026-09-03_full_reaudit/audit/data/downstream_gandal_tests.csv", must_exist=False), "uppercase Gandal")\n'
     '    if _ref is not None:\n'
     '        ref = pd.read_csv(_ref)\n'
     '        up = T[T["mode"] == "uppercase"].reset_index(drop=True)\n'
     '        assert (up.n.values == ref.n.values).all() and (up.concordant.values == ref.concordant.values).all()\n'
     '        assert np.allclose(up.binom_p.values, ref.binomial_two_sided_p_vs_half.values)\n'
     '        assert np.allclose(up.BH_q_6.dropna().values, ref.BH_q_full_plus_SFARI_6.dropna().values)\n'
     '        print("uppercase Gandal reproduces downstream_gandal_tests.csv exactly")',
     1, "semantic", "outputs in the mirror; manuscript values and the reproduction check against the old Gandal table in the replay mirrors only; labels without old counts in new-data mirrors"),
]
SHARED_OVERRIDE["06_gene_sets_genetics/enrichment_rebuild/analysis_rebuild_enrichment_family.py"] = dict(
    replace=[('REFS = [("SFARI_S1S2", SFARI),',
              ('REFS = [("SFARI_S1S2", SFARI),',
               'import drsets as DS   # retargeted (wave 2, local rest): below the definition block that analysis_01 and M05 execute\n'
               'DR.out("2026-09-01_enrichment_rebuild/results")   # the results folder in the mirror\n'
               'REFS = [("SFARI_S1S2", SFARI),',
               1, "semantic",
               "wave 2 (replaces the audit F03 stop): the full script runs on every mirror; in new-data mirrors its count-bearing query names "
               "(136_full, Down_113, Up_23) are written without the counts (CW_full, CW_Down, CW_Up) by relabelling its three tables at the end; "
               "the definition block exec'd by analysis_01 and M05 is unchanged"))],
    append=[('pd.DataFrame(comp).to_csv(f"{OUT}/synGO_compartment_focused.csv", index=False)',
             'pd.DataFrame(comp).to_csv(f"{OUT}/synGO_compartment_focused.csv", index=False)\n'
             'if not DS.replay():   # retargeted (wave 2): query names without the old counts in new-data mirrors (audit F03)\n'
             '    for _f in ("A5_enrichment_BH_family_rebuilt.csv", "A5_synGO_polarity.csv", "synGO_compartment_focused.csv"):\n'
             '        DS.relabel_frame(pd.read_csv(f"{OUT}/{_f}"), cols=["query"]).to_csv(f"{OUT}/{_f}", index=False)\n'
             '    print("[retarget] query names written without the old counts: 136_full -> CW_full, Down_113 -> CW_Down, Up_23 -> CW_Up")',
             1, "semantic", "wave 2: count-free query names in the three tables of the full script on new-data mirrors (identity in the replay mirrors)")],
)


# ================================================================ M08: LB1 (g9, g13, g19, vel), LA G6, LB2 (STRING)
LB1 = "2026-09-29_cellwise_primary/results/LB1"
LB2 = "2026-09-29_cellwise_primary/results/LB2"
LB1_PKG = "06_gene_sets_genetics/cellwise_primary_LB1"
SCOPE_W2 += ["2026-09-29_cellwise_primary/results/LB1/", "2026-09-29_cellwise_primary/results/LB2/"]
PATH_ROWS += [
    ("2026-09-27_r4_recompute/results/gandal_rules.tsv", "local_ref", "w2", "file-level; old Gandal join-rule table of the 136 set; reproduction reference of M08c g19 (replay mirrors only)"),
]
FETCH_ROWS += [
    ("local_ref", "full", "-", "2026-09-27_r4_recompute/results/gandal_rules.tsv", "2026-09-27_r4_recompute/results/gandal_rules.tsv", "M08c reproduction reference (replay mirrors only)"),
    ("local_ref", "full", "-", "2026-09-03_full_reaudit/B_expressed_universe/GO_BP_by_universe.csv", "2026-09-03_full_reaudit/B_expressed_universe/GO_BP_by_universe.csv", "M08b reproduction reference (replay mirrors only)"),
    ("local_ref", "full", "-", "2026-09-03_full_reaudit/B_expressed_universe/GO_BP_expression_matched_null.csv", "2026-09-03_full_reaudit/B_expressed_universe/GO_BP_expression_matched_null.csv", "M08b reproduction reference (replay mirrors only)"),
]
STEPS_W2 += [
    ("M08a", f"{LB1_PKG}/analysis_g9_memberships.py", [],
     [f"{LB1}/{f}" for f in ["g9_membership_136.tsv", "g9_counts.tsv", "g9_hypergeom.tsv", "g9_matched_null.tsv", "g9_reproduction_checks.tsv"]], {"full"}),
    ("M08b", f"{LB1_PKG}/analysis_g13_go.py", [],
     [f"{LB1}/{f}" for f in ["g13_GO_BP_by_universe.tsv", "g13_GO_BP_matched_null.tsv", "g13_GO_top_terms.tsv", "g13_reproduction_checks.tsv"]], {"full"}),
    ("M08c", f"{LB1_PKG}/analysis_g19_gandal_pb50.py", [],
     [f"{LB1}/{f}" for f in ["g19_gandal_tests.tsv", "g19_gandal_gene_table.tsv", "g19_reproduction_checks.tsv"]], {"full"}),
    ("M08d", f"{LB1_PKG}/analysis_vel_overlap.py", [],
     [f"{LB1}/{f}" for f in ["vel_overlap.tsv", "vel_overlap_genes.tsv", "vel_reproduction_checks.tsv"]], {"full"}),
    ("M08e", "06_gene_sets_genetics/cellwise_primary_LA/analysis_G6_velmeshev_donor.py", [],
     [f"{LA}/G6_velmeshev_donor_tests.tsv", f"{LA}/G6_velmeshev_donor_means.tsv", f"{LA}/G6_gene_mapping.tsv"], {"full"}),
    ("M08f", "06_gene_sets_genetics/cellwise_primary_LB2/analysis_lb2_01_api_reference.py", [],
     [f"{LB2}/api_reference.json", f"{LB2}/api_universe_mapping.tsv"], {"full"}),
    ("M08g", "06_gene_sets_genetics/cellwise_primary_LB2/analysis_lb2_02_local_network_null.py", [],
     [f"{LB2}/{f}" for f in ["S136_edges.tsv", "S136_components.tsv", "PB50_edges.tsv", "PB50_components.tsv", "null_summary.tsv",
                             "null_distributions.tsv.gz", "api_concordance.tsv", "mapping_audit.json", "universe_mapping_local_vs_api.tsv"]], {"full"}),
]
SPEC_W2[f"{LB1_PKG}/_lb1_common.py"] = [
    ('HERE = os.path.dirname(os.path.abspath(__file__))\n'
     'MGI = f"{ROOT}/Analysis/2026-09-24_mgi_strict_orthology"\n'
     'F3 = f"{ROOT}/Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"\n'
     'PB_DIRECT = f"{ROOT}/Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"\n'
     'ORTHO = f"{MGI}/results/orthology_map.tsv"\n'
     'REFMEM = f"{MGI}/audit/results/reference_memberships.tsv"',
     'import drsets as DS   # retargeted (wave 2)\n'
     f'HERE = DR.out("{LB1}")   # retargeted: the LB1 tables are written into the mirror (the original wrote next to the scripts)\n'
     f'MGI = DR.script_dir("{MGI}")   # imports of the retargeted copies\n'
     f'MGI_RES = DR.mirror("{MGI_RES}")   # M07 tables of the same mirror\n'
     f'MGI_DATA = DR.orig("{MGI_DATA}")   # HGNC and MGI downloads\n'
     f'F3 = DR.mirror("{F3_REL}")\n'
     'PB_DIRECT = DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")\n'
     'ORTHO = f"{MGI_RES}/orthology_map.tsv"\n'
     f'REFMEM = DR.mirror("{CXR}/reference_memberships.tsv")   # M07h output of the same mirror',
     1, "input", "signature (L02w), DESeq2 (L03), orthology map (M07a) and reference memberships (M07h) of the variant; outputs (HERE) in the mirror's LB1/; HGNC from the original folder"),
    ('    assert len(f) == 136 and f.gene.is_unique\n    f["direction"] = f.dp140_effect.map({"DP140_loss_Down": "Down", "DP140_loss_Up": "Up"})\n'
     '    assert (f.direction == "Down").sum() == 113 and (f.direction == "Up").sum() == 23',
     '    _n = DS.signature()[1]   # retargeted: counts of the mirror (the old 136/113/23 asserted in the replay mirrors)\n'
     '    assert len(f) == _n["called"] and f.gene.is_unique\n    f["direction"] = f.dp140_effect.map({"DP140_loss_Down": "Down", "DP140_loss_Up": "Up"})\n'
     '    assert (f.direction == "Down").sum() == _n["down"] and (f.direction == "Up").sum() == _n["up"]',
     1, "assert", "signature counts of the mirror"),
    ('    s = pb[pd.to_numeric(pb.padj, errors="coerce") < 0.05].copy()\n'
     '    s["direction"] = (s.log2FoldChange > 0).map({True: "Down", False: "Up"})   # log2FC>0: lower in mdx52\n'
     '    assert len(s) == 50 and (s.direction == "Down").sum() == 31',
     '    s = pb[DS.pb_mask(pb)].copy()   # retargeted: the PB rule of the mirror\n'
     '    s["direction"] = (s.log2FoldChange > 0).map({True: "Down", False: "Up"})   # log2FC>0: lower in mdx52\n'
     '    _all, _dn, _up = DS.pb_sets(pb)\n'
     '    assert len(s) == len(_all) and (s.direction == "Down").sum() == len(_dn)',
     1, "assert", "PB set by the rule of the mirror (50/31 asserted in the replay mirrors, L06 equality elsewhere)"),
]
_LB1_IMPORT_FIX = ("from _lb1_common import ", "from _lb1_common import MGI_RES, MGI_DATA, DS, ")
SPEC_W2[f"{LB1_PKG}/analysis_g9_memberships.py"] = [
    ('from _lb1_common import HERE, MGI, REFMEM,', 'from _lb1_common import MGI_RES, DS, HERE, MGI, REFMEM,', 1, "import", "mirror results folder of M07 and drsets"),
    ('T.to_csv(f"{HERE}/g9_membership_136.tsv", sep="\\t", index=False)', 'DS.relabel_frame(T).to_csv(f"{HERE}/g9_membership_136.tsv", sep="\\t", index=False)', 1, "semantic",
     "labels without the old counts in new-data mirrors (file name kept for the builders)"),
    ('C = pd.DataFrame(cnt)\n', 'C = DS.relabel_frame(pd.DataFrame(cnt))   # retargeted: subset labels without the old counts in new-data mirrors\n', 1, "semantic", "labels"),
    ('Q = {"all136": set(cw.gene), "Down113": set(cw.gene[cw.direction == "Down"]), "Up23": set(cw.gene[cw.direction == "Up"])}',
     'Q = {DS.label("all136"): set(cw.gene), DS.label("Down113"): set(cw.gene[cw.direction == "Down"]), DS.label("Up23"): set(cw.gene[cw.direction == "Up"])}',
     1, "semantic", "query labels without the old counts in new-data mirrors"),
    ('E = pd.read_csv(f"{MGI}/results/enrichment_hypergeom.tsv", sep="\\t")', 'E = pd.read_csv(f"{MGI_RES}/enrichment_hypergeom.tsv", sep="\\t")   # M07i, same mirror', 1, "input", "M07i of the same mirror"),
    ('qmap = {"all136": "cellwise136", "Down113": "cellwise_Down", "Up23": "cellwise_Up"}',
     'qmap = {DS.label("all136"): DS.label("cellwise136"), DS.label("Down113"): "cellwise_Down", DS.label("Up23"): "cellwise_Up"}', 1, "semantic", "labels of the same mirror's M07i table"),
    ('for _, r in NU[NU["query"] == "all136"].iterrows():', 'for _, r in NU[NU["query"] == DS.label("all136")].iterrows():', 1, "semantic", "label"),
    ('S = pd.read_csv(f"{MGI}/results/s17b_matched_null.tsv", sep="\\t")', 'S = pd.read_csv(f"{MGI_RES}/s17b_matched_null.tsv", sep="\\t")', 1, "input", "M07i of the same mirror"),
    ('comp50 = pd.read_csv(f"{MGI}/results/composition_50.tsv", sep="\\t")', 'comp50 = pd.read_csv(f"{MGI_RES}/composition_50.tsv", sep="\\t")', 1, "input", "M07i of the same mirror"),
    ('CK = pd.DataFrame(chk)\nCK.to_csv(f"{HERE}/g9_reproduction_checks.tsv"', 'CK = DS.relabel_frame(pd.DataFrame(chk))\nCK.to_csv(f"{HERE}/g9_reproduction_checks.tsv"', 1, "semantic", "labels"),
]
SPEC_W2[f"{LB1_PKG}/analysis_g13_go.py"] = [
    ('from _lb1_common import HERE, ROOT, cellwise136, pb_direct', 'from _lb1_common import DS, HERE, ROOT, cellwise136, pb_direct', 1, "import", "drsets"),
    ('BEU = f"{ROOT}/Analysis/2026-09-03_full_reaudit/B_expressed_universe"\nGMT = f"{BEU}/m5.go.bp.v2023.2.Mm.symbols.gmt"',
     'GMT = DR.orig("2026-09-03_full_reaudit/B_expressed_universe/m5.go.bp.v2023.2.Mm.symbols.gmt")   # public MSigDB file (the folder prefix became file-level in wave 2)',
     1, "orig", "the GO gmt is public; the old GO tables of the same folder are read below only as replay references"),
    ('Q = {"Down113": set(cw.gene[cw.direction == "Down"]), "all136": set(cw.gene), "Up23": set(cw.gene[cw.direction == "Up"])}',
     'Q = {DS.label("Down113"): set(cw.gene[cw.direction == "Down"]), DS.label("all136"): set(cw.gene), DS.label("Up23"): set(cw.gene[cw.direction == "Up"])}',
     1, "semantic", "query labels without the old counts in new-data mirrors"),
    ('''# reproduction checks (Down-113)
chk = []
old = pd.read_csv(f"{BEU}/GO_BP_by_universe.csv")
mine = ALL[ALL["query"] == "Down113"]
for lab in ["all_GO_annotated", "expressed_baseMean>=1", "expressed_baseMean>=5"]:''',
     '''# reproduction checks (Down-113); retargeted: against the old GO tables in the replay mirrors only
chk = []
_ref1 = DS.old_reference(DR.mirror("2026-09-03_full_reaudit/B_expressed_universe/GO_BP_by_universe.csv", must_exist=False), "G13 Down GO tables")
_ref2 = DS.old_reference(DR.mirror("2026-09-03_full_reaudit/B_expressed_universe/GO_BP_expression_matched_null.csv", must_exist=False), "G13 Down GO matched null")
old = pd.read_csv(_ref1) if _ref1 else None
mine = ALL[ALL["query"] == "Down113"]
for lab in (["all_GO_annotated", "expressed_baseMean>=1", "expressed_baseMean>=5"] if _ref1 else []):''', 1, "semantic", "old-table checks in the replay mirrors only"),
    ('oldn = pd.read_csv(f"{BEU}/GO_BP_expression_matched_null.csv").set_index("term")\n'
     'mn = NU[(NU["query"] == "Down113") & NU.term.isin(oldn.index)].set_index("term").loc[oldn.index]\n'
     'ok = (oldn.observed.values == mn.observed.values).all() and np.allclose(oldn.null_mean.values, mn.null_mean.values, atol=1e-12) \\\n'
     '    and np.allclose(oldn.empirical_p.values, mn.empirical_p.values, atol=1e-12)\n'
     'chk.append(dict(check="GO_BP_expression_matched_null Down113 (7 terms)", n_terms_existing=len(oldn), n_terms_mine=len(mn), identical=bool(ok)))\n'
     'CK = pd.DataFrame(chk)',
     'if _ref2:\n'
     '    oldn = pd.read_csv(_ref2).set_index("term")\n'
     '    mn = NU[(NU["query"] == "Down113") & NU.term.isin(oldn.index)].set_index("term").loc[oldn.index]\n'
     '    ok = (oldn.observed.values == mn.observed.values).all() and np.allclose(oldn.null_mean.values, mn.null_mean.values, atol=1e-12) \\\n'
     '        and np.allclose(oldn.empirical_p.values, mn.empirical_p.values, atol=1e-12)\n'
     '    chk.append(dict(check="GO_BP_expression_matched_null Down113 (7 terms)", n_terms_existing=len(oldn), n_terms_mine=len(mn), identical=bool(ok)))\n'
     'CK = pd.DataFrame(chk, columns=["check", "n_terms_existing", "n_terms_mine", "identical"])',
     1, "semantic", "old-table checks in the replay mirrors only; an empty check table in new-data mirrors"),
]
SPEC_W2[f"{LB1_PKG}/analysis_g19_gandal_pb50.py"] = [
    ('from _lb1_common import HERE, ROOT, MGI, cellwise136, pb50, ortho, hgnc_sets\n\n'
     'GANDAL = f"{ROOT}/Analysis/2026-06-19_additional_9_analyses/gandal_2022/Gandal2018_TableS1_Microarray_MetaAnalyses.csv"\n'
     'HGNC = f"{MGI}/data/hgnc_complete_set.txt"',
     'from _lb1_common import MGI_RES, MGI_DATA, DS, HERE, ROOT, MGI, cellwise136, pb50, ortho, hgnc_sets\n\n'
     'GANDAL = DR.orig("2026-06-19_additional_9_analyses/gandal_2022/Gandal2018_TableS1_Microarray_MetaAnalyses.csv")\n'
     'HGNC = f"{MGI_DATA}/hgnc_complete_set.txt"', 1, "orig", "public Gandal and HGNC tables from the original folders"),
    ('T = pd.concat([tests(J136, "cellwise136"), tests(J50, "PB50")], ignore_index=True)',
     'T = pd.concat([tests(J136, DS.label("cellwise136")), tests(J50, DS.label("PB50"))], ignore_index=True)', 1, "semantic", "gene-set labels without the old counts in new-data mirrors"),
    ('x50["in_cellwise136"] = x50.gene.isin(set(cw.gene))', 'x50[DS.label_key("in_cellwise136")] = x50.gene.isin(set(cw.gene))', 1, "semantic", "column name without the old count in new-data mirrors"),
    ('E = pd.read_csv(f"{MGI}/results/gandal_tests.tsv", sep="\\t")', 'E = pd.read_csv(f"{MGI_RES}/gandal_tests.tsv", sep="\\t")   # M07j, same mirror', 1, "input", "M07j of the same mirror"),
    ('mine = T[T.gene_set == "cellwise136"].set_index(["subset", "disorder"])', 'mine = T[T.gene_set == DS.label("cellwise136")].set_index(["subset", "disorder"])', 1, "semantic", "label"),
    ('R = pd.read_csv(f"{ROOT}/Analysis/2026-09-27_r4_recompute/results/gandal_rules.tsv", sep="\\t")\n'
     'r = R[(R["join"] == "methods_MGI_hybrid") & (R.rule == "R0_smallest_ASD_FDR") & (R.subset == "full") & (R.disorder == "ASD")].iloc[0]\n'
     'a = mine.loc[("full", "ASD")]\n'
     'chk.append(dict(check="136 full ASD vs gandal_rules.tsv methods_MGI_hybrid R0",',
     '_rr = DS.old_reference(DR.mirror("2026-09-27_r4_recompute/results/gandal_rules.tsv", must_exist=False), "G19 vs gandal_rules.tsv")\n'
     'R = pd.read_csv(_rr, sep="\\t") if _rr else None\n'
     'r = R[(R["join"] == "methods_MGI_hybrid") & (R.rule == "R0_smallest_ASD_FDR") & (R.subset == "full") & (R.disorder == "ASD")].iloc[0] if _rr else None\n'
     'a = mine.loc[("full", "ASD")]\n'
     'if _rr: chk.append(dict(check="136 full ASD vs gandal_rules.tsv methods_MGI_hybrid R0",', 1, "semantic",
     "the old gandal_rules.tsv check in the replay mirrors only"),
    ('CK = pd.DataFrame(chk); CK.to_csv(f"{HERE}/g19_reproduction_checks.tsv"', 'CK = DS.relabel_frame(pd.DataFrame(chk)); CK.to_csv(f"{HERE}/g19_reproduction_checks.tsv"', 1, "semantic", "labels"),
]
SPEC_W2[f"{LB1_PKG}/analysis_vel_overlap.py"] = [
    ('from _lb1_common import HERE, ROOT, MGI, REFMEM, cellwise136, pb_direct, pb50, ortho, hgnc_sets\n\n'
     'VELF = f"{ROOT}/Analysis/2026-04-27_results_inventory/public_gene_lists/Velmeshev_2019_ASD/velmeshev_2019_HTR2C_subcluster_significant.csv"',
     'from _lb1_common import MGI_RES, DS, HERE, ROOT, MGI, REFMEM, cellwise136, pb_direct, pb50, ortho, hgnc_sets\n\n'
     'VELF = DR.orig("2026-04-27_results_inventory/public_gene_lists/Velmeshev_2019_ASD/velmeshev_2019_HTR2C_subcluster_significant.csv")',
     1, "orig", "public Velmeshev DEG list"),
    ('Q = {"all136": set(cw.gene), "Down113": set(cw.gene[cw.direction == "Down"]), "Up23": set(cw.gene[cw.direction == "Up"]),\n     "PB50": set(p50.gene)}',
     'Q = {DS.label("all136"): set(cw.gene), DS.label("Down113"): set(cw.gene[cw.direction == "Down"]), DS.label("Up23"): set(cw.gene[cw.direction == "Up"]),\n     DS.label("PB50"): set(p50.gene)}',
     1, "semantic", "query labels without the old counts in new-data mirrors"),
    ('E = pd.read_csv(f"{MGI}/results/enrichment_hypergeom.tsv", sep="\\t")', 'E = pd.read_csv(f"{MGI_RES}/enrichment_hypergeom.tsv", sep="\\t")   # M07i, same mirror', 1, "input", "M07i of the same mirror"),
    ('qmap = {"all136": "cellwise136", "Down113": "cellwise_Down", "Up23": "cellwise_Up", "PB50": "PB50"}',
     'qmap = {DS.label("all136"): DS.label("cellwise136"), DS.label("Down113"): "cellwise_Down", DS.label("Up23"): "cellwise_Up", DS.label("PB50"): DS.label("PB50")}',
     1, "semantic", "labels of the same mirror's M07i table"),
]
SPEC_W2["06_gene_sets_genetics/cellwise_primary_LA/analysis_G6_velmeshev_donor.py"] = [
    ('from _la_common import *\n', 'import sys as _s; _s.path.insert(0, DR.script_dir("05_mouse_differential/cellwise_primary_LA"))   # retargeted: _la_common lives in the 05 copy folder (the package splits LA)\n'
     'from _la_common import *\nimport drsets as DS   # retargeted (wave 2)\n', 1, "import",
     "the package places _la_common.py in 05_mouse_differential/cellwise_primary_LA, not next to this script (in the project both were in results/LA); and drsets"),
    ('v = pd.read_csv(f"{L}/velmeshev_L56_modules.csv")\nh = v[v.HTR2C > 0]\nrows, dm = [], []\nfor s in ["PB_Down31", "CW_Down113", "CW_Up23"]:',
     f'_vf = DR.mirror("{VEL_REL}", must_exist=False)   # replay mirrors: the 2026-09-04 table; new-data mirrors: T04 of the variant (stage 3, D3)\n'
     'v = pd.read_csv(_vf) if _dr_os.path.exists(_vf) else None\n'
     'if v is None:\n'
     '    print("[retarget] G6 donor tests NOT RUN: no Velmeshev module table in this mirror (T04 not fetched); only the gene mapping is written")\n'
     'SETS = ["PB_Down31", "CW_Down113", "CW_Up23"] if DS.replay() else DS.mod_with_old(["PB_Down31", "CW_Down113", "CW_Up23"])   # new data: the new sets, then the frozen old sets (_old)\n'
     'FEAT = None\n'
     'if v is not None and not DS.replay():   # T04 records of the same mirror: rownames of the object and the presence per set and gene\n'
     f'    FEAT = set(open(DR.mirror("{VEL_FT_REL}")).read().split()); GP = pd.read_csv(DR.mirror("{VEL_GP_REL}"), sep="\\t")\n'
     '    assert not FEAT & {"LARGE1", "ADGRB1", "MRTFB", "PAK5"} and {"LARGE", "BAI1", "MKL2", "PAK7"} <= FEAT, "the T04 feature list disagrees with the 2026-09-29 server check"\n'
     '    assert all(c in v.columns for c in SETS), ("T04 table lacks a set column", [c for c in SETS if c not in v.columns])\n'
     'h = v[v.HTR2C > 0] if v is not None else None\nrows, dm = [], []\nfor s in (SETS if v is not None else []):\n'
     '    if h[s].isna().all():   # an empty new set (L06 / T04 "not scorable")\n'
     '        print(f"[retarget] {s}: not scorable (no gene present); no test"); rows.append(dict(set=s, test="not scorable: no gene of the set in the Velmeshev object")); continue',
     1, "semantic", "replay mirrors: the 2026-09-04 table and the three old sets; new-data mirrors: the T04 table of the variant (stage 3, D3), the new sets and the frozen old sets (_old); feature list and presence table of T04 read for the mapping audit"),
    ('res = pd.DataFrame(rows)\nr0 = res.set_index("set").loc["PB_Down31"]\n'
     'assert round(r0.mean_ASD, 3) == 0.808 and round(r0.mean_Control, 3) == 0.825 and round(r0.p, 2) == 0.31 and r0.n_donors_ASD == 15 and r0.n_donors_Control == 16\n'
     'res.to_csv(f"{OUT}/G6_velmeshev_donor_tests.tsv", sep="\\t", index=False); pd.concat(dm).to_csv(f"{OUT}/G6_velmeshev_donor_means.tsv", sep="\\t", index=False)',
     'res = pd.DataFrame(rows)\n'
     'if v is not None:\n'
     '    r0 = res.set_index("set").loc["PB_Down31" if DS.replay() else "PB_Down31_old"]   # the frozen old PB Down set gives the 2026-09 test in every mirror\n'
     '    assert round(r0.mean_ASD, 3) == 0.808 and round(r0.mean_Control, 3) == 0.825 and round(r0.p, 2) == 0.31 and r0.n_donors_ASD == 15 and r0.n_donors_Control == 16\n'
     '    res.to_csv(f"{OUT}/G6_velmeshev_donor_tests.tsv", sep="\\t", index=False); pd.concat(dm).to_csv(f"{OUT}/G6_velmeshev_donor_means.tsv", sep="\\t", index=False)',
     1, "semantic", "donor-test tables written only when the donor tests ran (a Velmeshev table in the mirror); the reproduction of the 2026-09 PB Down-31 test is checked on PB_Down31 (replay) or PB_Down31_old (new data)"),
    ('for k, lab in [("DP140_loss_Down", "CW_Down113"), ("DP140_loss_Up", "CW_Up23")]:', 'for k, lab in [("DP140_loss_Down", DS.mod("CW_Down113")), ("DP140_loss_Up", DS.mod("CW_Up23"))]:', 1, "semantic",
     "set names of the mirror"),
    ('                       uppercase_in_velmeshev=up not in MISSING_IN_VELMESHEV, scored_in_velmeshev=up not in MISSING_IN_VELMESHEV,\n'
     '                       strict_symbol_in_velmeshev=(st not in STRICT_ABSENT_IN_VELMESHEV) if st else False,',
     '                       uppercase_in_velmeshev=(up not in MISSING_IN_VELMESHEV) if FEAT is None and v is not None else (up in FEAT) if FEAT is not None else None,\n'
     '                       scored_in_velmeshev=(up not in MISSING_IN_VELMESHEV) if FEAT is None and v is not None else (up in FEAT) if FEAT is not None else None,\n'
     '                       strict_symbol_in_velmeshev=((st in FEAT) if FEAT is not None else (st not in STRICT_ABSENT_IN_VELMESHEV)) if st else False,',
     1, "semantic", "presence flags: replay mirrors keep the 2026-09-29 server check (hand lists); new-data mirrors read the rownames of the object written by T04 (stage 3, D3); empty when no Velmeshev table"),
    ('mp = pd.DataFrame(mp); mp.to_csv(f"{OUT}/G6_gene_mapping.tsv", sep="\\t", index=False)\nsumm = ',
     'mp = pd.DataFrame(mp); mp.to_csv(f"{OUT}/G6_gene_mapping.tsv", sep="\\t", index=False)\n'
     'if FEAT is not None:   # stage 3 (D3): the presence flags agree with the T04 presence table of the same set and gene\n'
     '    _gp = GP.set_index(["set", "mouse_gene"]).present_in_velmeshev\n'
     '    assert all(bool(_gp[(r.set, r.mouse_gene)]) == bool(r.scored_in_velmeshev) for r in mp.itertuples()), "G6 presence flags differ from T04_gene_presence.tsv"\n'
     'if v is None:   # retargeted: the two donor tables say why they hold no test\n'
     '    _st = "not computed: no Velmeshev module table in this mirror (T04 not fetched)"\n'
     '    pd.DataFrame([dict(set=s, status=_st) for s in mp.set.unique()]).to_csv(f"{OUT}/G6_velmeshev_donor_tests.tsv", sep="\\t", index=False)\n'
     '    pd.DataFrame([dict(set=s, status=_st) for s in mp.set.unique()]).to_csv(f"{OUT}/G6_velmeshev_donor_means.tsv", sep="\\t", index=False)\n'
     '    print(mp.groupby("set").size().to_string()); raise SystemExit(0)\nsumm = ', 1, "semantic",
     "new-data mirrors end after the gene mapping; the two donor tables carry a status row (N10) instead of tests"),
]
SPEC_W2["06_gene_sets_genetics/cellwise_primary_LB2/analysis_lb2_01_api_reference.py"] = [
    ('ROOT = os.path.expanduser("~/Dropbox/Research/DMD-research"); HERE = os.path.dirname(os.path.abspath(__file__))',
     f'import drsets as DS   # retargeted (wave 2)\nROOT = os.environ["DMD_ROOT"]; HERE = DR.out("{LB2}")', 1, "output", "outputs in the mirror's LB2/"),
    ('f3 = pd.read_csv(f"{ROOT}/Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv")', f'f3 = pd.read_csv(DR.mirror("{F3_REL}"))', 1, "input", "signature of the variant"),
    ('pb = pd.read_csv(f"{ROOT}/Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")\nPB50 = sorted(pb.loc[pb.padj < 0.05, "gene"])\nassert len(S136) == 136 and len(PB50) == 50',
     'pb = pd.read_csv(DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"))\n'
     'PB50 = sorted(pb.loc[DS.pb_mask(pb), "gene"])   # retargeted: the PB rule of the mirror\n'
     'assert (len(S136) == 136 and len(PB50) == 50) or not DS.replay()\n'
     'assert len(S136) == DS.signature()[1]["called"] and set(PB50) == DS.pb_sets(pb.drop_duplicates("gene"))[0]',
     1, "assert", "sets of the mirror; the old 136/50 asserted in the replay mirrors only"),
    ('for label, genes in [("S136", S136), ("PB50", PB50)]:', 'for label, genes in [(DS.label("S136"), S136), (DS.label("PB50"), PB50)]:', 1, "semantic",
     "set labels without the old counts in new-data mirrors (CW, PB)"),
]
SPEC_W2["06_gene_sets_genetics/cellwise_primary_LB2/analysis_lb2_02_local_network_null.py"] = [
    ('ROOT = os.path.expanduser("~/Dropbox/Research/DMD-research"); HERE = os.path.dirname(os.path.abspath(__file__))\nSD = f"{ROOT}/Analysis/2026-09-29_cellwise_primary/data/string"',
     f'import drsets as DS   # retargeted (wave 2)\nROOT = os.environ["DMD_ROOT"]; HERE = DR.out("{LB2}")\nSD = DR.orig("2026-09-29_cellwise_primary/data/string")   # public STRING v12.0 files',
     1, "output", "outputs (and the step-1 json) in the mirror's LB2/; STRING files from the original folder"),
    ('f3 = pd.read_csv(f"{ROOT}/Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv")', f'f3 = pd.read_csv(DR.mirror("{F3_REL}"))', 1, "input", "signature of the variant"),
    ('S136 = sorted(f3.gene); assert len(S136) == 136 and (f3.dp140_effect == "DP140_loss_Down").sum() == 113',
     'S136 = sorted(f3.gene); _n = DS.signature()[1]; assert len(S136) == _n["called"] and (f3.dp140_effect == "DP140_loss_Down").sum() == _n["down"]',
     1, "assert", "signature counts of the mirror (136/113 asserted in the replay mirrors by drsets)"),
    ('pb = pd.read_csv(f"{ROOT}/Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv").drop_duplicates("gene")\nPB50 = sorted(pb.loc[pb.padj < 0.05, "gene"]); assert len(PB50) == 50',
     'pb = pd.read_csv(DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")).drop_duplicates("gene")\n'
     'PB50 = sorted(pb.loc[DS.pb_mask(pb), "gene"]); assert set(PB50) == DS.pb_sets(pb)[0]', 1, "assert", "PB set by the rule of the mirror (50 asserted in the replay mirrors by drsets)"),
    ('pct = pd.read_csv(f"{ROOT}/Analysis/2026-09-29_cellwise_primary/results/server/cw_full_mdx23_vs_mdx52.csv").drop_duplicates("gene")',
     f'pct = pd.read_csv(DR.mirror("{SV}/cw_full_mdx23_vs_mdx52.csv")).drop_duplicates("gene")', 1, "input", "cell-wise table of the variant (L02)"),
    ('for label, genes in [("S136", S136), ("PB50", PB50)]:', 'for _k, (label, genes) in enumerate([(DS.label("S136"), S136), (DS.label("PB50"), PB50)]):', 1, "semantic",
     "set labels without the old counts in new-data mirrors; the seed keeps the set index (_k) instead of the label"),
    ('    E.to_csv(f"{HERE}/{label}_edges.tsv", sep="\\t", index=False)', '    E.to_csv(f"{HERE}/{(\'S136\', \'PB50\')[_k]}_edges.tsv", sep="\\t", index=False)   # retargeted: file names kept for the builders', 1, "semantic",
     "the file names stay S136_* and PB50_* in every mirror (identifiers read by the builders); the labels inside lose the old counts"),
    ('for k, cc in enumerate(comps)]).to_csv(f"{HERE}/{label}_components.tsv", sep="\\t", index=False)', 'for k, cc in enumerate(comps)]).to_csv(f"{HERE}/{(\'S136\', \'PB50\')[_k]}_components.tsv", sep="\\t", index=False)', 1, "semantic",
     "file names kept (see above)"),
    ('        rng = np.random.default_rng([BASE_SEED, 0 if label == "S136" else 1, k])', '        rng = np.random.default_rng([BASE_SEED, _k, k])', 1, "semantic",
     "same seed as before (0 for the cell-wise set, 1 for the PB set), independent of the label"),
    ('                             seed=f"default_rng([{BASE_SEED},{0 if label == \'S136\' else 1},{k}])"))', '                             seed=f"default_rng([{BASE_SEED},{_k},{k}])"))', 1, "semantic", "seed record (same text in the replay mirrors)"),
]

# ================================================================ M09: BrainSpan module (audit alias mapping and LB1 G14)
BSC = "2026-09-03_full_reaudit/audit/data"
PATH_ROWS += [
    (f"{BSC}/brainspan_136_module_", "M09a", "w2", "file-level: the four outputs of audit_brainspan_136_module.py (samples, symbol mapping, periods, summary)"),
    ("2026-06-19_additional_9_analyses/B2_BrainSpan_persample.csv", "local_ref", "w2", "file-level; old Figure S9 module table; reproduction reference of M09a (replay mirrors only)"),
]
FETCH_ROWS += [("local_ref", "full", "-", "2026-06-19_additional_9_analyses/B2_BrainSpan_persample.csv", "2026-06-19_additional_9_analyses/B2_BrainSpan_persample.csv", "M09a reproduction reference (replay mirrors only)")]
STEPS_W2 += [
    ("M09a", "03_development_organoids/full_reaudit/audit_brainspan_136_module.py", [],
     [f"{BSC}/brainspan_136_module_{f}" for f in ["samples_recalc.csv", "symbol_mapping.csv", "period_recalc.csv", "summary.json"]], {"full"}),
    ("M09b", "03_development_organoids/cellwise_primary_LB1/analysis_g14_brainspan.py", [],
     [f"{LB1}/{f}" for f in ["g14_brainspan_gene_mapping.tsv", "g14_brainspan_samples.tsv", "g14_brainspan_periods.tsv", "g14_brainspan_donor_tests.tsv", "g14_reproduction_checks.tsv"]], {"full"}),
]
SPEC_W2["03_development_organoids/full_reaudit/audit_brainspan_136_module.py"] = [
    ('from __future__ import annotations\n\n', '', 1, "semantic",
     "removed so that the retargeting preamble can follow the docstring; annotations are evaluated lazily in Python 3.14 (PEP 649)"),
    ('ROOT = Path(__file__).resolve().parents[4]\n'
     'BS = ROOT / "Analysis/2026-06-19_additional_9_analyses/brainspan"\n'
     'GENES = ROOT / "Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"\n'
     'SAVED = ROOT / "Analysis/2026-06-19_additional_9_analyses/B2_BrainSpan_persample.csv"\n'
     'OUT = ROOT / "Analysis/2026-09-03_full_reaudit/audit/data"',
     'import os, drsets as DS   # retargeted (wave 2)\n'
     'ROOT = Path(os.environ["DMD_ROOT"])\n'
     'BS = Path(DR.orig("2026-06-19_additional_9_analyses/brainspan"))   # public BrainSpan matrices\n'
     f'GENES = Path(DR.mirror("{F3_REL}"))\n'
     'SAVED = DS.old_reference(DR.mirror("2026-06-19_additional_9_analyses/B2_BrainSpan_persample.csv", must_exist=False), "Figure S9 saved module table")\n'
     f'OUT = Path(DR.out("{BSC}"))   # the four brainspan_136_module_* files in the mirror',
     1, "input", "signature of the variant; BrainSpan from the original folder; the saved Figure S9 table as a replay-only reference; outputs in the mirror"),
    ('    if any(not symbol or symbol not in symbol_to_row for _, symbol in resolved_down + resolved_up):\n',
     '    if not DS.replay():   # retargeted: genes of a new signature without a BrainSpan row (no alias known) are left out and listed\n'
     '        _unres = [g for g, s in resolved_down + resolved_up if not s or s not in symbol_to_row]\n'
     '        if _unres:\n'
     '            print(f"[retarget] BrainSpan alias mapping: {len(_unres)} genes without a row, left out: {_unres}")\n'
     '        resolved_down = [(g, s) for g, s in resolved_down if s and s in symbol_to_row]\n'
     '        resolved_up = [(g, s) for g, s in resolved_up if s and s in symbol_to_row]\n'
     '    if any(not symbol or symbol not in symbol_to_row for _, symbol in resolved_down + resolved_up):\n',
     1, "semantic", "the alias table of the script covers the old 136 genes only; in new-data mirrors unmapped genes are left out and listed instead of stopping"),
    ('    out.to_csv(OUT / "brainspan_136_module_samples_recalc.csv", index=False)', '    DS.relabel_frame(out).to_csv(OUT / "brainspan_136_module_samples_recalc.csv", index=False)', 1, "semantic",
     "column names without the old counts in new-data mirrors (alias113 -> alias)"),
    ('    period.to_csv(OUT / "brainspan_136_module_period_recalc.csv", index=False)', '    DS.relabel_frame(period).to_csv(OUT / "brainspan_136_module_period_recalc.csv", index=False)', 1, "semantic", "column names"),
    ('    saved = pd.read_csv(SAVED).rename(columns={"donor": "donor_id", "structure": "structure_acronym"})\n'
     '    identifier_columns = ["donor_id", "age", "structure_acronym"]\n'
     '    if len(saved) != len(out) or not all(',
     '    saved = pd.read_csv(SAVED).rename(columns={"donor": "donor_id", "structure": "structure_acronym"}) if SAVED else None\n'
     '    identifier_columns = ["donor_id", "age", "structure_acronym"]\n'
     '    if saved is not None and len(saved) != len(out) or saved is not None and not all(',
     1, "semantic", "the saved-panel order check in the replay mirrors only"),
    ('        "saved_panel_reproduction": {\n'
     '            "matched_rows": int(len(saved)),\n'
     '            "max_abs_difference_down_after_saved_4dp_rounding": float(np.max(np.abs(out["Down_module_all524_z"].to_numpy() - saved["Down_module_z"].to_numpy()))),\n'
     '            "max_abs_difference_up_after_saved_4dp_rounding": float(np.max(np.abs(out["Up_module_all524_z"].to_numpy() - saved["Up_module_z"].to_numpy()))),\n'
     '        },',
     '        "saved_panel_reproduction": ({\n'
     '            "matched_rows": int(len(saved)),\n'
     '            "max_abs_difference_down_after_saved_4dp_rounding": float(np.max(np.abs(out["Down_module_all524_z"].to_numpy() - saved["Down_module_z"].to_numpy()))),\n'
     '            "max_abs_difference_up_after_saved_4dp_rounding": float(np.max(np.abs(out["Up_module_all524_z"].to_numpy() - saved["Up_module_z"].to_numpy()))),\n'
     '        } if saved is not None else "not compared: the saved Figure S9 table is of the old 136 genes"),',
     1, "semantic", "comparison with the saved old panel in the replay mirrors only"),
    ('    (OUT / "brainspan_136_module_summary.json").write_text(json.dumps(summary, indent=2) + "\\n")',
     '    if not DS.replay():   # retargeted: keys without the old counts\n'
     '        def _rk(o):\n'
     '            return {DS.label_key(k): _rk(v) for k, v in o.items()} if isinstance(o, dict) else o\n'
     '        summary = _rk(summary)\n'
     '    (OUT / "brainspan_136_module_summary.json").write_text(json.dumps(summary, indent=2) + "\\n")', 1, "semantic", "json keys without the old counts in new-data mirrors"),
]
SPEC_W2["03_development_organoids/cellwise_primary_LB1/analysis_g14_brainspan.py"] = [
    ('from _lb1_common import HERE, ROOT, MGI, cellwise136, ortho',
     f'sys.path.insert(0, DR.script_dir("{LB1_PKG}"))   # retargeted: _lb1_common lives in the 06_gene_sets_genetics copy folder (the package splits LB1)\n'
     'from _lb1_common import MGI_DATA, DS, HERE, ROOT, MGI, cellwise136, ortho', 1, "import",
     "the package places _lb1_common.py in 06_gene_sets_genetics/cellwise_primary_LB1, not next to this script (in the project both were in results/LB1)"),
    ('BS = f"{ROOT}/Analysis/2026-06-19_additional_9_analyses/brainspan"\nAUDIT = f"{ROOT}/Analysis/2026-09-03_full_reaudit/audit/data"\nHGNC = f"{MGI}/data/hgnc_complete_set.txt"',
     'BS = DR.orig("2026-06-19_additional_9_analyses/brainspan")\n'
     f'AUDIT = DR.mirror("{BSC}")   # M09a outputs of the same mirror\n'
     'HGNC = f"{MGI_DATA}/hgnc_complete_set.txt"', 1, "input", "BrainSpan (public) from the original folder; M09a outputs from the mirror"),
    ('for arm, sc in [("Down", "Down_module_alias113_all524_z"), ("Up", "Up_module_alias23_all524_z")]:',
     'for arm, sc in [("Down", DS.label("Down_module_alias113_all524_z")), ("Up", DS.label("Up_module_alias23_all524_z"))]:', 1, "semantic", "M09a column names of the mirror"),
    ('for arm, key in [("Down", "Down_alias113_kruskal_p"), ("Up", "Up_alias23_kruskal_p")]:', 'for arm, key in [("Down", DS.label("Down_alias113_kruskal_p")), ("Up", DS.label("Up_alias23_kruskal_p"))]:', 1, "semantic", "M09a json keys of the mirror"),
    ('for arm, n in [("Down", 113), ("Up", 23)]:', 'for arm, n in [("Down", DS.signature()[1]["down"]), ("Up", DS.signature()[1]["up"])]:', 1, "assert", "set sizes of the mirror"),
    ('label=f"CW {arm} ({nm} of {113 if arm == \'Down\' else 23}), LOWESS")', 'label=f"CW {arm} ({nm} of {DS.signature()[1][arm.lower()]}), LOWESS")', 1, "semantic", "set sizes of the mirror in the trial-panel legend"),
]

# ================================================================ M10: human DP140 detection against the mouse steps
GR = "2026-10-13_dp140_gradient_vs_decline"
PATH_ROWS += [(f"{GR}/", "M10", "w2", "results/ and figures/ of analysis_dp140_gradient_vs_decline.py (mouse steps from M02c and L09 against human detection)")]
STEPS_W2 += [
    ("M10a", "02_human_single_cell/dp140_gradient_vs_decline/analysis_dp140_gradient_vs_decline.py", [],
     [f"{GR}/results/{f}" for f in ["excluded_classes.tsv", "class_mapping.tsv", "human_class_detection.tsv", "check_vs_2026-06-12_celltype_csv.tsv",
                                    "correlations.tsv", "paired_points.tsv", "alternative_predictors_collapsed.tsv", "depth_check.tsv", "bootstrap_rho.tsv"]], {"full"}),
]
SPEC_W2["02_human_single_cell/dp140_gradient_vs_decline/analysis_dp140_gradient_vs_decline.py"] = [
    ('HERE = os.path.dirname(os.path.abspath(__file__)); OUT = f"{HERE}/results"; FIG = f"{HERE}/figures"',
     f'import drsets as DS   # retargeted (wave 2)\nHERE = DR.out("{GR}"); OUT = DR.out("{GR}/results"); FIG = DR.out("{GR}/figures")', 1, "output", "results and figures in the mirror"),
    ('F_MOUSE = f"{A}/2026-09-29_cellwise_primary/results/LA/G4_celltype_steps.tsv"\nmouse = pd.read_csv(F_MOUSE, sep="\\t"); mouse = mouse[mouse.set == "CW_Down113"].set_index("celltype")\nassert len(mouse) == 16\n'
     'F_MUMI = f"{A}/2026-09-15_pt_ct_markers/results/median_umi_by_celltype.csv"',
     f'F_MOUSE = DR.mirror("{LA}/G4_celltype_steps.tsv")   # M02c of the same mirror\n'
     'mouse = pd.read_csv(F_MOUSE, sep="\\t"); mouse = mouse[mouse.set == DS.mod("CW_Down113")].set_index("celltype")\n'
     'assert len(mouse) == 16 or not DS.replay()\n'
     'F_MUMI = DR.mirror("2026-09-15_pt_ct_markers/results/median_umi_by_celltype.csv")   # L09 of the variant',
     1, "input", "mouse steps (M02c) and median UMI (L09) of the variant; the old 16 types asserted in the replay mirrors only"),
    ('r2 = lambda x: round(float(x), 2)\nassert r2(mouse.loc["PN_L6_Htr2c", "step140"]) == 0.30\n'
     'exc_other = mouse.loc[["PN_L23_IT", "PN_L4_IT", "PN_L5_IT", "PN_L6_CT", "PN_L6_IT"], "step140"]\nassert (r2(exc_other.min()), r2(exc_other.max())) == (0.18, 0.26)\n'
     'inn = mouse.loc[["IN_Cck", "IN_Lamp5", "IN_Pvalb", "IN_Sst", "IN_Vip"], "step140"]\nassert (r2(inn.min()), r2(inn.max())) == (0.15, 0.20)\n'
     'gl = mouse.loc[["Astrocyte", "Microglia", "ODC", "OPC"], "step140"]\nassert (r2(gl.min()), r2(gl.max())) == (0.06, 0.11)',
     'r2 = lambda x: round(float(x), 2)\n'
     'if DS.replay():   # retargeted: the manuscript values of the old object\n'
     '    assert r2(mouse.loc["PN_L6_Htr2c", "step140"]) == 0.30\n'
     '    exc_other = mouse.loc[["PN_L23_IT", "PN_L4_IT", "PN_L5_IT", "PN_L6_CT", "PN_L6_IT"], "step140"]\n    assert (r2(exc_other.min()), r2(exc_other.max())) == (0.18, 0.26)\n'
     '    inn = mouse.loc[["IN_Cck", "IN_Lamp5", "IN_Pvalb", "IN_Sst", "IN_Vip"], "step140"]\n    assert (r2(inn.min()), r2(inn.max())) == (0.15, 0.20)\n'
     '    gl = mouse.loc[["Astrocyte", "Microglia", "ODC", "OPC"], "step140"]\n    assert (r2(gl.min()), r2(gl.max())) == (0.06, 0.11)',
     1, "assert", "the old manuscript values asserted in the replay mirrors only"),
    ('mp = pd.DataFrame(MAP, columns=["human_class", "mouse_type", "group", "basis"])\nassert set(mp.mouse_type) == set(mouse.index)',
     'mp = pd.DataFrame(MAP, columns=["human_class", "mouse_type", "group", "basis"])\n'
     'if not DS.replay():   # retargeted: a mouse type that fails the G4 rule (>= 20 nuclei in all 12 animals) on new data drops out of the mapping\n'
     '    _gone = sorted(set(mp.mouse_type) - set(mouse.index))\n'
     '    if _gone:\n        print(f"[retarget] mouse types not in G4 of this mirror, left out of the mapping: {_gone}")\n'
     '    mp = mp[mp.mouse_type.isin(mouse.index)].reset_index(drop=True)\n'
     'assert set(mp.mouse_type) == set(mouse.index)', 1, "semantic", "mapping restricted to the mouse types present in the mirror's G4 table"),
]


# ================================================================ M13: local summaries of the scDRS and MAGMA runs (T02, T03 on ncnp-trx40)
SA = "2026-09-24_scdrs_magma_mgi/results"
SB = "2026-10-05_scdrs_scz_bd"
SCDRS_PKG = "06_gene_sets_genetics/scdrs_scz_bd"
PATH_ROWS += [
    (f"{SA}/", "T02,T03", "w2", "ASD scDRS group table, top-500 gene set and MAGMA set tests with the MHC region (2026-09-24 run); T02/T03 outputs on ncnp-trx40"),
    (f"{SB}/results/", "T02,T03", "w2", "SCZ/BD scDRS and MAGMA with MHC; also the GWAS gene tables SCZ_gene.genes.out, BD_gene.genes.out (not mouse-dependent, reused by T03)"),
    (f"{SB}/results_noMHC/", "T02,T03,M13", "w2", "scDRS and MAGMA without MHC (T02/T03) and the M13a/M13b summaries"),
    (f"{SB}/results_scz_eur/", "T02,T03", "w2", "SCZ European-ancestry scDRS and MAGMA without MHC"),
    (f"{SB}/ctrl/", "T03,M13", "w2", "MAGMA control sets with MHC (T03 sets_MHC/ since the wave-2 fixes, F07) and the M13c summary"),
    (f"{SB}/ctrl_noMHC/", "T03,M13", "w2", "MAGMA control sets without MHC (T03) and the M13d summary"),
]
_T_ROWS = ([("T02", f"{SA}/group_g500_c10000_mgi.tsv"), ("T02", f"{SA}/asd_top500_mgi.gs"),
            ("T03", f"{SA}/asd_136set_mgi.gsa.out"), ("T03", f"{SA}/asd_136dirs_mgi.gsa.out")]
           + [("T03", f"{SB}/results/{t}_gene.genes.out") for t in ("SCZ", "BD")]
           + [("T02", f"{SB}/results/group_g500_c10000_{t}.tsv") for t in ("SCZ", "BD")] + [("T02", f"{SB}/results/scz_bd_top500_mgi.gs")]
           + [("T03", f"{SB}/results/{t}_136{k}_mgi.gsa.out") for t in ("SCZ", "BD") for k in ("set", "dirs")]
           + [("T02", f"{SB}/results_noMHC/group_g500_c10000_{t}_noMHC.tsv") for t in ("ASD", "SCZ", "BD")]
           + [("T02", f"{SB}/results_noMHC/asd_scz_bd_top500_mgi_noMHC.gs")]
           + [("T03", f"{SB}/results_noMHC/{t}_136{k}_mgi_noMHC.gsa.out") for t in ("ASD", "SCZ", "BD") for k in ("set", "dirs")]
           + [("T02", f"{SB}/results_scz_eur/group_g500_c10000_SCZEUR_noMHC.tsv")]
           + [("T03", f"{SB}/{c}/{t}_{x}.gsa.out") for c in ("ctrl", "ctrl_noMHC") for t in ("ASD", "SCZ", "BD")
              for x in ("observed_bgExpressed", "observed_condExpressed", "random_136", "random_113")])
FETCH_ROWS += [(st, "full", os.path.basename(rel), rel, rel,
                "ncnp-trx40 output (T02 scDRS / T03 MAGMA); superseded in dr_fetch_map.tsv by the integration (real server names) and the "
                "wave-2 fixes (F12, 2026-10-21): M00 fetches T outputs directly from ncnp-trx40 (the official path; nothing is copied to ncnp-linux)")
               for st, rel in _T_ROWS]
STEPS_W2 += [
    ("M13a", f"{SCDRS_PKG}/analysis_compare_noMHC.py", [],
     [f"{SB}/results_noMHC/compare_celltype.tsv", f"{SB}/results_noMHC/compare_summary.tsv", f"{SB}/results_noMHC/compare_noMHC.md"], {"full"}),
    ("M13b", f"{SCDRS_PKG}/analysis_depth_by_trait.py", [], [f"{SB}/results_noMHC/depth_by_trait.tsv"], {"full"}),
    ("M13c", f"{SCDRS_PKG}/analysis_magma_controls_empirical.py", [], [f"{SB}/ctrl/empirical_p.tsv"], {"full"}),
    ("M13d", f"{SCDRS_PKG}/analysis_magma_controls_empirical.py", ["--no-mhc"], [f"{SB}/ctrl_noMHC/empirical_p.tsv"], {"full"}),
]
# MAGMA set names written by T03: the 2026-10 names carry the old counts; a new-data T03 run must write the count-free names below
_MAGMA_SETS = ('import drsets as DS   # retargeted (wave 2)\n'
               'MSET = {"DP140_loss_136": "DP140_loss_136", "DP140_Down_113": "DP140_Down_113", "DP140_Up_23": "DP140_Up_23"} if DS.replay() else \\\n'
               '    {"DP140_loss_136": "DP140_loss", "DP140_Down_113": "DP140_Down", "DP140_Up_23": "DP140_Up"}   # T03 contract (new-data runs)\n')
SPEC_W2[f"{SCDRS_PKG}/analysis_compare_noMHC.py"] = [
    ('HERE = os.path.dirname(os.path.abspath(__file__))\n'
     'ASD = os.path.join(HERE, "..", "2026-09-24_scdrs_magma_mgi", "results")\n'
     'RES, NOM = os.path.join(HERE, "results"), os.path.join(HERE, "results_noMHC")\n'
     'MAP = os.path.join(HERE, "..", "2026-09-24_mgi_strict_orthology", "results", "orthology_map.tsv")\n'
     'GENES_OUT = {"ASD": os.path.join(HERE, "..", "2026-09-15_scdrs_precision", "results", "asd_gene.genes.out"),  # md5 f515b218...',
     _MAGMA_SETS +
     f'ASD = DR.mirror("{SA}")   # T02/T03 outputs of the variant\n'
     f'RES, NOM = DR.mirror("{SB}/results"), DR.out("{SB}/results_noMHC")\n'
     f'MAP = DR.mirror("{MGI_RES}/orthology_map.tsv")   # M07a of the same mirror\n'
     'GENES_OUT = {"ASD": DR.orig("2026-09-15_scdrs_precision/results/asd_gene.genes.out"),  # GWAS gene statistics, not mouse-dependent; md5 f515b218...',
     1, "input", "scDRS/MAGMA tables of the variant (T02/T03), orthology map (M07a); the ASD MAGMA gene table (GWAS only) from the original folder; outputs in the mirror"),
    ('            for k, lab in (("DP140_loss_136", "136"), ("DP140_Down_113", "Down113"), ("DP140_Up_23", "Up23")):\n'
     '                s[f"magma_{lab}_p"], s[f"magma_{lab}_ngenes"] = m.loc[k, "P"], int(m.loc[k, "NGENES"])',
     '            for k, lab in (("DP140_loss_136", "136"), ("DP140_Down_113", "Down113"), ("DP140_Up_23", "Up23")):\n'
     '                s[f"magma_{lab}_p"], s[f"magma_{lab}_ngenes"] = m.loc[MSET[k], "P"], int(m.loc[MSET[k], "NGENES"])',
     1, "semantic", "MAGMA set names of the T03 run of the variant (MSET)"),
    ('sm = pd.DataFrame(sum_rows)\n', 'sm = pd.DataFrame(sum_rows)\n'
     'if not DS.replay():   # retargeted: column names without the old counts (magma_136_p -> magma_set_p ...)\n'
     '    sm = sm.rename(columns=lambda c: c.replace("magma_136_", "magma_set_").replace("Down113", "Down").replace("Up23", "Up"))\n',
     1, "semantic", "summary columns without the old counts in new-data mirrors"),
    ('open(os.path.join(NOM, "compare_noMHC.md"), "w").write("\\n".join(lines) + "\\n")',
     'open(os.path.join(NOM, "compare_noMHC.md"), "w").write("\\n".join(DS.label(l) for l in lines) + "\\n")   # retargeted: headers without the old counts in new-data mirrors',
     1, "semantic", "report headers (MAGMA 136 p, Down-113 p, Up-23 p) without the old counts in new-data mirrors"),
]
# wave-2 fixes (2026-10-21, audit review F07, F08): with-MHC scDRS of SCZ/BD has no T02 producer on new data, so those two
# inputs are optional with an explicit "not computed" status (never filled with old values); every other input is required in
# new-data mirrors; the Markdown reads the renamed p-value columns and every MAGMA p is required (no silent "-")
SPEC_W2[f"{SCDRS_PKG}/analysis_compare_noMHC.py"] += [
    ('ct_rows, sum_rows, missing = [], [], []',
     'ct_rows, sum_rows, missing = [], [], []\nnot_computed = []   # retargeted (F07): optional inputs without a producer on new data',
     1, "semantic", "list of optional inputs not computed on new data (F07)"),
    ('        if not os.path.exists(gp):\n            missing.append(gp); sum_rows.append(s); continue\n',
     '        if not os.path.exists(gp):\n'
     '            if DS.replay():\n'
     '                missing.append(gp); sum_rows.append(s); continue\n'
     '            if not (cond == "with" and t in ("SCZ", "BD")):   # retargeted (F07): every other scDRS table has a T02 producer\n'
     '                raise SystemExit(f"M13a: required scDRS group table missing in the {DR.VARIANT} mirror: {gp}")\n'
     '            s["scdrs_status"] = "not computed: T02 runs no SCZ/BD scDRS with the MHC region (author decision)"   # never filled with old values\n'
     '            not_computed.append(gp)\n'
     '            if not (os.path.exists(sp) and os.path.exists(dp)):\n'
     '                raise SystemExit(f"M13a: required MAGMA output missing: {[x for x in (sp, dp) if not os.path.exists(x)]}")\n'
     '            m = pd.concat([gsa(sp), gsa(dp)])\n'
     '            for k, lab in (("DP140_loss_136", "136"), ("DP140_Down_113", "Down113"), ("DP140_Up_23", "Up23")):\n'
     '                s[f"magma_{lab}_p"], s[f"magma_{lab}_ngenes"] = m.loc[MSET[k], "P"], int(m.loc[MSET[k], "NGENES"])\n'
     '            sum_rows.append(s); continue\n'
     '        if not DS.replay():\n'
     '            s["scdrs_status"] = "computed"\n',
     1, "semantic", "new-data mirrors: SCZ/BD scDRS with MHC 'not computed' (no T02 producer; MAGMA still read), any other missing input stops (F07)"),
    ('            missing += [x for x in (sp, dp) if not os.path.exists(x)]',
     '            if not DS.replay():   # retargeted (F07): the MAGMA outputs of T03 are required in new-data mirrors\n'
     '                raise SystemExit(f"M13a: required MAGMA output missing: {[x for x in (sp, dp) if not os.path.exists(x)]}")\n'
     '            missing += [x for x in (sp, dp) if not os.path.exists(x)]',
     1, "semantic", "missing T03 MAGMA outputs stop the step in new-data mirrors (F07)"),
    ('lines = ["# scDRS and MAGMA with vs without the extended MHC region", ""]\n',
     '# retargeted (F08): the Markdown reads the same p-value columns as the summary table (renamed in new-data mirrors), and a\n'
     '# MAGMA p the summary must hold is required, never shown as "-"\n'
     'PCOL = {k: (f"magma_{k}_p" if DS.replay() else f"magma_{v}_p") for k, v in (("136", "set"), ("Down113", "Down"), ("Up23", "Up"))}\n'
     'if not DS.replay():\n'
     '    for _c in PCOL.values():\n'
     '        if _c not in sm.columns or sm[_c].isna().any():\n'
     '            raise SystemExit(f"M13a: {_c} missing for {sm.loc[sm[_c].isna(), [\'trait\', \'MHC\']].values.tolist() if _c in sm.columns else \'every row\'}")\n'
     'lines = ["# scDRS and MAGMA with vs without the extended MHC region", ""]\n'
     'if not_computed:   # retargeted (F07)\n'
     '    lines += ["Not computed (no producer on new data; author decision, never filled with old values):", *[f"- {m}" for m in not_computed], ""]\n',
     1, "semantic", "Markdown p-value columns follow the summary names; required MAGMA p checked; not-computed inputs listed (F07, F08)"),
    ("                 + f\" | {f(g.get('magma_136_p', np.nan))} | {f(g.get('magma_Down113_p', np.nan))} | {f(g.get('magma_Up23_p', np.nan))} |\")",
     "                 + f\" | {f(g.get(PCOL['136'], np.nan))} | {f(g.get(PCOL['Down113'], np.nan))} | {f(g.get(PCOL['Up23'], np.nan))} |\")   # retargeted (F08)",
     1, "semantic", "the Markdown reads the renamed MAGMA p columns (F08)"),
]
SPEC_W2[f"{SCDRS_PKG}/analysis_depth_by_trait.py"] = [
    ('HERE = os.path.dirname(os.path.abspath(__file__))\n'
     'umi = pd.read_csv(os.path.join(HERE, "..", "2026-09-15_pt_ct_markers", "results", "median_umi_by_celltype.csv")).set_index("cell_type")["median_umi"]\n'
     'ct = pd.read_csv(os.path.join(HERE, "results_noMHC", "compare_celltype.tsv"), sep="\\t")\n'
     '_gp = os.path.join(HERE, json.load(open(os.path.join(HERE, "f2_sources.json")))["traits"]["SCZ"]["group"])',
     f'HERE = DR.mirror("{SB}")   # folder of the T02/T03 tables of the variant (f2_sources.json paths are relative to it)\n'
     'umi = pd.read_csv(DR.mirror("2026-09-15_pt_ct_markers/results/median_umi_by_celltype.csv")).set_index("cell_type")["median_umi"]   # L09\n'
     f'ct = pd.read_csv(DR.mirror("{SB}/results_noMHC/compare_celltype.tsv"), sep="\\t")   # M13a\n'
     f'_gp = DR.mirror("{SB}/" + json.load(open(DR.orig("{SB}/f2_sources.json")))["traits"]["SCZ"]["group"], must_exist=False)   # config of the figure builders (not mouse-dependent)',
     1, "input", "L09 median UMI, M13a table and the SCZ-EUR group table (T02) of the variant; the f2_sources.json config from the original folder"),
    ('out.to_csv(os.path.join(HERE, "results_noMHC", "depth_by_trait.tsv"), sep="\\t", index=False, float_format="%.4g")',
     f'out.to_csv(os.path.join(DR.out("{SB}/results_noMHC"), "depth_by_trait.tsv"), sep="\\t", index=False, float_format="%.4g")', 1, "output", "in the mirror"),
]
SPEC_W2[f"{SCDRS_PKG}/analysis_magma_controls_empirical.py"] = [
    ('HERE = os.path.dirname(os.path.abspath(__file__))\nASD_DIR = os.path.join(HERE, "..", "2026-09-24_scdrs_magma_mgi", "results")',
     _MAGMA_SETS + f'HERE = DR.mirror("{SB}")   # T03 tables of the variant (results/, results_noMHC/, ctrl/, ctrl_noMHC/)\nASD_DIR = DR.mirror("{SA}")',
     1, "input", "T03 tables of the variant from the mirror; the output in the mirror's ctrl/ or ctrl_noMHC/"),
    ('    for s, rnd_tag in (("DP140_loss_136", "136"), ("DP140_Down_113", "113"), ("DP140_Up_23", None)):\n'
     '        r = {"trait": t, "set": s, "n_genes": int(obs.loc[s, "NGENES"]), "beta": obs.loc[s, "BETA"],\n'
     '             "p_default": obs.loc[s, "P"], "p_bg_expressed": bg.loc[s, "P"], "p_cond_expressed": cond.loc[s, "P"]}',
     '    for s0, rnd_tag in (("DP140_loss_136", "136"), ("DP140_Down_113", "113"), ("DP140_Up_23", None)):\n'
     '        s = MSET[s0]   # retargeted: set name of the T03 run of the variant\n'
     '        r = {"trait": t, "set": s, "n_genes": int(obs.loc[s, "NGENES"]), "beta": obs.loc[s, "BETA"],\n'
     '             "p_default": obs.loc[s, "P"], "p_bg_expressed": bg.loc[s, "P"], "p_cond_expressed": cond.loc[s, "P"]}',
     1, "semantic", "MAGMA set names of the T03 run (old names in the replay mirrors; the random-set file names stay random_136/random_113 as written by T03)"),
    ('out.to_csv(os.path.join(HERE, CTRL, "empirical_p.tsv"), sep="\\t", index=False, float_format="%.4g")',
     f'out.to_csv(os.path.join(DR.out("{SB}/" + CTRL), "empirical_p.tsv"), sep="\\t", index=False, float_format="%.4g")', 1, "output", "in the mirror"),
]


# ================================================================ M14: genetic background (on the L14 pileups and pseudo-bulks)
import glob as _glob
SUB = "2026-10-15_mouse_substrain_check/results"
SUB_PKG = "04_mouse_processing/mouse_genetic_background"
_ANALYSIS = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
REPLACE_PREFIX["2026-10-15_mouse_substrain_check/"] = [
    (f"{SUB}/allele_pileup_part", "L14", "w2", "file-level (wave 2): per-animal allele pileups at the B10/6NJ sites (allele_pileup_part*.vcf.gz)"),
    (f"{SUB}/pb_", "L14", "w2", "file-level: pseudo-bulk counts and DESeq2 of all nuclei and of PN_L6_Htr2c (pb_counts_*.tsv.gz, pb_all_*.tsv)"),
    (f"{SUB}/snp_", "M14", "w2", "file-level: outputs of analysis_snp_background.py and analysis_snp_segments.py (and analysis_snp_origin.py, not retargeted)"),
    (f"{SUB}/genes136_vs_segments.tsv", "M14", "w2", "file-level: output of analysis_136_vs_segments.py"),
    (f"{SUB}/segment_cis_test.tsv", "M14", "w2", "file-level: output of analysis_segment_cis_test.py"),
    (f"{SUB}/class_tests_", "M14", "w2", "file-level: outputs of analysis_class_tests_without_segments.py"),
    (f"{SUB}/substrain_markers", "none", "w2", "file-level: old marker tables of the reads (not read by a retargeted script)"),
    (f"{SUB}/positional_windows.tsv", "none", "w2", "file-level: old output of analysis_positional_clusters.py (not retargeted)"),
]
_VCFS = sorted(os.path.basename(p) for p in _glob.glob(os.path.join(_ANALYSIS, SUB, "allele_pileup_part*.vcf.gz")))
FETCH_ROWS += ([("L14", "full", f, f"{SUB}/{f}", f"{SUB}/{f}", "per-animal pileup part (L14 must write allele_pileup_part*.vcf.gz)") for f in _VCFS]
               + [("L14", "full", f, f"{SUB}/{f}", f"{SUB}/{f}", "pseudo-bulk of the background check (pb_per_animal_segment_genes.R / pb_all_nuclei_positions.R)")
                  for f in ["pb_all_mdx52_vs_mdx23.tsv", "pb_all_mdx23_vs_WT.tsv", "pb_all_mdx52_vs_WT.tsv", "pb_counts_PN_L6_Htr2c.tsv.gz"]])
STEPS_W2 += [
    ("M14a", f"{SUB_PKG}/analysis_snp_background.py", [],
     [f"{SUB}/{f}" for f in ["snp_allele_counts.tsv.gz", "snp_summary_per_animal.tsv", "snp_C57BL_10J_nonref_sites.tsv", "snp_C57BL_6NJ_nonref_sites.tsv", "snp_B10_windows.tsv"]], {"full"}),
    ("M14b", f"{SUB_PKG}/analysis_snp_segments.py", [], [f"{SUB}/snp_segments.tsv"], {"full"}),
    ("M14c", f"{SUB_PKG}/analysis_136_vs_segments.py", [], [f"{SUB}/genes136_vs_segments.tsv"], {"full"}),
    ("M14d", f"{SUB_PKG}/analysis_segment_cis_test.py", [], [f"{SUB}/segment_cis_test.tsv"], {"full"}),
    ("M14e", f"{SUB_PKG}/analysis_class_tests_without_segments.py", ["--draws", "20000", "--mode", "strict_keepU"],
     [f"{SUB}/class_tests_without_segments_strict_keepU_draws20000.tsv", f"{SUB}/class_tests_removed_genes.tsv"], {"full"}),
]
_SUBR = ('H = os.path.dirname(os.path.abspath(__file__)); R = f"{H}/results"',
         'import drsets as DS   # retargeted (wave 2)\n'
         f'H = os.path.dirname(os.path.abspath(__file__)); R = DR.out("{SUB}")   # L14 inputs and M14 outputs in the mirror\n'
         f'PUB = DR.orig("{SUB}")   # public inputs of the same folder: sites_B10_6NJ.tsv (MGP REL-1505), gencode_vM23_genes.tsv',
         1, "output", "the results folder of the mirror (L14 pileups and pseudo-bulks, M14 outputs); the public site list and gene table from the original folder")
SPEC_W2[f"{SUB_PKG}/analysis_snp_background.py"] = [
    _SUBR,
    ('sites = pd.read_csv(f"{R}/sites_B10_6NJ.tsv"', 'sites = pd.read_csv(f"{PUB}/sites_B10_6NJ.tsv"', 1, "orig", "public site list"),
]
SPEC_W2[f"{SUB_PKG}/analysis_snp_segments.py"] = [
    _SUBR,
    ('CW = os.path.expanduser("~/Dropbox/Research/DMD-research/Analysis/2026-09-29_cellwise_primary/results/server")', f'CW = DR.mirror("{SV}")   # L05b of the variant', 1, "input", "the mixed-model table (L05b) lists the signature genes of the variant"),
    ('genes = pd.read_csv(f"{R}/gencode_vM23_genes.tsv", sep="\\t")', 'genes = pd.read_csv(f"{PUB}/gencode_vM23_genes.tsv", sep="\\t")', 1, "orig", "public gene table"),
    ('S.to_csv(f"{R}/snp_segments.tsv", sep="\\t", index=False)', 'DS.relabel_frame(S.copy()).to_csv(f"{R}/snp_segments.tsv", sep="\\t", index=False)   # retargeted: in_136_* -> in_* in new-data mirrors', 1, "semantic",
     "column names without the old count in new-data mirrors"),
]
SPEC_W2[f"{SUB_PKG}/analysis_136_vs_segments.py"] = [
    _SUBR,
    ('CW = os.path.expanduser("~/Dropbox/Research/DMD-research/Analysis/2026-09-29_cellwise_primary/results/server")', f'CW = DR.mirror("{SV}")   # L05b of the variant', 1, "input", "signature genes (L05b mixed-model table) of the variant"),
    ('genes = pd.read_csv(f"{R}/gencode_vM23_genes.tsv", sep="\\t")', 'genes = pd.read_csv(f"{PUB}/gencode_vM23_genes.tsv", sep="\\t")', 1, "orig", "public gene table"),
]
SPEC_W2[f"{SUB_PKG}/analysis_segment_cis_test.py"] = [_SUBR]
SPEC_W2[f"{SUB_PKG}/analysis_class_tests_without_segments.py"] = [
    _SUBR,
    ('S = os.path.expanduser("~/Dropbox/Research/DMD-research/Analysis/2026-09-24_mgi_strict_orthology")', f'S = DR.script_dir("{MGI}")   # the retargeted analysis_02 (its inputs are the mirror\'s)', 1, "import",
     "analysis_02 from the retargeted copy"),
    ('genes = pd.read_csv(f"{R}/gencode_vM23_genes.tsv", sep="\\t")', 'genes = pd.read_csv(f"{PUB}/gencode_vM23_genes.tsv", sep="\\t")', 1, "orig", "public gene table"),
]


# ================================================================ M15: values of the mouse footnotes of Supplementary Table 1 (GAPS 21)
NEW_W2 += ["new/M15_supp_table1_mouse_footnote.py"]
STEPS_W2 += [("M15", "new/M15_supp_table1_mouse_footnote.py", [], [f"{KP}/M15_supp_table1_mouse_footnote.tsv"], {"full"})]
NO_OLD_OK = {"M15": "new writer (no old file); the replay mirrors check every value against the 2026-10 manuscript text inside the script"}


# ================================================================ order of the local steps (run_local.py) and known differences
# Dependency order of every local step (wave 1 and wave 2). M04 and M05 come before M07c (its uppercase check reads them in
# new-data mirrors), M02p before M02a (G3a's reproduction check) and the LA steps, M04 before M03a, M07h-j before M08,
# M09a before M09b, M02c before M10a, M13a before M13b.
ORDER_FULL = ["M06u", "M07a", "M07b", "M05b", "M05a", "M04", "M07c", "M07d", "M07e", "M07f", "M07g", "M02p", "M02a", "M01a",
              "M02b", "M02c", "M02d", "M03a", "M03b", "M07h", "M07i", "M07j", "M07k", "M08a", "M08b", "M08c", "M08d", "M08e",
              "M08f", "M08g", "M09a", "M09b", "M10a", "M13a", "M13b", "M13c", "M13d", "M14a", "M14b", "M14c", "M14d", "M14e", "M15"]


def merge_steps(steps):
    """run_local.py STEPS plus STEPS_W2, in ORDER_FULL (ids not listed keep their place at the end)."""
    allst = list(steps) + [s for s in STEPS_W2 if s[0] not in {x[0] for x in steps}]
    pos = {k: i for i, k in enumerate(ORDER_FULL)}
    return sorted(allst, key=lambda s: (pos.get(s[0], len(pos)), allst.index(s)))


# outputs that differ from the old file for a known reason that is not the copy: rel -> (json keys left out of the comparison, reason)
KNOWN_DIFF = {
    "2026-09-03_full_reaudit/audit/data/brainspan_136_module_summary.json": (
        ["saved_panel_reproduction"],
        "the reference table it compares with, 2026-06-19_additional_9_analyses/B2_BrainSpan_persample.csv, was regenerated on 2026-09-25, "
        "after the 2026-09-03 run; with the version of that run (git c22ed27, 2026-07-14) the two values reproduce (max |diff| <= 1e-17); "
        "every other key is identical"),
}


# ================================================================ analysis status apart from execution (audit recheck R04, 2026-10-22)
# A local step can finish with exit 0 and write a table or record that says an analysis item was "not computed" (a value that
# starts with "not computed", never an old value in its place). run_local.py and M00 --check report these items apart from the
# execution result and the tier completion (rerun/lib/drstatus.py scans the step's .tsv/.csv/.json outputs). The items expected
# on new data, with the decision that keeps them open:
NOT_COMPUTED_DECLARED = {
    # stage 3, decision D3 (2026-10-22, review record stage3_velmeshev): the author chose to rescore; T04 (ncnp-trx40) writes
    # the Velmeshev table of the new sets and M07h/M08e compute in every mirror that holds it (main since 2026-10-22). The two
    # entries stay for a mirror into which T04 has not been fetched (the steps then write "not computed ... T04 not fetched").
    "M07h": "S13B Velmeshev donor test of the new PB Down set: only when T04 (stage 3, D3) has not been fetched into the mirror",
    "M08e": "G6 Velmeshev donor module of the new sets: only when T04 (stage 3, D3) has not been fetched into the mirror",
    "M13a": "SCZ/BD scDRS with the MHC region: T02 runs no such scDRS on new data (author decision: two more T02 runs or keep "
            "not computed)",
}
# Analyses of the later waves that no step or producer covers yet (review record stage2_wave2_fixes, F14 scope; kept by hand).
# They are listed as "not registered" by the same reports; a tier is never complete for them, and they are not counted as failed.
LATER_WAVES = [
    # stage 3 (2026-10-22, review record stage3_regulon_followups): target overlap (M12b), the pre-specified test and power
    # (M12c), depth and leave-one-out (M12d), the mouse C2 of F6_cross_species_fix.py (M12e1) and the MGI cross-species
    # comparison (M12e2) are steps now (STEPS_W2, stage 3 block); what is left:
    ("M12 rest", "permutation (GAPS 28, no script), Fig. 7 panels and the 7d hook (figure tasks)"),
    ("M13 rest", "scdrs_contrib_depth.py, analysis_depth_by_trait.py beyond M13b, analysis_gs_in_filtered_h5ad.py, "
                 "analysis_old_vs_new.py (contribution and depth need the full scores on ncnp-trx40)"),
    ("M11 rest", "validate_rerun.py, plot_S20_diff_heatmap.py, LR dot plots, _A3_tenm_adgrl.py and its N5 writer"),
    ("M16", "old-versus-new comparison sheet (RERUN_PLAN 8; Supplementary Data 4 or 15)"),
    ("F1, F2", "panels redrawn and composites built"),
    ("B1", "Supplementary Data and Source Data builders (the SD4 cluster-markers sheet can read 2025-10-15_cluster_markers/)"),
    ("C", "run_checks_dr.sh (manuscript checks on the new numbers)"),
    ("G1", "GEO documents and the HDD copy (from L13)"),
    ("K1", "code release rebuilt"),
    ("R1", "number checks and the review build"),
]


# ================================================================ stage 3, M12 rest (2026-10-22): regulon follow-up tests
# review record stage3_regulon_followups. Four steps after M12a, on the L11 AUCell of the mirror (seed 20261020, 3,298
# PN_L6_Htr2c nuclei in main): M12b target overlap (figure copy written by the R17 figure task; registered here), M12c the
# pre-specified 13-factor test (analysis_scenic_power.py), M12d depth as a covariate and leave-one-animal-out
# (analysis_regulon_depth.py), M12e1 the mouse half of F6_cross_species_fix.py (new writer of C2 from the per-nucleus table),
# M12e2 the MGI 1:1 cross-species comparison (analysis_mgi_crossspecies.py). File names as in the original folders (the
# Supplementary Data builder reads them). Path-table rows: dr_paths.tsv "stage 3, M12 rest"; the human C3 table is frozen
# (M00 FROZEN, rerun/inputs_frozen/).
RI6 = "2026-04-27_results_inventory/F6_SCENIC"
LC = "2026-09-29_cellwise_primary/results/LC"
SPOW = "2026-09-01_scenic_power/results"
RDEP = "2026-09-28_regulon_depth/results"
XSP = "2026-09-01_crossspecies_mgi/results"
SPEC_W2.update({
    "07_communication_regulons/scenic_power/analysis_scenic_power.py": [
        ('SRC = f"{ROOT}/Analysis/2026-04-27_results_inventory/F6_SCENIC/F6_limma_dp140_regulon_stats.csv"',
         f'SRC = DR.mirror("{RI6}/F6_limma_dp140_regulon_stats.csv")', 1, "input",
         "the L11 limma table of the mirror (F6_limma_dp140.R on the per-animal AUCell of the L11 run)"),
        ('OUT = f"{ROOT}/Analysis/2026-09-01_scenic_power/results"', f'OUT = DR.out("{SPOW}")', 1, "output",
         "results folder of the mirror (same file names as the original)"),
    ],
    "07_communication_regulons/regulon_depth/analysis_regulon_depth.py": [
        ('DATA, RES = HERE / "data", HERE / "results"',
         f'RES = Path(DR.out("{RDEP}"))   # retargeted: results in the mirror; the data/ copies are replaced by the L11 tables of the mirror', 1, "output",
         "results folder of the mirror; the script no longer reads its data/ folder (old copies of the 2026-09-28 inputs)"),
        ('cells = pd.read_csv(DATA / "mouse_auc_matrix_with_loom_counts.csv.gz", index_col=0)',
         'cells = pd.read_csv(DR.mirror("2026-09-28_r4_unverifiable/data/mouse_auc_matrix_with_loom_counts.csv.gz"), index_col=0)', 1, "input",
         "per-nucleus AUCell of the L11 run (L11, placed by M00)"),
        ('assert len(cells) == 3482 and len(regs) == 192',
         'assert len(cells) == DR.expected_n("PN_L6_Htr2c") and len(regs) == 192, (len(cells), DR.expected_n("PN_L6_Htr2c"), len(regs))', 1, "assert",
         "PN_L6_Htr2c nuclei from dr_manifest.json (3,482 on the old object, 3,298 in main)"),
        ('orig_auc = pd.read_csv(DATA / "F6C_per_mouse_AUC.csv")',
         f'orig_auc = pd.read_csv(DR.mirror("{RI6}/F6C_per_mouse_AUC.csv"))', 1, "input",
         "per-animal AUCell of the same L11 run (the check of the per-animal means stays a same-run check)"),
        ('orig = pd.read_csv(DATA / "F6_limma_dp140_regulon_stats.csv")',
         f'orig = pd.read_csv(DR.mirror("{RI6}/F6_limma_dp140_regulon_stats.csv"))', 1, "input",
         "R limma table of the same L11 run (the reimplementation is checked against it)"),
    ],
    "07_communication_regulons/crossspecies_mgi/analysis_mgi_crossspecies.py": [
        ('MGI = f"{RI}/public_gene_lists/MGI/HOM_MouseHumanSequence.rpt"',
         'MGI = DR.orig("2026-04-27_results_inventory/public_gene_lists/MGI/HOM_MouseHumanSequence.rpt")', 1, "orig",
         "public MGI homology report (not mouse-data dependent)"),
        ('SC = f"{RI}/F6_SCENIC"', '', 1, "input", "the F6_SCENIC folder is read per file below (mirror, or frozen for the human table)"),
        ('OUT = f"{ROOT}/Analysis/2026-09-01_crossspecies_mgi/results"', f'OUT = DR.out("{XSP}")', 1, "output",
         "results folder of the mirror (same file names as the original)"),
        ('csv.DictReader(open(f"{SC}/F6_limma_dp140_regulon_stats.csv"))',
         f'csv.DictReader(open(DR.mirror("{RI6}/F6_limma_dp140_regulon_stats.csv")))', 1, "input",
         "the L11 limma table of the mirror: the mouse effect (DP140-loss step) of the main comparison"),
        ('csv.DictReader(open(f"{SC}/C2_mouse_diff_regulon_perm.csv"))',
         f'csv.DictReader(open(DR.mirror("{RI6}/C2_mouse_diff_regulon_perm.csv")))', 1, "input",
         "C2 of the mirror written by M12e1 (mdx52 vs wild type; printed for comparison only, not in the output files)"),
        ('csv.DictReader(open(f"{SC}/C3_human_diff.csv"))',
         f'csv.DictReader(open(DR.frozen("{RI6}/C3_human_diff.csv")))', 1, "frozen",
         "the human per-donor table (Velmeshev ASD vs control), not mouse-data dependent; frozen copy (M00 FROZEN)"),
    ],
})
NEW_W2 += ["new/M12e1_c2_mouse_diff.py"]
STEPS_W2 += [
    ("M12b", "figures/M12b_analysis_lc_target_overlap.py", [],
     [f"{LC}/G11b_target_overlap_all192.tsv", f"{LC}/G11b_target_overlap_candidates13.tsv", f"{LC}/G11b_overlap_genes_candidates13.tsv",
      f"{LC}/G11b_log.txt"], {"full"}),
    ("M12c", "07_communication_regulons/scenic_power/analysis_scenic_power.py", [],
     [f"{SPOW}/S1_pvalue_distribution.csv", f"{SPOW}/S2_prespecified_TF_test.csv", f"{SPOW}/S3_detection_limit.csv"], {"full"}),
    ("M12d", "07_communication_regulons/regulon_depth/analysis_regulon_depth.py", [],
     [f"{RDEP}/animal_depth.tsv", f"{RDEP}/regulon_depth_all.tsv", f"{RDEP}/regulon_depth_focus.tsv", f"{RDEP}/summary.txt",
      f"{RDEP}/A12_leave_one_animal_out.tsv"], {"full"}),
    ("M12e1", "new/M12e1_c2_mouse_diff.py", [], [f"{RI6}/C2_mouse_diff.csv", f"{RI6}/C2_mouse_diff_regulon_perm.csv"], {"full"}),
    ("M12e2", "07_communication_regulons/crossspecies_mgi/analysis_mgi_crossspecies.py", [],
     [f"{XSP}/C4_TF_overlap_concordance.csv", f"{XSP}/C1_tf_orthology_mgi.csv", f"{XSP}/summary.txt"], {"full"}),
]


# ================================================================ stage 3, M12t (2026-10-22): the mixed model of M12a per AUCell seed
# review record stage3_lmm_seeds; preregistration addendum 8 (the author's decision of 2026-10-22 revises "the mixed model is
# not run per seed" of addendum 7). M12a (G11a) unchanged, run once per seed of L11s with its three paths sent to the seed folder;
# the fixed seed must reproduce the main G11a outputs byte for byte. L11s is fetched into the main mirror only, so the step is
# in neither tier (tier tag "main_only"): it runs only when named, `run_local.py --variant main --steps M12t`, and the script
# refuses any other variant (run_local.py refuses it for the sensitivity variants, as every step outside the core).
L11S = f"{RI6}/L11s"
NEW_W2 += ["new/M12t_lmm_seed_sweep.py"]
STEPS_W2 += [
    ("M12t", "new/M12t_lmm_seed_sweep.py", [],
     [f"{L11S}/lmm_seed{s}.tsv" for s in range(20261020, 20261030)] + [f"{L11S}/lmm_seeds_summary.json", f"{L11S}/lmm_seeds_summary.tsv"],
     {"main_only"}),
]
