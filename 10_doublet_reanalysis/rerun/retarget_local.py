#!/usr/bin/env python3
"""retarget_local.py: copy the local analysis scripts of the rerun core into rerun/scripts/<package path> and point their
mouse-dependent inputs and their outputs at the mirror of a variant (RERUN_PLAN.md section 3-2).

Source of each copy: the code-release package (Analysis/2026-10-14_code_release/package/), whose files differ from the
project files in the ROOT line (checked with diff on 2026-10-21) and in the wording edits listed in EDITS.md. The original analysis folders and the package are
read only.

Edits, each listed in SPEC below and recorded in rerun/EDITS.tsv with its kind:
  preamble  import of rerun/lib/drpaths.py and its run-time guard, inserted after the module docstring
  input     a mouse-dependent input read through DR.mirror() (the mirror of $DR_VARIANT) instead of the original folder
  orig      an input that does not depend on the mouse data read through DR.orig() (same file as before; the script
            copy no longer sits next to its data/ folder)
  frozen    an old reference read through DR.frozen() (rerun/inputs_frozen/, sha256-checked)
  output    an output folder in the mirror (DR.out) instead of the script folder or the original results folder
  import    sys.path or exec of a sibling script points at the retargeted copy instead of the original
  assert    a fixed count replaced by the value of dr_manifest.json (DR.expected_n)
  semantic  a change of behaviour beyond paths (named and explained in the reason column)
Each SPEC edit must match exactly the stated number of times or the script stops. After editing: ast.parse of every copy,
and a residue check (AST over every string constant outside docstrings and outside DR.* call arguments): no copy may still
name a prefix of rerun/dr_paths.tsv or a {HERE}/results-style output next to the script.

Usage: python3 rerun/retarget_local.py            (re-creates every copy listed in SPEC and rerun/EDITS.tsv)
"""
import os, re, ast, sys, hashlib, csv

RERUN = os.path.dirname(os.path.abspath(__file__))
DR_DIR = os.path.dirname(RERUN)
ANALYSIS = os.path.dirname(DR_DIR)
PKG = os.path.join(ANALYSIS, "2026-10-14_code_release", "package")
SCRIPTS = os.path.join(RERUN, "scripts")
sys.path.insert(0, os.path.join(RERUN, "lib"))

PRE_MARK = "# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---"


def preamble(rel_to_lib):
    return (f"{PRE_MARK}\n"
            "import os as _dr_os, sys as _dr_sys\n"
            "if \"drpaths\" not in _dr_sys.modules:\n"
            f"    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), {rel_to_lib!r})))\n"
            "import drpaths as DR\n"
            "DR.install_guard()\n"
            "# --- end of retargeting preamble ---\n")


MGI = "06_gene_sets_genetics/mgi_strict_orthology"
PB_REL = "2026-06-12_server_analysis/results"
F3_REL = "2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"
UNIV_REL = "2026-09-03_full_reaudit/B_expressed_universe/expressed_universe_baseMean5.txt"
MGI_RES = "2026-09-24_mgi_strict_orthology/results"
MGI_DATA = "2026-09-24_mgi_strict_orthology/data"

# SPEC: package path -> list of (old, new, count, kind, reason)
SPEC = {
    "06_gene_sets_genetics/enrichment_rebuild/analysis_rebuild_enrichment_family.py": [
        ('OUT = f"{ROOT}/Analysis/2026-09-01_enrichment_rebuild/results"',
         'OUT = DR.mirror("2026-09-01_enrichment_rebuild/results", must_exist=False)', 1, "output",
         "results folder of the full script in the mirror (the definition block exec'd by analysis_01 only names it)"),
        ('open(f"{ROOT}/Analysis/2026-09-03_full_reaudit/B_expressed_universe/expressed_universe_baseMean5.txt")',
         f'open(DR.mirror("{UNIV_REL}"))', 1, "input", "expressed universe of the variant (M06)"),
        ('pd.read_csv(f"{RI}/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv")',
         f'pd.read_csv(DR.mirror("{F3_REL}"))', 1, "input", "cell-wise signature of the variant (L02w; replay: the old 136)"),
        ('pd.read_csv(f"{ROOT}/Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")',
         f'pd.read_csv(DR.mirror("{PB_REL}/01_DESeq2_PB_mdx23_vs_mdx52.csv"))', 1, "input", "per-animal DESeq2 of the variant (L03)"),
        ('pb = pb[pd.to_numeric(pb["padj"], errors="coerce") < 0.05]',
         'if DR.VARIANT in DR.REPLAY_VARIANTS:   # retargeted (audit F03): the 2026-09 PB rule (padj < 0.05 alone), replay mirrors only\n'
         '    pb = pb[pd.to_numeric(pb["padj"], errors="coerce") < 0.05]\n'
         'else:   # new-data mirrors: the fixed L06 rule (padj < 0.05 and |log2FC| > 0.25), checked against the L06 sets below\n'
         '    pb = pb[(pd.to_numeric(pb["padj"], errors="coerce") < 0.05) & (pd.to_numeric(pb["log2FoldChange"], errors="coerce").abs() > 0.25)]',
         1, "semantic",
         "audit stage-2 core review F03: in a new-data mirror the PB query sets follow the fixed L06 rule (Methods: padj < 0.05 and |log2FC| > 0.25) instead of padj alone; the replay mirrors keep the 2026-09 rule (both rules give the same 50 genes on the old table)"),
        ('PB_UP = up(pb.loc[pb["log2FoldChange"] < 0, "gene"])\n',
         'PB_UP = up(pb.loc[pb["log2FoldChange"] < 0, "gene"])\n'
         'if DR.VARIANT not in DR.REPLAY_VARIANTS:   # retargeted (audit F03): the query sets must equal the L06 sets of the same mirror\n'
         '    for _k, _s in (("CW_Down", DOWN), ("CW_Up", UP), ("PB_Down", PB_DOWN), ("PB_Up", PB_UP)):\n'
         '        assert _s == up(pd.Series(open(DR.mirror(f"2026-09-03_full_reaudit/K_pb_modules/genesets/{_k}.txt")).read().split(), dtype=str)), \\\n'
         '            f"query set {_k} differs from the L06 set of the {DR.VARIANT} mirror"\n',
         1, "semantic",
         "audit F03: in a new-data mirror the cell-wise and PB query sets of the definition block are checked equal to the L06 gene sets (CW_Down, CW_Up, PB_Down, PB_Up) of the same mirror"),
        ('REFS = [("SFARI_S1S2", SFARI),',
         'if DR.VARIANT not in DR.REPLAY_VARIANTS:   # retargeted (audit F03); below the definition block that analysis_01 executes\n'
         '    raise SystemExit("[retarget] the full enrichment family names its queries with the 2026-09 counts (136_full, Down_113, Up_23) "\n'
         '                     "and is a planned step, not part of the core; rename its queries before running it on a new-data mirror")\n'
         'REFS = [("SFARI_S1S2", SFARI),',
         1, "semantic",
         "audit F03: the full script (after the definition block exec'd by analysis_01) keeps the old count-bearing query names, so it runs in the replay mirrors only; the core never runs it"),
    ],
    f"{MGI}/analysis_00_orthology_map.py": [
        ('HOM_CURRENT = f"{HERE}/data/HOM_MouseHumanSequence_current.rpt"',
         f'HOM_CURRENT = DR.orig("{MGI_DATA}/HOM_MouseHumanSequence_current.rpt")', 1, "orig", "MGI download (not mouse-data dependent)"),
        ('MRK = f"{HERE}/data/MRK_List1.rpt"', f'MRK = DR.orig("{MGI_DATA}/MRK_List1.rpt")', 1, "orig", "MGI download"),
        ('DIRECT = f"{ROOT}/Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"',
         f'DIRECT = DR.mirror("{PB_REL}/01_DESeq2_PB_mdx23_vs_mdx52.csv")', 1, "input", "gene list and baseMean of the variant (L03)"),
        ('UNIVERSE_FILE = f"{ROOT}/Analysis/2026-09-03_full_reaudit/B_expressed_universe/expressed_universe_baseMean5.txt"',
         f'UNIVERSE_FILE = DR.mirror("{UNIV_REL}")', 1, "input", "expressed universe of the variant (M06)"),
        ('OUT_MAP = f"{HERE}/results/orthology_map.tsv"',
         f'OUT_MAP = DR.mirror("{MGI_RES}/orthology_map.tsv", must_exist=False)', 1, "output", "orthology map in the mirror (also read back by load_map)"),
        ('OUT_SUM = f"{HERE}/results/orthology_map_summary.json"',
         f'OUT_SUM = DR.mirror("{MGI_RES}/orthology_map_summary.json", must_exist=False)', 1, "output", "summary in the mirror"),
        ('os.makedirs(f"{HERE}/results", exist_ok=True)', f'os.makedirs(DR.out("{MGI_RES}"), exist_ok=True)', 1, "output", "results folder in the mirror"),
        ('open(f"{HERE}/data/download_date.txt")', f'open(DR.orig("{MGI_DATA}/download_date.txt"))', 1, "orig", "MGI download date"),
    ],
    f"{MGI}/analysis_01_reference_sets.py": [
        ('REBUILD = f"{ROOT}/Analysis/2026-09-01_enrichment_rebuild/analysis_rebuild_enrichment_family.py"',
         'REBUILD = DR.script("06_gene_sets_genetics/enrichment_rebuild/analysis_rebuild_enrichment_family.py")', 1, "import",
         "the definition block exec'd here is the retargeted copy (the original reads the old universe, 136 and DESeq2 tables)"),
        ('HGNC = f"{HERE}/data/hgnc_complete_set.txt"', f'HGNC = DR.orig("{MGI_DATA}/hgnc_complete_set.txt")', 1, "orig", "HGNC download"),
        ('pd.read_csv(f"{RI}/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv")',
         f'pd.read_csv(DR.mirror("{F3_REL}"))', 1, "input", "cell-wise signature of the variant (L02w)"),
        ('pd.read_csv(f"{ROOT}/Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")',
         f'pd.read_csv(DR.mirror("{PB_REL}/01_DESeq2_PB_mdx23_vs_mdx52.csv"))', 1, "input", "per-animal DESeq2 of the variant (L03)"),
        ('df.to_csv(f"{HERE}/results/reference_sets_summary.tsv"',
         f'df.to_csv(f"{{DR.out(\'{MGI_RES}\')}}/reference_sets_summary.tsv"', 1, "output", "summary in the mirror"),
        ('''    pb = pb[pd.to_numeric(pb.padj, errors="coerce") < 0.05]
    return dict(cellwise136=set(f3.gene), cellwise_Down=set(f3.gene[f3.dp140_effect == "DP140_loss_Down"]),
                cellwise_Up=set(f3.gene[f3.dp140_effect == "DP140_loss_Up"]),
                PB50=set(pb.gene), PB50_Down=set(pb.gene[pb.log2FoldChange > 0]),
                PB50_Up=set(pb.gene[pb.log2FoldChange < 0]))''',
         '''    if DR.VARIANT in DR.REPLAY_VARIANTS:
        # retargeted (audit stage-2 core review F03): the 2026-09 names (with counts) and PB rule (padj < 0.05 alone), kept
        # for the replay mirrors only, where they reproduce the old sets
        pb = pb[pd.to_numeric(pb.padj, errors="coerce") < 0.05]
        return dict(cellwise136=set(f3.gene), cellwise_Down=set(f3.gene[f3.dp140_effect == "DP140_loss_Down"]),
                    cellwise_Up=set(f3.gene[f3.dp140_effect == "DP140_loss_Up"]),
                    PB50=set(pb.gene), PB50_Down=set(pb.gene[pb.log2FoldChange > 0]),
                    PB50_Up=set(pb.gene[pb.log2FoldChange < 0]))
    # new-data mirrors: the L06 gene sets of the same mirror (names without counts, RERUN_PLAN 3-2) are the query sets;
    # the signature and the DESeq2 table under the fixed L06 rule (padj < 0.05 and |log2FC| > 0.25) must give the same sets.
    # Not used by the current core (M07b-g, G3a); its caller analysis_03 is not retargeted yet.
    pb = pb[(pd.to_numeric(pb.padj, errors="coerce") < 0.05) & (pd.to_numeric(pb.log2FoldChange, errors="coerce").abs() > 0.25)]
    built = dict(CW_Down=set(f3.gene[f3.dp140_effect == "DP140_loss_Down"]), CW_Up=set(f3.gene[f3.dp140_effect == "DP140_loss_Up"]),
                 PB_Down=set(pb.gene[pb.log2FoldChange > 0]), PB_Up=set(pb.gene[pb.log2FoldChange < 0]))
    l06 = {k: set(open(DR.mirror(f"2026-09-03_full_reaudit/K_pb_modules/genesets/{k}.txt")).read().split()) for k in built}
    for k in built:
        assert built[k] == l06[k], f"query set {k}: the L06 file of the {DR.VARIANT} mirror and the fixed rule differ"
    return dict(CW=l06["CW_Down"] | l06["CW_Up"], CW_Down=l06["CW_Down"], CW_Up=l06["CW_Up"],
                PB=l06["PB_Down"] | l06["PB_Up"], PB_Down=l06["PB_Down"], PB_Up=l06["PB_Up"])''', 1, "semantic",
         "audit F03: in a new-data mirror mouse_query_sets() returns the L06 sets of the same mirror under names without counts and checks them against the fixed rule; the old names and the padj-only PB rule stay for the replay mirrors (not used by the current core)"),
    ],
    f"{MGI}/analysis_02_class_tests.py": [
        ('R = f"{ROOT}/Analysis/2026-06-12_server_analysis/results"',
         f'R = DR.mirror("{PB_REL}")\nRESULTS = DR.out("{MGI_RES}")', 1, "input",
         "DESeq2 tables of the variant (L03); RESULTS = output folder in the mirror (used below)"),
        ('f"{HERE}/results/', 'f"{RESULTS}/', 7, "output", "every output of the script goes to the mirror results folder (HERE stays the copy folder, used for imports)"),
        ('    ref_A = pd.read_csv(f"{ROOT}/Analysis/2026-09-03_full_reaudit/J_pseudobulk_primary/ranked_tests_control_contrasts.csv")',
         '    _refs = [DR.mirror("2026-09-03_full_reaudit/J_pseudobulk_primary/ranked_tests_control_contrasts.csv", must_exist=False),\n'
         '             DR.mirror("2026-09-03_full_reaudit/J_pseudobulk_primary/ranked_tests_pb.csv", must_exist=False),\n'
         '             DR.mirror("2026-09-03_full_reaudit/audit_pb/data/03_expression_match_bin_sensitivity.csv", must_exist=False)]\n'
         '    _missing = [r for r in _refs if not os.path.exists(r)]\n'
         '    if _missing:\n'
         '        if DR.VARIANT in DR.REPLAY_VARIANTS:\n'
         '            raise SystemExit(f"replay mirror lacks the uppercase reference outputs {_missing}")\n'
         '        print(f"[retarget] uppercase reproduction check NOT RUN in the {DR.VARIANT} mirror: {_missing} absent (M04/M05 outputs)")\n'
         '        return\n'
         '    ref_A = pd.read_csv(DR.mirror("2026-09-03_full_reaudit/J_pseudobulk_primary/ranked_tests_control_contrasts.csv"))',
         1, "semantic",
         "check_uppercase compares the uppercase mode with the M05/M04 outputs of the same mirror; in the replay mirrors (replay, replay_e2e) they are the old outputs and the check is required, in a new-data mirror it runs only if M05 and M04 were rerun first and is otherwise skipped with a message (a comparison with the old values would fail by design)"),
        ('pd.read_csv(f"{ROOT}/Analysis/2026-09-03_full_reaudit/J_pseudobulk_primary/ranked_tests_pb.csv")',
         'pd.read_csv(DR.mirror("2026-09-03_full_reaudit/J_pseudobulk_primary/ranked_tests_pb.csv"))', 1, "input", "M05 output of the same mirror"),
        ('pd.read_csv(f"{ROOT}/Analysis/2026-09-03_full_reaudit/audit_pb/data/03_expression_match_bin_sensitivity.csv")',
         'pd.read_csv(DR.mirror("2026-09-03_full_reaudit/audit_pb/data/03_expression_match_bin_sensitivity.csv"))', 1, "input", "M04 output of the same mirror"),
    ],
    "06_gene_sets_genetics/r4_recompute/analysis_bh_five_classes.py": [
        ('SRC = (os.environ["DMD_ROOT"] + "/Analysis/2026-09-24_mgi_strict_orthology")',
         f'SRC = DR.script_dir("{MGI}")  # imports of the retargeted copies\nSRC_RES = DR.mirror("{MGI_RES}")', 1, "import",
         "import analysis_02/01 from the retargeted copies; their result tables from the mirror (SRC_RES)"),
        ('f"{SRC}/results/', 'f"{SRC_RES}/', 3, "input", "class tests A, B and the 100,000-draw sweep of the same mirror (M07)"),
        ('OUT = f"{HERE}/results"', 'OUT = DR.out("2026-09-27_r4_recompute/results")', 1, "output", "bh5 tables in the mirror"),
    ],
    "06_gene_sets_genetics/cellwise_primary_LD/analysis_G2_cellwise_class_tests.py": [
        ('ORTHO_DIR = f"{ROOT}/Analysis/2026-09-24_mgi_strict_orthology"',
         f'ORTHO_DIR = DR.script_dir("{MGI}")  # imports of the retargeted copies\nORTHO_RES = DR.mirror("{MGI_RES}")', 1, "import",
         "import analysis_01/02 from the retargeted copies; their result tables from the mirror (ORTHO_RES)"),
        ('OUT = os.path.dirname(os.path.abspath(__file__))', 'OUT = DR.out("2026-09-29_cellwise_primary/results/LD")', 1, "output",
         "G2 tables in the mirror (the original wrote next to the script)"),
        ('PB = f"{ROOT}/Analysis/2026-06-12_server_analysis/results"', f'PB = DR.mirror("{PB_REL}")', 1, "input", "DESeq2 tables of the variant (L03)"),
        ('CW = f"{ROOT}/Analysis/2026-09-29_cellwise_primary/results/server"', 'CW = DR.mirror("2026-09-29_cellwise_primary/results/server")', 1, "input",
         "cell-wise Wilcoxon tables of the variant (L02)"),
        ('f"{ORTHO_DIR}/results/class_tests_A_matched_draws20000.tsv"', 'f"{ORTHO_RES}/class_tests_A_matched_draws20000.tsv"', 1, "input",
         "R1 checks against the 20,000-draw table written by analysis_02 in the same mirror (RERUN_PLAN 5-3 M07)"),
        ('''    for si, (sid, desc, mode, stat, (mt, nb), pfilt) in enumerate(SETTINGS, start=1):
        refs = spec(mode)[2]''',
         '''    # retargeted (audit stage-2 core review F09): --settings main (run_local.py, sensitivity variants r05, r15, noreinst)
    # runs the listed settings only; each keeps its index si in SETTINGS, so its seeds and draws are those of the full run
    sel = set(sys.argv[sys.argv.index("--settings") + 1].split(",")) if "--settings" in sys.argv else None
    if sel is not None:
        assert sel and sel <= {x[0] for x in SETTINGS}, f"unknown setting in --settings {sorted(sel)}"
        print(f"[retarget] settings run: {sorted(sel)} (others not run)")
    for si, (sid, desc, mode, stat, (mt, nb), pfilt) in enumerate(SETTINGS, start=1):
        if sel is not None and sid not in sel:
            continue
        refs = spec(mode)[2]''', 1, "semantic",
         "audit F09: an optional --settings list (the sensitivity variants run setting main only, RERUN_PLAN 7); the seed of a setting stays [20260929, si, contrast, class] with si its index in the full list, and R1 (against M07d) still runs; without the option all eleven settings run as before"),
    ],
    "05_mouse_differential/cellwise_primary_LA/_la_common.py": [
        ('K = f"{ROOT}/Analysis/2026-09-03_full_reaudit/K_pb_modules"', 'K = DR.mirror("2026-09-03_full_reaudit/K_pb_modules")', 1, "input",
         "module gene sets (L06) and scores (L07) of the variant"),
        ('L = f"{ROOT}/Analysis/2026-09-03_full_reaudit/L_panel_data/data"', 'L = DR.orig("2026-09-03_full_reaudit/L_panel_data/data")', 1, "orig",
         "folder of human and mouse panel data; its mouse file mouse_umap.csv is a table prefix, so reading it from here stops (L01 mirror needed)"),
        ('GENES136 = f"{ROOT}/Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"',
         f'GENES136 = DR.mirror("{F3_REL}")', 1, "input", "cell-wise signature of the variant (L02w; replay: the old 136)"),
        ('ORTHO = f"{ROOT}/Analysis/2026-09-24_mgi_strict_orthology/results/orthology_map.tsv"',
         f'ORTHO = DR.mirror("{MGI_RES}/orthology_map.tsv", must_exist=False)', 1, "input", "orthology map of the same mirror (M07)"),
        ('OUT = f"{ROOT}/Analysis/2026-09-29_cellwise_primary/results/LA"', 'OUT = DR.out("2026-09-29_cellwise_primary/results/LA")', 1, "output", "LA tables in the mirror"),
        ('''def check_genesets():
    """The module columns CW_Down113 / CW_Up23 were scored from K_pb_modules/genesets/*.txt; confirm these are the 113/23 of the canonical 136 table."""
    d = pd.read_csv(GENES136)
    for f, k in [("CW_Down113", "DP140_loss_Down"), ("CW_Up23", "DP140_loss_Up")]:
        g = set(open(f"{K}/genesets/{f}.txt").read().split())
        assert g == set(d.gene[d.dp140_effect == k]), f
    return d''',
         '''# Module column naming of the mirror (retargeted). Old naming (the 2026-09 outputs; the replay mirror): CW_Down113, CW_Up23,
# PB_Down31, PB_step17, PB_Up19. New naming (RERUN_PLAN.md 3-2, L06/L07 on new data): CW_Down, CW_Up, PB_Down, PB_Up,
# PB_step, PB_top12, with the frozen old sets scored alongside under the suffix _old (CW_Down113_old, ...). Detected from
# the gene-set files written by L06.
NAMING = "new" if os.path.exists(f"{K}/genesets/CW_Down.txt") else "old"
CW_SETS = ([("CW_Down113", "DP140_loss_Down"), ("CW_Up23", "DP140_loss_Up")] if NAMING == "old"
           else [("CW_Down", "DP140_loss_Down"), ("CW_Up", "DP140_loss_Up")])


def check_genesets():
    """The module columns of the cell-wise sets were scored from K_pb_modules/genesets/*.txt; confirm these are the Down/Up
    genes of the signature table of the mirror, and (new naming) that the _old sets are the frozen old 113/23."""
    d = pd.read_csv(GENES136)
    for f, k in CW_SETS:
        g = set(open(f"{K}/genesets/{f}.txt").read().split())
        assert g == set(d.gene[d.dp140_effect == k]), f
    if NAMING == "new":
        o = pd.read_csv(DR.frozen("2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"))
        for f, k in [("CW_Down113_old", "DP140_loss_Down"), ("CW_Up23_old", "DP140_loss_Up")]:
            g = set(open(f"{K}/genesets/{f}.txt").read().split())
            assert g == set(o.gene[o.dp140_effect == k]), f
    return d


def set_status(sets):
    """Number of genes of each module set (retargeted, audit stage-2 core review F02). New naming: from L06_set_sizes.tsv of
    the mirror (written by L06 next to its genesets/), each size checked against the gene-set file of the mirror; a new set
    of size 0 is not scorable (empty on this variant). Old naming (the 2026-09 outputs): the gene-set files of the mirror.
    A frozen _old set or an old-naming set is never empty."""
    out = {}
    if NAMING == "new":
        sz = pd.read_csv(DR.mirror("2026-09-03_full_reaudit/K_pb_modules/L06_set_sizes.tsv"), sep="\\t").set_index("set")
    for s in sets:
        n_file = len(open(f"{K}/genesets/{s}.txt").read().split())
        if NAMING == "new":
            assert s in sz.index and int(sz.loc[s, "n_genes"]) == n_file, (s, "L06_set_sizes.tsv and the gene-set file differ")
        assert n_file > 0 or (NAMING == "new" and not s.endswith("_old")), (s, "a frozen or old-naming set is empty")
        out[s] = n_file
    return out''', 1, "semantic",
         "the gene-set check follows the column naming of the mirror; in new-data mirrors it also checks the frozen old 113/23 sets scored alongside (RERUN_PLAN 3-2, C1 item 4); replay (old naming) is the original check"),
    ],
    "05_mouse_differential/cellwise_primary_LA/analysis_G3a_pn_per_animal.py": [
        ('''cell = pd.read_csv(f"{KD}/per_cell_modules_all_celltypes.csv"); cell = cell[cell.celltype42 == "PN_L6_Htr2c"]
assert len(cell) == 3482 and pn.n_cells.sum() == 3482
chk = cell.groupby("Sample")[["CW_Down113", "CW_Up23", "PB_Down31"]].mean()
assert np.allclose(chk.loc[pn.Sample].values, pn[["CW_Down113", "CW_Up23", "PB_Down31"]].values, atol=1e-10)''',
         '''cell = pd.read_csv(f"{KD}/per_cell_modules_all_celltypes.csv"); cell = cell[cell.celltype42 == "PN_L6_Htr2c"]
N_PN = DR.expected_n("PN_L6_Htr2c")   # retargeted: the fixed 3482 of the old object, now from dr_manifest.json
SETS = (["CW_Down113", "CW_Up23", "PB_Down31"] if NAMING == "old"
        else ["CW_Down", "CW_Up", "PB_Down", "CW_Down113_old", "CW_Up23_old", "PB_Down31_old"])
SIZES = set_status(SETS)   # retargeted (audit F02): sizes from L06; an empty new set is not scorable and is not tested
EMPTY = [s for s in SETS if SIZES[s] == 0]
TESTED = [s for s in SETS if s not in EMPTY]
assert len(cell) == N_PN and pn.n_cells.sum() == N_PN
assert all((pn.Condition == c).sum() == 4 for c in GENOS), "the 4/4/4 design of the summary column"
for s in EMPTY:   # L07 keeps the column of an empty set, with no score in it
    assert cell[s].isna().all() and pn[s].isna().all(), (s, "an empty set carries scores")
assert np.isfinite(cell[TESTED].to_numpy(float)).all() and np.isfinite(pn[TESTED].to_numpy(float)).all(), "non-finite score in a non-empty set"
chk = cell.groupby("Sample")[TESTED].mean()
assert np.allclose(chk.loc[pn.Sample].values, pn[TESTED].values, atol=1e-10)''', 1, "assert",
         "3482 replaced by the PN_L6_Htr2c count of dr_manifest.json; the set list follows the naming of the mirror (new naming adds the frozen old sets for C1 item 4); explicit check of 4 animals per genotype; sizes from L06 (audit F02): an empty new set must carry no score and is left out of the tests, every other set must be finite (abnormal missingness still stops)"),
        ('rows, vals = [], []\nfor s in ["CW_Down113", "CW_Up23", "PB_Down31"]:', 'rows, vals = [], []\nfor s in TESTED:', 1, "semantic",
         "sets from TESTED: SETS without the empty new sets (identical to the original list in the old naming)"),
        ('res = pd.DataFrame(rows)\n',
         'res = pd.DataFrame(rows)\n'
         '# retargeted (audit F02): one status row per set; an empty new set is recorded as not scorable, the others as tested\n'
         'pd.DataFrame([dict(set=s, n_genes=SIZES[s], status=("not scorable: empty set" if s in EMPTY else "tested")) for s in SETS]).to_csv(\n'
         '    f"{OUT}/G3a_set_status.tsv", sep="\\t", index=False)\n'
         'for s in EMPTY:\n'
         '    print(f"[retarget] {s}: not scorable: empty set (L06); not tested; the other sets are tested")\n',
         1, "semantic", "audit F02: G3a_set_status.tsv records each set as tested or not scorable (empty set); the summary and values tables hold the tested sets only"),
        ('''old = pd.read_csv(f"{K}/pn_per_animal_modules.csv").set_index("set")
for s in ["CW_Down113", "CW_Up23", "PB_Down31"]:''',
         '''import os
_old_f = f"{K}/pn_per_animal_modules.csv"
_COLS = ["mdx23", "mdx52", "step140", "welch_p_23_vs_52", "exact_p_23_vs_52", "kruskal_p"]
if os.path.exists(_old_f):
    old = pd.read_csv(_old_f).set_index("set")
    _miss_cols = [c for c in _COLS if c not in old.columns]
    if DR.VARIANT in DR.REPLAY_VARIANTS:
        _rep = [(s, s) for s in TESTED if s in old.index]
        if NAMING == "new":
            # replay_e2e (server L06/L07 naming on the frozen old object): the _old sets, and the new sets, which L06 rebuilds
            # identically on the old object, must reproduce the old rows of the old-named reference file
            _base = {"CW_Down": "CW_Down113", "CW_Up": "CW_Up23", "PB_Down": "PB_Down31"}
            _rep += [(s, s[:-4] if s.endswith("_old") else _base[s]) for s in TESTED if s not in old.index]
        _ok = not _miss_cols and len(_rep) == len(TESTED) and all(so in old.index for _, so in _rep)
        assert _ok, ("replay: every set must be reproduced", _rep, _miss_cols)
    else:
        # new-data mirror (audit F04): the file is the M02 output of this mirror (analysis_pb_modules.py rerun); when it
        # exists it must hold every tested set under its own name and the compared columns (schema mismatch stops), and the
        # check compares every tested set; it is never compared with the old values
        _absent = [s for s in TESTED if s not in old.index]
        if _miss_cols or _absent:
            raise SystemExit(f"schema mismatch: K_pb_modules/pn_per_animal_modules.csv in the {DR.VARIANT} mirror lacks the tested sets "
                             f"{_absent} or the columns {_miss_cols}")
        _rep = [(s, s) for s in TESTED]
    assert len(_rep) == len(TESTED) > 0, "the reproduction check would compare nothing"
    print(f"[retarget] reproduction of K_pb_modules/pn_per_animal_modules.csv in the {DR.VARIANT} mirror: {_rep}")
else:
    if DR.VARIANT in DR.REPLAY_VARIANTS:
        raise SystemExit("replay mirror lacks K_pb_modules/pn_per_animal_modules.csv")
    _rep = []
    print(f"[retarget] reference table not built yet: pn_per_animal_modules.csv absent in the {DR.VARIANT} mirror (written by analysis_pb_modules.py, M02); reproduction check not run")
for s, so in _rep:''', 1, "semantic",
         "the reproduction check against K_pb_modules/pn_per_animal_modules.csv of the same mirror: required in the replay mirrors (replay, replay_e2e; in replay_e2e the new-named and _old sets are matched to the old-named rows, integration 2026-10-21); in a new-data mirror (audit F04) an absent file means the reference table is not built yet (skipped with a message), while a present file must hold every tested set and the compared columns (schema mismatch stops) and never yields zero comparisons"),
        ('        assert abs(r[a] - old.loc[s, b]) < 1e-9, (s, a, r[a], old.loc[s, b])',
         '        assert abs(r[a] - old.loc[so, b]) < 1e-9, (s, so, a, r[a], old.loc[so, b])', 1, "semantic",
         "the reproduced row is looked up under its name in the reference file (so), which differs from the set name only in replay_e2e (integration 2026-10-21)"),
    ],
    # stage 2 wave 2 (2026-10-21, review record stage2_wave2_cellchat_aucell): M12, the cell-wise regulon tests (G11a) whose
    # mdx23-vs-mdx52 rows of Zfp148(+) and Hivep2(+) are the cell-wise reference of C1 item 7
    "07_communication_regulons/cellwise_primary_LC/analysis_lc_regulon_cellwise.py": [
        ('OUT = ROOT / "Analysis/2026-09-29_cellwise_primary/results/LC"',
         'OUT = Path(DR.out("2026-09-29_cellwise_primary/results/LC"))', 1, "output",
         "G11a tables in the mirror (M12)"),
        ('AUC_CELLS = ROOT / "Analysis/2026-09-28_r4_unverifiable/data/mouse_auc_matrix_with_loom_counts.csv.gz"',
         'AUC_CELLS = Path(DR.mirror("2026-09-28_r4_unverifiable/data/mouse_auc_matrix_with_loom_counts.csv.gz"))', 1, "input",
         "per-nucleus AUCell of the variant (L11 mouse_auc_matrix_with_loom_counts.csv.gz, fetched by M00)"),
        ('F6 = ROOT / "Analysis/2026-04-27_results_inventory/F6_SCENIC"',
         'F6 = Path(DR.mirror("2026-04-27_results_inventory/F6_SCENIC"))', 1, "input",
         "per-animal AUCell and the Fig. 7 limma table of the variant (L11 F6C_per_mouse_AUC.csv, F6_limma_dp140_regulon_stats.csv)"),
        ('assert len(cells) == 3482 and len(regs) == 192',
         'assert len(cells) == DR.expected_n("PN_L6_Htr2c") and len(regs) == 192', 1, "assert",
         "PN_L6_Htr2c nuclei from dr_manifest.json instead of 3,482"),
        ('cand13 = sorted(stored.index[stored["P.Value"] < 0.05]); assert len(cand13) == 13',
         'cand13 = sorted(stored.index[stored["P.Value"] < 0.05]); assert len(cand13) == 13 or DR.VARIANT != "replay"', 1, "semantic",
         "the 13 nominal regulons of the 2026-04 limma are asserted only in the replay mirror built from the old outputs; any other "
         "mirror holds an AUCell run with seed 20261020 (D-g), whose nominal set is whatever its limma gives (the file name "
         "candidates13 and the column candidate13 are kept; Hivep2(+) and Zfp148(+) are always written)"),
        # wave-2 fixes (2026-10-21, audit review F15): the two same-run consistency checks stop the step instead of only logging
        ('chk_amean = float(np.abs(f6c.values - amean.values).max())',
         'chk_amean = float(np.abs(f6c.values - amean.values).max())\n'
         'assert chk_amean <= 1e-9, f"per-animal mean AUC differs from F6C_per_mouse_AUC.csv of the same L11 run (max {chk_amean:.3g} > 1e-9)"   # retargeted (F15)',
         1, "semantic", "the per-animal means of the per-nucleus AUCell must equal L11's F6C table within 1e-9 (same run; replay 9.9e-17)"),
        ('            np.abs(T.limma_q - T.limma_stored_q).max(), d0))\n',
         '            np.abs(T.limma_q - T.limma_stored_q).max(), d0))\n'
         '        _dl, _dp, _dq = (float(np.abs(T.limma_logFC - T.limma_stored_logFC).max()), float(np.abs(T.limma_p - T.limma_stored_p).max()),\n'
         '                         float(np.abs(T.limma_q - T.limma_stored_q).max()))   # retargeted (F15)\n'
         '        assert _dl <= 1e-9 and _dp <= 1e-6 and _dq <= 1e-6, f"limma reimplementation differs from the R limma table of the same L11 run: logFC {_dl:.3g} (tol 1e-9), p {_dp:.3g}, q {_dq:.3g} (tol 1e-6)"\n',
         1, "semantic", "the Python limma (eBayes) must reproduce L11's R limma table: |logFC| <= 1e-9, |p| and |q| <= 1e-6 (replay 1.2e-16, 7.3e-15, 1.1e-14)"),
    ],
}

# new scripts written for the rerun (no package source); the preamble is part of the file
NEW = ["new/M06_write_expressed_universe.py", "new/M11_receiver_delta.py", "new/M12_fig7d_hivep2_hook.py"]

# wave 2, local rest (2026-10-21): the copies of rerun/w2_local_rest/spec.py (new SPEC entries, the changed full
# enrichment-family entry, project-only sources N2/N3 in SRC_W2, the new writer M15); report:
# review record stage2_wave2_local_rest
sys.path.insert(0, os.path.join(RERUN, "w2_local_rest"))
import spec as _W2  # noqa: E402
SRC_W2 = _W2.apply_w2(SPEC, NEW)


def sha256(b):
    return hashlib.sha256(b).hexdigest()


def docstring_end(src):
    """Line index after the module docstring (0 when none); keeps a shebang first."""
    tree = ast.parse(src)
    if tree.body and isinstance(tree.body[0], ast.Expr) and isinstance(getattr(tree.body[0], "value", None), ast.Constant) \
            and isinstance(tree.body[0].value.value, str):
        return tree.body[0].end_lineno
    return 1 if src.startswith("#!") else 0


def residue(path, prefixes):
    """String constants outside docstrings and DR.* calls that still name a table prefix or a script-side results folder."""
    src = open(path).read(); tree = ast.parse(src); bad = []
    allowed = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and isinstance(node.func.value, ast.Name) and node.func.value.id == "DR":
            for a in list(node.args) + [k.value for k in node.keywords]:
                for sub in ast.walk(a):
                    allowed.add(id(sub))
        if isinstance(node, (ast.Module, ast.FunctionDef, ast.ClassDef, ast.AsyncFunctionDef)) and node.body \
                and isinstance(node.body[0], ast.Expr) and isinstance(node.body[0].value, ast.Constant):
            allowed.add(id(node.body[0].value))
    for node in ast.walk(tree):
        if isinstance(node, ast.JoinedStr) and id(node) not in allowed:
            txt = "".join(v.value if isinstance(v, ast.Constant) else "{" + ast.unparse(v.value) + "}" for v in node.values)
            if re.search(r"\{(HERE|ORTHO_DIR|SRC)\}/(results|data)", txt):
                bad.append((node.lineno, txt))
        if isinstance(node, ast.Constant) and isinstance(node.value, str) and id(node) not in allowed:
            for p in prefixes:
                if p.rstrip("/") in node.value:
                    bad.append((node.lineno, node.value[:120]))
            if "/Users/" in node.value:
                bad.append((node.lineno, node.value[:120]))
    return bad


def main():
    import drpaths  # noqa: F401  (reads the table; needs DR_VARIANT set only to import)
    prefixes = drpaths.PREFIXES
    edits_rows = []
    for rel, edits in SPEC.items():
        src_path = os.path.join(ANALYSIS, SRC_W2[rel]) if rel in SRC_W2 else os.path.join(PKG, rel)   # wave 2: N2/N3 sources
        src = open(src_path).read()
        text = src
        for old, new, n, kind, reason in edits:
            c = text.count(old)
            if c != n:
                raise SystemExit(f"{rel}: expected {n} match(es) of {old[:80]!r}, found {c}")
            line = text[:text.index(old)].count("\n") + 1
            text = text.replace(old, new)
            edits_rows.append(dict(script=rel, line_in_source=line, matches=n, kind=kind, before=old, after=new, reason=reason))
        dst = os.path.join(SCRIPTS, rel)
        rel_lib = os.path.relpath(os.path.join(RERUN, "lib"), os.path.dirname(dst))
        lines = text.split("\n")
        k = docstring_end(text)
        text = "\n".join(lines[:k] + preamble(rel_lib).rstrip("\n").split("\n") + lines[k:])
        edits_rows.append(dict(script=rel, line_in_source=k + 1, matches=1, kind="preamble", before="",
                               after=preamble(rel_lib), reason="import rerun/lib/drpaths.py (path table, mirror of $DR_VARIANT) and install its run-time guard"))
        ast.parse(text); compile(text, dst, "exec")   # wave 2: compile also catches a __future__ import after the preamble
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        with open(dst, "w") as fh:
            fh.write(text)
        edits_rows.append(dict(script=rel, line_in_source="", matches="", kind="source",
                               before=f"{SRC_W2[rel] if rel in SRC_W2 else 'package/' + rel} sha256 {sha256(src.encode())}", after=f"rerun/scripts/{rel} sha256 {sha256(text.encode())}",
                               reason="copy made from the code-release package"))
    for rel in NEW:
        p = os.path.join(SCRIPTS, rel)
        ast.parse(open(p).read())
        edits_rows.append(dict(script=rel, line_in_source="", matches="", kind="new", before="",
                               after=f"rerun/scripts/{rel} sha256 {sha256(open(p, 'rb').read())}", reason="new script written for the rerun"))
    problems = []
    for rel in list(SPEC) + NEW:
        for ln, s in residue(os.path.join(SCRIPTS, rel), prefixes):
            problems.append(f"{rel}:{ln}: {s}")
    if problems:
        raise SystemExit("residue check failed:\n  " + "\n  ".join(problems))
    with open(os.path.join(RERUN, "EDITS.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, ["script", "line_in_source", "matches", "kind", "before", "after", "reason"], delimiter="\t",
                           quoting=csv.QUOTE_MINIMAL, lineterminator="\n")
        w.writeheader()
        for r in edits_rows:
            w.writerow({k: (str(v).replace("\n", "\\n") if isinstance(v, str) else v) for k, v in r.items()})
    print(f"{len(SPEC)} scripts copied and retargeted, {len(NEW)} new; {sum(1 for r in edits_rows if r['kind'] not in ('source', 'new'))} edits; "
          f"residue check clean; rerun/EDITS.tsv written")


if __name__ == "__main__":
    os.environ.setdefault("DR_VARIANT", "replay")
    main()
