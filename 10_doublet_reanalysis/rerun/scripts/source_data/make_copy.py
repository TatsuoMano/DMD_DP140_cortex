#!/usr/bin/env python3
"""Stage 3 B1 (2026-10-22): make the mirror copy of the v4 Source Data builder.

Source: Manuscript/Reviews/nc_rebuild_2026-09-28/v4/build_source_data_v4.py (never written).
Copy:   rerun/scripts/source_data/build_source_data_v4.py, with the _drsd preamble (--mirror VARIANT, drpaths guard widened
        to the Source Data outputs only) and the exact replacements below. Every replacement must match the stated number of
        times; each one is logged to SD_EDITS.tsv (copy, source, line in source, matches, kind, before, after, reason), the
        columns of rerun/EDITS.tsv. The file is rewritten on each run.

Kinds: input (an input path moved to the mirror), count (a count or set name taken from the mirror instead of a typed old
value), check (an assert or check against an old value replaced by a check between independent tables of the mirror, or
dropped with the reason), layout (the copied v3 mouse blocks come from the DR parts of build_parts_dr.py), text (labels that
name the panel's highlighted regulon or the mirror), report (the build report).
usage: python3 make_copy.py
"""
import os, ast, csv

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = (os.environ["DMD_ROOT"])
SRC = f"{ROOT}/Manuscript/Reviews/nc_rebuild_2026-09-28/v4/build_source_data_v4.py"
DST = os.path.join(HERE, "build_source_data_v4.py")
LOG = os.path.join(HERE, "SD_EDITS.tsv")

PREAMBLE = ("# --- stage 3 B1 copy (2026-10-22) of Manuscript/Reviews/nc_rebuild_2026-09-28/v4/build_source_data_v4.py: inputs from the\n"
            "# mirror of --mirror VARIANT through drpaths (rerun/dr_paths.tsv), mouse v3 blocks from the DR parts (build_parts_dr.py),\n"
            "# counts from the mirror; edits in SD_EDITS.tsv (make_copy.py) ---\n"
            "import os as _o, sys as _s\n"
            "_s.path.insert(0, _o.path.dirname(_o.path.abspath(__file__)))\n"
            "import _drsd; DR, DS = _drsd.setup()\n"
            "# --- end of the stage 3 B1 preamble ---\n")

R = []   # (old, new, count, kind, reason)


def rep(old, new, kind, reason, count=1):
    R.append((old, new, count, kind, reason))


# ---------------------------------------------------------------- inputs and counts of the mirror
rep('RES = f"{ROOT}/Analysis/2026-09-29_cellwise_primary/results"', 'RES = DR.mirror("2026-09-29_cellwise_primary/results")', "input", "cell-wise results of the mirror (L02, L05a-d, M02, M03, M07, M08, M12)")
rep('PBCSV = f"{ROOT}/Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"', 'PBCSV = DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")', "input", "per-animal DESeq2 of the mirror (L03)")
rep('os.makedirs(OUTDIR, exist_ok=True)\n\nNOTE_CW',
    'os.makedirs(OUTDIR, exist_ok=True)\n'
    '# stage 3 B1: counts of the mirror (never typed) and the DR parts (mouse blocks of the v3 layout rebuilt by build_parts_dr.py)\n'
    '_SIG, _NS = DS.signature(); NCW, ND, NU = _NS["called"], _NS["down"], _NS["up"]\n'
    'PB_ALL, _PBD, _PBU = DS.pb_sets(); NPB, NPBD, NPBU = len(PB_ALL), len(_PBD), len(_PBU)\n'
    'N_PN = DR.expected_n("PN_L6_Htr2c"); N_UNIV = len(DS.universe5())\n'
    'CWMOD, CWUPMOD, PBMOD = DS.mod("CW_Down113"), DS.mod("CW_Up23"), DS.mod("PB_Down31")\n'
    '_cwh = pd.read_csv(f"{RES}/server/cw_full_mdx23_vs_mdx52.csv", nrows=1); N23, N52 = int(_cwh["n_ident.1"].iloc[0]), int(_cwh["n_ident.2"].iloc[0])\n'
    'NWT = int(pd.read_csv(f"{RES}/server/cw_full_mdx23_vs_WT.csv", nrows=1)["n_ident.2"].iloc[0])\n'
    'PARTS_DR = _drsd.PARTS_DR; MAN_DR = f"{PARTS_DR}/source_data_manifest_DR.json"; DRMAN = json.load(open(MAN_DR))\n'
    'assert DRMAN["variant"] == DR.VARIANT and not [c for c in DRMAN["checks"] if not c["ok"]], "DR parts of another mirror, or with a failed check: run build_parts_dr.py"\n'
    'assert DRMAN["counts"]["cw_called"] == NCW and DRMAN["counts"]["pb"] == NPB and DRMAN["counts"]["pn"] == N_PN\n'
    'HL = "Zfp148" if "Zfp148" in set(pd.read_csv(f"{RES}/LC/G11b_target_overlap_candidates13.tsv", sep="\\t").TF) else "Hivep2"   # highlighted regulon of the R17 Fig. 7c (D1)\n'
    'print(f"[B1] {DR.VARIANT} mirror: cell-wise {NCW} ({ND}/{NU}), PB {NPB} ({NPBD}/{NPBU}), PN_L6_Htr2c {N_PN}, mdx23/mdx52/WT nuclei {N23}/{N52}/{NWT}, universe {N_UNIV}, highlighted {HL}")\n'
    '_DRSUB = [(r"Down-113", f"Down-{ND}"), (r"Up-23", f"Up-{NU}"), (r"Down 113 / Up 23", f"Down {ND} / Up {NU}"), (r"\\b136-gene", f"{NCW}-gene"),\n'
    '          (r"\\b113 and 23 genes", f"{ND} and {NU} genes"), (r"\\b113 genes", f"{ND} genes"), (r"\\b(the|all|and|Up) 23\\b", lambda m: f"{m.group(1)} {NU}"),\n'
    '          (r"\\b(the|all) 113\\b", lambda m: f"{m.group(1)} {ND}"), (r"\\b23 genes\\b", f"{NU} genes"), (r"\\b136\\b", str(NCW)),\n'
    '          (r"\\b1,095\\b", f"{N23:,}"), (r"\\b906\\b", f"{N52:,}"), (r"\\b1,481\\b", f"{NWT:,}"), (r"\\b3,482\\b", f"{N_PN:,}"), (r"\\b7,687\\b", f"{N_UNIV:,}"),\n'
    '          (r"Down-31\\b", f"Down-{NPBD}"), (r"\\bthe 50 (pseudo-bulk genes|genes)", lambda m: f"the {NPB} {m.group(1)}"), (r"\\bthe 50\\b", f"the {NPB}")]\n'
    '\n\ndef drlabel(s):\n'
    '    """Old count-bearing text of the v4 builder -> the counts of the mirror (titles, column names, definitions, units, tests; stage 3 B1).\n'
    '    The written workbook is scanned afterwards for any old count left (scan_old_counts)."""\n'
    '    if not isinstance(s, str):\n'
    '        return s\n'
    '    for a, b in _DRSUB:\n'
    '        s = re.sub(a, b, s)\n'
    '    return s\n\n\nNOTE_CW',
    "count", "counts and set names of the mirror (signature_summary.json, L06, dr_manifest.json, cw_full headers), DR parts manifest, and the relabel of old counts in text")

# ---------------------------------------------------------------- v3 access: DR parts
rep('def v3_path(part):\n    return f"{PARTS}/{part}.xlsx"',
    'def v3_path(part):\n'
    '    if part.startswith("DR:"):   # stage 3 B1: mouse blocks rebuilt from the mirror (build_parts_dr.py)\n'
    '        return f"{PARTS_DR}/{part[3:]}.xlsx"\n'
    '    return f"{PARTS}/{part}.xlsx"\n\n\n'
    'def sheet_of(part):\n'
    '    p = part[3:] if part.startswith("DR:") else part\n'
    '    return ("DR:" if part.startswith("DR:") else "") + (f"Fig. {p[3:]}" if p.startswith("Fig") else f"Supplementary Fig. {p[7:]}")\n\n\n'
    'def bspan(part, i0, i1=None):\n'
    '    """Columns (0-based, inclusive) of blocks i0..i1 of a part (stage 3 B1: the DR parts can differ in width from v3)."""\n'
    '    b = v3_blocks(part)\n'
    '    return b[i0]["start"], b[i1 if i1 is not None else i0]["end"]',
    "layout", "DR parts (mouse blocks of the v3 layout from the mirror) next to the v3 parts; block spans read from the part")
rep('    s = re.sub(r"(^|(?<=\\. ))PB Down-31", r"\\1Animal-level Down-31", s)\n    s = s.replace("PB Down-31", "animal-level Down-31")',
    '    s = re.sub(r"(^|(?<=\\. ))PB Down-(\\d+)", r"\\1Animal-level Down-\\2", s)\n    s = re.sub(r"PB Down-(\\d+)", r"animal-level Down-\\1", s)',
    "count", "the animal-level Down set has the size of the mirror (PB Down-23)")
rep('        v3s = f"Fig. {part[3:]}" if part.startswith("Fig") else f"Supplementary Fig. {part[7:]}"\n        self.status = "unchanged" if v3s == sheet else "moved"',
    '        v3s = sheet_of(part)\n        self.dr = part.startswith("DR:")\n        self.status = "rebuilt" if self.dr else ("unchanged" if v3s == sheet else "moved")',
    "layout", "a block copied from a DR part is rebuilt, not unchanged")
rep('        self.sheet, self.panel, self.title = sheet, panel, title\n        self.cols = cols',
    '        title = drlabel(title); cols = [(drlabel(h), ([drlabel(x) for x in v] if h in ("Quantity", "Statistic") else v), drlabel(d)) for h, v, d in cols]; exp = {drlabel(k): v for k, v in (exp or {}).items()}\n'
    '        stat_unit, test, row_unit = drlabel(stat_unit), drlabel(test), drlabel(row_unit)\n'
    '        self.sheet, self.panel, self.title = sheet, panel, title\n        self.cols = cols',
    "count", "titles, column names, definitions, units and tests of new blocks, and the label cells of the Quantity and Statistic columns, carry the counts of the mirror")

# ---------------------------------------------------------------- sheets
rep('    add("Fig. 6", [whole("Fig6", "Fig. 6")])', '    add("Fig. 6", [whole("DR:Fig6", "Fig. 6")])', "layout", "Fig. 6 (CellChat) from the DR part")
rep('            add(nm, [whole(f"SuppFig{n}", nm)])', '            add(nm, [whole(("DR:" if n in (9, 16, 18) else "") + f"SuppFig{n}", nm)])', "layout", "Supplementary Fig. 9, 16 and 18 (mouse) from the DR parts")
rep('    spec = [("A", "Fig3", 0, 12), ("B", "Fig3", 14, 18), ("B", "Fig3", 20, 27), ("C", "Fig3", 29, 33), ("C", "Fig3", 35, 42),\n'
    '            ("D", "Fig3", 44, 55), ("D", "Fig3", 57, 62), ("D", "Fig3", 64, 69),\n'
    '            ("E", "Fig4", 20, 29), ("E", "Fig4", 31, 34)]',
    '    spec = [(L_, "DR:Fig3") + bspan("DR:Fig3", i_) for L_, i_ in [("A", 0), ("B", 1), ("B", 2), ("C", 3), ("C", 4), ("D", 5), ("D", 6), ("D", 7)]]',
    "layout", "Supplementary Fig. 19A-D from the DR part; E is built like Fig. 4E from the table the R17 panel reads (G5_subcluster_steps.tsv, PB_Down)")
rep('    return items + per_animal_blocks(nm, "F", "PB_Down31", "animal-level Down-31", "Supplementary Fig. 19F", status="new")',
    '    return items + subcluster_step_blocks(nm, "E", PBMOD, f"animal-level Down-{NPBD}", "Supplementary Fig. 19E") + per_animal_blocks(nm, "F", PBMOD, f"animal-level Down-{NPBD}", "Supplementary Fig. 19F", status="new")\n\n\n'
    'def subcluster_step_blocks(S, letter, mod, name, prefix):\n'
    '    """Stage 3 B1: a panel in the format of Fig. 4E (steps per sub-cluster) for module mod, from G5_subcluster_steps.tsv (the input of the R17\n'
    '    panel copy plot_fig4b_cw_subcluster_steps.py --module PB_Down31). Replaces the copy of the v3 block of v3 Fig. 4c."""\n'
    '    st = rt(f"{RES}/LA/G5_subcluster_steps.tsv"); st = st[st.set == mod].set_index("subcluster").loc[SUB].reset_index()\n'
    '    sr = rt(f"{RES}/LA/G5_subcluster_steps.tsv"); sr = sr[sr.set == mod].set_index("subcluster")\n'
    '    spec = [(h, c, d) for h, c, d in SUBSTEP_SPEC]\n'
    '    cols = [("Sub-cluster", L(st.subcluster), "Sub-cluster of PN_L6_Htr2c.")] + [(h, L(st[c]), d) for h, c, d in spec]\n'
    '    exp = {"Sub-cluster": SUB}\n'
    '    for h, c, d in spec:\n'
    '        exp[h] = [sr.loc[k, c] for k in SUB]\n'
    '    check(S, letter, "nuclei per sub-cluster equal those of the per-animal table", all(int(sr.loc[k, f"n_nuclei_{g}"]) == int(PA_SUB.loc[(PA_SUB.subcluster == k) & (PA_SUB.Condition == g), "n_nuclei"].sum()) for k in SUB for g in GT))\n'
    '    return [NB(S, letter, f"{prefix}. One row per PN_L6_Htr2c sub-cluster: genotype steps of the {name} module from pooled nuclei (bars) and with animals weighted equally (diamonds), with leave-one-animal-out ranges (whiskers). Unit: animals for the diamonds and whiskers, nuclei for the bars. No test is drawn. " + NOTE_CW,\n'
    '               cols, "nuclei (bars); animals (diamonds, whiskers)", "none drawn", exp=exp, source="results/LA/G5_subcluster_steps.tsv", row_unit="one row per sub-cluster", status="new")]',
    "layout", "Supplementary Fig. 19E from G5_subcluster_steps.tsv (set PB_Down), as the R17 panel")
rep('    assert len(p) == 48\n    pr = rt(f"{RES}/LA/G5_subcluster_per_animal.tsv")\n    key = {(a, b): (n, l, v) for a, b, n, l, v in zip(pr.subcluster, pr.Sample, pr.n_nuclei, pr.lt5_nuclei, pr[V])}\n'
    '    drawn = p[V].notna()\n    hollow = p.lt5_nuclei.astype(str).str.lower().eq("true") & drawn\n'
    '    check(S, letter, "hollow points 8 of 41 drawn", int(hollow.sum()) == 8 and int(drawn.sum()) == 41, f"{int(hollow.sum())} of {int(drawn.sum())}")',
    '    assert len(p) == 48\n    pr = rt(f"{RES}/LA/G5_subcluster_per_animal.tsv")\n    key = {(a, b): (n, l, v) for a, b, n, l, v in zip(pr.subcluster, pr.Sample, pr.n_nuclei, pr.lt5_nuclei, pr[V])}\n'
    '    drawn = p[V].notna()\n    hollow = p.lt5_nuclei.astype(str).str.lower().eq("true") & drawn\n'
    '    check(S, letter, "drawn points are the animals with nuclei in the sub-cluster; hollow points those with fewer than 5", (drawn == (p.n_nuclei > 0)).all() and (hollow == ((p.n_nuclei > 0) & (p.n_nuclei < 5))).all(), f"{int(hollow.sum())} of {int(drawn.sum())}")',
    "check", "old counts 8 of 41 replaced by the definition of the points, recomputed from n_nuclei")
rep('(points; 41 drawn of 48 rows). Unit: animals. No test is drawn. The horizontal jitter of the points is random and is not tabulated.",\n                cols, "animals", "none drawn", exp=expc, source="results/LA/G5_subcluster_per_animal.tsv", row_unit="one row per sub-cluster and animal", status=status)]',
    '(points; " + f"{int(drawn.sum())} drawn of {len(p)} rows). Unit: animals. No test is drawn. The horizontal jitter of the points is random and is not tabulated.",\n                cols, "animals", "none drawn", exp=expc, source="results/LA/G5_subcluster_per_animal.tsv", row_unit="one row per sub-cluster and animal", status=status)]',
    "count", "drawn points counted from the table")
# S20
rep('S20A_SRC = f"{ROOT}/Analysis/2026-09-24_mgi_strict_orthology/results/class_tests_A_matched_draws20000.tsv"', 'S20A_SRC = DR.mirror("2026-09-24_mgi_strict_orthology/results/class_tests_A_matched_draws20000.tsv")', "input", "per-animal class tests of the mirror (M07)")
rep('    spec = [("A", "Fig5", 0, 9), ("B", "Fig5", 11, 20), ("B", "Fig5", 22, 26), ("C", "Fig5", 28, 34), ("C", "Fig5", 36, 40), ("C", "Fig5", 42, 49)]',
    '    spec = [(L_, "DR:Fig5") + bspan("DR:Fig5", i_) for L_, i_ in [("A", 0), ("B", 1), ("B", 2), ("C", 3), ("C", 4), ("C", 5)]]', "layout", "Supplementary Fig. 20A-C from the DR part")
rep('**({"stat_unit": "genes (7,687 expressed genes; Wald statistics from 4 animals per genotype)", "test": S20A_TEST} if L == "A" else {}))',
    '**({"stat_unit": f"genes ({N_UNIV:,} expressed genes; Wald statistics from 4 animals per genotype)", "test": S20A_TEST} if L == "A" else {}))', "count", "expressed universe of the mirror")
rep('    assert len(d) == 12 and (d.universe == 7687).all()', '    assert len(d) == 12 and (d.universe == N_UNIV).all()', "count", "expressed universe of the mirror (M06)")
rep('    check(S, "A", "Dp140-loss step: SFARI rank-sum p 2.7e-15 (Supplementary Table 2)", abs(float(f.loc[("mdx23_vs_mdx52 (DP140 step)", "SFARI"), "ranksum_p"]) - 2.68e-15) < 1e-17)',
    '    check(S, "A", "DR block rows are the 12 class-by-contrast rows of the source table (universe of the mirror)", len(rows) == 12 and all(int(r_[hdr.index("Expressed genes in the ranking")][0]) == N_UNIV for r_ in rows))',
    "check", "old literal (Supplementary Table 2 value) replaced by a check of the block against the mirror")
# S22
rep('GRAD = f"{ROOT}/Analysis/2026-10-13_dp140_gradient_vs_decline/results"', 'GRAD = DR.mirror("2026-10-13_dp140_gradient_vs_decline/results")', "input", "gradient analysis of the mirror (M10)")
rep('        check(nm, P, "15 points and 12 classes", len(m) == 15 and len(c) == 12, f"{len(m)}, {len(c)}")',
    '        NT_, NC_ = len(m), len(c)\n        check(nm, P, "mouse types and classes equal the many-to-one and collapsed rows of correlations.tsv", [NC_, NT_] == sorted(set(int(x) for x in cor[(cor.set == key) & (cor.subset == "all") & (cor.method == "spearman")].n)), f"{len(m)}, {len(c)}")',
    "check", "the number of drawn types and classes of the mirror (14 and 11) checked against the correlation table instead of the old 15 and 12")
rep('One row per mouse cell type (15 points): human DP140', 'One row per mouse cell type ({NT_} points): human DP140', "count", "types of the mirror")
rep('        items.append(NB(nm, P, f"{pre}. One row per mouse cell type', '        items.append(NB(nm, P, f"{pre}. One row per mouse cell type', "text", "(anchor only)")
rep('One row per matched class (12 classes): the pairs', 'One row per matched class ({NC_} classes): the pairs', "count", "classes of the mirror")
rep('        items.append(NB(nm, P, f"{pre} (continued). One row per matched class', '        items.append(NB(nm, P, f"{pre} (continued). One row per matched class', "text", "(anchor only)")
rep('        check(nm, P, "two correlation rows (12 classes, 15 types)", len(r) == 2 and list(r.n) == [12, 15], str(list(r.n)))\n'
    '        printed = [f"12 classes: Spearman \\u03c1 = {r.r[0]:.2f}".replace("-", "\\u2212"), f"15 types: \\u03c1 = {r.r[1]:.2f}".replace("-", "\\u2212")]\n'
    '        cols = [("Pairs", ["12 matched classes (primary)", "15 mouse types"], "Unit of the correlation."),',
    '        check(nm, P, "two correlation rows (classes, types)", len(r) == 2 and list(r.n) == [NC_, NT_], str(list(r.n)))\n'
    '        printed = [f"{NC_} classes: Spearman \\u03c1 = {r.r[0]:.2f}".replace("-", "\\u2212"), f"{NT_} types: \\u03c1 = {r.r[1]:.2f}".replace("-", "\\u2212")]\n'
    '        cols = [("Pairs", [f"{NC_} matched classes (primary)", f"{NT_} mouse types"], "Unit of the correlation."),',
    "count", "classes and types of the mirror in the printed panel text")
rep('    check(nm, "A", "not-drawn correlations: strata 0.094, neurons 0.548/0.171, any-DMD 0.776, UMI 0.734, depth 0.587",\n'
    '          abs(strat.p_perm - 0.0941445) < 1e-6 and abs(neur.spearman_rho - 0.547619) < 1e-5 and abs(anyd.spearman_rho - 0.776) < 1e-3\n'
    '          and abs(umi.spearman_rho - 0.734) < 1e-3 and abs(d.spearman_rho - 0.587413) < 1e-5)',
    '    check(nm, "A", "not-drawn correlations: one row each in the mirror tables, class counts within the primary set", all(int(x) <= NC_ for x in (neur.n, anyd.n, umi.n, d.n_classes)))',
    "check", "old literal values (the 2026-10-13 text) dropped; the rows are read from the mirror tables and compared with a fresh read below")
rep('("DP140 detection (%) against the Dp140-loss step, eight neuronal classes", int(neur.n)', '(f"DP140 detection (%) against the Dp140-loss step, {int(neur.n)} neuronal classes", int(neur.n)', "count", "neuronal classes of the mirror")
rep('    rows = [("DP140 detection (%) against the Dp140-loss step, mouse values permuted within neurons and within glia", 12, strat.r',
    '    rows = [("DP140 detection (%) against the Dp140-loss step, mouse values permuted within neurons and within glia", NC_, strat.r', "count", "classes of the mirror")
rep('    check(nm, "A", "primary: rho 0.706, p 0.013, n 12", abs(p0.r - 0.706294) < 1e-5 and abs(p0.p_perm - 0.0132399) < 1e-6 and p0.n == 12)',
    '    check(nm, "A", "primary correlation row present with n = the classes drawn", int(p0.n) == NC_)', "check", "old literal values dropped (the values are in the blocks above, compared with a fresh read)")
rep('S22_STEP = {"step140": "Dp140-loss step of Down-113 (mdx23 \\u2212 mdx52)", "step427": "Dp427-only step of Down-113 (WT \\u2212 mdx23)"}',
    'S22_STEP = {"step140": f"Dp140-loss step of Down-{ND} (mdx23 \\u2212 mdx52)", "step427": f"Dp427-only step of Down-{ND} (WT \\u2212 mdx23)"}', "count", "Down set of the mirror")
# S17
rep('CCM = f"{ROOT}/Analysis/2026-09-07_cellchat_rerun/data/matrices"', 'CCM = DR.mirror("2026-09-07_cellchat_rerun/data/matrices")', "input", "CellChat matrices of the mirror (L10)")
rep('    check(nm, "A-F", "largest |difference| 29, 39, 23 (count) and 3.30, 3.73, 1.96 (weight)",\n'
    '          [mx[x] for x in "ABC"] == [29.0, 39.0, 23.0] and all(abs(mx[x] - v) < 0.005 for x, v in zip("DEF", (3.30, 3.73, 1.96))), str(mx))',
    '    import yaml as _yaml\n'
    '    _sc = [r_[0]["scale"]["vmax"] for r_ in _yaml.safe_load(open(f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/FigureS17.yaml"))["rows"] if isinstance(r_, list) and r_ and isinstance(r_[0], dict) and "scale" in r_[0]]\n'
    '    check(nm, "A-F", "largest |difference| per row equals the shared color scale of the R17 composite (FigureS17.yaml)",\n'
    '          len(_sc) == 2 and abs(max(mx[x] for x in "ABC") - _sc[0]) < 1e-9 and abs(max(mx[x] for x in "DEF") - _sc[1]) < 1e-9, f"{mx} vs {_sc}")',
    "check", "old literal maxima replaced by the scale the R17 composite uses (the panel copy computes it from the same matrices)")
# canonical set and cell-wise blocks
rep('CANON_PATH = f"{ROOT}/Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"', 'CANON_PATH = DR.mirror(DS.F3)', "input", "signature of the mirror (L02w; old file name, new content)")
rep('N_FEAT = 21823', 'N_FEAT = len(pd.read_csv(f"{RES}/server/cw_full_mdx23_vs_mdx52.csv", usecols=["gene"]))', "count", "genes tested in the mirror")
rep('    assert len(c) == 136 and (c.dp140_effect == "DP140_loss_Down").sum() == 113 and (c.dp140_effect == "DP140_loss_Up").sum() == 23',
    '    assert len(c) == NCW and (c.dp140_effect == "DP140_loss_Down").sum() == ND and (c.dp140_effect == "DP140_loss_Up").sum() == NU', "count", "signature counts of the mirror (signature_summary.json)")
rep('    assert int(d["n_ident.1"].iloc[0]) == 1095 and int(d["n_ident.2"].iloc[0]) == 906', '    assert int(d["n_ident.1"].iloc[0]) == N23 and int(d["n_ident.2"].iloc[0]) == N52', "count", "nuclei of the mirror's test")
rep('    assert set(d.gene[call]) == set(canon.gene) and call.sum() == 136', '    assert set(d.gene[call]) == set(canon.gene) and call.sum() == NCW', "count", "signature count of the mirror")
rep('    assert down.sum() == 113 and up.sum() == 23', '    assert down.sum() == ND and up.sum() == NU', "count", "signature counts of the mirror")
rep('    assert pbe.sum() == 40\n', '', "check", "old count of edged genes (40) dropped; the count is recomputed from the canonical list in the legend block below")
rep('    labeled = top + [g for g in ["Gria1", "Grin2b", "Camk2a", "Cacng2", "Hivep2"] if g not in top]', '    labeled = top + [g for g in ["Gria1", "Grin2b", "Camk2a", "Cacng2", "Hivep2"] if g not in top]', "text", "(unchanged: the R17 panel copy names the same genes)")
rep('(black edge, 40 genes)', '(black edge, " + f"{int(pbe.sum())}" + " genes)', "count", "edged genes counted")
rep('("Genes in the 136-gene set", int(call.sum()))]', '(f"Genes in the {NCW}-gene set", int(call.sum()))]', "count", "legend label with the count of the mirror")
rep('    check(S, "A", "counts 113 / 23 / 40 / 136", (int(down.sum()), int(up.sum()), int(pbe.sum()), int(call.sum())) == (113, 23, 40, 136))',
    '    check(S, "A", "counts lower / higher / called equal signature_summary.json of the mirror", (int(down.sum()), int(up.sum()), int(call.sum())) == (ND, NU, NCW))', "check", "counts of the mirror")
rep('    v = rt(f"{RES}/LA/G3a_pn_per_animal_values.tsv"); v = v[v.set == "CW_Down113"].copy()\n    sm = rt(f"{RES}/LA/G3a_pn_per_animal_summary.tsv"); sm = sm[sm.set == "CW_Down113"].iloc[0]',
    '    v = rt(f"{RES}/LA/G3a_pn_per_animal_values.tsv"); v = v[v.set == CWMOD].copy()\n    sm = rt(f"{RES}/LA/G3a_pn_per_animal_summary.tsv"); sm = sm[sm.set == CWMOD].iloc[0]', "count", "module name of the mirror (CW_Down)")
rep('    vraw = rt(f"{RES}/LA/G3a_pn_per_animal_values.tsv"); vraw = vraw[vraw.set == "CW_Down113"]', '    vraw = rt(f"{RES}/LA/G3a_pn_per_animal_values.tsv"); vraw = vraw[vraw.set == CWMOD]', "count", "module name")
rep('    smraw = rt(f"{RES}/LA/G3a_pn_per_animal_summary.tsv"); smraw = smraw[smraw.set == "CW_Down113"].iloc[0]', '    smraw = rt(f"{RES}/LA/G3a_pn_per_animal_summary.tsv"); smraw = smraw[smraw.set == CWMOD].iloc[0]', "count", "module name")
rep('    g = rt(f"{RES}/LA/G4_celltype_steps.tsv"); g = g[g.set == "CW_Down113"].sort_values("step140", kind="stable").reset_index(drop=True)\n    assert len(g) == 16\n'
    '    gr = rt(f"{RES}/LA/G4_celltype_steps.tsv"); gr = gr[gr.set == "CW_Down113"].set_index("celltype")',
    '    g = rt(f"{RES}/LA/G4_celltype_steps.tsv"); g = g[g.set == CWMOD].sort_values("step140", kind="stable").reset_index(drop=True)\n    NTY = len(g)\n'
    '    gr = rt(f"{RES}/LA/G4_celltype_steps.tsv"); gr = gr[gr.set == CWMOD].set_index("celltype")\n'
    '    _ex = rt(f"{RES}/LA/G4_excluded_celltypes.tsv")\n'
    '    check(S, "D", "drawn and excluded cell types are the allowed types of dr_manifest.json with nuclei", set(g.celltype) | set(_ex.celltype) <= set(DS.allowed_types()) and not set(g.celltype) & set(_ex.celltype), (len(g), len(_ex)))',
    "count", "15 cell types in the mirror (IN_Cck has an animal below 20 nuclei); the old 16 is not asserted")
rep('("Order from bottom", list(range(1, 17))', '("Order from bottom", list(range(1, NTY + 1))', "count", "types of the mirror")
rep('"Fig. 4D. One row per cell type (16 types with at least 20 nuclei in every animal)', 'f"Fig. 4D. One row per cell type ({NTY} types with at least 20 nuclei in every animal)', "count", "types of the mirror")
rep('    ev = rt(f"{RES}/LA/G4_exc_vs_glia.tsv"); ev = ev[ev.set == "CW_Down113"].reset_index(drop=True)\n    evr = rt(f"{RES}/LA/G4_exc_vs_glia.tsv"); evr = evr[evr.set == "CW_Down113"].reset_index(drop=True)',
    '    ev = rt(f"{RES}/LA/G4_exc_vs_glia.tsv"); ev = ev[ev.set == CWMOD].reset_index(drop=True)\n    evr = rt(f"{RES}/LA/G4_exc_vs_glia.tsv"); evr = evr[evr.set == CWMOD].reset_index(drop=True)', "count", "module name")
rep('    st = rt(f"{RES}/LA/G5_subcluster_steps.tsv"); st = st[st.set == "CW_Down113"].set_index("subcluster").loc[SUB].reset_index()\n    sr = rt(f"{RES}/LA/G5_subcluster_steps.tsv"); sr = sr[sr.set == "CW_Down113"].set_index("subcluster")',
    '    st = rt(f"{RES}/LA/G5_subcluster_steps.tsv"); st = st[st.set == CWMOD].set_index("subcluster").loc[SUB].reset_index()\n    sr = rt(f"{RES}/LA/G5_subcluster_steps.tsv"); sr = sr[sr.set == CWMOD].set_index("subcluster")', "count", "module name")
rep('    check(S, "E", "sc3 has 2 / 2 / 1 animals", (st.n_animals_WT[3], st.n_animals_mdx23[3], st.n_animals_mdx52[3]) == (2, 2, 1))',
    '    check(S, "E", "animals per sub-cluster and genotype equal the animals with nuclei in the per-animal table", all(int(st.loc[i, f"n_animals_{g_}"]) == int(((PA_SUB.subcluster == k) & (PA_SUB.Condition == g_) & (PA_SUB.n_nuclei > 0)).sum()) for i, k in enumerate(SUB) for g_ in GT))',
    "check", "old counts (sc3 2/2/1) replaced by a recount from G5_subcluster_per_animal.tsv")
rep('    key = {(a, b): (n, l, v) for a, b, n, l, v in zip(pr.subcluster, pr.Sample, pr.n_nuclei, pr.lt5_nuclei, pr.CW_Down113_eqWT_units)}\n    drawn = p.CW_Down113_eqWT_units.notna()\n'
    '    hollow = p.lt5_nuclei.astype(str).str.lower().eq("true") & drawn\n    check(S, "F", "hollow points 8 of 41 drawn", int(hollow.sum()) == 8, str(int(hollow.sum())))',
    '    VC = f"{CWMOD}_eqWT_units"; p["CW_Down113_eqWT_units"] = p[VC]\n'
    '    key = {(a, b): (n, l, v) for a, b, n, l, v in zip(pr.subcluster, pr.Sample, pr.n_nuclei, pr.lt5_nuclei, pr[VC])}\n    drawn = p.CW_Down113_eqWT_units.notna()\n'
    '    hollow = p.lt5_nuclei.astype(str).str.lower().eq("true") & drawn\n    check(S, "F", "drawn points are the animals with nuclei; hollow those with fewer than 5", (drawn == (p.n_nuclei > 0)).all() and (hollow == ((p.n_nuclei > 0) & (p.n_nuclei < 5))).all(), str(int(hollow.sum())))',
    "count", "module column of the mirror (CW_Down_eqWT_units); old 8 hollow points replaced by the definition")
rep('(points; 41 drawn of 48 rows). Unit: animals. No test is drawn. The horizontal jitter of the points is random and is not tabulated.",\n                    cols, "animals", "none drawn", exp=expc, source="results/LA/G5_subcluster_per_animal.tsv", row_unit="one row per sub-cluster and animal"))',
    '(points; " + f"{int(drawn.sum())} drawn of {len(p)} rows). Unit: animals. No test is drawn. The horizontal jitter of the points is random and is not tabulated.",\n                    cols, "animals", "none drawn", exp=expc, source="results/LA/G5_subcluster_per_animal.tsv", row_unit="one row per sub-cluster and animal"))',
    "count", "drawn points counted")
rep('SUB = ["sc0", "sc1", "sc2", "sc3"]\n', 'SUB = ["sc0", "sc1", "sc2", "sc3"]\nPA_SUB = rt(f"{RES}/LA/G5_subcluster_per_animal.tsv")\n', "count", "per-animal sub-cluster table for the recount checks (stage 3 B1)")
rep('            ("Leave-one-animal-out recomputations", "n_LOO_recomputations", "Number of animals left out in turn (each contributing animal once).")]\n    cols = [("Sub-cluster"',
    '            ("Leave-one-animal-out recomputations", "n_LOO_recomputations", "Number of animals left out in turn (each contributing animal once).")]\n    global SUBSTEP_SPEC; SUBSTEP_SPEC = spec\n    cols = [("Sub-cluster"',
    "layout", "the column spec of Fig. 4E is reused for Supplementary Fig. 19E")
# Fig. 3B and 3C/3D
rep('UMAP_CSV = f"{ROOT}/Analysis/2026-10-05_htr2c_subcluster_umap/data/PN_L6_Htr2c_subcluster_umap.csv"\nSUBLAB_CSV = f"{ROOT}/Analysis/2026-09-03_full_reaudit/K_pb_modules/data/PN_L6_Htr2c_subclusters_markers_modules.csv"\n'
    'UMAP_N_SUB = {"sc0": 1837, "sc1": 1136, "sc2": 349, "sc3": 160}   # Figure 3B legend\nUMAP_N_GT = {"WT": 1481, "mdx23": 1095, "mdx52": 906}               # mdx23 and mdx52 = nuclei of the cell-wise test (Fig. 4A)',
    'UMAP_CSV = DR.mirror("2026-10-05_htr2c_subcluster_umap/data/PN_L6_Htr2c_subcluster_umap.csv")\nSUBLAB_CSV = DR.mirror("2026-09-03_full_reaudit/K_pb_modules/data/PN_L6_Htr2c_subclusters_markers_modules.csv")\n'
    '_G5S = rt(f"{RES}/LA/G5_subcluster_steps.tsv"); _G5S = _G5S[_G5S.set == CWMOD].set_index("subcluster")\n'
    'UMAP_N_SUB = {k: int(_G5S.loc[k, ["n_nuclei_WT", "n_nuclei_mdx23", "n_nuclei_mdx52"]].sum()) for k in ["sc0", "sc1", "sc2", "sc3"]}   # stage 3 B1: from the sub-cluster table of the mirror\n'
    'UMAP_N_GT = {"WT": NWT, "mdx23": N23, "mdx52": N52}               # mdx23 and mdx52 = nuclei of the cell-wise test (Fig. 4A); WT of the vs-WT test',
    "input", "T01 UMAP and sub-cluster labels of the mirror; expected counts from the mirror's sub-cluster table and cell-wise tests")
rep('    assert len(d) == len(um) == len(lab) == 3482, (len(um), len(lab), len(d))', '    assert len(d) == len(um) == len(lab) == N_PN, (len(um), len(lab), len(d))', "count", "PN_L6_Htr2c nuclei of dr_manifest.json")
rep('set(d.cell) == set(umr.cell) == set(labr.cell) and len(d) == len(umr) == 3482)', 'set(d.cell) == set(umr.cell) == set(labr.cell) and len(d) == len(umr) == N_PN)', "count", "PN nuclei of the mirror")
rep('    check(S, "B", "nuclei per sub-cluster equal the legend (1,837 / 1,136 / 349 / 160)", nsub == UMAP_N_SUB, str(nsub))',
    '    check(S, "B", "nuclei per sub-cluster equal G5_subcluster_steps.tsv of the mirror", nsub == UMAP_N_SUB, str(nsub))', "check", "expected counts from the mirror")
rep('    check(S, "B", "nuclei per genotype 1,481 / 1,095 / 906 (mdx23 and mdx52 as in the cell-wise test)", ngt == UMAP_N_GT, str(ngt))',
    '    check(S, "B", "nuclei per genotype equal the cell-wise tests of the mirror (mdx23 and mdx52 vs each other, WT vs mdx23)", ngt == UMAP_N_GT, str(ngt))', "check", "expected counts from the mirror")
rep('            + [Raw(S, "C", "Fig4", 0, 6, mode="supp", newprefix="Fig. 3C"),\n               Raw(S, "D", "SuppFig7", 38, 43, mode="supp", newprefix="Fig. 3D")])',
    '            + [Raw(S, "C", "DR:Fig4", *bspan("DR:Fig4", 0), mode="supp", newprefix="Fig. 3C"),\n               Raw(S, "D", "DR:SuppFig7", *bspan("DR:SuppFig7", 0), mode="supp", newprefix="Fig. 3D")])',
    "layout", "Fig. 3C and 3D from the DR parts")
# STRING network of the signature (Supplementary Fig. 14C)
rep('    assert len(e) == 148 and len(mem) == 136\n    deg = pd.concat([e.gene_A, e.gene_B]).value_counts()\n    assert len(deg) == 75',
    '    assert len(mem) == NCW and set(mem.index) == set(canon136().gene)\n    deg = pd.concat([e.gene_A, e.gene_B]).value_counts()', "check", "signature of the mirror; edge and node counts read from the tables (67 and 119 in the main mirror)")
rep('    check(S, PL, "75 nodes with an edge, 148 edges", len(nodes) == 75 and len(e) == 148)',
    '    check(S, PL, "nodes with an edge equal the genes of the components with two or more genes; edges equal their sum", len(nodes) == int(comps.loc[comps["size"] > 1, "size"].sum()) and len(e) == int(comps.n_edges.sum()))',
    "check", "old counts replaced by a recount from the component table")
rep('the 75 genes of the 136-gene set with at least one STRING v12 interaction (combined score at least 0.4). Unit: genes. The 61 genes without an edge',
    'the " + f"{len(nodes)}" + " genes of the 136-gene set with at least one STRING v12 interaction (combined score at least 0.4). Unit: genes. The " + f"{NCW - len(nodes)}" + " genes without an edge', "count", "nodes of the mirror")
rep('" (continued). One row per STRING edge among the 136 genes (148 edges; grey lines). Unit: genes."', '" (continued). One row per STRING edge among the 136 genes (" + f"{len(e)}" + " edges; grey lines). Unit: genes."', "count", "edges of the mirror")
rep('    check(S, PL, "components: 5 with edges, 61 isolates; largest 66 genes and 142 edges",\n'
    '          (cp["size"] > 1).sum() == 5 and (cp["size"] == 1).sum() == 61 and int(cp["size"].iloc[0]) == 66 and int(cp.n_edges.iloc[0]) == 142)',
    '    check(S, PL, "components cover the signature once; isolates equal the genes without an edge", int(cp["size"].sum()) == NCW and int((cp["size"] == 1).sum()) == NCW - len(nodes))',
    "check", "old literal counts replaced by a recount")
rep('    nsu = rt(f"{RES}/LB2/null_summary.tsv"); nsu = nsu[(nsu.set == "S136")', '    nsu = rt(f"{RES}/LB2/null_summary.tsv"); nsu = nsu[(nsu.set == DS.label("S136"))', "count", "set name of the mirror (CW)")
rep('    nr = rt(f"{RES}/LB2/null_summary.tsv"); nr = nr[(nr.set == "S136")', '    nr = rt(f"{RES}/LB2/null_summary.tsv"); nr = nr[(nr.set == DS.label("S136"))', "count", "set name of the mirror (CW)")
rep('source="results/LB2/null_summary.tsv (S136, baseMean_20bins, main)"', 'source="results/LB2/null_summary.tsv (" + DS.label("S136") + ", baseMean_20bins, main)"', "count", "set name")
# Fig. 5
rep('    assert len(s) == 15 and len(a) == 15 and (s.universe == 7687).all() and (a.draws == 20000).all()', '    assert len(s) == 15 and len(a) == 15 and (s.universe == N_UNIV).all() and (a.draws == 20000).all()', "count", "expressed universe of the mirror")
rep('    check(S, "A", "Dp140-loss step: SynGO shift 0.18, p 0.0001", abs(float(n136.loc["SynGO", "matched_shift"]) - 0.180117) < 1e-5 and close(float(n136.loc["SynGO", "matched_p_one_sided"]), 2 / 20001, 1e-9))\n'
    '    check(S, "A", "Dp140-loss step: SFARI class mean minus rest 0.52, rank-sum p 2.8e-8",\n'
    '          abs(float(n136.loc["SFARI", "mean_stat_in"] - n136.loc["SFARI", "mean_stat_out"]) - 0.5174) < 1e-3 and abs(float(n136.loc["SFARI", "ranksum_p_two_sided"]) - 2.8086e-08) < 1e-11)',
    '    check(S, "A", "Dp140-loss step rows: matched p on the grid of the 20,000 draws ((k + 1) / 20,001)", all(abs(float(n136.loc[k_, "matched_p_one_sided"]) * 20001 - round(float(n136.loc[k_, "matched_p_one_sided"]) * 20001)) < 1e-6 for k_ in CLASSES))',
    "check", "old literal values (the 2026-09 text) replaced by a property of the matched p")
# Fig. 7
rep('    check(S, PL, "192 regulons, 50 at q<0.05 (22 lower and 28 higher in mdx52), 13 candidates all among the 50",\n'
    '          (len(t), int(sig.sum()), int(low.sum()), int(high.sum()), int(cand.sum()), int((cand & sig).sum())) == (192, 50, 22, 28, 13, 13),\n'
    '          str((len(t), int(sig.sum()), int(low.sum()), int(high.sum()), int(cand.sum()), int((cand & sig).sum()))))',
    '    _lim = pd.read_csv(DR.mirror("2026-04-27_results_inventory/F6_SCENIC/F6_limma_dp140_regulon_stats.csv"))\n'
    '    check(S, PL, "192 regulons; candidates equal the limma p<0.05 regulons of the mirror (F6_limma_dp140_regulon_stats.csv)",\n'
    '          len(t) == 192 and set(t.regulon[cand]) == set(_lim.regulon[_lim["P.Value"] < 0.05]), str((len(t), int(sig.sum()), int(low.sum()), int(high.sum()), int(cand.sum()), int((cand & sig).sum()))))\n'
    '    NSIG, NCAND = int(sig.sum()), int(cand.sum())',
    "check", "old counts (50, 22, 28, 13) replaced by the candidate definition checked against the limma table of the mirror (41 at q<0.05, 9 candidates)")
rep('"True for the 13 regulons at nominal p<0.05 in the comparison of animal means (black outline).")', 'f"True for the {NCAND} regulons at nominal p<0.05 in the comparison of animal means (black outline).")', "count", "candidates of the mirror")
rep('    assert len(ov) == 13 and ov.candidate13.all() and len(gn) == 30', '    assert ov.candidate13.all() and len(ov) == int(pd.read_csv(DR.mirror("2026-04-27_results_inventory/F6_SCENIC/F6_limma_dp140_regulon_stats.csv"))["P.Value"].lt(0.05).sum())', "check", "candidates of the mirror (9); links counted below")
rep('    assert tf_with == ["Zfp148", "Klf7", "Thra", "Hivep2", "Elk3", "Zfp142", "Fos", "Hdac2", "Gabpb1"] or len(tf_with) == 9, tf_with', '    print("Fig. 7C regulons with a target:", tf_with)', "check", "old regulon list dropped (6 regulons with a target in the mirror)")
rep('    check(S, "C", "26 distinct targets, 30 links, 9 TFs drawn", len(targets) == 26 and len(edges) == 30 and len(tf_with) == 9)',
    '    check(S, "C", "links equal the sum of overlap_136 of the regulons; targets are distinct link targets", len(edges) == int(ov.overlap_136.sum()) and len(targets) == len({g_ for _, g_ in edges}))', "check", "recount instead of old counts")
rep('("Target gene", L(lk.gene), "Target gene of the regulon that belongs to the 136-gene set (lower row); the transcription factor is removed from its own targets."),',
    '("Target gene", L(lk.gene), "Target gene of the regulon that belongs to the 136-gene set (lower row); the transcription factor is removed from its own targets."),', "text", "(anchor only)")
rep('            ("In the 50 pseudo-bulk genes", L(lk.in_PB50), "True when the target is one of the 50 genes called from the pseudo-bulk analysis."),',
    '            (f"In the {NPB} pseudo-bulk genes", L(lk.in_PB50), f"True when the target is one of the {NPB} genes called from the pseudo-bulk analysis."),', "count", "PB set of the mirror")
rep('           "In the 50 pseudo-bulk genes": glk.in_PB50.iloc[ix].tolist()}', '           f"In the {NPB} pseudo-bulk genes": glk.in_PB50.iloc[ix].tolist()}', "count", "PB set of the mirror")
rep('"Fig. 7C. One row per link between a candidate regulon and a target in the 136-gene set (30 links, 26 targets, 9 regulons; lines).',
    'f"Fig. 7C. One row per link between a candidate regulon and a target in the 136-gene set ({len(edges)} links, {len(targets)} targets, {len(tf_with)} regulons; lines).', "count", "links, targets and regulons of the mirror")
rep('    cols = [("Regulon transcription factor", tfs, "Candidate transcription factor (13 regulons)."),\n            ("Drawn in the panel", L(o.drawn), "True for the nine regulons with at least one target in the 136-gene set."),\n'
    '            ("Order in the panel (left to right)", [tf_idx.get(t) for t in tfs], "Position from left to right; the four regulons without a target are not drawn."),\n'
    '            ("Highlighted (red square)", [t == "Zfp148" for t in tfs], "True for Zfp148, drawn as a larger red square."),',
    '    cols = [("Regulon transcription factor", tfs, f"Candidate transcription factor ({len(tfs)} regulons)."),\n            ("Drawn in the panel", L(o.drawn), f"True for the {len(tf_with)} regulons with at least one target in the 136-gene set."),\n'
    '            ("Order in the panel (left to right)", [tf_idx.get(t) for t in tfs], f"Position from left to right; the {len(tfs) - len(tf_with)} regulons without a target are not drawn."),\n'
    '            ("Highlighted (red square)", [t == HL for t in tfs], f"True for {HL}, drawn as a larger red square (the R17 panel highlights Zfp148 when it is a candidate, otherwise Hivep2)."),',
    "text", "counts of the mirror and the regulon the R17 Fig. 7c highlights (Hivep2: Zfp148 is not a candidate in the main mirror)")
rep('    check(S, "C", "regulons without a target: Ascl1, Elk4, Trps1, Zkscan5", sorted(o.TF[~o.drawn]) == ["Ascl1", "Elk4", "Trps1", "Zkscan5"])\n'
    '    check(S, "C", "Zfp148: 13 links, all lower in mdx52", int(orr.loc["Zfp148", "overlap_136"]) == 13 and int(orr.loc["Zfp148", "overlap_down"]) == 13)',
    '    check(S, "C", "regulons without a target have overlap 0 in the table", all(int(orr.loc[t_, "overlap_136"]) == 0 for t_ in o.TF[~o.drawn]))\n'
    '    print("Fig. 7C regulons without a target:", sorted(o.TF[~o.drawn]), "| highlighted:", HL, "with", int(orr.loc[HL, "overlap_136"]) if HL in orr.index else None, "links")',
    "check", "old regulon names and Zfp148 counts replaced by table checks")
rep('hypergeometric test (Zfp148 highlighted).', 'hypergeometric test (" + HL + " highlighted).', "text", "highlighted regulon of the R17 panel")
rep('    items = regulon_cellwise_items(S, "A", "Fig. 7A") + [Raw(S, "B", "Fig7", 0, 22, mode="supp", newprefix="Fig. 7B")]',
    '    items = regulon_cellwise_items(S, "A", "Fig. 7A") + [Raw(S, "B", "DR:Fig7", *bspan("DR:Fig7", 0, 1), mode="supp", newprefix="Fig. 7B")]', "layout", "Fig. 7B from the DR part")
rep('    items.append(Raw(S, "D", "Fig7", 29, 41, mode="supp", newprefix="Fig. 7D"))', '    items.append(Raw(S, "D", "DR:Fig7", *bspan("DR:Fig7", 3, 5), mode="supp", newprefix="Fig. 7D"))', "layout", "Fig. 7D from the DR part")
rep('    return [Raw("Supplementary Fig. 21", "", "Fig7", 23, 27, mode="supp", newprefix="Supplementary Fig. 21")]', '    return [Raw("Supplementary Fig. 21", "", "DR:Fig7", *bspan("DR:Fig7", 2), mode="supp", newprefix="Supplementary Fig. 21")]', "layout", "Supplementary Fig. 21 from the DR part")
# Supplementary Fig. 10 to 14
rep('    items = [Raw(S, "A", "SuppFig10", 0, 9)]', '    items = [Raw(S, "A", "DR:SuppFig10", *bspan("DR:SuppFig10", 0))]', "layout", "Supplementary Fig. 10A from the DR part")
rep('    assert len(ct) == 19 and int(ct.loc[ct.cell_type == "PN_L6_Htr2c", "n_DE"].iloc[0]) == 136',
    '    assert int(ct.loc[ct.cell_type == "PN_L6_Htr2c", "n_DE"].iloc[0]) == NCW and set(ct.cell_type) <= set(DS.allowed_types())', "count", "18 cell types with a call in the mirror; PN_L6_Htr2c calls = the signature")
rep('(19 cell types with at least 20 nuclei in both genotypes)', '(" + f"{len(ct)}" + " cell types with at least 20 nuclei in both genotypes)', "count", "cell types of the mirror")
rep('("Value", [float(rho)], "Spearman rho over 19 cell types.")', '("Value", [float(rho)], f"Spearman rho over {len(ct)} cell types.")', "count", "cell types")
rep('exp={"Value": [float(rho2)], "Cell types": [19]}', 'exp={"Value": [float(rho2)], "Cell types": [len(ctr)]}', "count", "cell types")
rep('    assert in136.sum() == 136', '    assert in136.sum() == NCW', "count", "signature of the mirror")
rep('    check(S, "C", "mdx23 vs WT: 122 genes called (lower/higher recounted)", summ["mdx23"][1] + summ["mdx23"][2] == 122, str(summ["mdx23"]))\n'
    '    check(S, "C", "mdx52 vs WT: 270 genes called", summ["mdx52"][1] + summ["mdx52"][2] == 270, str(summ["mdx52"]))',
    '    check(S, "C", "vs-WT calls: lower + higher equals the calls of the panel definition", all(summ[m_][1] + summ[m_][2] == len(set(rd(f"{RES}/server/cw_full_{m_}_vs_WT.csv").pipe(lambda t_: t_.gene[cw_call(t_)]))) for m_ in ("mdx23", "mdx52")), str(summ))',
    "check", "old counts (122, 270) replaced by a recount")
rep('(f"{mut} against WT", "In the 136 (black edge)", 136)', '(f"{mut} against WT", "In the 136 (black edge)", NCW)', "count", "signature")
rep('    assert int(pbsig.sum()) == 40\n', '', "check", "old count of PB padj<0.05 signature genes dropped (counted in the block)")
rep('("Pseudo-bulk adjusted p value below 0.05 (black edge)", L(pbsig), "True for 40 genes."),', '("Pseudo-bulk adjusted p value below 0.05 (black edge)", L(pbsig), f"True for {int(pbsig.sum())} genes."),', "count", "edged genes")
rep('    st = [("Spearman rank correlation, all 136 genes", float(rho_), 136)', '    st = [("Spearman rank correlation, all 136 genes", float(rho_), NCW)', "count", "signature")
rep('("Genes with the same sign in both analyses", float(same), 136),\n          ("Pseudo-bulk adjusted p value below 0.05", float(pbsig.sum()), 136)]',
    '("Genes with the same sign in both analyses", float(same), NCW),\n          ("Pseudo-bulk adjusted p value below 0.05", float(pbsig.sum()), NCW)]', "count", "signature")
rep('    check(S, "D", "Down 113 / Up 23 within the 136", int(dn.sum()) == 113 and int((~dn).sum()) == 23)', '    check(S, "D", "Down / Up within the signature equal signature_summary.json", int(dn.sum()) == ND and int((~dn).sum()) == NU)', "check", "counts of the mirror")
rep('    check(S, "E", "set sizes 270 / 122 / 136 and the direct set equals the canonical 136", (len(a), len(b), len(c)) == (270, 122, 136) and c == set(canon.index))',
    '    check(S, "E", "the direct set equals the signature of the mirror", len(c) == NCW and c == set(canon.index))', "check", "old sizes (270, 122) dropped; the direct set is checked against the signature")
rep('exp={"Genes called": [270, 122, 136],', 'exp={"Genes called": [len(sets[k_]) for k_ in sets],', "check", "sizes recounted from the three tables")
rep('(mdx23 vs WT (122) and mdx23 against mdx52 (136)', '(mdx23 vs WT (122) and mdx23 against mdx52 (136)', "text", "(anchor only; never present)", 0)
rep('genes called in PN_L6_Htr2c in mdx52 against WT (270), mdx23 against WT (122) and mdx23 against mdx52 (136).',
    'genes called in PN_L6_Htr2c in mdx52 against WT (" + f"{len(a)}" + "), mdx23 against WT (" + f"{len(b)}" + ") and mdx23 against mdx52 (" + f"{len(c)}" + ").', "count", "set sizes of the mirror")
rep('    assert len(s) == 8 and (nn == 136).all()', '    assert len(s) == 8 and (nn == NCW).all()', "count", "signature")
rep('    check(S, "F", "genes kept in all 8 runs = 33", kept8 == 33, str(kept8))', '    check(S, "F", "genes kept in all 8 runs recomputed from the long table (value written in the block below)", kept8 == int((l.groupby("gene").kept.sum() == 8).sum()), str(kept8))', "check", "old count 33 dropped")
rep('("Value", [kept8, 8, 136], "Value.")', '("Value", [kept8, 8, NCW], "Value.")', "count", "signature")
rep('    items = [Raw(S, None, "SuppFig11", 0, 13)]', '    items = [Raw(S, None, "DR:SuppFig11", *bspan("DR:SuppFig11", 0, 2))]', "layout", "Supplementary Fig. 11A-C from the DR part")
rep('    assert len(mm) == 136 and (mm["ident.1"] == "mdx23").all()', '    assert len(mm) == NCW and (mm["ident.1"] == "mdx23").all()', "count", "signature")
rep('    check(S, "D", "q<0.05: 95 lower and 22 higher in mdx52, 117 in total", (n_d, n_u) == (95, 22))\n    check(S, "D", "one gene not converged, Herc1", int(nc.sum()) == 1 and list(mm.gene[nc]) == ["Herc1"])',
    '    check(S, "D", "q<0.05 counts recounted from the source table", (n_d, n_u) == (int(((mm.nebula_q_BH136 < 0.05) & (mm.canon_dir == "DP140_loss_Down")).sum()), int(((mm.nebula_q_BH136 < 0.05) & (mm.canon_dir == "DP140_loss_Up")).sum())))\n'
    '    print("S11D: q<0.05", n_d, n_u, "| not converged:", list(mm.gene[nc]))',
    "check", "old counts and the Herc1 name replaced (86/18 and no non-converged gene in the main mirror)")
rep('"True for 117 genes (filled markers)."', 'f"True for {int(sig.sum())} genes (filled markers)."', "count", "count of the mirror")
rep('    st = [("Genes with q below 0.05, lower in mdx52", n_d, 113), ("Genes with q below 0.05, higher in mdx52", n_u, 23), ("Genes with q below 0.05, total", n_d + n_u, 136),\n'
    '          ("Genes with q of at least 0.05", int((~sig).sum()), 136), ("Genes that did not converge", int(nc.sum()), 136),\n'
    '          ("Genes with the same sign in the cell-wise and the mixed-model estimate", same, 136)]',
    '    st = [("Genes with q below 0.05, lower in mdx52", n_d, ND), ("Genes with q below 0.05, higher in mdx52", n_u, NU), ("Genes with q below 0.05, total", n_d + n_u, NCW),\n'
    '          ("Genes with q of at least 0.05", int((~sig).sum()), NCW), ("Genes that did not converge", int(nc.sum()), NCW),\n'
    '          ("Genes with the same sign in the cell-wise and the mixed-model estimate", same, NCW)]', "count", "signature counts")
rep('("Value", [rho], "Correlation coefficient."), ("Genes", [136], "Genes.")]', '("Value", [rho], "Correlation coefficient."), ("Genes", [NCW], "Genes.")]', "count", "signature")
rep('SET_LABEL = {"CW_Down113": "Down-113", "CW_Up23": "Up-23", "PB_Down31": "Animal-level Down-31"}',
    'SET_LABEL = {"CW_Down113": "Down-113", "CW_Up23": "Up-23", "PB_Down31": "Animal-level Down-31"}\nSET_LABEL.update({DS.mod(k): drlabel(v) for k, v in list(SET_LABEL.items())})', "count", "module names and labels of the mirror")
rep('    drawn_sets = ["CW_Down113", "CW_Up23", "PB_Down31"]; drawn_cov = ["log_nCount", "percent.mt", "IEG"]', '    drawn_sets = [CWMOD, CWUPMOD, PBMOD]; drawn_cov = ["log_nCount", "percent.mt", "IEG"]', "count", "module names")
rep('    check(S, "A", "n = 3,482 nuclei in the drawn cells", (t.n_cells[drawn] == 3482).all())', '    check(S, "A", "n = the PN_L6_Htr2c nuclei of dr_manifest.json in the drawn cells", (t.n_cells[drawn] == N_PN).all())', "count", "PN nuclei")
rep('    dr = (m.set == "CW_Down113") & m.level.isin(["cell", "animal"]) & m.model.isin(MOD)', '    dr = (m.set == CWMOD) & m.level.isin(["cell", "animal"]) & m.model.isin(MOD)', "count", "module name")
rep('    dr2 = [(a == "CW_Down113" and b in ("cell", "animal") and c in MOD) for a, b, c in zip(mr.set, mr.level, mr.model)]', '    dr2 = [(a == CWMOD and b in ("cell", "animal") and c in MOD) for a, b, c in zip(mr.set, mr.level, mr.model)]', "count", "module name")
rep('    dr = ((ov["query"] == "all136") & (ov.membership_key == "HGNC_ID")).values', '    QALL = DS.label("all136")\n    dr = ((ov["query"] == QALL) & (ov.membership_key == "HGNC_ID")).values', "count", "query name of the mirror (all)")
rep('    check(S, "A", "drawn row: N 7,687, K 51, n 136, 2 hits, expected 0.90", (int(r.N), int(r.K), int(r.n), int(r.hits)) == (7687, 51, 136, 2) and close(float(r.expected), 0.9023025887862626, 1e-9))',
    '    check(S, "A", "drawn row: N = the expressed universe, n = the signature of the mirror", (int(r.N), int(r.n)) == (N_UNIV, NCW))', "check", "old literal values replaced (K and hits read from the table)")
rep('"True for the row shown in the panel (all 136 genes, HGNC key).")', '"True for the row shown in the panel (all 136 genes, HGNC key).")', "text", "(anchor only)")
rep('"Drawn": [(a == "all136" and b == "HGNC_ID") for a, b in zip(ovr["query"], ovr.membership_key)]}', '"Drawn": [(a == QALL and b == "HGNC_ID") for a, b in zip(ovr["query"], ovr.membership_key)]}', "count", "query name")
rep('    check(S, "A", "genes named in the panel: Rsrp1 (higher) and Tenm4 (lower)", sorted(gn.gene[gn["query"] == "all136"]) == ["Rsrp1", "Tenm4"])',
    '    check(S, "A", "genes of the drawn row equal its hit list", sorted(gn.gene[gn["query"] == QALL]) == sorted(str(r.hit_genes).split(";")) if int(r.hits) else True, sorted(gn.gene[gn["query"] == QALL]))',
    "check", "old names (Rsrp1, Tenm4) replaced by the hit list of the drawn row (Tenm4 only in the main mirror)")
rep('"Supplementary Fig. 13A (continued). One row per gene in the overlaps (the two genes named in the panel appear under all136). Unit: genes."',
    '"Supplementary Fig. 13A (continued). One row per gene in the overlaps (the genes named in the panel appear under the query " + QALL + " of the first column). Unit: genes."', "text", "query name of the mirror")
rep('    d = rt(f"{RES}/LA/G6_velmeshev_donor_means.tsv"); d = d[d.set == "CW_Down113"].copy()\n    tt = rt(f"{RES}/LA/G6_velmeshev_donor_tests.tsv").set_index("set").loc["CW_Down113"]\n    dr_ = rt(f"{RES}/LA/G6_velmeshev_donor_means.tsv"); dr_ = dr_[dr_.set == "CW_Down113"]',
    '    d = rt(f"{RES}/LA/G6_velmeshev_donor_means.tsv"); d = d[d.set == CWMOD].copy()\n    tt = rt(f"{RES}/LA/G6_velmeshev_donor_tests.tsv").set_index("set").loc[CWMOD]\n    dr_ = rt(f"{RES}/LA/G6_velmeshev_donor_means.tsv"); dr_ = dr_[dr_.set == CWMOD]', "count", "module name (D3: the new set scored on the Velmeshev data)")
rep('    ttr = rt(f"{RES}/LA/G6_velmeshev_donor_tests.tsv").set_index("set").loc["CW_Down113"]', '    ttr = rt(f"{RES}/LA/G6_velmeshev_donor_tests.tsv").set_index("set").loc[CWMOD]', "count", "module name")
rep('    m = rt(f"{RES}/LB1/g9_membership_136.tsv"); mr = rt(f"{RES}/LB1/g9_membership_136.tsv")\n    cnt = rt(f"{RES}/LB1/g9_counts.tsv")\n    assert len(m) == 136',
    '    m = rt(f"{RES}/LB1/g9_membership_136.tsv"); mr = rt(f"{RES}/LB1/g9_membership_136.tsv")\n    cnt = rt(f"{RES}/LB1/g9_counts.tsv")\n    assert len(m) == NCW', "count", "signature")
rep('    check(S, PL, "81 genes annotated in at least one of the four resources", int((nres > 0).sum()) == 81)', '    check(S, PL, "genes annotated in at least one resource equal any_of_four of the table", int((nres > 0).sum()) == int(m.any_of_four.astype(str).str.lower().eq("true").sum()))', "check", "old count 81 replaced")
rep('    check(S, PL, "all-four genes: 8", int((nres == 4).sum()) == 8)', '    check(S, PL, "all-four genes equal all_four of the table", int((nres == 4).sum()) == int(m.all_four.astype(str).str.lower().eq("true").sum()))', "check", "old count 8 replaced")
rep('    check(S, PL, "combination counts add up to 81 genes", sum(tot.values()) == 81)', '    check(S, PL, "combination counts add up to the annotated genes", sum(tot.values()) == int((mr[RES4].sum(axis=1) > 0).sum()))', "check", "old count 81 replaced")
rep('(bars of the intersection plot; genes annotated in at least one resource: 81 of 136)', '(bars of the intersection plot; genes annotated in at least one resource: " + f"{sum(tot.values())} of {NCW}" + ")', "count", "counts of the mirror")
rep('    q = cnt[cnt.iloc[:, 0].astype(str).eq("all136")] if "all136" in cnt.iloc[:, 0].astype(str).values else None',
    '    _q0 = DS.label("all136")\n    q = cnt[cnt.iloc[:, 0].astype(str).eq(_q0)] if _q0 in cnt.iloc[:, 0].astype(str).values else None', "count", "query name of the mirror")
rep('    check(S, PL, "resource totals SFARI 30, SynGO 59, GenCC 31, G2P DD 31", (tot_res["SFARI"], tot_res["SynGO"], tot_res["GENCC"], tot_res["G2P_DD"]) == (30, 59, 31, 31), str(tot_res))',
    '    print("Fig. 5B resource totals:", tot_res)', "check", "old totals dropped (checked against g9_counts.tsv above)")
rep('    check(S, PL, "all-four genes are Camk2a, Gabbr2, Gabrb3, Gria1, Grin2b, Kcnd3, Kcnq2, Mrtfb", allfour == sorted(["Camk2a", "Gria1", "Grin2b", "Kcnd3", "Kcnq2", "Mrtfb", "Gabrb3", "Gabbr2"]))',
    '    check(S, PL, "all-four genes equal all_four of the table", allfour == sorted(mk.index[mk.all_four.astype(str).str.lower().eq("true")]))', "check", "old gene list replaced")
rep('    items = [Raw(S, None, "SuppFig14", 0, 18)]', '    items = [Raw(S, None, "DR:SuppFig14", *bspan("DR:SuppFig14", 0, 1))]', "layout", "Supplementary Fig. 14A-B from the DR part")
# S8C
rep('    assert len(s) == 352 and s.Down_MGIstrict.notna().all()', '    assert len(s) == 352 and s.Down_MGIstrict.notna().all()', "text", "(unchanged: BrainSpan samples)")
# S15
rep('    import f2_inputs as F2', '    import f2_inputs_dr as F2   # stage 3 B1: mirror version (scripts/source_data/f2_inputs_dr.py)', "input", "GWAS inputs of the mirror (T02, T03, M13)")
rep('        check(S, L_, "20 cell types, 79,314 nuclei scored, 10,000 control sets", (len(g), int(g.n_cell.sum()), set(g.n_ctrl.astype(int))) == (20, 79314, {10000}))',
    '        _t02 = json.load(open(F2.T02_SUMMARY))\n'
    '        check(S, L_, "20 cell types (the allowed types of T02), 10,000 control sets", (len(g), set(g.n_ctrl.astype(int))) == (len(_t02["allowed_types"]), {int(_t02["n_ctrl"])}) and set(g.index) == set(_t02["allowed_types"]), (len(g), int(g.n_cell.sum())))',
    "check", "old nuclei count (79,314) replaced by the T02 summary of the mirror")
rep('        cc = cmp_ct[(cmp_ct.trait == t) & (cmp_ct.MHC == "without")].set_index("cell_type") if d["label"] != "SCZEUR" else cmp_ct.iloc[0:0]',
    '        cc = cmp_ct[(cmp_ct.trait == t) & (cmp_ct.MHC == "without")].set_index("cell_type") if d["label"] != "SCZEUR" else cmp_ct.iloc[0:0]', "text", "(unchanged)")
rep('    NICE = [("DP140_loss_136", "136 genes"), ("DP140_Down_113", "Down-113"), ("DP140_Up_23", "Up-23")]',
    '    NICE = [(F2.MK("DP140_loss_136"), f"{NCW} genes"), (F2.MK("DP140_Down_113"), f"Down-{ND}"), (F2.MK("DP140_Up_23"), f"Up-{NU}")]', "count", "MAGMA variable names of T03 (DP140_loss, DP140_Down, DP140_Up) and labels of the mirror")
rep('        check(S, "D", f"{t}: genes mapped 134, 111 and 23", [int(m.loc[k, "NGENES"]) for k, _ in NICE] == [134, 111, 23])',
    '        check(S, "D", f"{t}: genes mapped equal T03_summary.json of the mirror", [int(m.loc[k, "NGENES"]) for k, _ in NICE] == F2.ngenes(t), [int(m.loc[k, "NGENES"]) for k, _ in NICE])', "check", "old counts replaced by the T03 summary")
rep('(("DP140_loss_136", "magma_136_p"), ("DP140_Down_113", "magma_Down113_p"), ("DP140_Up_23", "magma_Up23_p"))))',
    '((F2.MK("DP140_loss_136"), F2.CMP_COL["magma_136_p"]), (F2.MK("DP140_Down_113"), F2.CMP_COL["magma_Down113_p"]), (F2.MK("DP140_Up_23"), F2.CMP_COL["magma_Up23_p"]))))', "count", "column names of the mirror's compare_summary.tsv")
rep('        obs = float(F2.read_gsa(d["magma_set"])[1].loc["DP140_loss_136", "P"]); pobs = _gsa_plain(d["magma_set"])[0]["DP140_loss_136"]["P"]',
    '        obs = float(F2.read_gsa(d["magma_set"])[1].loc[F2.MK("DP140_loss_136"), "P"]); pobs = _gsa_plain(d["magma_set"])[0][F2.MK("DP140_loss_136")]["P"]', "count", "MAGMA variable name")
rep('        check(S, "E", f"{t}: 1,000 random sets R136_0001 to R136_1000", list(rnd.index) == [f"R136_{i:04d}" for i in range(1, 1001)])',
    '        check(S, "E", f"{t}: 1,000 random sets in order", len(rnd) == 1000 and list(rnd.index) == sorted(rnd.index)); print(f"S15E {t}: random set ids {rnd.index[0]} .. {rnd.index[-1]}")', "check", "random-set ids of T03 (named by the set size of the mirror)")
rep('        bg = float(F2.read_gsa(d["bg_expressed"])[1].loc["DP140_loss_136", "P"]); cd = float(F2.read_gsa(d["cond_expressed"])[1].loc["DP140_loss_136", "P"])',
    '        bg = float(F2.read_gsa(d["bg_expressed"])[1].loc[F2.MK("DP140_loss_136"), "P"]); cd = float(F2.read_gsa(d["cond_expressed"])[1].loc[F2.MK("DP140_loss_136"), "P"])', "count", "MAGMA variable name")
rep('        ebg = _gsa_plain(d["bg_expressed"])[0]["DP140_loss_136"]["P"]; ecd = _gsa_plain(d["cond_expressed"])[0]["DP140_loss_136"]["P"]',
    '        ebg = _gsa_plain(d["bg_expressed"])[0][F2.MK("DP140_loss_136")]["P"]; ecd = _gsa_plain(d["cond_expressed"])[0][F2.MK("DP140_loss_136")]["P"]', "count", "MAGMA variable name")
rep('        summ.append((LAB[t], 134, obs,', '        summ.append((LAB[t], F2.ngenes(t)[0], obs,', "count", "genes of the set mapped in T03 (123 in the main mirror)")
rep('        esumm.append((LAB[t], 134, pobs,', '        esumm.append((LAB[t], int(_gsa_plain(d["magma_set"])[0][F2.MK("DP140_loss_136")]["NGENES"]), pobs,', "count", "genes mapped, read from the gsa file")
rep('            e = ep[(ep.trait == t) & (ep.set == "DP140_loss_136")].iloc[0]', '            e = ep[(ep.trait == t) & (ep.set == F2.EMP_SET)].iloc[0]', "count", "set name in empirical_p.tsv of the mirror")
rep('                  (int(e.k_random_le_obs), float(e.p_empirical), float(e.p_bg_expressed), float(e.p_cond_expressed), float(e.random_median_p)),',
    '                  (int(e.k_random_le_obs), float(f"{float(e.p_empirical):.4g}"), float(f"{float(e.p_bg_expressed):.4g}"), float(f"{float(e.p_cond_expressed):.4g}"), float(f"{float(e.random_median_p):.4g}")),', "check", "M13 writes unrounded values; both sides at 4 significant digits")
rep('        m1, m2, uu, ptxt = F2.class_line(d["class_test"], d["group"])', '        m1, m2, uu, ptxt = F2.class_line(d["class_test"], d["group_t02"])', "input", "class test of T02 (fetched, sha256 checked; the block name is the T02 group file)")
# accounting, change text, report
rep('# v3 Fig. 3 has no panel a block (schematic); v3 blocks that are neither copied nor replaced are errors',
    '# stage 3 B1: v3 blocks rebuilt from the mirror in the DR parts (build_parts_dr.py) or as new blocks (S19E)\n'
    'REPLACED_DR = {(p_, b_["start"]) for p_ in ("Fig3", "Fig5", "Fig6", "Fig7", "SuppFig9", "SuppFig11", "SuppFig14", "SuppFig16", "SuppFig18") for b_ in v3_blocks(p_)} | {("Fig4", 0), ("Fig4", 20), ("Fig4", 31), ("SuppFig7", 38), ("SuppFig10", 0)}\n'
    'REPLACED = REPLACED | REPLACED_DR\n'
    'DR_PARTS = [f"DR:{p_}" for p_ in DRMAN["parts"]]\n'
    '# v3 Fig. 3 has no panel a block (schematic); v3 blocks that are neither copied nor replaced are errors', "layout", "accounting of the v3 blocks rebuilt from the mirror")
rep('V3_SHEET_OF = {p: (f"Fig. {p[3:]}" if p.startswith("Fig") else f"Supplementary Fig. {p[7:]}") for p in V3_PARTS}',
    'V3_SHEET_OF = {p: sheet_of(p) for p in V3_PARTS + [f"DR:{q}" for q in DRMAN["parts"]]}', "layout", "DR parts in the sheet map")
rep('    for part in V3_PARTS:\n        for b in v3_blocks(part):\n            key = (part, b["start"])\n            ok = (key in copied) != (key in REPLACED)\n            check("workbook", "accounting", f"v3 block {part}:{b[\'start\']} is either copied or replaced", ok, b["title"][:60])',
    '    for part in V3_PARTS:\n        for b in v3_blocks(part):\n            key = (part, b["start"])\n            ok = (key in copied) != (key in REPLACED)\n            check("workbook", "accounting", f"v3 block {part}:{b[\'start\']} is either copied or replaced", ok, b["title"][:60])\n'
    '    for part in DR_PARTS:\n        for b in v3_blocks(part):\n            check("workbook", "accounting", f"DR block {part}:{b[\'start\']} is copied exactly once", (part, b["start"]) in copied, b["title"][:60])',
    "layout", "every block of the DR parts is copied")
rep('def v3_defs():\n    m = json.load(open(MAN_V3))\n    d = {}\n    for sh in m["sheets"]:',
    'def v3_defs():\n    m = json.load(open(MAN_V3))\n    d = {}\n    for sh in DRMAN["sheets"]:   # stage 3 B1: definitions of the DR parts under "DR:<sheet>"\n'
    '        for pn in sh["panels"]:\n            for c in pn["columns"]:\n                d[("DR:" + sh["sheet"], pn["label"].lower(), c["name"])] = c["definition"]\n                d.setdefault(("DR:" + sh["sheet"], None, c["name"]), c["definition"])\n'
    '    for sh in m["sheets"]:', "layout", "column definitions of the DR parts")
rep('                if it.status == "unchanged":\n                    txt = "unchanged (values identical to v3)"',
    '                if it.status == "rebuilt":\n                    txt = f"rebuilt from the {DR.VARIANT} mirror (DR part {it.part[3:]}, block {old or \'single\'}; code of the v3 builder)"\n'
    '                elif it.status == "unchanged":\n                    txt = "unchanged (values identical to v3)"', "report", "change text of the DR blocks")
rep('    L_.append("# Source Data, trial version 4: build report\\n")', '    L_.append(f"# Source Data, trial version 4: build report (stage 3 B1, {DR.VARIANT} mirror of the doublet rerun)\\n")\n'
    '    L_.append(f"Built by the copy `Analysis/2026-10-20_doublet_reanalysis/rerun/scripts/source_data/build_source_data_v4.py --mirror {DR.VARIANT}` (edits in SD_EDITS.tsv). Mouse blocks read the mirror; the v3 mouse blocks are rebuilt from the mirror in the DR parts (candidate/source_data_v4/parts_DR/, build_parts_dr.py). Counts: cell-wise {NCW} ({ND}/{NU}), pseudo-bulk {NPB} ({NPBD}/{NPBU}), PN_L6_Htr2c {N_PN:,} nuclei, universe {N_UNIV:,}. Old counts left in the text of the workbook: {SCAN_LEFT}.\\n")',
    "report", "the report names the mirror, the copy and the DR parts")
rep('    write_book(OUT)\n    readback(SHEETS)', '    write_book(OUT)\n    global SCAN_LEFT\n    SCAN_LEFT = scan_old_counts(OUT)\n    readback(SHEETS)', "check", "scan of the written workbook for old counts")
rep('def build_all():', 'SCAN_LEFT = None\n\n\ndef scan_old_counts(path):\n'
    '    """Stage 3 B1: text cells of the new blocks and the Contents that still carry an old count (113, 23-gene, 136, 1,095, 906, 1,481, 3,482, 7,687, Down-31, 50 genes).\n'
    '    Cells copied from the human v3 parts are not scanned; DR parts are."""\n'
    '    pat = re.compile(r"Down-113|Up-23\\b|\\b136\\b|\\b113\\b|\\b1,095\\b|\\b906\\b|\\b1,481\\b|\\b3,482\\b|\\b7,687\\b|Down-31\\b|\\b50 (pseudo-bulk )?genes\\b|\\b83,364\\b")\n'
    '    wb = openpyxl.load_workbook(path, read_only=True); left = []\n'
    '    for name, items in SHEETS:\n'
    '        ws = wb[name]; rows = list(ws.iter_rows(values_only=True))\n'
    '        for it in items:\n'
    '            if it.kind == "raw" and not it.part.startswith("DR:"):\n'
    '                continue\n'
    '            for r_, row in enumerate(rows):\n'
    '                for j in range(it.col0, it.col0 + it.width):\n'
    '                    v = row[j] if j < len(row) else None\n'
    '                    if isinstance(v, str) and pat.search(v) and not re.fullmatch(r"R\\d+_\\d+", v):\n'
    '                        left.append(f"{name} r{r_ + 1}c{j + 1}: {v[:90]}")\n'
    '    wb.close()\n'
    '    for x in left[:40]:\n'
    '        print("OLD COUNT LEFT", x)\n'
    '    check("workbook", "old counts", "no old count in the text of new and DR blocks", not left, f"{len(left)} cells")\n'
    '    return len(left)\n\n\ndef build_all():', "check", "scan of the written workbook for old counts")
rep('    r = subprocess.run([sys.executable, __file__, "--write-only", alt], capture_output=True, text=True)',
    '    r = subprocess.run([sys.executable, __file__, "--write-only", alt], capture_output=True, text=True, env=dict(os.environ, DR_VARIANT=DR.VARIANT))', "input", "the determinism child reads the same mirror")

rep('    t = rt(f"{RES}/LA/G3b_cell_correlations.tsv")\n    tr = rt(f"{RES}/LA/G3b_cell_correlations.tsv")\n    assert len(t) == 24',
    '    t = rt(f"{RES}/LA/G3b_cell_correlations.tsv"); t = t[~t.set.str.endswith("_old")].reset_index(drop=True)\n    tr = rt(f"{RES}/LA/G3b_cell_correlations.tsv"); tr = tr[~tr.set.str.endswith("_old")].reset_index(drop=True)\n    assert len(t) == 24',
    "check", "the mirror table also holds the frozen old sets (suffix _old, RERUN_PLAN 5-3 M02); the panel draws the new sets, so the block keeps the 24 rows of the new sets")
rep('    m = rt(f"{RES}/LA/G3b_covariate_models.tsv"); mr = rt(f"{RES}/LA/G3b_covariate_models.tsv")\n    assert len(m) == 15',
    '    m = rt(f"{RES}/LA/G3b_covariate_models.tsv"); m = m[~m.set.str.endswith("_old")].reset_index(drop=True); mr = rt(f"{RES}/LA/G3b_covariate_models.tsv"); mr = mr[~mr.set.str.endswith("_old")].reset_index(drop=True)\n    assert len(m) == 15',
    "check", "new sets only (the frozen _old rows are not drawn)")



def _line(prefix):
    ls = [l for l in open(SRC).read().splitlines(keepends=True) if l.startswith(prefix)]
    assert len(ls) == 1, prefix
    return ls[0]


rep(_line('    L_.append("- Unchanged sheets (Fig. 1, 2, 6'),
    '    L_.append("- Unchanged sheets (Fig. 1, 2 and Supplementary Fig. 1 to 6, panels A and B of Supplementary Fig. 8, and panels A to C of Supplementary Fig. 7; all human data) are copies of the v3 parts. Data cells are identical (compared cell by cell, type and value). Only heading rows (titles) change: panel letters are upper case, and PB is written as pseudo-bulk.")\n'
    '    L_.append(f"- Stage 3 B1 ({DR.VARIANT} mirror): every mouse block that v4 copied from a v3 part (Fig. 3C, 3D, Fig. 6, Fig. 7B, 7D, Supplementary Fig. 9, 10A, 11A-C, 14A-B, 16, 18, 19A-D, 20A-C, 21) is copied from a DR part instead: candidate/source_data_v4/parts_DR/, written by rerun/scripts/source_data/build_parts_dr.py with the code of the v3 builders from the inputs of the redrawn R17 panels (report parts_DR/report_parts_DR.md). Supplementary Fig. 19E is built like Fig. 4E from G5_subcluster_steps.tsv (set {PBMOD}), as the R17 panel. Text that carried an old count is rewritten with the counts of the mirror (drlabel), and the written workbook is scanned for old counts.")\n',
    "report", "notes of the report: the human sheets only are unchanged; the DR parts")
rep(_line('    L_.append("- The v3 blocks of Fig. 3B to 3E, Fig. 4C'), '', "report", "note superseded by the DR-parts note (the mouse v3 blocks are rebuilt)")
rep(_line('    L_.append("- Supplementary Fig. 22 (build key, R6 2026-10-13) is new'),
    '    L_.append("- Supplementary Fig. 22 (build key, R6 2026-10-13): per panel, the mouse types drawn as points, the class-level pairs of the primary Spearman test, and the two correlation rows printed in the panel (results of 2026-10-13_dp140_gradient_vs_decline in the mirror). Fig. 5A puts the class mean minus rest and the two-sided rank-sum p first (left panel) and the detection-matched shift second (right panel); Supplementary Fig. 20A keeps the DR block (it holds both) and adds a block with the p labels of the redrawn panel.")\n',
    "report", "counts of S22 are those of the mirror (14 types, 11 classes in main)")
rep(_line('    L_.append("- The TF-to-target table of Fig. 7B has 30 rows.'),
    '    L_.append("- The regulon-to-target links of Fig. 7C exclude self-targets of the transcription factors; the per-regulon counts are checked against the link rows. The highlighted regulon is the one the R17 panel highlights (" + HL + ").")\n',
    "report", "the old link counts (30, 31) do not apply to the mirror")
rep('is rebuilt from the inputs of the panel script (Analysis/2026-10-05_scdrs_scz_bd/f2_sources.json through v4/f2_inputs.py)',
    'is rebuilt from the inputs of the panel script (f2_sources.json joined to the mirror through rerun/scripts/source_data/f2_inputs_dr.py; class tests of T02)', "report", "S15 inputs of the mirror")

# ---------------------------------------------------------------- apply


def make():
    s = open(SRC).read()
    tree = ast.parse(s)
    line = tree.body[0].end_lineno if isinstance(tree.body[0], ast.Expr) else 0
    lines = s.splitlines(keepends=True)
    s = "".join(lines[:line]) + PREAMBLE + "".join(lines[line:])
    src_lines = open(SRC).read()
    rows = []
    for old, new, n, kind, why in R:
        c = s.count(old)
        if c != n:
            raise SystemExit(f"[make_copy] expected {n} match(es), found {c}: {old[:160]!r}")
        if n == 0 or old == new:
            continue
        i = src_lines.find(old)
        ln = src_lines[:i].count("\n") + 1 if i >= 0 else ""
        s = s.replace(old, new)
        rows.append((os.path.relpath(DST, ROOT), ln, n, kind, old, new, why))
    open(DST, "w").write(s)
    with open(LOG, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["script", "line_in_source", "matches", "kind", "before", "after", "reason"])
        w.writerows(rows)
    print(f"[make_copy] {os.path.relpath(SRC, ROOT)} -> {os.path.relpath(DST, ROOT)}: {len(rows)} replacements logged to {os.path.relpath(LOG, ROOT)}")


if __name__ == "__main__":
    make()
