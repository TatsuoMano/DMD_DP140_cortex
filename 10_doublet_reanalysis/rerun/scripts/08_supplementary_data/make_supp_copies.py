#!/usr/bin/env python3
"""Stage 3, B1 (RERUN_PLAN.md 5-4 and 6 N6; 2026-10-22): make the copies of the Supplementary Data builder and of the one
analysis script it needs that the rerun had not retargeted.

The originals (Manuscript/Reviews/nc_rebuild_2026-09-28/v4/build_supp_data_v4.py, sd4_*.py, f2_inputs.py, and
Analysis/2026-10-15_mouse_substrain_check/analysis_snp_origin.py) are never written. Each recipe names the original and the
exact replacements (each must match the stated number of times); every replacement is logged with its reason in
SUPP_EDITS.tsv, which this script resets first. The parts that had to be rewritten rather than patched are new files of this
folder (sd4_dr_*.py) and are not listed here.

usage: python3 make_supp_copies.py [name ...]     (no name: every recipe)
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import _supp_patch as P

R = (os.environ["DMD_ROOT"])
V4 = f"{R}/Manuscript/Reviews/nc_rebuild_2026-09-28/v4"
SUB = f"{R}/Analysis/2026-10-15_mouse_substrain_check"
SCRIPTS = os.path.dirname(HERE)

RECIPES = {}   # name -> (source, replacements, destination, preamble kind)


def _between(path, start, end):
    s = open(path).read()
    i = s.index(start); j = s.index(end, i)
    return s[i:j]


# ------------------------------------------------------------------------------------------------------------------
# analysis script: C57BL/6N-only alleles per animal and strain match of the runs (sd4_dr_3 background sheets)
# ------------------------------------------------------------------------------------------------------------------
_P3 = _between(f"{SUB}/analysis_snp_origin.py", "# 3. around Dmd", "# 4. coverage")
RECIPES["analysis_snp_origin.py"] = (f"{SUB}/analysis_snp_origin.py", [
    ('H = os.path.dirname(os.path.abspath(__file__)); R = f"{H}/results"',
     'R = DR.mirror("2026-10-15_mouse_substrain_check/results")   # allele counts and runs of the mirror (L14, M14); outputs under the snp_ prefix of the mirror',
     1, "inputs and outputs in the mirror (the original read and wrote next to the script)"),
    ('s = pd.read_csv(f"{R}/sites_B10_6NJ.tsv"', 's = pd.read_csv(DR.orig("2026-10-15_mouse_substrain_check/results/sites_B10_6NJ.tsv")',
     1, "the MGP site list does not depend on the mouse data (not under a table prefix): read from the original folder"),
    (_P3, "# 3. around Dmd: not run in this copy (snp_chrX_Dmd_region.tsv is used by no Supplementary Data sheet; it needs one remote MGP query per site)\n",
     1, "part 3 left out: its output is not read by the Supplementary Data build"),
], f"{SCRIPTS}/04_mouse_processing/mouse_genetic_background/analysis_snp_origin.py", "analysis")


# ------------------------------------------------------------------------------------------------------------------
# builder parts
# ------------------------------------------------------------------------------------------------------------------
RECIPES["sd4_common.py"] = (f"{V4}/sd4_common.py", [
    ('A = f"{R}/Analysis"',
     'A = drsupp.mirror_root()   # stage-3 B1: the mirror root of $DR_VARIANT; every "{A}/2026-..." input of the parts is read from the mirror (a missing file stops the build)\n'
     'ORIG = drsupp.orig_root()  # original Analysis/ folder, for inputs that do not depend on the mouse data (the guard refuses a mouse-dependent file there)',
     1, "mouse-dependent inputs from the mirror"),
    ('OUTDIR = f"{NR}/candidate/supplementary_data_v4"', 'OUTDIR = drsupp.OUTDIR   # candidate/supplementary_data_v4 (main), or <mirror>/_run_logs/supp_data/ (other variants, DRSUPP_SINK=1)',
     1, "output folder through drsupp (the guard allows writes there only)"),
    ('MANIFEST = f"{V4}/supp_data_manifest_v4.json"', 'MANIFEST = drsupp.MANIFEST', 1, "manifest path through drsupp"),
    ('def finish(n, title, sheets, unit, tests, abbrev, notes, ck, points, extra=None, with_rows=False):\n    assert points, f"description_points missing for Supplementary Data {n}"\n    for sh in sheets:\n        assert list(sh["df"].columns) == [c for c, _ in sh["columns"]], (sh["name"], list(sh["df"].columns))\n        assert sh["sources"], f"sheet {sh[\'name\']} has no sources"\n',
     'def finish(n, title, sheets, unit, tests, abbrev, notes, ck, points, extra=None, with_rows=False):\n    assert points, f"description_points missing for Supplementary Data {n}"\n    for sh in sheets:\n        assert list(sh["df"].columns) == [c for c, _ in sh["columns"]], (sh["name"], list(sh["df"].columns))\n        assert sh["sources"], f"sheet {sh[\'name\']} has no sources"\n'
     '    # stage-3 B1: count-bearing phrases of the 2026-09 text rewritten to the counts of the mirror (drsupp.drtext; every rewrite logged)\n'
     '    T = lambda s, w="text": drsupp.drtext(s, f"key {n}: {w}")\n'
     '    title = T(title, "title"); abbrev = T(abbrev, "abbreviations"); points = [T(x, "points") for x in points]\n'
     '    notes = [T(x, "notes") if isinstance(x, str) else (x[0], T(x[1], "notes")) for x in notes]\n'
     '    unit = T(unit, "unit") if isinstance(unit, str) else {T(k, "unit"): T(v, "unit") for k, v in unit.items()}\n'
     '    tests = [(T(a, "tests"), T(b, "tests")) for a, b in tests]\n'
     '    for sh in sheets:\n'
     '        sh["name"] = T(sh["name"], "sheet name")\n'
     '        ren = {c: T(c, "column name") for c in sh["df"].columns}\n'
     '        sh["df"] = sh["df"].rename(columns=ren)\n'
     '        sh["df"] = sh["df"].apply(lambda col: col.map(lambda v: T(v, f"cells of {sh[\'name\']}") if isinstance(v, str) else v)) if len(sh["df"]) else sh["df"]\n'
     '        sh["columns"] = [(ren[c], T(d, "column definitions")) for c, d in sh["columns"]]\n'
     '        for k in ("numfmt", "widths"):\n'
     '            if k in sh:\n'
     '                sh[k] = {ren.get(c, c): v for c, v in sh[k].items()}\n'
     '        for k in ("description", "unit"):\n'
     '            if isinstance(sh.get(k), str):\n'
     '                sh[k] = T(sh[k], k)\n'
     '        for k in ("notes", "tests"):\n'
     '            if k in sh:\n'
     '                sh[k] = [T(x, k) if isinstance(x, str) else x for x in sh[k]]\n',
     1, "count-bearing text rewritten to the counts of the mirror at write time (descriptions, column names and definitions, notes, text cells); sources and numbers are not touched"),
    ('    for i, n in enumerate(notes, 1):\n        rows.append(("Note", str(i) if not isinstance(n, tuple) else n[0], n if isinstance(n, str) else n[1]))',
     '    i = 0\n    for n in notes:\n        if not isinstance(n, tuple):\n            i += 1\n        rows.append(("Note", str(i) if not isinstance(n, tuple) else n[0], n if isinstance(n, str) else n[1]))',
     1, "R17m (2026-10-26): numbered notes counted without the notes named by a sheet (key 3 now has sheet-named notes before the CC2 notes, which were numbered 10 to 12 after Notes 1 and 2)"),
    ('def extra_readme_notes(n):\n    return [x["note"] for x in _additions().get("readme_notes", []) if int(x["key"]) == int(n)]',
     'def cc2_readme_notes(n):\n    out = []\n    for x in _additions().get("readme_notes", []):\n        if int(x["key"]) != int(n):\n            continue\n        t, done = drsupp.cc2_note(n, x["note"])   # earlier-object facts rewritten or dropped for the rerun\n        if t is not None:\n            out.append(t if done else drsupp.drtext(t, f"key {n}: CC2 notes"))\n    return out\n\n\n'
     'def extra_readme_notes(n):\n    import r17m_notes   # R17m (2026-10-26): settings that the shortened Methods no longer give (key 10 note, key 11 BrainSpan note)\n    return r17m_notes.adjust(n, cc2_readme_notes(n))',
     1, "CC2 README notes pass through the same rewrite; R17m (2026-10-26): the CC2 notes as cc2_readme_notes(), and extra_readme_notes() adds the notes of the R17m hand-over (r17m_notes.adjust: key 10 full-length filter note, key 11 BrainSpan detection rule)"),
], f"{HERE}/sd4_common.py", "supp")


RECIPES["build_supp_data_v4.py"] = (f"{V4}/build_supp_data_v4.py", __import__("recipes_build").reps(), f"{HERE}/build_supp_data_v4.py", "supp")
LB1IMP = ('sys.path.insert(0, f"{CP}/LB1")', 'sys.path.insert(0, DR.script_dir("06_gene_sets_genetics/cellwise_primary_LB1"))   # retargeted _lb1_common (reads the mirror)', 1,
          "import the retargeted LB1 helpers (signature, PB sets and orthology of the mirror) instead of the originals")
from supp_recipes import add_recipes   # noqa: E402  (the per-part replacement lists, kept in a separate file for length)
add_recipes(RECIPES, V4=V4, HERE=HERE, LB1IMP=LB1IMP)


def main(names):
    if not names:
        P.reset()
    for n, (src, reps, dst, kind) in RECIPES.items():
        if names and n not in names:
            continue
        P.make(src, reps, dst, preamble=kind)
    if not names:   # stage-3 audit (2026-10-22): the changes to the new parts, which have no recipe, are logged too
        P.log_new_part_edits(__import__("new_part_edits").EDITS)


if __name__ == "__main__":
    main(sys.argv[1:])
