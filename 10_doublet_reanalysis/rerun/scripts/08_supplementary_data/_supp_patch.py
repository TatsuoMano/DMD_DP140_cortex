"""Make a copy of a Supplementary Data builder part (or of an analysis script it needs), insert a preamble after the module
docstring, apply exact replacements, and log every replacement to SUPP_EDITS.tsv (stage 3, B1; 2026-10-22).

reps: list of (old, new, count, reason). count is the exact number of matches required (the copy stops otherwise).
The original is never written. make_supp_copies.py resets SUPP_EDITS.tsv before it writes the copies.
"""
import os, ast, csv

HERE = os.path.dirname(os.path.abspath(__file__))
LOG = os.path.join(HERE, "SUPP_EDITS.tsv")
ROOT = (os.environ["DMD_ROOT"])

PRE_SUPP = ("# --- stage-3 B1 copy (2026-10-22) of {src}: mouse-dependent inputs from the mirror of $DR_VARIANT (rerun/dr_paths.tsv,\n"
            "# rerun/lib/drpaths.py guard), counts from the mirror, outputs to candidate/supplementary_data_v4/ (drsupp.py); edits in SUPP_EDITS.tsv ---\n"
            "import os as _o, sys as _s\n"
            "_s.path.insert(0, _o.path.dirname(_o.path.abspath(__file__)))\n"
            "import drsupp; DR, DS = drsupp.setup()\n"
            "# --- end of preamble ---\n")
PRE_ANALYSIS = ("# --- retargeted copy (stage-3 B1, rerun/scripts/08_supplementary_data/make_supp_copies.py; edits in SUPP_EDITS.tsv) of {src} ---\n"
                "import os as _dr_os, sys as _dr_sys\n"
                "if \"drpaths\" not in _dr_sys.modules:\n"
                "    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), {lib!r})))\n"
                "import drpaths as DR\n"
                "DR.install_guard()\n"
                "# --- end of retargeting preamble ---\n")


def reset():
    if os.path.exists(LOG):
        os.remove(LOG)


def make(src, reps, dst, preamble="supp", lib_rel="../../../lib"):
    src = os.path.realpath(src)
    rel = os.path.relpath(src, ROOT)
    s = open(src).read()
    body = ast.parse(s).body
    line = 0
    for node in body:
        if isinstance(node, ast.Expr) and isinstance(getattr(node, "value", None), ast.Constant) and isinstance(node.value.value, str) and node is body[0]:
            line = node.end_lineno
            continue
        if isinstance(node, ast.ImportFrom) and node.module == "__future__":
            line = node.end_lineno
            continue
        break
    lines = s.splitlines(keepends=True)
    pre = PRE_SUPP.format(src=rel) if preamble == "supp" else PRE_ANALYSIS.format(src=rel, lib=lib_rel)
    s = "".join(lines[:line]) + pre + "".join(lines[line:])
    rows = []
    for r in reps:
        a, b, n, why = r
        c = s.count(a)
        if c != n:
            raise SystemExit(f"[supp_patch] {os.path.basename(src)}: expected {n} match(es), found {c}: {a[:140]!r}")
        s = s.replace(a, b)
        rows.append((rel, a, b, n, why))
    ast.parse(s)
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    open(dst, "w").write(s)
    new = not os.path.exists(LOG)
    with open(LOG, "a", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        if new:
            w.writerow(["copy", "source", "old", "new", "count", "reason"])
        for rel_, a, b, n, why in rows:
            w.writerow([os.path.relpath(dst, os.path.join(ROOT, "Analysis/2026-10-20_doublet_reanalysis/rerun/scripts")), rel_, a, b, n, why])
    print(f"[supp_patch] {rel} -> {os.path.relpath(dst, ROOT)} ({len(rows)} replacements)")
    return dst


def log_new_part_edits(edits):
    """Append the changes to the new parts of this folder (no source to patch) to SUPP_EDITS.tsv (stage-3 audit, 2026-10-22)."""
    with open(LOG, "a", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        for f, a, b, why in edits:
            w.writerow([f"08_supplementary_data/{f}", "(new part of this folder; no source)", a, b, "", why])
    print(f"[supp_patch] {len(edits)} changes to the new parts logged")
