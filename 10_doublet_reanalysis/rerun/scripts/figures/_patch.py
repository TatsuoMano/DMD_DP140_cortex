"""Make an R17 figure copy: copy a panel script, insert the drfig preamble after its module docstring, apply exact
replacements (each must match exactly once unless a count is given), and log every replacement to FIG_EDITS.tsv.

usage (from Python):  import _patch; _patch.make(src, reps, name=None)
  reps: list of (old, new) or (old, new, count)
The original script is never written; the copy goes to this folder (rerun/scripts/figures/).
"""
import os, ast, csv

HERE = os.path.dirname(os.path.abspath(__file__))
LOG = os.path.join(HERE, "FIG_EDITS.tsv")
ROOT = (os.environ["DMD_ROOT"])


def preamble(src_rel):
    return (f"# --- R17 figure copy (stage 3 section 2, 2026-10-22) of {src_rel}: inputs from the mirror of --mirror VARIANT\n"
            "# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---\n"
            "import os as _o, sys as _s\n"
            "_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), \"../../lib\")))\n"
            "import drfig; DR, DS = drfig.setup()\n"
            "# --- end of R17 preamble ---\n")


def make(src, reps, name=None):
    src = os.path.realpath(src)
    rel = os.path.relpath(src, ROOT)
    s = open(src).read()
    tree = ast.parse(s)
    body = tree.body
    # insert after the module docstring (and after any 'from __future__' import)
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
    s = "".join(lines[:line]) + preamble(rel) + "".join(lines[line:])
    rows = []
    for r in reps:
        a, b = r[0], r[1]
        n = r[2] if len(r) > 2 else 1
        c = s.count(a)
        if c != n:
            raise SystemExit(f"[patch] {os.path.basename(src)}: expected {n} match(es), found {c}: {a[:120]!r}")
        s = s.replace(a, b)
        rows.append((rel, a, b, n))
    dst = os.path.join(HERE, name or os.path.basename(src))
    open(dst, "w").write(s)
    new = not os.path.exists(LOG)
    with open(LOG, "a", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        if new:
            w.writerow(["copy", "source", "old", "new", "count"])
        for rel_, a, b, n in rows:
            w.writerow([os.path.basename(dst), rel_, a, b, n])
    print(f"[patch] {rel} -> {os.path.relpath(dst, ROOT)} ({len(rows)} replacements)")
    return dst
