#!/usr/bin/env python3
"""compare_replay.py: compare every output of the local steps run on the replay mirror with the old output at the same
relative path in the original analysis folder (read only), and check the access logs.

Per file: identical bytes, or (tables) the same shape, columns and row order, string columns equal, numeric columns
within the tolerance (default |diff| <= 1e-12, NaN in the same cells), or (JSON) equal after leaving out the keys that
name file paths (their folder is the mirror instead of the original). The access logs of the replay run must show no read
of an original file under a prefix of the path table and no write outside the mirror (the guard would have stopped the
run; this re-reads the logs as a record). Writes rerun_replay/_compare/replay_compare.tsv and prints a summary.
Usage: python3 rerun/compare_replay.py [--tol 1e-12] [--variant replay|replay_e2e]

--variant replay_e2e (integration 2026-10-21): the mirror rerun_replay_e2e/ holds the server replay outputs in the new
naming (RERUN_PLAN 3-2: new sets CW_Down ..., frozen old sets with the suffix _old). Two additions: (1) every file M00
placed from the server is compared with the old output at the same relative path, after mapping the new names to the old
ones (gene-set files, module columns); (2) the G3a tables, whose rows follow the new naming, are compared row by row with
the old rows of the mapped set name. Writes <mirror>/_compare/replay_compare.tsv.
"""
import os, sys, json, glob, argparse, hashlib
import numpy as np, pandas as pd

RERUN = os.path.dirname(os.path.abspath(__file__))
_V = sys.argv[sys.argv.index("--variant") + 1] if "--variant" in sys.argv else "replay"
if _V not in ("replay", "replay_e2e"):
    raise SystemExit("--variant must be replay or replay_e2e")
os.environ["DR_VARIANT"] = _V
sys.path.insert(0, os.path.join(RERUN, "lib"))
import drpaths as DR  # noqa: E402  (no guard: this script reads the original outputs on purpose, read only)
from run_local import STEPS  # noqa: E402
sys.path.insert(0, os.path.join(RERUN, "w2_local_rest"))
import spec as _W2  # noqa: E402  (wave 2, local rest: NO_OLD_OK, KNOWN_DIFF, STEPS_W2)
import compare_w2 as _C2  # noqa: E402  (renamed-table and renamed-text comparisons of replay_e2e)

MIRROR = DR.mirror_root(_V)
# new name (server L06/L07, RERUN_PLAN 3-2) -> old name of the 2026-09 outputs; on the frozen old object both must equal the old
NEW2OLD = {"CW_Down": "CW_Down113", "CW_Up": "CW_Up23", "PB_Down": "PB_Down31", "PB_Up": "PB_Up19", "PB_step": "PB_step17",
           "PB_top12": "PB_top12_by_padj"}


def old_name(n):
    return n[:-4] if n.endswith("_old") else NEW2OLD.get(n, n)
PATH_KEYS = {"hom_file", "mrk_file", "hom_current_file"}


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def cmp_table(a, b, sep, tol):
    x = pd.read_csv(a, sep=sep, keep_default_na=True, low_memory=False)
    y = pd.read_csv(b, sep=sep, keep_default_na=True, low_memory=False)
    if list(x.columns) != list(y.columns):
        return "DIFFERENT", f"columns differ: {set(x.columns) ^ set(y.columns)}", np.nan
    if x.shape != y.shape:
        return "DIFFERENT", f"shape {x.shape} vs {y.shape}", np.nan
    worst = 0.0; notes = []
    for c in x.columns:
        xn = pd.to_numeric(x[c], errors="coerce"); yn = pd.to_numeric(y[c], errors="coerce")
        numeric = xn.notna().sum() == x[c].notna().sum() and yn.notna().sum() == y[c].notna().sum() and x[c].notna().any()
        if numeric:
            if not (xn.isna() == yn.isna()).all():
                return "DIFFERENT", f"{c}: NaN positions differ", np.nan
            d = np.abs(xn.values.astype(float) - yn.values.astype(float)); d = d[~np.isnan(d)]   # astype: boolean columns of the wave-2 tables (integration 2026-10-21)
            m = float(d.max()) if len(d) else 0.0
            worst = max(worst, m)
            if m > tol:
                notes.append(f"{c}: max |diff| {m:.3g}")
        else:
            if not (x[c].fillna("<NA>").astype(str).values == y[c].fillna("<NA>").astype(str).values).all():
                return "DIFFERENT", f"{c}: string values differ", np.nan
    if notes:
        return "DIFFERENT", "; ".join(notes), worst
    return "EQUAL_WITHIN_TOL", f"max |diff| {worst:.3g} over numeric columns", worst


def cmp_renamed_rows(a, b, tol):
    """G3a tables in the new naming: each new row group (column 'set') against the old rows of the mapped set name."""
    x = pd.read_csv(a, sep="\t"); y = pd.read_csv(b, sep="\t")
    if [c for c in x.columns] != [c for c in y.columns]:
        return "DIFFERENT", f"columns differ: {set(x.columns) ^ set(y.columns)}", np.nan
    worst = 0.0; done = []
    for s_new in pd.unique(x["set"]):
        so = old_name(s_new)
        xs = x[x["set"] == s_new].drop(columns="set").reset_index(drop=True)
        ys = y[y["set"] == so].drop(columns="set").reset_index(drop=True)
        if len(ys) == 0 or xs.shape != ys.shape:
            return "DIFFERENT", f"{s_new}: no old rows of {so} or shape differs", np.nan
        for c in xs.columns:
            if xs[c].dtype.kind in "fi" and ys[c].dtype.kind in "fi":
                d = np.abs(xs[c].to_numpy(float) - ys[c].to_numpy(float)); d = d[~np.isnan(d)]
                if not (xs[c].isna() == ys[c].isna()).all():
                    return "DIFFERENT", f"{s_new}/{c}: NaN positions differ", np.nan
                worst = max(worst, float(d.max()) if len(d) else 0.0)
            elif not (xs[c].astype(str).values == ys[c].astype(str).values).all():
                return "DIFFERENT", f"{s_new}/{c}: values differ", np.nan
        done.append(f"{s_new}->{so}")
    missing = sorted(set(y["set"]) - {old_name(v) for v in pd.unique(x["set"])})
    if missing:
        return "DIFFERENT", f"old sets not reproduced: {missing}", np.nan
    if worst > tol:
        return "DIFFERENT", f"max |diff| {worst:.3g}", worst
    return "EQUAL_RENAMED", f"{len(done)} new row groups vs old rows ({', '.join(done)}); max |diff| {worst:.3g}", worst


def cmp_renamed_columns(a, b, tol):
    """Server L07 tables: every old column against the new column of the same name, or name + '_old' (frozen set), and the
    new-set columns (CW_Down ...) against the old column of the mapped name; extra new columns are listed."""
    x = pd.read_csv(a, low_memory=False); y = pd.read_csv(b, low_memory=False)
    if len(x) != len(y):
        return "DIFFERENT", f"rows {len(x)} vs {len(y)}", np.nan
    pairs = []
    for c in y.columns:
        if c in x.columns:
            pairs.append((c, c))
        if c + "_old" in x.columns:
            pairs.append((c + "_old", c))
    for c in x.columns:
        if c in NEW2OLD and NEW2OLD[c] in y.columns:
            pairs.append((c, NEW2OLD[c]))
    miss = [c for c in y.columns if c not in {o for _, o in pairs}]
    if miss:
        return "DIFFERENT", f"old columns without a new counterpart: {miss}", np.nan
    worst = 0.0
    for cn, co in pairs:
        u, v = x[cn], y[co]
        un = pd.to_numeric(u, errors="coerce"); vn = pd.to_numeric(v, errors="coerce")
        if un.notna().sum() == u.notna().sum() and vn.notna().sum() == v.notna().sum() and v.notna().any():
            if not (un.isna() == vn.isna()).all():
                return "DIFFERENT", f"{cn} vs {co}: NaN positions differ", np.nan
            d = np.abs(un.values - vn.values); d = d[~np.isnan(d)]
            worst = max(worst, float(d.max()) if len(d) else 0.0)
        elif not (u.fillna("<NA>").astype(str).values == v.fillna("<NA>").astype(str).values).all():
            return "DIFFERENT", f"{cn} vs {co}: string values differ", np.nan
    extra = [c for c in x.columns if c not in {n for n, _ in pairs}]
    if worst > tol:
        return "DIFFERENT", f"max |diff| {worst:.3g}", worst
    return "EQUAL_RENAMED", f"{len(pairs)} column pairs equal (max |diff| {worst:.3g}); new columns without an old counterpart: {extra}", worst


def cmp_geneset(a, b):
    ga = [l.strip() for l in open(a) if l.strip()]; gb = [l.strip() for l in open(b) if l.strip()]
    if ga == gb:
        return "EQUAL_RENAMED", f"same {len(ga)} genes in the same order", 0.0
    if set(ga) == set(gb) and len(ga) == len(gb):
        return "SET_EQUAL_ORDER_DIFFERS", f"same {len(ga)} genes; order new {ga} vs old {gb}" if len(ga) <= 20 else "order differs", 0.0
    return "DIFFERENT", f"{len(set(ga) - set(gb))} added, {len(set(gb) - set(ga))} removed", np.nan


def compare_inputs(tol):
    """replay_e2e: the files M00 placed from the server against the old outputs at the same place (names mapped)."""
    rows = []
    led = pd.read_csv(os.path.join(MIRROR, "M00_manifest.tsv"), sep="\t")
    for _, r in led.iterrows():
        rel, src = r["mirror_rel"], r["source"]
        if not str(src).startswith("server:"):
            continue
        new = os.path.join(MIRROR, rel)
        d, base = os.path.split(rel)
        stem, ext = os.path.splitext(base)
        old = os.path.join(DR.ANALYSIS, d, old_name(stem) + ext) if ext == ".txt" and "genesets" in d else os.path.join(DR.ANALYSIS, rel)
        step = src.split("/downstream/")[1].split("/")[1] if "/downstream/" in src else ""
        if not os.path.exists(old):
            rows.append(dict(step=f"in:{step}", file=rel, status="NO_OLD_FILE", detail="no old output at this place", max_abs_diff=np.nan)); continue
        if sha(new) == sha(old):
            rows.append(dict(step=f"in:{step}", file=rel, status="IDENTICAL_BYTES", detail=f"vs {os.path.relpath(old, DR.ANALYSIS)}", max_abs_diff=0.0)); continue
        if ext == ".txt":
            st, det, m = cmp_geneset(new, old); det = f"vs {os.path.basename(old)}: {det}"
        elif rel.endswith(".csv") and "K_pb_modules/data/" in rel:
            st, det, m = cmp_renamed_columns(new, old, tol)
        elif rel.endswith((".csv", ".tsv")):
            st, det, m = cmp_table(new, old, "\t" if rel.endswith(".tsv") else ",", tol)
        else:
            st, det, m = "DIFFERENT", "bytes differ", np.nan
        rows.append(dict(step=f"in:{step}", file=rel, status=st, detail=det, max_abs_diff=m))
    return rows


def cmp_json(a, b):
    x = json.load(open(a)); y = json.load(open(b))
    diffs = []

    def walk(u, v, path):
        if isinstance(u, dict) and isinstance(v, dict):
            for k in sorted(set(u) | set(v)):
                if k in PATH_KEYS:
                    continue
                if k not in u or k not in v:
                    diffs.append(f"{path}/{k} missing on one side"); continue
                walk(u[k], v[k], f"{path}/{k}")
        elif u != v:
            diffs.append(f"{path}: {u!r} vs {v!r}")
    walk(x, y, "")
    skipped = sorted(k for k in PATH_KEYS if k in x)
    return ("EQUAL_EXCEPT_PATHS" if not diffs else "DIFFERENT"), (f"path keys left out: {skipped}" if not diffs else "; ".join(diffs[:5])), 0.0


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--tol", type=float, default=1e-12)
    ap.add_argument("--variant", default="replay", choices=["replay", "replay_e2e"]); a = ap.parse_args()
    rows = compare_inputs(a.tol) if _V == "replay_e2e" else []
    for sid, script, args, outs, _ in STEPS:
        for o in outs:
            new = os.path.join(MIRROR, o); old = os.path.join(DR.ANALYSIS, o)
            if not os.path.exists(new):
                rows.append(dict(step=sid, file=o, status="NOT_RUN", detail="", max_abs_diff=np.nan)); continue
            if not os.path.exists(old):
                if sid in _W2.NO_OLD_OK:   # wave 2: a new writer (checked inside the script in the replay mirrors)
                    rows.append(dict(step=sid, file=o, status="NEW_OUTPUT_CHECKED", detail=_W2.NO_OLD_OK[sid], max_abs_diff=np.nan)); continue
                rows.append(dict(step=sid, file=o, status="NO_OLD_FILE", detail="", max_abs_diff=np.nan)); continue
            if sha(new) == sha(old):
                rows.append(dict(step=sid, file=o, status="IDENTICAL_BYTES", detail=f"sha256 {sha(new)[:16]}", max_abs_diff=0.0)); continue
            if _V == "replay_e2e" and os.path.basename(o).startswith("G3a_") and \
                    not set(pd.read_csv(new, sep="\t")["set"]) <= set(pd.read_csv(old, sep="\t")["set"]):
                st, det, m = cmp_renamed_rows(new, old, a.tol)
            elif o.endswith((".tsv", ".csv")):
                st, det, m = cmp_table(new, old, "\t" if o.endswith(".tsv") else ",", a.tol)
                if _V == "replay_e2e" and st == "DIFFERENT" and sid in {s[0] for s in _W2.STEPS_W2}:   # wave 2: new set names
                    st, det, m = _C2.cmp_renamed(new, old, a.tol)
            elif o.endswith(".gz"):   # wave 2: gzip headers carry the write time
                import gzip
                same = gzip.open(new).read() == gzip.open(old).read()
                st, det, m = ("IDENTICAL_CONTENT", "decompressed bytes identical", 0.0) if same else ("DIFFERENT", "decompressed content differs", np.nan)
            elif o.endswith(".json") and o in _W2.KNOWN_DIFF:   # wave 2: a reference that changed after the old run
                import json as _j
                ign, why = _W2.KNOWN_DIFF[o]; a_, b_ = _j.load(open(new)), _j.load(open(old))
                same = {k: v for k, v in a_.items() if k not in ign} == {k: v for k, v in b_.items() if k not in ign}
                st, det, m = ("EQUAL_EXCEPT_KNOWN", f"keys {ign} left out: {why}", 0.0) if same else ("DIFFERENT", "json differs", np.nan)
            elif o.endswith(".json"):
                st, det, m = cmp_json(new, old)
            elif _V == "replay_e2e" and o.endswith((".md", ".txt")):   # wave 2: report text in the new naming
                st, det, m = _C2.cmp_text_renamed(new, old)
            else:
                st, det, m = "DIFFERENT", "bytes differ", np.nan
            rows.append(dict(step=sid, file=o, status=st, detail=det, max_abs_diff=m))
    df = pd.DataFrame(rows)
    # access logs: reads of originals under a prefix, writes outside the mirror
    bad = []; n_logs = 0; classes = {}
    for f in sorted(glob.glob(os.path.join(MIRROR, "_access_logs", "*.tsv"))):
        n_logs += 1
        t = pd.read_csv(f, sep="\t")
        for _, r in t.iterrows():
            classes[(r.access, r["class"])] = classes.get((r.access, r["class"]), 0) + 1
            p = os.path.realpath(r.path)
            if r.access == "write" and not p.startswith(os.path.realpath(MIRROR) + os.sep):
                bad.append(f"{os.path.basename(f)}: write outside the mirror {p}")
            if r["class"] == "orig":
                rel = os.path.relpath(p, os.path.realpath(DR.ANALYSIS))
                if DR.table_prefix(rel) is not None:
                    bad.append(f"{os.path.basename(f)}: original mouse-dependent read {rel}")
    out = os.path.join(MIRROR, "_compare"); os.makedirs(out, exist_ok=True)
    df.to_csv(os.path.join(out, "replay_compare.tsv"), sep="\t", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 90)
    print(df.to_string(index=False))
    print(f"\naccess logs: {n_logs} files; counts by (access, class): {dict(sorted(classes.items()))}")
    print("access-log violations: " + ("none" if not bad else "\n  " + "\n  ".join(bad)))
    good = ["IDENTICAL_BYTES", "EQUAL_WITHIN_TOL", "EQUAL_EXCEPT_PATHS", "EQUAL_RENAMED",
            "IDENTICAL_CONTENT", "EQUAL_EXCEPT_KNOWN", "NEW_OUTPUT_CHECKED"]   # wave 2
    # SET_EQUAL_ORDER_DIFFERS: PB_top12, accepted as a set (server report, open issue 2); NO_OLD_FILE only for server inputs
    ok = df.status.isin(good) | df.status.eq("NOT_RUN") | df.status.eq("SET_EQUAL_ORDER_DIFFERS") | \
        (df.status.eq("NO_OLD_FILE") & df.step.str.startswith("in:"))
    print(f"files: {len(df)}; reproduced {int(df.status.isin(good).sum())}; set-equal {int(df.status.eq('SET_EQUAL_ORDER_DIFFERS').sum())}; "
          f"not run {int(df.status.eq('NOT_RUN').sum())}; different {int((~ok).sum())}")
    sys.exit(0 if ok.all() and not bad else 1)


if __name__ == "__main__":
    main()
