"""compare_w2.py: compare the outputs of the wave-2 local steps in a w2lr replay mirror with the old outputs at the same
relative path (read only), and check the access logs (same rules as rerun/compare_replay.py).

Per file: identical bytes; or (tables) the same columns, shape and row order with string columns equal and numeric columns
within the tolerance (default 1e-12); or, in the replay_e2e mirror whose module sets carry the new names (RERUN_PLAN 3-2:
CW_Down, ..., frozen old sets with the suffix _old), equal after mapping the new names to the old ones: rows of a 'set'
column are compared group by group with the old rows of the mapped name (every old group must be reproduced), and columns
whose names hold a set name are compared with the old column of the mapped name. Outputs listed with no old file are
reported as NO_OLD_FILE (allowed only for files the step writes in addition, listed in EXTRA_OK).
"""
import os, re, sys, glob, json, hashlib
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import w2common as W  # noqa: E402
import spec as SP  # noqa: E402
from harness import MIRRORS, sha  # noqa: E402

NEW2OLD = [("CW_Down113_old", "CW_Down113"), ("CW_Up23_old", "CW_Up23"), ("PB_Down31_old", "PB_Down31"), ("PB_Up19_old", "PB_Up19"),
           ("PB_step17_old", "PB_step17"), ("PB_top12_by_padj_old", "PB_top12_by_padj"),
           ("CW_Down", "CW_Down113"), ("CW_Up", "CW_Up23"), ("PB_Down", "PB_Down31"), ("PB_Up", "PB_Up19"), ("PB_step", "PB_step17"),
           ("PB_top12", "PB_top12_by_padj")]
_RX = [(re.compile(r"(?<![A-Za-z0-9])" + re.escape(a) + r"(?![A-Za-z0-9]|_old)"), b) for a, b in NEW2OLD]


def old_name(s):
    if not isinstance(s, str):
        return s
    for rx, b in _RX:
        if rx.search(s):
            return rx.sub(b, s, count=1)
    return s


def old_name_all(s):
    for rx, b in _RX:
        s = rx.sub(b, s)
    return s


def cmp_text_renamed(a, b):
    """replay_e2e text reports: every line mapped to the old names; equal when the mapped lines, with the duplicates of the
    frozen _old rows (same values under the old name) removed in order of first occurrence, are the old lines (runs of
    white space collapsed: the padding of the printed tables follows the length of the set names)."""
    norm = lambda l: re.sub(r"\s+", " ", l).strip()   # column widths follow the name lengths
    x = [norm(old_name_all(l)) for l in open(a).read().split("\n")]; y = [norm(l) for l in open(b).read().split("\n")]
    seen = set(); xd = []
    for l in x:
        if l in seen and l.strip():
            continue
        seen.add(l); xd.append(l)
    seen = set(); yd = []
    for l in y:
        if l in seen and l.strip():
            continue
        seen.add(l); yd.append(l)
    if xd == yd:
        return "EQUAL_RENAMED", f"{len(x)} lines; equal to the old text after mapping the set names (duplicate _old rows dropped)", 0.0
    diff = [l for l in xd if l not in set(yd)][:2]
    return "DIFFERENT", f"text differs after renaming, e.g. {diff}", np.nan


def _eq_series(u, v, tol):
    un = pd.to_numeric(u, errors="coerce"); vn = pd.to_numeric(v, errors="coerce")
    if un.notna().sum() == u.notna().sum() and vn.notna().sum() == v.notna().sum() and v.notna().any():
        if not (un.isna().values == vn.isna().values).all():
            return False, np.nan, "NaN positions differ"
        d = np.abs(un.values.astype(float) - vn.values.astype(float)); d = d[~np.isnan(d)]
        m = float(d.max()) if len(d) else 0.0
        return m <= tol, m, f"max |diff| {m:.3g}"
    same = (u.fillna("<NA>").astype(str).values == v.fillna("<NA>").astype(str).values).all()
    return bool(same), 0.0, "" if same else "string values differ"


def read(p):
    return pd.read_csv(p, sep="\t" if p.endswith(".tsv") else ",", low_memory=False)


def cmp_table(a, b, tol):
    x, y = read(a), read(b)
    if list(x.columns) != list(y.columns) or x.shape != y.shape:
        return None
    worst = 0.0
    for c in x.columns:
        ok, m, why = _eq_series(x[c], y[c], tol)
        if not ok:
            return "DIFFERENT", f"{c}: {why}", m
        worst = max(worst, m if m == m else 0.0)
    return "EQUAL_WITHIN_TOL", f"max |diff| {worst:.3g}", worst


def cmp_renamed(a, b, tol):
    x, y = read(a), read(b)
    worst = 0.0; notes = []
    if "set" in x.columns and "set" in y.columns:
        xs = x.assign(_old=x["set"].map(old_name))
        if not set(y["set"]) <= set(xs["_old"]):
            return "DIFFERENT", f"old sets not reproduced: {sorted(set(y['set']) - set(xs['_old']))}", np.nan
        for s_new in pd.unique(x["set"]):
            so = old_name(s_new)
            g = xs[xs["set"] == s_new].drop(columns=["set", "_old"]).reset_index(drop=True)
            h = y[y["set"] == so].drop(columns="set").reset_index(drop=True)
            g.columns = [old_name(c) for c in g.columns]
            if list(g.columns) != list(h.columns) or g.shape != h.shape:
                return "DIFFERENT", f"{s_new}->{so}: columns or shape differ", np.nan
            for c in h.columns:
                ok, m, why = _eq_series(g[c], h[c], tol)
                if not ok:
                    return "DIFFERENT", f"{s_new}->{so} {c}: {why}", m
                worst = max(worst, m if m == m else 0.0)
            notes.append(f"{s_new}->{so}")
        return "EQUAL_RENAMED", f"{len(notes)} set groups vs old rows ({', '.join(notes)}); max |diff| {worst:.3g}", worst
    if len(x) != len(y):
        return "DIFFERENT", f"rows {len(x)} vs {len(y)}", np.nan
    covered = set(); pairs = []
    for c in x.columns:
        oc = old_name(c)
        if oc not in y.columns:
            return "DIFFERENT", f"new column {c} has no old counterpart {oc}", np.nan
        pairs.append((c, oc)); covered.add(oc)
    miss = [c for c in y.columns if c not in covered]
    if miss:
        return "DIFFERENT", f"old columns not reproduced: {miss}", np.nan
    for c, oc in pairs:
        ok, m, why = _eq_series(x[c], y[oc], tol)
        if not ok:
            return "DIFFERENT", f"{c} vs {oc}: {why}", m
        worst = max(worst, m if m == m else 0.0)
    return "EQUAL_RENAMED", f"{len(pairs)} column pairs (renamed: {[p for p in pairs if p[0] != p[1]]}); max |diff| {worst:.3g}", worst


def main(variant, steps, tol):
    m = MIRRORS[variant]
    rows = []
    for st in SP.STEPS_W2:
        if steps and st[0] not in steps:
            continue
        for o in st[3]:
            new = os.path.join(m, o); old = os.path.join(W.ANALYSIS, o)
            if not os.path.exists(new):
                rows.append(dict(step=st[0], file=o, status="NOT_RUN", detail="", max_abs_diff=np.nan)); continue
            if not os.path.exists(old):
                if st[0] in getattr(SP, "NO_OLD_OK", {}):
                    rows.append(dict(step=st[0], file=o, status="NEW_OUTPUT_CHECKED", detail=SP.NO_OLD_OK[st[0]], max_abs_diff=np.nan)); continue
                rows.append(dict(step=st[0], file=o, status="NO_OLD_FILE", detail="", max_abs_diff=np.nan)); continue
            if sha(new) == sha(old):
                rows.append(dict(step=st[0], file=o, status="IDENTICAL_BYTES", detail=f"sha256 {sha(new)[:16]}", max_abs_diff=0.0)); continue
            if o.endswith(".gz"):
                import gzip
                same = gzip.open(new).read() == gzip.open(old).read()
                rows.append(dict(step=st[0], file=o, status="IDENTICAL_CONTENT" if same else "DIFFERENT",
                                 detail="decompressed bytes identical (gzip header time differs)" if same else "decompressed content differs", max_abs_diff=0.0 if same else np.nan))
                continue
            if o.endswith((".csv", ".tsv")):
                r = cmp_table(new, old, tol)
                if variant == "replay_e2e" and (r is None or r[0] == "DIFFERENT"):
                    r = cmp_renamed(new, old, tol)
                elif r is None:
                    r = ("DIFFERENT", "columns or shape differ", np.nan)
                st_, det, mx = r
            elif o.endswith(".json"):
                a_, b_ = json.load(open(new)), json.load(open(old))
                ign, why = getattr(SP, "KNOWN_DIFF", {}).get(o, ([], ""))
                if a_ == b_:
                    st_, det, mx = "EQUAL_JSON", "", 0.0
                elif ign and {k: v for k, v in a_.items() if k not in ign} == {k: v for k, v in b_.items() if k not in ign}:
                    st_, det, mx = "EQUAL_EXCEPT_KNOWN", f"keys {ign} left out: {why}", 0.0
                else:
                    st_, det, mx = "DIFFERENT", "json differs", np.nan
            elif variant == "replay_e2e" and o.endswith((".md", ".txt")):
                st_, det, mx = cmp_text_renamed(new, old)
            else:
                st_, det, mx = "DIFFERENT", "bytes differ", np.nan
            rows.append(dict(step=st[0], file=o, status=st_, detail=det, max_abs_diff=mx))
    df = pd.DataFrame(rows)
    bad = []; n_logs = 0; classes = {}
    for f in sorted(glob.glob(os.path.join(m, "_access_logs", "*.tsv"))):
        n_logs += 1
        t = pd.read_csv(f, sep="\t")
        for _, r in t.iterrows():
            classes[(r.access, r["class"])] = classes.get((r.access, r["class"]), 0) + 1
            p = os.path.realpath(r.path)
            if r.access == "write" and not p.startswith(os.path.realpath(m) + os.sep):
                bad.append(f"{os.path.basename(f)}: write outside the mirror {p}")
            if r["class"] == "orig":
                rel = os.path.relpath(p, os.path.realpath(W.ANALYSIS))
                if any((rel == q[:-1] or rel.startswith(q)) if q.endswith("/") else rel.startswith(q) for q in W.patched_prefixes()):
                    bad.append(f"{os.path.basename(f)}: original mouse-dependent read {rel}")
            if r["class"] == "rerun" and any(os.path.realpath(b_) in p for b_ in (os.path.join(W.DR_DIR, "rerun_replay"), os.path.join(W.DR_DIR, "rerun_replay_e2e"))) \
                    and not p.startswith(os.path.realpath(m)):
                bad.append(f"{os.path.basename(f)}: read of a shared mirror {p}")
    out = os.path.join(m, "_compare"); os.makedirs(out, exist_ok=True)
    df.to_csv(os.path.join(out, "w2_compare.tsv"), sep="\t", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 110)
    print(df.to_string(index=False))
    print(f"\naccess logs: {n_logs} files; counts by (access, class): {dict(sorted(classes.items()))}")
    print("access-log violations: " + ("none" if not bad else "\n  " + "\n  ".join(bad)))
    good = ["IDENTICAL_BYTES", "IDENTICAL_CONTENT", "EQUAL_WITHIN_TOL", "EQUAL_RENAMED", "EQUAL_JSON", "NEW_OUTPUT_CHECKED", "EQUAL_EXCEPT_KNOWN"]
    ok = df.status.isin(good) | df.status.eq("NOT_RUN")
    print(f"files: {len(df)}; reproduced {int(df.status.isin(good).sum())}; not run {int(df.status.eq('NOT_RUN').sum())}; "
          f"other {int((~ok).sum())}")
    return 0 if ok.all() and not bad else 1
