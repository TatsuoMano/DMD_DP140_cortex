#!/usr/bin/env python3
"""replay_compare_w2_de_extras.py: compare the wave-2 DE-extra replay outputs (downstream/replay_w2/<step>/, the new step
scripts run on the frozen old object) with the old outputs they must reproduce (doublet reanalysis, 2026-10-21).

Reads only. Writes one new folder downstream/replay_compare/w2_de_extras_<time>/ (replay_compare_w2_de_extras.tsv and .json).
Per pair: identical bytes -> EXACT; otherwise both tables are parsed and every old column is compared with the column of
the same name in the new table (new columns appended after the old ones are listed, not compared). Rows are compared in
file order; when a key is given and the order differs, they are compared after sorting by the key (SET_EQUAL_ORDER_DIFFERS
when the values then agree). Numbers: maximum absolute difference (NaN must match NaN); strings and booleans: exact.
Verdict per pair: EXACT (bytes, or every value equal), WITHIN_TOL (max abs diff <= tol), SET_EQUAL_ORDER_DIFFERS, DIFFERENT,
MISSING. The tolerance is 1e-10 absolute (as L03 in wave 1); values are expected to be exactly equal.
"""
import os, sys, json, time, hashlib
import numpy as np, pandas as pd

ROOT = (os.environ["DMD_SCI3_ROOT"] + "/doublet_reanalysis_2026-10-20")
NEW = os.environ.get("DR_COMPARE_NEW", f"{ROOT}/downstream/replay_w2")   # wave-2 fixes 2026-10-21: downstream/replay for the driver runs
REF = f"{ROOT}/inputs_frozen/replay_reference"
CW = f"{REF}/cellwise_2026-09-29"
KPB = f"{REF}/K_pb_modules_2026-09-03"
PTCT = (os.environ["DMD_SCI3_ROOT"] + "/analysis_2026-09-15_pt_ct_markers")
PASSA = os.path.expanduser("~/projects/DMD-research/server_analysis_2026-09-01/passA")
TOL = 1e-10

PAIRS = []   # (step, new file, old file, key columns or None, note)
for sfx in ("", "_old136"):
    PAIRS += [
        (f"L05a{sfx}", "cw_loo_by_mouse.csv", f"{CW}/cw_loo_by_mouse.csv", None, "sv2 summary"),
        (f"L05a{sfx}", "cw_loo_by_mouse_long.csv", f"{CW}/cw_loo_by_mouse_long.csv", None, "sv2 per gene"),
        (f"L05b{sfx}", "cw136_mixed_model.csv", f"{CW}/cw136_mixed_model.csv", None, "sv3 per gene"),
        (f"L05b{sfx}", "cw136_mixed_model_summary.csv", f"{CW}/cw136_mixed_model_summary.csv", None, "sv3 summary"),
        (f"L05c{sfx}", "cw_by_celltype_overlap.csv", f"{CW}/cw_by_celltype_overlap.csv", None, "sv4 per type"),
        (f"L05c{sfx}", "cw_by_celltype_DE_genes.csv", f"{CW}/cw_by_celltype_DE_genes.csv", None, "sv4 per gene"),
        (f"L05d{sfx}", "cw_top12_per_mouse_cpm.csv", f"{CW}/cw_top12_per_mouse_cpm.csv", None, "sv5"),
    ]
PAIRS += [
    ("L08", "PB_top12_per_mouse_cpm_old.csv", f"{KPB}/PB_top12_per_mouse_cpm.csv", None, "frozen old PB_top12_by_padj set"),
    ("L08", "PB_top12_per_mouse_cpm.csv", f"{KPB}/PB_top12_per_mouse_cpm.csv", ["Sample", "gene"],
     "L06 PB_top12 (same 12 genes; order inside the padj tie Camk2a/Sgsm1/Ptprj differs, wave-1 open issue 2)"),
    ("L09", "marker_detection_by_celltype.csv", f"{PTCT}/marker_detection_by_celltype.csv", None, "analysis_pt_ct_markers.R"),
    ("L09", "median_umi_by_celltype.csv", f"{PTCT}/median_umi_by_celltype.csv", None, "analysis_pt_ct_markers.R"),
    ("L09", "PN_L6_Htr2c_extra_genes.csv", f"{KPB}/PN_L6_Htr2c_extra_genes.csv", None, "pn_extra_genes.R"),
    ("L09", "Htr2c_by_celltype42.csv", f"{KPB}/Htr2c_by_celltype42.csv", None, "pn_extra_genes.R"),
    ("L04old8", "A1_edgeR_QLF_mdx23_vs_mdx52_8animals_dataAsOld.csv", f"{PASSA}/A1_edgeR_QLF_mdx23_vs_mdx52.csv", None,
     "old A1 (PassA_123, 2026-09-01) = edgeR on the data slot"),
    ("L04old8", "A2_NEBULA_mdx23_vs_mdx52_8animals_dataAsOld.csv", f"{PASSA}/A2_NEBULA_mdx23_vs_mdx52.csv", None,
     "old A2 (PassA_23_retry, 2026-09-01) = NEBULA on the data slot"),
    ("L04old8", "A1_edgeR_QLF_mdx23_vs_mdx52_8animals_counts.csv", f"{PASSA}/A1_edgeR_QLF_mdx23_vs_mdx52.csv", None,
     "counts input against the old (data) A1: expected to differ (shows the effect of the input matrix)"),
    ("L04old8", "A2_NEBULA_mdx23_vs_mdx52_8animals_counts.csv", f"{PASSA}/A2_NEBULA_mdx23_vs_mdx52.csv", None,
     "counts input against the old (data) A2: expected to differ (shows the effect of the input matrix)"),
]


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def cmp_frames(a, b):
    """a = new restricted to old columns, b = old; same shape. Returns (max abs diff, n string mismatches, worst column)."""
    mx, nstr, worst = 0.0, 0, ""
    for c in b.columns:
        x, y = a[c], b[c]
        if pd.api.types.is_numeric_dtype(y) and pd.api.types.is_numeric_dtype(x) and not pd.api.types.is_bool_dtype(y):
            xv, yv = x.to_numpy(float), y.to_numpy(float)
            nan_mismatch = np.isnan(xv) != np.isnan(yv)
            if nan_mismatch.any():
                nstr += int(nan_mismatch.sum()); worst = worst or f"{c} (NaN pattern)"
            ok = ~np.isnan(xv) & ~np.isnan(yv)
            d = float(np.max(np.abs(xv[ok] - yv[ok]))) if ok.any() else 0.0
            if d > mx:
                mx, worst = d, c
        else:
            ne = int((x.astype(str).to_numpy() != y.astype(str).to_numpy()).sum())
            if ne:
                nstr += ne; worst = worst or c
    return mx, nstr, worst


def compare(step, newf, oldf, key, note):
    r = dict(step=step, new=f"{step}/{newf}", old=oldf, note=note)
    p = f"{NEW}/{step}/{newf}"
    if not os.path.exists(p) or not os.path.exists(oldf):
        r.update(verdict="MISSING", detail=f"new exists {os.path.exists(p)}, old exists {os.path.exists(oldf)}")
        return r
    r.update(new_md5=md5(p), old_md5=md5(oldf))
    if r["new_md5"] == r["old_md5"]:
        r.update(verdict="EXACT", detail="identical bytes")
        return r
    a, b = pd.read_csv(p), pd.read_csv(oldf)
    miss = [c for c in b.columns if c not in a.columns]
    extra = [c for c in a.columns if c not in b.columns]
    r["extra_new_columns"] = ";".join(extra)
    if miss:
        r.update(verdict="DIFFERENT", detail=f"old columns missing in new: {miss}")
        return r
    if list(a.columns[:len(b.columns)]) != list(b.columns):
        r["column_order"] = "old columns not a prefix of the new columns"
    if len(a) != len(b):
        r.update(verdict="DIFFERENT", detail=f"rows {len(a)} new vs {len(b)} old")
        return r
    a2 = a[list(b.columns)].reset_index(drop=True)
    mx, nstr, worst = cmp_frames(a2, b)
    order = "file order"
    if (mx > 0 or nstr) and key:
        a3 = a2.sort_values(key, kind="mergesort").reset_index(drop=True)
        b3 = b.sort_values(key, kind="mergesort").reset_index(drop=True)
        mx3, nstr3, worst3 = cmp_frames(a3, b3)
        if nstr3 == 0 and mx3 <= TOL:
            r.update(verdict="SET_EQUAL_ORDER_DIFFERS", detail=f"equal after sorting by {key} (max abs diff {mx3:.3g}); in file order max abs diff {mx:.3g}, {nstr} string/NaN mismatches")
            return r
        mx, nstr, worst, order = mx3, nstr3, worst3, f"sorted by {key}"
    if nstr == 0 and mx == 0:
        v = "EXACT"; det = f"every value equal ({order}); bytes differ" + (f"; extra new columns: {extra}" if extra else "")
    elif nstr == 0 and mx <= TOL:
        v = "WITHIN_TOL"; det = f"max abs diff {mx:.3g} in {worst} ({order})"
    else:
        v = "DIFFERENT"; det = f"max abs diff {mx:.3g} (worst {worst}), {nstr} string/NaN mismatches ({order})"
    r.update(verdict=v, detail=det, max_abs_diff=mx, string_mismatches=nstr)
    return r


def main():
    out = f"{ROOT}/downstream/replay_compare/w2_de_extras_{time.strftime('%Y%m%d_%H%M%S')}"
    os.makedirs(out, exist_ok=False)
    steps = set(sys.argv[1:])
    rows = [compare(*p) for p in PAIRS if not steps or p[0] in steps]
    df = pd.DataFrame(rows)
    cols = ["step", "new", "verdict", "detail", "note", "old", "new_md5", "old_md5", "extra_new_columns"]
    df = df[[c for c in cols if c in df.columns] + [c for c in df.columns if c not in cols]]
    df.to_csv(f"{out}/replay_compare_w2_de_extras.tsv", sep="\t", index=False)
    json.dump(dict(written=time.strftime("%Y-%m-%d %H:%M:%S %z"), tolerance=TOL, n=len(df),
                   verdicts=df.verdict.value_counts().to_dict(), rows=rows), open(f"{out}/replay_compare_w2_de_extras.json", "w"), indent=1, default=str)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 120)
    print(df[["step", "new", "verdict", "detail"]].to_string(index=False))
    print(f"\n{len(df)} pairs: {df.verdict.value_counts().to_dict()}\nwritten {out}")


if __name__ == "__main__":
    main()
