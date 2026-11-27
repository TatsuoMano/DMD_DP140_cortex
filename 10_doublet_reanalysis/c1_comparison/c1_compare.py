#!/usr/bin/env python3
"""C1: old-versus-new comparison of the seven conclusion checks (preregistration 3-4).

Specification: PREREGISTRATION.md section 3-4 and addendum 1 A7, RERUN_PLAN.md section 11
(11-1 verdict form, 11-2 per-item inputs, columns, denominators and missing data, 11-3).

Each item ends as PASS, FAIL or UNEVALUATED.
  UNEVALUATED = an input is missing or the item fails its evaluability rule; it is recorded as
  "impact undetermined" and carries no failure class.
  FAIL carries a proposed failure class from the end of 3-4 ("weakened, direction kept" or
  "direction or main population changed"). The preregistration gives no mechanical rule for the
  class, so the rule used here is written next to each proposal and the author confirms it.
  "Numbers update only" is reported only when all seven items PASS.

Usage
  python3 c1_compare.py --inputs <input table .tsv> --out <new output folder> [--label NAME]

Input table (tab separated, one row per file; '#' lines are comments)
  key      one of the keys in KEYS below
  side     old | new
  path     absolute, or relative to DMD_ROOT (env DMD_ROOT, default: four levels above this file)
  md5      expected md5. Required for every old row (the frozen copy); optional for new rows
  options  'name=value;name=value' (column names and the like, see KEYS)
  note     free text
Old rows must point into a folder whose name starts with 'inputs_frozen' (RERUN_PLAN 11-1).
A missing new file, or a new row that is absent from the table, makes the items that need it
UNEVALUATED. A missing old file, an old md5 mismatch, an old file outside inputs_frozen*, or a
failed check on the frozen old values stops the script (exit 2) without writing verdicts.

Outputs (the folder must not exist yet, or be empty)
  c1_verdicts.tsv       one row per item
  c1_result.json        everything, including inputs with md5 and sha256, versions, script md5
  c1_inputs.tsv         inputs with md5, sha256 and the md5 check
  item2_not_same_direction.tsv, item3_missing_genes.tsv, item4_animal_means.tsv,
  item6_pathways_old.tsv, item6_pathways_new.tsv
  c1_summary.txt        the printed summary
"""
import argparse, csv, datetime, hashlib, json, math, os, platform, sys
from collections import defaultdict
from fractions import Fraction

import numpy as np
import pandas as pd
import scipy
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
DMD_ROOT = os.environ.get("DMD_ROOT", os.path.abspath(os.path.join(HERE, "..", "..", "..")))

# key -> (items, default options)
KEYS = {
    "signature":       ("1, 2", dict(gene_col="gene", set_col="dp140_effect")),
    "cw_full":         ("2, 3", dict(gene_col="gene", lfc_col="avg_log2FC")),
    "cw_repro136":     ("2 (reference)", dict(gene_col="gene", lfc_col="avg_log2FC")),
    "module_cells":    ("4", dict(score_col="CW_Down113", celltype_col="celltype42", animal_col="Sample",
                                  genotype_col="Condition", celltype="PN_L6_Htr2c", ref_score_col="")),
    "down113_set":     ("4", dict()),
    "g3a_summary":     ("4 (old check)", dict(set="CW_Down113")),
    "class_tests_cw":  ("5", dict()),
    "class_tests_pb":  ("5 (reference)", dict(mode="strict_keepU", contrast="mdx23_vs_mdx52 (DP140 step)")),
    "receiver_delta":  ("6", dict(target="PN_L6_Htr2c")),
    "pathway_table":   ("6 (old check)", dict()),
    "regulon_limma":   ("7", dict()),
    "regulon_cw":      ("7 (reference)", dict(contrast="mdx23_vs_mdx52")),
}

DOWN, UP = "DP140_loss_Down", "DP140_loss_Up"
OLD_N136, OLD_NDOWN, OLD_NUP = 136, 113, 23
J_MIN = Fraction(8, 10)                         # item 1
SAME_DIR_MIN = Fraction(95, 100)                 # item 2, on 136
RHO_MIN = 0.95                                   # item 3
MISSING_MAX = Fraction(5, 100)                   # item 3 evaluability (A7): > 5% missing -> UNEVALUATED
ALPHA = 0.05                                     # items 4, 5
MDX23 = ["mdx23_1", "mdx23_2", "mdx23_3", "mdx23_4"]
MDX52 = ["mdx52_1", "mdx52_2", "mdx52_3", "mdx52_4"]
G2_CONTRAST = "Dp140-loss step (mdx23 vs mdx52)"
G2_SETS = ["SynGO", "SynGO_post_only"]
G2_FIVE = ["SFARI", "SynGO", "SynGO_post_only", "GENCC", "G2P_DD"]
CC_KEYS = {"CADM", "GABA-B", "Glutamate"}        # S04: CellChat pathway_name keys
REGULONS = ["Zfp148(+)", "Hivep2(+)"]

WEAK = "weakened, direction kept (limit the claim)"
CHANGED = "direction or main population changed (revise the conclusion)"
UNEV_NOTE = "impact on the conclusion undetermined"


class Abort(Exception):
    pass


def md5sum(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def sha256sum(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def finite(x):
    try:
        return x is not None and math.isfinite(float(x))
    except (TypeError, ValueError):
        return False


def fmt(x, d=6):
    if x is None:
        return "NA"
    if isinstance(x, (bool, np.bool_)):
        return str(bool(x))
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    if isinstance(x, Fraction):
        return f"{x.numerator}/{x.denominator} = {float(x):.{d}g}"
    try:
        return f"{float(x):.{d}g}"
    except (TypeError, ValueError):
        return str(x)


# ---------------------------------------------------------------- input table

def parse_options(s):
    out = {}
    for part in (s or "").split(";"):
        part = part.strip()
        if not part:
            continue
        if "=" not in part:
            raise Abort(f"options: '{part}' is not name=value")
        k, v = part.split("=", 1)
        out[k.strip()] = v.strip()
    return out


def read_input_table(path):
    rows = []
    with open(path, newline="") as fh:
        lines = [l for l in fh if l.strip() and not l.lstrip().startswith("#")]
    rdr = csv.DictReader(lines, delimiter="\t")
    need = {"key", "side", "path", "md5", "options", "note"}
    if not rdr.fieldnames or set(rdr.fieldnames) != need:
        raise Abort(f"input table {path}: columns must be exactly {sorted(need)}, got {rdr.fieldnames}")
    seen = set()
    for r in rdr:
        r = {k: (v or "").strip() for k, v in r.items()}
        if r["key"] not in KEYS:
            raise Abort(f"input table: unknown key '{r['key']}'")
        if r["side"] not in ("old", "new"):
            raise Abort(f"input table: side must be old or new, got '{r['side']}'")
        if (r["key"], r["side"]) in seen:
            raise Abort(f"input table: duplicate row {r['key']}/{r['side']}")
        seen.add((r["key"], r["side"]))
        p = os.path.expandvars(r["path"])
        r["abspath"] = os.path.normpath(p if os.path.isabs(p) else os.path.join(DMD_ROOT, p))
        opts = dict(KEYS[r["key"]][1]); opts.update(parse_options(r["options"]))
        r["opts"] = opts
        rows.append(r)
    return rows


class Inputs:
    def __init__(self, rows):
        self.rows = {(r["key"], r["side"]): r for r in rows}
        self.log = []
        for r in rows:
            exists = os.path.isfile(r["abspath"])
            rec = dict(key=r["key"], side=r["side"], items=KEYS[r["key"]][0], path=r["path"], abspath=r["abspath"],
                       exists=exists, md5=None, sha256=None, md5_expected=r["md5"] or None, md5_match=None,
                       options=r["opts"], note=r["note"])
            if r["side"] == "old":
                parts = r["abspath"].split(os.sep)
                if not any(p.startswith("inputs_frozen") for p in parts[:-1]):
                    raise Abort(f"old input {r['key']} is not inside an inputs_frozen* folder: {r['abspath']}")
                if not r["md5"]:
                    raise Abort(f"old input {r['key']} has no pinned md5")
                if not exists:
                    raise Abort(f"old input {r['key']} is missing: {r['abspath']}")
            if exists:
                rec["md5"] = md5sum(r["abspath"]); rec["sha256"] = sha256sum(r["abspath"])
                if r["md5"]:
                    rec["md5_match"] = rec["md5"] == r["md5"].lower()
                    if not rec["md5_match"]:
                        raise Abort(f"{r['side']} input {r['key']}: md5 {rec['md5']} differs from the pinned {r['md5']}")
            r["rec"] = rec
            self.log.append(rec)

    def get(self, key, side):
        """(path, options) or (None, reason)."""
        r = self.rows.get((key, side))
        if r is None:
            return None, f"no {side} '{key}' row in the input table"
        if not os.path.isfile(r["abspath"]):
            return None, f"{side} '{key}' file not found: {r['abspath']}"
        return r["abspath"], r["opts"]


# ---------------------------------------------------------------- readers

def read_table(path, sep=None, str_cols=()):
    if sep is None:
        sep = "\t" if path.endswith((".tsv", ".tsv.gz", ".txt")) else ","
    # keep gene and label columns as text exactly as written (no 'NA' -> NaN for symbols)
    df = pd.read_csv(path, sep=sep, dtype={c: str for c in str_cols}, keep_default_na=False, na_values=[])
    return df


def to_num(s):
    return pd.to_numeric(s.replace({"": np.nan, "NA": np.nan, "NaN": np.nan, "nan": np.nan, "Inf": np.inf,
                                    "-Inf": -np.inf}), errors="coerce").astype(float)


def num_or_none(x):
    """A finite float, or None (blank, NA, non-numeric, non-finite)."""
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def int_or_none(x):
    v = num_or_none(x)
    return int(v) if v is not None else None


def read_signature(path, o):
    df = read_table(path, str_cols=[o["gene_col"], o["set_col"]])
    for c in (o["gene_col"], o["set_col"]):
        if c not in df.columns:
            return None, f"column '{c}' missing"
    sub = df[df[o["set_col"]].isin([DOWN, UP])]
    if sub[o["gene_col"]].duplicated().any():
        return None, "duplicate gene symbols among the signature genes"
    down = set(sub.loc[sub[o["set_col"]] == DOWN, o["gene_col"]])
    up = set(sub.loc[sub[o["set_col"]] == UP, o["gene_col"]])
    return dict(down=down, up=up, all=down | up, table=df), None


def read_lfc(path, o, require_idents=True):
    """gene -> log2FC oriented as mdx23 vs mdx52 (positive = higher in mdx23)."""
    df = read_table(path, str_cols=[o["gene_col"], "ident.1", "ident.2"])
    for c in (o["gene_col"], o["lfc_col"]):
        if c not in df.columns:
            return None, f"column '{c}' missing"
    sign, orient = 1.0, "no ident columns; taken as mdx23 vs mdx52"
    if "ident.1" in df.columns and "ident.2" in df.columns:
        pairs = set(zip(df["ident.1"], df["ident.2"]))
        if pairs == {("mdx23", "mdx52")}:
            orient = "ident.1 = mdx23, ident.2 = mdx52"
        elif pairs == {("mdx52", "mdx23")}:
            sign, orient = -1.0, "ident.1 = mdx52, ident.2 = mdx23; log2FC negated to mdx23 vs mdx52"
        else:
            return None, f"table is not a single mdx23 vs mdx52 contrast (ident pairs {sorted(pairs)[:3]})"
    elif require_idents:
        orient = "no ident columns; taken as mdx23 vs mdx52 (column name only)"
    g = df[o["gene_col"]]
    if g.duplicated().any():
        return None, f"duplicate gene symbols ({int(g.duplicated().sum())})"
    lfc = to_num(df[o["lfc_col"]].astype(str)) * sign
    meta = dict(orientation=orient, n_rows=len(df))
    for c in ("n_ident.1", "n_ident.2"):
        if c in df.columns and len(df):
            v = pd.unique(df[c])
            meta[c] = int(v[0]) if len(v) == 1 else [int(x) for x in v]
    if sign < 0 and "n_ident.1" in meta:
        meta["n_ident.1"], meta["n_ident.2"] = meta["n_ident.2"], meta["n_ident.1"]
    return (pd.Series(lfc.values, index=g.values), meta), None


# ---------------------------------------------------------------- result container

def item(no, criterion):
    return dict(item=no, criterion=criterion, verdict=None, value=None, threshold=None, detail="",
                fail_class_proposed="", fail_class_rule="", unevaluated_reason="", reference={})


def unevaluated(it, reason):
    it["verdict"] = "UNEVALUATED"; it["unevaluated_reason"] = f"{reason} ({UNEV_NOTE})"
    return it


# ---------------------------------------------------------------- items

def item1(I, old_sig):
    it = item(1, "Jaccard of the new cell-wise signature and the old 136 >= 0.8 (direction ignored)")
    it["threshold"] = ">= 0.8"
    path, o = I.get("signature", "new")
    if path is None:
        return unevaluated(it, o)
    new, err = read_signature(path, o)
    if new is None:
        return unevaluated(it, f"new signature: {err}")
    inter = old_sig["all"] & new["all"]; union = old_sig["all"] | new["all"]
    j = Fraction(len(inter), len(union))       # union >= 136, never 0
    it["value"] = float(j)
    it["detail"] = (f"shared {len(inter)}, union {len(union)}, old {len(old_sig['all'])} "
                    f"(Down {len(old_sig['down'])}, Up {len(old_sig['up'])}), new {len(new['all'])} "
                    f"(Down {len(new['down'])}, Up {len(new['up'])})")
    jd = Fraction(len(old_sig["down"] & new["down"]), max(1, len(old_sig["down"] | new["down"])))
    ju = Fraction(len(old_sig["up"] & new["up"]), max(1, len(old_sig["up"] | new["up"])))
    switched = sorted((old_sig["down"] & new["up"]) | (old_sig["up"] & new["down"]))
    it["reference"] = dict(jaccard_down=float(jd), jaccard_up=float(ju), genes_switching_direction=switched,
                           old_only=len(old_sig["all"] - new["all"]), new_only=len(new["all"] - old_sig["all"]))
    if j >= J_MIN:
        it["verdict"] = "PASS"
    else:
        it["verdict"] = "FAIL"
        weak = bool(new["all"]) and not switched
        it["fail_class_proposed"] = WEAK if weak else CHANGED
        it["fail_class_rule"] = ("weakened when the new signature is not empty and no gene is in the opposite "
                                 f"direction set (here {len(new['all'])} genes, {len(switched)} switched); changed otherwise")
    return it


def item2(I, old_sig, outdir):
    it = item(2, "At least 95% of the old 136 keep their direction in the new cell-wise mdx23 vs mdx52 table "
                 "(denominator 136; missing, NA, non-finite or 0 count as not the same)")
    need = math.ceil(Fraction(95, 100) * OLD_N136)
    it["threshold"] = f">= {need}/136"
    path, o = I.get("cw_full", "new")
    if path is None:
        return unevaluated(it, o), None
    res, err = read_lfc(path, o)
    if res is None:
        return unevaluated(it, f"new cw_full: {err}"), None
    lfc, meta = res
    rows, same = [], 0
    for g in sorted(old_sig["all"]):
        exp = 1 if g in old_sig["down"] else -1
        v = lfc.get(g, None)
        if v is None:
            status = "missing"
        elif not math.isfinite(v):
            status = "NA or non-finite"
        elif v == 0:
            status = "zero"
        elif (v > 0) == (exp > 0):
            status = "same"
        else:
            status = "opposite"
        same += status == "same"
        rows.append(dict(gene=g, old_set=DOWN if exp > 0 else UP, expected_sign="+" if exp > 0 else "-",
                         new_log2FC=v, status=status))
    frac = Fraction(same, OLD_N136)
    it["value"] = float(frac)
    present = [r for r in rows if r["status"] in ("same", "opposite")]
    it["detail"] = (f"same {same}/136; opposite {sum(r['status'] == 'opposite' for r in rows)}, "
                    f"missing {sum(r['status'] == 'missing' for r in rows)}, "
                    f"NA/non-finite {sum(r['status'] == 'NA or non-finite' for r in rows)}, "
                    f"zero {sum(r['status'] == 'zero' for r in rows)}; {meta['orientation']}")
    it["reference"] = dict(same_over_present=(f"{same}/{len(present)}" if present else "0/0"),
                           down_same=sum(r["status"] == "same" and r["old_set"] == DOWN for r in rows),
                           up_same=sum(r["status"] == "same" and r["old_set"] == UP for r in rows),
                           n_nuclei=dict((k, meta[k]) for k in ("n_ident.1", "n_ident.2") if k in meta))
    pd.DataFrame([r for r in rows if r["status"] != "same"],
                 columns=["gene", "old_set", "expected_sign", "new_log2FC", "status"]).to_csv(
        os.path.join(outdir, "item2_not_same_direction.tsv"), sep="\t", index=False)
    # optional reference: the same count from the sv1 136 reproduction table
    p2, o2 = I.get("cw_repro136", "new")
    if p2 is not None:
        r2, e2 = read_lfc(p2, o2, require_idents=False)
        if r2 is not None:
            l2 = r2[0]
            s2 = sum(1 for g in old_sig["all"] if g in l2.index and math.isfinite(l2[g]) and l2[g] != 0
                     and (l2[g] > 0) == (g in old_sig["down"]))
            it["reference"]["same_from_sv1_repro136"] = f"{s2}/136"
    if same >= need:
        it["verdict"] = "PASS"
    else:
        it["verdict"] = "FAIL"
        down_mean = np.mean([r["new_log2FC"] for r in present if r["old_set"] == DOWN]) if any(
            r["old_set"] == DOWN for r in present) else float("nan")
        up_mean = np.mean([r["new_log2FC"] for r in present if r["old_set"] == UP]) if any(
            r["old_set"] == UP for r in present) else float("nan")
        weak = finite(down_mean) and finite(up_mean) and down_mean > 0 and up_mean < 0
        it["fail_class_proposed"] = WEAK if weak else CHANGED
        it["fail_class_rule"] = ("weakened when the mean new log2FC of the old Down genes is > 0 and that of the "
                                 f"old Up genes is < 0 (here {fmt(down_mean)} and {fmt(up_mean)}); otherwise changed")
    return it, lfc


def item3(I, outdir):
    it = item(3, "Spearman rho of genome-wide log2FC (mdx23 vs mdx52, PN_L6_Htr2c), old vs new, >= 0.95; "
                 "universe = genes with finite old log2FC; > 5% of them missing in the new table -> UNEVALUATED")
    it["threshold"] = ">= 0.95 (evaluable when missing <= 5% of the old universe)"
    po, oo = I.get("cw_full", "old")
    old, err = read_lfc(po, oo)
    if old is None:
        raise Abort(f"old cw_full: {err}")
    old_l = old[0]
    uni = old_l[np.isfinite(old_l.values)]
    U = len(uni)
    path, o = I.get("cw_full", "new")
    if path is None:
        return unevaluated(it, o)
    res, err = read_lfc(path, o)
    if res is None:
        return unevaluated(it, f"new cw_full: {err}")
    new_l = res[0]
    nv = new_l.reindex(uni.index)
    miss_mask = ~np.isfinite(nv.values.astype(float))
    M = int(miss_mask.sum())
    miss = pd.DataFrame(dict(gene=uni.index[miss_mask], old_log2FC=uni.values[miss_mask],
                             new_status=["absent" if g not in new_l.index else "NA or non-finite"
                                         for g in uni.index[miss_mask]]))
    miss.to_csv(os.path.join(outdir, "item3_missing_genes.tsv"), sep="\t", index=False)
    mf = Fraction(M, U)
    it["reference"] = dict(U=U, M=M, missing_fraction=float(mf), new_genes_outside_old_universe=int(
        (~new_l.index.isin(uni.index)).sum()), orientation_new=res[1]["orientation"])
    if mf > MISSING_MAX:
        it["detail"] = f"missing {M} of {U} old-universe genes ({float(mf):.4%}) > 5%"
        return unevaluated(it, f"{M}/{U} = {float(mf):.4%} of the old universe missing in the new table (> 5%)")
    keep = ~miss_mask
    x = uni.values[keep]; y = nv.values[keep].astype(float)
    if len(x) < 3:
        return unevaluated(it, "fewer than 3 genes to correlate")
    rho = float(stats.spearmanr(x, y).statistic)
    if not math.isfinite(rho):
        return unevaluated(it, "rho is not finite (constant ranks)")
    it["value"] = rho
    it["detail"] = f"rho over {len(x)} genes; missing {M}/{U} ({float(mf):.4%})"
    it["reference"]["pearson_r"] = float(np.corrcoef(x, y)[0, 1])
    if rho >= RHO_MIN:
        it["verdict"] = "PASS"
    else:
        it["verdict"] = "FAIL"
        it["fail_class_proposed"] = WEAK if rho > 0 else CHANGED
        it["fail_class_rule"] = "weakened when rho > 0; changed when rho <= 0"
    return it


def animal_means(path, o):
    """Per-animal means of the judged score column (required, with the cell-type, animal and genotype columns) and of the
    optional reference column (audit F07: the new-signature score is a reference; its absence never blocks the item).
    Returns (table, error, note on the reference column)."""
    cols = [o["score_col"], o["celltype_col"], o["animal_col"], o["genotype_col"]]
    head = pd.read_csv(path, nrows=0).columns
    for c in cols:
        if c not in head:
            return None, f"column '{c}' missing", None
    ref_col, ref_note = o.get("ref_score_col") or None, None
    if ref_col and ref_col not in head:
        ref_note = f"reference column '{ref_col}' missing: no reference evaluation"
        ref_col = None
    df = pd.read_csv(path, usecols=cols + ([ref_col] if ref_col else []), dtype={o["celltype_col"]: str, o["animal_col"]: str,
                                               o["genotype_col"]: str}, keep_default_na=False, na_values=[])
    pn = df[df[o["celltype_col"]] == o["celltype"]]
    out = []
    for a in MDX23 + MDX52:
        sub = pn[pn[o["animal_col"]] == a]
        g = sorted(set(sub[o["genotype_col"]]))
        sc = to_num(sub[o["score_col"]].astype(str)).values
        ref = (to_num(sub[ref_col].astype(str)).values if ref_col else None)
        out.append(dict(animal=a, genotype_in_table=",".join(g), n_nuclei=len(sub),
                        mean_score=(float(np.mean(sc)) if len(sc) else float("nan")),
                        mean_ref_score=(float(np.mean(ref)) if ref is not None and len(ref) else float("nan"))))
    return pd.DataFrame(out), None, ref_note


def welch(tab, col):
    a = tab.loc[tab.animal.isin(MDX23), col].to_numpy(float)
    b = tab.loc[tab.animal.isin(MDX52), col].to_numpy(float)
    t = stats.ttest_ind(a, b, equal_var=False)
    return float(a.mean()), float(b.mean()), float(t.statistic), float(t.pvalue)


def item4(I, outdir):
    it = item(4, "Old Down-113 module, animal level (PN_L6_Htr2c mean per animal, animals weighted equally): "
                 "mdx52 < mdx23 and two-sided Welch p < 0.05")
    it["threshold"] = "mean mdx52 < mean mdx23 and Welch p < 0.05"
    # frozen set and old check
    ps, _ = I.get("down113_set", "old")
    old_set = [l.strip() for l in open(ps) if l.strip()]
    if len(old_set) != OLD_NDOWN or len(set(old_set)) != OLD_NDOWN:
        raise Abort(f"old Down-113 set holds {len(old_set)} lines / {len(set(old_set))} genes")
    po, oo = I.get("module_cells", "old")
    old_tab, err, _ = animal_means(po, oo)
    if old_tab is None:
        raise Abort(f"old module_cells: {err}")
    om23, om52, ot, op = welch(old_tab, "mean_score")
    pg, og = I.get("g3a_summary", "old")
    if pg is not None:
        g3 = read_table(pg, str_cols=["set"])
        r = g3[g3["set"] == og["set"]]
        if len(r) != 1 or abs(float(r["welch_p_23_vs_52"].iloc[0]) - op) > 1e-9:
            raise Abort(f"old module check: Welch p {op} does not reproduce G3a {r['welch_p_23_vs_52'].tolist()}")
    it["reference"]["old"] = dict(mean_mdx23=om23, mean_mdx52=om52, welch_t=ot, welch_p=op)
    # the set used for the new scoring must be the frozen one
    pn_, on_ = I.get("down113_set", "new")
    if pn_ is None:
        return unevaluated(it, f"gene set used for the new old-set scoring not given ({on_})")
    new_set = [l.strip() for l in open(pn_) if l.strip()]
    if set(new_set) != set(old_set) or len(new_set) != len(set(new_set)):
        return unevaluated(it, f"the new scoring used a set that differs from the frozen Down-113 "
                               f"({len(set(new_set) - set(old_set))} added, {len(set(old_set) - set(new_set))} removed)")
    path, o = I.get("module_cells", "new")
    if path is None:
        return unevaluated(it, o)
    tab, err, ref_note = animal_means(path, o)
    if tab is None:
        return unevaluated(it, f"new module_cells: {err}")
    tab.to_csv(os.path.join(outdir, "item4_animal_means.tsv"), sep="\t", index=False)
    bad = []
    for _, r in tab.iterrows():
        if r.n_nuclei == 0:
            bad.append(f"{r.animal}: no {o['celltype']} nuclei")
        elif r.genotype_in_table != r.animal.split("_")[0]:
            bad.append(f"{r.animal}: genotype column '{r.genotype_in_table}'")
        elif not math.isfinite(r.mean_score):
            bad.append(f"{r.animal}: non-finite mean score")
    if bad:
        return unevaluated(it, "; ".join(bad))
    m23, m52, t, p = welch(tab, "mean_score")
    if not (math.isfinite(t) and math.isfinite(p)):
        return unevaluated(it, "Welch statistic not finite (no variance)")
    it["value"] = p
    it["detail"] = (f"mean mdx23 {fmt(m23)}, mean mdx52 {fmt(m52)}, Welch t {fmt(t)}, p {fmt(p)}; nuclei per animal "
                    + ", ".join(f"{a} {n}" for a, n in zip(tab.animal, tab.n_nuclei)))
    if o.get("ref_score_col"):   # reference only (audit F07): a missing or non-finite column is recorded, never judged
        if ref_note:
            it["reference"]["new_signature_score"] = dict(column=o["ref_score_col"], status=ref_note)
        elif not np.isfinite(tab.mean_ref_score.to_numpy(float)).all():
            it["reference"]["new_signature_score"] = dict(
                column=o["ref_score_col"], status="reference score not finite in some animal (e.g. an empty new set, "
                                                  "L06/L07 'not scorable: empty set'): no reference evaluation")
        else:
            rm23, rm52, rt, rp = welch(tab, "mean_ref_score")
            it["reference"]["new_signature_score"] = dict(column=o["ref_score_col"], mean_mdx23=rm23, mean_mdx52=rm52,
                                                          welch_t=rt, welch_p=rp)
    if m52 < m23 and p < ALPHA:
        it["verdict"] = "PASS"
    else:
        it["verdict"] = "FAIL"
        it["fail_class_proposed"] = WEAK if m52 < m23 else CHANGED
        it["fail_class_rule"] = "weakened when mean mdx52 < mean mdx23 but p >= 0.05; changed when mean mdx52 >= mean mdx23"
    return it


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n); out[o] = np.minimum(q, 1); return out


def g2_rows(path):
    df = read_table(path, str_cols=["setting", "contrast", "set", "mode"])
    need = ["setting", "contrast", "set", "ranksum_p_two_sided", "matched_p_one_sided", "BH_q_5classes",
            "mean_stat_in", "mean_stat_out", "matched_shift", "universe", "n_in"]
    miss = [c for c in need if c not in df.columns]
    if miss:
        return None, f"columns missing: {miss}"
    df = df[(df.setting == "main") & (df.contrast == G2_CONTRAST)].copy()
    for c in need[3:]:   # audit F06: numbers through to_num() (blank and literal NA become NaN) before any finiteness check
        df[c] = to_num(df[c])
    return df, None


def item5(I):
    it = item(5, "SynGO and postsynaptic SynGO lower in mdx52, cell-wise class test (setting main, Dp140-loss step): "
                 "two-sided rank-sum p < 0.05 (unadjusted) and matched one-sided p with 5-class BH q < 0.05, "
                 "direction mean_stat_in > mean_stat_out and matched_shift > 0")
    it["threshold"] = "both classes: ranksum p < 0.05, BH q < 0.05, direction lower in mdx52"
    po, _ = I.get("class_tests_cw", "old")
    old, err = g2_rows(po)
    if old is None:
        raise Abort(f"old class_tests_cw: {err}")
    ref = {}
    for side in ("old", "new"):
        pp, op = I.get("class_tests_pb", side)
        if pp is None:
            continue
        a = read_table(pp, str_cols=["mode", "contrast", "set"])
        a = a[(a["mode"] == op["mode"]) & (a.contrast == op["contrast"]) & (a.set.isin(G2_SETS))]
        ref[f"animal_level_{side}"] = {r.set: dict(ranksum_p=num_or_none(r.ranksum_p), matched_shift=num_or_none(r.matched_shift),
                                                   matched_p=num_or_none(r.matched_p), universe=int_or_none(r.universe),
                                                   n_in=int_or_none(r.n_in))
                                       for r in a.itertuples()}
    ref["cell_wise_old"] = {r.set: dict(ranksum_p=r.ranksum_p_two_sided, BH_q=r.BH_q_5classes,
                                        matched_shift=r.matched_shift, universe=int_or_none(r.universe), n_in=int_or_none(r.n_in))
                            for r in old[old.set.isin(G2_SETS)].itertuples()}
    it["reference"] = ref
    path, o = I.get("class_tests_cw", "new")
    if path is None:
        return unevaluated(it, o)
    new, err = g2_rows(path)
    if new is None:
        return unevaluated(it, f"new class_tests_cw: {err}")
    five = new[new.set.isin(G2_FIVE)]
    # the 5-class BH is recomputed as a reference only when every value it needs is there (audit F06)
    if sorted(five.set) != sorted(G2_FIVE):
        it["reference"]["bh_recomputed"] = f"not recomputed: the 5 classes are not all present ({sorted(five.set)})"
    elif not (np.isfinite(five.matched_p_one_sided.to_numpy(float)).all() and np.isfinite(five.BH_q_5classes.to_numpy(float)).all()):
        it["reference"]["bh_recomputed"] = "not recomputed: a matched p or a BH q of the 5 classes is missing or non-finite"
    else:
        q_re = bh(five.matched_p_one_sided.to_numpy(float))
        it["reference"]["bh_recomputed_max_abs_diff"] = float(np.max(np.abs(q_re - five.BH_q_5classes.to_numpy(float))))
    per, bad = {}, []
    for s in G2_SETS:
        r = new[new.set == s]
        if len(r) != 1:
            bad.append(f"{s}: {len(r)} rows")
            continue
        r = r.iloc[0]
        vals = {c: r[c] for c in ("ranksum_p_two_sided", "matched_p_one_sided", "BH_q_5classes", "mean_stat_in",
                                  "mean_stat_out", "matched_shift")}
        nonfin = [c for c, v in vals.items() if not finite(v)]
        if nonfin:
            bad.append(f"{s}: missing or non-finite {', '.join(nonfin)}")
            continue
        vals = {k: float(v) for k, v in vals.items()}
        vals["universe"], vals["n_in"] = int_or_none(r.universe), int_or_none(r.n_in)
        vals["direction_ok"] = vals["mean_stat_in"] > vals["mean_stat_out"] and vals["matched_shift"] > 0
        vals["pass"] = vals["ranksum_p_two_sided"] < ALPHA and vals["BH_q_5classes"] < ALPHA and vals["direction_ok"]
        per[s] = vals
    it["reference"]["cell_wise_new"] = per
    if bad:
        return unevaluated(it, "; ".join(bad))
    it["value"] = max(max(v["ranksum_p_two_sided"], v["BH_q_5classes"]) for v in per.values())
    it["detail"] = "; ".join(f"{s}: ranksum p {fmt(v['ranksum_p_two_sided'])}, BH q {fmt(v['BH_q_5classes'])}, "
                             f"shift {fmt(v['matched_shift'])}, in {fmt(v['mean_stat_in'])} vs out {fmt(v['mean_stat_out'])}"
                             for s, v in per.items())
    if all(v["pass"] for v in per.values()):
        it["verdict"] = "PASS"
    else:
        it["verdict"] = "FAIL"
        weak = all(v["direction_ok"] for v in per.values())
        it["fail_class_proposed"] = WEAK if weak else CHANGED
        it["fail_class_rule"] = ("weakened when both classes keep the direction (mean_stat_in > mean_stat_out and "
                                 "matched_shift > 0) but a p or q is >= 0.05; changed otherwise")
    return it


def num_cc(x):
    # as L15_cellchat_pathway_table.py num(): float, NaN and text -> None
    try:
        v = float(x); return None if math.isnan(v) else v
    except (TypeError, ValueError):
        return None


def pathway_table(path, o):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    need = {"ligand", "receptor", "source", "target", "pathway_name", "delta52", "delta23"}
    if not rows or not need <= set(rows[0].keys()):
        return None, f"columns missing or table empty (need {sorted(need)})"
    targets = sorted({r["target"] for r in rows})
    rows = [r for r in rows if r["target"] == o["target"]]
    joint = [r for r in rows if num_cc(r["delta52"]) is not None and num_cc(r["delta23"]) is not None]
    by = defaultdict(list)
    for r in joint:
        by[r["pathway_name"]].append((num_cc(r["delta52"]), num_cc(r["delta23"])))
    tab = []
    for p, v in by.items():
        m52 = sum(a for a, b in v) / len(v); m23 = sum(b for a, b in v) / len(v)   # same arithmetic as L15
        tab.append(dict(pathway=p, n_joint=len(v), mean_d23=m23, mean_d52=m52,
                        abs_contrast=abs(m52) - abs(m23), signed_diff=m52 - m23))
    tab.sort(key=lambda t: -t["abs_contrast"])
    for i, t in enumerate(tab):
        t["rank_abs"] = i + 1
    for i, t in enumerate(sorted(tab, key=lambda t: t["signed_diff"])):
        t["rank_signed"] = i + 1
    meta = dict(n_rows_target=len(rows), n_joint=len(joint), targets_in_table=targets,
                sources=sorted({r["source"] for r in rows}))
    return (tab, meta), None


def top3(tab):
    """(set, tie_at_3) using the unrounded abs_contrast."""
    s = {t["pathway"] for t in tab[:3]}
    tie = len(tab) > 3 and tab[2]["abs_contrast"] == tab[3]["abs_contrast"]
    return s, tie


def write_pathways(tab, path):
    cols = ["rank_abs", "rank_signed", "pathway", "n_joint", "mean_d23", "mean_d52", "abs_contrast", "signed_diff"]
    pd.DataFrame(tab, columns=cols).to_csv(path, sep="\t", index=False, float_format="%.17g")


def item6(I, outdir):
    it = item(6, "CellChat top-3 pathways onto PN_L6_Htr2c by unrounded Dp140-specificity |mean d52| - |mean d23| "
                 "(jointly scored interactions) equal {CADM, GABA-B, Glutamate}; tie at rank 3 -> UNEVALUATED")
    it["threshold"] = "top-3 set == {CADM, GABA-B, Glutamate}"
    po, oo = I.get("receiver_delta", "old")
    old, err = pathway_table(po, oo)
    if old is None:
        raise Abort(f"old receiver_delta: {err}")
    otab, ometa = old
    os_, otie = top3(otab)
    if os_ != CC_KEYS or otie:
        raise Abort(f"old CellChat top 3 {sorted(os_)} (tie {otie}) is not {sorted(CC_KEYS)}")
    write_pathways(otab, os.path.join(outdir, "item6_pathways_old.tsv"))
    pt, _ = I.get("pathway_table", "old")
    if pt is not None:   # the frozen L15 table holds %.6g values; ranks and rounded values must agree
        l15 = read_table(pt, str_cols=["pathway"])
        mine = {t["pathway"]: t for t in otab}
        for r in l15.itertuples():
            t = mine.get(r.pathway)
            if t is None or t["rank_abs"] != r.rank_abs or t["rank_signed"] != r.rank_signed or t["n_joint"] != r.n_joint:
                raise Abort(f"old CellChat recompute differs from the frozen L15 table at {r.pathway}")
            for c in ("mean_d23", "mean_d52", "abs_contrast", "signed_diff"):
                if f"{t[c]:.6g}" != f"{float(getattr(r, c)):.6g}":
                    raise Abort(f"old CellChat recompute differs from L15 at {r.pathway} {c}")
        if len(l15) != len(otab):
            raise Abort("old CellChat recompute and the L15 table hold different numbers of pathways")
    it["reference"]["old_top5"] = [(t["pathway"], t["abs_contrast"]) for t in otab[:5]]
    path, o = I.get("receiver_delta", "new")
    if path is None:
        return unevaluated(it, o)
    new, err = pathway_table(path, o)
    if new is None:
        return unevaluated(it, f"new receiver_delta: {err}")
    ntab, nmeta = new
    write_pathways(ntab, os.path.join(outdir, "item6_pathways_new.tsv"))
    it["reference"].update(new_top5=[(t["pathway"], t["abs_contrast"]) for t in ntab[:5]],
                           new_top3_by_signed_diff=[t["pathway"] for t in sorted(ntab, key=lambda t: t["signed_diff"])[:3]],
                           sources_old=ometa["sources"], sources_new=nmeta["sources"],
                           sources_dropped=sorted(set(ometa["sources"]) - set(nmeta["sources"])),
                           sources_added=sorted(set(nmeta["sources"]) - set(ometa["sources"])),
                           n_joint_old=ometa["n_joint"], n_joint_new=nmeta["n_joint"])
    if not ntab:
        return unevaluated(it, "no jointly scored interaction onto the target")
    if any(not math.isfinite(t["abs_contrast"]) for t in ntab[:4]):
        return unevaluated(it, "non-finite Dp140-specificity among the top 4")
    ns, ntie = top3(ntab)
    it["value"] = ", ".join(t["pathway"] for t in ntab[:3])
    it["detail"] = ("new top 4: " + "; ".join(f"{t['pathway']} {t['abs_contrast']!r}" for t in ntab[:4]))
    if ntie:
        return unevaluated(it, f"rank 3 and rank 4 tie at {ntab[2]['abs_contrast']!r} "
                               f"({ntab[2]['pathway']}, {ntab[3]['pathway']})")
    if ns == CC_KEYS:
        it["verdict"] = "PASS"
    else:
        it["verdict"] = "FAIL"
        T = {t["pathway"]: t for t in ntab}
        weak = all(k in T and T[k]["abs_contrast"] > 0 and T[k]["mean_d52"] < 0 for k in CC_KEYS)
        it["fail_class_proposed"] = WEAK if weak else CHANGED
        it["fail_class_rule"] = ("weakened when CADM, GABA-B and Glutamate are all still scored with "
                                 "Dp140-specificity > 0 and mean d52 < 0; changed otherwise")
    return it


def regulon_rows(path, value_col):
    df = read_table(path, str_cols=["regulon"])
    if "regulon" not in df.columns or value_col not in df.columns:
        return None, f"columns 'regulon' or '{value_col}' missing"
    for c in ("logFC", "t", "P.Value", "adj.P.Val", "mean_diff", "wilcox_p"):   # audit F06: to_num() before any check
        if c in df.columns:
            df[c] = to_num(df[c])
    return df, None


def item7(I):
    it = item(7, "Zfp148 and Hivep2 regulons keep the sign of the animal-level AUCell limma logFC (mdx23 - mdx52)")
    it["threshold"] = "sign(new logFC) == sign(old logFC) for both"
    po, _ = I.get("regulon_limma", "old")
    old, err = regulon_rows(po, "logFC")
    if old is None:
        raise Abort(f"old regulon_limma: {err}")
    osign = {}
    for g in REGULONS:
        r = old[old.regulon == g]
        if len(r) != 1 or not finite(r.logFC.iloc[0]) or float(r.logFC.iloc[0]) == 0:
            raise Abort(f"old regulon_limma: {g} not a single finite non-zero row")
        osign[g] = float(r.logFC.iloc[0])
    ref = dict(old_logFC=osign)
    for side in ("old", "new"):
        pc, oc = I.get("regulon_cw", side)
        if pc is None:
            continue
        c = read_table(pc, str_cols=["regulon", "contrast"])
        c = c[(c.contrast == oc["contrast"]) & (c.regulon.isin(REGULONS))]
        ref[f"cell_wise_{side}"] = {r.regulon: dict(mean_diff=num_or_none(r.mean_diff), wilcox_p=num_or_none(r.wilcox_p),
                                                    sign_same_as_old_animal=(None if num_or_none(r.mean_diff) is None else
                                                                             bool(np.sign(float(r.mean_diff)) == np.sign(osign[r.regulon]))))
                                    for r in c.itertuples()}
    it["reference"] = ref
    path, o = I.get("regulon_limma", "new")
    if path is None:
        return unevaluated(it, o)
    new, err = regulon_rows(path, "logFC")
    if new is None:
        return unevaluated(it, f"new regulon_limma: {err}")
    per, bad = {}, []
    for g in REGULONS:
        r = new[new.regulon == g]
        if len(r) != 1:
            bad.append(f"{g}: {len(r)} rows"); continue
        v = r.logFC.iloc[0]
        if not finite(v) or float(v) == 0:
            bad.append(f"{g}: logFC {v!r} is 0 or non-finite"); continue
        v = float(v)
        # the reference P.Value is not needed for the sign judgement (audit F06): a blank or NA value is recorded as such
        pv = num_or_none(r["P.Value"].iloc[0]) if "P.Value" in r.columns else None
        per[g] = dict(old=osign[g], new=v, same=(v > 0) == (osign[g] > 0),
                      **{"P.Value": pv if pv is not None else "no reference value"})
    it["reference"]["new"] = per
    if bad:
        return unevaluated(it, "; ".join(bad) + ("; evaluable: " + ", ".join(
            f"{g} {'same' if v['same'] else 'flipped'}" for g, v in per.items()) if per else ""))
    it["value"] = ", ".join(f"{g} {fmt(v['new'])}" for g, v in per.items())
    it["detail"] = "; ".join(f"{g}: old {fmt(v['old'])}, new {fmt(v['new'])}" for g, v in per.items())
    if all(v["same"] for v in per.values()):
        it["verdict"] = "PASS"
    else:
        it["verdict"] = "FAIL"
        it["fail_class_proposed"] = CHANGED
        it["fail_class_rule"] = "the item fails only by a sign change, which is a change of direction"
    return it


# ---------------------------------------------------------------- main

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--inputs", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--label", default="")
    a = ap.parse_args(argv)
    out = os.path.abspath(a.out)
    if os.path.exists(out) and (not os.path.isdir(out) or os.listdir(out)):
        print(f"c1: refusing to write into a non-empty or non-folder output: {out}", file=sys.stderr)
        return 2
    try:
        I = Inputs(read_input_table(a.inputs))
        # frozen old signature, checked against the preregistered definition
        ps, os_ = I.get("signature", "old")
        if ps is None:
            raise Abort(os_)
        old_sig, err = read_signature(ps, os_)
        if old_sig is None:
            raise Abort(f"old signature: {err}")
        t = old_sig["table"]
        lf = to_num(t[t[os_["set_col"]].isin([DOWN, UP])]["avg_log2FC"].astype(str))
        st = t[t[os_["set_col"]].isin([DOWN, UP])][os_["set_col"]]
        if (len(old_sig["down"]), len(old_sig["up"])) != (OLD_NDOWN, OLD_NUP) or old_sig["down"] & old_sig["up"]:
            raise Abort(f"old signature holds Down {len(old_sig['down'])} and Up {len(old_sig['up'])}, not 113 and 23")
        if not ((lf[st == DOWN] > 0).all() and (lf[st == UP] < 0).all()):
            raise Abort("old signature: Down genes must have log2FC > 0 and Up genes < 0 (mdx23 vs mdx52)")
        po, oo = I.get("cw_full", "old")
        if po is None:
            raise Abort(oo)
        ol, err = read_lfc(po, oo)
        if ol is None:
            raise Abort(f"old cw_full: {err}")
        chk = sum(1 for g in old_sig["all"] if g in ol[0].index and ol[0][g] != 0 and (ol[0][g] > 0) == (g in old_sig["down"]))
        if chk != OLD_N136:
            raise Abort(f"old cw_full reproduces the direction of only {chk}/136 old genes")
        for k in ("module_cells", "down113_set", "class_tests_cw", "receiver_delta", "regulon_limma"):
            p, why = I.get(k, "old")
            if p is None:
                raise Abort(why)
        os.makedirs(out, exist_ok=True)
        items = [item1(I, old_sig)]
        i2, _ = item2(I, old_sig, out)
        items += [i2, item3(I, out), item4(I, out), item5(I), item6(I, out), item7(I)]
    except Abort as e:
        print(f"c1: STOP: {e}", file=sys.stderr)
        return 2

    n_pass = sum(i["verdict"] == "PASS" for i in items)
    n_fail = sum(i["verdict"] == "FAIL" for i in items)
    n_unev = sum(i["verdict"] == "UNEVALUATED" for i in items)
    if n_pass == 7:
        overall = "NUMBERS_UPDATE_ONLY"
    else:
        overall = "NOT_NUMBERS_UPDATE_ONLY"
    overall_text = {
        "NUMBERS_UPDATE_ONLY": "all seven items PASS: numbers update only",
        "NOT_NUMBERS_UPDATE_ONLY": (f"{n_fail} FAIL, {n_unev} UNEVALUATED ({UNEV_NOTE} for those): "
                                    "not a numbers-only update"),
    }[overall]

    me = os.path.abspath(__file__)
    res = dict(label=a.label, overall=overall, overall_text=overall_text, n_pass=n_pass, n_fail=n_fail,
               n_unevaluated=n_unev, items=items, inputs=I.log,
               script=dict(path=me, md5=md5sum(me)), input_table=dict(path=os.path.abspath(a.inputs), md5=md5sum(a.inputs)),
               run=dict(time_jst=datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=9))).isoformat(timespec="seconds"),
                        python=platform.python_version(), pandas=pd.__version__, numpy=np.__version__, scipy=scipy.__version__,
                        host=platform.node(), argv=sys.argv if argv is None else argv),
               notes=["Old and new share most nuclei; differences in p values are not a separate test (RERUN_PLAN 8).",
                      "fail_class_proposed follows the rule in fail_class_rule; the preregistration gives no mechanical "
                      "rule, so the author confirms the class."])

    def conv(x):
        if isinstance(x, (np.integer,)): return int(x)
        if isinstance(x, (np.floating,)): return float(x)
        if isinstance(x, (np.bool_,)): return bool(x)
        if isinstance(x, Fraction): return float(x)
        if isinstance(x, set): return sorted(x)
        raise TypeError(type(x))
    with open(os.path.join(out, "c1_result.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=conv, allow_nan=True)
    cols = ["item", "verdict", "value", "threshold", "criterion", "detail", "unevaluated_reason",
            "fail_class_proposed", "fail_class_rule"]
    vt = pd.DataFrame([{c: i[c] for c in cols} for i in items])
    vt["reference"] = [json.dumps(i["reference"], default=conv) for i in items]
    vt.to_csv(os.path.join(out, "c1_verdicts.tsv"), sep="\t", index=False)
    pd.DataFrame([{k: (json.dumps(v) if isinstance(v, dict) else v) for k, v in r.items()} for r in I.log]).to_csv(
        os.path.join(out, "c1_inputs.tsv"), sep="\t", index=False)
    lines = [f"C1 comparison {a.label}".rstrip(), f"overall: {overall} ({overall_text})"]
    for i in items:
        s = f"  item {i['item']}: {i['verdict']:<11} value {fmt(i['value']) if not isinstance(i['value'], str) else i['value']}"
        if i["verdict"] == "UNEVALUATED":
            s += f" | {i['unevaluated_reason']}"
        elif i["verdict"] == "FAIL":
            s += f" | {i['fail_class_proposed']} [rule: {i['fail_class_rule']}]"
        lines.append(s)
        if i["detail"]:
            lines.append(f"      {i['detail']}")
    txt = "\n".join(lines) + "\n"
    open(os.path.join(out, "c1_summary.txt"), "w").write(txt)
    print(txt, end="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
