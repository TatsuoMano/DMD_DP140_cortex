#!/usr/bin/env python3
"""Tests for c1_compare.py.

(1) the frozen old inputs given as both old and new must PASS on all seven items;
(2) perturbed copies of the new side must give FAIL or UNEVALUATED as RERUN_PLAN 11 and addendum A7 say
    (sign flips, 6% and boundary 5% missing genes, removed tables, ties at CellChat rank 3, and others);
(3) setup errors (old md5, old file outside inputs_frozen*, pinned new md5, non-empty output) stop with exit 2.

Perturbed inputs are generated deterministically into --work (default ~/Library/Caches/dmd_c1_tests/work,
outside Dropbox, regenerated on every run); run outputs and test_results.tsv go to tests/runs/ next to this file.
Usage: python3 run_tests.py [--work DIR]
"""
import argparse, csv, hashlib, json, os, shutil, subprocess, sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
C1 = os.path.abspath(os.path.join(HERE, ".."))
SCRIPT = os.path.join(C1, "c1_compare.py")
FROZEN = os.path.join(C1, "inputs_frozen_old")
RUNS = os.path.join(HERE, "runs")
DOWN, UP = "DP140_loss_Down", "DP140_loss_Up"

OLD = {  # key -> (file, options)
    "signature": ("F3_v5_DP140_effect_136.csv", ""),
    "cw_full": ("cw_full_mdx23_vs_mdx52.csv", ""),
    "cw_repro136": ("sv1_repro_136_genewise.csv", ""),
    "module_cells": ("per_cell_modules_all_celltypes.csv", "score_col=CW_Down113;celltype_col=celltype42"),
    "down113_set": ("CW_Down113.txt", ""),
    "g3a_summary": ("G3a_pn_per_animal_summary.tsv", "set=CW_Down113"),
    "class_tests_cw": ("G2_class_tests_all.tsv", ""),
    "class_tests_pb": ("class_tests_A_matched_draws20000.tsv", ""),
    "receiver_delta": ("PN_receiver_delta_tables.csv", ""),
    "pathway_table": ("L15_cellchat_pathway_table.tsv", ""),
    "regulon_limma": ("F6_limma_dp140_regulon_stats.csv", ""),
    "regulon_cw": ("G11a_regulon_cellwise_candidates13.tsv", ""),
}
NEW_KEYS = [k for k in OLD if k not in ("g3a_summary", "pathway_table")]


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def fz(k):
    return os.path.join(FROZEN, OLD[k][0])


def table(path, new=None, old_over=None, drop=()):
    """Write an input table. new: key -> (path, options, md5) overrides; drop: new keys left out."""
    new = new or {}; old_over = old_over or {}
    with open(path, "w") as fh:
        fh.write("key\tside\tpath\tmd5\toptions\tnote\n")
        for k, (f, o) in OLD.items():
            p, m = old_over.get(k, (fz(k), md5(fz(k))))
            fh.write(f"{k}\told\t{p}\t{m}\t{o}\t\n")
        for k in NEW_KEYS:
            if k in drop:
                continue
            p, o, m = new.get(k, (fz(k), OLD[k][1], ""))
            fh.write(f"{k}\tnew\t{p}\t{m}\t{o}\t\n")
    return path


def run(case, inputs, out=None):
    out = out or os.path.join(RUNS, case)
    r = subprocess.run([sys.executable, SCRIPT, "--inputs", inputs, "--out", out, "--label", case],
                       capture_output=True, text=True)
    res = None
    if r.returncode == 0:
        res = json.load(open(os.path.join(out, "c1_result.json")))
    return r.returncode, res, r.stdout + r.stderr


# ------------------------------------------------------------- perturbation helpers

def read_cw():
    return pd.read_csv(fz("cw_full"), dtype={"gene": str}, keep_default_na=False, na_values=[])


def sig136():
    s = pd.read_csv(fz("signature"), dtype={"gene": str}, keep_default_na=False, na_values=[])
    return s, set(s.loc[s.dp140_effect.isin([DOWN, UP]), "gene"])


def write_csv(df, path, sep=",", na_rep=""):
    df.to_csv(path, sep=sep, index=False, float_format="%.17g", na_rep=na_rep)
    return path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", default=os.path.expanduser("~/Library/Caches/dmd_c1_tests/work"))
    a = ap.parse_args()
    W = a.work
    for d in (W, RUNS):
        if os.path.isdir(d):
            shutil.rmtree(d)
        os.makedirs(d)
    rng = np.random.default_rng(20261021)
    cases = []   # (name, inputs, expected dict item->(verdict, class or None), expected overall or exit code, description)

    def add(name, desc, exp, overall="NOT_NUMBERS_UPDATE_ONLY", new=None, drop=(), old_over=None, exit_code=0, out=None, check=None):
        p = table(os.path.join(W, f"{name}_inputs.tsv"), new=new, drop=drop, old_over=old_over)
        cases.append((name, desc, p, exp, overall, exit_code, out, check))

    ALLPASS = {i: ("PASS", None) for i in range(1, 8)}

    def with_(**kw):
        e = dict(ALLPASS)
        for k, v in kw.items():
            e[int(k[1:])] = v
        return e

    W_ = "weakened"; C_ = "changed"
    cw = read_cw(); s, g136 = sig136()

    # (1) old as old and new
    add("T01_old_vs_old", "frozen old inputs as both old and new", ALLPASS, overall="NUMBERS_UPDATE_ONLY")
    # absent new side: the main template has no new files yet
    add("T02_all_new_missing", "every new file absent", {i: ("UNEVALUATED", None) for i in range(1, 8)},
        new={k: (os.path.join(W, "absent", OLD[k][0]), OLD[k][1], "") for k in NEW_KEYS})

    # (2a) sign flips
    f = cw.copy(); f["avg_log2FC"] = -f["avg_log2FC"]
    add("T03_signflip_cw_full", "new cell-wise log2FC negated (ident unchanged)",
        with_(i2=("FAIL", C_), i3=("FAIL", C_)), new={"cw_full": (write_csv(f, os.path.join(W, "T03_cw.csv")), "", "")})
    f = cw.copy(); f["avg_log2FC"] = -f["avg_log2FC"]; f["ident.1"], f["ident.2"] = "mdx52", "mdx23"
    f["n_ident.1"], f["n_ident.2"] = cw["n_ident.2"], cw["n_ident.1"]
    add("T04_reversed_contrast", "same data written as mdx52 vs mdx23 (idents and sign swapped): must PASS",
        ALLPASS, overall="NUMBERS_UPDATE_ONLY", new={"cw_full": (write_csv(f, os.path.join(W, "T04_cw.csv")), "", "")})
    f = cw.copy(); f["ident.2"] = "WT"
    add("T04b_wrong_contrast", "new cell-wise table is mdx23 vs WT", with_(i2=("UNEVALUATED", None), i3=("UNEVALUATED", None)),
        new={"cw_full": (write_csv(f, os.path.join(W, "T04b_cw.csv")), "", "")})
    reg = pd.read_csv(fz("regulon_limma"))
    f = reg.copy(); f.loc[f.regulon == "Zfp148(+)", "logFC"] *= -1
    add("T05_signflip_regulon", "Zfp148 logFC negated", with_(i7=("FAIL", C_)),
        new={"regulon_limma": (write_csv(f, os.path.join(W, "T05_reg.csv")), "", "")})
    g2 = pd.read_csv(fz("class_tests_cw"), sep="\t")
    sel = (g2.setting == "main") & (g2.contrast == "Dp140-loss step (mdx23 vs mdx52)") & (g2.set == "SynGO")
    f = g2.copy(); f.loc[sel, "matched_shift"] *= -1
    f.loc[sel, ["mean_stat_in", "mean_stat_out"]] = f.loc[sel, ["mean_stat_out", "mean_stat_in"]].values
    add("T06_signflip_syngo", "SynGO direction reversed in the cell-wise class test", with_(i5=("FAIL", C_)),
        new={"class_tests_cw": (write_csv(f, os.path.join(W, "T06_g2.tsv"), sep="\t"), "", "")})
    f = g2.copy(); f.loc[sel, "BH_q_5classes"] = 0.06
    add("T06b_syngo_q_above", "SynGO BH q 0.06, direction kept", with_(i5=("FAIL", W_)),
        new={"class_tests_cw": (write_csv(f, os.path.join(W, "T06b_g2.tsv"), sep="\t"), "", "")})
    mc = pd.read_csv(fz("module_cells"), dtype={"Sample": str, "Condition": str, "celltype42": str})
    pn = mc[mc.celltype42 == "PN_L6_Htr2c"].copy()
    f = pn.copy(); sw = {"mdx23": "mdx52", "mdx52": "mdx23"}
    f["Condition"] = f["Condition"].map(lambda x: sw.get(x, x))
    f["Sample"] = f["Sample"].map(lambda x: sw.get(x.split("_")[0], x.split("_")[0]) + "_" + x.split("_")[1])
    add("T07_signflip_module", "mdx23 and mdx52 labels swapped in the per-nucleus module table", with_(i4=("FAIL", C_)),
        new={"module_cells": (write_csv(f, os.path.join(W, "T07_mod.csv")), OLD["module_cells"][1], "")})
    f = pn.copy(); am = f.groupby("Sample").CW_Down113.mean()
    d = am[[f"mdx23_{i}" for i in range(1, 5)]].mean() - am[[f"mdx52_{i}" for i in range(1, 5)]].mean()
    f.loc[f.Condition == "mdx52", "CW_Down113"] += 0.9 * d
    add("T08_module_weakened", "mdx52 module raised by 90% of the gap: direction kept, p > 0.05", with_(i4=("FAIL", W_)),
        new={"module_cells": (write_csv(f, os.path.join(W, "T08_mod.csv")), OLD["module_cells"][1], "")})
    f = pn[pn.Sample != "mdx52_3"]
    add("T08b_module_animal_missing", "mdx52_3 has no PN_L6_Htr2c nucleus", with_(i4=("UNEVALUATED", None)),
        new={"module_cells": (write_csv(f, os.path.join(W, "T08b_mod.csv")), OLD["module_cells"][1], "")})
    f = pn.copy(); f.loc[f.index[f.Sample == "mdx23_2"][0], "CW_Down113"] = np.nan
    add("T08c_module_nan", "one nucleus of mdx23_2 with a NaN score", with_(i4=("UNEVALUATED", None)),
        new={"module_cells": (write_csv(f, os.path.join(W, "T08c_mod.csv")), OLD["module_cells"][1], "")})
    st = [l.strip() for l in open(fz("down113_set")) if l.strip()]
    p = os.path.join(W, "T08d_set.txt"); open(p, "w").write("\n".join(st[:-1] + ["Gapdh"]) + "\n")
    add("T08d_module_other_set", "new scoring used a set differing from the frozen Down-113 by one gene",
        with_(i4=("UNEVALUATED", None)), new={"down113_set": (p, "", "")})

    # (2b) missing genes
    U = cw[np.isfinite(pd.to_numeric(cw.avg_log2FC))].gene.tolist(); nU = len(U)
    outside = [g for g in U if g not in g136]
    k6 = int(round(0.06 * nU)); k5 = (5 * nU) // 100
    pick = rng.choice(outside, size=k6, replace=False)
    add("T09_missing_6pct", f"{k6}/{nU} universe genes (none of the 136) removed", with_(i3=("UNEVALUATED", None)),
        new={"cw_full": (write_csv(cw[~cw.gene.isin(pick)], os.path.join(W, "T09_cw.csv")), "", "")})
    pick5 = rng.choice(outside, size=k5 + 1, replace=False)
    add("T10_missing_5pct_exact", f"{k5}/{nU} removed (<= 5%): rho evaluated", ALLPASS, overall="NUMBERS_UPDATE_ONLY",
        new={"cw_full": (write_csv(cw[~cw.gene.isin(pick5[:k5])], os.path.join(W, "T10_cw.csv")), "", "")})
    add("T11_missing_5pct_plus1", f"{k5 + 1}/{nU} removed (> 5%)", with_(i3=("UNEVALUATED", None)),
        new={"cw_full": (write_csv(cw[~cw.gene.isin(pick5)], os.path.join(W, "T11_cw.csv")), "", "")})
    in136 = rng.choice(sorted(g136), size=7, replace=False)
    pick12 = list(rng.choice(outside, size=k6 - 7, replace=False)) + list(in136)
    add("T12_missing_6pct_incl7of136", "6% removed including 7 of the 136 (129/136 left)",
        with_(i2=("FAIL", W_), i3=("UNEVALUATED", None)),
        new={"cw_full": (write_csv(cw[~cw.gene.isin(pick12)], os.path.join(W, "T12_cw.csv")), "", "")})
    f = cw.copy(); f.loc[f.gene.isin(pick), "avg_log2FC"] = np.nan
    add("T13_na_6pct", "6% of universe genes set to NA instead of removed", with_(i3=("UNEVALUATED", None)),
        new={"cw_full": (write_csv(f, os.path.join(W, "T13_cw.csv")), "", "")})

    # (2c) removed tables
    for k, items in [("signature", [1]), ("cw_full", [2, 3]), ("module_cells", [4]), ("down113_set", [4]),
                     ("class_tests_cw", [5]), ("receiver_delta", [6]), ("regulon_limma", [7])]:
        add(f"T14_removed_{k}", f"new {k} file absent", with_(**{f"i{i}": ("UNEVALUATED", None) for i in items}),
            new={k: (os.path.join(W, "absent", OLD[k][0]), OLD[k][1], "")})
    add("T14_row_absent_class_tests_cw", "new class_tests_cw row left out of the input table",
        with_(i5=("UNEVALUATED", None)), drop=("class_tests_cw",))
    add("T14_reference_tables_removed", "reference-only new tables absent: verdicts unchanged", ALLPASS,
        overall="NUMBERS_UPDATE_ONLY", drop=("class_tests_pb", "regulon_cw", "cw_repro136"))
    f = g2[~((g2.setting == "main") & (g2.contrast == "Dp140-loss step (mdx23 vs mdx52)") & (g2.set == "SynGO_post_only"))]
    add("T15_g2_row_missing", "SynGO_post_only row missing from the new class test", with_(i5=("UNEVALUATED", None)),
        new={"class_tests_cw": (write_csv(f, os.path.join(W, "T15_g2.tsv"), sep="\t"), "", "")})
    f = g2.copy(); f.loc[sel, "ranksum_p_two_sided"] = np.nan
    add("T15b_g2_nan", "SynGO rank-sum p NaN", with_(i5=("UNEVALUATED", None)),
        new={"class_tests_cw": (write_csv(f, os.path.join(W, "T15b_g2.tsv"), sep="\t"), "", "")})

    # (2d) CellChat ties and changes
    rd = pd.read_csv(fz("receiver_delta"), dtype=str, keep_default_na=False)
    def joint(df, pw):
        return (df.pathway_name == pw) & (df.delta52 != "") & (df.delta23 != "")
    f = rd.copy()
    for pw in ("Glutamate", "NCAM"):        # dyadic values: means are exact, |d52| - |d23| = 0.015625 for both
        f.loc[joint(f, pw), "delta52"] = "-0.03125"; f.loc[joint(f, pw), "delta23"] = "-0.015625"
    add("T16_tie_rank3", "Glutamate and NCAM tie at rank 3/4 (0.015625)", with_(i6=("UNEVALUATED", None)),
        new={"receiver_delta": (write_csv(f, os.path.join(W, "T16_rd.csv")), "", "")})
    f = rd.copy()
    for pw in ("GABA-B", "Glutamate"):     # tie at rank 2/3 only: the top-3 set is still defined
        f.loc[joint(f, pw), "delta52"] = "-0.0625"; f.loc[joint(f, pw), "delta23"] = "-0.03125"
    add("T17_tie_rank2", "GABA-B and Glutamate tie at rank 2/3 (set defined)", ALLPASS, overall="NUMBERS_UPDATE_ONLY",
        new={"receiver_delta": (write_csv(f, os.path.join(W, "T17_rd.csv")), "", "")})
    f = rd.copy(); f.loc[joint(f, "NCAM"), "delta52"] = "-0.5"; f.loc[joint(f, "NCAM"), "delta23"] = "-0.0625"
    add("T18_ncam_enters", "NCAM pushed to rank 1: Glutamate leaves the top 3 but stays Dp140-specific",
        with_(i6=("FAIL", W_)), new={"receiver_delta": (write_csv(f, os.path.join(W, "T18_rd.csv")), "", "")})
    f = rd.copy(); f.loc[f.pathway_name == "Glutamate", "delta52"] = ""
    add("T18b_glutamate_unscored", "Glutamate no longer jointly scored", with_(i6=("FAIL", C_)),
        new={"receiver_delta": (write_csv(f, os.path.join(W, "T18b_rd.csv")), "", "")})
    f = rd[rd.source != "Microglia"]
    add("T18c_sender_dropped", "Microglia rows removed (sender type excluded): recorded, verdict from the rest",
        ALLPASS, overall="NUMBERS_UPDATE_ONLY",
        new={"receiver_delta": (write_csv(f, os.path.join(W, "T18c_rd.csv")), "", "")})

    # (2e) regulon edge cases
    f = reg.copy(); f.loc[f.regulon == "Hivep2(+)", "logFC"] = 0.0
    add("T19_regulon_zero", "Hivep2 logFC exactly 0", with_(i7=("UNEVALUATED", None)),
        new={"regulon_limma": (write_csv(f, os.path.join(W, "T19_reg.csv")), "", "")})
    f = reg.copy(); f.loc[f.regulon == "Zfp148(+)", "logFC"] *= -1; f = f[f.regulon != "Hivep2(+)"]
    add("T19b_regulon_flip_and_missing", "Zfp148 flipped and Hivep2 row missing (literal 11-2: UNEVALUATED)",
        with_(i7=("UNEVALUATED", None)), new={"regulon_limma": (write_csv(f, os.path.join(W, "T19b_reg.csv")), "", "")})

    # (2f) Jaccard and same-direction boundaries
    def sigfile(name, df):
        return write_csv(df, os.path.join(W, name))
    rm = sorted(g136)
    f = s.copy(); f.loc[f.gene.isin(rm[:27]), "dp140_effect"] = "NS"
    add("T20_jaccard_109", "27 of the 136 lost (J = 109/136)", ALLPASS, overall="NUMBERS_UPDATE_ONLY",
        new={"signature": (sigfile("T20_sig.csv", f), "", "")})
    f = s.copy(); f.loc[f.gene.isin(rm[:28]), "dp140_effect"] = "NS"
    add("T20b_jaccard_108", "28 lost (J = 108/136 < 0.8)", with_(i1=("FAIL", W_)),
        new={"signature": (sigfile("T20b_sig.csv", f), "", "")})
    extra = pd.DataFrame(dict(gene=[f"Fake{i}" for i in range(35)], avg_log2FC=0.3, p_val=0, p_val_adj=0,
                              **{"pct.1": 0.2, "pct.2": 0.1}, dp140_effect=DOWN))
    add("T20c_jaccard_exact_0.8", "34 genes added (J = 136/170 = 0.8 exactly)", ALLPASS, overall="NUMBERS_UPDATE_ONLY",
        new={"signature": (sigfile("T20c_sig.csv", pd.concat([s, extra.iloc[:34]])), "", "")})
    add("T20d_jaccard_35_added", "35 genes added (J = 136/171)", with_(i1=("FAIL", W_)),
        new={"signature": (sigfile("T20d_sig.csv", pd.concat([s, extra])), "", "")})
    f = s.copy(); f["dp140_effect"] = "NS"
    add("T20e_signature_empty", "new signature empty: J = 0, FAIL (not UNEVALUATED)", with_(i1=("FAIL", C_)),
        new={"signature": (sigfile("T20e_sig.csv", f), "", "")})
    f = s.copy(); dn = sorted(f.loc[f.dp140_effect == DOWN, "gene"])[:30]; f.loc[f.gene.isin(dn), "dp140_effect"] = UP
    add("T20f_signature_switched", "30 Down genes moved to the Up set: J ignores direction (J = 1)",
        ALLPASS, overall="NUMBERS_UPDATE_ONLY", new={"signature": (sigfile("T20f_sig.csv", f), "", "")})
    f2 = f.copy(); f2.loc[f2.gene.isin(rm[:28]), "dp140_effect"] = "NS"
    add("T20g_switched_and_lost", "30 Down genes switched to Up and 28 lost: J < 0.8 with switches", with_(i1=("FAIL", C_)),
        new={"signature": (sigfile("T20g_sig.csv", f2), "", "")})
    flip7 = rng.choice(sorted(g136), size=7, replace=False)
    f = cw.copy(); f.loc[f.gene.isin(flip7[:6]), "avg_log2FC"] *= -1
    add("T21_same_dir_130", "6 of the 136 flipped (130/136)", ALLPASS, overall="NUMBERS_UPDATE_ONLY",
        new={"cw_full": (write_csv(f, os.path.join(W, "T21_cw.csv")), "", "")})
    f = cw.copy(); f.loc[f.gene.isin(flip7), "avg_log2FC"] *= -1
    add("T21b_same_dir_129", "7 of the 136 flipped (129/136)", with_(i2=("FAIL", W_)),
        new={"cw_full": (write_csv(f, os.path.join(W, "T21b_cw.csv")), "", "")})
    f = cw.copy(); f.loc[f.gene.isin(flip7), "avg_log2FC"] = 0.0
    add("T21c_zero_lfc", "7 of the 136 with log2FC exactly 0", with_(i2=("FAIL", W_)),
        new={"cw_full": (write_csv(f, os.path.join(W, "T21c_cw.csv")), "", "")})
    f = cw.copy(); m = ~f.gene.isin(g136)
    f.loc[m, "avg_log2FC"] = f.loc[m, "avg_log2FC"].values + rng.normal(0, 0.15, int(m.sum()))
    add("T22_rho_weakened", "noise on genes outside the 136 (rho < 0.95, > 0)", with_(i3=("FAIL", W_)),
        new={"cw_full": (write_csv(f, os.path.join(W, "T22_cw.csv")), "", "")})

    # (2g) audit F06 (2026-10-21): blank and literal NA in the numeric columns of items 5 and 7 must not stop the report.
    # Item 5: a missing matched p or BH q of a target class makes the item UNEVALUATED; a missing matched p of a class
    # outside the two targets leaves the verdict alone and only skips the reference BH recomputation.
    # Item 7: a missing reference P.Value is recorded as "no reference value" and the logFC sign is still judged.
    def item(res, n):
        return next(it for it in res["items"] if it["item"] == n)

    def bh_not_recomputed(res):
        r = item(res, 5)["reference"]
        return [] if str(r.get("bh_recomputed", "")).startswith("not recomputed") and "bh_recomputed_max_abs_diff" not in r \
            else [f"item 5 reference BH: {r.get('bh_recomputed')!r} / {r.get('bh_recomputed_max_abs_diff')!r}"]

    def pvalue_no_reference(res):
        v = item(res, 7)["reference"]["new"].get("Zfp148(+)", {}).get("P.Value")
        return [] if v == "no reference value" else [f"item 7 Zfp148 P.Value recorded as {v!r}"]

    for col in ("matched_p_one_sided", "BH_q_5classes"):
        for tag, na_rep in (("blank", ""), ("NA", "NA")):
            f = g2.copy(); f.loc[sel, col] = np.nan
            add(f"T23_{col}_{tag}", f"SynGO {col} written as {'an empty cell' if tag == 'blank' else 'the string NA'}",
                with_(i5=("UNEVALUATED", None)), check=bh_not_recomputed,
                new={"class_tests_cw": (write_csv(f, os.path.join(W, f"T23_{col}_{tag}_g2.tsv"), sep="\t", na_rep=na_rep), "", "")})
    sel_sfari = (g2.setting == "main") & (g2.contrast == "Dp140-loss step (mdx23 vs mdx52)") & (g2.set == "SFARI")
    for tag, na_rep in (("blank", ""), ("NA", "NA")):
        f = g2.copy(); f.loc[sel_sfari, "matched_p_one_sided"] = np.nan
        add(f"T23_other_class_matched_p_{tag}", f"SFARI (not a target class) matched p {tag}: item 5 still judged, BH not recomputed",
            ALLPASS, overall="NUMBERS_UPDATE_ONLY", check=bh_not_recomputed,
            new={"class_tests_cw": (write_csv(f, os.path.join(W, f"T23_sfari_{tag}_g2.tsv"), sep="\t", na_rep=na_rep), "", "")})
    for tag, na_rep in (("blank", ""), ("NA", "NA")):
        f = reg.copy(); f.loc[f.regulon == "Zfp148(+)", "P.Value"] = np.nan
        add(f"T24_regulon_pvalue_{tag}", f"Zfp148 reference P.Value {tag}: sign still judged (PASS), P.Value recorded as no reference value",
            ALLPASS, overall="NUMBERS_UPDATE_ONLY", check=pvalue_no_reference,
            new={"regulon_limma": (write_csv(f, os.path.join(W, f"T24_reg_{tag}.csv"), na_rep=na_rep), "", "")})
    for tag, na_rep in (("blank", ""), ("NA", "NA")):
        f = reg.copy(); f.loc[f.regulon == "Zfp148(+)", "P.Value"] = np.nan; f.loc[f.regulon == "Zfp148(+)", "logFC"] *= -1
        add(f"T24b_regulon_pvalue_{tag}_flipped", f"Zfp148 P.Value {tag} and logFC negated: FAIL (the sign is judged without a p)",
            with_(i7=("FAIL", C_)), check=pvalue_no_reference,
            new={"regulon_limma": (write_csv(f, os.path.join(W, f"T24b_reg_{tag}.csv"), na_rep=na_rep), "", "")})
    for tag, na_rep in (("blank", ""), ("NA", "NA")):
        f = reg.copy(); f.loc[f.regulon == "Hivep2(+)", "logFC"] = np.nan
        add(f"T24c_regulon_logfc_{tag}", f"Hivep2 logFC {tag}: UNEVALUATED (the judged value is missing)", with_(i7=("UNEVALUATED", None)),
            new={"regulon_limma": (write_csv(f, os.path.join(W, f"T24c_reg_{tag}.csv"), na_rep=na_rep), "", "")})

    # (2h) audit F07 (2026-10-21): the new-signature score column of item 4 is a reference; missing or empty, it never
    # blocks the judgement of the frozen Down-113 score
    mo = OLD["module_cells"][1] + ";ref_score_col=CW_Down"
    def ref_status(word):
        def chk(res):
            st = item(res, 4)["reference"].get("new_signature_score", {})
            return [] if word in str(st.get("status", "")) else [f"item 4 reference: {st!r}"]
        return chk
    add("T25_ref_col_missing", "reference column CW_Down absent from the per-nucleus table: item 4 judged (PASS), reference recorded as missing",
        ALLPASS, overall="NUMBERS_UPDATE_ONLY", check=ref_status("missing"),
        new={"module_cells": (write_csv(pn, os.path.join(W, "T25_mod.csv")), mo, "")})
    for tag, na_rep in (("blank", ""), ("NA", "NA")):
        f = pn.copy(); f["CW_Down"] = np.nan
        add(f"T25b_ref_col_{tag}", f"reference column CW_Down all {tag} (an empty new set): item 4 judged (PASS), no reference evaluation",
            ALLPASS, overall="NUMBERS_UPDATE_ONLY", check=ref_status("not finite"),
            new={"module_cells": (write_csv(f, os.path.join(W, f"T25b_mod_{tag}.csv"), na_rep=na_rep), mo, "")})
    f = pn.copy(); f["CW_Down"] = f["CW_Down113"]
    add("T25c_ref_col_present", "reference column CW_Down present and finite: reference Welch computed", ALLPASS,
        overall="NUMBERS_UPDATE_ONLY", check=lambda res: [] if "welch_p" in item(res, 4)["reference"].get("new_signature_score", {})
        else ["item 4 reference Welch missing"],
        new={"module_cells": (write_csv(f, os.path.join(W, "T25c_mod.csv")), mo, "")})

    # (3) setup errors -> exit 2
    add("E01_old_md5_wrong", "old signature md5 pinned wrongly", {}, exit_code=2,
        old_over={"signature": (fz("signature"), "0" * 32)})
    cp = os.path.join(W, "notfrozen", OLD["signature"][0]); os.makedirs(os.path.dirname(cp), exist_ok=True)
    shutil.copyfile(fz("signature"), cp)
    add("E02_old_outside_frozen", "old signature read from outside inputs_frozen*", {}, exit_code=2,
        old_over={"signature": (cp, md5(cp))})
    add("E03_new_md5_wrong", "new regulon_limma pinned to a wrong md5", {}, exit_code=2,
        new={"regulon_limma": (fz("regulon_limma"), "", "f" * 32)})
    ne = os.path.join(RUNS, "E04_nonempty_out"); os.makedirs(ne); open(os.path.join(ne, "x"), "w").write("x")
    add("E04_nonempty_out", "output folder not empty", {}, exit_code=2, out=ne)

    # ------------------------------------------------------------- run
    results, n_ok = [], 0
    for name, desc, inputs, exp, overall, exit_code, out, check in cases:
        rc, res, log = run(name, inputs, out)
        ok, why = True, []
        if rc != exit_code:
            ok = False; why.append(f"exit {rc} != {exit_code}")
        got = {}
        if res is not None:
            for it in res["items"]:
                cls = it["fail_class_proposed"]
                got[it["item"]] = (it["verdict"], "weakened" if cls.startswith("weakened") else "changed" if cls.startswith("direction") else None)
            for i, (v, c) in exp.items():
                gv, gc = got.get(i, (None, None))
                if gv != v or (c is not None and gc != c) or (v != "FAIL" and gc is not None):
                    ok = False; why.append(f"item {i}: got {gv}/{gc}, expected {v}/{c}")
            if res["overall"] != overall:
                ok = False; why.append(f"overall {res['overall']} != {overall}")
            if any(it["verdict"] == "UNEVALUATED" and it["fail_class_proposed"] for it in res["items"]):
                ok = False; why.append("an UNEVALUATED item carries a failure class")
            if check is not None:
                extra = check(res)
                if extra:
                    ok = False; why.extend(extra)
        elif exit_code == 0:
            why.append(log.strip().splitlines()[-1] if log.strip() else "no output")
        n_ok += ok
        results.append(dict(case=name, ok=ok, description=desc, exit=rc,
                            verdicts=" ".join(f"{i}:{v[0]}{'/' + v[1] if v[1] else ''}" for i, v in sorted(got.items())),
                            overall=(res or {}).get("overall", ""), problems="; ".join(why),
                            stderr_last=(log.strip().splitlines()[-1] if rc != 0 and log.strip() else "")))
        print(f"{'ok  ' if ok else 'FAIL'} {name:<34} exit {rc} {results[-1]['verdicts']} {results[-1]['overall']} {results[-1]['problems']}")
    pd.DataFrame(results).to_csv(os.path.join(RUNS, "test_results.tsv"), sep="\t", index=False)
    print(f"\n{n_ok}/{len(cases)} cases as expected; script md5 {md5(SCRIPT)}")
    return 0 if n_ok == len(cases) else 1


if __name__ == "__main__":
    sys.exit(main())
