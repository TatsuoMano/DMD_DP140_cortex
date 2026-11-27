#!/usr/bin/env python3
"""Replay check of the server core steps (stage 2, wave 1; RERUN_PLAN.md 3-3).

Compares the outputs of `run_downstream.sh --variant replay` for L00, L01, L02, L02w, L03, L06 and L07 with the old outputs
they must reproduce (copies in inputs_frozen/replay_reference/, sha256-listed, and the frozen old 136 and gene sets).
Reads only; writes one TSV and one JSON into --out (a new folder; refuses an existing one).

Tolerances (RERUN_PLAN.md 3-3): L02 values identical (the 2026-09-29 reproduction had |dLFC| <= 5e-16), L03 1e-10,
L07 1e-12, L01 UMAP identical; sets and labels must be equal. Each row reports the largest absolute and relative
difference, so a pass at a tolerance is never reported as exact.

Usage: python3 replay_compare_core.py --root ${DMD_SCI3_ROOT}/doublet_reanalysis_2026-10-20 --out <new dir>
"""
import argparse, json, os, sys
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()
ROOT = os.path.realpath(a.root)
REP = os.path.join(ROOT, "downstream", "replay")
FZ = os.path.join(ROOT, "inputs_frozen")
REF = os.path.join(FZ, "replay_reference")
OUT = os.path.realpath(a.out)
if not OUT.startswith(ROOT + "/downstream/") or os.path.exists(OUT):
    sys.exit(f"--out must be a new folder under {ROOT}/downstream/: {OUT}")
os.makedirs(OUT)
rows = []


def add(step, item, status, detail="", max_abs=np.nan, max_rel=np.nan, n=np.nan, tol=np.nan):
    rows.append(dict(step=step, item=item, status=status, n=n, max_abs_diff=max_abs, max_rel_diff=max_rel, tolerance=tol, detail=detail))
    print(f"{step:5s} {item:55s} {status:10s} n={n} abs={max_abs} rel={max_rel} {detail}")


def num_compare(step, item, new, old, key, cols, tol, sort_check=True):
    """new/old: DataFrames; key: join column(s); cols: numeric columns. Status exact / within / FAIL."""
    if isinstance(key, str):
        key = [key]
    if new.duplicated(key).any() or old.duplicated(key).any():
        add(step, item, "FAIL", "duplicated keys"); return
    sk = set(map(tuple, new[key].astype(str).values)); so = set(map(tuple, old[key].astype(str).values))
    if sk != so:
        add(step, item + " (keys)", "FAIL", f"key sets differ: new-only {len(sk - so)}, old-only {len(so - sk)}"); return
    if sort_check:
        same_order = (new[key].astype(str).values == old[key].astype(str).values).all()
        add(step, item + " (row order)", "exact" if same_order else "differs", "" if same_order else "same keys, other order", n=len(new))
    m = new.merge(old, on=key, suffixes=("_new", "_old"))
    for c in cols:
        x = pd.to_numeric(m[c + "_new"], errors="coerce").to_numpy(float); y = pd.to_numeric(m[c + "_old"], errors="coerce").to_numpy(float)
        nan_same = np.array_equal(np.isnan(x), np.isnan(y))
        ok = ~np.isnan(x) & ~np.isnan(y)
        d = np.abs(x[ok] - y[ok]); r = d / np.maximum(np.abs(y[ok]), 1e-300)
        mabs = float(d.max()) if d.size else 0.0; mrel = float(r.max()) if r.size else 0.0
        if not nan_same:
            st = "FAIL"; det = f"NA pattern differs ({int(np.isnan(x).sum())} vs {int(np.isnan(y).sum())})"
        elif mabs == 0:
            st = "exact"; det = ""
        elif mabs <= tol or mrel <= tol:
            st = "within"; det = ""
        else:
            st = "FAIL"; det = "beyond tolerance"
        add(step, f"{item}: {c}", st, det, mabs, mrel, len(m), tol)


def str_compare(step, item, new, old, key, cols):
    m = new.merge(old, on=key, suffixes=("_new", "_old"))
    for c in cols:
        x = m[c + "_new"].astype(str); y = m[c + "_old"].astype(str)
        k = int((x != y).sum())
        add(step, f"{item}: {c}", "exact" if k == 0 and len(m) == len(new) == len(old) else "FAIL", f"{k} differ" if k else "", n=len(m))


def read_set(f):
    return [l.strip() for l in open(f) if l.strip()]


# ---------------- L00
man = json.load(open(os.path.join(REP, "L00", "dr_manifest.json")))
pam = pd.read_csv(os.path.join(REF, "K_pb_modules_2026-09-03", "per_animal_celltype_modules.csv"))
abt = pd.read_csv(os.path.join(REP, "L00", "L00_animal_by_type_analysis.tsv"), sep="\t")
abt = abt[abt.n > 0].rename(columns={"animal": "Sample", "cell_type": "celltype"})
num_compare("L00", "nuclei per animal x cell type vs old per_animal n_cells", abt[["Sample", "celltype", "n"]],
            pam[["Sample", "celltype", "n_cells"]].rename(columns={"n_cells": "n"}), ["Sample", "celltype"], ["n"], 0, sort_check=False)
exp = {"all_total": 83364, "PN": 3482, "PN_geno": {"WT": 1481, "mdx23": 1095, "mdx52": 906}, "sc": {"sc0": 1837, "sc1": 1136, "sc2": 349, "sc3": 160}}
got = {"all_total": man["nuclei"]["all_total"], "PN": man["PN_L6_Htr2c"]["total"], "PN_geno": man["PN_L6_Htr2c"]["per_genotype"],
       "sc": man["PN_L6_Htr2c"]["subclusters"]}
add("L00", "83,364 nuclei; PN_L6_Htr2c 3,482 (WT 1,481, mdx23 1,095, mdx52 906); sc0-3 1,837/1,136/349/160",
    "exact" if got == exp else "FAIL", json.dumps(got))
add("L00", "checks passed in dr_manifest.json", "exact" if all(c["pass"] for c in man["checks"]) else "FAIL", f"{len(man['checks'])} checks")

# ---------------- L01
mu_new = pd.read_csv(os.path.join(REP, "L01", "mouse_umap.csv"), dtype={"cluster": str})
mu_old = pd.read_csv(os.path.join(REF, "L_panel_data_2026-09-03", "mouse_umap.csv"), dtype={"cluster": str})
add("L01", "mouse_umap.csv columns", "exact" if list(mu_new.columns) == list(mu_old.columns) else "FAIL", ",".join(mu_new.columns))
num_compare("L01", "mouse_umap.csv", mu_new, mu_old, "cell", ["UMAP_1", "UMAP_2"], 0)
str_compare("L01", "mouse_umap.csv", mu_new, mu_old, "cell", ["Sample", "Condition", "cluster", "celltype"])
s4n = pd.read_csv(os.path.join(REP, "L01", "S4_PN_L6_Htr2c_per_mouse_counts.csv"))
s4o = pd.read_csv(os.path.join(REF, "S4_scCODA_2026-04-28", "S4_PN_L6_Htr2c_per_mouse_counts.csv"))
num_compare("L01", "S4_PN_L6_Htr2c_per_mouse_counts.csv", s4n, s4o, ["Sample", "Condition"], ["n_cells"], 0)

# ---------------- L02
for c in ["mdx23_vs_mdx52", "mdx23_vs_WT", "mdx52_vs_WT"]:
    n = pd.read_csv(os.path.join(REP, "L02", f"cw_full_{c}.csv")); o = pd.read_csv(os.path.join(REF, "cellwise_2026-09-29", f"cw_full_{c}.csv"))
    num_compare("L02", f"cw_full_{c}.csv", n, o, "gene", ["p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "n_ident.1", "n_ident.2"], 5e-16)
for f, key in [("sv1_repro_136_genewise.csv", "gene")]:
    n = pd.read_csv(os.path.join(REP, "L02", f)); o = pd.read_csv(os.path.join(REF, "cellwise_2026-09-29", f))
    num_compare("L02", f, n, o, key, ["avg_log2FC", "p_val", "p_val_adj", "pct.1", "pct.2"], 5e-16)
    str_compare("L02", f, n, o, key, ["def136", "dp140_effect", "match"])
n = pd.read_csv(os.path.join(REP, "L02", "sv1_repro_summary.csv")); o = pd.read_csv(os.path.join(REF, "cellwise_2026-09-29", "sv1_repro_summary.csv"))
n["k"] = 1; o["k"] = 1
num_compare("L02", "sv1_repro_summary.csv", n, o, "k", [c for c in o.columns if c != "k"], 5e-16, sort_check=False)

# ---------------- L02w
n = pd.read_csv(os.path.join(REP, "L02w", "F3_dr_DP140_effect.csv")); o = pd.read_csv(os.path.join(FZ, "F3_v5_DP140_effect_136.csv"))
add("L02w", "columns", "exact" if list(n.columns) == list(o.columns) else "FAIL", ",".join(n.columns))
num_compare("L02w", "F3_dr_DP140_effect.csv vs frozen F3_v5_DP140_effect_136.csv", n, o, "gene",
            ["avg_log2FC", "p_val", "p_val_adj", "pct.1", "pct.2"], 5e-16)
str_compare("L02w", "F3_dr vs F3_v5", n, o, "gene", ["dp140_effect"])
ss = json.load(open(os.path.join(REP, "L02w", "signature_summary.json")))
add("L02w", "signature 113 Down / 23 Up / 321 rows", "exact" if (ss["n_down"], ss["n_up"], ss["n_rows"]) == (113, 23, 321) else "FAIL",
    f"{ss['n_down']} / {ss['n_up']} / {ss['n_rows']}")

# ---------------- L03
for c in ["mdx23_vs_mdx52", "mdx52_vs_WT", "mdx23_vs_WT"]:
    n = pd.read_csv(os.path.join(REP, "L03", f"01_DESeq2_PB_{c}.csv")); o = pd.read_csv(os.path.join(REF, "deseq2_2026-06-12", f"01_DESeq2_PB_{c}.csv"))
    num_compare("L03", f"01_DESeq2_PB_{c}.csv", n, o, "gene", ["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"], 1e-10)
n = pd.read_csv(os.path.join(REP, "L03", "01_PB_PCA_coords.csv")); o = pd.read_csv(os.path.join(REF, "deseq2_2026-06-12", "01_PB_PCA_coords.csv"))
num_compare("L03", "01_PB_PCA_coords.csv", n, o, "name", ["PC1", "PC2"], 1e-10)
str_compare("L03", "01_PB_PCA_coords.csv", n, o, "name", ["condition"])

# ---------------- L06
G = os.path.join(REP, "L06", "genesets"); GO = os.path.join(FZ, "genesets_K_pb_modules")
pairs = {"CW_Down": "CW_Down113", "CW_Up": "CW_Up23", "PB_Down": "PB_Down31", "PB_Up": "PB_Up19", "PB_step": "PB_step17", "PB_top12": "PB_top12_by_padj"}
for new, old in pairs.items():
    sn = read_set(os.path.join(G, new + ".txt")); so = read_set(os.path.join(GO, old + ".txt"))
    st = "exact" if sn == so else ("set equal" if set(sn) == set(so) and len(sn) == len(so) else "FAIL")
    add("L06", f"{new} vs old {old}", st, "" if st == "exact" else f"new {len(sn)} old {len(so)}; order {'same' if sn == so else 'differs'}", n=len(sn))
    s_old_copy = read_set(os.path.join(G, old + "_old.txt"))
    add("L06", f"{old}_old copy", "exact" if s_old_copy == so else "FAIL", n=len(s_old_copy))
aud = pd.read_csv(os.path.join(REP, "L06", "L06_rule_audit.tsv"), sep="\t")
add("L06", "rule audit: every candidate rule equals the fixed rule", "exact" if aud.equal_to_fixed.all() else "differs",
    "; ".join(f"{r.set}/{r.rule}={r.n}" for r in aud.itertuples()))

# ---------------- L07
pc_n = pd.read_csv(os.path.join(REP, "L07", "per_cell_modules_all_celltypes.csv"), dtype={"seurat_clusters": str})
pc_o = pd.read_csv(os.path.join(REF, "K_pb_modules_2026-09-03", "per_cell_modules_all_celltypes.csv"), dtype={"seurat_clusters": str})
add("L07", "per_cell rows", "exact" if len(pc_n) == len(pc_o) else "FAIL", f"{len(pc_n)} vs {len(pc_o)}")
setmap = {"CW_Down113": ["CW_Down113_old", "CW_Down"], "CW_Up23": ["CW_Up23_old", "CW_Up"], "PB_Down31": ["PB_Down31_old", "PB_Down"],
          "PB_Up19": ["PB_Up19_old", "PB_Up"], "PB_step17": ["PB_step17_old", "PB_step"]}
def mapped(df, which):
    d = df.copy()
    for old, news in setmap.items():
        d[old] = d[news[which]]
    return d
for which, lab in [(0, "frozen old sets (_old)"), (1, "new sets (L06)")]:
    num_compare("L07", f"per_cell, {lab}", mapped(pc_n, which)[["cell"] + list(setmap) + ["IEG", "nCount_RNA", "nFeature_RNA", "percent.mt"]],
                pc_o[["cell"] + list(setmap) + ["IEG", "nCount_RNA", "nFeature_RNA", "percent.mt"]], "cell", list(setmap) + ["IEG", "nCount_RNA", "nFeature_RNA", "percent.mt"], 1e-12,
                sort_check=(which == 0))
str_compare("L07", "per_cell", pc_n, pc_o, "cell", ["Sample", "Condition", "seurat_clusters", "celltype42"])
pa_n = pd.read_csv(os.path.join(REP, "L07", "per_animal_celltype_modules.csv"))
for which, lab in [(0, "frozen old sets (_old)"), (1, "new sets (L06)")]:
    kc = ["Sample", "Condition", "celltype"]; vc = list(setmap) + ["IEG", "nCount_RNA", "percent.mt", "n_cells"]
    num_compare("L07", f"per_animal, {lab}", mapped(pa_n, which)[kc + vc], pam[kc + vc], kc, vc, 1e-12, sort_check=(which == 0))
pm_n = pd.read_csv(os.path.join(REP, "L07", "PN_L6_Htr2c_subclusters_markers_modules.csv"), dtype={"subcluster": str})
pm_o = pd.read_csv(os.path.join(REF, "K_pb_modules_2026-09-03", "PN_L6_Htr2c_subclusters_markers_modules.csv"), dtype={"subcluster": str})
mc = [c for c in pm_o.columns if c not in ("cell", "subcluster", "Sample", "Condition") and c not in setmap]
num_compare("L07", "PN sub-cluster table: marker scores and genes", pm_n, pm_o, "cell", mc, 1e-12)
num_compare("L07", "PN sub-cluster table: frozen old sets", mapped(pm_n, 0)[["cell"] + list(setmap)], pm_o[["cell"] + list(setmap)], "cell", list(setmap), 1e-12, sort_check=False)
str_compare("L07", "PN sub-cluster table", pm_n, pm_o, "cell", ["subcluster", "Sample", "Condition"])
lead = ["cell", "subcluster", "Sample", "Condition"] + mc
add("L07", "PN sub-cluster table: leading columns as the old table", "exact" if list(pm_n.columns[:len(lead)]) == lead else "differs",
    ",".join(pm_n.columns))

df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, "replay_compare_core.tsv"), sep="\t", index=False)
summ = df.groupby("step").status.value_counts().unstack(fill_value=0)
print(summ)
json.dump({"root": ROOT, "n_rows": len(df), "fails": int((df.status == "FAIL").sum()), "by_step": summ.to_dict(orient="index")},
          open(os.path.join(OUT, "replay_compare_core.json"), "w"), indent=1)
sys.exit(1 if (df.status == "FAIL").any() else 0)
