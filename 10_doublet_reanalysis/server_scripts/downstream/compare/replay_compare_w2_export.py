#!/usr/bin/env python3
"""Replay check of the wave-2 export steps (stage 2 wave 2, 2026-10-21): L12 against tl0234.h5ad (2026-06-12, the scDRS input),
L13 against the GEO processed files of 2026-10-15, L15 (subset of groups) against the 2025-10-15 cluster marker table,
L14 (test runs) against the 2026-10-15 substrain-check outputs, T01 against the 2026-10-05 sub-cluster UMAP.
Reads only; writes one new folder. Each check prints a line and lands in replay_compare_w2_export.tsv:
  exact          identical values (and order) to the old output
  content_equal  identical content, bytes differ only in a gzip header or quoting
  within_tol     numeric difference within the stated tolerance
  DIFFERENT      anything else (the line says what)
Usage: python3 replay_compare_w2_export.py --out <new folder> [--steps L12,L13,L15,L14,T01] [--l15-groups 39,26,10]
       [--h5ad <copy of tl0234.h5ad>]   (paths of the replay outputs and old files are fixed below)"""
import argparse, gzip, hashlib, json, os, subprocess, sys
import numpy as np, pandas as pd

DR = (os.environ["DMD_SCI3_ROOT"] + "/doublet_reanalysis_2026-10-20")
W2 = f"{DR}/downstream/replay_w2"
GEO_OLD = (os.environ["DMD_SCI3_ROOT"] + "/GEO_2026-10-15/processed")
MARKERS_OLD = (os.environ["DMD_SCI3_ROOT"] + "/R_output/Plots/ClusterMarkers/cluster_marker_table.csv")
SUBSTRAIN_OLD = os.path.expanduser("~/projects/DMD-research/substrain_check_2026-10-15")
H5AD_MD5 = "0def016d360577e5697480d3d78fa48c"       # tl0234.h5ad on ncnp-trx40 (B1_scDRS_MAGMA), 2026-06-12
BARCODES_MD5 = "0a3c2fe929f6ae4e58cff5c43a10117c"   # B1_scDRS_MAGMA/barcodes.txt
GENES_MD5 = "b4189d4c38b95b51a7465378af6afea1"      # B1_scDRS_MAGMA/genes.txt
rows = []


def rec(step, item, status, detail=""):
    rows.append(dict(step=step, item=item, status=status, detail=detail))
    print(f"{step:4s} {item:48s} {status:14s} {detail}")


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def content_md5(p):
    return subprocess.run(f"gzip -dc '{p}' | md5sum", shell=True, check=True, capture_output=True, text=True).stdout.split()[0]


def l12(h5ad):
    import h5py, scipy.io, scipy.sparse as sp
    d = f"{W2}/L12"
    rec("L12", "genes.tsv md5 = tl0234 var (genes.txt)", "exact" if md5(f"{d}/genes.tsv") == GENES_MD5 else "DIFFERENT", md5(f"{d}/genes.tsv"))
    rec("L12", "barcodes.tsv md5 = tl0234 obs (barcodes.txt)", "exact" if md5(f"{d}/barcodes.tsv") == BARCODES_MD5 else "DIFFERENT", md5(f"{d}/barcodes.tsv"))
    if not h5ad or not os.path.exists(h5ad):
        rec("L12", "X and obs against tl0234.h5ad", "NOT_RUN", "no copy of tl0234.h5ad given"); return
    m = md5(h5ad)
    if m != H5AD_MD5:
        rec("L12", "tl0234.h5ad copy md5", "DIFFERENT", m); return
    f = h5py.File(h5ad, "r")
    dec = lambda a: np.array([x.decode() if isinstance(x, bytes) else x for x in a])
    obs_names = dec(f["obs/_index"][:]); var_names = dec(f["var/_index"][:])
    bc = open(f"{d}/barcodes.tsv").read().split("\n")[:-1]; genes = open(f"{d}/genes.tsv").read().split("\n")[:-1]
    rec("L12", "obs names (order)", "exact" if list(obs_names) == bc else "DIFFERENT")
    rec("L12", "var names (order)", "exact" if list(var_names) == genes else "DIFFERENT")
    X = sp.csr_matrix((f["X/data"][:], f["X/indices"][:], f["X/indptr"][:]), shape=tuple(f["X"].attrs["shape"]))
    C = scipy.io.mmread(f"{d}/counts.mtx.gz")            # genes x nuclei
    C = sp.csr_matrix(C.T); C.sort_indices(); X.sort_indices()
    same_struct = X.shape == C.shape and np.array_equal(X.indptr, C.indptr) and np.array_equal(X.indices, C.indices)
    same_val = same_struct and np.array_equal(X.data, C.data.astype(np.float64))
    rec("L12", "X = counts (structure and values)", "exact" if same_val else "DIFFERENT",
        f"shape {C.shape}, nnz {C.nnz} vs {X.nnz}, max |diff| {abs(X - C).max() if X.shape == C.shape else 'shape differs'}")
    obs = pd.read_csv(f"{d}/obs.csv", dtype={"display_cluster": str, "subcluster": str})
    def cat(k):
        g = f[f"obs/{k}"]
        if isinstance(g, h5py.Group):
            return dec(g["categories"][:])[g["codes"][:]]
        return g[:]
    for k in ["cell_type", "Sample", "Condition", "nCount_RNA", "nFeature_RNA"]:
        a = cat(k); b = obs[k].values
        ok = np.array_equal(a.astype(str), b.astype(str)) if a.dtype.kind in "OUS" else np.array_equal(a.astype(float), b.astype(float))
        rec("L12", f"obs {k} = tl0234 obs", "exact" if ok else "DIFFERENT")
    a = cat("seurat_clusters").astype(str)
    rec("L12", "obs display_cluster = tl0234 seurat_clusters", "exact" if np.array_equal(a, obs.display_cluster.astype(str).values) else "DIFFERENT")
    s = json.load(open(f"{d}/L12_summary.json"))
    rec("L12", "summary nuclei, genes, nnz, total UMI", "exact" if (s["nuclei"], s["genes"], s["nonzeros"]) == (X.shape[0], X.shape[1], X.nnz) and s["total_umi"] == X.sum() else "DIFFERENT",
        f'{s["nuclei"]} x {s["genes"]}, nnz {s["nonzeros"]}, UMI {s["total_umi"]}')


def l13():
    d = f"{W2}/L13"
    new = pd.read_csv(f"{d}/DMD_mPFC_sci3_cell_metadata.csv.gz", dtype=str, keep_default_na=False)
    old = pd.read_csv(f"{GEO_OLD}/DMD_mPFC_sci3_cell_metadata.csv.gz", dtype=str, keep_default_na=False)
    ren = {"doubletfinder_excluded": "excluded_by_2025_run"}
    rec("L13", "rows (90,707) and barcode order", "exact" if len(new) == len(old) and new.barcode.equals(old.barcode) else "DIFFERENT", f"{len(new)} vs {len(old)}")
    bad = []
    for c in old.columns:
        nc = ren.get(c, c)
        if nc not in new.columns or not new[nc].equals(old[c]):
            bad.append(c)
    rec("L13", f"old columns ({len(old.columns)}) as strings", "exact" if not bad else "DIFFERENT", "renamed doubletfinder_excluded -> excluded_by_2025_run" + (f"; differ: {bad}" if bad else ""))
    rec("L13", "old column order kept, new columns appended", "exact" if [ren.get(c, c) for c in old.columns] == list(new.columns[:len(old.columns)]) else "DIFFERENT",
        f"{len(new.columns) - len(old.columns)} new columns: {list(new.columns[len(old.columns):])}")
    # internal consistency of the new columns in replay
    t = lambda s: s == "TRUE"
    ok = (t(new.in_singlet_set) == t(new.analyzed)).all() and (~t(new.reinstated)).all() and \
         ((new.scdbl_call != "") == t(new.qc_pass)).all() and ((new.df_pANN != "") == t(new.qc_pass)).all()
    rec("L13", "replay: in_singlet_set = analyzed, no reinstated, calls on QC nuclei", "exact" if ok else "DIFFERENT")
    cm = pd.read_csv(f"{d}/processed_content_md5.tsv", sep="\t").set_index("file")
    for fn in ["DMD_mPFC_sci3_barcodes.tsv.gz", "DMD_mPFC_sci3_features.tsv.gz", "DMD_mPFC_sci3_matrix.mtx.gz"]:
        oc = content_md5(f"{GEO_OLD}/{fn}"); nc = cm.loc[fn, "md5_content"]; og = md5(f"{GEO_OLD}/{fn}"); ng = cm.loc[fn, "md5_gz"]
        rec("L13", fn, "exact" if og == ng else ("content_equal" if oc == nc else "DIFFERENT"), f"content md5 {nc} vs {oc}; gz md5 {ng} vs {og}")
    oc = content_md5(f"{GEO_OLD}/DMD_mPFC_sci3_cell_metadata.csv.gz"); nc = cm.loc["DMD_mPFC_sci3_cell_metadata.csv.gz", "md5_content"]
    rec("L13", "cell metadata file content", "DIFFERENT (expected)" if oc != nc else "exact", "new columns added and one renamed; the old columns are compared above")


def l15(groups, sub):
    d = f"{W2}/{sub}"
    new = pd.read_csv(f"{d}/cluster_marker_table.csv", dtype={"cluster": str})
    old = pd.read_csv(MARKERS_OLD, dtype={"cluster": str})
    if groups == ["all"]:
        groups = sorted(set(old.cluster), key=int)
        rec("L15", f"all {len(groups)} clusters: rows and row order", "exact" if len(new) == len(old) and new.cluster_gene.equals(old.cluster_gene) else "DIFFERENT", f"{len(new)} vs {len(old)} rows")
    for g in groups:
        a = new[new.cluster == g].reset_index(drop=True); b = old[old.cluster == g].reset_index(drop=True)
        same_rows = len(a) == len(b) and a.gene.equals(b.gene)
        num = ["p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj"]
        if same_rows:
            mx = max(float(np.nanmax(np.abs(a[c].values - b[c].values))) if len(a) else 0.0 for c in num)
            relp = float(np.nanmax(np.abs(a.p_val.values - b.p_val.values) / np.maximum(b.p_val.values, 1e-300))) if len(a) else 0.0
            st = "exact" if mx == 0 else ("within_tol" if mx < 1e-9 or relp < 1e-9 else "DIFFERENT")
            rec("L15", f"cluster {g} markers ({len(b)} rows)", st, f"genes and order identical; max |diff| {mx:.3g}; max rel diff of p_val {relp:.3g}")
        else:
            rec("L15", f"cluster {g} markers", "DIFFERENT", f"{len(a)} vs {len(b)} rows; common genes {len(set(a.gene) & set(b.gene))}")


def l14():
    d1 = f"{W2}/L14_tag1well"; d2 = f"{W2}/L14_pileup_test"
    if os.path.isdir(d1):
        rec("L14", "cells_animal.tsv = 2026-10-15 whitelist", "exact" if md5(f"{d1}/cells_animal.tsv") == md5(f"{SUBSTRAIN_OLD}/cells_animal.tsv") else "DIFFERENT")
        view = lambda b, h: subprocess.run(f"samtools view {'-H' if h else ''} '{b}' | {'grep -v ^@PG |' if h else ''} md5sum", shell=True, check=True, capture_output=True, text=True).stdout.split()[0]
        nb, ob = f"{d1}/bam_rg/TM3486.bam", f"{SUBSTRAIN_OLD}/bam_rg/TM3486.bam"
        rec("L14", "TM3486.bam reads (samtools view)", "exact" if view(nb, False) == view(ob, False) else "DIFFERENT")
        rec("L14", "TM3486.bam header without @PG", "exact" if view(nb, True) == view(ob, True) else "DIFFERENT")
        for f in ["pb_counts_all.tsv.gz", "pb_counts_PN_L6_Htr2c.tsv.gz"]:
            a, b = content_md5(f"{d1}/{f}"), content_md5(f"{SUBSTRAIN_OLD}/{f}")
            rec("L14", f, "content_equal" if a == b else "DIFFERENT")
        for c in ["mdx52_vs_mdx23", "mdx23_vs_WT", "mdx52_vs_WT"]:
            a = pd.read_csv(f"{d1}/pb_all_{c}.tsv", sep="\t"); b = pd.read_csv(f"{SUBSTRAIN_OLD}/pb_all_{c}.tsv", sep="\t")
            same = a.shape == b.shape and a.gene.equals(b.gene)
            mx = max(float(np.nanmax(np.abs(a[k] - b[k]))) for k in ["baseMean", "log2FoldChange", "pvalue"]) if same else None
            na = same and all(a[k].isna().equals(b[k].isna()) for k in ["padj", "pvalue"])
            rec("L14", f"pb_all_{c}.tsv", "exact" if same and na and mx == 0 else ("within_tol" if same and na and mx < 1e-10 else "DIFFERENT"), f"max |diff| {mx}")
    if os.path.isdir(d2):
        new = subprocess.run(f"bcftools view -H '{d2}/allele_pileup.vcf.gz'", shell=True, check=True, capture_output=True, text=True).stdout.splitlines()
        pos = {tuple(l.split("\t")[:2]) for l in new}
        old = subprocess.run(f"zcat '{SUBSTRAIN_OLD}/partial.vcf.gz' 2>/dev/null | grep -v '^#'", shell=True, capture_output=True, text=True).stdout.splitlines()
        oldm = [l for l in old if tuple(l.split("\t")[:2]) in pos]
        rec("L14", f"pileup records at {len(new)} test sites vs 2026-10-15 partial.vcf.gz", "exact" if new == oldm else "DIFFERENT",
            f"{len(new)} new, {len(oldm)} old records at the same positions")


def t01(path):
    if not path or not os.path.exists(path):
        rec("T01", "PN_L6_Htr2c_subcluster_umap.csv", "NOT_RUN", "T01 replay not run (ncnp-trx40)"); return
    rec("T01", "PN_L6_Htr2c_subcluster_umap.csv md5", "exact" if md5(path) == "47f132628fa8856094980104629060e5" else "DIFFERENT", md5(path))


ap = argparse.ArgumentParser()
ap.add_argument("--out", required=True); ap.add_argument("--steps", default="L12,L13")
ap.add_argument("--h5ad", default=f"{W2}/_ref/tl0234.h5ad"); ap.add_argument("--l15-groups", default="")
ap.add_argument("--t01", default=""); ap.add_argument("--l15-dir", default="L15_afterQC_subset")
a = ap.parse_args()
assert a.out.startswith(f"{DR}/downstream/replay_compare/") and not os.path.exists(a.out), "output must be a new folder under downstream/replay_compare/"
steps = a.steps.split(",")
if "L12" in steps: l12(a.h5ad)
if "L13" in steps: l13()
if "L15" in steps: l15([g for g in a.l15_groups.split(",") if g], a.l15_dir)
if "L14" in steps: l14()
if "T01" in steps: t01(a.t01)
os.makedirs(a.out)
pd.DataFrame(rows).to_csv(f"{a.out}/replay_compare_w2_export.tsv", sep="\t", index=False)
bad = [r for r in rows if r["status"].startswith("DIFFERENT") and "expected" not in r["status"]]
print(f"{len(rows)} checks; {len(bad)} DIFFERENT")
sys.exit(1 if bad else 0)
