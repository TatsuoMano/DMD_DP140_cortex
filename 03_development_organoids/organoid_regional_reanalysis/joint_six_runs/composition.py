#!/usr/bin/env python3
"""Joint processing of the six cerebral organoid scRNA-seq runs of the source study (Yang et al. 2023, PRJNA947248):
SRR23933209 (28126_D84), SRR23933208 (28126_D154), SRR23933211 (19101_D81), SRR23933210 (19101_D137), SRR25656343 (21792_D89)
and SRR25656344 (21792_D145).

The six runs, including the two that the source study did not use in its main analysis (19101_D81, 28126_D154), are processed
with the same criteria, and the cell composition and the regional marker detection of each run are compared (the regional check
of the organoids).

Input: Cell Ranger 8.0.1 output (refdata-gex-GRCh38-2020-A) under ${ORGANOID_LR_ROOT}/cellranger_output/.
Quality control: strict (300 to 5,000 detected genes, mitochondrial fraction below 5%; the bounds of the Seurat analysis, here
inclusive) for the main results, lenient (at least 300 genes, below 20%) as a sensitivity check of the composition.
Composition by two independent methods:
  A: the six runs are clustered together (Leiden, no integration, so that differences in composition stay visible) and each
     cluster is assigned from marker-set scores
  B: each cell is assigned to its highest marker-set score (unassigned below 0.25)
The cluster categories used downstream are written by hand in annotation.tsv (read by summarize.py).
Outputs (directory given as the first argument, default results/): qc_summary.tsv, cell_metadata.tsv.gz (per-cell QC, run and
Leiden cluster), umap.tsv.gz, cluster_annotation.tsv, cluster_set_scores.tsv, cluster_marker_detection.tsv,
cluster_top15_markers.tsv, composition_*.tsv, summary_by_sample.tsv.
"""
import os
import sys

import numpy as np
import pandas as pd
import scanpy as sc

BASE = (os.environ["ORGANOID_LR_ROOT"] + "/cellranger_output")
OUT = sys.argv[1] if len(sys.argv) > 1 else "results"
os.makedirs(OUT, exist_ok=True)

# run -> (iPSC line, day, used in the source study's main analysis)
RUNS = {
    "SRR23933209": ("28126", "D84", True),
    "SRR23933208": ("28126", "D154", False),
    "SRR23933211": ("19101", "D81", False),
    "SRR23933210": ("19101", "D137", True),
    "SRR25656343": ("21792", "D89", True),
    "SRR25656344": ("21792", "D145", True),
}

MARKERS = {
    "Mesenchymal/fibroblast-like": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "POSTN",
                                    "PDGFRA", "TWIST1", "PRRX1", "COL6A3"],
    "Mural/SMC-like": ["ACTA2", "TAGLN", "RGS5", "MYL9", "PDGFRB", "CNN1"],
    "Endothelial": ["PECAM1", "CLDN5", "CDH5", "KDR", "ESAM"],
    "Choroid plexus": ["TTR", "CLIC6", "KCNJ13", "FOLR1"],
    "Radial glia": ["SOX2", "PAX6", "VIM", "FABP7", "HES1", "SLC1A3"],
    "Cycling": ["MKI67", "TOP2A", "CENPF", "ASPM"],
    "Intermediate progenitor": ["EOMES", "NEUROG2", "NHLH1"],
    "Excitatory neuron": ["NEUROD6", "NEUROD2", "SLC17A7", "BCL11B", "TBR1", "SATB2"],
    "Inhibitory neuron": ["GAD1", "GAD2", "DLX1", "DLX2", "DLX5"],
    "Cajal-Retzius": ["RELN", "LHX5", "CALB2"],
    "Retina/RPE": ["VSX2", "RAX", "PMEL", "TYR", "MITF"],
    "Neural crest/Schwann": ["SOX10", "FOXD3", "MPZ"],
    "Non-neural epithelium": ["KRT8", "KRT18", "KRT19", "EPCAM", "CDH1"],
    "Skeletal muscle": ["MYOD1", "MYOG", "MYH3", "ACTC1"],
}
OFF_TARGET = ["Mesenchymal/fibroblast-like", "Mural/SMC-like", "Endothelial",
              "Retina/RPE", "Neural crest/Schwann", "Non-neural epithelium", "Skeletal muscle"]
# glycolysis and hypoxia (the culture-stress axis described by Bhaduri et al. 2020)
STRESS = ["BNIP3", "PGK1", "PDK1", "VEGFA", "P4HA1", "ENO1", "LDHA", "ALDOA", "SLC2A1", "ERO1A"]


def load():
    ads = []
    qc_rows = []
    for run, (line, day, used) in RUNS.items():
        a = sc.read_10x_h5(f"{BASE}/{run}/outs/filtered_feature_bc_matrix.h5")
        a.var_names_make_unique()
        a.obs_names = [f"{run}_{b}" for b in a.obs_names]
        a.var["mt"] = a.var_names.str.startswith("MT-")
        sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
        a.obs["run"] = run
        a.obs["sample"] = f"{line}_{day}"
        a.obs["line"] = line
        a.obs["used_in_source"] = used
        strict = (a.obs.n_genes_by_counts.between(300, 5000)) & (a.obs.pct_counts_mt < 5)
        lenient = (a.obs.n_genes_by_counts >= 300) & (a.obs.pct_counts_mt < 20)
        a.obs["qc_strict"] = strict.values
        a.obs["qc_lenient"] = lenient.values
        qc_rows.append(dict(
            run=run, sample=f"{line}_{day}", used_in_source=used, cells_cellranger=a.n_obs,
            median_genes=float(np.median(a.obs.n_genes_by_counts)),
            median_umi=float(np.median(a.obs.total_counts)),
            median_pct_mt=float(np.median(a.obs.pct_counts_mt)),
            frac_mt_ge5=float((a.obs.pct_counts_mt >= 5).mean()),
            cells_qc_strict=int(strict.sum()), cells_qc_lenient=int(lenient.sum()),
        ))
        ads.append(a[lenient].copy())
    qc = pd.DataFrame(qc_rows)
    qc.to_csv(f"{OUT}/qc_summary.tsv", sep="\t", index=False)
    ad = sc.concat(ads, join="inner")
    return ad, qc


def set_scores(ad):
    for name, genes in {**MARKERS, "Stress (glycolysis/hypoxia)": STRESS}.items():
        g = [x for x in genes if x in ad.var_names]
        missing = sorted(set(genes) - set(g))
        if missing:
            print(f"[markers] {name}: missing {missing}", flush=True)
        sc.tl.score_genes(ad, g, score_name=f"score::{name}", random_state=0)


def composition(ad, label_col, mask_col, tag):
    sub = ad.obs[ad.obs[mask_col]]
    counts = pd.crosstab(sub["sample"], sub[label_col])
    frac = counts.div(counts.sum(axis=1), axis=0)
    counts.to_csv(f"{OUT}/composition_{tag}_counts.tsv", sep="\t")
    frac.round(4).to_csv(f"{OUT}/composition_{tag}_fraction.tsv", sep="\t")
    return frac


def main():
    ad, qc = load()
    print(qc.to_string(), flush=True)
    ad.layers["counts"] = ad.X.copy()
    sc.pp.normalize_total(ad, target_sum=1e4)
    sc.pp.log1p(ad)
    set_scores(ad)

    # --- Method A: clusters (all lenient-QC cells, no integration so that composition differences stay visible)
    sc.pp.highly_variable_genes(ad, n_top_genes=2000, batch_key="run")
    hv = ad[:, ad.var.highly_variable].copy()
    sc.pp.scale(hv, max_value=10)
    sc.tl.pca(hv, n_comps=30, random_state=0)
    sc.pp.neighbors(hv, n_neighbors=20, n_pcs=30, random_state=0)
    sc.tl.leiden(hv, resolution=1.0, key_added="leiden", random_state=0, flavor="igraph",
                 n_iterations=2, directed=False)
    sc.tl.umap(hv, random_state=0)
    ad.obs["leiden"] = hv.obs["leiden"].values
    ad.obsm["X_umap"] = hv.obsm["X_umap"]

    score_cols = [f"score::{n}" for n in MARKERS]
    cl = ad.obs.groupby("leiden", observed=True)[score_cols].mean()
    cl.columns = list(MARKERS)
    # automatic assignment (kept for the record); scores are z-scored across clusters before the maximum is taken, so sets with little spread weigh too much
    # the final categories are written by hand in annotation.tsv from the top genes and cluster_marker_detection.tsv
    z = (cl - cl.mean()) / cl.std(ddof=0)
    best = z.idxmax(axis=1)
    second = z.apply(lambda r: r.drop(r.idxmax()).idxmax(), axis=1)
    margin = z.max(axis=1) - z.apply(lambda r: r.drop(r.idxmax()).max(), axis=1)
    size = ad.obs["leiden"].value_counts()
    by_run = pd.crosstab(ad.obs["leiden"], ad.obs["sample"])
    ann = pd.DataFrame({"n_cells": size, "best": best, "second": second, "z_margin": margin.round(2)})
    ann = ann.join(by_run).sort_index(key=lambda s: s.astype(int))
    ann.to_csv(f"{OUT}/cluster_annotation.tsv", sep="\t")
    cl.round(3).sort_index(key=lambda s: s.astype(int)).to_csv(f"{OUT}/cluster_set_scores.tsv", sep="\t")
    ad.obs["class_A"] = ad.obs["leiden"].map(best).astype(str)

    ad.obs.to_csv(f"{OUT}/cell_metadata.tsv.gz", sep="\t")
    pd.DataFrame(ad.obsm["X_umap"], index=ad.obs_names, columns=["UMAP1", "UMAP2"]).to_csv(
        f"{OUT}/umap.tsv.gz", sep="\t")

    # per-cluster detection of regional / lineage markers and per-cluster quality
    DET = ["FOXG1", "EMX2", "LHX2", "NEUROD6", "DLX5", "GAD2", "OTX2", "EN2", "GBX2", "PAX2", "LHX1",
           "TFAP2B", "CA8", "HOXB2", "ZIC1", "RELN", "TTR", "COL1A1", "COL3A1", "DCN", "LUM", "TAGLN",
           "ACTA2", "KRT8", "KRT18", "PECAM1", "CDH5", "FLT1", "SOX10", "MKI67", "DDIT3", "CDKN1A"]
    DET = [g for g in DET if g in ad.var_names]
    cnt = ad[:, DET].layers["counts"]
    det = pd.DataFrame((cnt > 0).toarray(), index=ad.obs_names, columns=DET)
    det["leiden"] = ad.obs["leiden"].values
    dtab = det.groupby("leiden", observed=True).mean().round(3)
    q = ad.obs.groupby("leiden", observed=True)[["n_genes_by_counts", "total_counts", "pct_counts_mt"]].median().round(1)
    dtab = q.join(dtab).sort_index(key=lambda s: s.astype(int))
    dtab.to_csv(f"{OUT}/cluster_marker_detection.tsv", sep="\t")

    sc.tl.rank_genes_groups(ad, "leiden", method="wilcoxon", n_genes=15)
    top = pd.DataFrame({g: ad.uns["rank_genes_groups"]["names"][g] for g in ad.uns["rank_genes_groups"]["names"].dtype.names})
    top.T.to_csv(f"{OUT}/cluster_top15_markers.tsv", sep="\t")

    # --- Method B: per-cell best marker set (unassigned if the best score is low)
    sc_mat = ad.obs[score_cols].to_numpy()
    idx = sc_mat.argmax(axis=1)
    mx = sc_mat.max(axis=1)
    lab = np.array(list(MARKERS))[idx]
    ad.obs["class_B"] = np.where(mx > 0.25, lab, "Unassigned")

    fa_s = composition(ad, "class_A", "qc_strict", "A_strict")
    fa_l = composition(ad, "class_A", "qc_lenient", "A_lenient")
    fb_s = composition(ad, "class_B", "qc_strict", "B_strict")

    order = [f"{l}_{d}" for (l, d, _) in RUNS.values()]
    summ = pd.DataFrame(index=order)
    summ["used_in_source"] = [u for (_, _, u) in RUNS.values()]
    for tag, f in [("A_strict", fa_s), ("A_lenient", fa_l), ("B_strict", fb_s)]:
        f = f.reindex(order).fillna(0)
        f = f.reindex(columns=sorted(set(f.columns) | set(MARKERS)), fill_value=0)
        summ[f"mesench_{tag}"] = f["Mesenchymal/fibroblast-like"].round(4)
        summ[f"offtarget_{tag}"] = f[OFF_TARGET].sum(axis=1).round(4)
        summ[f"choroid_{tag}"] = f["Choroid plexus"].round(4)
    # FOXG1 detection among neural (RG + neurons) cells: telencephalic identity
    neural = ad.obs["class_A"].isin(["Radial glia", "Cycling", "Intermediate progenitor",
                                     "Excitatory neuron", "Inhibitory neuron", "Cajal-Retzius"])
    foxg1 = (ad[:, "FOXG1"].layers["counts"].toarray().ravel() > 0)
    st = ad.obs["qc_strict"].to_numpy()
    summ["FOXG1_det_in_neural"] = [round(float(foxg1[(ad.obs["sample"] == s).to_numpy() & neural.to_numpy() & st].mean()), 4)
                                   for s in order]
    summ["stress_median_neural"] = [round(float(ad.obs.loc[(ad.obs["sample"] == s) & neural & ad.obs["qc_strict"],
                                                            "score::Stress (glycolysis/hypoxia)"].median()), 4)
                                    for s in order]
    summ.to_csv(f"{OUT}/summary_by_sample.tsv", sep="\t")
    print(summ.to_string(), flush=True)

    print("DONE", flush=True)


if __name__ == "__main__":
    main()
