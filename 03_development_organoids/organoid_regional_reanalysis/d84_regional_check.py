#!/usr/bin/env python3
"""Regional check of the cells of the earlier four-run organoid analysis.

The earlier Seurat analysis of four organoid runs of the source study (28126_D84, 19101_D137, 21792_D89, 21792_D145) assigned
its cell types from cortical marker panels. This script joins its per-cell table with (i) the detection of regional markers in
the same Cell Ranger matrices and (ii) the regional category of each cell in the joint processing of the six runs of the source
study (joint_six_runs/composition.py, joint_six_runs/summarize.py, joint_six_runs/annotation.tsv). The joint processing showed
that 28126_D84 has no FOXG1-detected cell and expresses cerebellar and hindbrain markers (LHX1, CA8, TFAP2B, EN2).
28126_D84 has 9,019 cells in the joint processing and 9,018 in the Seurat analysis: the quality-control bounds of the joint
processing (300 to 5,000 detected genes) are inclusive and those of the Seurat analysis exclusive, and one cell has exactly
5,000 detected genes.

Inputs
- per-cell table of the earlier four-run analysis: ${ORGANOID_LR_ROOT}/F2_annotation_20260428/F2_UMAP_coords_for_python.csv
  (barcode "<10x barcode>-1_<1..4>", suffix _1 = D84, _2 = D137, _3 = D89, _4 = D145; columns celltype, seurat_clusters, days,
  DP140_label)
- Cell Ranger matrices of the same runs: ${ORGANOID_LR_ROOT}/cellranger_output/<SRR>/outs/filtered_feature_bc_matrix.h5
- per-cell Leiden clusters of the joint processing, ${ORGANOID_JOINT_ROOT}/results/cell_metadata.tsv.gz, and their categories,
  ${ORGANOID_JOINT_ROOT}/scripts/annotation.tsv
Procedure: detection (count > 0) of 22 regional and layer markers per cell; cell type x stage tables of counts, marker detection
and regional category; Fisher tests of the DP140 call in NewbornN_DeepPN against the other cells per stage, pooled, without
28126_D84, in telencephalic cells only and in FOXG1-detected cells only; DP140 rate per stage and region.
Outputs (directory given as the first argument, default results/): cells_joined.tsv.gz (the per-cell join, read by
project_to_braun.py), celltype_by_stage_markers.tsv, celltype_by_stage_counts.tsv, celltype_stage_by_region.tsv,
stage_marker_detection.tsv, dp140_newbornN_deepPN_fisher.tsv, dp140_rate_by_stage.tsv, dp140_rate_by_stage_region.tsv,
dp140_positive_cells_by_region.tsv.
"""
import os
import sys

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import fisher_exact
from scipy.stats.contingency import odds_ratio

OUT = sys.argv[1] if len(sys.argv) > 1 else "results"
os.makedirs(OUT, exist_ok=True)
F2 = (os.environ["ORGANOID_LR_ROOT"] + "/F2_annotation_20260428/F2_UMAP_coords_for_python.csv")
CR = (os.environ["ORGANOID_LR_ROOT"] + "/cellranger_output")
FC = (os.environ["ORGANOID_JOINT_ROOT"])
SUFFIX_RUN = {"1": ("SRR23933209", "D84"), "2": ("SRR23933210", "D137"), "3": ("SRR25656343", "D89"), "4": ("SRR25656344", "D145")}
MARKERS = ["FOXG1", "EMX2", "LHX2", "NEUROD6", "BCL11B", "TBR1", "FOXP2", "SATB2",
           "LHX1", "LHX5", "CA8", "PCP2", "SKOR2", "TFAP2B", "PAX2", "EN2", "GBX2", "OTX2", "HOXB2", "ZIC1", "RELN", "TTR"]

f2 = pd.read_csv(F2)
f2["suffix"] = f2["barcode"].str.rsplit("_", n=1).str[1]
f2["bc"] = f2["barcode"].str.rsplit("_", n=1).str[0]
f2["run"] = f2["suffix"].map(lambda s: SUFFIX_RUN[s][0])
f2["stage"] = f2["suffix"].map(lambda s: SUFFIX_RUN[s][1])
assert (f2["stage"].str[1:] == f2["days"].astype(str)).all(), "suffix/day mismatch"
f2["cell"] = f2["run"] + "_" + f2["bc"]
f2["dp140"] = f2["DP140_label"].eq("DP140+")
f2 = f2.set_index("cell")

# marker detection per cell from the same Cell Ranger matrices
det = []
for suf, (run, stage) in SUFFIX_RUN.items():
    a = sc.read_10x_h5(f"{CR}/{run}/outs/filtered_feature_bc_matrix.h5")
    a.var_names_make_unique()
    a.obs_names = [f"{run}_{b}" for b in a.obs_names]
    keep = a.obs_names.intersection(f2.index[f2["run"] == run])
    a = a[keep, [g for g in MARKERS if g in a.var_names]]
    d = pd.DataFrame((a.X > 0).toarray(), index=a.obs_names, columns=a.var_names)
    det.append(d)
det = pd.concat(det)
missing = f2.index.difference(det.index)
print(f"cells in manuscript table: {len(f2)}; matched to matrices: {len(det)}; unmatched: {len(missing)}", flush=True)
f2 = f2.join(det)

# regional categories of the joint processing of the six runs (same matrices, independent clustering)
fm = pd.read_csv(f"{FC}/results/cell_metadata.tsv.gz", sep="\t", index_col=0, usecols=["Unnamed: 0", "leiden"])
ann = pd.read_csv(f"{FC}/scripts/annotation.tsv", sep="\t")
fm["region_category"] = fm["leiden"].map(dict(zip(ann.leiden, ann.category)))
f2 = f2.join(fm[["region_category"]])
print("cells with a joint-processing category:", int(f2["region_category"].notna().sum()), flush=True)

f2.drop(columns=["UMAP_1", "UMAP_2"], errors="ignore").to_csv(f"{OUT}/cells_joined.tsv.gz", sep="\t")

# 1. manuscript cell type x stage: counts and regional marker detection
g = f2.groupby(["celltype", "stage"], observed=True)
tab = g.size().rename("n").to_frame().join(g[MARKERS].mean().round(3)).join(g["dp140"].sum().rename("n_DP140"))
tab.to_csv(f"{OUT}/celltype_by_stage_markers.tsv", sep="\t")
pd.crosstab(f2["celltype"], f2["stage"]).to_csv(f"{OUT}/celltype_by_stage_counts.tsv", sep="\t")
pd.crosstab([f2["celltype"], f2["stage"]], f2["region_category"]).to_csv(f"{OUT}/celltype_stage_by_region.tsv", sep="\t")
stage_markers = f2.groupby("stage")[MARKERS].mean().round(3)
stage_markers.to_csv(f"{OUT}/stage_marker_detection.tsv", sep="\t")
print(stage_markers[["FOXG1", "EMX2", "LHX2", "NEUROD6", "LHX1", "CA8", "TFAP2B", "EN2", "PAX2"]].to_string(), flush=True)

# 2. DP140 statistics as in the manuscript, then without D84 and within telencephalic cells
TEL = {"Dorsal telencephalic", "Ventral telencephalic", "Forebrain cycling progenitors"}
iso = f2[f2["stage"] != "D89"]  # D89 has no Iso-Seq; excluded from every rate denominator in the manuscript
rows = []
def fisher_row(label, df, ct="NewbornN_DeepPN"):
    a = int(((df["celltype"] == ct) & df["dp140"]).sum()); b = int(((df["celltype"] == ct) & ~df["dp140"]).sum())
    c = int(((df["celltype"] != ct) & df["dp140"]).sum()); d = int(((df["celltype"] != ct) & ~df["dp140"]).sum())
    tbl = [[a, b], [c, d]]
    p = fisher_exact(tbl)[1]
    res = odds_ratio(tbl, kind="conditional")
    ci = res.confidence_interval(0.95)
    rows.append(dict(subset=label, celltype=ct, ct_pos=a, ct_neg=b, rest_pos=c, rest_neg=d,
                     rate_ct=round(a / (a + b), 4) if a + b else np.nan, rate_rest=round(c / (c + d), 4) if c + d else np.nan,
                     OR=round(res.statistic, 2), CI_low=round(ci.low, 2), CI_high=round(ci.high, 2), p=p))
for st in ["D84", "D137", "D145"]:
    fisher_row(f"stage {st} (manuscript scope)", iso[iso["stage"] == st])
fisher_row("all Iso-Seq runs (D84+D137+D145)", iso)
fisher_row("D137+D145 only (D84 excluded)", iso[iso["stage"] != "D84"])
fisher_row("D137+D145, telencephalic cells only", iso[(iso["stage"] != "D84") & iso["region_category"].isin(TEL)])
fisher_row("D137+D145, FOXG1-detected cells only", iso[(iso["stage"] != "D84") & iso["FOXG1"]])
pd.DataFrame(rows).to_csv(f"{OUT}/dp140_newbornN_deepPN_fisher.tsv", sep="\t", index=False)
print(pd.DataFrame(rows).to_string(), flush=True)

# 3. DP140 detection rate by stage and by region
rate = iso.groupby("stage")["dp140"].agg(["sum", "count"])
rate["pct"] = (rate["sum"] / rate["count"] * 100).round(2)
rate.to_csv(f"{OUT}/dp140_rate_by_stage.tsv", sep="\t")
rr = iso.groupby(["stage", "region_category"], observed=True)["dp140"].agg(["sum", "count"])
rr["pct"] = (rr["sum"] / rr["count"] * 100).round(2)
rr.to_csv(f"{OUT}/dp140_rate_by_stage_region.tsv", sep="\t")
# DP140+ cells: where are they?
pos = iso[iso["dp140"]]
pd.crosstab([pos["stage"], pos["celltype"]], pos["region_category"].fillna("NA")).to_csv(f"{OUT}/dp140_positive_cells_by_region.tsv", sep="\t")
print(rate.to_string(), flush=True)
print("DONE", flush=True)
