#!/usr/bin/env python3
"""Projection of the cells of the six organoid runs of the source study (Yang et al. 2023) onto a first-trimester whole-brain
reference (Braun et al. 2023, 5 to 14 post-conception weeks; CELLxGENE Census release 2025-11-08).

Tests whether the cells of 28126_D84 resemble early cortex or another region (cerebellum, hindbrain). The other five runs are
projected in the same way and serve as comparisons (19101_D137 and 21792_D145, dorsal telencephalic; 19101_D81, rich in
non-neural cells; 21792_D89; 28126_D154).

Two independent assignments are compared.
  A: the reference log-normalized values are scaled with the reference mean and standard deviation, a PCA (50 components) is
     learned on the reference alone and the query cells are projected into it; each query cell takes the majority region and
     cell type of its 30 nearest reference cells (cosine distance), and the median post-conception week of those cells as a
     pseudo-age.
  B: the mean expression of each run x Leiden cluster of the joint processing of the six runs is compared with the mean of each
     reference region x cell class, as the Spearman correlation of their deviations from the reference mean; the closest region
     is taken.
Genes: the union of the reference HVGs, the query HVGs and a list of regional markers, matched by Ensembl ID. Reference cells:
at most 1,500 per tissue x cell type stratum (CAP).
Inputs: the Cell Ranger matrices (${ORGANOID_LR_ROOT}/cellranger_output/), the per-cell table and cluster categories of the
joint processing (${ORGANOID_JOINT_ROOT}/results/cell_metadata.tsv.gz, ${ORGANOID_JOINT_ROOT}/scripts/annotation.tsv) and the
per-cell join written by d84_regional_check.py (${ORGANOID_LR_ROOT}/2026-12-07_D84_regional/results/cells_joined.tsv.gz).
Outputs (directory given as the first argument, default results/projection/): query_cells_projection.tsv.gz (per-cell
projection, read by rerun_noD84_step1.R), the per-run and per-cell-type tables of methods A and B, their agreement, the genes
used and the reference counts.
"""
import os
import sys
import time

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import spearmanr
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors

OUT = sys.argv[1] if len(sys.argv) > 1 else "results/projection"
os.makedirs(OUT, exist_ok=True)
CR = (os.environ["ORGANOID_LR_ROOT"] + "/cellranger_output")
FC = (os.environ["ORGANOID_JOINT_ROOT"])
DM = (os.environ["ORGANOID_LR_ROOT"] + "/2026-12-07_D84_regional")
COLLECTION = "4d8fed08-2d6d-4692-b5ea-464f1d072077"  # Braun et al. Science 2023
RUNS = {"SRR23933209": "28126_D84", "SRR23933208": "28126_D154", "SRR23933211": "19101_D81",
        "SRR23933210": "19101_D137", "SRR25656343": "21792_D89", "SRR25656344": "21792_D145"}
CAP = 1500          # max reference cells per (tissue, cell_type) stratum
K = 30
MARKERS = ["FOXG1", "EMX1", "EMX2", "LHX2", "NEUROD6", "TBR1", "BCL11B", "SATB2", "DLX2", "GAD2",
           "OTX2", "EN1", "EN2", "GBX2", "PAX2", "LHX1", "LHX5", "CA8", "SKOR2", "PTF1A", "ATOH1", "PAX6",
           "TFAP2B", "HOXA2", "HOXB2", "HOXB3", "SHOX2", "TCF7L2", "GATA3", "LMX1A", "TTR", "FOXP2"]
T0 = time.time()
def log(msg):
    print(f"[{time.time() - T0:7.0f}s] {msg}", flush=True)

# ---------------- reference: Braun 2023 via Census ----------------
import cellxgene_census
census = cellxgene_census.open_soma(census_version="2025-11-08")  # the release used (logs/projection.log)
log(f"census {census['census_info']['summary'].read().concat().to_pandas().set_index('label').loc['census_build_date','value']}")
ds = census["census_info"]["datasets"].read(value_filter=f"collection_id == '{COLLECTION}'").concat().to_pandas()
ds.to_csv(f"{OUT}/braun_datasets.tsv", sep="\t", index=False)
obs_cols = ["soma_joinid", "dataset_id", "tissue", "tissue_general", "cell_type", "development_stage", "assay",
            "suspension_type", "is_primary_data"]
ids = "[" + ",".join(f"'{d}'" for d in ds["dataset_id"]) + "]"
obs = cellxgene_census.get_obs(census, "homo_sapiens", value_filter=f"dataset_id in {ids} and is_primary_data == True",
                               column_names=obs_cols)
log(f"Braun primary cells in Census: {len(obs):,}")
obs["tissue"].value_counts().to_csv(f"{OUT}/braun_tissue_counts.tsv", sep="\t")
obs["cell_type"].value_counts().to_csv(f"{OUT}/braun_celltype_counts.tsv", sep="\t")

def region_of(t):
    t = str(t).lower()
    if "cerebell" in t: return "cerebellum"
    if any(k in t for k in ["pons", "medulla", "hindbrain", "rhombencephalon", "myelencephalon", "metencephalon"]): return "hindbrain"
    if "midbrain" in t or "mesencephalon" in t: return "midbrain"
    if any(k in t for k in ["diencephalon", "thalamus", "hypothalamus"]): return "diencephalon"
    if any(k in t for k in ["telencephalon", "cerebral cortex", "cortex", "hippocamp", "ganglionic", "striatum", "caudate", "putamen"]): return "telencephalon"
    if "choroid plexus" in t: return "choroid plexus"
    if "forebrain" in t or "prosencephalon" in t: return "forebrain (not split)"
    if t in ("brain", "head"): return "whole brain (not split)"
    return f"other: {t}"
def pcw_of(s):
    s = str(s)
    for tok in s.replace("-", " ").split():
        if tok[:-2].isdigit() and tok.endswith(("th", "st", "nd", "rd")): return float(tok[:-2])
    if s.startswith("Carnegie stage"):
        cs = int(s.split()[-1]); return {12: 4.5, 13: 4.5, 14: 5, 15: 5.5, 16: 5.5, 17: 6, 18: 6.5, 19: 7, 20: 7, 21: 7.5, 22: 7.5, 23: 8}.get(cs, np.nan)
    return np.nan
def coarse_class(ct):
    c = str(ct).lower()
    if "purkinje" in c: return "Purkinje"
    if any(k in c for k in ["radial glia", "radial glial", "neuroepithelial", "progenitor", "glioblast"]): return "progenitor/glia"
    if "neuroblast" in c: return "neuroblast"
    if "neuron" in c or "interneuron" in c or "granule" in c: return "neuron"
    if any(k in c for k in ["fibroblast", "endothelial", "pericyte", "erythro", "immune", "microglia", "macrophage", "leukocyte", "vascular", "mesenchymal", "smooth muscle"]): return "non-neural"
    if any(k in c for k in ["oligodendro", "astrocyte", "ependymal", "choroid"]): return "glia/other"
    return "other"
obs["region"] = obs["tissue"].map(region_of)
obs["pcw"] = obs["development_stage"].map(pcw_of)
obs["cclass"] = obs["cell_type"].map(coarse_class)
pd.crosstab(obs["tissue"], obs["region"]).to_csv(f"{OUT}/braun_tissue_to_region.tsv", sep="\t")
pd.crosstab(obs["region"], obs["cclass"]).to_csv(f"{OUT}/braun_region_by_class.tsv", sep="\t")
log("regions: " + obs["region"].value_counts().to_dict().__repr__())

rng = np.random.default_rng(0)
pick = (obs.groupby(["tissue", "cell_type"], observed=True, group_keys=False)
           .apply(lambda g: g.sample(min(len(g), CAP), random_state=0)))
log(f"stratified reference subsample: {len(pick):,} cells")
small = pick.sample(min(30000, len(pick)), random_state=1)

# genes: reference HVG (from a 30k subsample over all genes) ∪ query HVG ∪ markers
ref_small = cellxgene_census.get_anndata(census, "homo_sapiens", obs_coords=small["soma_joinid"].to_numpy(),
                                         column_names={"obs": ["soma_joinid"], "var": ["feature_id", "feature_name"]})
ref_small.var_names = ref_small.var["feature_id"].astype(str)
sc.pp.highly_variable_genes(ref_small, n_top_genes=2500, flavor="seurat_v3")
ref_hvg = set(ref_small.var_names[ref_small.var["highly_variable"]])
sym2ens = dict(zip(ref_small.var["feature_name"].astype(str), ref_small.var_names))
log(f"reference HVG: {len(ref_hvg)}")

# ---------------- query: the six Yang 2023 runs, strict-QC cells ----------------
fm = pd.read_csv(f"{FC}/results/cell_metadata.tsv.gz", sep="\t", index_col=0,
                 usecols=["Unnamed: 0", "sample", "leiden", "qc_strict"])
fm = fm[fm["qc_strict"]]
ann = pd.read_csv(f"{FC}/scripts/annotation.tsv", sep="\t")
fm["region_category"] = fm["leiden"].map(dict(zip(ann.leiden, ann.category)))
qs = []
for run, name in RUNS.items():
    a = sc.read_10x_h5(f"{CR}/{run}/outs/filtered_feature_bc_matrix.h5", gex_only=True)
    a.var_names = a.var["gene_ids"].astype(str)
    a = a[:, ~a.var_names.duplicated()].copy()
    a.obs_names = [f"{run}_{b}" for b in a.obs_names]
    a = a[a.obs_names.intersection(fm.index)].copy()
    qs.append(a)
q = sc.concat(qs, join="inner")
q.obs = q.obs.join(fm)
dmd = pd.read_csv(f"{DM}/results/cells_joined.tsv.gz", sep="\t", index_col=0, usecols=["cell", "celltype", "stage", "dp140"])
q.obs = q.obs.join(dmd)
log(f"query cells: {q.n_obs:,}")
qq = q.copy()
sc.pp.highly_variable_genes(qq, n_top_genes=2000, flavor="seurat_v3", batch_key="sample")
q_hvg = set(qq.var_names[qq.var["highly_variable"]])
del qq
marker_ids = {sym2ens[m] for m in MARKERS if m in sym2ens}
genes = sorted((ref_hvg | q_hvg | marker_ids) & set(q.var_names) & set(ref_small.var_names))
log(f"genes used: {len(genes)} (ref HVG {len(ref_hvg)}, query HVG {len(q_hvg)}, markers {len(marker_ids)})")
pd.Series(genes).to_csv(f"{OUT}/genes_used.tsv", sep="\t", index=False, header=False)

# ---------------- reference subsample with those genes ----------------
var_ids = ref_small.var.reset_index(drop=True)
var_join = cellxgene_census.get_var(census, "homo_sapiens", value_filter=None, column_names=["soma_joinid", "feature_id"])
gj = var_join.set_index("feature_id").loc[genes, "soma_joinid"].to_numpy()
ref = cellxgene_census.get_anndata(census, "homo_sapiens", obs_coords=pick["soma_joinid"].to_numpy(), var_coords=gj,
                                   column_names={"obs": ["soma_joinid"], "var": ["feature_id", "feature_name"]})
census.close()
ref.var_names = ref.var["feature_id"].astype(str)
ref.obs = ref.obs.merge(pick[["soma_joinid", "tissue", "cell_type", "region", "pcw", "cclass"]], on="soma_joinid", how="left")
ref = ref[:, genes].copy()
q = q[:, genes].copy()
log(f"reference matrix: {ref.shape}")

for a in (ref, q):
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
R = (ref.X.toarray() if sp.issparse(ref.X) else np.asarray(ref.X)).astype(np.float32)
Q = (q.X.toarray() if sp.issparse(q.X) else np.asarray(q.X)).astype(np.float32)
mu, sd = R.mean(0), R.std(0) + 1e-6
Rs = np.clip((R - mu) / sd, -10, 10).astype(np.float32)
Qs = np.clip((Q - mu) / sd, -10, 10).astype(np.float32)

# ---------------- method A: PCA projection + kNN ----------------
pca = PCA(n_components=50, random_state=0).fit(Rs)
Rp, Qp = pca.transform(Rs), pca.transform(Qs)
nn = NearestNeighbors(n_neighbors=K, metric="cosine").fit(Rp)
dist, idx = nn.kneighbors(Qp)
reg = ref.obs["region"].to_numpy()
cls = ref.obs["cclass"].to_numpy()
ctp = ref.obs["cell_type"].astype(str).to_numpy()
pcw = ref.obs["pcw"].to_numpy(dtype=float)
def vote(lbl):
    v = lbl[idx]
    top, frac = [], []
    for row in v:
        u, c = np.unique(row, return_counts=True)
        j = c.argmax(); top.append(u[j]); frac.append(c[j] / K)
    return np.array(top), np.array(frac)
q.obs["A_region"], q.obs["A_region_frac"] = vote(reg)
q.obs["A_class"], _ = vote(cls)
q.obs["A_celltype"], _ = vote(ctp)
q.obs["A_pcw"] = np.nanmedian(pcw[idx], axis=1)
q.obs.to_csv(f"{OUT}/query_cells_projection.tsv.gz", sep="\t")

def frac_table(df, by, col):
    t = pd.crosstab(df[by], df[col], normalize="index").round(3)
    t["n"] = df.groupby(by).size()
    return t
frac_table(q.obs, "sample", "A_region").to_csv(f"{OUT}/A_region_by_sample.tsv", sep="\t")
frac_table(q.obs, "sample", "A_class").to_csv(f"{OUT}/A_class_by_sample.tsv", sep="\t")
d4 = q.obs[q.obs["sample"].isin(["28126_D84", "19101_D137", "21792_D145", "21792_D89"]) & q.obs["celltype"].notna()]
d4 = d4.assign(stage_celltype=d4["sample"] + " | " + d4["celltype"].astype(str))
frac_table(d4, "stage_celltype", "A_region").to_csv(f"{OUT}/A_region_by_dmd_celltype.tsv", sep="\t")
pcw_tab = q.obs.groupby("sample")["A_pcw"].describe()[["count", "25%", "50%", "75%"]]
pcw_tab.to_csv(f"{OUT}/A_pcw_by_sample.tsv", sep="\t")
top_ct = (q.obs[q.obs["sample"] == "28126_D84"].groupby("A_celltype").size().sort_values(ascending=False).head(15))
top_ct.to_csv(f"{OUT}/A_D84_top_celltypes.tsv", sep="\t")
log("method A done")

# ---------------- method B: centroid correlation ----------------
key = ref.obs["region"].astype(str) + " | " + ref.obs["cclass"].astype(str)
keep = key.value_counts()
keep = keep[keep >= 100].index
cent = pd.DataFrame(R, columns=genes).groupby(key.to_numpy()).mean().loc[keep]
glob = R.mean(0)
centD = cent.to_numpy() - glob
q.obs["grp"] = q.obs["sample"].astype(str) + " | L" + q.obs["leiden"].astype(str)
rows = []
for g, ix in q.obs.groupby("grp").indices.items():
    if len(ix) < 50: continue
    v = Q[ix].mean(0) - glob
    r = np.array([spearmanr(v, c).statistic for c in centD])
    o = np.argsort(r)[::-1]
    rows.append(dict(group=g, n=len(ix), region_category=q.obs["region_category"].iloc[ix[0]],
                     best=keep[o[0]], r1=round(r[o[0]], 3), second=keep[o[1]], r2=round(r[o[1]], 3), third=keep[o[2]], r3=round(r[o[2]], 3)))
B = pd.DataFrame(rows).sort_values("group")
B.to_csv(f"{OUT}/B_centroid_corr_by_sample_cluster.tsv", sep="\t", index=False)
B["sample"] = B["group"].str.split(" | ", regex=False).str[0]
B["best_region"] = B["best"].str.split(" | ", regex=False).str[0]  # regex=False added 2026-12-08; the run split on spaces, so multi-word method-B labels were cut to the first word (method A, used in the article, is unaffected)
Bw = B.groupby(["sample", "best_region"])["n"].sum().unstack(fill_value=0)
Bw = (Bw.T / Bw.sum(1)).T.round(3)
Bw.to_csv(f"{OUT}/B_region_by_sample_cellweighted.tsv", sep="\t")
log("method B done")

# ---------------- agreement ----------------
grp_A = q.obs.groupby("grp")["A_region"].agg(lambda s: s.value_counts().index[0])
B["A_region_major"] = B["group"].map(grp_A)
B["agree"] = B["A_region_major"] == B["best_region"]
B.to_csv(f"{OUT}/AB_agreement_by_group.tsv", sep="\t", index=False)
print(frac_table(q.obs, "sample", "A_region").to_string())
print(pcw_tab.to_string())
print(Bw.to_string())
print("agreement (cell-weighted):", round((B["agree"] * B["n"]).sum() / B["n"].sum(), 3))
log("DONE")
