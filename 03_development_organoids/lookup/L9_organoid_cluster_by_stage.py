"""L9 (2026-09-29): organoid 18 Seurat clusters x 4 collection times: cells, cells with isoform data,
DP140+ cells; HTR2C detection where it can be taken from existing outputs.
Inputs (read-only):
  A = Analysis/2026-09-03_full_reaudit/L_panel_data/data/organoid_umap_coords.csv
      (per-cell export of combined_seurat_FINAL.rds by L_panel_data/server_scripts/export_organoid_umap.R;
       columns barcode, UMAP_1/2, celltype, seurat_clusters, sample, days, cell_category, DP140_label)
  B = Analysis/2026-04-27_results_inventory/F2_organoid_annotation/F2_celltype_DP140_by_time.csv
      (final_celltype x days: n, n_DP140, n_HTR2C, pct_HTR2C; F2_final_annotation_script.R L84-95,
       HTR2C_pos = FetchData(sobj,"HTR2C") > 0)
  C = .../F2_cluster_DP140_HTR2C_overlap.csv.deprecated_buggy (per Seurat cluster pooled over time;
       n_HTR2C column used only as a cross-check, its DP140 columns are the known bug = all 0)
Output: lookup/scripts/out/L9_organoid_cluster_by_stage.tsv and ..._category.tsv"""
import os, pandas as pd, numpy as np
R = (os.environ["DMD_ROOT"])
A = pd.read_csv(f"{R}/Analysis/2026-09-03_full_reaudit/L_panel_data/data/organoid_umap_coords.csv")
B = pd.read_csv(f"{R}/Analysis/2026-04-27_results_inventory/F2_organoid_annotation/F2_celltype_DP140_by_time.csv")
C = pd.read_csv(f"{R}/Analysis/2026-04-27_results_inventory/F2_organoid_annotation/F2_cluster_DP140_HTR2C_overlap.csv.deprecated_buggy")
OUT = f"{R}/Manuscript/Reviews/nc_rebuild_2026-09-28/lookup/scripts/out"; os.makedirs(OUT, exist_ok=True)
print("cells", len(A), "DP140_label", A.DP140_label.value_counts().to_dict())
print("cells by day", A.days.value_counts().sort_index().to_dict())
print("DP140+ by day", A[A.DP140_label=="DP140+"].days.value_counts().sort_index().to_dict())
A["pos"] = A.DP140_label.eq("DP140+"); A["iso"] = A.days.ne(89)   # D89 run (21792_D89) has no Iso-Seq
g = A.groupby(["seurat_clusters","celltype","days"]).agg(n_cells=("pos","size"), n_DP140=("pos","sum")).reset_index()
g["n_isoform"] = np.where(g.days.eq(89), 0, g.n_cells)
g["n_DP140"] = np.where(g.days.eq(89), np.nan, g.n_DP140)
g["pct_DP140_of_isoform"] = 100*g.n_DP140/g.n_isoform.replace(0,np.nan)
# HTR2C: the per-celltype table is per cluster for every label that is one cluster
lab2cl = A.groupby("celltype").seurat_clusters.unique().to_dict()
single = {k for k,v in lab2cl.items() if len(v)==1}
print("labels spanning >1 cluster:", {k:list(v) for k,v in lab2cl.items() if len(v)>1})
Bm = B.rename(columns={"final_celltype":"celltype"})
g = g.merge(Bm[["celltype","days","n","n_DP140","n_HTR2C","pct_HTR2C"]].rename(columns={"n":"n_B","n_DP140":"nDP140_B"}), on=["celltype","days"], how="left")
multi = ~g.celltype.isin(single)
g.loc[multi, ["n_HTR2C","pct_HTR2C"]] = np.nan   # label spans 2 clusters: per-cluster split not in any local output
# consistency checks against B (single-cluster labels)
s = g[~multi]; assert (s.n_cells==s.n_B).all(); assert ((s.days==89)|(s.n_DP140==s.nDP140_B)).all()
g = g.drop(columns=["n_B","nDP140_B"]).sort_values(["seurat_clusters","days"])
g.to_csv(f"{OUT}/L9_organoid_cluster_by_stage.tsv", sep="\t", index=False)
pd.set_option("display.width",220); pd.set_option("display.max_rows",200)
print(g.to_string(index=False))
# pooled per cluster (cross-check vs C.n_total and C.n_HTR2C)
pc = A.groupby("seurat_clusters").agg(n_total=("pos","size"), n_iso=("iso","sum"), n_DP140=("pos","sum")).reset_index()
pc = pc.merge(C[["seurat_clusters","n_total","n_HTR2C","pct_HTR2C"]].rename(columns={"n_total":"n_total_C"}), on="seurat_clusters")
assert (pc.n_total==pc.n_total_C).all()
print(pc.to_string(index=False))
# label totals of multi-cluster labels, HTR2C by day (from B)
print(B[B.final_celltype.isin(["DeepPN_L6","outerRG"])].sort_values(["final_celltype","days"]).to_string(index=False))
# broad categories (Supplementary Note 2 grouping) and the named totals
cat = A.groupby("cell_category").agg(n=("pos","size"), n_iso=("iso","sum"), n_DP140=("pos","sum")).reset_index()
cat.to_csv(f"{OUT}/L9_organoid_category.tsv", sep="\t", index=False); print(cat.to_string(index=False))
def tot(cl): m = A.seurat_clusters.isin(cl); return int(m.sum()), int((m&A.iso).sum()), int((m&A.pos).sum())
for nm, cl in {"RG 7,11,14":[7,11,14],"oRG 9,12":[9,12],"cycling 16":[16],"newborn 1,2,8":[1,2,8],"immature deep-PN 0":[0],
               "mature deep-PN 4,5,6":[4,5,6],"IN 13":[13],"CR 10":[10],"CP 15":[15],"mixed 3":[3],"vascular 17":[17],
               "NewbornN_DeepPN 1":[1],"DeepPN_L6_mature 4":[4],"mixed+vascular 3,17":[3,17]}.items():
    print(nm, tot(cl))
# stage-level Fisher tests of Figure 2F, recomputed from the per-cell table
from scipy.stats import fisher_exact
for d in (84,137,145):
    x = A[A.days==d]; a = int((x.seurat_clusters.eq(1)&x.pos).sum()); b = int(x.seurat_clusters.eq(1).sum())-a
    c = int((~x.seurat_clusters.eq(1)&x.pos).sum()); e = int((~x.seurat_clusters.eq(1)).sum())-c
    orr, p = fisher_exact([[a,b],[c,e]]); print(f"D{d}: C1 {a}/{a+b} vs others {c}/{c+e}  OR={orr:.2f} p={p:.2e}")
