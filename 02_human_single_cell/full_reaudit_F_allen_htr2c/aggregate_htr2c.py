"""Aggregate HTR2C / DMD detection by cell class in three Allen datasets.

Runs on home-linux after extract_genes.py. Output: small CSVs in
~/projects/DMD-research/reaudit_2026-09-03/aggregated/ (copied back to the repository).
"""
import os, glob
import numpy as np, pandas as pd

BASE = os.path.expanduser("~/projects/DMD-research/reaudit_2026-09-03")
EX = f"{BASE}/extracted"; OUT = f"{BASE}/aggregated"; os.makedirs(OUT, exist_ok=True)
GENES = ["HTR2C", "DMD", "FEZF2", "BCL11B", "SYT6", "FOXP2", "TLE4", "TSHZ2", "NXPH1", "CRYM", "THEMIS", "CUX2", "RORB", "SLC17A7", "GAD1", "HTR2A"]

def summarize(df, by, genes, tag, min_cells=20):
    g = df.groupby(by, observed=True)
    rows = []
    for key, sub in g:
        if len(sub) < min_cells: continue
        cp10k = sub[genes].div(sub.total_umi, axis=0) * 1e4
        r = dict(zip(by if isinstance(by, list) else [by], key if isinstance(key, tuple) else (key,)))
        r["n_cells"] = len(sub); r["median_umi"] = float(sub.total_umi.median())
        for ge in genes:
            if ge not in sub: continue
            r[f"{ge}_pct_pos"] = 100 * float((sub[ge] > 0).mean())
            r[f"{ge}_mean_cp10k"] = float(cp10k[ge].mean())
        rows.append(r)
    out = pd.DataFrame(rows); out.to_csv(f"{OUT}/{tag}.csv", index=False); return out

# ---------------- WHB (Siletti 2023) ----------------
M = (os.environ["SERVER_MNT"] + "/" + "HDD1/data/allen-whb/metadata")
meta = pd.read_csv(f"{M}/WHB-10Xv3/20241115/cell_metadata.csv", usecols=["cell_label", "donor_label", "cluster_alias", "region_of_interest_label", "anatomical_division_label"])
mem = pd.read_csv(f"{M}/WHB-taxonomy/20240330/cluster_to_cluster_annotation_membership.csv")
sup = mem[mem.cluster_annotation_term_set_name == "supercluster"][["cluster_alias", "cluster_annotation_term_name"]].rename(columns={"cluster_annotation_term_name": "supercluster"})
clu = mem[mem.cluster_annotation_term_set_name == "cluster"][["cluster_alias", "cluster_annotation_term_name"]].rename(columns={"cluster_annotation_term_name": "cluster"})
meta = meta.merge(sup, on="cluster_alias", how="left").merge(clu, on="cluster_alias", how="left")
neu = pd.read_parquet(f"{EX}/WHB_neurons.parquet").drop(columns=["anatomical_division_label"], errors="ignore")
nn = pd.read_parquet(f"{EX}/WHB_nonneurons.parquet").drop(columns=["anatomical_division_label"], errors="ignore")
whb = pd.concat([neu, nn]).merge(meta, left_on="_index", right_on="cell_label", how="left")
whb["roi"] = whb.region_of_interest_label.str.replace("Human ", "", regex=False)
NEOCTX_EXCLUDE = {"Pir", "CA1", "CA1C-CA3C", "CA1U-CA2U-CA3U", "CA4C-DGC", "Sub", "MEC", "Cla", "BL", "CEN", "BNST", "BM", "La", "CoA", "Idg", "Ig", "DG", "HiH", "SEP", "Pro", "CA2U-CA3U", "CA1R-CA2R-CA3R", "ATA", "MEC", "Ent"}
whb["neocortex"] = (whb.anatomical_division_label == "Cerebral cortex") & (~whb.roi.isin(NEOCTX_EXCLUDE))
ctx = whb[whb.neocortex]
print("WHB neocortex cells:", len(ctx), "donors:", ctx.donor_label.nunique(), "ROIs:", sorted(ctx.roi.unique()))
summarize(ctx, "supercluster", GENES, "WHB_neocortex_by_supercluster")
summarize(ctx, ["supercluster", "donor_label"], GENES, "WHB_neocortex_by_supercluster_donor")
summarize(ctx, ["supercluster", "cluster"], GENES, "WHB_neocortex_by_cluster", min_cells=50)
# composition of HTR2C+ neurons
exc = ctx[ctx.supercluster.isin(["Upper-layer intratelencephalic", "Deep-layer intratelencephalic", "Deep-layer near-projecting", "Deep-layer corticothalamic and 6b"])]
comp = exc.assign(pos=exc.HTR2C > 0).groupby("supercluster", observed=True).pos.agg(["size", "sum"]).rename(columns={"size": "n", "sum": "HTR2C_pos"})
comp["pct_of_all_HTR2Cpos"] = 100 * comp.HTR2C_pos / comp.HTR2C_pos.sum(); comp.to_csv(f"{OUT}/WHB_neocortex_HTR2Cpos_composition.csv")
print(comp)

# ---------------- SEA-AD MTG ----------------
sea = pd.read_parquet(f"{EX}/SEAAD_MTG.parquet")
print("SEA-AD cells:", len(sea), "donors:", sea.donor_id.nunique())
summarize(sea, "Subclass", GENES, "SEAAD_by_subclass")
summarize(sea, ["Subclass", "donor_id"], GENES, "SEAAD_by_subclass_donor")
ref = sea[sea["Neurotypical reference"].astype(str).isin(["True", "true", "1"])]
print("SEA-AD neurotypical reference cells:", len(ref), "donors:", ref.donor_id.nunique())
summarize(ref, "Subclass", GENES, "SEAAD_ref_by_subclass")
summarize(ref, ["Subclass", "donor_id"], GENES, "SEAAD_ref_by_subclass_donor")
summarize(ref, ["Subclass", "Supertype"], GENES, "SEAAD_ref_by_supertype", min_cells=50)

# ---------------- WMB isocortex ----------------
ann = pd.read_csv(f"{BASE}/abc_meta/WMB-10X_20231215_views_cell_metadata_with_cluster_annotation.csv",
                  usecols=["cell_label", "region_of_interest_acronym", "donor_label", "class", "subclass", "supertype", "cluster"])
parts = [pd.read_parquet(p) for p in sorted(glob.glob(f"{EX}/WMB-10X*_Isocortex-*.parquet"))]
wmb = pd.concat(parts).merge(ann, left_on="_index", right_on="cell_label", how="left")
print("WMB isocortex cells:", len(wmb), "annotated:", wmb["class"].notna().sum())
MG = [g.capitalize() for g in GENES]
summarize(wmb, "subclass", MG, "WMB_isocortex_by_subclass")
summarize(wmb, ["subclass", "supertype"], MG, "WMB_isocortex_by_supertype", min_cells=50)
summarize(wmb, ["class", "subclass", "region_of_interest_acronym"], MG, "WMB_isocortex_by_subclass_region", min_cells=50)
glut = wmb[wmb["class"].astype(str).str.contains("Glut", na=False) & wmb.subclass.astype(str).str.contains("CTX|IT|ET|NP|CT|L6b", na=False)]
comp = glut.assign(pos=glut.Htr2c > 0).groupby("subclass", observed=True).pos.agg(["size", "sum"]).rename(columns={"size": "n", "sum": "Htr2c_pos"})
comp["pct_of_all_Htr2cpos"] = 100 * comp.Htr2c_pos / comp.Htr2c_pos.sum(); comp.to_csv(f"{OUT}/WMB_isocortex_Htr2cpos_composition.csv")
print(comp.sort_values("Htr2c_pos", ascending=False))
print("done")
