#!/usr/bin/env python3
"""T00: assemble the scDRS h5ad from the L12 parts (stage 2 wave 2, 2026-10-21; GAPS 31: the assembly of tl0234.h5ad was not
saved). Same layout as tl0234.h5ad: X = raw UMI counts as float64 CSR, cells x genes, indices sorted; obs indexed by the
barcode (string columns as categoricals; nCount_RNA and nFeature_RNA as int64; allowed_type as bool); var indexed by the gene
names, no columns. Run in the scDRS environment (anndata 0.11.4). Refuses to overwrite.
Usage: T00_assemble_h5ad.py <L12 folder> <out.h5ad>"""
import os, sys
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp, anndata as ad

src, out = sys.argv[1], sys.argv[2]
assert not os.path.exists(out), f"refusing to overwrite {out}"
bc = open(f"{src}/barcodes.tsv").read().split("\n")[:-1]
genes = open(f"{src}/genes.tsv").read().split("\n")[:-1]
C = scipy.io.mmread(f"{src}/counts.mtx.gz")                       # genes x nuclei
assert C.shape == (len(genes), len(bc)), (C.shape, len(genes), len(bc))
X = sp.csr_matrix(C.T, dtype=np.float64); X.sort_indices()
obs = pd.read_csv(f"{src}/obs.csv", dtype={"display_cluster": str, "subcluster": str, "cell_type_stage1": str})
assert list(obs.barcode) == bc, "obs.csv rows are not the barcodes"
obs = obs.set_index("barcode"); obs.index.name = None
for k in ["cell_type", "cell_type_stage1", "Sample", "Condition", "label_source", "display_cluster", "subcluster"]:
    obs[k] = obs[k].astype("category")
obs["nCount_RNA"] = obs["nCount_RNA"].astype(np.int64); obs["nFeature_RNA"] = obs["nFeature_RNA"].astype(np.int64)
obs["allowed_type"] = obs["allowed_type"].astype(bool)
assert np.array_equal(np.asarray(X.sum(axis=1)).ravel(), obs.nCount_RNA.values.astype(np.float64)), "nCount_RNA differs from the row sums"
A = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=pd.Index(genes)))
A.write_h5ad(out)
B = ad.read_h5ad(out)
assert B.shape == A.shape and (B.X != A.X).nnz == 0 and list(B.obs_names) == bc and list(B.var_names) == genes
print(f"assembled {out}: {A.n_obs} cells x {A.n_vars} genes, nnz {X.nnz}, total {X.sum():.0f}; cell types {A.obs.cell_type.nunique()}")
