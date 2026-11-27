#!/usr/bin/env python3
"""Digest of an scDRS h5ad, or of the L12 parts it is assembled from, so that the two can be compared on different hosts
without moving the h5ad (stage 2 wave 2, 2026-10-21; the ncnp-trx40 link through the Mac runs at well under 1 MB/s).
Read only. Prints JSON: shape, nnz, md5 of X as CSR (cells x genes; indptr and indices as int32, data as float64, indices
sorted within rows), md5 of the obs and var names (joined by newlines), md5 of the obs columns cell_type, Sample, Condition,
nCount_RNA (as strings), and the sum of X.
  h5ad_digest.py h5ad <file.h5ad>            (h5py only; no anndata needed)
  h5ad_digest.py parts <L12 folder>          (scipy.io.mmread of counts.mtx.gz, barcodes.tsv, genes.tsv, obs.csv)"""
import hashlib, json, sys
import numpy as np


def h(b):
    return hashlib.md5(b).hexdigest()


def names(a):
    return h("\n".join(a).encode())


def col(a):
    return h("\n".join(str(x) for x in a).encode())


def digest_csr(indptr, indices, data, shape):
    indptr = np.ascontiguousarray(indptr, dtype="<i4"); indices = np.ascontiguousarray(indices, dtype="<i4")
    data = np.ascontiguousarray(data, dtype="<f8")
    return dict(shape=list(map(int, shape)), nnz=int(len(data)), sum=float(data.sum()),
                indptr_md5=h(indptr.tobytes()), indices_md5=h(indices.tobytes()), data_md5=h(data.tobytes()))


mode, path = sys.argv[1], sys.argv[2]
if mode == "h5ad":
    import h5py, scipy.sparse as sp
    f = h5py.File(path, "r")
    dec = lambda a: [x.decode() if isinstance(x, bytes) else str(x) for x in a]
    X = sp.csr_matrix((f["X/data"][:], f["X/indices"][:], f["X/indptr"][:]), shape=tuple(f["X"].attrs["shape"]))
    X.sort_indices()
    def obs(k):
        g = f[f"obs/{k}"]
        if isinstance(g, h5py.Group):
            return np.array(dec(g["categories"][:]))[g["codes"][:]]
        return g[:]
    out = dict(X=digest_csr(X.indptr, X.indices, X.data, X.shape), obs_names=names(dec(f["obs/_index"][:])),
               var_names=names(dec(f["var/_index"][:])),
               obs={k: col(obs(k)) for k in ["cell_type", "Sample", "Condition"]} | {"nCount_RNA": col(np.asarray(obs("nCount_RNA")).astype(np.int64))})
elif mode == "parts":
    import scipy.io, scipy.sparse as sp, pandas as pd
    C = sp.csr_matrix(scipy.io.mmread(f"{path}/counts.mtx.gz").T); C.sort_indices()
    bc = open(f"{path}/barcodes.tsv").read().split("\n")[:-1]; genes = open(f"{path}/genes.tsv").read().split("\n")[:-1]
    o = pd.read_csv(f"{path}/obs.csv")
    assert list(o.barcode) == bc
    out = dict(X=digest_csr(C.indptr, C.indices, C.data, C.shape), obs_names=names(bc), var_names=names(genes),
               obs={k: col(o[k].values) for k in ["cell_type", "Sample", "Condition"]} | {"nCount_RNA": col(o.nCount_RNA.values.astype(np.int64))})
else:
    sys.exit("mode must be h5ad or parts")
print(json.dumps(out, indent=1, sort_keys=True))
