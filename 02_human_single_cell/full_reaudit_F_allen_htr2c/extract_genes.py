"""Extract a handful of genes per cell from large CSR h5ad files without loading them.

Runs on home-linux (~/projects/DMD-research/reaudit_2026-09-03/). Writes one parquet per dataset
with per-cell counts for the requested genes plus total UMI, joined to the obs columns present.
"""
import sys, os, time
import h5py, numpy as np, pandas as pd, scipy.sparse as sp

OUT = os.path.expanduser("~/projects/DMD-research/reaudit_2026-09-03/extracted")
os.makedirs(OUT, exist_ok=True)

HUMAN = ["HTR2C","DMD","SLC17A7","GAD1","CUX2","RORB","THEMIS","FEZF2","BCL11B","SYT6","FOXP2","TLE4",
         "TSHZ2","NXPH1","CRYM","SULF2","SEMA3E","ADRA2A","NR4A2","HTR2A","CCN2","SNCG","LAMP5","PVALB","SST","VIP",
         "AQP4","MOG","PDGFRA","CX3CR1"]
MOUSE = [g.capitalize() if g not in ("CCN2",) else "Ccn2" for g in HUMAN]

def read_obs(h, keys):
    obs = h["obs"]; out = {}
    idx = obs.attrs.get("_index", "_index")
    out["_index"] = obs[idx][:].astype(str)
    for k in keys:
        if k not in obs: continue
        d = obs[k]
        if isinstance(d, h5py.Group) and "categories" in d:
            cats = d["categories"][:].astype(str); codes = d["codes"][:]
            out[k] = np.where(codes >= 0, cats[np.clip(codes, 0, None)], "NA")
        else:
            v = d[:]; out[k] = v.astype(str) if v.dtype.kind in "OSU" else v
    return pd.DataFrame(out)

def extract(path, genes, tag, use_raw=False, obs_keys=(), chunk=100_000):
    t0 = time.time()
    with h5py.File(path) as h:
        var = h["raw/var"] if use_raw else h["var"]
        symcol = "gene_symbol" if "gene_symbol" in var else "feature_name"
        syms = var[symcol]
        if isinstance(syms, h5py.Group):
            cats = syms["categories"][:].astype(str); syms = cats[syms["codes"][:]]
        else:
            syms = syms[:].astype(str)
        col = {g: int(np.where(syms == g)[0][0]) for g in genes if (syms == g).any()}
        missing = [g for g in genes if g not in col]
        X = h["raw/X"] if use_raw else h["X"]
        n, m = X.attrs["shape"]; indptr = X["indptr"][:]
        cols = np.array(list(col.values())); names = list(col.keys())
        rows_out = []; tot = []
        for s in range(0, n, chunk):
            e = min(s + chunk, n); a, b = indptr[s], indptr[e]
            data = X["data"][a:b]; ind = X["indices"][a:b]
            csr = sp.csr_matrix((data, ind, indptr[s:e + 1] - a), shape=(e - s, m))
            tot.append(np.asarray(csr.sum(axis=1)).ravel())
            rows_out.append(csr[:, cols].toarray())
            print(f"  {tag}: {e}/{n} rows  {time.time()-t0:.0f}s", flush=True)
        M = np.vstack(rows_out)
        obs = read_obs(h, obs_keys)
    df = pd.DataFrame(M, columns=names); df["total_umi"] = np.concatenate(tot)
    df = pd.concat([obs.reset_index(drop=True), df], axis=1)
    df.to_parquet(f"{OUT}/{tag}.parquet")
    print(f"{tag}: wrote {len(df)} cells x {len(names)} genes; missing {missing}; {time.time()-t0:.0f}s", flush=True)

which = sys.argv[1] if len(sys.argv) > 1 else "all"
A = (os.environ["SERVER_MNT"] + "/" + "HDD1/data/allen-whb/expression_matrices")
if which in ("whb", "all"):
    extract(f"{A}/WHB-10Xv3/20240330/WHB-10Xv3-Neurons-raw.h5ad", HUMAN, "WHB_neurons", obs_keys=["cell_label","anatomical_division_label"])
    extract(f"{A}/WHB-10Xv3/20240330/WHB-10Xv3-Nonneurons-raw.h5ad", HUMAN, "WHB_nonneurons", obs_keys=["cell_label","anatomical_division_label"])
if which in ("seaad", "all"):
    extract((os.environ["SERVER_MNT"] + "/" + "HDD1/data/sea-ad/SEAAD_MTG_whole_taxonomy.h5ad"), HUMAN, "SEAAD_MTG", use_raw=True,
            obs_keys=["Subclass","Supertype","Class","donor_id","Neurotypical reference","Cognitive status","ADNC","sex","Age at death","Number of UMIs"])
if which in ("wmb", "all"):
    for v, parts in [("WMB-10Xv3", ["Isocortex-1","Isocortex-2"]), ("WMB-10Xv2", ["Isocortex-1","Isocortex-2","Isocortex-3","Isocortex-4"])]:
        for p in parts:
            d = "20230630"
            extract(f"{A}/{v}/{d}/{v}-{p}-raw.h5ad", MOUSE, f"{v}_{p}", obs_keys=["cell_label","anatomical_division_label"])
