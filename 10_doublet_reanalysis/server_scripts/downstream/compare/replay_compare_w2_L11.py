#!/usr/bin/env python3
"""replay_compare_w2_L11.py: replay check of L11 (AUCell + limma) on the frozen old object (stage 2 wave 2, 2026-10-21).

Reads only; writes one new folder (--out). Run in the pyscenic environment (h5py, loompy, scipy), on ncnp-linux:
  PYTHONNOUSERSITE=1 PYTHONPATH=<L11 shim or none> python replay_compare_w2_L11.py --runs L11,L11_run2,... --out <dir>
Checks:
  A. input loom: mouse_full_new.loom of each run against the frozen 2026-04-28 loom (inputs_frozen/scenic/mouse_full.loom):
     matrix (exact), layers/counts (exact), Gene and CellID (exact), and nCount_RNA, nFeature_RNA, Sample (exact)
  B. same seed, repeated runs: per-nucleus AUC of every run equal to the first run (exact, max |diff| = 0); per-animal
     table and limma table byte-identical
  C. new seed against the 2026-04-28 AUCell (no seed; inputs_frozen/scenic/mouse_auc.loom): per regulon Pearson r over the
     3,482 nuclei (criterion RERUN_PLAN 3-3: r >= 0.999), per-nucleus max |diff|, and the per-animal mean max |diff|; the
     fraction of nucleus x regulon values that are identical
The limma comparison with the 2026-04 table is made locally (the old table is a local file), by rerun/tests/w2_replay_check.py.
"""
import os, sys, json, argparse, hashlib
import numpy as np, pandas as pd, h5py

ANIMALS12 = [f"{g}_{i}" for g in ("WT", "mdx23", "mdx52") for i in range(1, 5)]


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def auc_df(path):
    with h5py.File(path, "r") as f:
        a = f["col_attrs/RegulonsAUC"][:]
        ids = [x.decode() if isinstance(x, bytes) else x for x in f["col_attrs/CellID"][:]]
    return pd.DataFrame({n: a[n] for n in a.dtype.names}, index=ids)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--w2", default=(os.environ["DMD_SCI3_ROOT"] + "/doublet_reanalysis_2026-10-20/downstream/replay_w2"))
    ap.add_argument("--frozen", default=(os.environ["DMD_SCI3_ROOT"] + "/doublet_reanalysis_2026-10-20/inputs_frozen"))
    ap.add_argument("--runs", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=False)
    runs = a.runs.split(",")
    res = dict(runs=runs, A={}, B={}, C={})
    fz = h5py.File(os.path.join(a.frozen, "scenic", "mouse_full.loom"), "r")
    fz_ca = {k: fz[f"col_attrs/{k}"][:] for k in ("CellID", "nCount_RNA", "nFeature_RNA", "Sample")}
    fz_gene = fz["row_attrs/Gene"][:]; fz_m = fz["matrix"][:]; fz_c = fz["layers/counts"][:]
    for r in runs:
        with h5py.File(os.path.join(a.w2, r, "mouse_full_new.loom"), "r") as f:
            d = dict(matrix_shape=list(f["matrix"].shape),
                     matrix_equal=bool(f["matrix"].shape == fz_m.shape and np.array_equal(f["matrix"][:], fz_m)),
                     counts_equal=bool("layers/counts" in f and np.array_equal(f["layers/counts"][:], fz_c)),
                     gene_equal=bool(np.array_equal(f["row_attrs/Gene"][:], fz_gene)))
            for k, v in fz_ca.items():
                d[f"{k}_equal"] = bool(np.array_equal(f[f"col_attrs/{k}"][:], v))
            if not d["matrix_equal"] and f["matrix"].shape == fz_m.shape:
                d["matrix_max_abs_diff"] = float(np.abs(f["matrix"][:] - fz_m).max())
        res["A"][r] = d
    fz.close()
    first = auc_df(os.path.join(a.w2, runs[0], "mouse_auc_new.loom"))
    for r in runs[1:]:
        x = auc_df(os.path.join(a.w2, r, "mouse_auc_new.loom"))
        same_shape = list(x.index) == list(first.index) and list(x.columns) == list(first.columns)
        res["B"][r] = dict(same_cells_and_regulons=same_shape,
                           max_abs_diff=float(np.abs(x.values - first.values).max()) if same_shape else None,
                           F6C_md5_equal=md5(os.path.join(a.w2, r, "F6C_per_mouse_AUC.csv")) == md5(os.path.join(a.w2, runs[0], "F6C_per_mouse_AUC.csv")),
                           limma_md5_equal=md5(os.path.join(a.w2, r, "F6_limma_dp140_regulon_stats.csv")) == md5(os.path.join(a.w2, runs[0], "F6_limma_dp140_regulon_stats.csv")))
    old = auc_df(os.path.join(a.frozen, "scenic", "mouse_auc.loom"))
    regs = list(old.columns)
    assert list(first.index) == list(old.index) and sorted(first.columns) == sorted(regs)
    new = first[regs]
    r_per = np.array([np.corrcoef(new[c], old[c])[0, 1] if new[c].std() > 0 and old[c].std() > 0 else np.nan for c in regs])
    with h5py.File(os.path.join(a.frozen, "scenic", "mouse_full.loom"), "r") as f:
        samp = pd.Series([x.decode() if isinstance(x, bytes) else x for x in f["col_attrs/Sample"][:]], index=old.index)
    an_new = new.groupby(samp).mean().loc[ANIMALS12]; an_old = old.groupby(samp).mean().loc[ANIMALS12]
    pd.DataFrame({"regulon": regs, "pearson_r_nuclei": r_per, "max_abs_diff_nuclei": np.abs(new.values - old.values).max(0),
                  "max_abs_diff_animal_mean": np.abs(an_new.values - an_old.values).max(0),
                  "frac_identical_nuclei": (new.values == old.values).mean(0)}).to_csv(os.path.join(a.out, "L11_auc_new_vs_old_by_regulon.tsv"), sep="\t", index=False)
    res["C"] = dict(n_nuclei=len(new), n_regulons=len(regs), min_pearson_r=float(np.nanmin(r_per)), median_pearson_r=float(np.nanmedian(r_per)),
                    n_regulons_r_below_0999=int((r_per < 0.999).sum()), n_regulons_r_nan=int(np.isnan(r_per).sum()),
                    max_abs_diff_nuclei=float(np.abs(new.values - old.values).max()),
                    max_abs_diff_animal_mean=float(np.abs(an_new.values - an_old.values).max()),
                    frac_identical_values=float((new.values == old.values).mean()),
                    pooled_pearson_r=float(np.corrcoef(new.values.ravel(), old.values.ravel())[0, 1]))
    json.dump(res, open(os.path.join(a.out, "replay_compare_w2_L11.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
