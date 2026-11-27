#!/usr/bin/env python3
"""L11 part 3: per-nucleus AUCell table and per-animal mean AUCell (RERUN_PLAN.md 5-1 L11; GAPS 27, 30).

Called by L11_scenic_aucell.sh with the step environment of run_downstream.sh, in the pyscenic environment (loompy).
DR (doublet reanalysis, stage 2 wave 2, 2026-10-21): the 2026-04-28 run wrote its per-animal table with an inline heredoc
that was not kept (GAPS 30), and the per-nucleus table was dumped by hand on 2026-09-28 (2026-09-28_r4_unverifiable/
commands.log, 01:51:44). This script does both from files:
  1. mouse_auc_matrix_with_loom_counts.csv.gz: the 2026-09-28 dump, same code: index CellID, then loom_nCount_RNA,
     loom_nFeature_RNA, Sample from the input loom, then the 192 regulons in the order of the RegulonsAUC record of the
     AUCell loom. Added check: the two looms hold the same CellID in the same order.
  2. F6C_per_mouse_AUC.csv: Sample, Condition, then the regulons; one row per animal in the order WT_1-4, mdx23_1-4,
     mdx52_1-4; value = mean over the animal's PN_L6_Htr2c nuclei (the 2026-04 table equals this mean of the dumped
     per-nucleus table to 9.8e-17, analysis_regulon_depth.py). All 12 animals must be present.
  3. L11_aucell_run.json: seed, workers, inputs and outputs with md5, counts, package versions.
Checks in every mode: the loom genes equal the frozen feature list in order; 192 regulons, the same names as the frozen
regulon file; PN_L6_Htr2c nuclei equal the run manifest. Replay comparisons with the 2026-04-28 outputs are made by
compare/replay_compare_w2_L11.py, not here.
Usage (selfcheck, no step environment): L11_export_auc.py --auc A.loom --full F.loom --out DIR   (exports only)
"""
import os, sys, json, hashlib, argparse, re
import numpy as np, pandas as pd, loompy

ANIMALS12 = [f"{g}_{i}" for g in ("WT", "mdx23", "mdx52") for i in range(1, 5)]


def env_snapshot(out):
    """F18 (2026-10-21): digest and verdict of L11_env_snapshot.json (written by L11_scenic_aucell.sh before AUCell)."""
    f = os.path.join(out, "L11_env_snapshot.json")
    if not os.path.exists(f):
        return dict(file=None, matches_reference=None, note="no snapshot (run outside L11_scenic_aucell.sh)")
    s = json.load(open(f))
    return dict(file=os.path.basename(f), sha256=hashlib.sha256(open(f, "rb").read()).hexdigest(), digest=s.get("digest"),
                matches_reference=s.get("matches_reference"), reference_digest=(s.get("reference") or {}).get("digest"),
                n_entries=s.get("n_entries"), python=s.get("python"))


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def per_cell(auc_loom, full_loom):
    """The 2026-09-28 dump (commands.log 01:51:44), with the CellID check added."""
    with loompy.connect(auc_loom, "r", validate=False) as g:
        a = g.ca["RegulonsAUC"]
        df = pd.DataFrame({n: a[n] for n in a.dtype.names}, index=g.ca["CellID"])
    with loompy.connect(full_loom, "r", validate=False) as f:
        if list(f.ca["CellID"]) != list(df.index):
            raise SystemExit("L11: the AUCell loom and the input loom differ in CellID or its order")
        df.insert(0, "loom_nCount_RNA", f.ca["nCount_RNA"]); df.insert(1, "loom_nFeature_RNA", f.ca["nFeature_RNA"])
        df.insert(2, "Sample", f.ca["Sample"])
        genes = list(f.ra["Gene"])
    return df, genes


def per_animal(df):
    regs = [c for c in df.columns if c.endswith("(+)")]
    present = set(df["Sample"])
    if present != set(ANIMALS12):
        raise SystemExit(f"L11: animals in the loom are {sorted(present)}, not the 12 (a missing animal is never dropped silently)")
    m = df.groupby("Sample")[regs].mean().loc[ANIMALS12]
    m.insert(0, "Condition", [a.rsplit("_", 1)[0] for a in ANIMALS12])
    m.insert(0, "Sample", ANIMALS12)
    return m.reset_index(drop=True), regs


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--auc"); ap.add_argument("--full"); ap.add_argument("--out")
    a = ap.parse_args()
    if a.auc:   # selfcheck mode: export only, into a new folder
        os.makedirs(a.out, exist_ok=False)
        df, genes = per_cell(a.auc, a.full)
        df.to_csv(os.path.join(a.out, "mouse_auc_matrix_with_loom_counts.csv.gz"), compression="gzip")
        pa, _ = per_animal(df)
        pa.to_csv(os.path.join(a.out, "F6C_per_mouse_AUC.csv"), index=False)
        print(f"selfcheck export: {len(df)} nuclei x {df.shape[1] - 3} regulons -> {a.out}")
        return
    out = os.path.realpath(os.environ["DR_STEP_OUT"]); frozen = os.environ["FROZEN"]
    full_loom, auc_loom = os.path.join(out, "mouse_full_new.loom"), os.path.join(out, "mouse_auc_new.loom")
    df, genes = per_cell(auc_loom, full_loom)
    feats = [l.strip() for l in open(os.path.join(frozen, "scenic", "mouse_full_loom_features.txt")) if l.strip()]
    if genes != feats:
        raise SystemExit("L11: the loom genes differ from the frozen feature list (content or order)")
    regs = [c for c in df.columns if c.endswith("(+)")]
    reg_file = os.path.join(frozen, "scenic", "mouse_regulons.csv")
    frozen_regs = sorted({m + "(+)" for m in re.findall(r"^([^,\s]+),", "\n".join(open(reg_file).read().splitlines()[3:]), re.M)})
    if len(regs) != 192 or sorted(regs) != frozen_regs:
        raise SystemExit(f"L11: {len(regs)} regulons in the AUCell loom; the frozen file names {len(frozen_regs)}; they must be the same 192")
    if not np.isfinite(df[regs].to_numpy(float)).all():
        raise SystemExit("L11: non-finite AUC values")
    man = json.load(open(os.environ["DR_RUN_MANIFEST"]))
    n_pn = int(man["PN_L6_Htr2c"]["total"])
    if len(df) != n_pn:
        raise SystemExit(f"L11: {len(df)} nuclei in the loom, the run manifest has {n_pn} PN_L6_Htr2c")
    pa, _ = per_animal(df)
    f1 = os.path.join(out, "mouse_auc_matrix_with_loom_counts.csv.gz"); f2 = os.path.join(out, "F6C_per_mouse_AUC.csv")
    for f in (f1, f2):
        if os.path.exists(f):
            raise SystemExit(f"L11: refusing to overwrite {f}")
    df.to_csv(f1, compression="gzip")
    pa.to_csv(f2, index=False)
    vers = {}
    for mod in ("numpy", "pandas", "scipy", "loompy", "pyscenic", "ctxcore", "dask", "numba"):
        try:
            vers[mod] = __import__(mod).__version__
        except Exception as e:   # recorded, not fatal: the versions are provenance
            vers[mod] = f"not importable here: {type(e).__name__}"
    rec = dict(step=os.environ.get("DR_STEP"), mode=os.environ.get("DR_MODE"), variant=os.environ.get("VARIANT"),
               seed=int(os.environ["L11_SEED"]), num_workers=int(os.environ["DR_WORKERS"]),
               regulons=dict(file=reg_file, md5=md5(reg_file), n=len(regs)),
               features=dict(n=len(genes), md5=md5(os.path.join(frozen, "scenic", "mouse_full_loom_features.txt"))),
               n_nuclei=len(df), nuclei_per_animal={k: int(v) for k, v in df["Sample"].value_counts().loc[ANIMALS12].items()},
               files={os.path.basename(p): md5(p) for p in (full_loom, auc_loom, f1, f2)},
               python=sys.version.split()[0], packages=vers, pythonpath=os.environ.get("PYTHONPATH", ""),
               python_env_snapshot=env_snapshot(out),
               note="AUCell of the frozen 192 regulons on the frozen 6,339 features (author decision D3; addendum 1 A6 D-g)")
    if rec["python_env_snapshot"].get("matches_reference") is not True and os.environ.get("DR_DRIVER_RUN") == "1":
        raise SystemExit("L11: no matching Python environment snapshot (audit wave-2 review F18)")
    jf = os.path.join(out, "L11_aucell_run.json")
    if os.path.exists(jf):
        raise SystemExit(f"L11: refusing to overwrite {jf}")
    json.dump(rec, open(jf, "w"), indent=1)
    print(f"L11 export: {len(df)} nuclei, {len(regs)} regulons, 12 animals -> {f1}, {f2}")


if __name__ == "__main__":
    main()
