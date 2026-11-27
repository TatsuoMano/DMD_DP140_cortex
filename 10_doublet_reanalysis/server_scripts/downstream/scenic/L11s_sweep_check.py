#!/usr/bin/env python3
"""L11s part 3: summary of the AUCell seed sweep and the reproduction of L11 by the preregistered seed (stage 3, 2026-10-22).

Called by L11s_seed_sweep.sh in the pyscenic environment (pandas, numpy) after the per-seed AUCell, export and limma.
Writes <sweep>/L11s_sweep.json (never overwritten):
  seeds                    the seeds of the sweep
  per_seed                 per seed: n nuclei, nominal regulons (limma P.Value < 0.05) with their names, limma prior d0 is
                           not in the CSV and is left to seed_sweep_limma_long.tsv
  reproduces_L11           seed 20261020 against the L11 outputs of the same variant: per-nucleus AUC (index, columns, max
                           |diff|), per-animal means (max |diff|, md5), limma table (max |diff| of logFC, t, P.Value, adj.P.Val;
                           md5). All must be exact (max |diff| 0 for AUC and the per-animal means; the limma table within 1e-12,
                           since the same R code runs on the same CSV) or the step stops with exit 1
Usage: L11s_sweep_check.py --l11 DIR --sweep DIR --seeds S1 S2 ...
"""
import argparse, hashlib, json, os, sys
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--l11", required=True); ap.add_argument("--sweep", required=True); ap.add_argument("--seeds", nargs="+", type=int, required=True)
a = ap.parse_args()
out = os.path.join(a.sweep, "L11s_sweep.json")
if os.path.exists(out):
    sys.exit(f"L11s: refusing to overwrite {out}")
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
PREREG = 20261020
if PREREG not in a.seeds:
    sys.exit("L11s: the preregistered seed 20261020 is not in the sweep")

per_seed = {}
for s in a.seeds:
    d = os.path.join(a.sweep, f"seed{s}")
    cells = pd.read_csv(os.path.join(d, "mouse_auc_matrix_with_loom_counts.csv.gz"), index_col=0)
    lim = pd.read_csv(os.path.join(d, "F6_limma_dp140_regulon_stats.csv"))
    if len(lim) != 192:
        sys.exit(f"L11s: seed {s} limma table has {len(lim)} rows")
    nom = sorted(lim.loc[lim["P.Value"] < 0.05, "regulon"])
    per_seed[str(s)] = dict(n_nuclei=int(len(cells)), n_regulons=int(sum(c.endswith("(+)") for c in cells.columns)),
                            nominal_n=len(nom), nominal=nom,
                            files={f: md5(os.path.join(d, f)) for f in ("F6C_per_mouse_AUC.csv", "F6_limma_dp140_regulon_stats.csv")})

# reproduction of L11 by the preregistered seed
d = os.path.join(a.sweep, f"seed{PREREG}")
new_c = pd.read_csv(os.path.join(d, "mouse_auc_matrix_with_loom_counts.csv.gz"), index_col=0)
old_c = pd.read_csv(os.path.join(a.l11, "mouse_auc_matrix_with_loom_counts.csv.gz"), index_col=0)
regs = [c for c in old_c.columns if c.endswith("(+)")]
same_frame = list(new_c.index) == list(old_c.index) and list(new_c.columns) == list(old_c.columns)
cell_diff = float(np.abs(new_c[regs].to_numpy(float) - old_c[regs].to_numpy(float)).max()) if same_frame else None
new_a = pd.read_csv(os.path.join(d, "F6C_per_mouse_AUC.csv")); old_a = pd.read_csv(os.path.join(a.l11, "F6C_per_mouse_AUC.csv"))
anim_same_frame = list(new_a.columns) == list(old_a.columns) and list(new_a.Sample) == list(old_a.Sample)
anim_diff = float(np.abs(new_a[regs].to_numpy(float) - old_a[regs].to_numpy(float)).max()) if anim_same_frame else None
new_l = pd.read_csv(os.path.join(d, "F6_limma_dp140_regulon_stats.csv")); old_l = pd.read_csv(os.path.join(a.l11, "F6_limma_dp140_regulon_stats.csv"))
lim_same_frame = list(new_l.regulon) == list(old_l.regulon)
lim_diff = {c: float(np.abs(new_l[c] - old_l[c]).max()) for c in ("logFC", "t", "P.Value", "adj.P.Val")} if lim_same_frame else None
ok = bool(same_frame and cell_diff == 0 and anim_same_frame and anim_diff == 0 and lim_same_frame
          and max(lim_diff.values()) <= 1e-12)
rep = dict(seed=PREREG, per_nucleus=dict(same_index_and_columns=same_frame, max_abs_diff=cell_diff),
           per_animal=dict(same_rows_and_columns=anim_same_frame, max_abs_diff=anim_diff,
                           md5_sweep=md5(os.path.join(d, "F6C_per_mouse_AUC.csv")), md5_L11=md5(os.path.join(a.l11, "F6C_per_mouse_AUC.csv"))),
           limma=dict(same_rows=lim_same_frame, max_abs_diff=lim_diff,
                      md5_sweep=md5(os.path.join(d, "F6_limma_dp140_regulon_stats.csv")),
                      md5_L11=md5(os.path.join(a.l11, "F6_limma_dp140_regulon_stats.csv"))),
           ok=ok)
rec = dict(step="L11s", seeds=a.seeds, preregistered_seed=PREREG, per_seed=per_seed, reproduces_L11=rep,
           nominal_range=[min(v["nominal_n"] for v in per_seed.values()), max(v["nominal_n"] for v in per_seed.values())])
json.dump(rec, open(out, "x"), indent=1)
print("L11s nominal per seed:", {k: v["nominal_n"] for k, v in per_seed.items()})
print("L11s reproduction of L11 by seed 20261020:", json.dumps(rep))
sys.exit(0 if ok else 1)
