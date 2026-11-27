#!/usr/bin/env python3
"""G3a: PN_L6_Htr2c per-animal module scores (CW Down-113, CW Up-23; PB Down-31 as a reproduction check).
Formula of K_pb_modules/analysis_pb_modules.py section 1: per-animal mean of the per-cell module (mean log-normalised
expression of the set), normalised to the WT animal mean; steps Dp427-only = WT - mdx23, Dp140-loss = mdx23 - mdx52.
Welch t on the normalised values, exact permutation over all 70 splits, Kruskal-Wallis over the three groups (4 animals each).
Added here: WT vs mdx52 Welch t. Input: K_pb_modules/data/per_animal_celltype_modules.csv; cross-checked against the
per-animal means recomputed from K_pb_modules/data/per_cell_modules_all_celltypes.csv.
Outputs: G3a_pn_per_animal_summary.tsv, G3a_pn_per_animal_values.tsv."""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import numpy as np, pandas as pd
from scipy import stats
from _la_common import *
check_genesets()
agg = pd.read_csv(f"{KD}/per_animal_celltype_modules.csv"); pn = agg[agg.celltype == "PN_L6_Htr2c"].copy()
cell = pd.read_csv(f"{KD}/per_cell_modules_all_celltypes.csv"); cell = cell[cell.celltype42 == "PN_L6_Htr2c"]
N_PN = DR.expected_n("PN_L6_Htr2c")   # retargeted: the fixed 3482 of the old object, now from dr_manifest.json
SETS = (["CW_Down113", "CW_Up23", "PB_Down31"] if NAMING == "old"
        else ["CW_Down", "CW_Up", "PB_Down", "CW_Down113_old", "CW_Up23_old", "PB_Down31_old"])
SIZES = set_status(SETS)   # retargeted (audit F02): sizes from L06; an empty new set is not scorable and is not tested
EMPTY = [s for s in SETS if SIZES[s] == 0]
TESTED = [s for s in SETS if s not in EMPTY]
assert len(cell) == N_PN and pn.n_cells.sum() == N_PN
assert all((pn.Condition == c).sum() == 4 for c in GENOS), "the 4/4/4 design of the summary column"
for s in EMPTY:   # L07 keeps the column of an empty set, with no score in it
    assert cell[s].isna().all() and pn[s].isna().all(), (s, "an empty set carries scores")
assert np.isfinite(cell[TESTED].to_numpy(float)).all() and np.isfinite(pn[TESTED].to_numpy(float)).all(), "non-finite score in a non-empty set"
chk = cell.groupby("Sample")[TESTED].mean()
assert np.allclose(chk.loc[pn.Sample].values, pn[TESTED].values, atol=1e-10)
rows, vals = [], []
for s in TESTED:
    g = {c: pn.loc[pn.Condition == c, s].values for c in GENOS}; k = g["WT"].mean(); n = {c: g[c] / k for c in GENOS}
    for c in GENOS:
        for smp, v in zip(pn.loc[pn.Condition == c, "Sample"], n[c]):
            vals.append(dict(set=s, Condition=c, Sample=smp, n_nuclei=int(pn.set_index("Sample").loc[smp, "n_cells"]), raw_mean=v * k, WT_normalised=v))
    rows.append(dict(set=s, n_animals_per_group="4/4/4",
                     WT_mean=n["WT"].mean(), WT_sd=n["WT"].std(ddof=1), mdx23_mean=n["mdx23"].mean(), mdx23_sd=n["mdx23"].std(ddof=1),
                     mdx52_mean=n["mdx52"].mean(), mdx52_sd=n["mdx52"].std(ddof=1),
                     step427_WT_minus_mdx23=n["WT"].mean() - n["mdx23"].mean(), step140_mdx23_minus_mdx52=n["mdx23"].mean() - n["mdx52"].mean(),
                     kruskal_H=stats.kruskal(*[g[c] for c in GENOS]).statistic, kruskal_p=stats.kruskal(*[g[c] for c in GENOS]).pvalue,
                     welch_t_23_vs_52=stats.ttest_ind(n["mdx23"], n["mdx52"], equal_var=False).statistic,
                     welch_p_23_vs_52=stats.ttest_ind(n["mdx23"], n["mdx52"], equal_var=False).pvalue,
                     exact_perm_p_23_vs_52=exact_p(g["mdx23"], g["mdx52"]),
                     welch_t_WT_vs_52=stats.ttest_ind(n["WT"], n["mdx52"], equal_var=False).statistic,
                     welch_p_WT_vs_52=stats.ttest_ind(n["WT"], n["mdx52"], equal_var=False).pvalue,
                     WT_raw_mean=k))
res = pd.DataFrame(rows)
# retargeted (audit F02): one status row per set; an empty new set is recorded as not scorable, the others as tested
pd.DataFrame([dict(set=s, n_genes=SIZES[s], status=("not scorable: empty set" if s in EMPTY else "tested")) for s in SETS]).to_csv(
    f"{OUT}/G3a_set_status.tsv", sep="\t", index=False)
for s in EMPTY:
    print(f"[retarget] {s}: not scorable: empty set (L06); not tested; the other sets are tested")
# reproduction of the saved values (K_pb_modules/pn_per_animal_modules.csv)
import os
_old_f = f"{K}/pn_per_animal_modules.csv"
_COLS = ["mdx23", "mdx52", "step140", "welch_p_23_vs_52", "exact_p_23_vs_52", "kruskal_p"]
if os.path.exists(_old_f):
    old = pd.read_csv(_old_f).set_index("set")
    _miss_cols = [c for c in _COLS if c not in old.columns]
    if DR.VARIANT in DR.REPLAY_VARIANTS:
        _rep = [(s, s) for s in TESTED if s in old.index]
        if NAMING == "new":
            # replay_e2e (server L06/L07 naming on the frozen old object): the _old sets, and the new sets, which L06 rebuilds
            # identically on the old object, must reproduce the old rows of the old-named reference file
            _base = {"CW_Down": "CW_Down113", "CW_Up": "CW_Up23", "PB_Down": "PB_Down31"}
            _rep += [(s, s[:-4] if s.endswith("_old") else _base[s]) for s in TESTED if s not in old.index]
        _ok = not _miss_cols and len(_rep) == len(TESTED) and all(so in old.index for _, so in _rep)
        assert _ok, ("replay: every set must be reproduced", _rep, _miss_cols)
    else:
        # new-data mirror (audit F04): the file is the M02 output of this mirror (analysis_pb_modules.py rerun); when it
        # exists it must hold every tested set under its own name and the compared columns (schema mismatch stops), and the
        # check compares every tested set; it is never compared with the old values
        _absent = [s for s in TESTED if s not in old.index]
        if _miss_cols or _absent:
            raise SystemExit(f"schema mismatch: K_pb_modules/pn_per_animal_modules.csv in the {DR.VARIANT} mirror lacks the tested sets "
                             f"{_absent} or the columns {_miss_cols}")
        _rep = [(s, s) for s in TESTED]
    assert len(_rep) == len(TESTED) > 0, "the reproduction check would compare nothing"
    print(f"[retarget] reproduction of K_pb_modules/pn_per_animal_modules.csv in the {DR.VARIANT} mirror: {_rep}")
else:
    if DR.VARIANT in DR.REPLAY_VARIANTS:
        raise SystemExit("replay mirror lacks K_pb_modules/pn_per_animal_modules.csv")
    _rep = []
    print(f"[retarget] reference table not built yet: pn_per_animal_modules.csv absent in the {DR.VARIANT} mirror (written by analysis_pb_modules.py, M02); reproduction check not run")
for s, so in _rep:
    r = res.set_index("set").loc[s]
    for a, b in [("mdx23_mean", "mdx23"), ("mdx52_mean", "mdx52"), ("step140_mdx23_minus_mdx52", "step140"), ("welch_p_23_vs_52", "welch_p_23_vs_52"), ("exact_perm_p_23_vs_52", "exact_p_23_vs_52"), ("kruskal_p", "kruskal_p")]:
        assert abs(r[a] - old.loc[so, b]) < 1e-9, (s, so, a, r[a], old.loc[so, b])
res.to_csv(f"{OUT}/G3a_pn_per_animal_summary.tsv", sep="\t", index=False)
pd.DataFrame(vals).to_csv(f"{OUT}/G3a_pn_per_animal_values.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); print(res.T.to_string())
