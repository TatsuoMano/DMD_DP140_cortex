#!/usr/bin/env python3
"""G4: Dp140-loss (mdx23 - mdx52) and Dp427-only (WT - mdx23) steps of the CW Down-113 module by cell type, with the
leave-one-animal-out range and excitatory-neuron vs glia Mann-Whitney. Formula of K_pb_modules/analysis_pb_modules.py
section 2 (cell types with >= 20 nuclei in every one of the 12 animals; per-animal means; steps normalised to the WT
animal mean) and of its Figure 3E LOO (drop each of the 12 animals in turn, recompute both steps normalised to the WT
mean of the remaining animals; min and max over the 12). Excitatory = the six PN_* types; glia = Astrocyte, Microglia,
ODC, OPC (as analysis_pb_modules.py). Mann-Whitney two-sided (scipy default, exact for 6 vs 4).
CW Up-23 and PB Down-31 are computed with the same code (PB Down-31 reproduces K_pb_modules/celltype_step_effects.csv).
Input: K_pb_modules/data/per_animal_celltype_modules.csv. Outputs: G4_celltype_steps.tsv, G4_exc_vs_glia.tsv, G4_excluded_celltypes.tsv."""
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
import drsets as DS   # retargeted (wave 2)
SETS3 = DS.scorable(DS.mod_with_old(["CW_Down113", "CW_Up23", "PB_Down31"]))
check_genesets()
agg = pd.read_csv(f"{KD}/per_animal_celltype_modules.csv")
ok = agg.groupby("celltype").n_cells.min(); nan_ = agg.groupby("celltype").Sample.nunique()
cts = [c for c in ok.index if ok[c] >= 20 and nan_[c] == 12]
assert set(ok.index) <= set(DS.allowed_types()), "retargeted: a cell type of the module table is not an allowed type (RERUN_PLAN 2-1)"
pd.DataFrame([dict(celltype=c, min_nuclei_per_animal=int(ok[c]), n_animals=int(nan_[c]), n_nuclei_total=int(agg[agg.celltype == c].n_cells.sum())) for c in ok.index if c not in cts]).to_csv(f"{OUT}/G4_excluded_celltypes.tsv", sep="\t", index=False)

def steps(sub, s):
    m = sub.groupby("Condition")[s].mean(); return (m["mdx23"] - m["mdx52"]) / m["WT"], (m["WT"] - m["mdx23"]) / m["WT"]

rows = []
for c in cts:
    sub = agg[agg.celltype == c]
    for s in SETS3:
        s140, s427 = steps(sub, s)
        loo = np.array([steps(sub[sub.Sample != a], s) for a in sub.Sample.unique()])
        g = {k: sub.loc[sub.Condition == k, s].values for k in GENOS}
        rows.append(dict(celltype=c, set=s, n_nuclei_total=int(sub.n_cells.sum()), min_nuclei_per_animal=int(sub.n_cells.min()),
                         step140=s140, step140_LOO_min=loo[:, 0].min(), step140_LOO_max=loo[:, 0].max(),
                         step427=s427, step427_LOO_min=loo[:, 1].min(), step427_LOO_max=loo[:, 1].max(),
                         welch_p_23_vs_52=stats.ttest_ind(g["mdx23"], g["mdx52"], equal_var=False).pvalue, baseline_WT_raw=g["WT"].mean()))
res = pd.DataFrame(rows)
_ref = DS.same_mirror_reference(DR.mirror("2026-09-03_full_reaudit/K_pb_modules/celltype_step_effects.csv", must_exist=False), "G4 vs analysis_pb_modules.py (M02p)")
old = pd.read_csv(_ref).set_index("celltype") if _ref else None
for s in (DS.scorable([DS.mod("CW_Down113"), DS.mod("PB_Down31")]) if _ref else []):
    r = res[res.set == s].set_index("celltype")
    assert np.allclose(r.step140, old.loc[r.index, f"{s}_step140"]) and np.allclose(r.step427, old.loc[r.index, f"{s}_step427"])
res.to_csv(f"{OUT}/G4_celltype_steps.tsv", sep="\t", index=False)
GLIA = ["Astrocyte", "Microglia", "ODC", "OPC"]; mw = []
for s in SETS3:
    r = res[res.set == s]; exc = r[r.celltype.str.startswith("PN")]; gl = r[r.celltype.isin(GLIA)]; inh = r[r.celltype.str.startswith("IN")]
    for col in ["step140", "step427"]:
        t = stats.mannwhitneyu(exc[col], gl[col], alternative="two-sided")
        mw.append(dict(set=s, step=col, n_excitatory=len(exc), n_glia=len(gl), median_excitatory=exc[col].median(), median_interneuron=inh[col].median(),
                       median_glia=gl[col].median(), U=t.statistic, p=t.pvalue, test="Mann-Whitney U, two-sided, cell types as units"))
mw = pd.DataFrame(mw); mw.to_csv(f"{OUT}/G4_exc_vs_glia.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(res[res.set == "CW_Down113"].sort_values("step140", ascending=False).to_string(index=False, float_format=lambda x: f"{x:.3f}")); print(mw.to_string(index=False))
print(pd.read_csv(f"{OUT}/G4_excluded_celltypes.tsv").to_string(index=False))
