#!/usr/bin/env python3
"""G5: genotype steps of the CW Down-113 module in the four PN_L6_Htr2c sub-clusters (sc0-sc3), procedure of
Manuscript/Figures/figures_for_final/_F7_subcluster_PB.py panels B and C:
  pooled   : cell-level genotype means within the sub-cluster, normalised to the pooled WT mean
  equal-wt : per-animal means within the sub-cluster, averaged over the animals of each genotype (each animal weight 1),
             normalised to that WT mean
  LOO      : drop each contributing animal in turn and recompute the equal-weight steps normalised to the WT mean of the
             remaining animals; an animal is not dropped when it is the only one of its genotype in the sub-cluster; min, max.
Per-animal values (sub-cluster x animal, with nuclei counts) are written, and animal x sub-cluster pairs with < 5 nuclei
are flagged; extra (not in _F7): equal-weight steps restricted to animals with >= 5 nuclei in the sub-cluster. CW Up-23 and PB Down-31 are computed with the same code; PB Down-31 reproduces the equal-weight Dp140-loss
steps 0.38/0.27/0.45/0.28 asserted in _F7_subcluster_PB.py and the pooled steps in K_pb_modules/subcluster_genotype_steps.csv.
Input: K_pb_modules/data/PN_L6_Htr2c_subclusters_markers_modules.csv.
Outputs: G5_subcluster_steps.tsv, G5_subcluster_per_animal.tsv, G5_small_pairs.tsv."""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import numpy as np, pandas as pd
from _la_common import *
import drsets as DS   # retargeted (wave 2)
check_genesets()
pm = pd.read_csv(f"{KD}/PN_L6_Htr2c_subclusters_markers_modules.csv")
_sc = DR.manifest().get("PN_L6_Htr2c", {}).get("subclusters")   # retargeted: nuclei with a kept sub-cluster label (L00), or the old 3,482
assert len(pm) == (sum(_sc.values()) if _sc else DR.expected_n("PN_L6_Htr2c")), (len(pm), _sc)
SUB = sorted(pm.subcluster.unique()); SETS = DS.scorable(DS.mod_with_old(["CW_Down113", "CW_Up23", "PB_Down31"]))
ANIMALS = sorted(pm.Sample.unique()); assert len(ANIMALS) == 12
cond = pm.drop_duplicates("Sample").set_index("Sample").Condition
# per-animal table, including animals with 0 nuclei in a sub-cluster
pa_rows = []
for sc in SUB:
    g = pm[pm.subcluster == sc]; poolWT = {s: g.loc[g.Condition == "WT", s].mean() for s in SETS}
    for a in ANIMALS:
        q = g[g.Sample == a]; r = dict(subcluster=f"sc{sc}", Condition=cond[a], Sample=a, n_nuclei=len(q), lt5_nuclei=len(q) < 5)
        for s in SETS:
            r[f"{s}_mean"] = q[s].mean() if len(q) else np.nan; r[f"{s}_pooledWT_units"] = r[f"{s}_mean"] / poolWT[s]
        pa_rows.append(r)
pa = pd.DataFrame(pa_rows)
# add equal-weight WT units after the WT equal-weight mean is known
for sc in SUB:
    for s in SETS:
        m = pa[(pa.subcluster == f"sc{sc}") & (pa.Condition == "WT")][f"{s}_mean"].mean()
        pa.loc[pa.subcluster == f"sc{sc}", f"{s}_eqWT_units"] = pa.loc[pa.subcluster == f"sc{sc}", f"{s}_mean"] / m
pa.to_csv(f"{OUT}/G5_subcluster_per_animal.tsv", sep="\t", index=False)
pa[pa.lt5_nuclei][["subcluster", "Condition", "Sample", "n_nuclei"]].to_csv(f"{OUT}/G5_small_pairs.tsv", sep="\t", index=False)

rows = []
for sc in SUB:
    g = pm[pm.subcluster == sc]; q0 = pa[(pa.subcluster == f"sc{sc}") & (pa.n_nuclei > 0)]
    for s in SETS:
        m = g.groupby("Condition")[s].mean(); kp = m["WT"]
        e = q0.groupby("Condition")[f"{s}_mean"].mean(); ke = e["WT"]
        loo = []
        for a in q0.Sample:
            e_ = q0[q0.Sample != a].groupby("Condition")[f"{s}_mean"].mean()
            if len(e_) < 3: continue
            loo.append(((e_["WT"] - e_["mdx23"]) / e_["WT"], (e_["mdx23"] - e_["mdx52"]) / e_["WT"]))
        loo = np.array(loo)
        nA = q0.groupby("Condition").Sample.nunique()
        q5 = q0[q0.n_nuclei >= 5]; e5 = q5.groupby("Condition")[f"{s}_mean"].mean(); n5 = q5.groupby("Condition").Sample.nunique()
        rows.append(dict(subcluster=f"sc{sc}", set=s, n_nuclei_WT=int((g.Condition == "WT").sum()), n_nuclei_mdx23=int((g.Condition == "mdx23").sum()), n_nuclei_mdx52=int((g.Condition == "mdx52").sum()),
                         n_animals_WT=int(nA.get("WT", 0)), n_animals_mdx23=int(nA.get("mdx23", 0)), n_animals_mdx52=int(nA.get("mdx52", 0)),
                         pooled_mdx23=m["mdx23"] / kp, pooled_mdx52=m["mdx52"] / kp,
                         pooled_step427=(m["WT"] - m["mdx23"]) / kp, pooled_step140=(m["mdx23"] - m["mdx52"]) / kp,
                         eqwt_mdx23=e["mdx23"] / ke, eqwt_mdx52=e["mdx52"] / ke,
                         eqwt_step427=(e["WT"] - e["mdx23"]) / ke, eqwt_step140=(e["mdx23"] - e["mdx52"]) / ke,
                         eqwt_step427_LOO_min=loo[:, 0].min(), eqwt_step427_LOO_max=loo[:, 0].max(),
                         eqwt_step140_LOO_min=loo[:, 1].min(), eqwt_step140_LOO_max=loo[:, 1].max(), n_LOO_recomputations=len(loo),
                         extra_eqwt_ge5_step427=(e5["WT"] - e5["mdx23"]) / e5["WT"], extra_eqwt_ge5_step140=(e5["mdx23"] - e5["mdx52"]) / e5["WT"],
                         extra_ge5_n_animals=f"{n5.get('WT', 0)}/{n5.get('mdx23', 0)}/{n5.get('mdx52', 0)}"))
res = pd.DataFrame(rows)
if DS.replay():   # retargeted: the old values asserted against _F7_subcluster_PB.py hold on the old object only
    pb = res[res.set == DS.mod("PB_Down31")]
    assert [round(float(v), 2) for v in pb.eqwt_step140] == [0.38, 0.27, 0.45, 0.28], pb.eqwt_step140.tolist()
_ref = DS.same_mirror_reference(DR.mirror("2026-09-03_full_reaudit/K_pb_modules/subcluster_genotype_steps.csv", must_exist=False), "G5 pooled steps vs analysis_pb_modules.py (M02p)")
old = pd.read_csv(_ref) if _ref else None
for s in (DS.scorable([DS.mod("CW_Down113"), DS.mod("PB_Down31")]) if _ref else []):
    o = old[old.set == s].sort_values("subcluster"); r = res[res.set == s]
    assert np.allclose(o.step140.values, r.pooled_step140.values) and np.allclose(o.step427.values, r.pooled_step427.values)
res.to_csv(f"{OUT}/G5_subcluster_steps.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(res.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
print(pd.read_csv(f"{OUT}/G5_small_pairs.tsv", sep="\t").to_string(index=False))
print(pa.pivot(index="Sample", columns="subcluster", values="n_nuclei").to_string())
