#!/usr/bin/env python3
"""M12e1 (stage 3, M12 rest; review record stage3_regulon_followups): the mouse half of F6_cross_species_fix.py on the
per-nucleus AUCell table of the mirror of $DR_VARIANT.

The 2026-04-28 server script (Analysis/2026-04-27_results_inventory/F6_SCENIC/F6_cross_species_fix.py, code-release copy
07_communication_regulons/results_inventory_F6_SCENIC/) read mouse_auc.loom on ncnp-linux, averaged AUCell per animal
(groupby Sample, Condition) and compared each genotype with wild type by a two-sided permutation test of the mean difference
(5,000 shuffles, a fresh numpy default_rng(42) for every test), and wrote C2_mouse_diff.csv. Its human half (C3_human_diff.csv)
does not depend on the mouse data and is not rerun. The loom is not in any mirror; the per-nucleus table that L11 exports
from the same AUCell run (2026-09-28_r4_unverifiable/data/mouse_auc_matrix_with_loom_counts.csv.gz: one column per regulon in
the loom order, loom_nCount_RNA, loom_nFeature_RNA, Sample) carries the same values. Condition is the genotype prefix of
Sample (WT_1 -> WT), which is what the loom's Condition holds.

The statistics below are the server script's lines unchanged (d with np.std over the pooled eight animals, ddof 0), except
perm_test (audit of 2026-10-22, review record stage3_supp_data_audit). The server version shuffled the eight animal means
5,000 times (numpy default_rng(42)) and counted |mean difference| >= observed, p = count / 5,000. With four animals per group
there are only C(8,4) = 70 splits, and the observed split and its mirror (the two groups swapped) give the observed
|difference| exactly, so the two-sided p cannot be below 2/70 = 0.0286; but the shuffled means were summed in another order
and missed the observed value in the last bit, so whether those two splits were counted depended on floating-point rounding
(17 values below 2/70 in the old and in the first rerun file). perm_test now enumerates the 70 splits and counts
|mean difference| >= observed, the same two-sided statistic and the same counting (observed split included, no +1), as an
exact p = count / 70: group means by math.fsum (correctly rounded, independent of the order, so equal splits give equal
values), and a relative tolerance of 1e-12 for ties. The mean and d columns are unchanged.
Outputs (mirror, same names as the old files):
  2026-04-27_results_inventory/F6_SCENIC/C2_mouse_diff.csv               columns as written by F6_cross_species_fix.py
  2026-04-27_results_inventory/F6_SCENIC/C2_mouse_diff_regulon_perm.csv  the same rows with the p columns named
      p_perm_mdx52_vs_WT, p_perm_mdx23_vs_WT (the old file of that name has the identical body; read by
      analysis_mgi_crossspecies.py and by the Supplementary Data builder)
The replay mirror built from the old outputs (old per-nucleus table) must reproduce both old files byte for byte.
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os, math, itertools
import numpy as np
import pandas as pd

cells = pd.read_csv(DR.mirror("2026-09-28_r4_unverifiable/data/mouse_auc_matrix_with_loom_counts.csv.gz"), index_col=0)
regs = [c for c in cells.columns if c.endswith("(+)")]
assert len(regs) == 192, len(regs)
n_pn = DR.expected_n("PN_L6_Htr2c")
assert len(cells) == n_pn, f"per-nucleus AUCell table has {len(cells)} nuclei, dr_manifest.json {n_pn}"
mouse_auc = cells[regs]
mouse_meta = pd.DataFrame({"CellID": cells.index, "Sample": cells["Sample"].values,
                           "Condition": cells["Sample"].str.split("_").str[0].values})
assert set(mouse_meta.Condition) == {"WT", "mdx23", "mdx52"}, sorted(set(mouse_meta.Condition))
print(f"Mouse: {mouse_auc.shape}")

# === Mouse per-donor (lines of F6_cross_species_fix.py) ===
mouse_combined = pd.concat([mouse_auc, mouse_meta.set_index("CellID")], axis=1)
mouse_per_donor = mouse_combined.groupby(["Sample", "Condition"], as_index=False).mean(numeric_only=True)
print(f"Mouse per-donor: {mouse_per_donor.shape}")
assert len(mouse_per_donor) == 12 and (mouse_per_donor.Condition.value_counts() == 4).all()


def perm_test(a, b):
    """Exact two-sided permutation p of the difference of group means: every split of the pooled values into groups of
    len(a) and len(b) (70 splits for 4 vs 4), counting |mean difference| >= observed (observed split included; audit of
    2026-10-22, replaces 5,000 random shuffles whose count of the observed split depended on rounding)."""
    pooled = [float(x) for x in np.concatenate([a, b])]
    n, n_a = len(pooled), len(a)
    mean = lambda v: math.fsum(v) / len(v)
    obs = abs(mean(pooled[:n_a]) - mean(pooled[n_a:]))
    count = total = 0
    for idx in itertools.combinations(range(n), n_a):
        s = set(idx)
        d = abs(mean([pooled[i] for i in idx]) - mean([pooled[i] for i in range(n) if i not in s]))
        count += d >= obs - 1e-12 * obs
        total += 1
    assert total == math.comb(n, n_a) and count >= 2, (total, count)   # the observed split and its mirror always count
    return count / total


mouse_results = []
for tf in mouse_auc.columns:
    wt = mouse_per_donor.loc[mouse_per_donor.Condition == "WT", tf].values
    m23 = mouse_per_donor.loc[mouse_per_donor.Condition == "mdx23", tf].values
    m52 = mouse_per_donor.loc[mouse_per_donor.Condition == "mdx52", tf].values
    d_52 = (np.mean(m52) - np.mean(wt)) / (np.std(np.concatenate([m52, wt])) + 1e-9)
    d_23 = (np.mean(m23) - np.mean(wt)) / (np.std(np.concatenate([m23, wt])) + 1e-9)
    p_52 = perm_test(wt, m52)
    p_23 = perm_test(wt, m23)
    mouse_results.append({"regulon": tf, "TF": tf.replace("(+)", ""),
        "mean_WT": np.mean(wt), "mean_mdx23": np.mean(m23), "mean_mdx52": np.mean(m52),
        "d_mdx52_vs_WT": d_52, "d_mdx23_vs_WT": d_23,
        "p_mdx52": p_52, "p_mdx23": p_23})
mouse_df = pd.DataFrame(mouse_results).sort_values("p_mdx52", kind="stable")   # exact p has ties: stable order (loom order within a tie)
out = DR.out("2026-04-27_results_inventory/F6_SCENIC")
mouse_df.to_csv(os.path.join(out, "C2_mouse_diff.csv"), index=False)
mouse_df.rename(columns={"p_mdx52": "p_perm_mdx52_vs_WT", "p_mdx23": "p_perm_mdx23_vs_WT"}).to_csv(
    os.path.join(out, "C2_mouse_diff_regulon_perm.csv"), index=False)
print(f"C2: {len(mouse_df)} regulons; mdx52 vs WT perm p<0.05: {(mouse_df.p_mdx52 < 0.05).sum()}; "
      f"mdx23 vs WT perm p<0.05: {(mouse_df.p_mdx23 < 0.05).sum()}")
assert (mouse_df[["p_mdx52", "p_mdx23"]] >= 2 / 70 - 1e-15).all().all(), "exact p below 2/70"
print(f"C2: exact p over {math.comb(8, 4)} splits; smallest p_mdx52 {mouse_df.p_mdx52.min():.4f}, p_mdx23 {mouse_df.p_mdx23.min():.4f}")
