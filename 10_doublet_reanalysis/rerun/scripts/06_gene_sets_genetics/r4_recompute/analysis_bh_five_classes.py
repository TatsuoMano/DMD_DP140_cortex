#!/usr/bin/env python3
"""PD-r4-107: Benjamini-Hochberg q across five classes (SFARI, SynGO, postsynaptic-only SynGO, GenCC NDD, DDG2P).

1. Main analysis (DP140-loss step, strict MGI 1:1 keepU, 20 baseMean bins, 20,000 draws): q from the saved
   one-sided matched p. The four classes come from section A (seed 5), DDG2P from section B (seed 11,
   matched-only stream) of 2026-09-24_mgi_strict_orthology/analysis_02_class_tests.py. A second version takes
   all five from section B (one stream) as a check.
2. Sensitivity sweep (5/10/20 bins, 100,000 draws, two-sided p): section C of analysis_02 re-run with DDG2P
   appended as the fifth set after GENCC, same seeds (20261000 + bins) and sampler. As the generator is
   consumed in set order, the first four sets must reproduce class_tests_C_bin_sweep_sweep100000.tsv (identical exceedance counts);
   the script stops if they do not. BH is then applied within each bin specification over five sets.
Outputs in results/: bh5_main.tsv, bh5_sweep.tsv, log_bh5.txt (stdout).
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os, sys, time
import numpy as np, pandas as pd
SRC = DR.script_dir("06_gene_sets_genetics/mgi_strict_orthology")  # imports of the retargeted copies
SRC_RES = DR.mirror("2026-09-24_mgi_strict_orthology/results")
sys.path.insert(0, SRC)
import analysis_02_class_tests as a2
from analysis_01_reference_sets import MODES, SENS_MODES
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = DR.out("2026-09-27_r4_recompute/results")
SETS5 = ["SFARI", "SynGO", "SynGO_post_only", "GENCC", "G2P_DD"]
N_SWEEP = int(sys.argv[1]) if len(sys.argv) > 1 else 100000

# ---------------------------------------------------------------- 1. main analysis
A = pd.read_csv(f"{SRC_RES}/class_tests_A_matched_draws20000.tsv", sep="\t")
B = pd.read_csv(f"{SRC_RES}/class_tests_B_gsea_draws20000.tsv", sep="\t")
rows = []
for mode in MODES + SENS_MODES:
    a = A[(A["mode"] == mode) & A.contrast.str.startswith("mdx23_vs_mdx52")].set_index("set")
    b = B[B["mode"] == mode].set_index("set")
    # version 1 (manuscript): four classes from A, DDG2P from B
    p1 = [a.loc[s, "matched_p"] for s in SETS5[:4]] + [b.loc["G2P_DD", "matched20000_p"]]
    src1 = ["A:class_tests_A_matched_draws20000.tsv[contrast=mdx23_vs_mdx52,matched_p]"] * 4 + \
           ["B:class_tests_B_gsea_draws20000.tsv[set=G2P_DD,matched20000_p]"]
    q1_5 = a2.bh_adjust(p1); q1_4 = a2.bh_adjust(p1[:4])
    se1 = a2.bh_q_se(p1, 20000)
    # version 2 (check): all five from B
    p2 = [b.loc[s, "matched20000_p"] for s in SETS5]
    q2_5 = a2.bh_adjust(p2)
    for i, s in enumerate(SETS5):
        rows.append(dict(mode=mode, set=s, n_in=int(a.loc[s, "n_in"]) if s in a.index else int(b.loc[s, "n_in"]),
                         p_one_sided=p1[i], p_source=src1[i], BH_q_4classes=(q1_4[i] if i < 4 else np.nan),
                         BH_q_5classes=q1_5[i], mc_se_q5=se1[i],
                         p_allB=p2[i], BH_q_5classes_allB=q2_5[i]))
M = pd.DataFrame(rows)
M.to_csv(f"{OUT}/bh5_main.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print("== main analysis (DP140 step, 20,000 draws)")
print(M.drop(columns="p_source").to_string(index=False, float_format=lambda v: f"{v:.5f}"))

# ---------------------------------------------------------------- 2. sweep with DDG2P appended
def section_C5(mode, n):
    key, keepU, refs = a2.spec_for(mode)
    rank = a2.ranked_table("01_DESeq2_PB_mdx23_vs_mdx52.csv", (key, keepU, refs))
    rank = rank[np.isfinite(rank.stat)].sort_values("stat", ascending=False).reset_index(drop=True)
    sym = rank.HK.to_numpy(); st = rank.stat.to_numpy(float); out = []
    for n_bins in [5, 10, 20]:
        bins = pd.qcut(rank.baseMean.rank(method="first"), n_bins, labels=False).to_numpy(dtype=int)
        rng = np.random.default_rng(20261000 + n_bins)
        for name in SETS5:
            inset = np.isin(sym, list(refs[name]))
            matched = a2.matched_null_means(st, bins, inset, n, rng)
            obs = float(st[inset].mean()); center = float(np.median(matched))
            p_two = (np.sum(np.abs(matched - center) >= abs(obs - center)) + 1) / (n + 1)
            out.append(dict(mode=mode, bins=n_bins, set=name, n_in=int(inset.sum()), matched_diff=obs - matched.mean(), p_two_sided=p_two))
    return out

t0 = time.time(); rows = []
for mode in MODES + SENS_MODES:
    print(f"== sweep {mode} ({time.time()-t0:.0f} s)", flush=True)
    rows += section_C5(mode, N_SWEEP)
C = pd.DataFrame(rows)
C["BH_q_4classes"] = np.nan; C["BH_q_5classes"] = np.nan; C["mc_se_q5"] = np.nan
for (mode, nb), idx in C.groupby(["mode", "bins"]).groups.items():
    idx = list(idx); four = [i for i in idx if C.loc[i, "set"] != "G2P_DD"]
    C.loc[four, "BH_q_4classes"] = a2.bh_adjust(C.loc[four, "p_two_sided"])
    C.loc[idx, "BH_q_5classes"] = a2.bh_adjust(C.loc[idx, "p_two_sided"])
    C.loc[idx, "mc_se_q5"] = a2.bh_q_se(C.loc[idx, "p_two_sided"], N_SWEEP)
C["draws"] = N_SWEEP
C.to_csv(f"{OUT}/bh5_sweep{'' if N_SWEEP == 100000 else f'_{N_SWEEP}'}.tsv", sep="\t", index=False)
if N_SWEEP == 100000:
    ref = pd.read_csv(f"{SRC_RES}/class_tests_C_bin_sweep_sweep100000.tsv", sep="\t")
    mine = C[C.set != "G2P_DD"].reset_index(drop=True)
    ref = ref.set_index(["mode", "bins", "set"]).loc[list(zip(mine["mode"], mine.bins, mine.set))].reset_index()
    # compare exceedance counts (p*(N+1)); read_csv's default float parser is not exactly round-trip
    k_mine = np.rint(mine.p_two_sided.values * (N_SWEEP + 1)); k_ref = np.rint(ref.p_two_sided.values * (N_SWEEP + 1))
    assert (k_mine == k_ref).all(), "sweep exceedance counts of the four sets differ from the saved run"
    print("max |p difference| against the saved TSV:", float(np.abs(mine.p_two_sided.values - ref.p_two_sided.values).max()))
    assert np.allclose(mine.BH_q_4classes.values, ref.BH_q_within_bins.values, rtol=0, atol=1e-12), "4-class q differ"
    print("four-set sweep p and 4-class BH q reproduce class_tests_C_bin_sweep_sweep100000.tsv (identical exceedance counts)")
C.to_csv(f"{OUT}/bh5_sweep{'' if N_SWEEP == 100000 else f'_{N_SWEEP}'}.tsv", sep="\t", index=False)
print(C.to_string(index=False, float_format=lambda v: f"{v:.5f}"))
print(f"done in {time.time()-t0:.0f} s")
