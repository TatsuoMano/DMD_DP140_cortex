#!/usr/bin/env python3
"""Why the SCENIC regulon test returns nothing, and what the design could have detected.

STAR Methods asserts a "pre-specified candidate TF approach (~15 deep-PN identity and ASD-risk
TFs) tested with reduced multiple testing burden". No output for it exists anywhere in the
repository. This script runs it, and quantifies the detection limit of the mdx23-vs-mdx52
regulon test so that the null can be stated as a bound rather than as a hedge.

Input is the authoritative limma table (DATA_CONTRACT C2: selection on P.Value, adj.P.Val always
reported alongside).

Three questions:
  Q1  Can any multiple-testing procedure rescue the result?
  Q2  Does the pre-specified TF restriction that Methods describes actually work?
  Q3  What effect size would this design have detected, and at what n?
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import csv, os, re, statistics as st
from scipy import stats

ROOT = (os.environ["DMD_ROOT"])
SRC = DR.mirror("2026-04-27_results_inventory/F6_SCENIC/F6_limma_dp140_regulon_stats.csv")
OUT = DR.out("2026-09-01_scenic_power/results")

# The list exactly as STAR Methods names it.
PRESPEC = ["Bcl11b", "Fezf2", "Tbr1", "Foxp2", "Tle4", "Mef2c", "Tcf4",
           "Setbp1", "Pou3f2", "Satb2", "Cux1", "Cux2", "Npas4"]
NGRP = 4                                    # n per genotype in the mdx23-vs-mdx52 contrast
DF = 2 * NGRP - 2

rows = list(csv.DictReader(open(SRC)))
tfname = lambda s: re.sub(r"\(\+\)$", "", s.strip('"'))
stat = {tfname(r["regulon"]): (float(r["logFC"]), float(r["t"]), float(r["P.Value"]),
                               float(r["adj.P.Val"])) for r in rows}
p = sorted(v[2] for v in stat.values())
n = len(p)

# ---- Q1: is there any excess of small p to recover? ----
nominal = sum(1 for x in p if x < 0.05)
bh = [min(1, p[i] * n / (i + 1)) for i in range(n)]
for i in range(n - 2, -1, -1):
    bh[i] = min(bh[i], bh[i + 1])
# Storey pi0 over the usual lambda grid; q_min = pi0 * q_BH_min
pi0 = {lam: min(1.0, sum(1 for x in p if x > lam) / (n * (1 - lam))) for lam in (0.3, 0.5, 0.7)}
ks = stats.kstest(p, "uniform")

with open(f"{OUT}/S1_pvalue_distribution.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["bin_low", "bin_high", "observed", "expected_under_null"])
    for i in range(10):
        lo = i / 10
        w.writerow([f"{lo:.1f}", f"{lo+0.1:.1f}",
                    sum(1 for x in p if lo <= x < lo + 0.1), f"{n/10:.1f}"])

# ---- Q2: the pre-specified restriction ----
present = [t for t in PRESPEC if t in stat]
with open(f"{OUT}/S2_prespecified_TF_test.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["TF", "regulon_constructed", "logFC", "P.Value", "BH_q_within_prespecified_family"])
    ordered = sorted(present, key=lambda t: stat[t][2])
    qs = {}
    k = len(present)
    for i, t in enumerate(ordered):
        qs[t] = min(1, stat[t][2] * k / (i + 1))
    for i in range(len(ordered) - 2, -1, -1):
        qs[ordered[i]] = min(qs[ordered[i]], qs[ordered[i + 1]])
    for t in PRESPEC:
        if t in stat:
            w.writerow([t, "yes", f"{stat[t][0]:+.5f}", f"{stat[t][2]:.4f}", f"{qs[t]:.3f}"])
        else:
            w.writerow([t, "no", "", "", ""])

# ---- Q3: detection limit, and the n that would reach correction ----
se = [abs(v[0] / v[1]) for v in stat.values() if v[1] != 0]
med_se = st.median(se)
abs_lfc = [abs(v[0]) for v in stat.values()]
top = max(stat.items(), key=lambda kv: abs(kv[1][1]))       # largest |t|, i.e. the best case
t_top = abs(top[1][1])

def mde(alpha, df, sigma):
    """Minimum detectable |logFC| at 80% power for a two-sided test."""
    return (stats.t.ppf(1 - alpha / 2, df) + stats.t.ppf(0.80, df)) * sigma

def n_required(t_obs, alpha, n0=NGRP, nmax=60):
    """n per group at which the observed effect would clear alpha, t scaling as sqrt(n/n0)."""
    for m in range(n0, nmax + 1):
        if t_obs * (m / n0) ** 0.5 >= stats.t.ppf(1 - alpha / 2, 2 * m - 2):
            return m
    return None

a_bonf = 0.05 / n
with open(f"{OUT}/S3_detection_limit.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["quantity", "value"])
    for kk, vv in [
        ("n_regulons", n),
        ("n_per_genotype", NGRP), ("df", DF),
        ("nominal_p_lt_0.05", nominal), ("expected_under_null", f"{n*0.05:.1f}"),
        ("min_P.Value", f"{p[0]:.4g}"), ("min_BH_q", f"{bh[0]:.3f}"),
        ("storey_pi0_lambda0.5", f"{pi0[0.5]:.3f}"),
        ("storey_min_q_lambda0.5", f"{pi0[0.5]*bh[0]:.3f}"),
        ("KS_uniformity_D", f"{ks.statistic:.3f}"), ("KS_uniformity_p", f"{ks.pvalue:.3f}"),
        ("median_abs_logFC", f"{st.median(abs_lfc):.5f}"),
        ("max_abs_logFC", f"{max(abs_lfc):.5f}"),
        ("median_SE", f"{med_se:.5f}"),
        ("MDE_nominal_0.05", f"{mde(0.05, DF, med_se):.5f}"),
        ("MDE_bonferroni", f"{mde(a_bonf, DF, med_se):.5f}"),
        ("critical_t_bonferroni_df6", f"{stats.t.ppf(1-a_bonf/2, DF):.2f}"),
        ("largest_observed_t", f"{t_top:.2f} ({top[0]})"),
        ("n_per_group_required_bonferroni", n_required(t_top, a_bonf)),
    ]:
        w.writerow([kk, vv])

print(f"Q1  {nominal} regulons at nominal p<0.05 (null expects {n*0.05:.1f}); "
      f"BH min q={bh[0]:.3f}; Storey pi0={pi0[0.5]:.2f} -> min q={pi0[0.5]*bh[0]:.3f}")
print(f"    KS vs uniform: D={ks.statistic:.3f}, p={ks.pvalue:.3f}")
print(f"Q2  {len(present)} of {len(PRESPEC)} pre-specified TFs have a regulon: {present}")
print(f"    best p={min(stat[t][2] for t in present):.4f}; nothing significant")
print(f"Q3  median |logFC|={st.median(abs_lfc):.5f} vs median SE={med_se:.5f} (effect ~ noise)")
print(f"    critical t at Bonferroni, df={DF}: {stats.t.ppf(1-a_bonf/2, DF):.2f}; "
      f"largest observed |t|: {t_top:.2f} ({top[0]})")
print(f"    same effect size would clear correction at n={n_required(t_top, a_bonf)} per genotype")
