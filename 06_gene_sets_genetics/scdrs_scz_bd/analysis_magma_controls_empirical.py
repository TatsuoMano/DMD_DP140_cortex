#!/usr/bin/env python3
"""Empirical p of the 136-gene MAGMA gene-set test against 1,000 detection-matched random sets (decision F2-B, 2026-10-05).

Inputs (all under this folder unless noted):
  ctrl/{T}_random_136.gsa.out, ctrl/{T}_random_113.gsa.out   MAGMA competitive test of the random sets (default background)
  ctrl/{T}_observed_bgExpressed.gsa.out                       observed sets, background restricted to the expressed universe
  ctrl/{T}_observed_condExpressed.gsa.out                     observed sets conditioned on the EXPRESSED set
  observed sets with the default background: results/{T}_136set_mgi.gsa.out and results/{T}_136dirs_mgi.gsa.out for SCZ/BD,
  ../2026-09-24_scdrs_magma_mgi/results/asd_136set_mgi.gsa.out and asd_136dirs_mgi.gsa.out for ASD
Empirical p = (1 + number of random sets with P <= observed P) / (1 + number of random sets), i.e. ranked on the test
statistic (P, equivalently Z = BETA/SE); k/n is also written. The count ranked on the effect size (BETA >= observed BETA) is
written as k_beta_ge_obs / p_empirical_beta: the 2026-10-05 23:06 JST verbal report used that count (47/1,000 for BD).
Output: ctrl/empirical_p.tsv
--no-mhc (author decision A-a, 2026-10-06): the same with the extended MHC region excluded, reading ctrl_noMHC/ and the observed
sets from results_noMHC/{T}_136set_mgi_noMHC / {T}_136dirs_mgi_noMHC.gsa.out; output ctrl_noMHC/empirical_p.tsv.
"""
import os, sys
import pandas as pd
NOMHC = "--no-mhc" in sys.argv
CTRL = "ctrl_noMHC" if NOMHC else "ctrl"

HERE = os.path.dirname(os.path.abspath(__file__))
ASD_DIR = os.path.join(HERE, "..", "2026-09-24_scdrs_magma_mgi", "results")


def read_gsa(path):
    rows = [ln.split() for ln in open(path) if not ln.startswith("#")]
    df = pd.DataFrame(rows[1:], columns=rows[0])
    # conditional runs print the EXPRESSED covariate once per tested set; keep the tested sets only
    df = df[df.VARIABLE != "EXPRESSED"].copy()
    if "MODEL" in df.columns:
        df = df.drop(columns="MODEL")
    for c in ("NGENES", "BETA", "BETA_STD", "SE", "P"):
        df[c] = pd.to_numeric(df[c])
    return df.set_index("VARIABLE")


def observed_default(trait):
    if NOMHC:
        return pd.concat([read_gsa(os.path.join(HERE, "results_noMHC", f"{trait}_136set_mgi_noMHC.gsa.out")),
                          read_gsa(os.path.join(HERE, "results_noMHC", f"{trait}_136dirs_mgi_noMHC.gsa.out"))])
    if trait == "ASD":
        a, b = os.path.join(ASD_DIR, "asd_136set_mgi.gsa.out"), os.path.join(ASD_DIR, "asd_136dirs_mgi.gsa.out")
    else:
        a, b = (os.path.join(HERE, "results", f"{trait}_136set_mgi.gsa.out"),
                os.path.join(HERE, "results", f"{trait}_136dirs_mgi.gsa.out"))
    return pd.concat([read_gsa(a), read_gsa(b)])


rows = []
for t in ("ASD", "SCZ", "BD"):
    obs = observed_default(t)
    bg = read_gsa(os.path.join(HERE, CTRL, f"{t}_observed_bgExpressed.gsa.out"))
    cond = read_gsa(os.path.join(HERE, CTRL, f"{t}_observed_condExpressed.gsa.out"))
    for s, rnd_tag in (("DP140_loss_136", "136"), ("DP140_Down_113", "113"), ("DP140_Up_23", None)):
        r = {"trait": t, "set": s, "n_genes": int(obs.loc[s, "NGENES"]), "beta": obs.loc[s, "BETA"],
             "p_default": obs.loc[s, "P"], "p_bg_expressed": bg.loc[s, "P"], "p_cond_expressed": cond.loc[s, "P"]}
        if rnd_tag:
            rnd = read_gsa(os.path.join(HERE, CTRL, f"{t}_random_{rnd_tag}.gsa.out"))
            n, k = len(rnd), int((rnd.P <= r["p_default"]).sum())
            kb = int((rnd.BETA >= r["beta"]).sum())
            r.update({"n_random": n, "k_random_le_obs": k, "p_empirical": (k + 1) / (n + 1), "k_over_n": k / n,
                      "k_beta_ge_obs": kb, "p_empirical_beta": (kb + 1) / (n + 1),
                      "random_median_p": rnd.P.median(), "random_median_ngenes": rnd.NGENES.median()})
        rows.append(r)
    # the expressed universe itself, from the conditional run's first model
    e = [ln.split() for ln in open(os.path.join(HERE, CTRL, f"{t}_observed_condExpressed.gsa.out"))
         if ln.startswith("EXPRESSED")][0]
    rows.append({"trait": t, "set": "EXPRESSED", "n_genes": int(e[3]), "beta": float(e[4]), "p_default": float(e[7])})

out = pd.DataFrame(rows)
out.to_csv(os.path.join(HERE, CTRL, "empirical_p.tsv"), sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 200)
print(out.to_string(index=False, float_format=lambda x: f"{x:.4g}"))
