#!/usr/bin/env python3
"""G1 L1: refit the donor-adjusted per-layer-step logistic model and the sub-cluster model on the
strict call set of Analysis/2026-09-03_full_reaudit/N_fctx_ont (the set behind Figure 1C/1F: 327/169
Nanopore, 189/11 PacBio), to compare with the audit refit in
audit_human_check/audit_statistics.py L101-107 (statistics.json), which used its own read recovery.
Model (same as the audit): statsmodels GLM Binomial (logit link), y ~ layer + C(donor), layer coded
0/1/2 for Ex_Neuron_L23/L4/L56, nuclei as the unit, Wald CI and p. Sub-cluster: y ~ target + C(sample),
target = sub-clusters 0 and 2. Likelihood-ratio p added for comparison. Read-only on inputs.
"""
import os  # code release: paths read from the environment (EDITS.md)
import numpy as np, pandas as pd, statsmodels.api as sm, statsmodels.formula.api as smf
from scipy import stats
A = (os.environ["DMD_ROOT"] + "/Analysis/2026-09-03_full_reaudit")
N = f"{A}/N_fctx_ont"
SRC = {("FCtx1", "PacBio"): "data/FCtx1_PB/FCtx1_PB_cells.tsv", ("FCtx1", "Nanopore"): "data/FCtx1_combined/FCtx1_ONT_cells.tsv",
       ("FCtx2", "PacBio"): "data/FCtx2_PB/FCtx2_PB_cells.tsv", ("FCtx2", "Nanopore"): "data/FCtx2_combined/FCtx2_ONT_cells.tsv"}
qc = pd.read_csv(f"{A}/M_fctx2_depth/data/fctx_shortread_percell_qc.csv")
qc["cb"] = qc.cell.str.replace(r"-FCtx[12]$", "", regex=True)
LAY = ["Ex_Neuron_L23", "Ex_Neuron_L4", "Ex_Neuron_L56"]
sub = pd.read_csv(f"{N}/data/subcluster/FCtx_L56_subclusters.csv"); sub["cb"] = sub.cell.str.split("-").str[0]
def calls(k):
    c = pd.read_csv(f"{N}/{SRC[k]}", sep="\t", dtype={"cb": str})
    return set(c.loc[(c.DP140_pos == 1) & (c.exact_barcode_reads > 0), "cb"])
def lr(d, full, red):
    f1 = smf.glm(full, d, family=sm.families.Binomial()).fit(); f0 = smf.glm(red, d, family=sm.families.Binomial()).fit()
    return f1, stats.chi2.sf(2 * (f1.llf - f0.llf), 1)
for tech in ["Nanopore", "PacBio"]:
    fr = []
    for donor in ["FCtx1", "FCtx2"]:
        d = qc[(qc["sample"] == donor) & qc.celltype.isin(LAY)].copy(); cs = calls((donor, tech))
        d["y"] = d.cb.isin(cs).astype(int); d["donor"] = donor; fr.append(d)
    d = pd.concat(fr); d["layer"] = d.celltype.map({c: i for i, c in enumerate(LAY)})
    f, plr = lr(d, "y ~ layer + C(donor)", "y ~ C(donor)")
    ci = np.exp(f.conf_int().loc["layer"])
    print(f"{tech} layer step: n={len(d)} pos={d.y.sum()} OR={np.exp(f.params['layer']):.4f} CI {ci[0]:.3f}-{ci[1]:.3f} Wald p={f.pvalues['layer']:.3g} LR p={plr:.3g}")
    print("   per donor x layer:", d.groupby(["donor", "celltype"]).y.agg(["sum", "size"]).to_dict("index"))
    s = sub.copy()
    s["y"] = [int(cb in calls((smp, tech))) for cb, smp in zip(s.cb, s["sample"])]
    s["target"] = s.seurat_clusters.isin([0, 2]).astype(int)
    f2, plr2 = lr(s, "y ~ target + C(sample)", "y ~ C(sample)")
    ci2 = np.exp(f2.conf_int().loc["target"])
    print(f"{tech} NP+IT vs rest: {s[s.target==1].y.sum()}/{(s.target==1).sum()} vs {s[s.target==0].y.sum()}/{(s.target==0).sum()} OR={np.exp(f2.params['target']):.4f} CI {ci2[0]:.3f}-{ci2[1]:.3f} Wald p={f2.pvalues['target']:.3g} LR p={plr2:.3g}")
    ct = pd.crosstab(s.seurat_clusters, s.y); chi, p, dof, ex = stats.chi2_contingency(ct)
    print(f"{tech} 5x2 chi2 (donors pooled, scipy chi2_contingency, dof={dof}, no Yates since dof>1): chi2={chi:.3f} p={p:.3g} min expected={ex.min():.2f}")
