#!/usr/bin/env python3
"""PD-r4-052: DP140 detection by excitatory layer class, adjusted for short-read UMI depth, as a supplementary table.

Model per call set: logistic regression of DP140 detection (0/1 per nucleus) on layer class (Ex_Neuron_L23
reference, L4, L56) and log10 short-read UMI count (nCount_RNA), nuclei of the three excitatory layer classes.
Wald 95% CI and p (statsmodels GLM Binomial, as in audit/scripts/audit_human_organoid.py). Unadjusted model
(layer only) beside it. The pooled Nanopore model adds donor as a covariate.
Call sets:
  FCtx1 PacBio, published calls  barcodes_Dp140_FCtx1.txt (191; the manuscript's OR 4.15)
  FCtx1 PacBio, junction rule    N_fctx_ont/data/FCtx1_PB/FCtx1_PB_cells.tsv (DP140_pos==1 & exact_barcode_reads>0)
  FCtx1 / FCtx2 Nanopore         N_fctx_ont/data/FCtx{1,2}_combined/FCtx{1,2}_ONT_cells.tsv (same rule; 327 / 169)
  FCtx2 PacBio junction is listed descriptively only (11 positives).
Cell type and nCount_RNA: M_fctx2_depth/data/fctx_shortread_percell_qc.csv (15,130 nuclei, both donors);
for FCtx1 it must equal 09_FCtx1_meta_full.csv (checked).
Outputs in results/: TableS_dp140_layer_umi.csv (proposed table), dp140_layer_umi_models.tsv (all terms).
"""
import os
import numpy as np, pandas as pd
import statsmodels.api as sm, statsmodels.formula.api as smf
A = (os.environ["DMD_ROOT"] + "/Analysis")
FA = f"{A}/2026-09-03_full_reaudit"
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = f"{HERE}/results"
LAY = ["Ex_Neuron_L23", "Ex_Neuron_L4", "Ex_Neuron_L56"]; LABEL = {"Ex_Neuron_L23": "L2/3", "Ex_Neuron_L4": "L4", "Ex_Neuron_L56": "L5/6"}

qc = pd.read_csv(f"{FA}/M_fctx2_depth/data/fctx_shortread_percell_qc.csv")
qc["cb"] = qc.cell.str.replace(r"-FCtx[12]$", "", regex=True)
m1 = pd.read_csv(f"{A}/2026-06-12_server_analysis/fctx_results/09_FCtx1_meta_full.csv", index_col=0)
chk = qc[qc["sample"] == "FCtx1"].set_index("cell")
assert (chk.loc[m1.index, "nCount_RNA"].values == m1.nCount_RNA.values).all()
assert (chk.loc[m1.index, "celltype"].values == m1.celltype.values).all()

def pub_calls():
    s = {l.strip().replace("-FCtx1", "") for l in open(f"{A}/2026-04-27_results_inventory/human_FCtx_longread/barcodes_Dp140_FCtx1.txt") if l.strip()}
    assert len(s) == 191; return s

def rule_calls(path):
    c = pd.read_csv(path, sep="\t", dtype={"cb": str})
    return set(c.loc[(c.DP140_pos == 1) & (c.exact_barcode_reads > 0), "cb"])

SETS = [("FCtx1", "PacBio, published calls", pub_calls()),
        ("FCtx1", "PacBio, junction rule", rule_calls(f"{FA}/N_fctx_ont/data/FCtx1_PB/FCtx1_PB_cells.tsv")),
        ("FCtx1", "Nanopore, junction rule", rule_calls(f"{FA}/N_fctx_ont/data/FCtx1_combined/FCtx1_ONT_cells.tsv")),
        ("FCtx2", "Nanopore, junction rule", rule_calls(f"{FA}/N_fctx_ont/data/FCtx2_combined/FCtx2_ONT_cells.tsv")),
        ("FCtx2", "PacBio, junction rule", rule_calls(f"{FA}/N_fctx_ont/data/FCtx2_PB/FCtx2_PB_cells.tsv"))]

def frame(donor, calls):
    d = qc[(qc["sample"] == donor) & qc.celltype.isin(LAY)].copy()
    d["dp140"] = d.cb.isin(calls).astype(int); d["log10_umi"] = np.log10(d.nCount_RNA); d["donor"] = donor
    return d

def fit(d, formula):
    f = smf.glm(formula, d, family=sm.families.Binomial()).fit()
    ci = f.conf_int(); return f, ci

TERM = lambda ct: f'C(celltype, Treatment(reference="Ex_Neuron_L23"))[T.{ct}]'
table, terms = [], []
frames = {}
for donor, callset, calls in SETS:
    d = frame(donor, calls); frames[(donor, callset)] = d
    n_pos = int(d.dp140.sum())
    fa, cia = fit(d, 'dp140 ~ C(celltype, Treatment(reference="Ex_Neuron_L23")) + log10_umi')
    fu, ciu = fit(d, 'dp140 ~ C(celltype, Treatment(reference="Ex_Neuron_L23"))')
    for f, ci, model in [(fa, cia, "adjusted"), (fu, ciu, "unadjusted")]:
        for t in f.params.index:
            terms.append(dict(donor=donor, calls=callset, model=model, term=t, OR=np.exp(f.params[t]),
                              ci_low=np.exp(ci.loc[t, 0]), ci_high=np.exp(ci.loc[t, 1]), wald_p=f.pvalues[t], n=len(d), n_pos=n_pos))
    for ct in LAY:
        s = d[d.celltype == ct]
        row = dict(donor=donor, calls=callset, layer_class=LABEL[ct], nuclei=len(s), dp140_pos=int(s.dp140.sum()),
                   percent=round(100 * s.dp140.mean(), 1), median_UMI=float(np.median(s.nCount_RNA)))
        if ct == "Ex_Neuron_L23":
            row.update(unadj_OR="reference", adj_OR="reference")
        else:
            t = TERM(ct)
            row.update(unadj_OR=f"{np.exp(fu.params[t]):.2f}", unadj_CI=f"{np.exp(ciu.loc[t,0]):.2f} to {np.exp(ciu.loc[t,1]):.2f}", unadj_p=f"{fu.pvalues[t]:.2g}",
                       adj_OR=f"{np.exp(fa.params[t]):.2f}", adj_CI=f"{np.exp(cia.loc[t,0]):.2f} to {np.exp(cia.loc[t,1]):.2f}", adj_p=f"{fa.pvalues[t]:.2g}")
        row.update(log10_UMI_OR=f"{np.exp(fa.params['log10_umi']):.2f}", log10_UMI_p=f"{fa.pvalues['log10_umi']:.2g}")
        row["note"] = "descriptive only (fewer than 20 positives)" if n_pos < 20 else ""
        table.append(row)
# pooled Nanopore, donor as covariate
d = pd.concat([frames[("FCtx1", "Nanopore, junction rule")], frames[("FCtx2", "Nanopore, junction rule")]])
fa, cia = fit(d, 'dp140 ~ C(celltype, Treatment(reference="Ex_Neuron_L23")) + log10_umi + C(donor)')
fu, ciu = fit(d, 'dp140 ~ C(celltype, Treatment(reference="Ex_Neuron_L23")) + C(donor)')
for f, ci, model in [(fa, cia, "adjusted"), (fu, ciu, "unadjusted")]:
    for t in f.params.index:
        terms.append(dict(donor="both (donor covariate)", calls="Nanopore, junction rule", model=model, term=t, OR=np.exp(f.params[t]),
                          ci_low=np.exp(ci.loc[t, 0]), ci_high=np.exp(ci.loc[t, 1]), wald_p=f.pvalues[t], n=len(d), n_pos=int(d.dp140.sum())))
for ct in LAY:
    s = d[d.celltype == ct]
    row = dict(donor="both (donor covariate)", calls="Nanopore, junction rule", layer_class=LABEL[ct], nuclei=len(s), dp140_pos=int(s.dp140.sum()),
               percent=round(100 * s.dp140.mean(), 1), median_UMI=float(np.median(s.nCount_RNA)))
    if ct == "Ex_Neuron_L23":
        row.update(unadj_OR="reference", adj_OR="reference")
    else:
        t = TERM(ct)
        row.update(unadj_OR=f"{np.exp(fu.params[t]):.2f}", unadj_CI=f"{np.exp(ciu.loc[t,0]):.2f} to {np.exp(ciu.loc[t,1]):.2f}", unadj_p=f"{fu.pvalues[t]:.2g}",
                   adj_OR=f"{np.exp(fa.params[t]):.2f}", adj_CI=f"{np.exp(cia.loc[t,0]):.2f} to {np.exp(cia.loc[t,1]):.2f}", adj_p=f"{fa.pvalues[t]:.2g}")
    row.update(log10_UMI_OR=f"{np.exp(fa.params['log10_umi']):.2f}", log10_UMI_p=f"{fa.pvalues['log10_umi']:.2g}", note="")
    table.append(row)
T = pd.DataFrame(table)
cols = ["donor", "calls", "layer_class", "nuclei", "dp140_pos", "percent", "median_UMI", "unadj_OR", "unadj_CI", "unadj_p",
        "adj_OR", "adj_CI", "adj_p", "log10_UMI_OR", "log10_UMI_p", "note"]
T = T[cols]; T.to_csv(f"{OUT}/TableS_dp140_layer_umi.csv", index=False)
M = pd.DataFrame(terms); M.to_csv(f"{OUT}/dp140_layer_umi_models.tsv", sep="\t", index=False)
r = M[(M.calls == "PacBio, published calls") & (M.model == "adjusted") & (M.term == TERM("Ex_Neuron_L56"))].iloc[0]
assert abs(r.OR - 4.147428901474052) < 1e-9 and abs(r.wald_p - 1.2782496187562366e-07) < 1e-12, r
print("FCtx1 PacBio published calls reproduce OR 4.1474 (2.446-7.031), p=1.278e-07 (audit human_fctx1_layer_depth_logistic_recalc.csv)")
pd.set_option("display.width", 260); pd.set_option("display.max_columns", 30)
print(T.fillna("").to_string(index=False))
