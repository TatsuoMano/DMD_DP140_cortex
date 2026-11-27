#!/usr/bin/env python3
"""Does the per-cell-type Dp140-loss step of Down-113 (mouse) track DP140 detection per class (human)?

Exploratory analysis for the Results paragraph about the cell-type breadth of the
Down-113 decline (2026-10-13). The mouse data are 3'-end sci-RNA-seq3 and cannot separate Dp140 from Dp427,
so DP140 detection per class is taken from the human long-read single-nucleus data (frontal cortex, FCtx1 and
FCtx2), and correlated across classes with the mouse step through an explicit human-to-mouse class mapping.

Inputs
  Mouse   2026-09-29_cellwise_primary/results/LA/G4_celltype_steps.tsv, set CW_Down113 (16 cell types;
          step140 = mdx23 - mdx52, step427 = WT - mdx23, per-animal means with WT = 1; the values of Figure 4D).
  Human   per-nucleus short-read QC with class labels and nCount_RNA
          (2026-09-03_full_reaudit/M_fctx2_depth/data/fctx_shortread_percell_qc.csv), and the call sets used
          for the layer table (2026-09-27_r4_recompute/analysis_umi_adjusted_layer_or.py, same functions):
            FCtx1 PacBio published calls (191 barcodes), FCtx1 PacBio junction rule, FCtx1 Nanopore junction rule,
            FCtx2 Nanopore junction rule, FCtx2 PacBio junction rule (11 positives, descriptive only).
Outputs (results/)
  class_mapping.tsv               human class -> mouse type(s), group, basis
  human_class_detection.tsv       per donor, call set and class: nuclei, DP140+, %, DP427 %, Dp71 %, any-DMD %,
                                  median UMI, UMI-standardised DP140 %
  paired_points.tsv               the paired values used in each correlation
  correlations.tsv                Spearman (primary) and Pearson, permutation p, all subsets and versions
  depth_check.tsv                 % DP140 against median UMI per class
  bootstrap_rho.tsv               nucleus bootstrap of the human % (binomial uncertainty) for the primary test
  excluded_classes.tsv            classes below the nuclei threshold
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os, sys, itertools
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm, statsmodels.formula.api as smf

sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

A = (os.environ["DMD_ROOT"] + "/Analysis")
FA = f"{A}/2026-09-03_full_reaudit"
import drsets as DS   # retargeted (wave 2)
HERE = DR.out("2026-10-13_dp140_gradient_vs_decline"); OUT = DR.out("2026-10-13_dp140_gradient_vs_decline/results"); FIG = DR.out("2026-10-13_dp140_gradient_vs_decline/figures")
os.makedirs(OUT, exist_ok=True); os.makedirs(FIG, exist_ok=True)
RNG = np.random.default_rng(20261013)
NPERM = 200_000          # Monte Carlo permutations when exact enumeration exceeds EXACT_MAX
EXACT_MAX = 9            # n <= 9: all n! permutations enumerated (exact p)
MIN_NUCLEI = 50          # a human class enters only with >= 50 nuclei in every donor analysed

# ---------------------------------------------------------------- mouse steps (Figure 4D)
F_MOUSE = DR.mirror("2026-09-29_cellwise_primary/results/LA/G4_celltype_steps.tsv")   # M02c of the same mirror
mouse = pd.read_csv(F_MOUSE, sep="\t"); mouse = mouse[mouse.set == DS.mod("CW_Down113")].set_index("celltype")
assert len(mouse) == 16 or not DS.replay()
F_MUMI = DR.mirror("2026-09-15_pt_ct_markers/results/median_umi_by_celltype.csv")   # L09 of the variant   # mouse median UMI per type, all genotypes
mouse["mouse_median_umi"] = pd.read_csv(F_MUMI).set_index("cell_type").median_umi
# values reported in the manuscript (lines 76-78)
r2 = lambda x: round(float(x), 2)
if DS.replay():   # retargeted: the manuscript values of the old object
    assert r2(mouse.loc["PN_L6_Htr2c", "step140"]) == 0.30
    exc_other = mouse.loc[["PN_L23_IT", "PN_L4_IT", "PN_L5_IT", "PN_L6_CT", "PN_L6_IT"], "step140"]
    assert (r2(exc_other.min()), r2(exc_other.max())) == (0.18, 0.26)
    inn = mouse.loc[["IN_Cck", "IN_Lamp5", "IN_Pvalb", "IN_Sst", "IN_Vip"], "step140"]
    assert (r2(inn.min()), r2(inn.max())) == (0.15, 0.20)
    gl = mouse.loc[["Astrocyte", "Microglia", "ODC", "OPC"], "step140"]
    assert (r2(gl.min()), r2(gl.max())) == (0.06, 0.11)

# ---------------------------------------------------------------- mapping
MAP = [  # human class, mouse type, group, basis
    ("Ex_Neuron_L23", "PN_L23_IT", "excitatory", "layer: L2/3 intratelencephalic"),
    ("Ex_Neuron_L4", "PN_L4_IT", "excitatory", "layer: L4/5 intratelencephalic"),
    ("Ex_Neuron_L4", "PN_L5_IT", "excitatory", "layer: L4/5 intratelencephalic"),
    ("Ex_Neuron_L56", "PN_L6_IT", "excitatory", "layer: L5/6 (human class spans IT, CT and NP types)"),
    ("Ex_Neuron_L56", "PN_L6_CT", "excitatory", "layer: L5/6 (human class spans IT, CT and NP types)"),
    ("Ex_Neuron_L56", "PN_L6_Htr2c", "excitatory", "layer: L5/6 (human class spans IT, CT and NP types)"),
    ("In_Neuron_PVALB", "IN_Pvalb", "interneuron", "marker: PVALB"),
    ("In_Neuron_SST", "IN_Sst", "interneuron", "marker: SST"),
    ("In_Neuron_VIP", "IN_Vip", "interneuron", "marker: VIP"),
    ("In_Neuron_LAMP5", "IN_Lamp5", "interneuron", "marker: LAMP5"),
    ("In_Neuron_ID2", "IN_Cck", "interneuron", "residual CGE class (ID2 in human, Cck in mouse); least certain pair"),
    ("Astrocyte", "Astrocyte", "glia", "class"),
    ("Oligodendrocytes", "ODC", "glia", "class"),
    ("OPC", "OPC", "glia", "class"),
    ("Microglia", "Microglia", "glia", "class"),
    ("Endothelial", "Endothelial", "vascular", "class"),
]
mp = pd.DataFrame(MAP, columns=["human_class", "mouse_type", "group", "basis"])
if not DS.replay():   # retargeted: a mouse type that fails the G4 rule (>= 20 nuclei in all 12 animals) on new data drops out of the mapping
    _gone = sorted(set(mp.mouse_type) - set(mouse.index))
    if _gone:
        print(f"[retarget] mouse types not in G4 of this mirror, left out of the mapping: {_gone}")
    mp = mp[mp.mouse_type.isin(mouse.index)].reset_index(drop=True)
assert set(mp.mouse_type) == set(mouse.index)

# ---------------------------------------------------------------- human calls (same functions as the layer table)
qc = pd.read_csv(f"{FA}/M_fctx2_depth/data/fctx_shortread_percell_qc.csv")
qc["cb"] = qc.cell.str.replace(r"-FCtx[12]$", "", regex=True)
F_PUB = f"{A}/2026-04-27_results_inventory/human_FCtx_longread/barcodes_Dp140_FCtx1.txt"
CELLS = {("FCtx1", "PacBio"): f"{FA}/N_fctx_ont/data/FCtx1_PB/FCtx1_PB_cells.tsv",
         ("FCtx1", "Nanopore"): f"{FA}/N_fctx_ont/data/FCtx1_combined/FCtx1_ONT_cells.tsv",
         ("FCtx2", "Nanopore"): f"{FA}/N_fctx_ont/data/FCtx2_combined/FCtx2_ONT_cells.tsv",
         ("FCtx2", "PacBio"): f"{FA}/N_fctx_ont/data/FCtx2_PB/FCtx2_PB_cells.tsv"}

def pub_calls():
    s = {l.strip().replace("-FCtx1", "") for l in open(F_PUB) if l.strip()}
    assert len(s) == 191; return s

def rule(path, iso):
    c = pd.read_csv(path, sep="\t", dtype={"cb": str})
    return set(c.loc[(c[f"{iso}_pos"] == 1) & (c.exact_barcode_reads > 0), "cb"])

def any_dmd(path):
    c = pd.read_csv(path, sep="\t", dtype={"cb": str})
    return set(c.loc[c.exact_barcode_reads > 0, "cb"])

SETS = [  # key, donor, platform, label, DP140 calls, role
    ("FCtx1_PB_pub", "FCtx1", "PacBio", "FCtx1 PacBio, published calls", pub_calls(), "primary"),
    ("FCtx1_PB_rule", "FCtx1", "PacBio", "FCtx1 PacBio, junction rule", rule(CELLS[("FCtx1", "PacBio")], "DP140"), "sensitivity"),
    ("FCtx1_ONT_rule", "FCtx1", "Nanopore", "FCtx1 Nanopore, junction rule", rule(CELLS[("FCtx1", "Nanopore")], "DP140"), "replication (platform)"),
    ("FCtx2_ONT_rule", "FCtx2", "Nanopore", "FCtx2 Nanopore, junction rule", rule(CELLS[("FCtx2", "Nanopore")], "DP140"), "replication (donor)"),
    ("FCtx2_PB_rule", "FCtx2", "PacBio", "FCtx2 PacBio, junction rule", rule(CELLS[("FCtx2", "PacBio")], "DP140"), "descriptive (11 positives)"),
]

# nuclei threshold: a class enters when it has >= MIN_NUCLEI nuclei in both donors
cnt = qc.groupby(["sample", "celltype"]).size().unstack(0).fillna(0).astype(int)
keep_cls = [c for c in mp.human_class.unique() if (cnt.loc[c] >= MIN_NUCLEI).all()]
excl = cnt.loc[[c for c in cnt.index if c not in keep_cls]].reset_index()
excl["mouse_type"] = excl.celltype.map(dict(zip(mp.human_class, mp.mouse_type))).fillna("no mouse type in Figure 4D")
excl["reason"] = np.where(excl.celltype.isin(mp.human_class), f"fewer than {MIN_NUCLEI} nuclei in a donor", "no mapped mouse type")
excl.to_csv(f"{OUT}/excluded_classes.tsv", sep="\t", index=False)
mp["included"] = mp.human_class.isin(keep_cls)
mp["human_nuclei_FCtx1"] = mp.human_class.map(cnt["FCtx1"]); mp["human_nuclei_FCtx2"] = mp.human_class.map(cnt["FCtx2"])
mp.to_csv(f"{OUT}/class_mapping.tsv", sep="\t", index=False)
mpk = mp[mp.included].copy()
print("included human classes:", keep_cls)

# ---------------------------------------------------------------- per-class human detection
def standardised_pct(d, calls_col):
    """UMI-standardised % per class: logistic dp ~ class + log10 UMI over the included classes of the donor,
    predicted for every nucleus of the donor as if it were in class c, then averaged (marginal standardisation)."""
    f = smf.glm(f"{calls_col} ~ C(celltype) + log10_umi", d, family=sm.families.Binomial()).fit()
    out = {}
    for c in d.celltype.unique():
        dd = d.copy(); dd["celltype"] = c
        out[c] = 100 * float(np.mean(f.predict(dd)))
    return out, float(np.exp(f.params["log10_umi"])), float(f.pvalues["log10_umi"])

det_rows = []
for key, donor, plat, label, calls, role in SETS:
    d = qc[(qc["sample"] == donor) & qc.celltype.isin(keep_cls)].copy()
    d["dp140"] = d.cb.isin(calls).astype(int)
    # DP427: the junction rule is near zero on 3'-biased long reads (first exon ~14 kb from the poly(A) site), so the
    # window rule (first-exon coverage, over-calls via pre-mRNA) is used as a region-level proxy only
    d["dp427"] = d.cb.isin(rule(CELLS[(donor, plat)], "DP427_win")).astype(int)
    d["dp71"] = d.cb.isin(rule(CELLS[(donor, plat)], "Dp71")).astype(int)
    d["anydmd"] = d.cb.isin(any_dmd(CELLS[(donor, plat)])).astype(int)
    d["log10_umi"] = np.log10(d.nCount_RNA)
    std, umi_or, umi_p = standardised_pct(d, "dp140")
    for c, s in d.groupby("celltype"):
        det_rows.append(dict(set=key, label=label, role=role, donor=donor, platform=plat, human_class=c, nuclei=len(s),
                             dp140_pos=int(s.dp140.sum()), pct_dp140=100 * s.dp140.mean(),
                             pct_dp427_window_proxy=100 * s.dp427.mean(), pct_dp71=100 * s.dp71.mean(), pct_any_dmd=100 * s.anydmd.mean(),
                             median_umi=float(np.median(s.nCount_RNA)), pct_dp140_umi_std=std[c],
                             log10_umi_OR_in_model=umi_or, log10_umi_p_in_model=umi_p))
det = pd.DataFrame(det_rows)
det.to_csv(f"{OUT}/human_class_detection.tsv", sep="\t", index=False, float_format="%.6g")

# cross-check against the layer table (TableS_dp140_layer_umi.csv) and the 2026-06-12 per-class CSV
lay = pd.read_csv(f"{A}/2026-09-27_r4_recompute/results/TableS_dp140_layer_umi.csv")
LAB = {"L2/3": "Ex_Neuron_L23", "L4": "Ex_Neuron_L4", "L5/6": "Ex_Neuron_L56"}
SETLAB = {"FCtx1_PB_pub": ("FCtx1", "PacBio, published calls"), "FCtx1_PB_rule": ("FCtx1", "PacBio, junction rule"),
          "FCtx1_ONT_rule": ("FCtx1", "Nanopore, junction rule"), "FCtx2_ONT_rule": ("FCtx2", "Nanopore, junction rule"),
          "FCtx2_PB_rule": ("FCtx2", "PacBio, junction rule")}
for key, (dn, cl) in SETLAB.items():
    for _, r in lay[(lay.donor == dn) & (lay.calls == cl)].iterrows():
        x = det[(det.set == key) & (det.human_class == LAB[r.layer_class])].iloc[0]
        assert (x.nuclei, x.dp140_pos) == (r.nuclei, r.dp140_pos), (key, r.layer_class)
        assert x.median_umi == r.median_UMI
print("layer table reproduced for all five call sets")
old = pd.read_csv(f"{A}/2026-06-12_server_analysis/fctx_results/01_FCtx1_HTR2C_DP140_celltype.csv").set_index("celltype")
cmp_old = det[det.set == "FCtx1_PB_pub"].set_index("human_class")[["nuclei", "dp140_pos"]].join(old[["n_total", "n_DP140"]])
cmp_old["diff"] = cmp_old.dp140_pos - cmp_old.n_DP140
cmp_old.to_csv(f"{OUT}/check_vs_2026-06-12_celltype_csv.tsv", sep="\t")

# ---------------------------------------------------------------- correlation machinery
def _rank(x): return stats.rankdata(x)

def _vcorr(a, B):
    """Pearson r between vector a and each row of matrix B."""
    a = a - a.mean(); Bc = B - B.mean(1, keepdims=True)
    return (Bc @ a) / (np.sqrt((Bc ** 2).sum(1)) * np.sqrt((a ** 2).sum()))

_PERM_CACHE = {}
def _perms(n, strata_key=None, groups=None):
    k = (n, strata_key)
    if k in _PERM_CACHE: return _PERM_CACHE[k]
    if groups is None and n <= EXACT_MAX:
        P = np.array(list(itertools.permutations(range(n))), dtype=np.int16); exact = True
    else:
        exact = False
        if groups is None:
            P = np.argsort(RNG.random((NPERM, n)), axis=1)
        else:
            P = np.tile(np.arange(n), (NPERM, 1))
            for gi in groups:
                P[:, gi] = gi[np.argsort(RNG.random((NPERM, len(gi))), axis=1)]
    _PERM_CACHE[k] = (P, exact); return P, exact

def perm_test(x, y, method, strata=None):
    """Two-sided permutation p for Spearman/Pearson: shuffle y (within strata if given). Exact when n <= EXACT_MAX
    and unstratified; otherwise Monte Carlo with NPERM permutations, p = (1 + #|r*| >= |r|) / (NPERM + 1)."""
    x = np.asarray(x, float); y = np.asarray(y, float); n = len(x)
    if n < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return np.nan, np.nan, "undefined (n < 3 or constant)"
    if method == "spearman":
        x, y = _rank(x), _rank(y)
    obs = float(np.corrcoef(x, y)[0, 1])
    groups = None; skey = None
    if strata is not None:
        strata = np.asarray(strata); groups = [np.where(strata == s)[0] for s in np.unique(strata)]
        skey = tuple(tuple(g) for g in groups)
    P, exact = _perms(n, skey, groups)
    vals = _vcorr(x, y[P])
    hit = np.sum(np.abs(vals) >= abs(obs) - 1e-12)
    if exact:
        return obs, float(hit / len(vals)), f"exact ({len(vals)} permutations)"
    return obs, float((1 + hit) / (len(vals) + 1)), f"Monte Carlo ({len(vals)} permutations{', within neuron and glia strata' if strata is not None else ''})"

def paired(key, version, xcol="pct_dp140"):
    h = det[det.set == key].set_index("human_class")
    m = mpk.merge(mouse[["step140", "step427", "baseline_WT_raw", "n_nuclei_total", "welch_p_23_vs_52", "mouse_median_umi"]], left_on="mouse_type", right_index=True)
    m["x"] = m.human_class.map(h[xcol]); m["median_umi"] = m.human_class.map(h.median_umi)
    for c in ["pct_dp427_window_proxy", "pct_dp71", "pct_any_dmd", "pct_dp140_umi_std", "pct_dp140"]:
        m[c] = m.human_class.map(h[c])
    if version == "collapsed":
        agg = {k: "mean" for k in ["step140", "step427", "baseline_WT_raw", "mouse_median_umi", "x", "median_umi", "pct_dp427_window_proxy", "pct_dp71", "pct_any_dmd", "pct_dp140_umi_std", "pct_dp140"]}
        agg.update(group="first", mouse_type=lambda s: "+".join(s))
        m = m.groupby("human_class", as_index=False).agg(agg)
    m["neuron"] = np.where(m.group.isin(["excitatory", "interneuron"]), "neuron", "glia")
    return m.reset_index(drop=True)

SUBSETS = {"all": lambda m: m, "neurons only": lambda m: m[m.neuron == "neuron"],
           "excitatory only": lambda m: m[m.group == "excitatory"], "interneurons only": lambda m: m[m.group == "interneuron"],
           "glia only": lambda m: m[m.group == "glia"],
           "all, ID2-Cck pair dropped": lambda m: m[m.human_class != "In_Neuron_ID2"]}

rows, pts = [], []
for key, donor, plat, label, calls, role in SETS:
    for version in ["collapsed", "many-to-one"]:
        m = paired(key, version)
        mm = m.copy(); mm.insert(0, "set", key); mm.insert(1, "version", version); pts.append(mm)
        for sub, fsub in SUBSETS.items():
            s = fsub(m)
            for step in ["step140", "step427"]:
                for meth in ["spearman", "pearson"]:
                    r, p, how = perm_test(s.x, s[step], meth)
                    rows.append(dict(set=key, label=label, role=role, version=version, subset=sub, mouse_step=step,
                                     method=meth, n=len(s), n_human_classes=s.human_class.nunique(), r=r, p_perm=p, p_type=how))
            # within-stratum permutation (neuron / glia) on the full set: is the ordering informative beyond the split?
            if sub == "all":
                for step in ["step140", "step427"]:
                    r, p, how = perm_test(s.x, s[step], "spearman", strata=s.neuron.values)
                    rows.append(dict(set=key, label=label, role=role, version=version, subset="all, permuted within neuron and glia",
                                     mouse_step=step, method="spearman", n=len(s), n_human_classes=s.human_class.nunique(), r=r, p_perm=p, p_type=how))
cor = pd.DataFrame(rows)
cor.to_csv(f"{OUT}/correlations.tsv", sep="\t", index=False, float_format="%.6g")
pd.concat(pts).to_csv(f"{OUT}/paired_points.tsv", sep="\t", index=False, float_format="%.6g")

# alternative human predictors, rank partial correlation controlling for depth, and mouse covariates (collapsed)
def partial_spearman(x, y, z):
    """Spearman partial correlation of x and y given z (residuals of ranks); permutation of the y residuals."""
    rx, ry, rz = _rank(x), _rank(y), _rank(z)
    res = lambda a: a - np.polyval(np.polyfit(rz, a, 1), rz)
    ex, ey = res(rx), res(ry)
    r = float(np.corrcoef(ex, ey)[0, 1])
    P = np.argsort(RNG.random((NPERM, len(ey))), axis=1); vals = _vcorr(ex, ey[P])
    return r, float((1 + np.sum(np.abs(vals) >= abs(r) - 1e-12)) / (NPERM + 1))

alt = []
for key in ["FCtx1_PB_pub", "FCtx1_ONT_rule", "FCtx2_ONT_rule"]:
    m = paired(key, "collapsed")
    for xc in ["pct_dp140", "pct_dp140_umi_std", "pct_dp427_window_proxy", "pct_dp71", "pct_any_dmd", "median_umi"]:
        for step in ["step140", "step427"]:
            for sub, fsub in [("all", lambda q: q), ("neurons only", lambda q: q[q.neuron == "neuron"])]:
                s_ = fsub(m); r, p, how = perm_test(s_[xc], s_[step], "spearman")
                alt.append(dict(set=key, predictor=xc, outcome=step, subset=sub, n=len(s_), spearman_rho=r, p_perm=p, p_type=how))
    for z in ["median_umi", "mouse_median_umi", "baseline_WT_raw"]:
        r, p = partial_spearman(m.pct_dp140, m.step140, m[z])
        alt.append(dict(set=key, predictor=f"pct_dp140 given {z} (rank partial)", outcome="step140", subset="all", n=len(m),
                        spearman_rho=r, p_perm=p, p_type=f"Monte Carlo ({NPERM} permutations of residuals)"))
m = paired("FCtx1_PB_pub", "collapsed")
for xc, yc in [("baseline_WT_raw", "step140"), ("mouse_median_umi", "step140"), ("pct_dp140", "baseline_WT_raw"), ("median_umi", "mouse_median_umi")]:
    r, p, how = perm_test(m[xc], m[yc], "spearman")
    alt.append(dict(set="mouse covariates (12 classes, collapsed)", predictor=xc, outcome=yc, subset="all", n=len(m), spearman_rho=r, p_perm=p, p_type=how))
pd.DataFrame(alt).to_csv(f"{OUT}/alternative_predictors_collapsed.tsv", sep="\t", index=False, float_format="%.6g")

# depth check: % DP140 vs median UMI per class, per call set (included classes)
dep = []
for key, *_ in SETS:
    h = det[det.set == key]
    for sub, hh in [("all", h), ("neurons only", h[~h.human_class.isin(["Astrocyte", "Oligodendrocytes", "OPC", "Microglia"])])]:
        r, p, how = perm_test(hh.median_umi, hh.pct_dp140, "spearman")
        dep.append(dict(set=key, subset=sub, n_classes=len(hh), spearman_rho=r, p_perm=p, p_type=how,
                        log10_umi_OR_within_class=h.log10_umi_OR_in_model.iloc[0], log10_umi_p=h.log10_umi_p_in_model.iloc[0]))
pd.DataFrame(dep).to_csv(f"{OUT}/depth_check.tsv", sep="\t", index=False, float_format="%.6g")

# nucleus bootstrap of the human % (binomial resampling per class), primary set, collapsed and many-to-one
B = 10_000; boot = []
for version in ["collapsed", "many-to-one"]:
    m = paired("FCtx1_PB_pub", version); h = det[det.set == "FCtx1_PB_pub"].set_index("human_class")
    n = m.human_class.map(h.nuclei).values; k = m.human_class.map(h.dp140_pos).values
    cls = m.human_class.values; ucls = np.unique(cls)
    for step in ["step140", "step427"]:
        rr = np.empty(B)
        for b in range(B):
            draw = {c: RNG.binomial(int(h.loc[c, "nuclei"]), h.loc[c, "dp140_pos"] / h.loc[c, "nuclei"]) / h.loc[c, "nuclei"] for c in ucls}
            xb = np.array([draw[c] for c in cls]); rr[b] = stats.spearmanr(xb, m[step].values)[0]
        boot.append(dict(set="FCtx1_PB_pub", version=version, mouse_step=step, B=B, rho_median=np.nanmedian(rr),
                         rho_2_5=np.nanpercentile(rr, 2.5), rho_97_5=np.nanpercentile(rr, 97.5), frac_rho_gt0=np.nanmean(rr > 0)))
pd.DataFrame(boot).to_csv(f"{OUT}/bootstrap_rho.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- figure: one panel per file, identical geometry
figprov.apply_arial()
GCOL = {"excitatory": "#c0392b", "interneuron": "#3b6db5", "glia": "#7f8c8d"}
FS = (3.6, 2.8); RECT = [0.15, 0.16, 0.63, 0.74]

def panel(key, step, ylab, title, fname):
    m = paired(key, "many-to-one"); c = cor[(cor.set == key) & (cor.version == "many-to-one") & (cor.subset == "all") & (cor.mouse_step == step) & (cor.method == "spearman")].iloc[0]
    cc = cor[(cor.set == key) & (cor.version == "collapsed") & (cor.subset == "all") & (cor.mouse_step == step) & (cor.method == "spearman")].iloc[0]
    fig = plt.figure(figsize=FS); ax = fig.add_axes(RECT)
    for g, s in m.groupby("group"):
        ax.scatter(s.x, s[step], s=14, color=GCOL[g], edgecolor="black", lw=0.3, zorder=3, label=g)
    ax.axhline(0, color="black", lw=0.5)
    xmax = max(det[det.set.isin(["FCtx1_PB_pub", "FCtx1_ONT_rule", "FCtx2_ONT_rule"])].pct_dp140.max(), 1) * 1.22
    ax.set_xlim(-0.03 * xmax, xmax); ax.set_ylim(-0.08, 0.40)
    ax.set_xlabel(f"Human nuclei with DP140 (%)\n{det[det.set == key].label.iloc[0]}", fontsize=6.5)
    ax.set_ylabel(ylab, fontsize=6.5); ax.tick_params(labelsize=6)
    ax.set_title(title, fontsize=7)
    ax.text(0.03, 0.98, f"Spearman ρ = {c.r:.2f}, p = {c.p_perm:.2g} (n = {c.n} types)\n"
                        f"class means: ρ = {cc.r:.2f}, p = {cc.p_perm:.2g} (n = {cc.n})",
            transform=ax.transAxes, ha="left", va="top", fontsize=5.5)
    figprov.label_points(ax, m.x.values, m[step].values, [t.replace("PN_", "").replace("IN_", "") for t in m.mouse_type], fontsize=4.8,
                         pad_w=26.0, pad_h=7.0, point_pad_w=6.0, point_pad_h=5.0,
                         arrowprops=dict(arrowstyle="-", lw=0.3, color="#999999", shrinkA=0, shrinkB=2.5))
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.legend(fontsize=5.5, frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0), handletextpad=0.2)
    figprov.save_figure(fig, f"{FIG}/{fname}", inputs=[F_MOUSE, F_MUMI, F_PUB, f"{FA}/M_fctx2_depth/data/fctx_shortread_percell_qc.csv"] + list(CELLS.values()),
                        script=__file__, note=f"{title}; {key}; many-to-one mapping", savefig_kwargs={"bbox_inches": None, "dpi": 600})
    plt.close(fig)

panel("FCtx1_PB_pub", "step140", "Dp140-loss step in Down-113\n(mdx23 − mdx52, per-animal means)", "Dp140-loss step against human DP140 detection", "step140_vs_dp140_FCtx1_PacBio")
panel("FCtx1_PB_pub", "step427", "Dp427-only step in Down-113\n(WT − mdx23, per-animal means)", "Dp427-only step against human DP140 detection", "step427_vs_dp140_FCtx1_PacBio")
panel("FCtx1_ONT_rule", "step140", "Dp140-loss step in Down-113\n(mdx23 − mdx52, per-animal means)", "Dp140-loss step against human DP140 detection", "step140_vs_dp140_FCtx1_Nanopore")
panel("FCtx2_ONT_rule", "step140", "Dp140-loss step in Down-113\n(mdx23 − mdx52, per-animal means)", "Dp140-loss step against human DP140 detection", "step140_vs_dp140_FCtx2_Nanopore")

# ---------------------------------------------------------------- console summary
pd.set_option("display.width", 220)
print(det[det.set == "FCtx1_PB_pub"][["human_class", "nuclei", "dp140_pos", "pct_dp140", "pct_dp427_window_proxy", "pct_dp71", "pct_any_dmd", "median_umi", "pct_dp140_umi_std"]].round(2).to_string(index=False))
show = cor[(cor.method == "spearman")][["set", "version", "subset", "mouse_step", "n", "r", "p_perm"]]
print(show.round(4).to_string(index=False))
print(pd.read_csv(f"{OUT}/depth_check.tsv", sep="\t").round(4).to_string(index=False))
print(pd.read_csv(f"{OUT}/alternative_predictors_collapsed.tsv", sep="\t").round(4).to_string(index=False))
print(pd.read_csv(f"{OUT}/bootstrap_rho.tsv", sep="\t").round(3).to_string(index=False))
print(cmp_old.to_string())
