#!/usr/bin/env python3.13
"""Source Data for main Figures 1-7 (manuscript build, 2026-09-29, task D2a).

For each main figure, the panel list comes from Manuscript/Figures/composite/Figure<N>.yaml and each
panel's generating script and inputs from its *.pdf.prov.json. Every value is read or recomputed here
from the primary files the panel scripts read (never typed by hand). Where a panel script hard-codes a
value (annotation text, bar heights), the same value is recomputed from the primary output and checked
with an assert; values that exist only as hard-coded constants are listed under hard_coded.

Outputs (all rewritten on each run, byte-identical across runs):
  candidate/source_data/parts/Fig<N>.xlsx   one sheet; one block per panel, left to right, one blank
                                            column between blocks; row 1 title, row 2 column names
  v3/source_data_manifest_a.json            figure -> panels (label, title, n_rows, columns, sources,
                                            script, hard_coded, schematic, notes), legend checks
  v3/report_D2a.md                          tables only: (a) rows and sources, (b) panels not built,
                                            (c) legend values against the blocks
Inputs are read only. Nothing under Analysis/, Figures/, Doc/ or Tables/ is written.
"""
import sys
sys.dont_write_bytecode = True
import os, re, csv, ast, json, math, itertools, datetime, collections
import numpy as np
import pandas as pd
import yaml
import xlsxwriter
from scipy import stats
from scipy.stats.contingency import odds_ratio as _odds_ratio
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.nonparametric.smoothers_lowess import lowess

R = (os.environ["DMD_ROOT"])
A = f"{R}/Analysis"
FF = f"{R}/Manuscript/Figures/figures_for_final"
COMP = f"{R}/Manuscript/Figures/composite"
NC = f"{R}/Manuscript/Reviews/nc_rebuild_2026-09-28"
OUTD = f"{NC}/candidate/source_data/parts"
MANIFEST = f"{NC}/v3/source_data_manifest_a.json"
REPORT = f"{NC}/v3/report_D2a.md"
THIS = os.path.abspath(__file__)
os.makedirs(OUTD, exist_ok=True)

# ----------------------------------------------------------------------------------------------
# bookkeeping
# ----------------------------------------------------------------------------------------------
BLOCKS = collections.defaultdict(list)     # fig -> list of block dicts (in sheet order)
PANELS = collections.defaultdict(dict)     # fig -> label -> panel record for the manifest
CHECKS = []                                # legend / description checks


def panel_meta(fig, label, title, script, sources, hard_coded=None, schematic=False, notes=""):
    PANELS[fig][label] = dict(label=label, title=title, n_rows=0, columns=[], sources=sorted(set(sources)),
                              script=script, hard_coded=list(hard_coded or []), schematic=schematic,
                              notes=notes, blocks=[])


def block(fig, label, title, df, coldefs, sources=None):
    """Add a block for panel `label`. coldefs: {column: definition}; every column must be defined."""
    missing = [c for c in df.columns if c not in coldefs]
    assert not missing, (fig, label, missing)
    df = df.reset_index(drop=True)
    BLOCKS[fig].append(dict(label=label, title=title, df=df))
    p = PANELS[fig][label]
    p["n_rows"] += len(df)
    p["blocks"].append(dict(title=title, n_rows=len(df), columns=[dict(name=c, definition=coldefs[c]) for c in df.columns]))
    for c in df.columns:
        if c not in [x["name"] for x in p["columns"]]:
            p["columns"].append(dict(name=c, definition=coldefs[c]))
    if sources:
        p["sources"] = sorted(set(p["sources"]) | set(sources))


def _match(legend, value):
    """Legend value as printed (string) against a computed number, at the legend's precision."""
    s = legend.replace("−", "-").replace(",", "").replace("×10", "e").replace("⁻", "-")
    s = s.translate(str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹", "0123456789"))
    if "e" in s.lower():
        m, e = s.lower().split("e")
        sig = len(m.replace("-", "").replace(".", "").lstrip("0")) or 1
        return abs(float(f"{value:.{sig - 1}e}") - float(f"{float(m)}e{int(e)}")) <= 1e-12 * max(1, abs(value)) + 1e-300
    dec = len(s.split(".")[1]) if "." in s else 0
    return abs(value - float(s)) <= 0.5 * 10 ** (-dec) + 1e-9


def chk(fig, panel, item, legend, value, where="legend", note=""):
    """Record one check. legend: string as printed; value: number (or exact string/int comparison)."""
    if isinstance(value, str) or isinstance(legend, int):
        ok = str(legend) == str(value)
        shown = str(value)
    else:
        ok = _match(str(legend), float(value))
        shown = f"{float(value):.6g}"
    CHECKS.append(dict(figure=fig, panel=panel, item=item, legend=str(legend), block_value=shown, match=bool(ok),
                       where=where, note=note))
    return ok


def prov(path):
    d = json.load(open(path + ".prov.json"))
    sc = d.get("script", {})
    sc = sc.get("path") if isinstance(sc, dict) else sc
    ins = [(x.get("path") if isinstance(x, dict) else x) for x in d.get("inputs", [])]
    return sc, ins


def panels_from_yaml(n):
    y = yaml.safe_load(open(f"{COMP}/Figure{n}.yaml"))
    out = []

    def walk(r):
        for x in r:
            if isinstance(x, list):
                yield from walk(x)
            else:
                yield x
    for p in walk(y["rows"]):
        f = os.path.normpath(os.path.join(COMP, p["file"]))
        out.append((p["label"].lower(), f))
    return out


PANEL_FILES = {f"Fig{n}": panels_from_yaml(n) for n in range(1, 8)}


def P(fig, label):
    """(script, inputs) from the provenance sidecar of the panel file named in the composite spec."""
    f = dict(PANEL_FILES[fig])[label]
    return prov(f)


def wilson(k, n, z=1.959963985):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return 100 * (c - h), 100 * (c + h)


def exact_perm_p(a, b):
    allv = np.concatenate([a, b]); obs = a.mean() - b.mean()
    perms = [allv[list(c)].mean() - np.delete(allv, list(c)).mean() for c in itertools.combinations(range(len(allv)), len(a))]
    return float(np.mean(np.abs(perms) >= abs(obs) - 1e-12))


def cohend(a, b):
    s = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    return (a.mean() - b.mean()) / s if s > 0 else 0.0


def ca_trend(tab):
    """Two-sided Cochran–Armitage trend test, scores 0,1,2, normal approximation (as N_fctx_ont scripts)."""
    a = np.array([[k, n - k] for k, n in tab], dtype=float); lvl = np.arange(len(tab))
    nk = a[:, 0]; nn = a.sum(1); pb = nk.sum() / nn.sum()
    T = np.sum(lvl * (nk - nn * pb)); V = pb * (1 - pb) * (np.sum(nn * lvl ** 2) - np.sum(nn * lvl) ** 2 / nn.sum())
    z = T / np.sqrt(V); return z, 2 * (1 - stats.norm.cdf(abs(z)))


# ================================================================================================
# Figure 1
# ================================================================================================
F = "Fig1"
N = f"{A}/2026-09-03_full_reaudit/N_fctx_ont"
UMAP_ALL = f"{A}/2026-09-03_full_reaudit/L_panel_data/data/fctx_umap_htr2c.csv"
SUBC = f"{N}/data/subcluster/FCtx_L56_subclusters.csv"
QC = f"{A}/2026-09-03_full_reaudit/M_fctx2_depth/data/fctx_shortread_percell_qc.csv"
TECH = f"{N}/technology_comparison.json"
CALLF = {("FCtx1", "PacBio"): f"{N}/data/FCtx1_PB/FCtx1_PB_cells.tsv", ("FCtx1", "Nanopore"): f"{N}/data/FCtx1_combined/FCtx1_ONT_cells.tsv",
         ("FCtx2", "PacBio"): f"{N}/data/FCtx2_PB/FCtx2_PB_cells.tsv", ("FCtx2", "Nanopore"): f"{N}/data/FCtx2_combined/FCtx2_ONT_cells.tsv"}


def calls(k):
    c = pd.read_csv(CALLF[k], sep="\t", dtype={"cb": str})
    return set(c.loc[(c.DP140_pos == 1) & (c.exact_barcode_reads > 0), "cb"])


DP = {k: calls(k) for k in CALLF}
um = pd.read_csv(UMAP_ALL)
um["donor"] = um.cell.str.split("-").str[-1]
um["cb"] = um.cell.str.split("-").str[0]


def broad(c):   # _UMAP_pair.py load_fctx_all(), --coarse
    if c.startswith("Ex_Neuron"): return "Excitatory"
    if c.startswith("In_Neuron"): return "Inhibitory"
    if c == "Astrocyte": return "Astrocyte"
    if c in ("Oligodendrocytes", "OPC"): return "Oligo / OPC"
    if c == "Microglia": return "Microglia"
    return "Vascular"


um["broad"] = um.celltype.map(broad)
qc = pd.read_csv(QC)
assert (um.merge(qc, on="cell").pipe(lambda m: (m.celltype_x == m.celltype_y).all())), "embedding annotation differs from final"
sc_, ins = P(F, "a")
panel_meta(F, "a", "One row per nucleus: embedding coordinates, donor, and broad class", sc_, ins + [UMAP_ALL, QC],
           notes="Broad classes are the grouping of _UMAP_pair.py --coarse. Cell-type labels equal the final annotation (fctx_shortread_percell_qc.csv) for all 15,130 nuclei (asserted).")
d1a = pd.DataFrame({"nucleus_id": um.cell, "donor": um.donor, "UMAP_1": um.UMAP_1, "UMAP_2": um.UMAP_2,
                    "cell_type": um.celltype, "broad_class": um.broad})
block(F, "a", "Fig. 1a. One row per nucleus: embedding coordinates, donor, and broad class", d1a,
      {"nucleus_id": "10x barcode with donor suffix", "donor": "FCtx1 or FCtx2", "UMAP_1": "shared short-read UMAP coordinate 1",
       "UMAP_2": "shared short-read UMAP coordinate 2", "cell_type": "final short-read cell-type annotation (16 types)",
       "broad_class": "broad class drawn in the panel (Ex_Neuron_* = Excitatory, In_Neuron_* = Inhibitory, Oligodendrocytes and OPC = Oligo / OPC, Endothelial, Fibroblast, Mural and Pericyte = Vascular)"})
cs = pd.crosstab(um.broad, um.donor).reindex(["Excitatory", "Inhibitory", "Astrocyte", "Oligo / OPC", "Microglia", "Vascular"])
d1a2 = pd.DataFrame({"broad_class": cs.index, "nuclei_FCtx1": cs["FCtx1"].values, "nuclei_FCtx2": cs["FCtx2"].values,
                     "nuclei_both_donors": (cs["FCtx1"] + cs["FCtx2"]).values})
block(F, "a", "Fig. 1a (continued). Nuclei per broad class and donor", d1a2,
      {"broad_class": "broad class as in the panel", "nuclei_FCtx1": "nuclei of FCtx1 in the class", "nuclei_FCtx2": "nuclei of FCtx2 in the class",
       "nuclei_both_donors": "nuclei of both donors in the class"})
chk(F, "header", "nuclei FCtx1", 8055, int((um.donor == "FCtx1").sum()))
chk(F, "header", "nuclei FCtx2", 7075, int((um.donor == "FCtx2").sum()))
chk(F, "a", "nuclei on the embedding", 15130, len(um))
for cls, tot, f1, f2 in [("Excitatory", 3920, 1633, 2287), ("Inhibitory", 2843, 1333, 1510), ("Astrocyte", 3319, 1776, 1543),
                         ("Oligo / OPC", 3193, 2338, 855), ("Microglia", 1498, 914, 584), ("Vascular", 357, 61, 296)]:
    r = d1a2.set_index("broad_class").loc[cls]
    chk(F, "a", f"{cls} nuclei (both, FCtx1, FCtx2)", f"{tot} {f1} {f2}",
        f"{int(r.nuclei_both_donors)} {int(r.nuclei_FCtx1)} {int(r.nuclei_FCtx2)}", where="Source Data description")

# ---- 1b
sc_, ins = P(F, "b")
panel_meta(F, "b", "One row per nucleus: embedding coordinates, donor, and Nanopore DP140 call", sc_,
           ins + [UMAP_ALL, CALLF[("FCtx1", "Nanopore")], CALLF[("FCtx2", "Nanopore")]],
           notes="DP140 call = strict set of N_fctx_ont (DP140_pos == 1 and exact_barcode_reads > 0), the rule of _UMAP_pair.py.")
pos_b = np.array([cb in DP[(dn, "Nanopore")] for cb, dn in zip(um.cb, um.donor)]).astype(int)
d1b = pd.DataFrame({"nucleus_id": um.cell, "donor": um.donor, "UMAP_1": um.UMAP_1, "UMAP_2": um.UMAP_2, "DP140_call_Nanopore": pos_b})
block(F, "b", "Fig. 1b. One row per nucleus: embedding coordinates, donor, and Nanopore DP140 first-exon call", d1b,
      {"nucleus_id": "10x barcode with donor suffix", "donor": "FCtx1 or FCtx2", "UMAP_1": "shared short-read UMAP coordinate 1",
       "UMAP_2": "shared short-read UMAP coordinate 2",
       "DP140_call_Nanopore": "1 = primary Nanopore alignment crossing the RefSeq junction into the DP140 first exon with an exact barcode match (red in the panel); 0 = no call (gray)"})
chk(F, "b", "DP140+ nuclei, Nanopore", 496, int(pos_b.sum()))
chk(F, "b", "DP140+ nuclei FCtx1", 327, int(pos_b[um.donor.values == "FCtx1"].sum()))
chk(F, "b", "DP140+ nuclei FCtx2", 169, int(pos_b[um.donor.values == "FCtx2"].sum()))

# ---- 1c
LAY = ["Ex_Neuron_L23", "Ex_Neuron_L4", "Ex_Neuron_L56"]
LAYLAB = {"Ex_Neuron_L23": "L2/3", "Ex_Neuron_L4": "L4", "Ex_Neuron_L56": "L5/6"}
qc["cb"] = qc.cell.str.replace(r"-FCtx[12]$", "", regex=True)
tech = json.load(open(TECH))
rows1c, glm_rows, tr_rows = [], [], []
for plat in ["Nanopore", "PacBio"]:
    fr = []
    for donor in ["FCtx1", "FCtx2"]:
        d = qc[(qc["sample"] == donor) & qc.celltype.isin(LAY)].copy()
        d["y"] = d.cb.isin(DP[(donor, plat)]).astype(int); d["donor"] = donor; fr.append(d)
        tab = []
        for L in LAY:
            dd = d[d.celltype == L]
            rows1c.append(dict(donor=donor, platform=plat, layer_class=LAYLAB[L], cell_type=L, nuclei=len(dd),
                               DP140_positive_nuclei=int(dd.y.sum()), DP140_rate_percent=100 * dd.y.mean()))
            tab.append((int(dd.y.sum()), len(dd)))
        z, p = ca_trend(tab)
        tr_rows.append(dict(donor=donor, platform=plat, test="two-sided Cochran–Armitage trend over L2/3, L4, L5/6 (scores 0, 1, 2)",
                            z=z, p_value=p))
        # the rates drawn by the panel script come from technology_comparison.json
        tj = [t for t in tech if t["sample"] == donor and t["tech"] == ("ONT" if plat == "Nanopore" else "PacBio")][0]
        for L, key in zip(LAY, ["L23", "L4", "L56"]):
            r_ = [x for x in rows1c if x["donor"] == donor and x["platform"] == plat and x["cell_type"] == L][0]
            assert abs(r_["DP140_rate_percent"] - tj[key]) < 1e-9, (donor, plat, L)
        assert abs(p - tj["trend_p"]) < 1e-12 * max(1, p) + 1e-15, (donor, plat, p, tj["trend_p"])
    d = pd.concat(fr); d["layer"] = d.celltype.map({c: i for i, c in enumerate(LAY)})
    f = smf.glm("y ~ layer + C(donor)", d, family=sm.families.Binomial()).fit()
    ci = np.exp(f.conf_int().loc["layer"])
    glm_rows.append(dict(platform=plat, model="logistic regression, y ~ layer step (0, 1, 2) + donor (categorical); nuclei as the unit",
                         nuclei=len(d), DP140_positive_nuclei=int(d.y.sum()), odds_ratio_per_layer_step=float(np.exp(f.params["layer"])),
                         CI95_low=float(ci.iloc[0]), CI95_high=float(ci.iloc[1]), Wald_p_value=float(f.pvalues["layer"])))
d1c = pd.DataFrame(rows1c)
sc_, ins = P(F, "c")
panel_meta(F, "c", "One row per layer class, donor and platform: nuclei, DP140+ nuclei and rate; donor-adjusted odds ratio per layer step; trend tests",
           sc_, ins + [TECH, QC] + list(CALLF.values()),
           notes="Bar heights equal technology_comparison.json (asserted). The in-panel annotation 'OR 1.80 / layer step, p 3.5e-12' is hard-coded in the panel script; it is recomputed here with the model of lookup L1 (statsmodels GLM, binomial, logit) and matches. Cell types from the final annotation; excitatory nuclei do not differ between the processing and final annotations (lookup L6).")
block(F, "c", "Fig. 1c. DP140 detection rate per excitatory layer class, donor, and long-read platform", d1c,
      {"donor": "FCtx1 or FCtx2 (bar color)", "platform": "long-read platform (bar shade)", "layer_class": "layer label on the x-axis",
       "cell_type": "short-read cell type", "nuclei": "nuclei of the layer class in the donor (denominator)",
       "DP140_positive_nuclei": "nuclei with a strict DP140 first-exon call on the platform", "DP140_rate_percent": "bar height, 100 x positive / nuclei"})
g1c = pd.DataFrame(glm_rows)
block(F, "c", "Fig. 1c (continued). Donor-adjusted odds ratio of DP140 detection per layer step", g1c,
      {"platform": "long-read platform", "model": "model and unit", "nuclei": "excitatory nuclei of both donors in the model",
       "DP140_positive_nuclei": "positive nuclei in the model", "odds_ratio_per_layer_step": "exp(coefficient of the layer step)",
       "CI95_low": "lower 95% Wald confidence limit", "CI95_high": "upper 95% Wald confidence limit", "Wald_p_value": "two-sided Wald p"})
t1c = pd.DataFrame(tr_rows)
block(F, "c", "Fig. 1c (continued). Layer trend test per donor and platform", t1c,
      {"donor": "donor", "platform": "platform", "test": "test", "z": "trend statistic", "p_value": "two-sided p"})
gN = g1c.set_index("platform")
chk(F, "c", "OR per layer step, Nanopore", "1.80", gN.loc["Nanopore", "odds_ratio_per_layer_step"])
chk(F, "c", "CI low, Nanopore", "1.53", gN.loc["Nanopore", "CI95_low"])
chk(F, "c", "CI high, Nanopore", "2.13", gN.loc["Nanopore", "CI95_high"])
chk(F, "c", "p, Nanopore", "3.5e-12", gN.loc["Nanopore", "Wald_p_value"])
chk(F, "c", "OR per layer step, PacBio", "2.12", gN.loc["PacBio", "odds_ratio_per_layer_step"])
chk(F, "c", "CI low, PacBio", "1.66", gN.loc["PacBio", "CI95_low"])
chk(F, "c", "CI high, PacBio", "2.70", gN.loc["PacBio", "CI95_high"])
chk(F, "c", "p, PacBio", "1.3e-9", gN.loc["PacBio", "Wald_p_value"])
for L, v in zip(["L2/3", "L4", "L5/6"], ["4.0", "9.4", "9.9"]):
    chk(F, "c", f"FCtx2 Nanopore rate {L} (%)", v, d1c[(d1c.donor == "FCtx2") & (d1c.platform == "Nanopore") & (d1c.layer_class == L)].DP140_rate_percent.iloc[0])
chk(F, "c", "FCtx2 Nanopore trend p", "9.4e-7", t1c[(t1c.donor == "FCtx2") & (t1c.platform == "Nanopore")].p_value.iloc[0])
assert _match("1.80", gN.loc["Nanopore", "odds_ratio_per_layer_step"]) and _match("3.5e-12", gN.loc["Nanopore", "Wald_p_value"])   # panel annotation

# ---- 1d / 1e
sub = pd.read_csv(SUBC)
sub["cb"] = sub.cell.str.split("-").str[0]
NAME = {0: "NP-like", 1: "CT-like", 2: "IT-like", 3: "other", 4: "ET-like"}
sc_, ins = P(F, "d")
panel_meta(F, "d", "One row per Ex_Neuron_L56 nucleus: embedding coordinates, donor, and sub-cluster", sc_, ins + [SUBC])
d1d = pd.DataFrame({"nucleus_id": sub.cell, "donor": sub["sample"], "sub_UMAP_1": sub.sub_UMAP_1, "sub_UMAP_2": sub.sub_UMAP_2,
                    "subcluster": sub.seurat_clusters, "subcluster_name": sub.seurat_clusters.map(NAME)})
block(F, "d", "Fig. 1d. One row per Ex_Neuron_L56 nucleus: sub-cluster embedding coordinates, donor, and sub-cluster", d1d,
      {"nucleus_id": "10x barcode with donor suffix", "donor": "FCtx1 or FCtx2", "sub_UMAP_1": "UMAP coordinate 1 of the Ex_Neuron_L56 re-clustering",
       "sub_UMAP_2": "UMAP coordinate 2 of the Ex_Neuron_L56 re-clustering", "subcluster": "Seurat sub-cluster number (0-4)",
       "subcluster_name": "name given from the sub-cluster's own markers"})
chk(F, "d", "Ex_Neuron_L56 nuclei", 255, len(sub))
for k, v in zip(range(5), [93, 56, 47, 42, 17]):
    chk(F, "d", f"sub-cluster {k} nuclei", v, int((sub.seurat_clusters == k).sum()))
sub["y_Nanopore"] = [int(cb in DP[(s, "Nanopore")]) for cb, s in zip(sub.cb, sub["sample"])]
sub["y_PacBio"] = [int(cb in DP[(s, "PacBio")]) for cb, s in zip(sub.cb, sub["sample"])]
sc_, ins = P(F, "e")
panel_meta(F, "e", "One row per Ex_Neuron_L56 nucleus: embedding coordinates, donor, and Nanopore DP140 call", sc_,
           ins + [SUBC, CALLF[("FCtx1", "Nanopore")], CALLF[("FCtx2", "Nanopore")]])
d1e = pd.DataFrame({"nucleus_id": sub.cell, "donor": sub["sample"], "sub_UMAP_1": sub.sub_UMAP_1, "sub_UMAP_2": sub.sub_UMAP_2,
                    "DP140_call_Nanopore": sub.y_Nanopore})
block(F, "e", "Fig. 1e. One row per Ex_Neuron_L56 nucleus: sub-cluster embedding coordinates, donor, and Nanopore DP140 call", d1e,
      {"nucleus_id": "10x barcode with donor suffix", "donor": "FCtx1 or FCtx2", "sub_UMAP_1": "UMAP coordinate 1 of the Ex_Neuron_L56 re-clustering",
       "sub_UMAP_2": "UMAP coordinate 2 of the Ex_Neuron_L56 re-clustering",
       "DP140_call_Nanopore": "1 = strict Nanopore DP140 first-exon call (red); 0 = no call (gray)"})
chk(F, "e", "DP140+ nuclei in Ex_Neuron_L56, Nanopore", 41, int(sub.y_Nanopore.sum()))

# ---- 1f  (R1-10: per sub-cluster x platform x donor)
rows1f = []
for plat in ["Nanopore", "PacBio"]:
    for k in range(5):
        for donor in ["FCtx1", "FCtx2", "both"]:
            s = sub[(sub.seurat_clusters == k) & ((sub["sample"] == donor) if donor != "both" else True)]
            y = s[f"y_{plat}"]
            rows1f.append(dict(platform=plat, subcluster=k, subcluster_name=NAME[k], donor=donor, nuclei=len(s),
                               DP140_positive_nuclei=int(y.sum()), DP140_rate_percent=(100 * y.mean()) if len(s) else np.nan))
d1f = pd.DataFrame(rows1f)
tests1f = []
for plat in ["Nanopore", "PacBio"]:
    ct = pd.crosstab(sub.seurat_clusters, sub[f"y_{plat}"])
    chi, p, dof, ex = stats.chi2_contingency(ct)
    tests1f.append(dict(platform=plat, comparison="5 sub-clusters x DP140 call, donors pooled", test="Pearson chi-square (scipy chi2_contingency, no continuity correction)",
                        statistic=chi, degrees_of_freedom=int(dof), estimate=np.nan, CI95_low=np.nan, CI95_high=np.nan, p_value=p,
                        group_rate_percent=np.nan, rest_rate_percent=np.nan))
    s = sub.copy(); s["y"] = s[f"y_{plat}"]; s["target"] = s.seurat_clusters.isin([0, 2]).astype(int)
    f = smf.glm("y ~ target + C(sample)", s, family=sm.families.Binomial()).fit()
    ci = np.exp(f.conf_int().loc["target"])
    tests1f.append(dict(platform=plat, comparison="NP-like + IT-like (0, 2) against sub-clusters 1, 3, 4; donor as covariate",
                        test="logistic regression (statsmodels GLM, binomial, logit), two-sided Wald", statistic=np.nan, degrees_of_freedom=np.nan,
                        estimate=float(np.exp(f.params["target"])), CI95_low=float(ci.iloc[0]), CI95_high=float(ci.iloc[1]),
                        p_value=float(f.pvalues["target"]), group_rate_percent=100 * s[s.target == 1].y.mean(),
                        rest_rate_percent=100 * s[s.target == 0].y.mean()))
t1f = pd.DataFrame(tests1f)
sc_, ins = P(F, "f")
panel_meta(F, "f", "One row per sub-cluster, platform and donor: nuclei, DP140+ nuclei and rate; chi-square and donor-adjusted odds ratio", sc_,
           ins + [SUBC] + list(CALLF.values()),
           notes="Bars are the 'both' rows (donors pooled). Per-donor rows added for R1-10 (values that the Figure S7C legend no longer carries). The in-panel annotation 'OR 4.06, p 8.2e-4' is hard-coded in the panel script and is recomputed here (matches).")
block(F, "f", "Fig. 1f. DP140 detection per Ex_Neuron_L56 sub-cluster, platform, and donor", d1f,
      {"platform": "long-read platform (bar shade)", "subcluster": "sub-cluster number", "subcluster_name": "sub-cluster name",
       "donor": "FCtx1, FCtx2, or both (both = the bar drawn)", "nuclei": "nuclei in the sub-cluster (denominator)",
       "DP140_positive_nuclei": "nuclei with a strict DP140 call on the platform", "DP140_rate_percent": "100 x positive / nuclei"})
block(F, "f", "Fig. 1f (continued). Tests across sub-clusters", t1f,
      {"platform": "platform", "comparison": "what is compared", "test": "test and implementation", "statistic": "chi-square statistic",
       "degrees_of_freedom": "degrees of freedom", "estimate": "odds ratio (exp of the coefficient)", "CI95_low": "lower 95% Wald limit",
       "CI95_high": "upper 95% Wald limit", "p_value": "p", "group_rate_percent": "DP140 rate in sub-clusters 0 and 2 (pooled donors)",
       "rest_rate_percent": "DP140 rate in sub-clusters 1, 3 and 4 (pooled donors)"})
tt = t1f.set_index(["platform", "test"])
chiN = t1f[(t1f.platform == "Nanopore") & t1f.test.str.startswith("Pearson")].iloc[0]
chiP = t1f[(t1f.platform == "PacBio") & t1f.test.str.startswith("Pearson")].iloc[0]
orN = t1f[(t1f.platform == "Nanopore") & t1f.test.str.startswith("logistic")].iloc[0]
orP = t1f[(t1f.platform == "PacBio") & t1f.test.str.startswith("logistic")].iloc[0]
chk(F, "f", "5x2 chi-square p, Nanopore", "0.0068", chiN.p_value)
chk(F, "f", "5x2 chi-square p, PacBio", "0.020", chiP.p_value)
chk(F, "f", "NP+IT rate, Nanopore (%)", "23.6", orN.group_rate_percent)
chk(F, "f", "remainder rate, Nanopore (%)", "7.0", orN.rest_rate_percent)
chk(F, "f", "OR NP+IT vs rest, Nanopore", "4.06", orN.estimate)
chk(F, "f", "CI low, Nanopore", "1.79", orN.CI95_low)
chk(F, "f", "CI high, Nanopore", "9.22", orN.CI95_high)
chk(F, "f", "Wald p, Nanopore", "8.2e-4", orN.p_value)
chk(F, "f", "OR NP+IT vs rest, PacBio", "5.36", orP.estimate)
chk(F, "f", "CI low, PacBio", "1.78", orP.CI95_low)
chk(F, "f", "CI high, PacBio", "16.17", orP.CI95_high)
chk(F, "f", "Wald p, PacBio", "0.0029", orP.p_value)
both = d1f[d1f.donor == "both"]
for plat, lst in [("Nanopore", "22/93 6/56 11/47 1/42 1/17"), ("PacBio", "15/93 3/56 8/47 1/42 0/17")]:
    b = both[both.platform == plat].sort_values("subcluster")
    chk(F, "f", f"per sub-cluster DP140+/nuclei, {plat}", lst, " ".join(f"{a}/{n}" for a, n in zip(b.DP140_positive_nuclei, b.nuclei)),
        where="Figure S7C legend (R1-10, moved to Source Data 1f)")
bN = both[both.platform == "Nanopore"].sort_values("subcluster")
chk(F, "f", "per sub-cluster DP140 rate, Nanopore (%)", "23.7 10.7 23.4 2.4 5.9", " ".join(f"{v:.1f}" for v in bN.DP140_rate_percent),
    where="data_requests item 19 (Figure S7C legend before v3)")
fx2 = d1f[(d1f.donor == "FCtx2") & (d1f.platform == "Nanopore")]
chk(F, "f", "FCtx2 Ex_Neuron_L56 DP140+ on Nanopore", 7, int(fx2.DP140_positive_nuclei.sum()), where="Figure S7C legend")

# ================================================================================================
# Figure 2
# ================================================================================================
F = "Fig2"
BS = f"{A}/2026-09-03_full_reaudit/E_brainspan_exon/brainspan_DMD_isoform_exons_persample.csv"
bs = pd.read_csv(BS)
ctx = bs[bs.ctx].copy()
PERIODS = [("early fetal 8-12 pcw", 0, 12.5), ("mid fetal 13-18 pcw", 12.5, 18.5), ("late fetal 19-37 pcw", 18.5, 40),
           ("infancy 0-1 yr", 40, 93), ("childhood 2-11 yr", 93, 650), ("adolescence 13-19 yr", 650, 1050), ("adult 21-40 yr", 1050, 3000)]


def period_of(p):
    for lab, lo, hi in PERIODS:
        if lo <= p < hi:
            return lab


ctx["period"] = ctx.pcw.map(period_of)
MEAS = [("DP140_exon_RPKM", "DP140 first exon"), ("DP427_5p_exons_meanRPKM", "mean of the 53 exons upstream of the DP140 first exon"),
        ("Dp71_exon_RPKM", "DP71 first exon")]
x = np.log10(ctx.pcw.values)
lw = {k: lowess(ctx[k].values, x, frac=0.4, return_sorted=False) for k, _ in MEAS}
sc_, ins = P(F, "a")
rows_meta = pd.read_csv(f"{A}/2026-09-03_full_reaudit/E_brainspan_exon/data/rows_metadata.csv")
dmd = rows_meta[rows_meta.gene_symbol == "DMD"]
n_up = int((dmd.start > 32173586).sum())
assert n_up == 53, n_up
panel_meta(F, "a", "One row per neocortical sample: RPKM of the three exon sets, age, donor and period; period means with 95% CI; tests", sc_, ins + [BS],
           notes="Per-sample table written by analysis_brainspan_dp140_exon.py from the BrainSpan exon matrix (well_known_file 267666524). Detection = RPKM > 0 (lookup L8). LOWESS fits recomputed with the panel's call (frac 0.4 on log10 pcw).")
d2a = pd.DataFrame({"sample_column": ctx.column_num, "donor_id": ctx.donor_id, "donor_name": ctx.donor_name, "age": ctx.age,
                    "age_pcw_equivalent": ctx.pcw, "structure": ctx.structure_acronym, "period": ctx.period,
                    "DP140_first_exon_RPKM": ctx.DP140_exon_RPKM, "upstream_53_exons_mean_RPKM": ctx.DP427_5p_exons_meanRPKM,
                    "DP71_first_exon_RPKM": ctx.Dp71_exon_RPKM,
                    "LOWESS_DP140_first_exon": lw["DP140_exon_RPKM"], "LOWESS_upstream_53_exons": lw["DP427_5p_exons_meanRPKM"],
                    "LOWESS_DP71_first_exon": lw["Dp71_exon_RPKM"]})
block(F, "a", "Fig. 2a. One row per BrainSpan neocortical sample: RPKM of the three exon sets, age, donor, and period (gray points, LOWESS trend)", d2a,
      {"sample_column": "column number of the sample in the BrainSpan exon matrix", "donor_id": "BrainSpan donor id", "donor_name": "BrainSpan donor name",
       "age": "age as given by BrainSpan", "age_pcw_equivalent": "age in post-conceptional weeks (postnatal: 40 + 4.345 x months or 40 + 52.14 x years); x-axis on log scale",
       "structure": "neocortical structure (regions of one donor are separate points)", "period": "developmental period bin",
       "DP140_first_exon_RPKM": "RPKM of the DP140 unique first exon (hg19 chrX:32,173,487-32,173,586)",
       "upstream_53_exons_mean_RPKM": "mean RPKM of the 53 DMD exons upstream (5') of the DP140 first exon",
       "DP71_first_exon_RPKM": "RPKM of the DP71 first exon (hg19 chrX:31,284,926-31,285,069)",
       "LOWESS_DP140_first_exon": "LOWESS fit at the sample (frac 0.4, x = log10 pcw), left panel line",
       "LOWESS_upstream_53_exons": "LOWESS fit, middle panel line", "LOWESS_DP71_first_exon": "LOWESS fit, right panel line"})
per_rows = []
for k, lab in MEAS:
    for plab, lo, hi in PERIODS:
        m = (ctx.pcw >= lo) & (ctx.pcw < hi); y = ctx.loc[m, k].values
        half = 1.96 * y.std(ddof=1) / np.sqrt(len(y))
        per_rows.append(dict(exon_set=lab, period=plab, samples=int(m.sum()), donors=int(ctx.loc[m, "donor_id"].nunique()),
                             plotted_at_pcw=float(np.median(ctx.pcw[m])), mean_RPKM=y.mean(), SD_RPKM=y.std(ddof=1),
                             CI95_low=y.mean() - half, CI95_high=y.mean() + half,
                             samples_RPKM_above_0=int((y > 0).sum()), percent_samples_RPKM_above_0=100 * (y > 0).mean()))
p2a = pd.DataFrame(per_rows)
block(F, "a", "Fig. 2a (continued). Period means with 95% CI (black points)", p2a,
      {"exon_set": "exon set (panel)", "period": "developmental period", "samples": "neocortical samples in the period (n per period)",
       "donors": "donors in the period", "plotted_at_pcw": "median pcw of the period's samples (x position of the black point)",
       "mean_RPKM": "period mean", "SD_RPKM": "standard deviation over samples",
       "CI95_low": "mean - 1.96 x SD / sqrt(n) (error bar)", "CI95_high": "mean + 1.96 x SD / sqrt(n) (error bar)",
       "samples_RPKM_above_0": "samples with RPKM > 0 (detection)", "percent_samples_RPKM_above_0": "percentage of samples with RPKM > 0"})
don = ctx.groupby("donor_id").agg(pcw=("pcw", "first"), y=("DP140_exon_RPKM", "mean"))
u = stats.mannwhitneyu(don.y[don.pcw < 40], don.y[don.pcw >= 40], alternative="two-sided")
rs = stats.spearmanr(ctx.pcw, ctx.DP140_exon_RPKM)
rd = stats.spearmanr(don.pcw, don.y)
t2a = pd.DataFrame([
    dict(test="prenatal vs postnatal donors, DP140 first exon (donor mean of neocortical samples)", method="two-sided Mann–Whitney U",
         unit="donor", n_first=int((don.pcw < 40).sum()), n_second=int((don.pcw >= 40).sum()), statistic=float(u.statistic), p_value=float(u.pvalue))])
block(F, "a", "Fig. 2a (continued). Prenatal against postnatal donors, DP140 first exon", t2a,
      {"test": "comparison", "method": "test", "unit": "independent unit", "n_first": "prenatal donors",
       "n_second": "postnatal donors", "statistic": "Mann–Whitney U", "p_value": "two-sided p"})
# item 21 (data_requests.md): Spearman correlation of the DP140 first exon with age, per sample and per donor mean
DLT = f"{A}/2026-09-03_full_reaudit/audit/data/brainspan_isoform_donor_level_tests.csv"
dlt = pd.read_csv(DLT).set_index("isoform_proxy").loc["DP140_first_exon_RPKM"]
assert abs(dlt.age_Spearman_rho - rd.statistic) < 1e-9 and abs(dlt.age_Spearman_p / rd.pvalue - 1) < 1e-6, (dlt, rd)
assert abs(dlt.Mann_Whitney_two_sided_p / u.pvalue - 1) < 1e-6 and dlt.Mann_Whitney_U == u.statistic
s2a = pd.DataFrame([
    dict(unit="sample", description="352 neocortical samples (regions of one donor are separate samples)", n=len(ctx),
         Spearman_rho=float(rs.statistic), p_value=float(rs.pvalue)),
    dict(unit="donor mean", description="mean RPKM over the neocortical samples of each donor", n=len(don),
         Spearman_rho=float(rd.statistic), p_value=float(rd.pvalue))])
block(F, "a", "Fig. 2a (continued). Spearman correlation of DP140 first-exon RPKM with age (pcw equivalent)", s2a,
      {"unit": "independent unit of the correlation", "description": "what one observation is", "n": "number of observations",
       "Spearman_rho": "Spearman rank correlation coefficient with age in pcw equivalent", "p_value": "two-sided p (scipy spearmanr)"},
      sources=[DLT])
PANELS[F]["a"]["notes"] += " Donor-mean Spearman rho and p and the Mann–Whitney U and p equal audit/data/brainspan_isoform_donor_level_tests.csv (asserted)."
pp = p2a.set_index(["exon_set", "period"])
chk(F, "a", "neocortical samples", 352, len(ctx))
chk(F, "a", "donors", 42, int(ctx.donor_id.nunique()))
chk(F, "a", "n per period (min-max)", "36-67", f"{p2a[p2a.exon_set == 'DP140 first exon'].samples.min()}-{p2a[p2a.exon_set == 'DP140 first exon'].samples.max()}")
chk(F, "a", "DP140 period mean, early fetal", "3.6", pp.loc[("DP140 first exon", "early fetal 8-12 pcw"), "mean_RPKM"])
chk(F, "a", "DP140 period mean, adult", "0.23", pp.loc[("DP140 first exon", "adult 21-40 yr"), "mean_RPKM"])
chk(F, "a", "prenatal vs postnatal Mann–Whitney p (donors)", "4.4e-4", u.pvalue)
chk(F, "a", "prenatal / postnatal donors", "20 22", f"{int((don.pcw < 40).sum())} {int((don.pcw >= 40).sum())}")
chk(F, "a", "Spearman rho with age (samples)", "-0.65", rs.statistic)
chk(F, "a", "Spearman rho with age (samples)", "-0.650", rs.statistic, where="Results 2/1 (item 21)")
chk(F, "a", "Spearman p with age (samples)", "1.2e-43", rs.pvalue, where="Results 2/1 (item 21)")
chk(F, "a", "Spearman n (samples)", 352, len(ctx), where="Results 2/1 (item 21)")
chk(F, "a", "Spearman rho with age (donor means)", "-0.627", rd.statistic, where="Results 2/1 (item 21)")
chk(F, "a", "Spearman p with age (donor means)", "8.7e-6", rd.pvalue, where="Results 2/1 (item 21)")
chk(F, "a", "Spearman n (donor means)", 42, len(don), where="Results 2/1 (item 21)")
chk(F, "a", "upstream exons, early fetal mean", "0.03", pp.loc[("mean of the 53 exons upstream of the DP140 first exon", "early fetal 8-12 pcw"), "mean_RPKM"])
chk(F, "a", "upstream exons, adult mean", "1.0", pp.loc[("mean of the 53 exons upstream of the DP140 first exon", "adult 21-40 yr"), "mean_RPKM"])
chk(F, "a", "detected at 8-12 pcw (%)", "95", pp.loc[("DP140 first exon", "early fetal 8-12 pcw"), "percent_samples_RPKM_above_0"], where="Source Data description")
chk(F, "a", "period mean mid-fetal", "2.2", pp.loc[("DP140 first exon", "mid fetal 13-18 pcw"), "mean_RPKM"], where="Source Data description")
chk(F, "a", "period mean late fetal", "0.4", pp.loc[("DP140 first exon", "late fetal 19-37 pcw"), "mean_RPKM"], where="Source Data description")
post = p2a[(p2a.exon_set == "DP140 first exon") & p2a.period.isin(["infancy 0-1 yr", "childhood 2-11 yr", "adolescence 13-19 yr", "adult 21-40 yr"])]
chk(F, "a", "postnatal period means (min-max)", "0.08-0.23", f"{post.mean_RPKM.min():.2f}-{post.mean_RPKM.max():.2f}", where="Source Data description")

# ---- organoid (rebuilt 2026-12-08 without 28126_D84, excluded as non-telencephalic; values checked against a summary document of the reanalysis, not included)
NOD = f"{A}/2026-12-07_organoid_D84_regional"
F2N = f"{NOD}/F2_noD84"
ORG = f"{F2N}/organoid_umap_coords.csv"
FACTS = open(f"{NOD}/organoid_reanalysis_summary.md", encoding="utf-8").read()   # a summary document of the reanalysis (not included)
og = pd.read_csv(ORG)
og["DP140"] = (og.DP140_label == "DP140+").astype(int)
og["isoform_data"] = (og.days != 89).astype(int)
assert set(og.days) == {89, 137, 145} and int(og[og.days == 89].DP140.sum()) == 0
STAGE_LINE = {137: "19101", 145: "21792"}     # iPSC line of the organoid at each profiled stage (runs 19101_D137, 21792_D145)
assert og[og.days == 137]["sample"].eq("SRR23933210").all() and og[og.days == 145]["sample"].eq("SRR25656344").all()
BT = pd.read_csv(f"{F2N}/F2_DP140_by_timepoint.csv").set_index("days")
rows2b = []
for dday in [137, 145]:
    s = og[og.days == dday]; k, n = int(s.DP140.sum()), len(s); lo, hi = wilson(k, n)
    rows2b.append(dict(stage=f"D{dday}", days_after_induction=dday, iPSC_line=STAGE_LINE[dday], cells=n, DP140_positive_cells=k,
                       DP140_rate_percent=100 * k / n, Wilson_CI95_low_percent=lo, Wilson_CI95_high_percent=hi))
    assert (k, n) == (int(BT.n_DP140[dday]), int(BT.n_isoform[dday])), dday            # re-run table
d2b = pd.DataFrame(rows2b)
assert [(r.stage, r.DP140_positive_cells, r.cells) for r in d2b.itertuples()] == [("D137", 36, 4383), ("D145", 33, 6588)]   # summary document of the reanalysis
assert "D137 36/4,383（0.82%" in FACTS and "D145 33/6,588（0.50%）" in FACTS
sc_, ins = P(F, "b")
panel_meta(F, "b", "One row per profiled stage: DP140+ cells, cells, rate and 95% Wilson CI", sc_, [ORG, f"{F2N}/F2_DP140_by_timepoint.csv"],
           hard_coded=["iPSC line per stage (19101, 21792) from the run of each stage (SRR23933210, SRR25656344); the per-cell export carries the run, not the line"],
           notes="DP140+ and cells are computed from the per-cell export of the analysis without 28126_D84 (organoid_umap_coords.csv) and asserted equal to F2_DP140_by_timepoint.csv and the summary document of the reanalysis. D89 (no long-read data) is not drawn.")
block(F, "b", "Fig. 2b. DP140 detection rate per organoid stage (all clusters), 95% Wilson CI", d2b,
      {"stage": "collection stage", "days_after_induction": "days after induction", "iPSC_line": "iPSC line of the single organoid at the stage",
       "cells": "cells of the Iso-Seq-profiled organoid (denominator)", "DP140_positive_cells": "cells with a DP140 isoform call",
       "DP140_rate_percent": "bar height", "Wilson_CI95_low_percent": "lower 95% Wilson limit (error bar)",
       "Wilson_CI95_high_percent": "upper 95% Wilson limit (error bar)"})
chk(F, "b", "cells of the two profiled organoids", 10971, int(d2b.cells.sum()))
for r, v in zip(d2b.itertuples(), ["0.82", "0.50"]):
    chk(F, "b", f"{r.stage} rate (%)", v, r.DP140_rate_percent)
    chk(F, "b", f"{r.stage} DP140+/cells", {"D137": "36/4383", "D145": "33/6588"}[r.stage], f"{r.DP140_positive_cells}/{r.cells}")

types = sorted(og.celltype.unique(), key=str.lower)
KEY = {t: i for i, t in enumerate(types, start=1)}
sc_, ins = P(F, "c")
panel_meta(F, "c", "One row per cell: embedding coordinates, stage (run), Seurat cluster and cell type", sc_, ins + [ORG],
           notes="Key numbers follow the panel script (cell types sorted case-insensitively). Cells of the three runs of the analysis (21792_D89, 19101_D137, 21792_D145); 28126_D84 is excluded.")
d2c = pd.DataFrame({"cell_barcode": og.barcode, "UMAP_1": og.UMAP_1, "UMAP_2": og.UMAP_2, "stage_days": og.days,
                    "seurat_cluster": og.seurat_clusters, "cell_type": og.celltype, "key_number": og.celltype.map(KEY),
                    "cell_category": og.cell_category})
block(F, "c", "Fig. 2c. One row per organoid cell: embedding coordinates, stage, Seurat cluster, and cell type", d2c,
      {"cell_barcode": "cell barcode with run suffix", "UMAP_1": "UMAP coordinate 1", "UMAP_2": "UMAP coordinate 2",
       "stage_days": "collection stage (days after induction); each stage is one run", "seurat_cluster": f"Seurat cluster (resolution 0.7; 0-{int(og.seurat_clusters.max())})",
       "cell_type": "final cell-type annotation (color)", "key_number": "number of the cell type in the panel key (on the embedding)",
       "cell_category": "broad category in the per-cell export"})
chk(F, "c", "organoid cells", 13292, len(og), where="legend header")
chk(F, "c", "Seurat clusters", 19, int(og.seurat_clusters.nunique()))
chk(F, "c", "cell types in the key", 18, len(types))
chk(F, "c", "NewbornN_DeepPN key number", 12, KEY["NewbornN_DeepPN"])
chk(F, "c", "NewbornN_DeepPN Seurat cluster", "1", ",".join(map(str, sorted(og[og.celltype == "NewbornN_DeepPN"].seurat_clusters.unique()))))
chk(F, "c", "runs (stages)", 3, int(og.days.nunique()))
assert "NewbornN_DeepPN（12 番目）" in FACTS and "19 クラスタ、18 の細胞型" in FACTS

DOTX = f"{F2N}/organoid_marker_dotplot_direct_export.csv"   # DotPlot()$data of the analysis object (rerun_noD84_step2.R)
AVG = f"{F2N}/F2_avgexpr_per_cluster.csv"
dx = pd.read_csv(DOTX, dtype={"gene": str})
avg = pd.read_csv(AVG, index_col=0)
cl2t = og.groupby("seurat_clusters").celltype.agg(lambda s: s.value_counts().index[0])
GENES2D = ["HES1", "HES5", "FABP7", "SOX2", "HOPX", "ASPM", "MKI67", "EOMES", "NEUROD2", "NEUROD6", "CUX2", "SATB2", "POU3F2", "LHX2", "RORB",
           "FEZF2", "BCL11B", "FOXP2", "HTR2C", "GAD1", "GAD2", "DLX1", "GFAP", "AQP4", "SLC1A3", "OLIG1", "PDGFRA", "CLDN5", "TTR", "RELN",
           "FOXG1", "LHX1", "CA8", "SKOR2"]                            # the 30 cortical markers, then the four regional markers
NCL2D = int(og.seurat_clusters.nunique())
assert len(dx) == len(GENES2D) * NCL2D == 646 and set(dx.gene) == set(GENES2D) and set(dx.cluster) == set(range(NCL2D)) and not dx.duplicated(["gene", "cluster"]).any()
dx["gi"] = dx.gene.map({g: i for i, g in enumerate(GENES2D)})
dx = dx.sort_values(["gi", "cluster"]).reset_index(drop=True)
d2d = pd.DataFrame({"gene": dx.gene.astype(str), "seurat_cluster": dx.cluster, "cell_type": dx.cluster.map(cl2t),
                    "percent_expressing": dx.pct_expressed, "average_expression": dx.avg_exp, "scaled_mean_expression": dx.avg_exp_scaled})
# the DotPlot average expression equals AverageExpression() of the same object for the genes of the marker-panel table
av = np.array([avg.loc[g, str(c)] if g in avg.index else np.nan for g, c in zip(dx.gene, dx.cluster)])
D2D_DIFF = dict(source="direct export of DotPlot()$data from the analysis object without 28126_D84 (rerun_noD84_step2.R)", pairs=int(len(dx)),
                max_abs_diff_avg_exp_vs_AverageExpression=float(np.nanmax(np.abs(dx.avg_exp.values - av))),
                genes_in_AverageExpression_table=int(len(set(dx.gene) & set(avg.index))))
assert D2D_DIFF["max_abs_diff_avg_exp_vs_AverageExpression"] < 1e-9, D2D_DIFF
# NEUROD6 and BCL11B are highest in NewbornN_DeepPN (cluster 1) of the 19 clusters (a summary document of the reanalysis, not included)
for g_ in ("NEUROD6", "BCL11B"):
    assert int(dx[dx.gene == g_].set_index("cluster").avg_exp.idxmax()) == 1, g_
assert "NEUROD6 と BCL11B が 19 クラスタで最高" in FACTS
print("Fig2d direct export:", D2D_DIFF)
sc_, ins = P(F, "d")
panel_meta(F, "d", f"One row per marker and cluster ({len(GENES2D)} markers x {NCL2D} clusters): percentage expressing, average expression and scaled mean expression", sc_,
           [DOTX, AVG] + ins,
           notes=(f"Values are the direct export of Seurat DotPlot()$data from the analysis object without 28126_D84 on ncnp-linux "
                  f"(Analysis/2026-12-07_organoid_D84_regional/scripts/rerun_noD84_step2.R; F2_noD84/organoid_marker_dotplot_direct_export.csv, {len(dx)} rows). "
                  f"Rows follow the panel gene order (30 cortical markers, then FOXG1, LHX1, CA8, SKOR2) and cluster 0-{NCL2D - 1}. "
                  f"The average expression equals AverageExpression() of the same object (F2_avgexpr_per_cluster.csv) for the {D2D_DIFF['genes_in_AverageExpression_table']} genes it holds."))
block(F, "d", "Fig. 2d. One row per marker and Seurat cluster: percentage expressing (dot size) and scaled mean expression (color)", d2d,
      {"gene": "marker gene (x-axis, panel order)", "seurat_cluster": "Seurat cluster (y-axis)", "cell_type": "cell type of the cluster (majority label of its cells)",
       "percent_expressing": "percentage of the cluster's cells with expression > 0 (dot size; Seurat DotPlot pct.exp)",
       "average_expression": "mean of the non-log normalized expression in the cluster (Seurat DotPlot avg.exp); not plotted",
       "scaled_mean_expression": f"average expression scaled across the {NCL2D} clusters and clipped to -2.5 to 2.5 (color; Seurat DotPlot avg.exp.scaled)"})
chk(F, "d", "markers x clusters", "34x19", f"{d2d.gene.nunique()}x{d2d.seurat_cluster.nunique()}", where="panel")

sc_, ins = P(F, "e")
panel_meta(F, "e", "One row per cell: embedding coordinates, stage (run) and DP140 call", sc_, ins + [ORG],
           notes="Cells of the D89 run have no long-read data and cannot carry a call (isoform_data = 0).")
d2e = pd.DataFrame({"cell_barcode": og.barcode, "UMAP_1": og.UMAP_1, "UMAP_2": og.UMAP_2, "stage_days": og.days,
                    "isoform_data": og.isoform_data, "DP140_call": og.DP140})
block(F, "e", "Fig. 2e. One row per organoid cell: embedding coordinates, stage, and DP140 call", d2e,
      {"cell_barcode": "cell barcode with run suffix", "UMAP_1": "UMAP coordinate 1", "UMAP_2": "UMAP coordinate 2",
       "stage_days": "collection stage (days after induction)", "isoform_data": "1 = the cell's run has Iso-Seq data; 0 = D89 run, no long-read data",
       "DP140_call": "1 = DP140 isoform call (red); 0 = no call (gray)"})
chk(F, "e", "cells with a DP140 call", 69, int(og.DP140.sum()))
chk(F, "e", "cells with isoform data", 10971, int(og.isoform_data.sum()))

rows2f, t2f = [], []
for dday in [137, 145]:
    s = og[og.days == dday]
    a_ = s[s.celltype == "NewbornN_DeepPN"]; b_ = s[s.celltype != "NewbornN_DeepPN"]
    for grp, g in [("NewbornN_DeepPN", a_), ("all other clusters", b_)]:
        rows2f.append(dict(stage=f"D{dday}", group=grp, cells=len(g), DP140_positive_cells=int(g.DP140.sum()), DP140_rate_percent=100 * g.DP140.mean()))
    tab = [[int(a_.DP140.sum()), len(a_) - int(a_.DP140.sum())], [int(b_.DP140.sum()), len(b_) - int(b_.DP140.sum())]]
    orS, pF = stats.fisher_exact(tab)
    r_ = _odds_ratio(tab, kind="conditional"); ci = r_.confidence_interval()
    t2f.append(dict(stage=f"D{dday}", test="two-sided Fisher exact, NewbornN_DeepPN vs all other clusters", sample_odds_ratio=float(orS),
                    conditional_MLE_odds_ratio=float(r_.statistic), exact_CI95_low=float(ci.low), exact_CI95_high=float(ci.high), p_value=float(pF)))
d2f = pd.DataFrame(rows2f); tf2 = pd.DataFrame(t2f)
# the re-run's Fisher table (R fisher.test): counts, rates, conditional OR and p equal the recomputation
FT = pd.read_csv(f"{F2N}/F2_fisher_newbornN_deepPN.csv").set_index("subset")
for i, st in enumerate(["D137", "D145"]):
    g = d2f[d2f.stage == st].set_index("group")
    assert (int(g.loc["NewbornN_DeepPN", "DP140_positive_cells"]), int(g.loc["NewbornN_DeepPN", "cells"]), int(g.loc["all other clusters", "DP140_positive_cells"]), int(g.loc["all other clusters", "cells"])) == \
           (int(FT.nb_pos[st]), int(FT.nb_n[st]), int(FT.rest_pos[st]), int(FT.rest_n[st])), st
    assert abs(g.loc["NewbornN_DeepPN", "DP140_rate_percent"] - FT.pct_nb[st]) < 6e-4 and abs(g.loc["all other clusters", "DP140_rate_percent"] - FT.pct_rest[st]) < 6e-4, st
    assert abs(tf2.conditional_MLE_odds_ratio[i] - FT.OR[st]) <= 0.005 + 1e-9 and float(f"{tf2.p_value[i]:.3g}") == float(FT.p[st]), st
    assert abs(tf2.exact_CI95_low[i] - FT.CI_low[st]) <= 0.01 and abs(tf2.exact_CI95_high[i] - FT.CI_high[st]) <= 0.01, st
assert all(x in FACTS for x in ("D137 16/479（3.3%）対 20/3,904（0.51%）OR 6.71（3.22–13.73）p=2.96×10⁻⁷", "D145 15/767（2.0%）対 18/5,821（0.31%）OR 6.43（3.00–13.57）p=1.17×10⁻⁶"))
sc_, ins = P(F, "f")
panel_meta(F, "f", "One row per stage and cluster group: DP140+ cells, cells and rate; odds ratio, 95% CI and p per stage", sc_, [ORG, f"{F2N}/F2_fisher_newbornN_deepPN.csv"],
           notes="Bar heights, odds ratios, intervals and p values are computed here from the per-cell export of the analysis without 28126_D84 and asserted equal to the re-run's Fisher table (F2_fisher_newbornN_deepPN.csv, R fisher.test) and the summary document of the reanalysis. The 95% CI of the legend is the conditional exact interval (scipy odds_ratio, kind='conditional'); the odds ratio printed is the sample odds ratio (identical to one decimal with the conditional MLE).")
block(F, "f", "Fig. 2f. DP140 detection in NewbornN_DeepPN against all other clusters at each profiled stage", d2f,
      {"stage": "collection stage", "group": "cluster group (bar)", "cells": "cells in the group at the stage", "DP140_positive_cells": "cells with a DP140 call",
       "DP140_rate_percent": "bar height"})
block(F, "f", "Fig. 2f (continued). Fisher tests per stage", tf2,
      {"stage": "collection stage", "test": "test", "sample_odds_ratio": "sample odds ratio (ad/bc)", "conditional_MLE_odds_ratio": "conditional maximum-likelihood odds ratio",
       "exact_CI95_low": "lower limit of the conditional exact 95% CI", "exact_CI95_high": "upper limit of the conditional exact 95% CI", "p_value": "two-sided Fisher p"})
for st, (ka, na, kb, nb_), (r1, r2) in zip(["D137", "D145"], [(16, 479, 20, 3904), (15, 767, 18, 5821)], [("3.3", "0.51"), ("2.0", "0.31")]):
    g = d2f[d2f.stage == st].set_index("group")
    chk(F, "f", f"{st} counts", f"{ka}/{na} {kb}/{nb_}", f"{g.loc['NewbornN_DeepPN', 'DP140_positive_cells']}/{g.loc['NewbornN_DeepPN', 'cells']} {g.loc['all other clusters', 'DP140_positive_cells']}/{g.loc['all other clusters', 'cells']}")
    chk(F, "f", f"{st} NewbornN rate (%)", r1, g.loc["NewbornN_DeepPN", "DP140_rate_percent"])
    chk(F, "f", f"{st} other rate (%)", r2, g.loc["all other clusters", "DP140_rate_percent"])
T = tf2.set_index("stage")
for st, o, lo, hi, p in [("D137", "6.7", "3.2", "13.7", "3.0e-7"), ("D145", "6.4", "3.0", "13.6", "1.2e-6")]:
    chk(F, "f", f"{st} OR", o, T.loc[st, "sample_odds_ratio"]); chk(F, "f", f"{st} CI low", lo, T.loc[st, "exact_CI95_low"])
    chk(F, "f", f"{st} CI high", hi, T.loc[st, "exact_CI95_high"]); chk(F, "f", f"{st} p", p, T.loc[st, "p_value"])

# ================================================================================================
# Figure 3
# ================================================================================================
F = "Fig3"
sc_, ins = P(F, "a")
panel_meta(F, "a", "Schematic of the Dmd locus, the mdx23 and mdx52 mutations, and the isoforms lost", sc_, [], schematic=True,
           notes="Schematic drawn from promoter positions; no data.")
PB = f"{A}/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"
EFF = f"{A}/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"
STEP = f"{A}/2026-09-03_full_reaudit/K_pb_modules/genesets/PB_step17.txt"
pb = pd.read_csv(PB)
eff = pd.read_csv(EFF); cw = set(eff.loc[eff.dp140_effect.astype(str).str.startswith("DP140"), "gene"])
step17 = {l.strip() for l in open(STEP) if l.strip()}
X = -pb.log2FoldChange; praw = pb.pvalue
sig = pb.padj < 0.05
THR = float(praw[sig].max())
noadj = pb.padj.isna() & praw.notna() & (praw <= THR) & X.notna()
d3b = pd.DataFrame({"gene": pb.gene.astype(str), "baseMean": pb.baseMean, "log2FC_mdx52_vs_mdx23": X, "lfcSE": pb.lfcSE, "Wald_statistic_mdx52_vs_mdx23": -pb.stat,
                    "p_value": praw, "minus_log10_p": -np.log10(praw), "padj": pb.padj,
                    "significant_padj_below_0.05": sig.astype(int),
                    "direction_on_Dp140_loss": np.where(sig & (X < 0), "down", np.where(sig & (X > 0), "up", "")),
                    "Dp140_step_gene": (pb.gene.isin(step17) & sig).astype(int),
                    "in_136_cellwise_signature": pb.gene.isin(cw).astype(int),
                    "no_padj_below_boundary": noadj.astype(int)})
sc_, ins = P(F, "b")
panel_meta(F, "b", "One row per tested gene: DESeq2 log2 fold change, p and padj, with the gene-set flags", sc_, ins + [PB, EFF, STEP],
           notes="The log2 fold change and the Wald statistic are both given as mdx52 against mdx23 (the x-axis direction; negative = lower in mdx52): the signs of the DESeq2 log2FoldChange and stat of the mdx23-vs-mdx52 contrast were reversed. baseMean, lfcSE, p and padj do not depend on the direction. The dotted horizontal line is the largest raw p among padj < 0.05 genes.")
block(F, "b", "Fig. 3b. One row per gene: per-mouse pseudo-bulk DESeq2 in PN_L6_Htr2c, log2 fold change and Wald statistic of mdx52 against mdx23 (x-axis direction; signs of the DESeq2 mdx23-vs-mdx52 contrast reversed)", d3b,
      {"gene": "mouse gene symbol", "baseMean": "DESeq2 mean normalized count", "log2FC_mdx52_vs_mdx23": "x-axis: log2 fold change of mdx52 against mdx23 (negated DESeq2 log2FoldChange of mdx23 vs mdx52)",
       "lfcSE": "standard error of the log2 fold change", "Wald_statistic_mdx52_vs_mdx23": "Wald statistic of mdx52 against mdx23 (negated DESeq2 stat of mdx23 vs mdx52; negative = lower in mdx52, as the log2 fold change)",
       "p_value": "DESeq2 Wald p", "minus_log10_p": "y-axis", "padj": "Benjamini–Hochberg adjusted p (empty: removed by independent filtering)",
       "significant_padj_below_0.05": "1 = padj < 0.05 (colored)", "direction_on_Dp140_loss": "down (orange) or up (green) in mdx52 for significant genes",
       "Dp140_step_gene": "1 = Dp140-step gene (significant in mdx52 vs WT and in the direct contrast, not in mdx23 vs WT; diamond)",
       "in_136_cellwise_signature": "1 = in the 136-gene cell-wise signature (darker gray when not significant here)",
       "no_padj_below_boundary": "1 = no padj and raw p at or below the padj < 0.05 boundary (open circle)"})
assert ((np.sign(d3b["Wald_statistic_mdx52_vs_mdx23"]) == np.sign(d3b["log2FC_mdx52_vs_mdx23"])) | d3b["Wald_statistic_mdx52_vs_mdx23"].isna() | (d3b["log2FC_mdx52_vs_mdx23"] == 0)).all(), "S-03: Wald statistic and log2FC must share a sign"
chk(F, "b", "genes at padj<0.05", 50, int(sig.sum()))
chk(F, "b", "lower in mdx52", 31, int((sig & (X < 0)).sum()))
chk(F, "b", "higher in mdx52", 19, int((sig & (X > 0)).sum()))
chk(F, "b", "raw p at the padj<0.05 boundary", "0.0011", THR)
chk(F, "b", "open circles (no padj)", 18, int(noadj.sum()))
chk(F, "b", "Dp140-step genes (diamonds)", 17, int(d3b.Dp140_step_gene.sum()))
chk(F, "b", "cell-wise signature genes below pseudo-bulk significance", 96, int((~sig & pb.gene.isin(cw) & X.notna() & (-np.log10(praw)).notna()).sum()))

CPM = f"{A}/2026-09-03_full_reaudit/K_pb_modules/data/PB_top12_per_mouse_cpm.csv"
TOP = f"{A}/2026-09-03_full_reaudit/K_pb_modules/genesets/PB_top12_by_padj.txt"
TIERS = f"{A}/2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv"
cpm = pd.read_csv(CPM)
order12 = [g.strip() for g in open(TOP) if g.strip()]
tiers = pd.read_csv(TIERS).set_index("gene")
cpm["gi"] = cpm.gene.map({g: i for i, g in enumerate(order12)}); cpm["ci"] = cpm.Condition.map({"WT": 0, "mdx23": 1, "mdx52": 2})
cpm = cpm.sort_values(["gi", "ci", "Sample"])
d3c = pd.DataFrame({"gene": cpm.gene.astype(str), "animal": cpm.Sample, "genotype": cpm.Condition, "nuclei_PN_L6_Htr2c": cpm.n_cells, "CPM": cpm.cpm})
gm = cpm.groupby(["gene", "Condition"]).cpm.mean().unstack()
rows3c = []
for g in order12:
    m = gm.loc[g]
    pat = ("mdx23 below both" if m["mdx23"] < min(m["WT"], m["mdx52"]) else "mdx23 above both" if m["mdx23"] > max(m["WT"], m["mdx52"])
           else "WT > mdx23 > mdx52" if m["WT"] > m["mdx23"] > m["mdx52"] else "WT < mdx23 < mdx52" if m["WT"] < m["mdx23"] < m["mdx52"] else "other")
    rows3c.append(dict(gene=g, rank_by_padj=order12.index(g) + 1, padj=float(tiers.loc[g.upper(), "PB_padj"]),
                       Dp140_step_gene=int(g in step17), mean_CPM_WT=m["WT"], mean_CPM_mdx23=m["mdx23"], mean_CPM_mdx52=m["mdx52"], genotype_order=pat))
g3c = pd.DataFrame(rows3c)
sc_, ins = P(F, "c")
panel_meta(F, "c", "One row per gene and animal (12 genes): CPM and genotype; group means", sc_, ins + [CPM, TOP, TIERS, STEP],
           notes="CPM computed on ncnp-trx40 by server_scripts/pb_top12_per_mouse.R (per-animal summed counts / total UMIs x 1e6); the local CSV is read here. genotype_order is computed over all 12 genes; the text's 'mdx23 below both' (Nr4a1, Egr3, Homer1) and 'above both' (Camk2a, Ptprj, Trim2) refer to the six genes not following the Dp140-step pattern; four step genes (Galnt9, Pdzd2, Sipa1l1, Spred2) also have mdx23 marginally above WT and mdx52.")
block(F, "c", "Fig. 3c. One row per gene and animal: per-mouse pseudo-bulk CPM in PN_L6_Htr2c (points)", d3c,
      {"gene": "gene (panel)", "animal": "animal id", "genotype": "WT, mdx23 or mdx52", "nuclei_PN_L6_Htr2c": "PN_L6_Htr2c nuclei of the animal",
       "CPM": "pseudo-bulk counts per million of the animal (point)"})
block(F, "c", "Fig. 3c (continued). Group means (bars) and genotype order per gene", g3c,
      {"gene": "gene", "rank_by_padj": "rank by padj in the direct contrast", "padj": "DESeq2 padj, direct contrast", "Dp140_step_gene": "1 = Dp140-step gene",
       "mean_CPM_WT": "mean CPM, WT (bar)", "mean_CPM_mdx23": "mean CPM, mdx23 (bar)", "mean_CPM_mdx52": "mean CPM, mdx52 (bar)",
       "genotype_order": "ordering of the three group means"})
chk(F, "c", "genes in the panel", 12, len(order12))
chk(F, "c", "Dp140-step genes among the 12", "Galnt9 Maml3 Pdzd2 Sgsm1 Sipa1l1 Spred2", " ".join(sorted(g3c[g3c.Dp140_step_gene == 1].gene)))
chk(F, "c", "mdx23 below both others, among the six genes not following the Dp140-step pattern", "Egr3 Homer1 Nr4a1", " ".join(sorted(g3c[(g3c.genotype_order == "mdx23 below both") & (g3c.Dp140_step_gene == 0)].gene)), where="Source Data description")
chk(F, "c", "mdx23 above both others, among the six genes not following the Dp140-step pattern", "Camk2a Ptprj Trim2",
    " ".join(sorted(g3c[(g3c.genotype_order == "mdx23 above both") & (g3c.Dp140_step_gene == 0)].gene)), where="Source Data description",
    note="scope: the text's statement concerns the six non-step genes; in four step genes (Galnt9, Pdzd2, Sipa1l1, Spred2) the mdx23 mean is also above both, by 1-10% over WT")

MOD = f"{A}/2026-09-03_full_reaudit/K_pb_modules/data/per_animal_celltype_modules.csv"
agg = pd.read_csv(MOD)
pn = agg[agg.celltype == "PN_L6_Htr2c"].copy()
kWT = pn.loc[pn.Condition == "WT", "PB_Down31"].mean()
pn["ci"] = pn.Condition.map({"WT": 0, "mdx23": 1, "mdx52": 2}); pn = pn.sort_values(["ci", "Sample"])
d3d = pd.DataFrame({"animal": pn.Sample, "genotype": pn.Condition, "nuclei_PN_L6_Htr2c": pn.n_cells, "PB_Down31_module": pn.PB_Down31,
                    "PB_Down31_module_WT_mean_1": pn.PB_Down31 / kWT})
v = {c: pn.loc[pn.Condition == c, "PB_Down31"].values for c in ["WT", "mdx23", "mdx52"]}
rows3d = []
for c in ["WT", "mdx23", "mdx52"]:
    rows3d.append(dict(row="group mean", genotype=c, n_animals=len(v[c]), mean_WT_mean_1=v[c].mean() / kWT, SD_WT_mean_1=v[c].std(ddof=1) / kWT,
                       comparison="", test="", p_value=np.nan))
rows3d.append(dict(row="test", genotype="", n_animals=12, mean_WT_mean_1=np.nan, SD_WT_mean_1=np.nan, comparison="WT, mdx23, mdx52",
                   test="Kruskal–Wallis", p_value=float(stats.kruskal(v["WT"], v["mdx23"], v["mdx52"]).pvalue)))
for a_, b_ in [("mdx23", "mdx52"), ("WT", "mdx52"), ("WT", "mdx23")]:
    rows3d.append(dict(row="test", genotype="", n_animals=8, mean_WT_mean_1=np.nan, SD_WT_mean_1=np.nan, comparison=f"{a_} vs {b_}",
                       test="two-sided Welch t", p_value=float(stats.ttest_ind(v[a_], v[b_], equal_var=False).pvalue)))
    rows3d.append(dict(row="test", genotype="", n_animals=8, mean_WT_mean_1=np.nan, SD_WT_mean_1=np.nan, comparison=f"{a_} vs {b_}",
                       test="exact permutation (all 70 relabelings, two-sided, difference of means)", p_value=exact_perm_p(v[a_], v[b_])))
s3d = pd.DataFrame(rows3d)
sc_, ins = P(F, "d")
panel_meta(F, "d", "One row per animal: PB Down-31 module score and genotype; group means and tests", sc_, ins + [MOD],
           notes="Module = mean log-normalized expression of the 31 pseudo-bulk genes lower in mdx52, averaged over the animal's PN_L6_Htr2c nuclei (server_scripts/pb_modules.R); normalized to the WT group mean.")
block(F, "d", "Fig. 3d. One row per animal: PB Down-31 module in PN_L6_Htr2c (points)", d3d,
      {"animal": "animal id", "genotype": "genotype", "nuclei_PN_L6_Htr2c": "PN_L6_Htr2c nuclei of the animal",
       "PB_Down31_module": "animal mean of the module (mean log-normalized expression of the 31 genes)", "PB_Down31_module_WT_mean_1": "y-axis: module divided by the WT group mean"})
block(F, "d", "Fig. 3d (continued). Group means (lines) and tests", s3d,
      {"row": "group mean or test", "genotype": "genotype of the group mean", "n_animals": "animals in the group or comparison",
       "mean_WT_mean_1": "group mean, WT mean = 1", "SD_WT_mean_1": "standard deviation, WT mean = 1", "comparison": "groups compared", "test": "test",
       "p_value": "p"})
G = s3d[s3d.row == "group mean"].set_index("genotype")
for c, m_, sd_ in [("WT", "1.00", "0.05"), ("mdx23", "1.02", "0.09"), ("mdx52", "0.66", "0.11")]:
    chk(F, "d", f"{c} mean", m_, G.loc[c, "mean_WT_mean_1"]); chk(F, "d", f"{c} SD", sd_, G.loc[c, "SD_WT_mean_1"])
TT = s3d[s3d.row == "test"]
def tp(comp, test): return TT[(TT.comparison == comp) & TT.test.str.startswith(test)].p_value.iloc[0]
chk(F, "d", "Kruskal–Wallis p", "0.023", tp("WT, mdx23, mdx52", "Kruskal"))
chk(F, "d", "Welch p mdx23 vs mdx52", "0.0028", tp("mdx23 vs mdx52", "two-sided Welch"))
chk(F, "d", "exact p mdx23 vs mdx52", "0.029", tp("mdx23 vs mdx52", "exact"))
chk(F, "d", "Welch p WT vs mdx52", "0.0055", tp("WT vs mdx52", "two-sided Welch"))
chk(F, "d", "exact p WT vs mdx52", "0.029", tp("WT vs mdx52", "exact"))

ok = agg.groupby("celltype").n_cells.min()
cts = [c for c in ok.index if ok[c] >= 20 and agg[agg.celltype == c].Sample.nunique() == 12]
rows3e, pa3e = [], []
for c in cts:
    s = agg[agg.celltype == c]; m = s.groupby("Condition").PB_Down31.mean(); k = m["WT"]
    st140 = (m["mdx23"] - m["mdx52"]) / k; st427 = (m["WT"] - m["mdx23"]) / k
    lo = []
    for a_ in s.Sample.unique():
        m_ = s[s.Sample != a_].groupby("Condition").PB_Down31.mean()
        lo.append(((m_["mdx23"] - m_["mdx52"]) / m_["WT"], (m_["WT"] - m_["mdx23"]) / m_["WT"]))
    lo = np.array(lo)
    grp = "PN_L6_Htr2c" if c == "PN_L6_Htr2c" else ("other excitatory projection neuron" if c.startswith("PN") else ("interneuron" if c.startswith("IN") else "glia and endothelium"))
    rows3e.append(dict(cell_type=c, color_group=grp, nuclei_total=int(s.n_cells.sum()), min_nuclei_per_animal=int(s.n_cells.min()), WT_mean_module=k,
                       Dp140_loss_step=st140, Dp140_loss_step_LOAO_min=lo[:, 0].min(), Dp140_loss_step_LOAO_max=lo[:, 0].max(),
                       Dp427_only_step=st427, Dp427_only_step_LOAO_min=lo[:, 1].min(), Dp427_only_step_LOAO_max=lo[:, 1].max(),
                       LOAO_recomputations=len(lo)))
    for r_ in s.itertuples():
        pa3e.append(dict(cell_type=c, animal=r_.Sample, genotype=r_.Condition, nuclei=int(r_.n_cells), PB_Down31_module=r_.PB_Down31, PB_Down31_module_WT_mean_1=r_.PB_Down31 / k))
d3e = pd.DataFrame(rows3e).sort_values("Dp140_loss_step", ascending=False)
e3pa = pd.DataFrame(pa3e); e3pa["o"] = e3pa.cell_type.map({c: i for i, c in enumerate(d3e.cell_type)}); e3pa["g"] = e3pa.genotype.map({"WT": 0, "mdx23": 1, "mdx52": 2})
e3pa = e3pa.sort_values(["o", "g", "animal"]).drop(columns=["o", "g"])
exc = d3e[d3e.cell_type.str.startswith("PN")]; glia = d3e[d3e.cell_type.isin(["Astrocyte", "Microglia", "ODC", "OPC"])]
mw = stats.mannwhitneyu(exc.Dp140_loss_step, glia.Dp140_loss_step, alternative="two-sided")
t3e = pd.DataFrame([dict(comparison="Dp140-loss step, excitatory projection-neuron types vs glial types (Astrocyte, Microglia, ODC, OPC)",
                         test="two-sided Mann–Whitney U", n_first=len(exc), n_second=len(glia), statistic=float(mw.statistic), p_value=float(mw.pvalue))])
ce = pd.read_csv(f"{A}/2026-09-03_full_reaudit/K_pb_modules/celltype_step_effects.csv").set_index("celltype")
assert np.allclose(d3e.set_index("cell_type").Dp140_loss_step, ce.loc[d3e.cell_type, "PB_Down31_step140"]), "3E differs from celltype_step_effects.csv"
sc_, ins = P(F, "e")
panel_meta(F, "e", "One row per cell type (16 types): both genotype steps with leave-one-animal-out ranges; per-animal means; test", sc_,
           ins + [MOD, f"{A}/2026-09-03_full_reaudit/K_pb_modules/celltype_step_effects.csv"],
           notes="Steps and ranges recomputed with the code of analysis_pb_modules.py (panel E); steps equal celltype_step_effects.csv (asserted). LOAO = leave one animal out (12 recomputations per type). Glial test group is the one of the script (Astrocyte, Microglia, ODC, OPC); the legend's dark-gray class also contains Endothelial.")
block(F, "e", "Fig. 3e. One row per cell type: Dp140-loss and Dp427-only steps of the PB Down-31 module, with leave-one-animal-out ranges", d3e,
      {"cell_type": "mPFC cell type with ≥ 20 nuclei in every animal", "color_group": "bar color group", "nuclei_total": "nuclei over the 12 animals",
       "min_nuclei_per_animal": "smallest per-animal nucleus count", "WT_mean_module": "WT group mean of the per-animal module (normalizer)",
       "Dp140_loss_step": "filled bar: (mdx23 mean - mdx52 mean) / WT mean", "Dp140_loss_step_LOAO_min": "whisker: minimum over the leave-one-animal-out recomputations",
       "Dp140_loss_step_LOAO_max": "whisker: maximum over the leave-one-animal-out recomputations", "Dp427_only_step": "hatched bar: (WT mean - mdx23 mean) / WT mean",
       "Dp427_only_step_LOAO_min": "whisker minimum, Dp427-only step", "Dp427_only_step_LOAO_max": "whisker maximum, Dp427-only step",
       "LOAO_recomputations": "number of leave-one-animal-out recomputations"})
block(F, "e", "Fig. 3e (continued). Per-animal module means per cell type", e3pa,
      {"cell_type": "cell type", "animal": "animal id", "genotype": "genotype", "nuclei": "nuclei of the type in the animal",
       "PB_Down31_module": "animal mean of the module in the type", "PB_Down31_module_WT_mean_1": "module divided by the type's WT group mean"})
block(F, "e", "Fig. 3e (continued). Test", t3e,
      {"comparison": "what is compared", "test": "test", "n_first": "excitatory types", "n_second": "glial types", "statistic": "U", "p_value": "p"})
E = d3e.set_index("cell_type")
chk(F, "e", "cell types", 16, len(d3e), where="Source Data description")
chk(F, "e", "PN_L6_Htr2c Dp140-loss step", "0.36", E.loc["PN_L6_Htr2c", "Dp140_loss_step"])
op = E[E.color_group == "other excitatory projection neuron"].Dp140_loss_step
chk(F, "e", "other PN types (min-max)", "0.23-0.33", f"{op.min():.2f}-{op.max():.2f}")
inn = E[E.color_group == "interneuron"].Dp140_loss_step
chk(F, "e", "interneurons (min-max)", "0.20-0.25", f"{inn.min():.2f}-{inn.max():.2f}")
ge = E[E.color_group == "glia and endothelium"].Dp140_loss_step
chk(F, "e", "glia and endothelium (min-max)", "0.09-0.19", f"{ge.min():.2f}-{ge.max():.2f}")
chk(F, "e", "excitatory vs glia Mann–Whitney p", "0.010", mw.pvalue)
chk(F, "e", "Dp427-only step minimum (endothelial)", "-0.22", E.loc["Endothelial", "Dp427_only_step"])
chk(F, "e", "Dp427-only step maximum", "0.11", E.Dp427_only_step.max())
chk(F, "e", "Dp427-only step OPC", "0.11", E.loc["OPC", "Dp427_only_step"])
chk(F, "e", "Dp427-only step IN_Lamp5", "0.11", E.loc["IN_Lamp5", "Dp427_only_step"])
chk(F, "e", "LOAO recomputations", 12, int(E.LOAO_recomputations.max()))
for ct_, v_ in [("Astrocyte", "0.19"), ("ODC", "0.13"), ("Microglia", "0.11"), ("PN_L6_CT", "0.29"), ("PN_L23_IT", "0.29"), ("PN_L6_IT", "0.23")]:
    chk(F, "e", f"Dp140-loss step {ct_}", v_, E.loc[ct_, "Dp140_loss_step"], where="Source Data description / R2-23")
for ct_, a_, b_ in [("OPC", "0.105", "0.117"), ("Microglia", "0.081", "0.106"), ("IN_Lamp5", "0.108", "0.195")]:
    chk(F, "e", f"Dp427-only vs Dp140-loss step {ct_}", f"{a_} {b_}", f"{E.loc[ct_, 'Dp427_only_step']:.3f} {E.loc[ct_, 'Dp140_loss_step']:.3f}", where="Source Data description / R2-23")
chk(F, "e", "PN_L4_IT Dp427-only step", "0.053", E.loc["PN_L4_IT", "Dp427_only_step"], where="Source Data description")
neur = E[E.color_group != "glia and endothelium"]
ratio = (neur.Dp427_only_step / neur.Dp140_loss_step)
chk(F, "e", "IN_Lamp5 Dp427-only / Dp140-loss (%)", "55", 100 * ratio["IN_Lamp5"], where="Source Data description")
chk(F, "e", "other neuronal types, max Dp427-only / Dp140-loss (%)", "23", 100 * ratio.drop("IN_Lamp5").max(), where="Source Data description")

# ================================================================================================
# Figure 4 (PN_L6_Htr2c sub-clusters)
# ================================================================================================
F = "Fig4"
EX = f"{A}/2026-09-03_full_reaudit/K_pb_modules/data/PN_L6_Htr2c_extra_genes.csv"
PM = f"{A}/2026-09-03_full_reaudit/K_pb_modules/data/PN_L6_Htr2c_subclusters_markers_modules.csv"
REFC = f"{A}/2026-09-15_pt_ct_markers/results/marker_detection_by_celltype.csv"
ex = pd.read_csv(EX); pm = pd.read_csv(PM); ref = pd.read_csv(REFC).set_index("cell_type")
SUBS = sorted(ex.subcluster.unique())
GEN4 = [("Htr2c", "Htr2c"), ("Tshz2", "NP"), ("Cpne7", "NP"), ("Etv1", "NP"), ("Rorb", "IT"), ("Satb2", "IT"), ("Fezf2", "ET/PT"), ("Bcl11b", "ET/PT"),
        ("Crym", "ET/PT"), ("Syt6", "CT"), ("Foxp2", "CT")]
rows4a = []
for s in SUBS:
    e = ex[ex.subcluster == s]
    for g, c in GEN4:
        rows4a.append(dict(row=f"sc{s}", nuclei=len(e), marker=g, marker_class=c, nuclei_with_count=int((e[g] > 0).sum()), percent_with_count=100 * (e[g] > 0).mean()))
for g, c in GEN4:
    rows4a.append(dict(row="PN_L6_CT (whole dataset)", nuclei=int(ref.loc["PN_L6_CT", "n_cells"]), marker=g, marker_class=c,
                       nuclei_with_count=int(round(ref.loc["PN_L6_CT", g] * ref.loc["PN_L6_CT", "n_cells"])), percent_with_count=100 * ref.loc["PN_L6_CT", g]))
d4a = pd.DataFrame(rows4a)
sc_, ins = P(F, "a")
panel_meta(F, "a", "One row per marker and sub-cluster, and per marker in PN_L6_CT: percentage of nuclei with at least one count", sc_, ins + [EX, REFC],
           notes="PN_L6_CT row from marker_detection_by_celltype.csv (fractions); its nucleus counts are fraction x n_cells.")
block(F, "a", "Fig. 4a. Percentage of nuclei with at least one count of each marker, per PN_L6_Htr2c sub-cluster and in PN_L6_CT", d4a,
      {"row": "sub-cluster of PN_L6_Htr2c, or the PN_L6_CT reference row", "nuclei": "nuclei in the row (n in the row label)", "marker": "marker gene (column)",
       "marker_class": "reference subclass the marker stands for", "nuclei_with_count": "nuclei with at least one count", "percent_with_count": "cell value, 100 x fraction"})
A4 = d4a.set_index(["row", "marker"]).percent_with_count
chk(F, "header", "PN_L6_Htr2c neurons", 3482, len(ex))
for s, n_ in zip(SUBS, [1837, 1136, 349, 160]):
    chk(F, "header", f"sc{s} nuclei", n_, int((ex.subcluster == s).sum()))
for s, v_ in zip([1, 2, 3, 0], ["79", "84", "98", "3"]):
    chk(F, "a", f"Tshz2 sc{s} (%)", v_, A4[(f"sc{s}", "Tshz2")])
for s, v_ in zip([1, 2, 3, 0], ["37", "58", "52", "8"]):
    chk(F, "a", f"Htr2c sc{s} (%)", v_, A4[(f"sc{s}", "Htr2c")])
chk(F, "a", "Rorb sc0 (%)", "67", A4[("sc0", "Rorb")])
ptct = d4a[d4a.row.str.startswith("sc") & d4a.marker_class.isin(["ET/PT", "CT"])].percent_with_count.max()
chk(F, "a", "PT/ET and CT markers, maximum over sub-clusters (%)", "6", ptct, note="legend: <=6%")
chk(F, "a", "PN_L6_CT nuclei", 8727, int(ref.loc["PN_L6_CT", "n_cells"]))
for g, v_ in [("Syt6", "24.2"), ("Foxp2", "57.1"), ("Bcl11b", "22"), ("Fezf2", "5"), ("Crym", "5")]:
    chk(F, "a", f"PN_L6_CT {g} (%)", v_, A4[("PN_L6_CT (whole dataset)", g)])

mean4 = pm.groupby(["subcluster", "Condition"]).PB_Down31.mean().unstack(); norm4 = mean4.div(mean4["WT"], axis=0)
cnt4 = pm.groupby(["subcluster", "Condition"]).size().unstack()
pa4 = pm.groupby(["subcluster", "Condition", "Sample"]).agg(module=("PB_Down31", "mean"), nuclei=("PB_Down31", "size")).reset_index()
pa4["module_WT_mean_1"] = pa4.module / pa4.subcluster.map(mean4["WT"])
rows4b = []
for s in SUBS:
    for c in ["WT", "mdx23", "mdx52"]:
        rows4b.append(dict(subcluster=f"sc{s}", genotype=c, nuclei=int(cnt4.loc[s, c]), nucleus_level_mean_module=mean4.loc[s, c], bar_WT_mean_1=norm4.loc[s, c]))
d4b = pd.DataFrame(rows4b)
pa4["g"] = pa4.Condition.map({"WT": 0, "mdx23": 1, "mdx52": 2}); pa4 = pa4.sort_values(["subcluster", "g", "Sample"])
d4b2 = pd.DataFrame({"subcluster": "sc" + pa4.subcluster.astype(str), "animal": pa4.Sample, "genotype": pa4.Condition, "nuclei": pa4.nuclei,
                     "animal_mean_module": pa4.module, "point_WT_mean_1": pa4.module_WT_mean_1})
sc_, ins = P(F, "b")
panel_meta(F, "b", "Nucleus-level means per genotype and sub-cluster (bars); one row per animal and sub-cluster (points)", sc_, ins + [PM])
block(F, "b", "Fig. 4b. PB Down-31 module by genotype in each sub-cluster: nucleus-level means (bars)", d4b,
      {"subcluster": "sub-cluster", "genotype": "genotype", "nuclei": "nuclei of the genotype in the sub-cluster",
       "nucleus_level_mean_module": "mean module over the nuclei", "bar_WT_mean_1": "bar height: mean divided by the sub-cluster's WT nucleus-level mean"})
block(F, "b", "Fig. 4b (continued). One row per contributing animal and sub-cluster (points)", d4b2,
      {"subcluster": "sub-cluster", "animal": "animal id", "genotype": "genotype", "nuclei": "nuclei of the animal in the sub-cluster",
       "animal_mean_module": "animal mean of the module over its nuclei in the sub-cluster", "point_WT_mean_1": "point: animal mean divided by the sub-cluster's WT nucleus-level mean"})

eqraw = pa4.groupby(["subcluster", "Condition"]).module.mean().unstack(); eqn = eqraw.div(eqraw["WT"], axis=0)
rows4c = []
for s in SUBS:
    q0 = pa4[pa4.subcluster == s]; r_ = []
    for a_ in q0.Sample.unique():
        e_ = q0[q0.Sample != a_].groupby("Condition").module.mean()
        if len(e_) < 3: continue
        r_.append(((e_["WT"] - e_["mdx23"]) / e_["WT"], (e_["mdx23"] - e_["mdx52"]) / e_["WT"]))
    r_ = np.array(r_)
    n_an = {c: int((q0.Condition == c).sum()) for c in ["WT", "mdx23", "mdx52"]}
    for k_, (stepname, pooled, eq) in enumerate([("Dp427-only step (WT - mdx23)", norm4.loc[s, "WT"] - norm4.loc[s, "mdx23"], eqn.loc[s, "WT"] - eqn.loc[s, "mdx23"]),
                                                 ("Dp140-loss step (mdx23 - mdx52)", norm4.loc[s, "mdx23"] - norm4.loc[s, "mdx52"], eqn.loc[s, "mdx23"] - eqn.loc[s, "mdx52"])]):
        rows4c.append(dict(subcluster=f"sc{s}", step=stepname, pooled_nuclei_step=pooled, equal_animal_weight_step=eq,
                           equal_weight_LOAO_min=r_[:, k_].min(), equal_weight_LOAO_max=r_[:, k_].max(), LOAO_recomputations=len(r_),
                           animals_WT=n_an["WT"], animals_mdx23=n_an["mdx23"], animals_mdx52=n_an["mdx52"]))
d4c = pd.DataFrame(rows4c)
animals = sorted(pm.Sample.unique(), key=lambda a_: ({"WT": 0, "mdx23": 1, "mdx52": 2}[a_.split("_")[0]], a_))
npa = pm.groupby(["subcluster", "Sample"]).size().unstack(fill_value=0).reindex(columns=animals, fill_value=0)
rows4c2 = []
for s in SUBS:
    for a_ in animals:
        rows4c2.append(dict(subcluster=f"sc{s}", animal=a_, genotype=a_.split("_")[0], nuclei=int(npa.loc[s, a_])))
d4c2 = pd.DataFrame(rows4c2)
sc_, ins = P(F, "c")
panel_meta(F, "c", "One row per sub-cluster and genotype step: pooled and equal-weight steps with leave-one-animal-out ranges; nuclei per animal and sub-cluster",
           sc_, ins + [PM],
           notes="Recomputed with the code of _F7_subcluster_PB.py (panel C); the script asserts the equal-weight Dp140-loss steps 0.38, 0.27, 0.45, 0.28. An animal is not dropped when it is the only one of its genotype in the sub-cluster (sc3 has 4 recomputations).")
block(F, "c", "Fig. 4c. Genotype steps per sub-cluster: pooled nuclei (bars) and animals weighted equally (diamonds) with leave-one-animal-out ranges", d4c,
      {"subcluster": "sub-cluster", "step": "genotype step", "pooled_nuclei_step": "bar: step on the nucleus-level means, WT = 1",
       "equal_animal_weight_step": "diamond: step on the means of animal means, WT = 1", "equal_weight_LOAO_min": "whisker minimum over leave-one-animal-out recomputations",
       "equal_weight_LOAO_max": "whisker maximum over leave-one-animal-out recomputations", "LOAO_recomputations": "number of recomputations",
       "animals_WT": "WT animals with at least one nucleus in the sub-cluster", "animals_mdx23": "mdx23 animals with at least one nucleus",
       "animals_mdx52": "mdx52 animals with at least one nucleus"})
block(F, "c", "Fig. 4c (continued). Nuclei per animal and sub-cluster", d4c2,
      {"subcluster": "sub-cluster", "animal": "animal id", "genotype": "genotype", "nuclei": "nuclei of the animal in the sub-cluster"})
C4 = d4c.set_index(["subcluster", "step"])
for s, v427, v140, e140, e427 in zip(SUBS, ["-0.01", "0.02", "0.17", "0.08"], ["0.38", "0.26", "0.09", "0.19"], ["0.38", "0.27", "0.45", "0.28"], ["0.01", "0.02", "-0.09", "-0.01"]):
    k4 = f"sc{s}"
    chk(F, "c", f"{k4} Dp427-only step (pooled)", v427, C4.loc[(k4, "Dp427-only step (WT - mdx23)"), "pooled_nuclei_step"])
    chk(F, "c", f"{k4} Dp140-loss step (pooled)", v140, C4.loc[(k4, "Dp140-loss step (mdx23 - mdx52)"), "pooled_nuclei_step"])
    chk(F, "c", f"{k4} Dp140-loss step (equal weight)", e140, C4.loc[(k4, "Dp140-loss step (mdx23 - mdx52)"), "equal_animal_weight_step"])
    chk(F, "c", f"{k4} Dp427-only step (equal weight)", e427, C4.loc[(k4, "Dp427-only step (WT - mdx23)"), "equal_animal_weight_step"])
chk(F, "c", "LOAO recomputations sc0-sc3", "12 12 12 4", " ".join(str(int(C4.loc[(f"sc{s}", "Dp140-loss step (mdx23 - mdx52)"), "LOAO_recomputations"])) for s in SUBS))
chk(F, "c", "contributing animals per genotype (WT mdx23 mdx52), sc0 | sc1 | sc2 | sc3", "4 4 4 | 4 4 4 | 4 4 4 | 2 2 1",
    " | ".join(" ".join(str(int(C4.loc[(f"sc{s}", "Dp140-loss step (mdx23 - mdx52)"), c])) for c in ["animals_WT", "animals_mdx23", "animals_mdx52"]) for s in SUBS))
for s, lst in [(2, "98 1 111 3 | 1 1 8 61 | 61 1 1 2"), (3, "62 0 25 0 | 0 0 2 22 | 49 0 0 0")]:
    q = d4c2[d4c2.subcluster == f"sc{s}"]
    got = " | ".join(" ".join(str(x) for x in q[q.genotype == c].nuclei) for c in ["WT", "mdx23", "mdx52"])
    chk(F, "c", f"nuclei per animal sc{s}", lst, got, where="Source Data description")

# ================================================================================================
# Figure 5
# ================================================================================================
F = "Fig5"
CT = f"{A}/2026-09-24_mgi_strict_orthology/results/class_tests_A_matched_draws20000.tsv"
ct5 = pd.read_csv(CT, sep="\t"); ct5 = ct5[ct5["mode"] == "strict_keepU"].copy()
SETLAB = {"SFARI": "SFARI Score 1+2", "SynGO": "SynGO", "SynGO_post_only": "SynGO postsynaptic-only", "GENCC": "GenCC neurodevelopmental disorder"}
CONLAB = {"mdx23_vs_WT (DP427 loss)": "mdx23 vs WT (Dp427 loss)", "mdx52_vs_WT (DP427+DP140 loss)": "mdx52 vs WT (Dp427 + Dp140 loss)",
          "mdx23_vs_mdx52 (DP140 step)": "mdx23 vs mdx52 (Dp140-loss step)"}
ct5["ci"] = ct5.contrast.map({k: i for i, k in enumerate(CONLAB)}); ct5["si"] = ct5.set.map({k: i for i, k in enumerate(SETLAB)})
ct5 = ct5.sort_values(["ci", "si"])
d5a = pd.DataFrame({"contrast": ct5.contrast.map(CONLAB), "gene_class": ct5.set.map(SETLAB), "universe_expressed_genes": ct5.universe,
                    "class_genes_expressed": ct5.n_in, "mean_Wald_statistic_in_class": ct5.mean_stat_in, "mean_Wald_statistic_rest": ct5.mean_stat_out,
                    "unmatched_shift": ct5.mean_stat_in - ct5.mean_stat_out, "matched_shift": ct5.matched_shift,
                    "matched_one_sided_empirical_p": ct5.matched_p, "rank_sum_p": ct5.ranksum_p})
sc_, ins = P(F, "a")
panel_meta(F, "a", "One row per class and ranking: matched and unmatched shift, and p", sc_, ins + [CT],
           notes="Main analysis mode strict_keepU (MGI strict one-to-one orthology, universe 7,687), 20 baseMean bins, 20,000 draws, seed 5.")
block(F, "a", "Fig. 5a. Class-level shift of curated gene classes on the per-animal pseudo-bulk rankings of the three contrasts", d5a,
      {"contrast": "genotype contrast (ranking)", "gene_class": "curated class", "universe_expressed_genes": "expressed genes in the ranking",
       "class_genes_expressed": "expressed genes of the class", "mean_Wald_statistic_in_class": "mean DESeq2 Wald statistic of the class (positive = lower in the genotype lacking more isoforms)",
       "mean_Wald_statistic_rest": "mean Wald statistic of the other expressed genes", "unmatched_shift": "right panel: class mean minus rest",
       "matched_shift": "left panel bar: class mean minus the mean of expression-matched random genes", "matched_one_sided_empirical_p": "label: one-sided empirical p (20,000 draws)",
       "rank_sum_p": "Wilcoxon rank-sum p of class against rest (not drawn)"})
A5 = d5a.set_index(["contrast", "gene_class"])
DS = "mdx23 vs mdx52 (Dp140-loss step)"
for cl, n_ in [("SFARI Score 1+2", 664), ("SynGO", 1261), ("SynGO postsynaptic-only", 476), ("GenCC neurodevelopmental disorder", 964)]:
    chk(F, "a", f"{cl} expressed genes", n_, int(A5.loc[(DS, cl), "class_genes_expressed"]))
for cl, sh, p in [("SynGO postsynaptic-only", "0.16", "4.5e-4"), ("SynGO", "0.07", "0.0018"), ("SFARI Score 1+2", "0.08", "0.016"), ("GenCC neurodevelopmental disorder", "-0.003", "0.47")]:
    chk(F, "a", f"{cl} matched shift, Dp140-loss step", sh, A5.loc[(DS, cl), "matched_shift"])
    chk(F, "a", f"{cl} matched p, Dp140-loss step", p, A5.loc[(DS, cl), "matched_one_sided_empirical_p"])
d427 = A5.loc["mdx23 vs WT (Dp427 loss)"]
ps = d427.loc[["SFARI Score 1+2", "SynGO", "SynGO postsynaptic-only"], "matched_one_sided_empirical_p"]
chk(F, "a", "Dp427 loss p range (SFARI, SynGO, post-only)", "0.10-0.26", f"{ps.min():.2f}-{ps.max():.2f}")
chk(F, "a", "Dp427 loss p GenCC", "0.34", d427.loc["GenCC neurodevelopmental disorder", "matched_one_sided_empirical_p"])

RI = f"{A}/2026-04-27_results_inventory"
SF_F = f"{RI}/public_gene_lists/SFARI/sfari_gene_20260428.csv"; SY_F = f"{RI}/public_gene_lists/SynGO_extracted/genes.xlsx"
GC_F = f"{RI}/public_gene_lists/GENCC/gencc_submissions_20260428.csv"; G2_F = f"{RI}/public_gene_lists/DDG2P/G2P_all_2026-04-28.csv"
up = lambda s: {str(x).strip().upper() for x in s.dropna() if str(x).strip()}
sf = pd.read_csv(SF_F); SFARI = up(sf.loc[sf["gene-score"].isin([1, 2]), "gene-symbol"])
SYNGO = up(pd.read_excel(SY_F)["hgnc_symbol"])
gc = pd.read_csv(GC_F, low_memory=False)
GENCC = up(gc.loc[gc["disease_title"].str.contains("neurodevelopmental|intellectual|autism|developmental delay|epilep", case=False, na=False), "gene_symbol"])
G2P = up(pd.read_csv(G2_F, low_memory=False)["gene symbol"])
pbu = pb.drop_duplicates("gene"); s2g = {g.upper(): g for g in pbu.gene}
tr = pd.read_csv(TIERS)
rows5b = []
for r_ in tr.itertuples():
    G_ = r_.gene
    mem = [n for n, S in [("SFARI", SFARI), ("SynGO", SYNGO), ("GenCC", GENCC), ("G2P", G2P)] if G_ in S]
    rows5b.append(dict(gene=s2g[G_], direction_on_Dp140_loss="lower in mdx52" if r_.PB_log2FC_mdx23_vs_mdx52 > 0 else "higher in mdx52",
                       log2FC_mdx23_vs_mdx52=r_.PB_log2FC_mdx23_vs_mdx52, padj=r_.PB_padj, SFARI_score_1_2=int("SFARI" in mem), SynGO=int("SynGO" in mem),
                       GenCC_NDD=int("GenCC" in mem), G2P=int("G2P" in mem), resources=len(mem), combination=" + ".join(mem)))
d5b = pd.DataFrame(rows5b).sort_values(["resources", "combination", "gene"], ascending=[False, True, True])
combo = d5b[d5b.resources > 0].groupby("combination").agg(genes=("gene", "size"), lower_in_mdx52=("direction_on_Dp140_loss", lambda s: int((s == "lower in mdx52").sum())),
                                                           resources=("resources", "first")).reset_index()
combo["higher_in_mdx52"] = combo.genes - combo.lower_in_mdx52
combo = combo.sort_values(["resources", "genes"], ascending=[False, False])[["combination", "resources", "genes", "lower_in_mdx52", "higher_in_mdx52"]]
sc_, ins = P(F, "b")
panel_meta(F, "b", "One row per gene (50 genes): membership in each resource and direction; one row per combination", sc_, ins + [TIERS, PB, SF_F, SY_F, GC_F, G2_F],
           notes="Membership recomputed from the resource files exactly as _F4B_membership_PB50.py (uppercase symbols; GenCC disease titles matching neurodevelopmental|intellectual|autism|developmental delay|epilep).")
block(F, "b", "Fig. 5b. One row per pseudo-bulk gene (50): membership in SFARI Score 1+2, SynGO, GenCC and G2P, and direction", d5b,
      {"gene": "mouse gene symbol", "direction_on_Dp140_loss": "lower (orange) or higher (green) in mdx52", "log2FC_mdx23_vs_mdx52": "DESeq2 log2 fold change, mdx23 vs mdx52 (positive = lower in mdx52)",
       "padj": "DESeq2 padj, direct contrast", "SFARI_score_1_2": "1 = SFARI gene score 1 or 2", "SynGO": "1 = SynGO gene", "GenCC_NDD": "1 = GenCC neurodevelopmental-disorder gene",
       "G2P": "1 = Gene2Phenotype gene", "resources": "number of resources holding the gene", "combination": "resource combination (column of the panel)"})
block(F, "b", "Fig. 5b (continued). One row per resource combination (bars)", combo,
      {"combination": "resource combination (filled dots)", "resources": "number of resources", "genes": "bar height", "lower_in_mdx52": "orange part of the bar",
       "higher_in_mdx52": "green part of the bar"})
chk(F, "b", "SynGO within the 50", 16, int(d5b.SynGO.sum())); chk(F, "b", "G2P within the 50", 11, int(d5b.G2P.sum()))
chk(F, "b", "SFARI within the 50", 8, int(d5b.SFARI_score_1_2.sum())); chk(F, "b", "GenCC within the 50", 7, int(d5b.GenCC_NDD.sum()))
chk(F, "b", "genes in at least one resource", 24, int((d5b.resources > 0).sum()))
chk(F, "b", "gene in all four", "Camk2a", " ".join(d5b[d5b.resources == 4].gene))
chk(F, "b", "lower / higher in mdx52", "31 19", f"{int((d5b.direction_on_Dp140_loss == 'lower in mdx52').sum())} {int((d5b.direction_on_Dp140_loss == 'higher in mdx52').sum())}")

SJ = f"{A}/2026-09-03_full_reaudit/K_pb_modules/string_pb50_network.json"; SP = f"{A}/2026-09-03_full_reaudit/K_pb_modules/string_pb50.json"
net = json.load(open(SJ)); ppi = json.load(open(SP))["PB50"]
import networkx as nx
Gn = nx.Graph()
erow = []
for e_ in net:
    if float(e_["score"]) >= 0.4:
        Gn.add_edge(e_["preferredName_A"], e_["preferredName_B"])
        erow.append(dict(gene_A=e_["preferredName_A"], gene_B=e_["preferredName_B"], STRING_combined_score=float(e_["score"]),
                         experimental_score=float(e_["escore"]), database_score=float(e_["dscore"]), textmining_score=float(e_["tscore"]),
                         coexpression_score=float(e_["ascore"])))
d5c = pd.DataFrame(erow).sort_values(["STRING_combined_score", "gene_A"], ascending=[False, True])
comps = sorted(nx.connected_components(Gn), key=len, reverse=True)
dirmap = {r_["gene"]: r_["direction_on_Dp140_loss"] for r_ in rows5b}
nrow = []
for ci_, cset in enumerate(comps, start=1):
    for g in sorted(cset):
        nrow.append(dict(gene=g, component=ci_, component_size=len(cset), degree=int(Gn.degree(g)), direction_on_Dp140_loss=dirmap.get(g, "")))
n5c = pd.DataFrame(nrow)
p5c = pd.DataFrame([dict(query_genes=int(ppi["n"]), edges_observed=int(ppi["edges"]), edges_expected=ppi["expected"], PPI_enrichment_p=float(ppi["p"]),
                         genes_with_an_edge=Gn.number_of_nodes(), components=len(comps), largest_component_genes=len(comps[0]),
                         genes_without_an_edge=int(ppi["n"]) - Gn.number_of_nodes())])
sc_, ins = P(F, "c")
panel_meta(F, "c", "One row per edge (two genes, STRING combined score); nodes with degree and component; PPI enrichment", sc_, ins + [SJ, SP, TIERS],
           notes="Frozen STRING v12 query of 2026-09-03 (mouse, combined score ≥ 0.4); edges from string_pb50_network.json, enrichment from string_pb50.json.")
block(F, "c", "Fig. 5c. One row per STRING edge among the 50 pseudo-bulk genes (combined score ≥ 0.4)", d5c,
      {"gene_A": "first gene", "gene_B": "second gene", "STRING_combined_score": "STRING combined score", "experimental_score": "STRING experiments channel",
       "database_score": "STRING databases channel", "textmining_score": "STRING text-mining channel", "coexpression_score": "STRING co-expression channel"})
block(F, "c", "Fig. 5c (continued). One row per drawn node", n5c,
      {"gene": "gene (node)", "component": "connected component, by size", "component_size": "genes in the component", "degree": "node degree (node size)",
       "direction_on_Dp140_loss": "node color"})
block(F, "c", "Fig. 5c (continued). STRING PPI enrichment", p5c,
      {"query_genes": "genes queried", "edges_observed": "edges at combined score ≥ 0.4", "edges_expected": "expected edges on STRING's proteome background",
       "PPI_enrichment_p": "STRING PPI enrichment p", "genes_with_an_edge": "genes drawn", "components": "connected components", "largest_component_genes": "genes in the largest component",
       "genes_without_an_edge": "genes not drawn"})
chk(F, "c", "edges", 13, len(d5c)); chk(F, "c", "expected edges", "4", float(ppi["expected"]))
chk(F, "c", "PPI enrichment p", "1.5e-4", float(ppi["p"]))
chk(F, "c", "genes linked", 14, Gn.number_of_nodes()); chk(F, "c", "components", 3, len(comps)); chk(F, "c", "largest component genes", 9, len(comps[0]))
chk(F, "c", "largest component members", "Adam23 Adcy9 Cacng2 Camk2a Dcx Homer1 Pde10a Pde8b Prkce", " ".join(sorted(comps[0])))
chk(F, "c", "genes without an edge", 36, int(ppi["n"]) - Gn.number_of_nodes())

# ================================================================================================
# Figure 6 (CellChat)
# ================================================================================================
F = "Fig6"
CC = f"{A}/2026-04-27_results_inventory/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.CSV".replace(".CSV", ".csv")
CC2 = f"{A}/2026-04-27_results_inventory/F5_CellChat/PN_receiver_delta_tables.csv"
cc = pd.read_csv(CC); assert cc.equals(pd.read_csv(CC2)), "the two receiver delta tables differ"
L15T = f"{NC}/lookup/L15_cellchat_pathway_table.tsv"
jt = cc.dropna(subset=["delta52", "delta23"]).copy()
jt["spec"] = jt.delta52.abs() - jt.delta23.abs()
top15 = jt.sort_values("spec", ascending=False).head(15)
jt["top15_rank"] = np.nan
jt.loc[top15.index, "top15_rank"] = np.arange(1, 16)
PATH6 = ["CADM", "GABA-B", "Glutamate", "CNTN", "ADGRL", "EPHA", "NCAM", "GABA-A"]
d6a = pd.DataFrame({"ligand": jt.ligand, "receptor": jt.receptor, "source_cell_type": jt.source, "receiver_cell_type": jt.target, "pathway": jt.pathway_name,
                    "pathway_color_group": np.where(jt.pathway_name.isin(PATH6), jt.pathway_name, np.where(jt.pathway_name == "NRXN", "NRXN (star)", "other")),
                    "prob_WT": jt.x23_WT, "prob_mdx23": jt.x23_mdx23, "delta_mdx23_vs_WT": jt.delta23, "prob_mdx52": jt.x52_mdx52,
                    "delta_mdx52_vs_WT": jt.delta52, "Dp140_specificity": jt.spec, "top15_rank": jt.top15_rank})
assert (jt.x23_WT.fillna(-1) == jt.x52_WT.fillna(-1)).all()
sc_, ins = P(F, "a")
panel_meta(F, "a", "One row per interaction (379): ligand, receptor, source, pathway and delta communication probability in both contrasts; Flrt2 → Adgrl subset; text subsets",
           sc_, ins + [CC, CC2],
           notes="The receiver table (800 rows, receiver PN_L6_Htr2c) is identical in the two copies (asserted). The 379 points are the rows scored in both contrasts. The six Flrt2 → Adgrl interactions are among the 379 (pathway ADGRL) and are given in a separate block (L15, V2-S7).")
block(F, "a", "Fig. 6a. One row per interaction onto PN_L6_Htr2c scored in both contrasts (left: scatter; right: top 15 by Dp140-specificity)", d6a,
      {"ligand": "ligand", "receptor": "receptor", "source_cell_type": "sending cell type", "receiver_cell_type": "receiving cell type",
       "pathway": "CellChatDB pathway", "pathway_color_group": "color and shape in the scatter (eight pathways, NRXN starred, other gray)",
       "prob_WT": "CellChat communication probability, WT", "prob_mdx23": "communication probability, mdx23", "delta_mdx23_vs_WT": "x-axis: mdx23 minus WT",
       "prob_mdx52": "communication probability, mdx52", "delta_mdx52_vs_WT": "y-axis: mdx52 minus WT",
       "Dp140_specificity": "|delta mdx52| - |delta mdx23|", "top15_rank": "rank among the 15 interactions of the right panel (empty if not drawn there)"})
fl = jt[(jt.ligand == "Flrt2") & jt.receptor.str.startswith("Adgrl")]
d6fl = pd.DataFrame({"ligand": fl.ligand, "receptor": fl.receptor, "source_cell_type": fl.source, "pathway": fl.pathway_name,
                     "delta_mdx23_vs_WT": fl.delta23, "delta_mdx52_vs_WT": fl.delta52})
block(F, "a", "Fig. 6a (continued). The six Flrt2 → Adgrl interactions among the 379", d6fl,
      {"ligand": "ligand", "receptor": "receptor", "source_cell_type": "sending cell type", "pathway": "CellChatDB pathway",
       "delta_mdx23_vs_WT": "mdx23 minus WT", "delta_mdx52_vs_WT": "mdx52 minus WT"})
d6fs = pd.DataFrame([dict(interactions=len(fl), mean_delta_mdx52_vs_WT=fl.delta52.mean(), mean_delta_mdx23_vs_WT=fl.delta23.mean(),
                          difference_mdx52_minus_mdx23=fl.delta52.mean() - fl.delta23.mean())])
_um = lambda x: f"{x:.4f}".replace("-", "\u2212")          # X-09: minus sign U+2212 in the title
block(F, "a", f"Fig. 6a (continued). Flrt2 → Adgrl (pathway ADGRL): mean delta over the six interactions (mdx52 {_um(fl.delta52.mean())}, mdx23 {_um(fl.delta23.mean())}, difference {_um(fl.delta52.mean() - fl.delta23.mean())})", d6fs,
      {"interactions": "Flrt2 → Adgrl interactions scored in both contrasts", "mean_delta_mdx52_vs_WT": "mean delta, mdx52", "mean_delta_mdx23_vs_WT": "mean delta, mdx23",
       "difference_mdx52_minus_mdx23": "mean delta mdx52 minus mean delta mdx23"})
subsets = [("NRXN pathway", cc.pathway_name == "NRXN"), ("PTPR pathway (Lrrtm4-Ptprs, Lrfn5-Ptprs)", cc.pathway_name == "PTPR"),
           ("Nrxn1/2 → Clstn2", cc.ligand.isin(["Nrxn1", "Nrxn2"]) & (cc.receptor == "Clstn2"))]
srow = []
for nm, m in subsets:
    s = cc[m]; j = s.dropna(subset=["delta52", "delta23"])
    srow.append(dict(subset=nm, rows_in_receiver_table=len(s), scored_mdx23=int(s.delta23.notna().sum()), scored_mdx52=int(s.delta52.notna().sum()),
                     scored_in_both=len(j), mean_delta_mdx23_vs_WT=j.delta23.mean() if len(j) else np.nan, mean_delta_mdx52_vs_WT=j.delta52.mean() if len(j) else np.nan,
                     Dp140_specificity_of_means=(abs(j.delta52.mean()) - abs(j.delta23.mean())) if len(j) else np.nan,
                     ligand_receptor_pairs=", ".join(sorted({f"{a}-{b}" for a, b in zip(s.ligand, s.receptor)}))))
d6s = pd.DataFrame(srow)
block(F, "a", "Fig. 6a (continued). Interaction subsets named in the text", d6s,
      {"subset": "subset", "rows_in_receiver_table": "rows of the 800-row receiver table", "scored_mdx23": "rows scored in mdx23", "scored_mdx52": "rows scored in mdx52",
       "scored_in_both": "rows among the 379 points", "mean_delta_mdx23_vs_WT": "mean delta mdx23 over the jointly scored rows",
       "mean_delta_mdx52_vs_WT": "mean delta mdx52 over the jointly scored rows", "Dp140_specificity_of_means": "|mean delta mdx52| - |mean delta mdx23|",
       "ligand_receptor_pairs": "ligand-receptor pairs in the subset"})
chk(F, "a", "interactions scored in both contrasts", 379, len(jt))
chk(F, "a", "NRXN interactions (starred)", 74, int((jt.pathway_name == "NRXN").sum()))
chk(F, "a", "interactions in the right panel", 15, len(top15))
chk(F, "a", "Flrt2 → Adgrl interactions in the 379", 6, len(fl), where="task (L15, V2-S7)")
chk(F, "a", "Flrt2 → Adgrl mean delta mdx52", "-0.025", fl.delta52.mean(), where="task (L15, V2-S7)")
chk(F, "a", "Flrt2 → Adgrl mean delta mdx23", "-0.024", fl.delta23.mean(), where="task (L15, V2-S7)")
chk(F, "a", "Flrt2 → Adgrl difference", "-0.001", fl.delta52.mean() - fl.delta23.mean(), where="task (L15, V2-S7)")
chk(F, "a", "Flrt2 → Adgrl mean delta mdx52 (4 dp)", "-0.0250", fl.delta52.mean(), where="data_requests item 11 (found_G4 L15 b)")
chk(F, "a", "Flrt2 → Adgrl mean delta mdx23 (4 dp)", "-0.0236", fl.delta23.mean(), where="data_requests item 11 (found_G4 L15 b)")
chk(F, "a", "Flrt2 → Adgrl difference (4 dp)", "-0.0013", fl.delta52.mean() - fl.delta23.mean(), where="data_requests item 11 (found_G4 L15 b)")
chk(F, "a", "Flrt2 → Adgrl pathway", "ADGRL", ",".join(sorted(fl.pathway_name.unique())), where="data_requests item 11")
S6 = d6s.set_index("subset")
chk(F, "a", "PTPR mean delta mdx52 / mdx23 (n)", "-0.012 -0.013 (20)", f"{S6.iloc[1].mean_delta_mdx52_vs_WT:.3f} {S6.iloc[1].mean_delta_mdx23_vs_WT:.3f} ({int(S6.iloc[1].scored_in_both)})", where="Source Data description")
chk(F, "a", "PTPR Dp140-specificity", "-0.0003", S6.iloc[1].Dp140_specificity_of_means, where="Source Data description")
chk(F, "a", "NRXN mean delta mdx52 / mdx23 (n)", "-0.024 -0.023 (74)", f"{S6.iloc[0].mean_delta_mdx52_vs_WT:.3f} {S6.iloc[0].mean_delta_mdx23_vs_WT:.3f} ({int(S6.iloc[0].scored_in_both)})", where="Source Data description")
chk(F, "a", "Nrxn1/2 → Clstn2 rows, scored mdx52, scored mdx23", "21 6 5", f"{int(S6.iloc[2].rows_in_receiver_table)} {int(S6.iloc[2].scored_mdx52)} {int(S6.iloc[2].scored_mdx23)}", where="Source Data description")

# ---- 6b
EFF136 = {g for g, e_ in zip(eff.gene, eff.dp140_effect.astype(str)) if e_ in ("DP140_loss_Down", "DP140_loss_Up")}
pr = []
for (lg, rc), s in jt.groupby(["ligand", "receptor"], sort=False):
    pr.append(dict(ligand=lg, receptor=rc, pathway=s.pathway_name.iloc[0], interactions_scored_in_both=len(s), mean_delta_mdx23_vs_WT=s.delta23.mean(),
                   mean_delta_mdx52_vs_WT=s.delta52.mean(), Dp140_specificity=abs(s.delta52.mean()) - abs(s.delta23.mean()),
                   ligand_in_136_signature=int(lg in EFF136), receptor_in_136_signature=int(rc in EFF136)))
pr = pd.DataFrame(pr)
top18 = pr[(pr.interactions_scored_in_both >= 3) & (pr.mean_delta_mdx52_vs_WT < 0)].sort_values("Dp140_specificity", ascending=False, kind="stable").head(18).copy()
top18.insert(0, "rank", np.arange(1, len(top18) + 1))
pw = []
for p_, s in jt.groupby("pathway_name"):
    allrows = cc[cc.pathway_name == p_]
    pw.append(dict(pathway=p_, interactions_scored_in_both=len(s), mean_delta_mdx23_vs_WT=s.delta23.mean(), mean_delta_mdx52_vs_WT=s.delta52.mean(),
                   Dp140_specificity=abs(s.delta52.mean()) - abs(s.delta23.mean()), signed_difference=s.delta52.mean() - s.delta23.mean(),
                   rows_in_receiver_table=len(allrows), distinct_ligands=int(allrows.ligand.nunique()), distinct_receptors=int(allrows.receptor.nunique())))
pw = pd.DataFrame(pw).sort_values("Dp140_specificity", ascending=False).reset_index(drop=True)
pw.insert(0, "rank_by_specificity", np.arange(1, len(pw) + 1))
pw["rank_by_signed_difference"] = pw.signed_difference.rank(method="first").astype(int)
l15 = pd.read_csv(L15T, sep="\t").set_index("pathway")
assert len(l15) == len(pw) and np.allclose(pw.set_index("pathway").loc[l15.index, "Dp140_specificity"], l15.abs_contrast, atol=5e-7), "pathway table differs from lookup L15"
sc_, ins = P(F, "b")
panel_meta(F, "b", "One row per ligand-receptor pair (18 drawn): mean delta in both genotypes and number of interactions; one row per pathway", sc_, ins + [CC, EFF, L15T],
           notes="Pairs as in _generate_cellchat_integration.py: jointly scored interactions, at least three per pair, mean delta mdx52 < 0, ordered by |mean delta mdx52| - |mean delta mdx23|. Pathway rows recomputed from the same table and equal lookup/L15_cellchat_pathway_table.tsv (asserted).")
block(F, "b", "Fig. 6b. The 18 ligand-receptor pairs with the largest Dp140-specificity onto PN_L6_Htr2c", top18,
      {"rank": "row order in the panel", "ligand": "ligand", "receptor": "receptor", "pathway": "CellChatDB pathway", "interactions_scored_in_both": "source cell types scored in both contrasts (n in the label)",
       "mean_delta_mdx23_vs_WT": "hatched bar: mean delta mdx23 over the source cell types", "mean_delta_mdx52_vs_WT": "dark bar: mean delta mdx52 over the source cell types",
       "Dp140_specificity": "|mean delta mdx52| - |mean delta mdx23| (ordering)", "ligand_in_136_signature": "1 = ligand in the 136-gene cell-wise signature (asterisk)",
       "receptor_in_136_signature": "1 = receptor in the 136-gene cell-wise signature (asterisk)"})
block(F, "b", "Fig. 6b (continued). Pathway-level aggregation over the interactions scored in both contrasts", pw,
      {"rank_by_specificity": "rank by |mean delta mdx52| - |mean delta mdx23|", "pathway": "CellChatDB pathway", "interactions_scored_in_both": "jointly scored interactions",
       "mean_delta_mdx23_vs_WT": "mean delta mdx23", "mean_delta_mdx52_vs_WT": "mean delta mdx52", "Dp140_specificity": "|mean delta mdx52| - |mean delta mdx23|",
       "signed_difference": "mean delta mdx52 - mean delta mdx23", "rows_in_receiver_table": "rows of the pathway in the 800-row receiver table",
       "distinct_ligands": "distinct ligand entries of the pathway in the receiver table", "distinct_receptors": "distinct receptor entries of the pathway in the receiver table",
       "rank_by_signed_difference": "rank by the signed difference (most negative first)"})
chk(F, "b", "pairs drawn", 18, len(top18))
PW = pw.set_index("pathway")
for p_, v_, n_ in [("CADM", "0.043", 9), ("GABA-B", "0.027", 5), ("Glutamate", "0.017", 64)]:
    chk(F, "b", f"{p_} specificity", v_, PW.loc[p_, "Dp140_specificity"]); chk(F, "b", f"{p_} n", n_, int(PW.loc[p_, "interactions_scored_in_both"]))
for p_, a_, b_ in [("CADM", "-0.104", "-0.061"), ("GABA-B", "-0.041", "-0.013"), ("Glutamate", "-0.040", "-0.023")]:
    chk(F, "b", f"{p_} mean delta mdx52 / mdx23", f"{a_} {b_}", f"{PW.loc[p_, 'mean_delta_mdx52_vs_WT']:.3f} {PW.loc[p_, 'mean_delta_mdx23_vs_WT']:.3f}", where="Source Data description")
chk(F, "b", "Glutamate ligand / receptor entries / rows", "4 11 155", f"{PW.loc['Glutamate', 'distinct_ligands']} {PW.loc['Glutamate', 'distinct_receptors']} {PW.loc['Glutamate', 'rows_in_receiver_table']}", where="Source Data description")

# ---- 6c
tn = cc[cc.ligand.str.startswith("Tenm") & cc.receptor.isin(["Adgrl1", "Adgrl2", "Adgrl3"])].copy()


def src_key(s):
    return (0, s) if s.startswith("IN_") else ((1, s) if s.startswith("PN_") else (2, s))


sources = sorted({r_ for r_ in cc[cc.receptor.isin(["Adgrl1", "Adgrl2", "Adgrl3"])].source}, key=src_key)
tn["pair"] = tn.ligand + "-" + tn.receptor
tn["si"] = tn.source.map({s: i for i, s in enumerate(sources)})
tn = tn.sort_values(["pair", "si"])
d6c = pd.DataFrame({"ligand_receptor_pair": tn.pair, "source_cell_type": tn.source, "delta_mdx23_vs_WT": tn.delta23, "delta_mdx52_vs_WT": tn.delta52,
                    "difference_mdx52_minus_mdx23": tn.delta52 - tn.delta23, "scored_mdx23": tn.delta23.notna().astype(int),
                    "scored_mdx52": tn.delta52.notna().astype(int)})
both6 = tn.dropna(subset=["delta23", "delta52"])
vmax = float(np.nanmax(np.abs(np.concatenate([d6c.delta_mdx23_vs_WT, d6c.delta_mdx52_vs_WT, d6c.difference_mdx52_minus_mdx23]))))
vmax_c = math.ceil(vmax * 1000) / 1000
s6c = pd.DataFrame([dict(pairs=int(tn.pair.nunique()), source_cell_types=len(sources), interactions_in_table=len(tn), interactions_scored_in_both=len(both6),
                         mean_delta_mdx23_vs_WT=both6.delta23.mean(), mean_delta_mdx52_vs_WT=both6.delta52.mean(),
                         difference_mdx52_minus_mdx23=both6.delta52.mean() - both6.delta23.mean(), color_scale_limit=vmax_c)])
sc_, ins = P(F, "c")
panel_meta(F, "c", "One row per teneurin-latrophilin interaction and source: delta in both contrasts and their difference; summary", sc_, ins + [CC2],
           notes="Rows are the 12 Tenm1-4 x Adgrl1-3 pairs across the pre-synaptic sources of the ADGRL pathway (empty delta = not scored; gray tile). The color-scale limit is the ceiling to 0.001 of the largest absolute value, as in _A3_tenm_adgrl.py. Flrt2 → Adgrl values moved to the Fig. 6a blocks (V2-S7).")
block(F, "c", "Fig. 6c. One row per teneurin-latrophilin interaction and pre-synaptic source onto PN_L6_Htr2c (heatmap tiles)", d6c,
      {"ligand_receptor_pair": "row of the heatmaps", "source_cell_type": "column of the heatmaps (pre-synaptic source)", "delta_mdx23_vs_WT": "top heatmap: mdx23 minus WT",
       "delta_mdx52_vs_WT": "middle heatmap: mdx52 minus WT", "difference_mdx52_minus_mdx23": "bottom heatmap: delta mdx52 - delta mdx23 (empty unless scored in both)",
       "scored_mdx23": "1 = scored in mdx23", "scored_mdx52": "1 = scored in mdx52"})
block(F, "c", "Fig. 6c (continued). Summary over the interactions scored in both genotypes", s6c,
      {"pairs": "teneurin-latrophilin pairs (rows)", "source_cell_types": "pre-synaptic sources (columns)", "interactions_in_table": "rows of the receiver table for these pairs",
       "interactions_scored_in_both": "interactions scored in both contrasts", "mean_delta_mdx23_vs_WT": "mean delta mdx23", "mean_delta_mdx52_vs_WT": "mean delta mdx52",
       "difference_mdx52_minus_mdx23": "mean delta mdx52 - mean delta mdx23", "color_scale_limit": "symmetric color-scale limit"})
chk(F, "c", "teneurin-latrophilin pairs", 12, int(tn.pair.nunique()))
chk(F, "c", "color scale limit", "0.147", vmax_c)
chk(F, "c", "interactions scored in both", 50, len(both6))
chk(F, "c", "mean delta mdx23", "-0.019", both6.delta23.mean()); chk(F, "c", "mean delta mdx52", "-0.035", both6.delta52.mean())
chk(F, "c", "difference", "-0.016", both6.delta52.mean() - both6.delta23.mean())

# ================================================================================================
# Figure 7 (SCENIC)
# ================================================================================================
F = "Fig7"
F6 = f"{A}/2026-04-27_results_inventory/F6_SCENIC"
AUC = f"{F6}/F6C_per_mouse_AUC.csv"; REG = f"{F6}/mouse_regulons.csv"; LIM = f"{F6}/F6_limma_dp140_regulon_stats.csv"
auc = pd.read_csv(AUC); lim = pd.read_csv(LIM).set_index("regulon")
regc = [c for c in auc.columns if c not in ("Sample", "Condition")]
assert len(regc) == 192 and set(regc) == set(lim.index)
cand = lim[lim["P.Value"] < 0.05].index.tolist()
M23 = auc[auc.Condition == "mdx23"]; M52 = auc[auc.Condition == "mdx52"]; MWT = auc[auc.Condition == "WT"]
dd = {r_: cohend(M23[r_].values, M52[r_].values) for r_ in cand}
order7 = sorted(cand, key=lambda r_: dd[r_])
mo = auc.sort_values("Condition").reset_index(drop=True)
Mz = {}
rows7a = []
for r_ in order7:
    v_ = mo[r_].values; z = (v_ - v_.mean()) / (v_.std() + 1e-9); Mz[r_] = z
    for a_, g_, val, zz in zip(mo.Sample, mo.Condition, v_, z):
        rows7a.append(dict(regulon=r_.replace("(+)", ""), row_order=order7.index(r_) + 1, animal=a_, genotype=g_, AUCell_activity=val, row_z_score=zz))
d7a = pd.DataFrame(rows7a)
raw = pd.read_csv(REG, skiprows=3, header=None)
raw.columns = ["TF", "Motif", "AUC", "NES", "MotifSimQ", "OrthID", "Annot", "Context", "TargetGenes", "RankAtMax"]


def parse_targets(s):
    try:
        return set(g for g, _ in ast.literal_eval(s))
    except Exception:
        return set(re.findall(r"'([A-Za-z0-9]+)'", str(s)))


tft = {}
for _, r_ in raw.iterrows():
    tft.setdefault(r_["TF"], set()).update(parse_targets(r_["TargetGenes"]))
PB50 = {s2g[g] for g in tr.gene}
st7 = []
for r_ in order7:
    tf = r_.replace("(+)", ""); m = {c: auc.loc[auc.Condition == c, r_].mean() for c in ["WT", "mdx23", "mdx52"]}
    st7.append(dict(regulon=tf, row_order=order7.index(r_) + 1, predicted_targets=len(tft.get(tf, set())), targets_in_50_genes=len([g for g in tft.get(tf, set()) if g in PB50]),
                    mean_AUCell_WT=m["WT"], mean_AUCell_mdx23=m["mdx23"], mean_AUCell_mdx52=m["mdx52"], Cohens_d_mdx23_vs_mdx52=dd[r_],
                    limma_logFC_mdx23_vs_mdx52=lim.loc[r_, "logFC"], moderated_t=lim.loc[r_, "t"], empirical_Bayes_p=lim.loc[r_, "P.Value"],
                    BH_q_192_regulons=lim.loc[r_, "adj.P.Val"],
                    direction_at_Dp140_loss="decrease" if dd[r_] > 0 else "increase",
                    mdx52_lowest_group_mean=int(m["mdx52"] < min(m["WT"], m["mdx23"])),
                    strict_WT_gt_mdx23_gt_mdx52=int(m["WT"] > m["mdx23"] > m["mdx52"])))
s7 = pd.DataFrame(st7)
sc_, ins = P(F, "a")
panel_meta(F, "a", "One row per regulon and animal (13 regulons x 12 animals): AUCell activity, row z-score and genotype; per-regulon statistics", sc_, ins + [AUC, LIM, REG],
           notes="Candidate regulons = limma empirical-Bayes p < 0.05 for mdx23 vs mdx52 (F6_limma_dp140_regulon_stats.csv, R limma 3.58.1). Row z-score uses the population SD over the 12 animals, as the panel script. Rows ordered by Cohen's d (mdx23 minus mdx52 over the pooled SD).")
block(F, "a", "Fig. 7a. Per-mouse pseudo-bulk AUCell activity of the 13 candidate regulons (heatmap tiles)", d7a,
      {"regulon": "regulon (row)", "row_order": "row from the top", "animal": "animal id (column)", "genotype": "genotype (top color bar)",
       "AUCell_activity": "per-mouse pseudo-bulk AUCell activity", "row_z_score": "tile color: (activity - regulon mean) / population SD over the 12 animals; colors saturate at +/-2"})
block(F, "a", "Fig. 7a (continued). Per-regulon statistics, mdx23 vs mdx52", s7,
      {"regulon": "regulon", "row_order": "row from the top", "predicted_targets": "union of predicted targets over the regulon's motifs", "targets_in_50_genes": "targets among the 50 pseudo-bulk genes",
       "mean_AUCell_WT": "group mean, WT", "mean_AUCell_mdx23": "group mean, mdx23", "mean_AUCell_mdx52": "group mean, mdx52", "Cohens_d_mdx23_vs_mdx52": "Cohen's d (positive = lower in mdx52; ordering)",
       "limma_logFC_mdx23_vs_mdx52": "limma log fold change (difference of means, mdx23 minus mdx52)", "moderated_t": "empirical-Bayes moderated t", "empirical_Bayes_p": "two-sided p",
       "BH_q_192_regulons": "Benjamini–Hochberg q across the 192 regulons", "direction_at_Dp140_loss": "decrease or increase in mdx52",
       "mdx52_lowest_group_mean": "1 = mdx52 has the lowest group mean", "strict_WT_gt_mdx23_gt_mdx52": "1 = strict WT > mdx23 > mdx52 ordering"})
chk(F, "header", "regulons", 192, len(regc)); chk(F, "header", "candidate regulons (p<0.05)", 13, len(cand))
chk(F, "header", "minimum BH q over 192", "0.544", float(lim["adj.P.Val"].min()))
chk(F, "a", "tiles", 156, len(d7a))
chk(F, "a", "tiles with |z| >= 2", 9, int((d7a.row_z_score.abs() >= 2).sum()))
chk(F, "a", "maximum |z|", "2.6", float(d7a.row_z_score.abs().max()))
chk(F, "a", "regulons higher in mdx52 (top rows)", 6, int((s7.direction_at_Dp140_loss == "increase").sum()))
chk(F, "a", "regulons decreasing at the Dp140-loss step", 7, int((s7.direction_at_Dp140_loss == "decrease").sum()))
dec = s7[s7.direction_at_Dp140_loss == "decrease"]
chk(F, "a", "decreasing regulons without mdx52 lowest", "Gabpb1", " ".join(dec[dec.mdx52_lowest_group_mean == 0].regulon))
chk(F, "a", "strict WT > mdx23 > mdx52", "Hdac2 Hivep2 Thra Zfp148", " ".join(sorted(s7[s7.strict_WT_gt_mdx23_gt_mdx52 == 1].regulon)))

e7 = []
for r_ in order7:
    tf = r_.replace("(+)", "")
    for g in sorted(t for t in tft.get(tf, set()) if t in PB50):
        e7.append(dict(transcription_factor=tf, TF_predicted_targets=len(tft[tf]), target=g, target_SFARI_score_1_2=int(g.upper() in SFARI),
                       target_direction_on_Dp140_loss=dirmap.get(g, "")))
d7b = pd.DataFrame(e7).sort_values(["TF_predicted_targets", "transcription_factor", "target"], ascending=[False, True, True])
sc_, ins = P(F, "b")
panel_meta(F, "b", "One row per regulon-to-target edge among the 50 genes: transcription factor, target and SFARI flag", sc_, ins + [REG, TIERS, PB, SF_F, LIM])
block(F, "b", "Fig. 7b. One row per candidate-regulon-to-target edge among the 50 pseudo-bulk genes", d7b,
      {"transcription_factor": "TF of the regulon (square)", "TF_predicted_targets": "predicted targets of the regulon (union over motifs)", "target": "target among the 50 genes",
       "target_SFARI_score_1_2": "1 = SFARI Score 1+2 (triangle)", "target_direction_on_Dp140_loss": "direction of the target in the direct contrast"})
cnt7 = d7b.groupby("transcription_factor").size()
chk(F, "b", "TFs drawn", 6, int(cnt7.size))
chk(F, "b", "targets per TF", "Zfp148 5, Klf7 4, Thra 3, Elk3 1, Fos 1, Hdac2 1",
    ", ".join(f"{k} {int(cnt7[k])}" for k in ["Zfp148", "Klf7", "Thra", "Elk3", "Fos", "Hdac2"] if k in cnt7))
chk(F, "b", "Zfp148 predicted targets", 357, len(tft["Zfp148"]))
chk(F, "b", "TFs without a target", "Ascl1 Elk4 Gabpb1 Hivep2 Trps1 Zfp142 Zkscan5", " ".join(sorted(set(r_.replace("(+)", "") for r_ in cand) - set(cnt7.index))))

h = "Hivep2(+)"
hv = auc[["Sample", "Condition", h]].copy(); hv["g"] = hv.Condition.map({"WT": 0, "mdx23": 1, "mdx52": 2}); hv = hv.sort_values(["g", "Sample"])
d7c = pd.DataFrame({"animal": hv.Sample, "genotype": hv.Condition, "Hivep2_regulon_AUCell": hv[h]})
s7c = pd.DataFrame([dict(genotype=c, n_animals=int((auc.Condition == c).sum()), group_mean_AUCell=auc.loc[auc.Condition == c, h].mean()) for c in ["WT", "mdx23", "mdx52"]])
t7c = pd.DataFrame([dict(comparison="mdx23 vs mdx52", Cohens_d=cohend(M23[h].values, M52[h].values), moderated_t=lim.loc[h, "t"],
                         empirical_Bayes_p=lim.loc[h, "P.Value"], BH_q_192_regulons=lim.loc[h, "adj.P.Val"])])
sc_, ins = P(F, "c")
panel_meta(F, "c", "One row per animal: Hivep2 AUCell activity and genotype; group means; test", sc_, ins + [AUC, LIM])
block(F, "c", "Fig. 7c. Per-mouse pseudo-bulk AUCell activity of the Hivep2 regulon (points)", d7c,
      {"animal": "animal id", "genotype": "genotype", "Hivep2_regulon_AUCell": "per-mouse pseudo-bulk AUCell activity (point)"})
block(F, "c", "Fig. 7c (continued). Group means (horizontal lines)", s7c,
      {"genotype": "genotype", "n_animals": "animals", "group_mean_AUCell": "group mean (line)"})
block(F, "c", "Fig. 7c (continued). Test", t7c,
      {"comparison": "groups", "Cohens_d": "Cohen's d (pooled SD)", "moderated_t": "limma moderated t", "empirical_Bayes_p": "two-sided empirical-Bayes p",
       "BH_q_192_regulons": "Benjamini–Hochberg q across 192 regulons"})
chk(F, "c", "Cohen's d", "1.99", t7c.Cohens_d[0]); chk(F, "c", "p", "0.009", t7c.empirical_Bayes_p[0])
for c, v_ in [("WT", "0.14"), ("mdx23", "0.13"), ("mdx52", "0.10")]:
    chk(F, "c", f"{c} mean", v_, s7c.set_index("genotype").loc[c, "group_mean_AUCell"])
chk(F, "c", "animals per genotype", "4 4 4", " ".join(str(x) for x in s7c.n_animals))

# ================================================================================================
# write workbooks
# ================================================================================================
COUNT_COLS = re.compile(r"(^n_|nuclei|cells|rank|degrees|interactions|animals|samples|donors|recomputations|pairs|rows|genes|edges_observed|components|queries|query_genes|resources|targets|^key|order|days|column|cluster$)", re.I)
P_COLS = re.compile(r"(^|_)(p_value|p|padj|q|pvalue)$|_p$|_p_value$|^p_value|empirical_p|rank_sum_p|Wald_p|BH_q|empirical_Bayes_p|PPI_enrichment_p", re.I)


# ------------------------------------------------------------------------------------------------
# X-09: plain-English column names for the sheets of Figures 1-7, as on the supplementary-figure
# sheets. The blocks are built with the short internal names above (the checks read them); the names
# are replaced when the sheet and the manifest are written. Every internal name must be listed.
# ------------------------------------------------------------------------------------------------
PLAIN = {
    "nucleus_id": "Nucleus", "donor": "Donor", "UMAP_1": "UMAP 1", "UMAP_2": "UMAP 2", "cell_type": "Cell type",
    "broad_class": "Broad class", "nuclei_FCtx1": "Nuclei, FCtx1", "nuclei_FCtx2": "Nuclei, FCtx2", "nuclei_both_donors": "Nuclei, both donors",
    "DP140_call_Nanopore": "DP140 call, Nanopore", "platform": "Platform", "layer_class": "Layer class", "nuclei": "Nuclei",
    "DP140_positive_nuclei": "DP140+ nuclei", "DP140_rate_percent": "DP140 rate (%)", "model": "Model",
    "odds_ratio_per_layer_step": "Odds ratio per layer step", "CI95_low": "95% CI lower", "CI95_high": "95% CI upper",
    "Wald_p_value": "Wald p value", "test": "Test", "z": "z", "p_value": "p value",
    "sub_UMAP_1": "Sub-cluster UMAP 1", "sub_UMAP_2": "Sub-cluster UMAP 2", "subcluster": "Sub-cluster", "subcluster_name": "Sub-cluster name",
    "comparison": "Comparison", "statistic": "Test statistic", "degrees_of_freedom": "Degrees of freedom", "estimate": "Estimate",
    "group_rate_percent": "DP140 rate, sub-clusters 0 and 2 (%)", "rest_rate_percent": "DP140 rate, sub-clusters 1, 3 and 4 (%)",
    "sample_column": "Sample column", "donor_id": "Donor ID", "donor_name": "Donor name", "age": "Age",
    "age_pcw_equivalent": "Age, post-conceptional weeks equivalent", "structure": "Structure", "period": "Period",
    "DP140_first_exon_RPKM": "DP140 first exon RPKM", "upstream_53_exons_mean_RPKM": "Mean RPKM, 53 upstream exons",
    "DP71_first_exon_RPKM": "DP71 first exon RPKM", "LOWESS_DP140_first_exon": "LOWESS fit, DP140 first exon",
    "LOWESS_upstream_53_exons": "LOWESS fit, 53 upstream exons", "LOWESS_DP71_first_exon": "LOWESS fit, DP71 first exon",
    "exon_set": "Exon set", "samples": "Samples", "donors": "Donors", "plotted_at_pcw": "Plotted at (pcw)", "mean_RPKM": "Mean RPKM",
    "SD_RPKM": "SD of RPKM", "samples_RPKM_above_0": "Samples with RPKM above 0", "percent_samples_RPKM_above_0": "Samples with RPKM above 0 (%)",
    "method": "Method", "unit": "Unit", "n_first": "n, first group", "n_second": "n, second group", "description": "Description", "n": "n",
    "Spearman_rho": "Spearman rho", "stage": "Stage", "days_after_induction": "Days after induction", "iPSC_line": "iPSC line", "cells": "Cells",
    "DP140_positive_cells": "DP140+ cells", "Wilson_CI95_low_percent": "Wilson 95% CI lower (%)", "Wilson_CI95_high_percent": "Wilson 95% CI upper (%)",
    "cell_barcode": "Cell barcode", "stage_days": "Stage (days)", "seurat_cluster": "Seurat cluster", "key_number": "Key number",
    "cell_category": "Cell category", "gene": "Gene", "percent_expressing": "Cells expressing (%)", "average_expression": "Average expression",
    "scaled_mean_expression": "Scaled mean expression", "isoform_data": "Isoform data", "DP140_call": "DP140 call", "group": "Group",
    "sample_odds_ratio": "Sample odds ratio", "conditional_MLE_odds_ratio": "Conditional MLE odds ratio",
    "exact_CI95_low": "Exact 95% CI lower", "exact_CI95_high": "Exact 95% CI upper", "baseMean": "baseMean",
    "log2FC_mdx52_vs_mdx23": "log2 fold change, mdx52 against mdx23 (x)", "lfcSE": "Standard error of log2 fold change",
    "Wald_statistic_mdx52_vs_mdx23": "Wald statistic, mdx52 against mdx23", "minus_log10_p": "−log10 p (y)", "padj": "Adjusted p value",
    "significant_padj_below_0.05": "Significant (padj<0.05)", "direction_on_Dp140_loss": "Direction on Dp140 loss",
    "Dp140_step_gene": "Dp140-step gene", "in_136_cellwise_signature": "In 136-gene cell-wise signature",
    "no_padj_below_boundary": "No padj, raw p within the padj<0.05 boundary", "animal": "Animal", "genotype": "Genotype",
    "nuclei_PN_L6_Htr2c": "PN_L6_Htr2c nuclei", "CPM": "CPM", "rank_by_padj": "Rank by padj", "mean_CPM_WT": "Mean CPM, WT",
    "mean_CPM_mdx23": "Mean CPM, mdx23", "mean_CPM_mdx52": "Mean CPM, mdx52", "genotype_order": "Genotype order",
    "PB_Down31_module": "PB Down-31 module", "PB_Down31_module_WT_mean_1": "PB Down-31 module, WT mean = 1 (y)", "row": "Row",
    "n_animals": "Animals", "mean_WT_mean_1": "Mean, WT mean = 1", "SD_WT_mean_1": "SD, WT mean = 1", "color_group": "Bar color group",
    "nuclei_total": "Nuclei, total", "min_nuclei_per_animal": "Minimum nuclei per animal", "WT_mean_module": "WT mean of the module",
    "Dp140_loss_step": "Dp140-loss step", "Dp140_loss_step_LOAO_min": "Dp140-loss step, leave-one-animal-out minimum",
    "Dp140_loss_step_LOAO_max": "Dp140-loss step, leave-one-animal-out maximum", "Dp427_only_step": "Dp427-only step",
    "Dp427_only_step_LOAO_min": "Dp427-only step, leave-one-animal-out minimum", "Dp427_only_step_LOAO_max": "Dp427-only step, leave-one-animal-out maximum",
    "LOAO_recomputations": "Leave-one-animal-out recomputations", "marker": "Marker", "marker_class": "Marker class",
    "nuclei_with_count": "Nuclei with at least one count", "percent_with_count": "Nuclei with at least one count (%)",
    "nucleus_level_mean_module": "Nucleus-level mean of the module", "bar_WT_mean_1": "Bar, WT mean = 1",
    "animal_mean_module": "Animal mean of the module", "point_WT_mean_1": "Point, WT mean = 1", "step": "Step",
    "pooled_nuclei_step": "Step, pooled nuclei (bar)", "equal_animal_weight_step": "Step, animals weighted equally (diamond)",
    "equal_weight_LOAO_min": "Step, animals weighted equally, leave-one-animal-out minimum",
    "equal_weight_LOAO_max": "Step, animals weighted equally, leave-one-animal-out maximum", "animals_WT": "Animals, WT",
    "animals_mdx23": "Animals, mdx23", "animals_mdx52": "Animals, mdx52", "contrast": "Contrast", "gene_class": "Gene class",
    "universe_expressed_genes": "Expressed genes in the ranking", "class_genes_expressed": "Expressed genes of the class",
    "mean_Wald_statistic_in_class": "Mean Wald statistic, class", "mean_Wald_statistic_rest": "Mean Wald statistic, other genes",
    "unmatched_shift": "Shift against all other genes", "matched_shift": "Shift against expression-matched genes",
    "matched_one_sided_empirical_p": "One-sided empirical p value, matched", "rank_sum_p": "Rank-sum p value",
    "log2FC_mdx23_vs_mdx52": "log2 fold change, mdx23 vs mdx52", "SFARI_score_1_2": "SFARI Score 1 or 2", "SynGO": "SynGO",
    "GenCC_NDD": "GenCC neurodevelopmental disorder", "G2P": "Gene2Phenotype", "resources": "Resources", "combination": "Resource combination",
    "genes": "Genes", "lower_in_mdx52": "Lower in mdx52", "higher_in_mdx52": "Higher in mdx52", "gene_A": "Gene A", "gene_B": "Gene B",
    "STRING_combined_score": "STRING combined score", "experimental_score": "Experimental score", "database_score": "Database score",
    "textmining_score": "Text-mining score", "coexpression_score": "Co-expression score", "component": "Component",
    "component_size": "Component size", "degree": "Degree", "query_genes": "Query genes", "edges_observed": "Edges observed",
    "edges_expected": "Edges expected", "PPI_enrichment_p": "PPI enrichment p value", "genes_with_an_edge": "Genes with an edge",
    "components": "Components", "largest_component_genes": "Genes in the largest component", "genes_without_an_edge": "Genes without an edge",
    "ligand": "Ligand", "receptor": "Receptor", "source_cell_type": "Source cell type", "receiver_cell_type": "Receiver cell type",
    "pathway": "Pathway", "pathway_color_group": "Pathway color group", "prob_WT": "Communication probability, WT",
    "prob_mdx23": "Communication probability, mdx23", "delta_mdx23_vs_WT": "Delta, mdx23 minus WT (x)", "prob_mdx52": "Communication probability, mdx52",
    "delta_mdx52_vs_WT": "Delta, mdx52 minus WT (y)", "Dp140_specificity": "Dp140 specificity", "top15_rank": "Rank among the top 15",
    "interactions": "Interactions", "mean_delta_mdx52_vs_WT": "Mean delta, mdx52 minus WT", "mean_delta_mdx23_vs_WT": "Mean delta, mdx23 minus WT",
    "difference_mdx52_minus_mdx23": "Difference, mdx52 minus mdx23", "subset": "Subset", "rows_in_receiver_table": "Rows in the receiver table",
    "scored_mdx23": "Rows scored, mdx23", "scored_mdx52": "Rows scored, mdx52", "scored_in_both": "Rows scored in both",
    "Dp140_specificity_of_means": "Dp140 specificity of the means", "ligand_receptor_pairs": "Ligand-receptor pairs", "rank": "Rank",
    "interactions_scored_in_both": "Interactions scored in both contrasts", "ligand_in_136_signature": "Ligand in 136-gene signature",
    "receptor_in_136_signature": "Receptor in 136-gene signature", "rank_by_specificity": "Rank by Dp140 specificity",
    "signed_difference": "Signed difference", "distinct_ligands": "Distinct ligands", "distinct_receptors": "Distinct receptors",
    "rank_by_signed_difference": "Rank by signed difference", "ligand_receptor_pair": "Ligand-receptor pair", "pairs": "Pairs",
    "source_cell_types": "Source cell types", "interactions_in_table": "Interactions in the table", "color_scale_limit": "Color-scale limit",
    "regulon": "Regulon", "row_order": "Row order", "AUCell_activity": "AUCell activity", "row_z_score": "Row z score",
    "predicted_targets": "Predicted targets", "targets_in_50_genes": "Targets among the 50 genes", "mean_AUCell_WT": "Mean AUCell, WT",
    "mean_AUCell_mdx23": "Mean AUCell, mdx23", "mean_AUCell_mdx52": "Mean AUCell, mdx52", "Cohens_d_mdx23_vs_mdx52": "Cohen's d, mdx23 vs mdx52",
    "limma_logFC_mdx23_vs_mdx52": "limma logFC, mdx23 vs mdx52", "moderated_t": "Moderated t", "empirical_Bayes_p": "Empirical Bayes p value",
    "BH_q_192_regulons": "BH q value (192 regulons)", "direction_at_Dp140_loss": "Direction at Dp140 loss",
    "mdx52_lowest_group_mean": "mdx52 has the lowest group mean", "strict_WT_gt_mdx23_gt_mdx52": "Strict WT > mdx23 > mdx52",
    "transcription_factor": "Transcription factor", "TF_predicted_targets": "Predicted targets of the transcription factor", "target": "Target",
    "target_SFARI_score_1_2": "Target SFARI Score 1 or 2", "target_direction_on_Dp140_loss": "Target direction on Dp140 loss",
    "Hivep2_regulon_AUCell": "Hivep2 regulon AUCell", "group_mean_AUCell": "Group mean AUCell", "Cohens_d": "Cohen's d",
}


def plain(c):
    assert c in PLAIN, f"no plain-English name for column {c!r}"
    return PLAIN[c]


def write_fig(fig):
    path = f"{OUTD}/{fig}.xlsx"
    wb = xlsxwriter.Workbook(path, {"nan_inf_to_errors": False, "strings_to_numbers": False, "strings_to_formulas": False, "strings_to_urls": False})
    wb.set_properties({"title": f"Source Data {fig}", "author": "DMD-research", "created": datetime.datetime(2026, 9, 29, 0, 0, 0)})
    ws = wb.add_worksheet(fig)
    bold = wb.add_format({"bold": True})
    fint = wb.add_format({"num_format": "0"}); fflt = wb.add_format({"num_format": "0.0000"}); fsci = wb.add_format({"num_format": "0.00E+00"})
    col = 0
    for b in BLOCKS[fig]:
        df = b["df"]
        ws.write_string(0, col, b["title"], bold)
        assert len({plain(c) for c in df.columns}) == len(df.columns), (fig, b["title"])
        for j, c in enumerate(df.columns):
            ws.write_string(1, col + j, plain(c), bold)
            vals = df[c].tolist()
            isnum = pd.api.types.is_numeric_dtype(df[c]) and not pd.api.types.is_bool_dtype(df[c])
            nn = [v for v in vals if not (v is None or (isinstance(v, float) and math.isnan(v)))]
            isint = pd.api.types.is_integer_dtype(df[c]) or (isnum and len(nn) > 0 and all(float(v).is_integer() for v in nn) and COUNT_COLS.search(c) is not None)
            fmt = fint if isint else (fsci if P_COLS.search(c) else fflt)
            ws.set_column(col + j, col + j, max(10, min(40, len(plain(c)) + 2)))
            for i, v in enumerate(vals):
                if v is None or (isinstance(v, float) and math.isnan(v)):
                    continue
                if isinstance(v, (bool, np.bool_)):
                    ws.write_number(2 + i, col + j, int(v), fint)
                elif isinstance(v, (int, np.integer)):
                    ws.write_number(2 + i, col + j, int(v), fint)
                elif isinstance(v, (float, np.floating)):
                    ws.write_number(2 + i, col + j, float(v), fmt)
                else:
                    ws.write_string(2 + i, col + j, str(v))
        col += len(df.columns) + 1
    wb.close()
    return path


FIGS = [f"Fig{n}" for n in range(1, 8)]
files = {f: write_fig(f) for f in FIGS}

# ================================================================================================
# manifest and report
# ================================================================================================
man = dict(generated_by=THIS, note="Main Figures 1-7. Panels from Manuscript/Figures/composite/Figure<N>.yaml; scripts and inputs from each panel's .pdf.prov.json.",
           from_manuscript_text=[], figures=[], legend_checks=CHECKS,
           missing=[], fig2d_direct_export_vs_pdf_recovery=D2D_DIFF,   # key kept for merge_source_data.py; since 2026-12-08 it holds the checks of the direct export
           server_scripts=[f"{A}/2026-12-07_organoid_D84_regional/scripts/rerun_noD84_step2.R"])
for f in FIGS:
    labs = [l for l, _ in PANEL_FILES[f]]
    assert set(labs) == set(PANELS[f]), (f, labs, list(PANELS[f]))
    panels = []
    for l in labs:
        p = dict(PANELS[f][l]); p["title"] = p["title"]; p["panel_file"] = dict(PANEL_FILES[f])[l]
        p["columns"] = [dict(c, name=plain(c["name"])) for c in p["columns"]]
        p["blocks"] = [dict(b, columns=[dict(c, name=plain(c["name"])) for c in b["columns"]]) for b in p["blocks"]]
        panels.append(p)
    man["figures"].append(dict(figure=f, file=files[f], sheet=f, panels=panels))
json.dump(man, open(MANIFEST, "w"), indent=1, ensure_ascii=False, default=lambda o: o.item() if hasattr(o, "item") else str(o))

L = ["# Source Data, main Figures 1-7 (D2a)", "", "## (a) Rows and sources per panel", "",
     "| Figure | Panel | Blocks | Rows | Primary sources | Panel script | Hard-coded in the table |", "|---|---|---:|---:|---|---|---|"]
for f in FIGS:
    for l, _ in PANEL_FILES[f]:
        p = PANELS[f][l]
        if p["schematic"]:
            L.append(f"| {f} | {l} | 0 | 0 | schematic | {p['script']} | |")
            continue
        L.append(f"| {f} | {l} | {len(p['blocks'])} | {p['n_rows']:,} | {'<br>'.join(p['sources'])} | {p['script']} | {'; '.join(p['hard_coded'])} |")
L += ["", "## (b) Panels not built, and panels built with a caveat", "", "| Figure | Panel | Status | Reason |", "|---|---|---|---|"]
for f in FIGS:
    for l, _ in PANEL_FILES[f]:
        p = PANELS[f][l]
        if p["schematic"]:
            L.append(f"| {f} | {l} | schematic, no block | {p['notes']} |")
L.append(f"| Fig2 | d | block built from the direct DotPlot export of the analysis without 28126_D84 | average expression equals AverageExpression() of the same object (largest difference {D2D_DIFF['max_abs_diff_avg_exp_vs_AverageExpression']:.1e}, {D2D_DIFF['pairs']} pairs) |")
L += ["", f"## (c) Legend values against the blocks ({len(CHECKS)} checked, {sum(not c['match'] for c in CHECKS)} not matching)", "",
      "| Figure | Panel | Item | Legend / text | Block | Match | Source of the value checked | Note |", "|---|---|---|---|---|---|---|---|"]
for c in CHECKS:
    if not c["match"]:
        L.append(f"| {c['figure']} | {c['panel']} | {c['item']} | {c['legend']} | {c['block_value']} | no | {c['where']} | {c['note']} |")
if all(c["match"] for c in CHECKS):
    L.append("| - | - | none | - | - | - | - | - |")
L += ["", "| Figure | Panel | Item (matches only under the stated scope) | Legend / text | Block | Scope note |", "|---|---|---|---|---|---|"]
for c in CHECKS:
    if c["match"] and c["note"]:
        L.append(f"| {c['figure']} | {c['panel']} | {c['item']} | {c['legend']} | {c['block_value']} | {c['note']} |")
cnt = collections.Counter((c["figure"], c["where"].split(" (")[0]) for c in CHECKS)
L += ["", "| Figure | Checks against the legend | Checks against other text (Source Data description, S7C legend, task) | Not matching |", "|---|---:|---:|---:|"]
for f in FIGS:
    cs_ = [c for c in CHECKS if c["figure"] == f]
    L.append(f"| {f} | {sum(c['where'].startswith('legend') for c in cs_)} | {sum(not c['where'].startswith('legend') for c in cs_)} | {sum(not c['match'] for c in cs_)} |")
open(REPORT, "w").write("\n".join(L) + "\n")
print("files:", files)
print("checks:", len(CHECKS), "not matching:", sum(not c["match"] for c in CHECKS))
for c in CHECKS:
    if not c["match"]:
        print("  MISMATCH", c)
