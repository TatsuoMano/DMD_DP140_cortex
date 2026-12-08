#!/usr/bin/env python3.13
"""Supplementary Data 1-6 of the manuscript build (nc_rebuild_2026-09-28, v3, task D1-A).

Every value in the workbooks is read or computed here from the primary analysis outputs under
Analysis/ (paths in the SOURCES dictionary below and in the manifest). Nothing is typed by hand
except (i) the names of the six organoids of the source study and their use in the analysis (Supplementary Data 2,
Regional check; checked against a summary document of the reanalysis, not included), (ii) the functional groups
of Supplementary Data 5, which are parsed from the author's sentence in Doc/manuscript.md, and
(iii) the README text. Values that appear in the manuscript are checked with assert against the
candidate manuscript (candidate/manuscript_nc_trial_v2.md), the current manuscript (Doc/manuscript.md),
the lookup reports (lookup/found_G*.md), or the specification (gen/gen2_supp_package.md); each check
also asserts that the quoted text exists in that document.

    python3.13 build_supp_data_A.py

Writes candidate/supplementary_data/Supplementary_Data_{1..6}.xlsx and v3/supp_data_manifest_A.json.
Reads only; writes nothing in Analysis/, Doc/, Figures/, or Tables/.
"""
import sys
sys.dont_write_bytecode = True           # no __pycache__ in Analysis/ when importing its helpers
import os, re, json, datetime, math
import numpy as np, pandas as pd
from scipy import stats
from scipy.stats.contingency import odds_ratio
import statsmodels.api as sm, statsmodels.formula.api as smf

ROOT = (os.environ["DMD_ROOT"])
A = f"{ROOT}/Analysis"
FA = f"{A}/2026-09-03_full_reaudit"
N = f"{FA}/N_fctx_ont"
RB = f"{ROOT}/Manuscript/Reviews/nc_rebuild_2026-09-28"
OUTDIR = f"{RB}/candidate/supplementary_data"
MANIFEST = f"{RB}/v3/supp_data_manifest_A.json"
os.makedirs(OUTDIR, exist_ok=True)

# ----------------------------------------------------------------------------------------------
# documents for the checks
# ----------------------------------------------------------------------------------------------
def _norm(s):
    return re.sub(r"\s+", " ", s)
DOCS = {
    "ms": f"{RB}/candidate/_archive_v1-v3/manuscript_nc_trial_v2.md",   # moved from candidate/ (archive)
    "doc": f"{ROOT}/Manuscript/Doc/manuscript.md",
    "spec": f"{RB}/gen/gen2_supp_package.md",
    "actions": f"{RB}/v3/actions.md",
    "G1": f"{RB}/lookup/found_G1.md", "G2": f"{RB}/lookup/found_G2.md", "G3": f"{RB}/lookup/found_G3.md",
    "ms3": f"{RB}/candidate/_archive_v1-v3/manuscript_nc_trial_v3.md",      # third trial version (handoff of 2026-09-29; archive)
    "fda": f"{RB}/v3/data_requests.md",                     # handoff list (items 7, 8, 15, 16, 22, 23, D)
    "facts": f"{ROOT}/Analysis/2026-12-07_organoid_D84_regional/organoid_reanalysis_summary.md",   # a summary document of the reanalysis (not included); organoid re-run without 28126_D84 (2026-12-08)
}
TEXT = {k: _norm(open(v, encoding="utf-8").read()) for k, v in DOCS.items()}
CHECKS = {n: [] for n in range(1, 7)}


def chk(n, label, got, want, snippet, src="ms", dec=None, sig=None):
    """Assert that `got` rounds to `want` and that `snippet` (the quoted value) is in document `src`."""
    assert _norm(snippet) in TEXT[src], f"[SD{n}] snippet not found in {src}: {snippet!r}"
    if isinstance(want, str):
        ok = str(got) == want
    elif sig is not None:
        ok = float(f"{float(got):.{sig}g}") == float(want)
    elif dec is not None:
        ok = abs(float(got) - float(want)) <= 0.5 * 10 ** (-dec) + 1e-9
    else:
        ok = got == want
    assert ok, f"[SD{n}] {label}: computed {got!r}, manuscript {want!r} ({src}: {snippet!r})"
    CHECKS[n].append(dict(label=label, computed=(float(got) if isinstance(got, (int, float, np.number)) else str(got)),
                          manuscript=want, source=src, text=snippet))


def woolf(a, b, c, d):
    """Sample odds ratio ad/bc with the Woolf (log-OR Wald) 95% interval; None where a cell is 0."""
    if min(a, b, c, d) == 0:
        return (a * d / (b * c) if b * c else np.nan), np.nan, np.nan
    lo = math.log(a * d / (b * c)); se = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return math.exp(lo), math.exp(lo - 1.959963984540054 * se), math.exp(lo + 1.959963984540054 * se)


def ca_trend(k, n):
    """Cochran–Armitage trend test, scores 0,1,2, normal approximation, two-sided, no continuity
    correction (the hand-written implementation of N_fctx_ont/analysis_dp140_hierarchy.py L64-68)."""
    k = np.asarray(k, float); n = np.asarray(n, float); lvl = np.arange(len(k))
    pb = k.sum() / n.sum()
    T = np.sum(lvl * (k - n * pb)); V = pb * (1 - pb) * (np.sum(n * lvl ** 2) - np.sum(n * lvl) ** 2 / n.sum())
    z = T / np.sqrt(V)
    return z, 2 * (1 - stats.norm.cdf(abs(z)))


yn = lambda b: "Yes" if bool(b) else "No"

# ----------------------------------------------------------------------------------------------
# Excel writer
# ----------------------------------------------------------------------------------------------
FIXED_TIME = datetime.datetime(2026, 9, 29, 0, 0, 0)


SECTION_ORDER = ["Title", "Sheet", "Rows", "Column", "Independent unit", "Test", "Abbreviations", "Note"]


def readme_three_columns(rows):
    """X-07: the (item, text) rows of this script in the Section / Item / Text layout of build_supp_data_B.py,
    ordered by section as there (Title, Sheet, Column, Independent unit, Test, Abbreviations, Note)."""
    out, cur, nn = [], None, {}
    for item, text in rows:
        if item == "Title":
            out.append(("Title", "", text))
        elif item == "Sheets":
            continue                                    # the per-sheet rows below carry the same descriptions
        elif item.startswith("Sheet: "):
            cur = item[len("Sheet: "):]; out.append(("Sheet", cur, text))
        elif item == "  Rows":
            out.append(("Rows", cur, text))
        elif item == "  Independent unit":
            out.append(("Independent unit", cur, text))
        elif item == "  Tests":
            out.append(("Test", cur, text))
        elif item.startswith("  Column: "):
            out.append(("Column", f"{cur}: {item[len('  Column: '):]}", text))
        elif item == "  Note":
            nn[cur] = nn.get(cur, 0) + 1; out.append(("Note", f"{cur}: {nn[cur]}", text))
        elif item == "Abbreviations":
            out.append(("Abbreviations", "", text))
        else:
            raise ValueError(f"README row without a section: {item!r}")
    assert not re.search(r"Supplementary Data \d+\.", out[0][2]), out[0]
    return sorted(out, key=lambda r: SECTION_ORDER.index(r[0]))      # stable: keeps the sheet order within a section


def write_book(path, readme_rows, sheets):
    """readme_rows: list of (item, text). sheets: list of (name, DataFrame, {column: format key})."""
    with pd.ExcelWriter(path, engine="xlsxwriter") as xw:
        wb = xw.book
        wb.set_properties({"title": readme_rows[0][1], "author": "", "company": "", "created": FIXED_TIME})
        F = {"int": wb.add_format({"num_format": "#,##0"}), "d0": wb.add_format({"num_format": "0"}),
             "d1": wb.add_format({"num_format": "0.0"}), "d2": wb.add_format({"num_format": "0.00"}),
             "d3": wb.add_format({"num_format": "0.000"}), "d4": wb.add_format({"num_format": "0.0000"}),
             "gen": wb.add_format({"num_format": "General"}), "txt": wb.add_format({"num_format": "@"})}
        wrap = wb.add_format({"text_wrap": True, "valign": "top"}); bold = wb.add_format({"bold": True, "valign": "top"})
        rd = pd.DataFrame(readme_three_columns(readme_rows), columns=["Section", "Item", "Text"])
        rd.to_excel(xw, sheet_name="README", index=False)
        ws = xw.sheets["README"]; ws.set_column(0, 0, 20, wrap); ws.set_column(1, 1, 38, wrap); ws.set_column(2, 2, 120, wrap)
        for name, df, fmts in sheets:
            df.to_excel(xw, sheet_name=name, index=False)
            ws = xw.sheets[name]
            for j, c in enumerate(df.columns):
                width = min(max(len(str(c)) * 0.9, 10), 48)
                if df[c].dtype == object:
                    width = min(max(width, df[c].astype(str).str.len().max() * 1.0 if len(df) else 10), 60)
                ws.set_column(j, j, width, F.get(fmts.get(c, ""), None))
            ws.freeze_panes(1, 0)


SOURCES = {}          # file number -> sheet -> [paths]
MANIFEST_FILES = []


def manifest_entry(n, title, sheets_meta, from_ms_text):
    MANIFEST_FILES.append(dict(file=f"{OUTDIR}/Supplementary_Data_{n}.xlsx", title=title, sheets=sheets_meta,
                               from_manuscript_text=from_ms_text, asserts=len(CHECKS[n]),
                               assert_details=CHECKS[n]))


def sheet_meta(name, desc, df, coldefs, unit, tests, sources, notes):
    missing = [c for c in df.columns if c not in coldefs]
    assert not missing, f"undefined columns in {name}: {missing}"
    return dict(name=name, description=desc, n_rows=int(len(df)),
                columns=[dict(name=c, definition=coldefs[c]) for c in df.columns],
                unit=unit, tests=tests, sources=sources, notes=notes)


def readme_block(sheets):
    rows = []
    for sm_ in sheets:
        rows.append((f"Sheet: {sm_['name']}", sm_["description"]))
        rows.append(("  Rows", f"{sm_['n_rows']}"))
        rows.append(("  Independent unit", sm_["unit"]))
        if sm_["tests"]:
            rows.append(("  Tests", sm_["tests"]))
        for c in sm_["columns"]:
            rows.append((f"  Column: {c['name']}", c["definition"]))
        for note in sm_["notes"]:
            rows.append(("  Note", note))
    return rows


# ==============================================================================================
# Supplementary Data 1: human long-read DP140 detection by excitatory layer class
# ==============================================================================================
S1 = dict(
    qc=f"{FA}/M_fctx2_depth/data/fctx_shortread_percell_qc.csv",
    meta1=f"{A}/2026-06-12_server_analysis/fctx_results/09_FCtx1_meta_full.csv",
    pub=f"{A}/2026-04-27_results_inventory/human_FCtx_longread/barcodes_Dp140_FCtx1.txt",
    dmd1=f"{A}/2026-04-27_results_inventory/human_FCtx_longread/barcodes_DMD_FCtx1.txt",
    dmd2=f"{A}/2026-04-27_results_inventory/human_FCtx_longread/barcodes_DMD_FCtx2.txt",
    pb1=f"{N}/data/FCtx1_PB/FCtx1_PB_cells.tsv", ont1=f"{N}/data/FCtx1_combined/FCtx1_ONT_cells.tsv",
    pb2=f"{N}/data/FCtx2_PB/FCtx2_PB_cells.tsv", ont2=f"{N}/data/FCtx2_combined/FCtx2_ONT_cells.tsv",
    sub=f"{N}/data/subcluster/FCtx_L56_subclusters.csv",
    models=f"{A}/2026-09-27_r4_recompute/results/dp140_layer_umi_models.tsv",
    table=f"{A}/2026-09-27_r4_recompute/results/TableS_dp140_layer_umi.csv",
    contrasts=f"{FA}/audit/data/human_fctx1_population_contrasts_recalc.csv",
)
LAY = ["Ex_Neuron_L23", "Ex_Neuron_L4", "Ex_Neuron_L56"]
LABEL = {"Ex_Neuron_L23": "L2/3", "Ex_Neuron_L4": "L4", "Ex_Neuron_L56": "L5/6"}
qc = pd.read_csv(S1["qc"]); qc["cb"] = qc.cell.str.replace(r"-FCtx[12]$", "", regex=True)
m1 = pd.read_csv(S1["meta1"], index_col=0)
chkq = qc[qc["sample"] == "FCtx1"].set_index("cell")
assert (chkq.loc[m1.index, "celltype"].values == m1.celltype.values).all()
assert (chkq.loc[m1.index, "nCount_RNA"].values == m1.nCount_RNA.values).all()
pub = {l.strip().replace("-FCtx1", "") for l in open(S1["pub"]) if l.strip()}
assert len(pub) == 191


def rule_calls(path):
    c = pd.read_csv(path, sep="\t", dtype={"cb": str})
    return set(c.loc[(c.DP140_pos == 1) & (c.exact_barcode_reads > 0), "cb"])


CALLS = {("FCtx1", "PacBio, published calls"): pub, ("FCtx1", "PacBio, junction rule"): rule_calls(S1["pb1"]),
         ("FCtx1", "Nanopore, junction rule"): rule_calls(S1["ont1"]), ("FCtx2", "Nanopore, junction rule"): rule_calls(S1["ont2"]),
         ("FCtx2", "PacBio, junction rule"): rule_calls(S1["pb2"])}
assert [len(v) for v in CALLS.values()] == [191, 189, 327, 169, 11]
TERM = lambda ct: f'C(celltype, Treatment(reference="Ex_Neuron_L23"))[T.{ct}]'
models_saved = pd.read_csv(S1["models"], sep="\t")
table_saved = pd.read_csv(S1["table"])


def frame(donor, calls):
    d = qc[(qc["sample"] == donor) & qc.celltype.isin(LAY)].copy()
    d["dp140"] = d.cb.isin(calls).astype(int); d["log10_umi"] = np.log10(d.nCount_RNA); d["donor"] = donor
    return d


def glm(d, formula):
    f = smf.glm(formula, d, family=sm.families.Binomial()).fit()
    return f, f.conf_int()


rows1 = []
frames = {}
setups = [(k[0], k[1], frame(k[0], v)) for k, v in CALLS.items()]
pooled = pd.concat([frame("FCtx1", CALLS[("FCtx1", "Nanopore, junction rule")]), frame("FCtx2", CALLS[("FCtx2", "Nanopore, junction rule")])])
setups.append(("Both donors (donor as covariate)", "Nanopore, junction rule", pooled))
for donor, callset, d in setups:
    cov = " + C(donor)" if donor.startswith("Both") else ""
    fa, cia = glm(d, f'dp140 ~ C(celltype, Treatment(reference="Ex_Neuron_L23")) + log10_umi{cov}')
    fu, ciu = glm(d, f'dp140 ~ C(celltype, Treatment(reference="Ex_Neuron_L23")){cov}')
    # agreement with the saved model table of Analysis/2026-09-27_r4_recompute (all terms, both models)
    sd_ = "both (donor covariate)" if donor.startswith("Both") else donor
    for f, model in [(fa, "adjusted"), (fu, "unadjusted")]:
        s = models_saved[(models_saved.donor == sd_) & (models_saved.calls == callset) & (models_saved.model == model)].set_index("term")
        for t in f.params.index:
            assert abs(np.exp(f.params[t]) - s.loc[t, "OR"]) < 1e-8 * max(1, s.loc[t, "OR"]) and abs(f.pvalues[t] - s.loc[t, "wald_p"]) <= 1e-8 * max(1e-300, s.loc[t, "wald_p"]) + 1e-15, (donor, callset, model, t)
    k = [int(d.loc[d.celltype == ct, "dp140"].sum()) for ct in LAY]; n = [int((d.celltype == ct).sum()) for ct in LAY]
    z, p_ca = ca_trend(k, n) if not donor.startswith("Both") else (np.nan, np.nan)
    npos = int(d.dp140.sum())
    for ct in LAY:
        s = d[d.celltype == ct]
        r = {"Donor": donor, "Long-read calls": callset, "Layer class": LABEL[ct], "Nuclei (n)": len(s),
             "DP140+ nuclei (n)": int(s.dp140.sum()), "DP140+ (%)": 100 * s.dp140.mean(),
             "Median short-read UMI count": float(np.median(s.nCount_RNA))}
        if ct != "Ex_Neuron_L23":
            t = TERM(ct)
            r.update({"Unadjusted OR vs L2/3": np.exp(fu.params[t]), "Unadjusted OR 95% CI lower": np.exp(ciu.loc[t, 0]),
                      "Unadjusted OR 95% CI upper": np.exp(ciu.loc[t, 1]), "Unadjusted OR p": fu.pvalues[t],
                      "UMI-adjusted OR vs L2/3": np.exp(fa.params[t]), "UMI-adjusted OR 95% CI lower": np.exp(cia.loc[t, 0]),
                      "UMI-adjusted OR 95% CI upper": np.exp(cia.loc[t, 1]), "UMI-adjusted OR p": fa.pvalues[t]})
        r.update({"OR per log10 UMI count (adjusted model)": np.exp(fa.params["log10_umi"]),
                  "log10 UMI count p (adjusted model)": fa.pvalues["log10_umi"],
                  "Cochran–Armitage trend p across the three layers": p_ca})
        notes = []
        if ct == "Ex_Neuron_L23": notes.append("Reference class of the odds ratios")
        if npos < 20: notes.append("Descriptive only (fewer than 20 DP140+ nuclei)")
        if donor.startswith("Both"): notes.append("Logistic models include donor as a categorical covariate; the trend test is per donor and not given for the pooled rows")
        r["Note"] = "; ".join(notes)
        rows1.append(r)
L1 = pd.DataFrame(rows1)
L1cols = ["Donor", "Long-read calls", "Layer class", "Nuclei (n)", "DP140+ nuclei (n)", "DP140+ (%)", "Median short-read UMI count",
          "Unadjusted OR vs L2/3", "Unadjusted OR 95% CI lower", "Unadjusted OR 95% CI upper", "Unadjusted OR p",
          "UMI-adjusted OR vs L2/3", "UMI-adjusted OR 95% CI lower", "UMI-adjusted OR 95% CI upper", "UMI-adjusted OR p",
          "OR per log10 UMI count (adjusted model)", "log10 UMI count p (adjusted model)",
          "Cochran–Armitage trend p across the three layers", "Note"]
L1 = L1[L1cols]
assert len(L1) == 18
# agreement with the proposed table (Manuscript/Tables/TableS5 is a byte copy of it)
assert (L1["Nuclei (n)"].values == table_saved.nuclei.values).all() and (L1["DP140+ nuclei (n)"].values == table_saved.dp140_pos.values).all()
assert np.allclose(L1["Median short-read UMI count"].values, table_saved.median_UMI.values)
assert open(S1["table"]).read() == open(f"{ROOT}/Manuscript/Tables/TableS5_dp140_layer_umi.csv").read()


def L1row(donor, calls, layer):
    return L1[(L1.Donor == donor) & (L1["Long-read calls"] == calls) & (L1["Layer class"] == layer)].iloc[0]


r = L1row("FCtx1", "PacBio, published calls", "L5/6")
chk(1, "FCtx1 PacBio published L5/6 UMI-adjusted OR", r["UMI-adjusted OR vs L2/3"], 4.15, "odds ratio on the published FCtx1 PacBio calls was 4.15 (p=1.3×10⁻⁷)", dec=2)
chk(1, "same, p", r["UMI-adjusted OR p"], 1.3e-7, "was 4.15 (p=1.3×10⁻⁷)", sig=2)
chk(1, "same, unadjusted OR", r["Unadjusted OR vs L2/3"], 4.29, "調整なしの 4.29（p=4.5×10⁻⁸）", src="spec", dec=2)
chk(1, "same, unadjusted p", r["Unadjusted OR p"], 4.5e-8, "4.29（p=4.5×10⁻⁸）", src="spec", sig=2)
r4 = L1row("FCtx1", "PacBio, published calls", "L4")
chk(1, "FCtx1 PacBio published L4 adjusted OR", r4["UMI-adjusted OR vs L2/3"], 2.79, "オッズ比 2.79 と 4.15（p=7.8×10⁻⁶ と 1.3×10⁻⁷）", src="spec", dec=2)
chk(1, "same, p", r4["UMI-adjusted OR p"], 7.8e-6, "（p=7.8×10⁻⁶ と 1.3×10⁻⁷）", src="spec", sig=2)
for lay, v in zip(["L2/3", "L4", "L5/6"], [30589, 28867, 34104]):
    chk(1, f"median UMI FCtx1 PacBio published {lay}", round(L1row("FCtx1", "PacBio, published calls", lay)["Median short-read UMI count"]), v,
        "UMI の中央値 30,589、28,867、34,104", src="spec")
for calls, don, v in [("PacBio, published calls", "FCtx1", 4.15), ("PacBio, junction rule", "FCtx1", 3.85), ("Nanopore, junction rule", "FCtx1", 2.60),
                      ("Nanopore, junction rule", "FCtx2", 2.77), ("Nanopore, junction rule", "Both donors (donor as covariate)", 2.71)]:
    if v == 4.15: continue
    chk(1, f"L5/6 adjusted OR {don} {calls}", L1row(don, calls, "L5/6")["UMI-adjusted OR vs L2/3"], v, "L5/6 の調整オッズ比 3.85、2.60、2.77、2.71", src="spec", dec=2)
rb = L1row("Both donors (donor as covariate)", "Nanopore, junction rule", "L5/6")
chk(1, "pooled Nanopore L5/6 adjusted CI lower", rb["UMI-adjusted OR 95% CI lower"], 1.84, "信頼区間 1.84 to 4.00", src="spec", dec=2)
chk(1, "pooled Nanopore L5/6 adjusted CI upper", rb["UMI-adjusted OR 95% CI upper"], 4.00, "信頼区間 1.84 to 4.00", src="spec", dec=2)
for don, calls, lays, snip, src in [
        ("FCtx1", "PacBio, published calls", [3.9, 9.7, 14.7], "detection rose from 3.9% in Ex_Neuron_L23 through 9.7% in Ex_Neuron_L4 to 14.7% in Ex_Neuron_L56 (27 of 184", "ms"),
        ("FCtx1", "PacBio, junction rule", [4.0, 9.7, 14.1], "with layer rates of 4.0%, 9.7%, and 14.1%", "ms"),
        ("FCtx2", "Nanopore, junction rule", [4.0, 9.4, 9.9], "the Nanopore layer rates were 4.0%, 9.4%, and 9.9%", "ms")]:
    for lay, v in zip(["L2/3", "L4", "L5/6"], lays):
        chk(1, f"rate {don} {calls} {lay}", L1row(don, calls, lay)["DP140+ (%)"], v, snip, src=src, dec=1)
for don, dens, snip in [("FCtx1", [985, 464, 184], "Figure 1C の分母 985, 464, and 184 (FCtx1)"), ("FCtx2", [1661, 555, 71], "1,661, 555, and 71 (FCtx2)")]:
    for lay, v in zip(["L2/3", "L4", "L5/6"], dens):
        chk(1, f"denominator {don} {lay}", int(L1row(don, "Nanopore, junction rule", lay)["Nuclei (n)"]), v, snip, src="spec")
for don, calls, ks, snip in [("FCtx1", "Nanopore, junction rule", [77, 71, 34], "77, 71, and 34 (FCtx1 Nanopore)"),
                             ("FCtx1", "PacBio, junction rule", [39, 45, 26], "39, 45, and 26 (FCtx1 PacBio)"),
                             ("FCtx2", "Nanopore, junction rule", [66, 52, 7], "66, 52, and 7 (FCtx2 Nanopore)"),
                             ("FCtx2", "PacBio, junction rule", [2, 4, 1], "2, 4, and 1 (FCtx2 PacBio)")]:
    for lay, v in zip(["L2/3", "L4", "L5/6"], ks):
        chk(1, f"DP140+ {don} {calls} {lay}", int(L1row(don, calls, lay)["DP140+ nuclei (n)"]), v, snip, src="spec")
chk(1, "FCtx2 Nanopore layer trend p", L1row("FCtx2", "Nanopore, junction rule", "L2/3")["Cochran–Armitage trend p across the three layers"], 9.4e-7,
    "(Cochran–Armitage p=9.4×10⁻⁷; Figure 1C)", sig=2)
chk(1, "FCtx1 PacBio published layer trend p", L1row("FCtx1", "PacBio, published calls", "L2/3")["Cochran–Armitage trend p across the three layers"], 7.7e-10,
    "while only the DP140 first exon rises (3.9%, 9.7%, 14.7%; nuclei as the unit and descriptive of this donor; p=7.7×10⁻¹⁰)", sig=2)

# ---- sheet 2: published DMD-positive list, Nanopore rates (L3-4)
dmd_rows = []
for donor, path in [("FCtx1", S1["dmd1"]), ("FCtx2", S1["dmd2"])]:
    dmd = {l.strip() for l in open(path) if l.strip()}
    calls = CALLS[(donor, "Nanopore, junction rule")]
    d = qc[(qc["sample"] == donor) & qc.celltype.isin(LAY)]
    ks, ns = [], []
    for ct in LAY:
        cs = d.loc[(d.celltype == ct) & d.cb.isin(dmd), "cb"]
        ks.append(int(cs.isin(calls).sum())); ns.append(len(cs))
    z, p = ca_trend(ks, ns)
    for ct, k_, n_ in zip(LAY, ks, ns):
        dmd_rows.append({"Donor": donor, "Layer class": LABEL[ct], "Nuclei on the published DMD-positive list (n)": n_,
                         "DP140+ nuclei on Nanopore (n)": k_, "DP140+ (%)": 100 * k_ / n_,
                         "Cochran–Armitage z (donor)": z, "Cochran–Armitage two-sided p (donor)": p})
D1b = pd.DataFrame(dmd_rows)
f1 = D1b[D1b.Donor == "FCtx1"]; f2 = D1b[D1b.Donor == "FCtx2"]
for col, vals, snip, src in [("Nuclei on the published DMD-positive list (n)", [601, 269, 117], "L2/3 64 of 601 (10.6%), L4 58 of 269 (21.6%), and L5/6 30 of 117 (25.6%)", "spec"),
                             ("DP140+ nuclei on Nanopore (n)", [64, 58, 30], "L2/3 64 of 601 (10.6%), L4 58 of 269 (21.6%), and L5/6 30 of 117 (25.6%)", "spec")]:
    for v, g in zip(vals, f1[col]): chk(1, f"DMD+ list FCtx1 {col}", int(g), v, snip, src=src)
for v, g in zip([10.6, 21.6, 25.6], f1["DP140+ (%)"]):
    chk(1, "DMD+ list FCtx1 rate", g, v, "the Nanopore layer rates were 10.6%, 21.6%, and 25.6%", dec=1)
chk(1, "DMD+ list FCtx1 trend p", f1["Cochran–Armitage two-sided p (donor)"].iloc[0], 3e-7, "25.6% (p=3×10⁻⁷; Supplementary Data 1)", sig=1)
chk(1, "DMD+ list FCtx1 trend z", f1["Cochran–Armitage z (donor)"].iloc[0], 5.12, "z=5.12、p=3.0×10⁻⁷", src="G1", dec=2)
for v, g in zip(["15/315", "14/113", "1/17"], [f"{a}/{b}" for a, b in zip(f2["DP140+ nuclei on Nanopore (n)"], f2["Nuclei on the published DMD-positive list (n)"])]):
    chk(1, "DMD+ list FCtx2 counts", g, v, "（15/315、14/113、1/17）、z=2.11、p=0.035", src="G1")
chk(1, "DMD+ list FCtx2 trend p", f2["Cochran–Armitage two-sided p (donor)"].iloc[0], 0.035, "z=2.11、p=0.035", src="G1", sig=2)
# check item 16 (data_requests.md): the FCtx2 rates and z of the same procedure
for v, g in zip([4.8, 12.4, 5.9], f2["DP140+ (%)"]):
    chk(1, "DMD+ list FCtx2 rate (handoff 16)", g, v, "FCtx2: 15 of 315 (4.8%)、14 of 113 (12.4%)、1 of 17 (5.9%)、z=2.11、p=0.035", src="fda", dec=1)
chk(1, "DMD+ list FCtx2 trend z (handoff 16)", f2["Cochran–Armitage z (donor)"].iloc[0], 2.11, "FCtx2: 15 of 315 (4.8%)、14 of 113 (12.4%)、1 of 17 (5.9%)、z=2.11、p=0.035", src="fda", dec=2)
for v, g in zip([64, 58, 30], f1["DP140+ nuclei on Nanopore (n)"]):
    chk(1, "DMD+ list FCtx1 counts (handoff 16)", int(g), v, "FCtx1: L2/3 64 of 601 (10.6%)、L4 58 of 269 (21.6%)、L5/6 30 of 117 (25.6%)、両側 Cochran–Armitage 傾向検定 z=5.12、p=3×10⁻⁷", src="fda")

# ---- sheet 3: two-group contrasts (L3-1, L3-2, L3-3)
contr = []


def add_contrast(name, donor, calls, g1, a, n1, g2, c, n2, note=""):
    orr, lo, hi = woolf(a, n1 - a, c, n2 - c)
    _, p = stats.fisher_exact([[a, n1 - a], [c, n2 - c]], alternative="two-sided")
    contr.append({"Contrast": name, "Donor": donor, "Long-read calls": calls, "Group 1": g1, "Group 1 nuclei (n)": n1,
                  "Group 1 DP140+ (n)": a, "Group 1 DP140+ (%)": 100 * a / n1, "Group 2": g2, "Group 2 nuclei (n)": n2,
                  "Group 2 DP140+ (n)": c, "Group 2 DP140+ (%)": 100 * c / n2, "Rate ratio (group 1 / group 2)": (a / n1) / (c / n2) if c else np.nan,
                  "Odds ratio (sample, ad/bc)": orr if np.isfinite(orr) else np.nan, "Woolf 95% CI lower": lo, "Woolf 95% CI upper": hi,
                  "Fisher exact two-sided p": p, "Note": note})


# L3-3: HTR2C+ Ex_Neuron_L56 vs every other FCtx1 nucleus, published PacBio calls (09_FCtx1_meta_full: is_DP140, HTR2C_pos)
m1["pubcall"] = [c.split("-")[0] in pub for c in m1.index]
# the meta table's is_DP140 flag carries one nucleus more (192) than the published list (191): TCCGATCCAGGAGGTT, an
# Ex_Neuron_L4, HTR2C- nucleus. The manuscript counts (191; 15 of 80 and 176 of 7,975) are those of the published list.
extra = m1.index[m1.is_DP140.astype(bool) & ~m1.pubcall]
assert m1.pubcall.sum() == 191 and list(extra) == ["TCCGATCCAGGAGGTT-FCtx1"] and not (m1.pubcall & ~m1.is_DP140.astype(bool)).any()
h = (m1.celltype == "Ex_Neuron_L56") & m1.HTR2C_pos.astype(bool)
add_contrast("HTR2C+ Ex_Neuron_L56 vs every other nucleus", "FCtx1", "PacBio, published calls", "HTR2C+ Ex_Neuron_L56 nuclei",
             int((h & m1.pubcall).sum()), int(h.sum()), "All other FCtx1 nuclei", int((~h & m1.pubcall).sum()), int((~h).sum()),
             "HTR2C+ is at least one short-read HTR2C count")
cc = pd.read_csv(S1["contrasts"]).set_index("contrast").loc["HTR2Cpos_Ex_Neuron_L56_vs_every_other_nucleus"]
x = contr[-1]
assert json.loads(cc.table_rows_case_then_complement) == [[x["Group 1 DP140+ (n)"], x["Group 1 nuclei (n)"] - x["Group 1 DP140+ (n)"]], [x["Group 2 DP140+ (n)"], x["Group 2 nuclei (n)"] - x["Group 2 DP140+ (n)"]]]
assert abs(cc.rate_fold - x["Rate ratio (group 1 / group 2)"]) < 1e-12 and abs(cc.Fisher_two_sided_p - x["Fisher exact two-sided p"]) < 1e-18
chk(1, "HTR2C+ L5/6 counts", f"{x['Group 1 DP140+ (n)']} of {x['Group 1 nuclei (n)']}", "15 of 80", "Ex_Neuron_L56 18.8% of HTR2C+ nuclei, 15 of 80")
chk(1, "HTR2C+ L5/6 rate", x["Group 1 DP140+ (%)"], 18.8, "Ex_Neuron_L56 18.8% of HTR2C+ nuclei", dec=1)
chk(1, "HTR2C+ L5/6 rate ratio", x["Rate ratio (group 1 / group 2)"], 8.5, "The 18.8% among HTR2C+ L5/6 nuclei is 8.5-fold the rate in all other nuclei (p=4.2×10⁻¹⁰)", dec=1)
chk(1, "HTR2C+ L5/6 Fisher p", x["Fisher exact two-sided p"], 4.2e-10, "8.5-fold the rate in all other nuclei (p=4.2×10⁻¹⁰)", sig=2)
chk(1, "other nuclei counts", f"{x['Group 2 DP140+ (n)']} of {x['Group 2 nuclei (n)']:,}", "176 of 7,975", "(176 of 7,975, 2.2%", src="G1")
# check item 15 (data_requests.md): the row moved out of the Figure S5C legend
chk(1, "other nuclei rate (handoff 15)", x["Group 2 DP140+ (%)"], 2.2, "それ以外の全 FCtx1 核 176 of 7,975 (2.2%)", src="fda", dec=1)
chk(1, "HTR2C+ L5/6 counts (handoff 15)", f"{x['Group 1 DP140+ (n)']} of {x['Group 1 nuclei (n)']} ({x['Group 1 DP140+ (%)']:.1f}%)", "15 of 80 (18.8%)", "HTR2C 陽性の Ex_Neuron_L56 核 15 of 80 (18.8%)", src="fda")
chk(1, "HTR2C+ L5/6 rate ratio, not an odds ratio (handoff 15)", x["Rate ratio (group 1 / group 2)"], 8.5, "率の比 8.5（オッズ比ではない）", src="fda", dec=1)
chk(1, "HTR2C+ L5/6 Fisher p (handoff 15)", x["Fisher exact two-sided p"], 4.2e-10, "両側 Fisher の正確確率検定 p=4.2×10⁻¹⁰", src="fda", sig=2)
assert round(x["Odds ratio (sample, ad/bc)"], 1) != 8.5      # the 8.5 is the rate ratio column, not the odds ratio column
# L3-1: excitatory vs inhibitory, Nanopore junction rule, per donor (final annotation; identical for Ex/In under the per-barcode one, L6)
for donor in ["FCtx1", "FCtx2"]:
    d = qc[qc["sample"] == donor]; calls = CALLS[(donor, "Nanopore, junction rule")]
    ex = d.celltype.str.startswith("Ex_"); inh = d.celltype.str.startswith("In_")
    add_contrast("Excitatory vs inhibitory neurons", donor, "Nanopore, junction rule", "Excitatory nuclei (Ex_*)",
                 int(d.loc[ex, "cb"].isin(calls).sum()), int(ex.sum()), "Inhibitory nuclei (In_*)", int(d.loc[inh, "cb"].isin(calls).sum()), int(inh.sum()))
e1, e2 = contr[-2], contr[-1]
chk(1, "Ex vs In FCtx1 counts", f"{e1['Group 1 DP140+ (n)']}/{e1['Group 1 nuclei (n)']:,} {e1['Group 2 DP140+ (n)']}/{e1['Group 2 nuclei (n)']:,}", "182/1,633 44/1,333",
    "興奮性 182/1,633 対 抑制性 44/1,333", src="G1")
chk(1, "Ex vs In FCtx2 counts", f"{e2['Group 1 DP140+ (n)']}/{e2['Group 1 nuclei (n)']:,} {e2['Group 2 DP140+ (n)']}/{e2['Group 2 nuclei (n)']:,}", "125/2,287 36/1,510",
    "FCtx2 は 125/2,287 対 36/1,510", src="G1")
chk(1, "Ex vs In FCtx1 OR", e1["Odds ratio (sample, ad/bc)"], 3.67, "odds ratio 3.67, p=9.5×10⁻¹⁷ in FCtx1", dec=2)
chk(1, "Ex vs In FCtx1 p", e1["Fisher exact two-sided p"], 9.5e-17, "odds ratio 3.67, p=9.5×10⁻¹⁷ in FCtx1", sig=2)
chk(1, "Ex vs In FCtx2 OR", e2["Odds ratio (sample, ad/bc)"], 2.37, "2.37, p=2.2×10⁻⁶ in FCtx2", dec=2)
chk(1, "Ex vs In FCtx2 p", e2["Fisher exact two-sided p"], 2.2e-6, "2.37, p=2.2×10⁻⁶ in FCtx2", sig=2)
chk(1, "Ex vs In FCtx1 Woolf CI", f"{e1['Woolf 95% CI lower']:.2f}-{e1['Woolf 95% CI upper']:.2f}", "2.62-5.15", "Woolf の 95% CI は 2.62–5.15 と 1.62–3.45", src="G1")
chk(1, "Ex vs In FCtx2 Woolf CI", f"{e2['Woolf 95% CI lower']:.2f}-{e2['Woolf 95% CI upper']:.2f}", "1.62-3.45", "Woolf の 95% CI は 2.62–5.15 と 1.62–3.45", src="G1")
# L3-2: sub-clusters 0+2 (NP-like, IT-like) vs 1+3+4 within Ex_Neuron_L56, per donor and platform
sub = pd.read_csv(S1["sub"]); sub["cb"] = sub.cell.str.split("-").str[0]
assert len(sub) == 255
for donor, plat, calls in [("FCtx1", "Nanopore, junction rule", CALLS[("FCtx1", "Nanopore, junction rule")]),
                           ("FCtx1", "PacBio, junction rule", CALLS[("FCtx1", "PacBio, junction rule")]),
                           ("FCtx2", "Nanopore, junction rule", CALLS[("FCtx2", "Nanopore, junction rule")]),
                           ("FCtx2", "PacBio, junction rule", CALLS[("FCtx2", "PacBio, junction rule")])]:
    s = sub[sub["sample"] == donor]; tgt = s.seurat_clusters.isin([0, 2])
    note = "Descriptive only (fewer than 20 DP140+ nuclei); the odds ratio and interval are not estimable with a zero cell" if donor == "FCtx2" and plat.startswith("PacBio") else ""
    add_contrast("Ex_Neuron_L56 sub-clusters 0+2 vs 1+3+4", donor, plat, "Sub-clusters 0 and 2 (NP-like, IT-like)",
                 int(s.loc[tgt, "cb"].isin(calls).sum()), int(tgt.sum()), "Sub-clusters 1, 3, and 4", int(s.loc[~tgt, "cb"].isin(calls).sum()), int((~tgt).sum()), note)
s1n, s1p, s2n, s2p = contr[-4:]
chk(1, "sub FCtx1 Nanopore counts", f"{s1n['Group 1 DP140+ (n)']} of {s1n['Group 1 nuclei (n)']} against {s1n['Group 2 DP140+ (n)']} of {s1n['Group 2 nuclei (n)']}", "27 of 104 against 7 of 80",
    "DP140+ nuclei are 27 of 104 against 7 of 80 on FCtx1 Nanopore")
chk(1, "sub FCtx1 Nanopore OR", s1n["Odds ratio (sample, ad/bc)"], 3.66, "the odds ratio was 3.66 (p=0.0036) on Nanopore", dec=2)
chk(1, "sub FCtx1 Nanopore p", s1n["Fisher exact two-sided p"], 0.0036, "the odds ratio was 3.66 (p=0.0036) on Nanopore", sig=2)
chk(1, "sub FCtx1 PacBio OR", s1p["Odds ratio (sample, ad/bc)"], 5.10, "and 5.10 (p=0.0023) on PacBio", dec=2)
chk(1, "sub FCtx1 PacBio p", s1p["Fisher exact two-sided p"], 0.0023, "and 5.10 (p=0.0023) on PacBio", sig=2)
chk(1, "sub FCtx2 Nanopore OR", s2n["Odds ratio (sample, ad/bc)"], 6.80, "(odds ratio 6.80, 0.77 to 59.75, p=0.11; Figure S7B)", dec=2)
chk(1, "sub FCtx2 Nanopore Woolf lower", s2n["Woolf 95% CI lower"], 0.77, "(odds ratio 6.80, 0.77 to 59.75, p=0.11; Figure S7B)", dec=2)
chk(1, "sub FCtx2 Nanopore Woolf upper", s2n["Woolf 95% CI upper"], 59.75, "(odds ratio 6.80, 0.77 to 59.75, p=0.11; Figure S7B)", dec=2)
chk(1, "sub FCtx2 Nanopore p", s2n["Fisher exact two-sided p"], 0.11, "(odds ratio 6.80, 0.77 to 59.75, p=0.11; Figure S7B)", sig=2)
chk(1, "sub FCtx2 PacBio counts", f"{s2p['Group 1 DP140+ (n)']}/{s2p['Group 2 DP140+ (n)']}", "1/0", "FCtx2 PacBio has one positive nucleus in the two sub-clusters and none in the remainder")
C1 = pd.DataFrame(contr)
x_htr = contr[0]
assert x_htr["Contrast"] == "HTR2C+ Ex_Neuron_L56 vs every other nucleus"

coldef1a = {
    "Donor": "FCtx1 or FCtx2 (adult human frontal cortex donors of the source study), or both donors with the donor as a categorical covariate",
    "Long-read calls": "DP140 call set. PacBio, published calls: the source study's DP140+ barcode list (191 FCtx1 nuclei). Junction rule: a primary alignment crossing the RefSeq junction into the unique DP140 first exon with an exact-match cell barcode (this study)",
    "Layer class": "Excitatory layer class of the short-read annotation: L2/3 (Ex_Neuron_L23), L4 (Ex_Neuron_L4), L5/6 (Ex_Neuron_L56)",
    "Nuclei (n)": "Nuclei of the layer class (denominator)",
    "DP140+ nuclei (n)": "Nuclei with a DP140 call",
    "DP140+ (%)": "DP140+ nuclei / nuclei × 100",
    "Median short-read UMI count": "Median short-read UMI count (nCount_RNA) of the nuclei of the layer class",
    "Unadjusted OR vs L2/3": "Odds ratio of DP140 detection against L2/3 from the logistic model with layer class only (and donor for the pooled rows)",
    "Unadjusted OR 95% CI lower": "Lower bound of the Wald 95% confidence interval of the unadjusted odds ratio",
    "Unadjusted OR 95% CI upper": "Upper bound of the Wald 95% confidence interval of the unadjusted odds ratio",
    "Unadjusted OR p": "Two-sided Wald p of the unadjusted odds ratio",
    "UMI-adjusted OR vs L2/3": "Odds ratio against L2/3 from the logistic model with layer class and log10 short-read UMI count (and donor for the pooled rows)",
    "UMI-adjusted OR 95% CI lower": "Lower bound of the Wald 95% confidence interval of the UMI-adjusted odds ratio",
    "UMI-adjusted OR 95% CI upper": "Upper bound of the Wald 95% confidence interval of the UMI-adjusted odds ratio",
    "UMI-adjusted OR p": "Two-sided Wald p of the UMI-adjusted odds ratio",
    "OR per log10 UMI count (adjusted model)": "Odds ratio per one log10 unit of short-read UMI count in the adjusted model (same value on the three rows of a model)",
    "log10 UMI count p (adjusted model)": "Two-sided Wald p of the log10 UMI term",
    "Cochran–Armitage trend p across the three layers": "Two-sided Cochran–Armitage trend test of the three layer rates (scores 0, 1, 2; normal approximation; no continuity correction), per donor and call set; same value on the three rows",
    "Note": "Reference class, descriptive-only call sets, and the pooled model",
}
coldef1b = {
    "Donor": "FCtx1 or FCtx2",
    "Layer class": "Excitatory layer class (L2/3, L4, L5/6)",
    "Nuclei on the published DMD-positive list (n)": "Nuclei of the layer class on the source study's DMD-positive barcode list (window rule: any coverage of the DMD locus)",
    "DP140+ nuclei on Nanopore (n)": "Of these, nuclei with a Nanopore junction-rule DP140 call",
    "DP140+ (%)": "DP140+ nuclei / listed nuclei × 100",
    "Cochran–Armitage z (donor)": "z of the two-sided Cochran–Armitage trend test across the three layers within the donor (scores 0, 1, 2; no continuity correction); same value on the three rows of a donor",
    "Cochran–Armitage two-sided p (donor)": "Two-sided p of that trend test",
}
coldef1c = {
    "Contrast": "The comparison",
    "Donor": "FCtx1 or FCtx2",
    "Long-read calls": "DP140 call set (as in the Layer classes sheet)",
    "Group 1": "First group of nuclei", "Group 1 nuclei (n)": "Nuclei in group 1", "Group 1 DP140+ (n)": "DP140+ nuclei in group 1",
    "Group 1 DP140+ (%)": "Group 1 DP140+ / group 1 nuclei × 100",
    "Group 2": "Comparison group of nuclei", "Group 2 nuclei (n)": "Nuclei in group 2", "Group 2 DP140+ (n)": "DP140+ nuclei in group 2",
    "Group 2 DP140+ (%)": "Group 2 DP140+ / group 2 nuclei × 100",
    "Rate ratio (group 1 / group 2)": "Ratio of the two detection rates (not an odds ratio)",
    "Odds ratio (sample, ad/bc)": "Sample odds ratio of the 2×2 table (group × DP140 call)",
    "Woolf 95% CI lower": "Lower bound of the Woolf (log odds ratio Wald) 95% confidence interval; empty where a cell of the table is zero",
    "Woolf 95% CI upper": "Upper bound of the Woolf 95% confidence interval; empty where a cell of the table is zero",
    "Fisher exact two-sided p": "Two-sided Fisher's exact test of the 2×2 table",
    "Note": "Definitions and caveats",
}
sm1 = [
    sheet_meta("Layer classes", "DP140 detection by excitatory layer class for each donor and long-read call set, with the unadjusted and UMI-adjusted odds ratios against L2/3 (18 rows: six donor and call-set combinations × three layer classes).",
               L1, coldef1a, "Nucleus", "Logistic regression (statsmodels GLM, binomial family, logit link) of DP140 detection (0/1 per nucleus) on layer class (L2/3 reference), with or without log10 short-read UMI count, and with donor as a categorical covariate in the pooled model; Wald 95% intervals and two-sided Wald p. Cochran–Armitage trend test per donor and call set.",
               [S1["qc"], S1["meta1"], S1["pub"], S1["pb1"], S1["ont1"], S1["pb2"], S1["ont2"], S1["models"], S1["table"]],
               ["The rows of the junction-rule calls hold the denominators and DP140+ counts of Figure 1C; the FCtx1 PacBio published-call rows hold the rates of Figure S1C and Figure S2B.",
                f"The FCtx2 PacBio rows are descriptive only ({int(L1[(L1.Donor == 'FCtx2') & L1['Long-read calls'].str.startswith('PacBio')]['DP140+ nuclei (n)'].sum())} DP140+ nuclei in the three layer classes).",
                "Cell types are the final annotation of the source study; the per-barcode assignment used during processing differs from it in no excitatory nucleus (Supplementary Data 10)."]),
    sheet_meta("DMD-positive list", "DP140 detection on Nanopore by excitatory layer class among the nuclei on the source study's published DMD-positive list, per donor, with the Cochran–Armitage trend test.",
               D1b, coldef1b, "Nucleus", "Two-sided Cochran–Armitage trend test across the three layer classes within each donor (scores 0, 1, 2; normal approximation; no continuity correction).",
               [S1["qc"], S1["dmd1"], S1["dmd2"], S1["ont1"], S1["ont2"]],
               ["The denominators are the nuclei on the published DMD-positive list, that is, nuclei with long-read coverage anywhere in the DMD locus.",
                f"The FCtx2 DP140+ counts are small ({int(f2['DP140+ nuclei on Nanopore (n)'].sum())} in the three layers); the FCtx2 trend is descriptive."]),
    sheet_meta("Two-group contrasts", "Two-group comparisons of DP140 detection cited in the text and legends: HTR2C+ L5/6 nuclei against every other FCtx1 nucleus, excitatory against inhibitory neurons, and Ex_Neuron_L56 sub-clusters 0 and 2 against sub-clusters 1, 3, and 4, per donor and platform.",
               C1, coldef1c, "Nucleus", "Two-sided Fisher's exact test of each 2×2 table; sample odds ratio with the Woolf 95% interval; rate ratio.",
               [S1["meta1"], S1["pub"], S1["qc"], S1["ont1"], S1["ont2"], S1["pb1"], S1["pb2"], S1["sub"], S1["contrasts"]],
               [f"In the HTR2C+ L5/6 row (published PacBio calls of FCtx1; HTR2C+ is at least one short-read HTR2C count), the rate ratio {x_htr['Rate ratio (group 1 / group 2)']:.1f} is the DP140 detection rate of the HTR2C+ L5/6 nuclei ({x_htr['Group 1 DP140+ (%)']:.1f}%) divided by that of all other FCtx1 nuclei ({x_htr['Group 2 DP140+ (%)']:.1f}%).",
                f"The sample odds ratio of the same 2×2 table is {x_htr['Odds ratio (sample, ad/bc)']:.2f}; it is a different quantity from the rate ratio.",
                "The excitatory and inhibitory classes are the Ex_* and In_* types of the final annotation.",
                "Sub-clusters are the five clusters of the 255 Ex_Neuron_L56 nuclei re-clustered on their short-read profiles (Figure 1D); 0 is NP-like and 2 IT-like."]),
]
title1 = "DP140 detection by excitatory layer class, with and without adjustment for short-read UMI count, per donor and long-read call set"
readme1 = [("Title", title1)] + [("Sheets", "\n".join(f"{s['name']}: {s['description']}" for s in sm1))] + readme_block(sm1) + [
    ("Abbreviations", "CI, confidence interval; DMD, dystrophin gene; FCtx, frontal cortex donor; IT, intratelencephalic; NP, near-projecting; OR, odds ratio; UMI, unique molecular identifier."),
]
write_book(f"{OUTDIR}/Supplementary_Data_1.xlsx", readme1, [
    ("Layer classes", L1, {"Nuclei (n)": "int", "DP140+ nuclei (n)": "int", "DP140+ (%)": "d1", "Median short-read UMI count": "int",
                           **{c: "d2" for c in L1cols if "OR" in c and not c.endswith(" p") and "p (" not in c},
                           **{c: "gen" for c in L1cols if c.endswith(" p") or "p (adjusted" in c or "trend p" in c}}),
    ("DMD-positive list", D1b, {"Nuclei on the published DMD-positive list (n)": "int", "DP140+ nuclei on Nanopore (n)": "int", "DP140+ (%)": "d1",
                                "Cochran–Armitage z (donor)": "d2", "Cochran–Armitage two-sided p (donor)": "gen"}),
    ("Two-group contrasts", C1, {**{c: "int" for c in C1.columns if c.endswith("(n)")}, **{c: "d1" for c in C1.columns if c.endswith("(%)")},
                                 "Rate ratio (group 1 / group 2)": "d2", "Odds ratio (sample, ad/bc)": "d2", "Woolf 95% CI lower": "d2",
                                 "Woolf 95% CI upper": "d2", "Fisher exact two-sided p": "gen"}),
])
manifest_entry(1, title1, sm1, [
    "No value of the data sheets is copied from manuscript text; all are computed from the per-nucleus files.",
    "README definitions of the call sets and cell-type labels follow the Methods of the candidate manuscript."])

# ==============================================================================================
# Supplementary Data 2: cerebral organoid DP140 and HTR2C by cluster and stage, with the regional check
# Rebuilt on 2026-12-08 without 28126_D84 (excluded as non-telencephalic, 2026-12-08). The values
# come from the re-run of the analysis on the three remaining runs (Analysis/2026-12-07_organoid_D84_regional/
# F2_noD84) and are checked against a summary document of the reanalysis (not included) and against the
# independent tables written by the same re-run. The tables of the four-run analysis are left in place.
# ==============================================================================================
NOD = f"{A}/2026-12-07_organoid_D84_regional"
F2N = f"{NOD}/F2_noD84"
YC = os.environ["ORGANOID_JOINT_ROOT"] + "/results"   # joint processing of the six runs (03_development_organoids/organoid_regional_reanalysis/joint_six_runs/)
S2 = dict(cells=f"{F2N}/organoid_umap_coords.csv",
          cells_4runs=f"{FA}/L_panel_data/data/organoid_umap_coords.csv",
          anno=f"{F2N}/F2_final_annotation.csv",
          review=f"{F2N}/F2_noD84_cluster_review.csv",
          htr=f"{F2N}/L9_htr2c_by_cluster_stage.tsv",
          htr_script=f"{NOD}/scripts/rerun_noD84_step2.R",
          step1_script=f"{NOD}/scripts/rerun_noD84_step1.R",
          label_time=f"{F2N}/F2_celltype_DP140_by_time.csv",
          by_time=f"{F2N}/F2_DP140_by_timepoint.csv",
          fisher=f"{F2N}/F2_fisher_newbornN_deepPN.csv",
          cat_counts=f"{F2N}/F2_category_counts.csv",
          stage_det=f"{NOD}/results/stage_marker_detection.tsv",
          region_det=f"{YC}/region_marker_detection_by_sample.tsv",
          qc=f"{YC}/qc_summary.tsv",
          proj_cells=f"{NOD}/results/projection/query_cells_projection.tsv.gz",
          proj_frac=f"{NOD}/results/projection/A_region_by_sample.tsv",
          proj_genes=f"{NOD}/results/projection/genes_used.tsv",
          proj_log=f"{NOD}/logs/projection.log",
          proj_script=f"{NOD}/scripts/project_to_braun.py")
FACTS_CELLS = "21792_D89（2,321）、19101_D137（4,383）、21792_D145（6,588）の 13,292"
FACTS_FISHER = ("D137 16/479（3.3%）対 20/3,904（0.51%）OR 6.71（3.22–13.73）p=2.96×10⁻⁷", "D145 15/767（2.0%）対 18/5,821（0.31%）OR 6.43（3.00–13.57）p=1.17×10⁻⁶",
                "合算 31/1,246 対 38/9,725 OR 6.50（3.90–10.77）p=1.96×10⁻¹²", "前脳に投影された細胞だけ OR 6.09（3.54–10.53）")

org = pd.read_csv(S2["cells"])
chk(2, "cells of the analysis", len(org), 13292, FACTS_CELLS, src="facts")
org["pos"] = org.DP140_label.eq("DP140+"); org["iso"] = org.days.ne(89)
assert set(org.days) == {89, 137, 145} and not org.loc[~org.iso, "pos"].any()
STAGE = {89: "D89", 137: "D137", 145: "D145"}
RUN_OF = {89: "21792_D89", 137: "19101_D137", 145: "21792_D145"}
assert org.groupby("days")["sample"].nunique().eq(1).all()
for dday, n in [(89, 2321), (137, 4383), (145, 6588)]:
    chk(2, f"cells {RUN_OF[dday]}", int((org.days == dday).sum()), n, FACTS_CELLS, src="facts")
chk(2, "cells with isoform data", int(org.iso.sum()), 10971, "Iso-Seq のある細胞は D137＋D145 の 10,971", src="facts")
lab = org.groupby("seurat_clusters").celltype.unique()
assert all(len(v) == 1 for v in lab); lab = lab.map(lambda v: v[0])
CL = sorted(lab.index)
chk(2, "Seurat clusters", len(CL), 19, "19 クラスタ、18 の細胞型", src="facts")
chk(2, "cell types", int(org.celltype.nunique()), 18, "19 クラスタ、18 の細胞型", src="facts")
assert CL == list(range(19))
# the analysis keeps every cell of the three runs of the four-run object and their DP140 calls (same barcodes, same calls)
o4 = pd.read_csv(S2["cells_4runs"])
chk(2, "28126_D84 cells excluded", int((o4.days == 84).sum()), 9018, "28126_D84（SRR23933209、9,018 細胞）", src="facts")
_k = lambda d: set(zip(d.days, d.barcode.str.replace(r"_\d+$", "", regex=True), d.DP140_label))
assert _k(o4[o4.days != 84]) == _k(org), "cells or DP140 calls differ from the four-run object at D89, D137, D145"
# annotation table of the re-run: labels, categories and counts per cluster
an = pd.read_csv(S2["anno"]).set_index("cluster")
assert list(an.index) == CL and all(an.final_label[c] == lab[c] for c in CL)
cc = org.groupby("seurat_clusters").agg(n=("barcode", "size"), k=("pos", "sum"))
assert (cc.n == an.n).all() and (cc.k == an.n_DP140).all()
for dday in (89, 137, 145):
    assert (org[org.days == dday].groupby("seurat_clusters").size().reindex(CL, fill_value=0) == an[f"n_D{dday}"]).all()
assert all(org[org.seurat_clusters == c].cell_category.eq(an.category[c]).all() for c in CL)

# ---- sheet: Cells per category (categories of the annotation table, in the order of their lowest cluster)
CATS = []
for c in CL:
    if an.category[c] not in [k for k, _ in CATS]:
        CATS.append((an.category[c], [x for x in CL if an.category[x] == an.category[c]]))
catrows = []
for nm, cl in CATS + [("All cells", CL)]:
    m = org.seurat_clusters.isin(cl)
    catrows.append({"Broad category": nm, "Seurat clusters": ", ".join(str(c) for c in cl) if len(cl) < len(CL) else f"0–{CL[-1]}",
                    "Cell types": "; ".join(sorted(set(lab[c] for c in cl), key=str.lower)) if len(cl) < len(CL) else "",
                    "Cells, all three runs (n)": int(m.sum()), "Cells with isoform data (n)": int((m & org.iso).sum()),
                    "DP140+ cells (n)": int((m & org.pos).sum())})
C2a = pd.DataFrame(catrows)
ccn = pd.read_csv(S2["cat_counts"])       # cell_category x final_celltype counts written by the re-run
assert int(ccn.n_cells.sum()) == len(org)
for nm, cl in CATS:
    assert int(ccn[ccn.cell_category == nm].n_cells.sum()) == int(C2a.set_index("Broad category").loc[nm, "Cells, all three runs (n)"]), nm
cg = C2a.set_index("Broad category")
chk(2, "all cells with isoform data", int(cg.loc["All cells", "Cells with isoform data (n)"]), 10971, "Dp140 陽性: 69/10,971（0.63%）", src="facts")
chk(2, "all DP140+", int(cg.loc["All cells", "DP140+ cells (n)"]), 69, "Dp140 陽性: 69/10,971（0.63%）", src="facts")
chk(2, "DP140+ rate, all cells with isoform data", 100 * 69 / int(cg.loc["All cells", "Cells with isoform data (n)"]), 0.63, "Dp140 陽性: 69/10,971（0.63%）", src="facts", dec=2)

# ---- sheet: DP140 by cluster and stage
drows = []
def dprow(rowtype, cl, clname, stage, m):
    n = int(m.sum()); ni = int((m & org.iso).sum()); k = int((m & org.pos).sum())
    no_iso = (ni == 0)
    note = "" if not no_iso else ("No cell of the cluster at this stage" if n == 0 else "No isoform measurement at D89 (21792_D89 run)")
    drows.append({"Row type": rowtype, "Seurat cluster": cl, "Cell type": clname, "Stage": stage, "Cells (n)": n,
                  "Cells with isoform data (n)": ni, "DP140+ cells (n)": (np.nan if no_iso else k),
                  "DP140+ (% of cells with isoform data)": (np.nan if no_iso else 100 * k / ni), "Note": note})
for cl in CL:
    for dday in (89, 137, 145):
        dprow("Cluster × stage", cl, lab[cl], STAGE[dday], (org.seurat_clusters == cl) & (org.days == dday))
    dprow("Cluster, profiled stages pooled", cl, lab[cl], "D137, D145", (org.seurat_clusters == cl) & org.iso)
for dday in (89, 137, 145):
    dprow("All clusters × stage", np.nan, "All cells", STAGE[dday], org.days == dday)
dprow("All clusters, profiled stages pooled", np.nan, "All cells", "D137, D145", org.iso)
D2 = pd.DataFrame(drows)
g = lambda rt, cl, st: D2[(D2["Row type"] == rt) & ((D2["Seurat cluster"] == cl) if cl is not None else D2["Seurat cluster"].isna()) & (D2.Stage == st)].iloc[0]
for st, k, n, snip in [("D137", 36, 4383, "D137 36/4,383（0.82%"), ("D145", 33, 6588, "D145 33/6,588（0.50%）")]:
    r = g("All clusters × stage", None, st)
    chk(2, f"stage {st}", f"{int(r['DP140+ cells (n)'])}/{int(r['Cells with isoform data (n)'])}", f"{k}/{n}", snip, src="facts")
    chk(2, f"stage {st} rate", r["DP140+ (% of cells with isoform data)"], float(snip.split("（")[1].rstrip("%）")), snip, src="facts", dec=2)
bt = pd.read_csv(S2["by_time"]).set_index("days")
for dday in (137, 145):
    r = g("All clusters × stage", None, STAGE[dday])
    assert (int(r["Cells with isoform data (n)"]), int(r["DP140+ cells (n)"])) == (int(bt.n_isoform[dday]), int(bt.n_DP140[dday]))
assert int(bt.n_isoform[89]) == 0 and int(bt.n[89]) == 2321
for st, k, n, snip in [("D137", 16, 479, FACTS_FISHER[0]), ("D145", 15, 767, FACTS_FISHER[1])]:
    r = g("Cluster × stage", 1, st)
    chk(2, f"cluster 1 {st}", f"{int(r['DP140+ cells (n)'])}/{int(r['Cells with isoform data (n)'])}", f"{k}/{n}", snip, src="facts")
c1n = {STAGE[d]: int(g("Cluster × stage", 1, STAGE[d])["Cells (n)"]) for d in (89, 137, 145)}
chk(2, "cluster 1 cells", sum(c1n.values()), 1429, "n=1,429（D89 183、D137 479、D145 767）", src="facts")
chk(2, "cluster 1 cells per stage", f"{c1n['D89']} {c1n['D137']} {c1n['D145']}", "183 479 767", "n=1,429（D89 183、D137 479、D145 767）", src="facts")
chk(2, "cluster 1 label", lab[1], "NewbornN_DeepPN", "NewbornN_DeepPN（Seurat cluster 1）", src="facts")
r = g("Cluster, profiled stages pooled", 15, "D137, D145")
chk(2, "cluster 15 pooled", f"{int(r['DP140+ cells (n)'])} of {int(r['Cells with isoform data (n)'])}", "0 of 163", "Iso-Seq のある 163 細胞に陽性 0", src="facts")
chk(2, "cluster 15 cells", int(an.n[15]), 191, "PurkinjeLike_nonTel（cluster 15、191 細胞", src="facts")
chk(2, "cluster 15 label", lab[15], "PurkinjeLike_nonTel", "PurkinjeLike_nonTel（cluster 15、191 細胞", src="facts")
chk(2, "cluster 7 cells", int(an.n[7]), 748, "Mixed_nonTel（cluster 7、748 細胞）", src="facts")
pooled = D2[D2["Row type"] == "Cluster, profiled stages pooled"]
chk(2, "clusters with a DP140+ cell", int((pooled["DP140+ cells (n)"] > 0).sum()), 13, "陽性細胞があるのは 13 クラスタ", src="facts")
EMPTY = [(int(r["Seurat cluster"]), r.Stage) for _, r in D2[(D2["Row type"] == "Cluster × stage") & (D2["Cells (n)"] == 0)].iterrows()]

# ---- sheet: Cluster 1 vs other cells (Figure 2F; pooled and forebrain-projected rows as sensitivity rows)
frows = []
SUBSETS = [("D137", org.days == 137), ("D145", org.days == 145), ("D137 and D145 pooled", org.iso),
           ("D137 and D145 pooled, cells projected to the forebrain", org.iso & org.anterior.astype(bool))]
for nm, msk in SUBSETS:
    x = org[msk]; c1 = x.seurat_clusters.eq(1)
    a = int((c1 & x.pos).sum()); n1 = int(c1.sum()); c = int((~c1 & x.pos).sum()); n2 = int((~c1).sum())
    t = np.array([[a, n1 - a], [c, n2 - c]])
    orr_s, p = stats.fisher_exact(t, alternative="two-sided")
    cr = odds_ratio(t, kind="conditional"); ci = cr.confidence_interval(0.95)
    frows.append({"Stage or subset": nm, "NewbornN_DeepPN cells (n)": n1, "NewbornN_DeepPN DP140+ (n)": a, "NewbornN_DeepPN DP140+ (%)": 100 * a / n1,
                  "Other cells (n)": n2, "Other cells DP140+ (n)": c, "Other cells DP140+ (%)": 100 * c / n2,
                  "Odds ratio (sample, ad/bc)": orr_s, "Odds ratio (conditional maximum likelihood)": cr.statistic,
                  "Exact 95% CI lower (conditional)": ci.low, "Exact 95% CI upper (conditional)": ci.high, "Fisher exact two-sided p": p})
F2 = pd.DataFrame(frows).set_index("Stage or subset", drop=False)
# the re-run's own Fisher table (R fisher.test) and the facts file
fr = pd.read_csv(S2["fisher"])
fr.index = ["D137", "D145", "D137 and D145 pooled", "D137 and D145 pooled, cells projected to the forebrain"]
for nm in fr.index:
    assert (int(F2.loc[nm, "NewbornN_DeepPN DP140+ (n)"]), int(F2.loc[nm, "NewbornN_DeepPN cells (n)"]), int(F2.loc[nm, "Other cells DP140+ (n)"]), int(F2.loc[nm, "Other cells (n)"])) == \
           (int(fr.nb_pos[nm]), int(fr.nb_n[nm]), int(fr.rest_pos[nm]), int(fr.rest_n[nm])), nm
    assert abs(F2.loc[nm, "Odds ratio (conditional maximum likelihood)"] - fr.OR[nm]) <= 0.005 + 1e-9, nm
    assert abs(F2.loc[nm, "Exact 95% CI lower (conditional)"] - fr.CI_low[nm]) <= 0.01 and abs(F2.loc[nm, "Exact 95% CI upper (conditional)"] - fr.CI_high[nm]) <= 0.01, nm
    assert float(f"{F2.loc[nm, 'Fisher exact two-sided p']:.3g}") == float(fr.p[nm]), nm
for nm, snip, (k1, n1, k2, n2, r1, r2, o, lo, hi, p) in [
        ("D137", FACTS_FISHER[0], ("16", "479", "20", "3,904", 3.3, 0.51, 6.71, 3.22, 13.73, 2.96e-7)),
        ("D145", FACTS_FISHER[1], ("15", "767", "18", "5,821", 2.0, 0.31, 6.43, 3.00, 13.57, 1.17e-6))]:
    chk(2, f"{nm} counts", f"{int(F2.loc[nm, 'NewbornN_DeepPN DP140+ (n)'])}/{int(F2.loc[nm, 'NewbornN_DeepPN cells (n)'])} {int(F2.loc[nm, 'Other cells DP140+ (n)'])}/{int(F2.loc[nm, 'Other cells (n)']):,}", f"{k1}/{n1} {k2}/{n2}", snip, src="facts")
    chk(2, f"{nm} NewbornN_DeepPN rate", F2.loc[nm, "NewbornN_DeepPN DP140+ (%)"], r1, snip, src="facts", dec=1)
    chk(2, f"{nm} other rate", F2.loc[nm, "Other cells DP140+ (%)"], r2, snip, src="facts", dec=2)
    chk(2, f"{nm} OR (conditional)", F2.loc[nm, "Odds ratio (conditional maximum likelihood)"], o, snip, src="facts", dec=2)
    chk(2, f"{nm} CI", f"{F2.loc[nm, 'Exact 95% CI lower (conditional)']:.2f}-{F2.loc[nm, 'Exact 95% CI upper (conditional)']:.2f}", f"{lo:.2f}-{hi:.2f}", snip, src="facts")
    chk(2, f"{nm} p", F2.loc[nm, "Fisher exact two-sided p"], p, snip, src="facts", sig=3)
nm = "D137 and D145 pooled"
chk(2, "pooled counts", f"{int(F2.loc[nm, 'NewbornN_DeepPN DP140+ (n)'])}/{int(F2.loc[nm, 'NewbornN_DeepPN cells (n)']):,} {int(F2.loc[nm, 'Other cells DP140+ (n)'])}/{int(F2.loc[nm, 'Other cells (n)']):,}", "31/1,246 38/9,725", FACTS_FISHER[2], src="facts")
chk(2, "pooled OR", F2.loc[nm, "Odds ratio (conditional maximum likelihood)"], 6.50, FACTS_FISHER[2], src="facts", dec=2)
chk(2, "pooled CI lower", F2.loc[nm, "Exact 95% CI lower (conditional)"], 3.90, FACTS_FISHER[2], src="facts", dec=2)
# upper limit: scipy 10.78, R fisher.test 10.77 (R root-finding tolerance; a root at xtol 1e-14 gives 10.776); see DISCREPANCIES
chk(2, "pooled CI upper (to 0.1)", F2.loc[nm, "Exact 95% CI upper (conditional)"], 10.8, FACTS_FISHER[2], src="facts", dec=1)
chk(2, "pooled p", F2.loc[nm, "Fisher exact two-sided p"], 1.96e-12, FACTS_FISHER[2], src="facts", sig=3)
nm = "D137 and D145 pooled, cells projected to the forebrain"
chk(2, "forebrain-projected OR", F2.loc[nm, "Odds ratio (conditional maximum likelihood)"], 6.09, FACTS_FISHER[3], src="facts", dec=2)
chk(2, "forebrain-projected CI lower", F2.loc[nm, "Exact 95% CI lower (conditional)"], 3.54, FACTS_FISHER[3], src="facts", dec=2)
# upper limit: scipy 10.52, R fisher.test 10.53 (R root-finding tolerance; a root at xtol 1e-14 gives 10.523); see DISCREPANCIES
chk(2, "forebrain-projected CI upper (to 0.1)", F2.loc[nm, "Exact 95% CI upper (conditional)"], 10.5, FACTS_FISHER[3], src="facts", dec=1)
F2 = F2.reset_index(drop=True)

# ---- sheet: HTR2C by cluster and stage (RNA counts >= 1 in the re-run object)
ht = pd.read_csv(S2["htr"], sep="\t")
assert (ht.n_HTR2C_fetch == ht.n_HTR2C_rna).all()
cnt = org.groupby(["seurat_clusters", "days"]).size()
assert len(ht) == len(cnt) and all(cnt[(r.seurat_clusters, r.days)] == r.n_cells for r in ht.itertuples())
assert all(lab[r.seurat_clusters] == r.final_celltype for r in ht.itertuples())
assert all(int(((org.seurat_clusters == r.seurat_clusters) & (org.days == r.days) & org.pos).sum()) == r.n_DP140 for r in ht.itertuples())
# the label-level table of the re-run agrees (clusters 12 and 8 are one label, outerRG; cluster 17 is RELN_nonTel and 18 is CajalRetzius)
lt = pd.read_csv(S2["label_time"])
agg = ht.groupby(["final_celltype", "days"]).agg(n=("n_cells", "sum"), h=("n_HTR2C_rna", "sum"), k=("n_DP140", "sum")).reset_index()
mm = agg.merge(lt, on=["final_celltype", "days"])
assert len(mm) == len(agg) == len(lt) and (mm.n_x == mm.n_y).all() and (mm.h == mm.n_HTR2C).all() and (mm.k == mm.n_DP140).all()
hrows = []
for r in ht.sort_values(["seurat_clusters", "days"]).itertuples():
    hrows.append({"Row type": "Cluster × stage", "Seurat cluster": r.seurat_clusters, "Cell type": r.final_celltype, "Stage": STAGE[r.days],
                  "Cells (n)": r.n_cells, "HTR2C+ cells (n)": r.n_HTR2C_rna, "HTR2C+ (%)": 100 * r.n_HTR2C_rna / r.n_cells})
for dday in (89, 137, 145):
    x = ht[ht.days == dday]
    o = x[x.seurat_clusters != 1]
    hrows.append({"Row type": "Other cells × stage", "Seurat cluster": np.nan, "Cell type": "All cells except NewbornN_DeepPN (cluster 1)", "Stage": STAGE[dday],
                  "Cells (n)": int(o.n_cells.sum()), "HTR2C+ cells (n)": int(o.n_HTR2C_rna.sum()), "HTR2C+ (%)": 100 * o.n_HTR2C_rna.sum() / o.n_cells.sum()})
for dday in (89, 137, 145):
    x = ht[ht.days == dday]
    hrows.append({"Row type": "All clusters × stage", "Seurat cluster": np.nan, "Cell type": "All cells", "Stage": STAGE[dday],
                  "Cells (n)": int(x.n_cells.sum()), "HTR2C+ cells (n)": int(x.n_HTR2C_rna.sum()), "HTR2C+ (%)": 100 * x.n_HTR2C_rna.sum() / x.n_cells.sum()})
H2 = pd.DataFrame(hrows)
c1s = H2[H2["Seurat cluster"] == 1].set_index("Stage")
oth = H2[H2["Row type"] == "Other cells × stage"].set_index("Stage")
chk(2, "HTR2C NewbornN_DeepPN counts", " ".join(f"{int(c1s.loc[s, 'HTR2C+ cells (n)'])}/{int(c1s.loc[s, 'Cells (n)'])}" for s in ("D89", "D137", "D145")),
    "0/183 7/479 12/767", "D89 0/183、D137 7/479（1.46%）、D145 12/767（1.56%）", src="facts")
for st, v in (("D137", 1.46), ("D145", 1.56)):
    chk(2, f"HTR2C NewbornN_DeepPN {st} rate", c1s.loc[st, "HTR2C+ (%)"], v, "D89 0/183、D137 7/479（1.46%）、D145 12/767（1.56%）", src="facts", dec=2)
d89_all = int(H2[(H2["Row type"] == "All clusters × stage") & (H2.Stage == "D89")]["Cells (n)"].iloc[0])
chk(2, "HTR2C denominator at D89 = all 21792_D89 cells", d89_all, 2321, FACTS_CELLS, src="facts")
assert (H2[H2["Row type"] == "Cluster × stage"].groupby("Stage")["Cells (n)"].sum().loc[["D89", "D137", "D145"]].values == [2321, 4383, 6588]).all()

# ---- sheet: Regional check (the six organoids of the source study, and the 19 clusters of the analysis)
# organoid rows: joint processing of the six runs (strict QC) and the projection onto Braun et al. 2023
ORGS = ["28126_D84", "28126_D154", "19101_D81", "19101_D137", "21792_D89", "21792_D145"]
ANALYZED = {"19101_D137", "21792_D89", "21792_D145"}
ISOSEQ = {"28126_D84", "19101_D137", "21792_D145"}           # the three organoids the source study sent to Iso-Seq
STATUS = {"28126_D84": "Excluded (not telencephalic)", "28126_D154": "Not reanalyzed", "19101_D81": "Not reanalyzed"}
MK = ["FOXG1", "EMX2", "LHX2", "LHX1", "CA8", "TFAP2B", "PAX2", "EN2"]
REG = ["telencephalon", "forebrain (not split)", "diencephalon", "midbrain", "hindbrain", "cerebellum", "choroid plexus", "whole brain (not split)"]
FORE = ["telencephalon", "forebrain (not split)", "diencephalon"]; POST = ["hindbrain", "cerebellum"]
qc = pd.read_csv(S2["qc"], sep="\t").set_index("sample")
rd = pd.read_csv(S2["region_det"], sep="\t", index_col=0)
sd = pd.read_csv(S2["stage_det"], sep="\t", index_col=0)
pj = pd.read_csv(S2["proj_cells"], sep="\t", index_col=0)
assert set(qc.index) == set(rd.index) == set(ORGS) == set(pj["sample"]) and pj.qc_strict.all() and set(pj.A_region) <= set(REG)
assert len(open(S2["proj_genes"]).read().split()) == 3532
_plog = open(S2["proj_log"]).read()
assert "stratified reference subsample: 218,505 cells" in _plog and "Braun primary cells in Census: 1,665,937" in _plog and "census 2025-11-08" in _plog
assert "genes used: 3532 (ref HVG 2500, query HVG 2000, markers 32)" in _plog
_pscr = open(S2["proj_script"]).read()
assert all(x in _pscr for x in ("CAP = 1500", "K = 30", "PCA(n_components=50", 'metric="cosine"')), "projection settings changed"
ct = pd.crosstab(pj["sample"], pj.A_region).reindex(columns=REG, fill_value=0)
pf = pd.read_csv(S2["proj_frac"], sep="\t", index_col=0)
assert ((ct.T / ct.sum(axis=1)).T.round(3) - pf[[c for c in REG if c in pf.columns]].reindex(columns=REG, fill_value=0)).abs().max().max() < 1e-9
assert (ct.sum(axis=1) == pf.n).all() and (ct.sum(axis=1) == qc.cells_qc_strict.reindex(ct.index)).all()
for s in ORGS:
    assert pj.index[pj["sample"] == s].str.startswith(qc.run[s] + "_").all(), s
# the cells of the analysis are the cells of the projection table carrying a stage (one cell at exactly 5,000 detected genes
# per run is kept by the inclusive bounds of the joint processing and dropped by the strict bounds of the Seurat analysis)
pj_stage = pj.dropna(subset=["stage"]).groupby("sample").size()
an_n = {"28126_D84": int((o4.days == 84).sum()), "19101_D137": int((org.days == 137).sum()), "21792_D89": int((org.days == 89).sum()), "21792_D145": int((org.days == 145).sum())}
assert all(int(pj_stage[s]) == an_n[s] for s in an_n) and all(int(ct.loc[s].sum()) - an_n[s] in (0, 1) for s in an_n)
# marker detection of the joint processing agrees with the per-stage detection over the cells of the analysis (one cell apart)
for s, st in [("28126_D84", "D84"), ("21792_D89", "D89"), ("19101_D137", "D137"), ("21792_D145", "D145")]:
    for gname in MK:
        assert abs(rd.loc[s, gname] - sd.loc[st, gname]) <= 0.0015, (s, gname, rd.loc[s, gname], sd.loc[st, gname])
regrows = []
def proj_cols(counts):
    tot = counts.sum()
    out = {"Projected to the forebrain (%)": 100 * counts[FORE].sum() / tot, "Projected to the cerebellum or hindbrain (%)": 100 * counts[POST].sum() / tot}
    for rg in REG:
        out[f"Projected to {rg} (%)"] = 100 * counts[rg] / tot
    return out
for s in ORGS:
    row = {"Row type": "Organoid", "Organoid": s, "Run": qc.run[s], "Seurat cluster": np.nan, "Cell type": "",
           "Iso-Seq in the source study": yn(s in ISOSEQ), "Use in the analysis": "Analyzed" if s in ANALYZED else STATUS[s],
           "Cells (n)": int(ct.loc[s].sum()),
           "Cells in the analysis (n)": (an_n[s] if s in ANALYZED else np.nan),
           "Cells with isoform data in the analysis (n)": ((an_n[s] if s in ISOSEQ else 0) if s in ANALYZED else np.nan)}
    for gname in MK:
        row[f"{gname}+ cells (%)"] = 100 * float(rd.loc[s, gname])
    row.update(proj_cols(ct.loc[s]))
    regrows.append(row)
# cluster rows: the cells of the analysis joined to the projection by run and barcode
org["key"] = org["sample"] + "_" + org.barcode.str.replace(r"_\d+$", "", regex=True)
assert org.key.is_unique and org.key.isin(pj.index).all()
org["A_region"] = pj.A_region.reindex(org.key).values
assert (org.anterior.astype(bool) == org.A_region.isin(FORE)).all()
rv = pd.read_csv(S2["review"]).set_index("cluster")
for c in CL:
    m = org.seurat_clusters == c
    row = {"Row type": "Cluster of the analysis", "Organoid": "21792_D89, 19101_D137, 21792_D145", "Run": "", "Seurat cluster": c, "Cell type": lab[c],
           "Iso-Seq in the source study": "", "Use in the analysis": "Analyzed", "Cells (n)": int(m.sum()), "Cells in the analysis (n)": int(m.sum()),
           "Cells with isoform data in the analysis (n)": int((m & org.iso).sum())}
    for gname in MK:
        row[f"{gname}+ cells (%)"] = 100 * float(rv.loc[c, gname])
    row.update(proj_cols(org.loc[m, "A_region"].value_counts().reindex(REG, fill_value=0)))
    regrows.append(row)
    assert abs(row["Projected to the forebrain (%)"] - an.pct_anterior[c]) <= 0.05 + 1e-9 and abs(row["Projected to telencephalon (%)"] - an.pct_telencephalon[c]) <= 0.05 + 1e-9, c
R2 = pd.DataFrame(regrows)
rg = R2[R2["Row type"] == "Organoid"].set_index("Organoid"); rc = R2[R2["Row type"] != "Organoid"].set_index("Seurat cluster")
chk(2, "28126_D84 FOXG1+ cells", f"{round(float(sd.loc['D84', 'FOXG1']) * an_n['28126_D84'])}/{an_n['28126_D84']:,}", "0/9,018", "FOXG1 陽性 0/9,018", src="facts")
chk(2, "28126_D84 FOXG1+ cells (joint processing)", round(rg.loc["28126_D84", "FOXG1+ cells (%)"] * rg.loc["28126_D84", "Cells (n)"] / 100), 0, "FOXG1 陽性 0/9,018", src="facts")
chk(2, "28126_D84 cerebellum or hindbrain", rg.loc["28126_D84", "Projected to the cerebellum or hindbrain (%)"], 89.8, "後脳＋小脳 89.8%（終脳 1.9%）", src="facts", dec=1)
chk(2, "28126_D84 telencephalon", rg.loc["28126_D84", "Projected to telencephalon (%)"], 1.9, "後脳＋小脳 89.8%（終脳 1.9%）", src="facts", dec=1)
chk(2, "19101_D137 cerebellum or hindbrain", rg.loc["19101_D137", "Projected to the cerebellum or hindbrain (%)"], 22.4, "比較: D137 後側 22.4%、D145 17.7%", src="facts", dec=1)
chk(2, "21792_D145 cerebellum or hindbrain", rg.loc["21792_D145", "Projected to the cerebellum or hindbrain (%)"], 17.7, "比較: D137 後側 22.4%、D145 17.7%", src="facts", dec=1)
chk(2, "NewbornN_DeepPN telencephalon", rc.loc[1, "Projected to telencephalon (%)"], 84.6, "84.6% が胎児終脳に投影", src="facts", dec=1)
chk(2, "PurkinjeLike_nonTel forebrain", rc.loc[15, "Projected to the forebrain (%)"], 3, "投影の前側 3%", src="facts", dec=0)
for gname, v in (("LHX1", 0.73), ("CA8", 0.62)):
    chk(2, f"PurkinjeLike_nonTel {gname}", rc.loc[15, f"{gname}+ cells (%)"] / 100, v, "FOXP2 0.74、LHX1 0.73、CA8 0.62、SKOR2 0.40", src="facts", dec=2)
assert R2.loc[R2["Row type"] == "Organoid", "Cells in the analysis (n)"].sum() == len(org)
assert int(R2.loc[R2["Row type"] != "Organoid", "Cells (n)"].sum()) == len(org)

PCT = [c for c in R2.columns if c.endswith("(%)")]
coldef2r = {"Row type": "Organoid (one of the six runs of the source study) or cluster (one of the 19 Seurat clusters of the analysis)",
            "Organoid": "Organoid (iPSC line_collection day); for cluster rows, the three organoids of the analysis",
            "Run": "SRA run accession (BioProject PRJNA947248); empty for cluster rows",
            "Seurat cluster": f"Seurat cluster 0–{CL[-1]} of the analysis; empty for organoid rows", "Cell type": "Cell-type label of the cluster; empty for organoid rows",
            "Iso-Seq in the source study": "Whether the source study sent the organoid to Iso-Seq; empty for cluster rows",
            "Use in the analysis": "Analyzed; excluded from the analysis; or not part of the reanalysis",
            "Cells (n)": "Organoid rows: cells passing quality control in the joint processing of the six runs (the denominator of the marker and projection columns). Cluster rows: cells of the cluster",
            "Cells in the analysis (n)": "Cells of the organoid or cluster in the analysis (Seurat object); empty for organoids outside the analysis",
            "Cells with isoform data in the analysis (n)": "Cells of the analysis with an Iso-Seq measurement (0 for 21792_D89); empty for organoids outside the analysis",
            **{f"{gname}+ cells (%)": f"Cells with at least one {gname} UMI count / cells × 100" for gname in MK},
            "Projected to the forebrain (%)": "Cells whose projected atlas region is telencephalon, forebrain (not split), or diencephalon / cells × 100",
            "Projected to the cerebellum or hindbrain (%)": "Cells whose projected atlas region is cerebellum or hindbrain / cells × 100",
            **{f"Projected to {rg_} (%)": f"Cells whose projected atlas region is {rg_} / cells × 100" for rg_ in REG}}
_d84 = rg.loc["28126_D84"]
notes2r = [
    "Organoid rows: the six runs of the source study were processed together from the Cell Ranger 8.0.1 count matrices (refdata-gex-GRCh38-2020-A, intronic reads included) and kept at 300–5,000 detected genes and a mitochondrial fraction below 5%. These bounds are inclusive, whereas the Seurat analysis excludes cells at exactly 300 or 5,000 genes, so 28126_D84, 21792_D89, and 21792_D145 each have one more cell here (a cell with 5,000 detected genes) than in the analysis.",
    f"Cluster rows: the {len(CL)} Seurat clusters of the analysis ({len(org):,} cells of 21792_D89, 19101_D137, and 21792_D145); marker detection over the cells of each cluster.",
    "A cell is marker-positive at one or more UMI counts. Markers: FOXG1, EMX2, and LHX2 (telencephalon); LHX1 and CA8 (cerebellar Purkinje lineage); TFAP2B and PAX2 (cerebellar and hindbrain inhibitory neurons); EN2 (midbrain–hindbrain boundary region).",
    "Projection: every cell was projected onto 218,505 cells of a first-trimester whole-brain atlas (Braun et al. 2023, CELLxGENE Census release 2025-11-08; at most 1,500 cells per dissection region and cell type, from 1,665,937 cells) on 3,532 genes (the variable genes of the atlas and of the organoids and 32 regional markers). The atlas was scaled and reduced to 50 principal components learned on the atlas alone, the organoid cells were projected into that space, and each cell took the dissection region most frequent among its 30 nearest atlas cells by cosine distance. Dissection regions were grouped as telencephalon, forebrain (not split), diencephalon, midbrain, hindbrain, cerebellum, choroid plexus, and whole brain (not split).",
    f"28126_D84 was excluded from the analysis: {int(round(_d84['FOXG1+ cells (%)'] * _d84['Cells (n)'] / 100))} of its {int(_d84['Cells (n)']):,} cells had a FOXG1 count, and {_d84['Projected to the cerebellum or hindbrain (%)']:.1f}% projected to the cerebellum or hindbrain ({_d84['Projected to telencephalon (%)']:.1f}% to the telencephalon), against {rg.loc['19101_D137', 'Projected to the cerebellum or hindbrain (%)']:.1f}% for 19101_D137 and {rg.loc['21792_D145', 'Projected to the cerebellum or hindbrain (%)']:.1f}% for 21792_D145.",
    "19101_D81 and 28126_D154 are two of the six organoids of the source study that its main analysis did not present; they were not part of the reanalysis and are listed with the same measurements.",
]

coldef2a = {"Broad category": "Broad cell category of the clusters (category column of the annotation), or the total row",
            "Seurat clusters": f"Seurat clusters (resolution 0.7) that make up the category",
            "Cell types": f"Cell-type labels of those clusters ({org.celltype.nunique()} labels over {len(CL)} clusters; " + "; ".join(
                f"clusters {' and '.join(str(c) for c in cs)} are both {lb}" for lb, cs in sorted(((lb, [c for c in CL if lab[c] == lb]) for lb in set(lab)), key=lambda t: t[1][0]) if len(cs) > 1) + ")",
            "Cells, all three runs (n)": "Cells of the category in the three runs (D89, D137, D145)",
            "Cells with isoform data (n)": "Cells in the two Iso-Seq-profiled runs (D137, D145)",
            "DP140+ cells (n)": "Cells carrying the DP140 isoform tag"}
coldef2b = {"Row type": "Cluster × stage; cluster with the two profiled stages pooled; all clusters × stage; or all clusters pooled",
            "Seurat cluster": f"Seurat cluster 0–{CL[-1]} (empty for all-cluster rows)", "Cell type": "Cell-type label of the cluster",
            "Stage": "Collection day (one organoid per stage)", "Cells (n)": "Cells in the row",
            "Cells with isoform data (n)": "Cells with an Iso-Seq measurement (0 at D89)",
            "DP140+ cells (n)": "Cells carrying the DP140 isoform tag; empty at D89 (not measured) and where the row has no cell",
            "DP140+ (% of cells with isoform data)": "DP140+ cells / cells with isoform data × 100; empty at D89 and where the row has no cell",
            "Note": "Stage without isoform measurement, or cluster without cells at the stage"}
coldef2c = {"Stage or subset": "Profiled collection day; the two days pooled; or the two days pooled and restricted to the cells projected to the forebrain (Regional check)",
            "NewbornN_DeepPN cells (n)": "Cells of Seurat cluster 1 with isoform data",
            "NewbornN_DeepPN DP140+ (n)": "DP140+ cells of cluster 1", "NewbornN_DeepPN DP140+ (%)": "DP140+ / cells × 100",
            "Other cells (n)": "Cells of all other clusters with isoform data", "Other cells DP140+ (n)": "DP140+ cells of all other clusters",
            "Other cells DP140+ (%)": "DP140+ / cells × 100", "Odds ratio (sample, ad/bc)": "Sample odds ratio of the 2×2 table (cluster 1 vs other cells × DP140 tag)",
            "Odds ratio (conditional maximum likelihood)": "Conditional maximum-likelihood odds ratio (scipy.stats.contingency.odds_ratio, kind='conditional')",
            "Exact 95% CI lower (conditional)": "Lower bound of the exact 95% confidence interval of the conditional odds ratio",
            "Exact 95% CI upper (conditional)": "Upper bound of the exact 95% confidence interval of the conditional odds ratio",
            "Fisher exact two-sided p": "Two-sided Fisher's exact test"}
coldef2d = {"Row type": "Cluster × stage; all clusters except cluster 1 × stage; or all clusters × stage",
            "Seurat cluster": f"Seurat cluster 0–{CL[-1]} (empty for summary rows)", "Cell type": "Cell-type label of the cluster, or the group",
            "Stage": "Collection day", "Cells (n)": "Cells in the row (all three runs; HTR2C is from the short-read data, so D89 is included)",
            "HTR2C+ cells (n)": "Cells with at least one HTR2C count in the RNA assay", "HTR2C+ (%)": "HTR2C+ cells / cells × 100"}
_empty_note = ("; ".join(f"Cluster {c} ({lab[c]}) has no cell at {st}" for c, st in EMPTY) + ", so its row has no DP140 value.") if EMPTY else None
sm2 = [
    sheet_meta("Regional check", "Regional identity of the six organoids of the source study and of the 19 clusters of the analysis: marker detection and projection onto a first-trimester whole-brain atlas, with the use of each organoid in the analysis.",
               R2, coldef2r, "Organoid (one run per row) or cluster; descriptive, no test", "",
               [S2["qc"], S2["region_det"], S2["stage_det"], S2["proj_cells"], S2["proj_frac"], S2["proj_genes"], S2["proj_log"], S2["proj_script"], S2["cells"], S2["anno"], S2["review"], S2["cells_4runs"]],
               notes2r),
    sheet_meta("Cells per category", "Cells, cells with isoform data, and DP140+ cells in each broad organoid category, with the Seurat clusters it comprises.", C2a, coldef2a, "Cell (one organoid per stage)", "",
               [S2["cells"], S2["anno"], S2["cat_counts"]],
               ["Every category, including the mixed, non-telencephalic, and vascular clusters, is counted in the stage-level denominators.",
                "The categories are the category column of the annotation table, assigned per cluster."]),
    sheet_meta("DP140 by cluster and stage", f"DP140+ cells among the cells with isoform data in each of the {len(CL)} Seurat clusters at each stage, with the pooled rows per cluster and per stage.", D2, coldef2b, "Cell (one organoid per stage)", "",
               [S2["cells"], S2["by_time"], S2["anno"]], ["DP140 status is the long-read isoform tag of the source study (scISOrSeqR), not the junction rule applied to the adult cortex libraries.",
                               f"The {int((~org.iso).sum()):,} cells of 21792_D89 carry no isoform measurement, so the DP140 denominators are the {int(org.iso.sum()):,} cells of the two profiled runs."]
               + ([_empty_note] if _empty_note else [])),
    sheet_meta("Cluster 1 vs other cells", "DP140 detection in NewbornN_DeepPN (Seurat cluster 1) against all other cells at each profiled stage (Figure 2F), with the two stages pooled and the pooled cells projected to the forebrain.", F2, coldef2c, "Cell (one organoid per stage; descriptive)",
               "Two-sided Fisher's exact test per stage and on the pooled 2×2 table; sample and conditional maximum-likelihood odds ratios with the exact conditional 95% interval.", [S2["cells"], S2["fisher"]],
               ["The pooled rows add the cells of the two stages into one 2×2 table without stratification by stage; each stage is a different iPSC line.",
                f"The forebrain row keeps the {int((org.iso & org.anterior.astype(bool)).sum()):,} cells with isoform data whose projected atlas region is the telencephalon, the undivided forebrain, or the diencephalon (sheet Regional check)."]),
    sheet_meta("HTR2C by cluster and stage", f"Cells with at least one HTR2C count in each of the {len(CL)} Seurat clusters at each stage, with the other-cell and all-cell rows per stage.", H2, coldef2d, "Cell (one organoid per stage)", "",
               [S2["htr"], S2["htr_script"], S2["cells"], S2["label_time"]],
               [f"A cell is HTR2C+ at one or more RNA counts. Counts are from the RNA assay of the analysis object (DefaultAssay RNA); FetchData(HTR2C) > 0 and RNA counts >= 1 give the same numbers in all {len(ht)} cluster × stage cells.",
                f"The denominator of each HTR2C rate is all cells of the cluster and stage, including the {d89_all:,} cells of the 21792_D89 run, which have short-read data but no isoform measurement. The DP140 denominators of the other sheets exclude 21792_D89.",
                "The other-cell rows are the comparison for NewbornN_DeepPN (cluster 1): " + "; ".join(f"{st} {c1s.loc[st, 'HTR2C+ (%)']:.2f}% ({int(c1s.loc[st, 'HTR2C+ cells (n)'])} of {int(c1s.loc[st, 'Cells (n)']):,}) against {oth.loc[st, 'HTR2C+ (%)']:.2f}% ({int(oth.loc[st, 'HTR2C+ cells (n)'])} of {int(oth.loc[st, 'Cells (n)']):,})" for st in ["D89", "D137", "D145"]) + "."]),
]
title2 = "DP140 and HTR2C detection in the cerebral organoid data, by cluster and stage, and the regional check of the organoids"
readme2 = [("Title", title2), ("Sheets", "\n".join(f"{s['name']}: {s['description']}" for s in sm2))] + readme_block(sm2) + [
    ("Abbreviations", "CI, confidence interval; D, day of collection; DeepPN, deep-layer projection neuron; iPSC, induced pluripotent stem cell; Iso-Seq, PacBio isoform sequencing; NewbornN, newborn neuron; RG, radial glia; SRA, Sequence Read Archive; UMI, unique molecular identifier.")]
write_book(f"{OUTDIR}/Supplementary_Data_2.xlsx", readme2, [
    ("Regional check", R2, {**{c: "int" for c in R2.columns if c.endswith("(n)")}, **{c: "d1" for c in PCT}, "Seurat cluster": "d0"}),
    ("Cells per category", C2a, {c: "int" for c in C2a.columns if c.endswith("(n)")}),
    ("DP140 by cluster and stage", D2, {"Seurat cluster": "d0", "Cells (n)": "int", "Cells with isoform data (n)": "int", "DP140+ cells (n)": "int",
                                        "DP140+ (% of cells with isoform data)": "d2"}),
    ("Cluster 1 vs other cells", F2, {**{c: "int" for c in F2.columns if c.endswith("(n)")}, **{c: "d2" for c in F2.columns if c.endswith("(%)")},
                                      "Odds ratio (sample, ad/bc)": "d2", "Odds ratio (conditional maximum likelihood)": "d2",
                                      "Exact 95% CI lower (conditional)": "d2", "Exact 95% CI upper (conditional)": "d2", "Fisher exact two-sided p": "gen"}),
    ("HTR2C by cluster and stage", H2, {"Seurat cluster": "d0", "Cells (n)": "int", "HTR2C+ cells (n)": "int", "HTR2C+ (%)": "d2"}),
])
manifest_entry(2, title2, sm2, [
    "None: the values are computed from the re-run of the analysis without 28126_D84 and from the regional check, and checked against a summary document of the reanalysis (not included; 28126_D84 excluded as non-telencephalic, 2026-12-08)."])

# ==============================================================================================
# Supplementary Data 3: mouse cell types, cluster assignment and marker detection
# ==============================================================================================
S3 = dict(cluster=f"{FA}/K_pb_modules/data/Cluster2Celltype.csv",
          markers=f"{A}/2026-09-15_pt_ct_markers/results/marker_detection_by_celltype.csv",
          umi=f"{A}/2026-09-15_pt_ct_markers/results/median_umi_by_celltype.csv",
          script=f"{A}/2026-09-15_pt_ct_markers/scripts/analysis_pt_ct_markers.R")
cl = pd.read_csv(S3["cluster"]).rename(columns={"cluster": "Seurat cluster", "cell_type": "Cell type"})
tS1 = pd.read_csv(f"{ROOT}/Manuscript/Tables/TableS1_cluster_to_celltype.csv", comment="#")
assert len(cl) == 42 and cl["Cell type"].nunique() == 20 and (tS1.values == cl.values).all()
mk = pd.read_csv(S3["markers"]); um = pd.read_csv(S3["umi"])
mk = mk.merge(um, on="cell_type", how="left"); assert mk.median_umi.notna().all() and len(mk) == 20
assert set(mk.cell_type) == set(cl["Cell type"])
MARK = ["Tshz2", "Cpne7", "Etv1", "Rorb", "Satb2", "Cux2", "Fezf2", "Bcl11b", "Crym", "Npr3", "Bcl6", "Syt6", "Foxp2", "Tle4", "Ntng2", "Htr2c"]
assert [c for c in mk.columns if c not in ("cell_type", "n_cells", "median_umi")] == MARK
M3 = pd.DataFrame({"Cell type": mk.cell_type, "Nuclei (n)": mk.n_cells, "Median UMI count per nucleus": mk.median_umi})
for g_ in MARK:
    M3[f"{g_} (% of nuclei)"] = 100 * mk[g_]
M3 = M3.sort_values("Nuclei (n)", ascending=False).reset_index(drop=True)
assert M3["Nuclei (n)"].sum() == 83364
mi = M3.set_index("Cell type")
for ct, n in mi["Nuclei (n)"].items():
    chk(3, f"nuclei {ct}", int(n), int(n), f"{ct} {int(n):,}")
chk(3, "markers: 15 layer and projection-class markers and Htr2c (handoff D)", len(MARK), 16, "マーカーは 16（15 と Htr2c）", src="fda")
chk(3, "PN_L6_CT Syt6", mi.loc["PN_L6_CT", "Syt6 (% of nuclei)"], 24.2, "*Syt6* and *Foxp2* were detected in 24.2% and 57.1% of nuclei, against 0.1% and 1.8% in PN_L6_Htr2c", dec=1)
chk(3, "PN_L6_CT Foxp2", mi.loc["PN_L6_CT", "Foxp2 (% of nuclei)"], 57.1, "*Syt6* and *Foxp2* were detected in 24.2% and 57.1% of nuclei", dec=1)
chk(3, "PN_L6_Htr2c Syt6", mi.loc["PN_L6_Htr2c", "Syt6 (% of nuclei)"], 0.1, "against 0.1% and 1.8% in PN_L6_Htr2c", dec=1)
chk(3, "PN_L6_Htr2c Foxp2", mi.loc["PN_L6_Htr2c", "Foxp2 (% of nuclei)"], 1.8, "against 0.1% and 1.8% in PN_L6_Htr2c", dec=1)
chk(3, "PN_L6_Htr2c median UMI", round(mi.loc["PN_L6_Htr2c", "Median UMI count per nucleus"]), 1696, "(1,696 against 1,483 UMI")
chk(3, "PN_L6_CT median UMI", round(mi.loc["PN_L6_CT", "Median UMI count per nucleus"]), 1483, "(1,696 against 1,483 UMI")
chk(3, "PN_L6_CT Bcl11b", mi.loc["PN_L6_CT", "Bcl11b (% of nuclei)"], 22, "*Bcl11b* 22%, *Fezf2* 5%, *Crym* 5%", dec=0)
chk(3, "PN_L6_CT Fezf2", mi.loc["PN_L6_CT", "Fezf2 (% of nuclei)"], 5, "*Bcl11b* 22%, *Fezf2* 5%, *Crym* 5%", dec=0)
chk(3, "PN_L6_CT Crym", mi.loc["PN_L6_CT", "Crym (% of nuclei)"], 5, "*Bcl11b* 22%, *Fezf2* 5%, *Crym* 5%", dec=0)
chk(3, "PN_L6_CT Tle4", mi.loc["PN_L6_CT", "Tle4 (% of nuclei)"], 46.0, "| PN_L6_CT | 8,727 | 1,483 | 24.2% | 57.1% | 46.0% |", src="spec", dec=1)
chk(3, "PN_L6_Htr2c Tle4", mi.loc["PN_L6_Htr2c", "Tle4 (% of nuclei)"], 6.7, "| PN_L6_Htr2c | 3,482 | 1,696 | 0.1% | 1.8% | 6.7% |", src="spec", dec=1)
chk(3, "Astrocyte Tle4", mi.loc["Astrocyte", "Tle4 (% of nuclei)"], 17.8, "| Astrocyte | Not stated | Not stated | Not stated | Not stated | 17.8% |", src="spec", dec=1)
chk(3, "Crym highest in PN_L6_CT", mi["Crym (% of nuclei)"].idxmax(), "PN_L6_CT", "5.4% (highest of the 20 types)", src="spec")
chk(3, "Crym PN_L6_CT value", mi.loc["PN_L6_CT", "Crym (% of nuclei)"], 5.4, "5.4% (highest of the 20 types)", src="spec", dec=1)
chk(3, "Fezf2 highest in PN_L6_IT", mi["Fezf2 (% of nuclei)"].idxmax(), "PN_L6_IT", "9.4% (highest of the 20 types)", src="spec")
chk(3, "Fezf2 PN_L6_IT value", mi.loc["PN_L6_IT", "Fezf2 (% of nuclei)"], 9.4, "9.4% (highest of the 20 types)", src="spec", dec=1)
coldef3a = {"Seurat cluster": "Seurat cluster of the integrated mouse sci-RNA-seq3 object (0-41)", "Cell type": "Cell type the cluster is assigned to (20 types)"}
coldef3b = {"Cell type": "Cell type (20 types)", "Nuclei (n)": "Nuclei of the type, all 12 animals and three genotypes pooled",
            "Median UMI count per nucleus": "Median UMI count (nCount_RNA) per nucleus of the type"}
for g_, cls_ in zip(MARK, ["near-projecting"] * 3 + ["intratelencephalic"] * 3 + ["pyramidal-tract/extratelencephalic"] * 5 + ["corticothalamic"] * 4 + ["PN_L6_Htr2c population"]):
    coldef3b[f"{g_} (% of nuclei)"] = f"Percentage of nuclei of the type with at least one raw count of {g_} ({cls_} marker)"
sm3 = [sheet_meta("Cluster assignment", "Each of the 42 Seurat clusters with the cell type it is assigned to.", cl, coldef3a, "Cluster", "",
                  [S3["cluster"]], ["The 42 clusters were assigned to 20 cell types from canonical markers.",
                                    "The taxonomy of the dataset contains no pyramidal-tract or extratelencephalic cluster."]),
       sheet_meta("Marker detection", f"Nuclei, median UMI count, and the percentage of nuclei with at least one count of each of {len(MARK) - 1} layer and projection-class markers and Htr2c, for each of the 20 cell types.", M3, coldef3b, "Nucleus (all genotypes pooled)", "",
                  [S3["markers"], S3["umi"], S3["script"]],
                  ["Values are the percentage of nuclei with at least one raw count in the RNA assay, the threshold used for the sub-clusters of Figure 4A.",
                   "The median UMI count per nucleus of each type is given next to the detection percentages.",
                   f"Syt6 is detected in {mi.loc['PN_L6_CT', 'Syt6 (% of nuclei)']:.1f}% of PN_L6_CT and {mi.loc['IN_Cck', 'Syt6 (% of nuclei)']:.1f}% of IN_Cck nuclei and in {mi.drop(['PN_L6_CT', 'IN_Cck'])['Syt6 (% of nuclei)'].max():.1f}% or fewer of every other type."])]
title3 = "Cell types of the mouse mPFC sci-RNA-seq3 data: cluster assignment and detection of layer and projection-class markers"
readme3 = [("Title", title3), ("Sheets", "\n".join(f"{s['name']}: {s['description']}" for s in sm3))] + readme_block(sm3) + [
    ("Abbreviations", "CT, corticothalamic; IN, interneuron; IT, intratelencephalic; ODC, oligodendrocytes; OPC, oligodendrocyte precursor cells; PN, projection neuron; UMI, unique molecular identifier.")]
write_book(f"{OUTDIR}/Supplementary_Data_3.xlsx", readme3, [
    ("Cluster assignment", cl, {"Seurat cluster": "d0"}),
    ("Marker detection", M3, {"Nuclei (n)": "int", "Median UMI count per nucleus": "d1", **{c: "d1" for c in M3.columns if c.endswith("(% of nuclei)")}})])
manifest_entry(3, title3, sm3, ["Marker class labels in the README (near-projecting, intratelencephalic, pyramidal-tract/extratelencephalic, corticothalamic) follow the MARKERS list of the analysis script and the Figure 4A legend."])

# ==============================================================================================
# Supplementary Data 4: per-animal cell-type proportions
# ==============================================================================================
S4 = dict(counts=f"{A}/2026-09-25_celltype_proportions/nuclei_counts_per_animal.csv",
          props=f"{A}/2026-09-25_celltype_proportions/celltype_proportions_by_genotype.csv",
          script=f"{A}/2026-09-25_celltype_proportions/analysis_celltype_proportions.py")
from statsmodels.stats.multitest import multipletests
ca = pd.read_csv(S4["counts"]).set_index("Sample")
geno = ca.pop("Condition")
saved = pd.read_csv(S4["props"])
prow = []
for dn, denom in (("all nuclei", ca.sum(axis=1)), ("excitatory PN", ca[[c for c in ca.columns if c.startswith("PN_")]].sum(axis=1))):
    prop = ca.div(denom, axis=0) * 100
    for ct in ca.columns:
        if dn == "excitatory PN" and not ct.startswith("PN_"): continue
        v = {gg: prop.loc[geno[geno == gg].index, ct].values for gg in ("WT", "mdx23", "mdx52")}
        prow.append({"Denominator": dn, "Cell type": ct, "Mean % per animal, WT": v["WT"].mean(), "Mean % per animal, mdx23": v["mdx23"].mean(),
                     "Mean % per animal, mdx52": v["mdx52"].mean(), "SD, WT": v["WT"].std(ddof=1), "SD, mdx23": v["mdx23"].std(ddof=1),
                     "SD, mdx52": v["mdx52"].std(ddof=1), "Kruskal–Wallis p (three genotypes)": stats.kruskal(*v.values()).pvalue,
                     "Mann–Whitney p (mdx52 vs WT)": stats.mannwhitneyu(v["mdx52"], v["WT"], alternative="two-sided").pvalue})
P4 = pd.DataFrame(prow)
for dn in P4.Denominator.unique():
    m = P4.Denominator == dn
    P4.loc[m, "Kruskal–Wallis q (BH within denominator)"] = multipletests(P4.loc[m, "Kruskal–Wallis p (three genotypes)"], method="fdr_bh")[1]
    P4.loc[m, "Mann–Whitney q (BH within denominator)"] = multipletests(P4.loc[m, "Mann–Whitney p (mdx52 vs WT)"], method="fdr_bh")[1]
P4["Denominator"] = P4.Denominator.map({"all nuclei": "All nuclei", "excitatory PN": "Excitatory projection neurons"})
assert len(P4) == 26
for a_, b_ in [("Mean % per animal, WT", "WT"), ("Mean % per animal, mdx23", "mdx23"), ("Mean % per animal, mdx52", "mdx52"), ("SD, WT", "WT_sd"), ("SD, mdx52", "mdx52_sd"),
               ("Kruskal–Wallis p (three genotypes)", "KW_p"), ("Mann–Whitney p (mdx52 vs WT)", "MW_mdx52_vs_WT_p"), ("Kruskal–Wallis q (BH within denominator)", "KW_q"),
               ("Mann–Whitney q (BH within denominator)", "MW_q")]:
    assert np.allclose(P4[a_].values, saved[b_].values, rtol=1e-12, atol=1e-14), a_
tS4 = pd.read_csv(f"{ROOT}/Manuscript/Tables/TableS4_celltype_proportions_by_genotype.csv", comment="#")
assert np.allclose(tS4.select_dtypes("number").values, saved.select_dtypes("number").values)
pi = P4.set_index(["Denominator", "Cell type"])
x = pi.loc[("Excitatory projection neurons", "PN_L6_Htr2c")]
for col, v in [("Mean % per animal, WT", 8.6), ("Mean % per animal, mdx23", 5.8), ("Mean % per animal, mdx52", 5.1)]:
    chk(4, f"PN_L6_Htr2c share of excitatory PN {col}", x[col], v, "PN_L6_Htr2c was 8.6% in wild-type, 5.8% in mdx23, and 5.1% in mdx52 mice", dec=1)
chk(4, "same KW p", x["Kruskal–Wallis p (three genotypes)"], 0.049, "(Kruskal–Wallis p=0.049, Benjamini–Hochberg q=0.10 across the six excitatory types)", sig=2)
chk(4, "same KW q", x["Kruskal–Wallis q (BH within denominator)"], 0.10, "(Kruskal–Wallis p=0.049, Benjamini–Hochberg q=0.10 across the six excitatory types)", dec=2)
x = pi.loc[("All nuclei", "PN_L6_Htr2c")]
for col, v in [("Mean % per animal, WT", 5.8), ("Mean % per animal, mdx23", 3.7), ("Mean % per animal, mdx52", 3.2)]:
    chk(4, f"PN_L6_Htr2c share of all nuclei {col}", x[col], v, "and 5.8%, 3.7%, and 3.2% of all nuclei (p=0.11; Supplementary Data 4)", dec=1)
chk(4, "same KW p", x["Kruskal–Wallis p (three genotypes)"], 0.11, "and 5.8%, 3.7%, and 3.2% of all nuclei (p=0.11; Supplementary Data 4)", sig=2)
chk(4, "same MW p", x["Mann–Whitney p (mdx52 vs WT)"], 0.057, "p=0.11、p=0.057", src="spec", sig=2)
x = pi.loc[("All nuclei", "PN_L23_IT")]
chk(4, "PN_L23_IT WT", x["Mean % per animal, WT"], 24.0, "PN_L23_IT の 24.0% と 16.9%", src="spec", dec=1)
chk(4, "PN_L23_IT mdx52", x["Mean % per animal, mdx52"], 16.9, "PN_L23_IT の 24.0% と 16.9%", src="spec", dec=1)
chk(4, "PN_L23_IT MW p", x["Mann–Whitney p (mdx52 vs WT)"], 0.029, "それぞれ p=0.029、q=0.14", src="spec", sig=2)
chk(4, "PN_L23_IT MW q", x["Mann–Whitney q (BH within denominator)"], 0.14, "それぞれ p=0.029、q=0.14", src="spec", dec=2)
x = pi.loc[("All nuclei", "PN_L6_CT")]
chk(4, "PN_L6_CT WT", x["Mean % per animal, WT"], 6.5, "PN_L6_CT の 6.5% と 13.3%", src="spec", dec=1)
chk(4, "PN_L6_CT mdx52", x["Mean % per animal, mdx52"], 13.3, "PN_L6_CT の 6.5% と 13.3%", src="spec", dec=1)
chk(4, "no type q<0.05", int((P4[["Kruskal–Wallis q (BH within denominator)", "Mann–Whitney q (BH within denominator)"]] < 0.05).any(axis=None)), 0, "No type reaches q<0.05.", src="spec")
# PN_L6_Htr2c nuclei per genotype
h4 = []
kw_counts = stats.kruskal(*[ca.loc[geno[geno == gg].index, "PN_L6_Htr2c"].values for gg in ("WT", "mdx23", "mdx52")]).pvalue
for gg in ("WT", "mdx23", "mdx52"):
    v = ca.loc[geno[geno == gg].index, "PN_L6_Htr2c"]
    h4.append({"Genotype": gg, "Animals (n)": len(v), "PN_L6_Htr2c nuclei (n)": int(v.sum()), "Mean nuclei per animal": v.mean(),
               "Minimum nuclei per animal": int(v.min()), "Maximum nuclei per animal": int(v.max()),
               "Kruskal–Wallis p of per-animal counts (three genotypes)": kw_counts})
H4 = pd.DataFrame(h4); hi = H4.set_index("Genotype")
for gg, n_, mean_, lo_, hi_ in [("WT", 1481, 370, 196, 506), ("mdx23", 1095, 274, 182, 419), ("mdx52", 906, 227, 140, 331)]:
    chk(4, f"{gg} PN_L6_Htr2c nuclei", int(hi.loc[gg, "PN_L6_Htr2c nuclei (n)"]), n_, "contributed 1,481, 1,095, and 906 PN_L6_Htr2c nuclei")
    chk(4, f"{gg} mean per animal", hi.loc[gg, "Mean nuclei per animal"], mean_, "(means of 370, 274, and 227 per animal; ranges 196–506, 182–419, and 140–331)", dec=0)
    chk(4, f"{gg} range", f"{int(hi.loc[gg,'Minimum nuclei per animal'])}-{int(hi.loc[gg,'Maximum nuclei per animal'])}", f"{lo_}-{hi_}", "ranges 196–506, 182–419, and 140–331")
chk(4, "KW p per-animal counts", kw_counts, 0.23, "(Kruskal–Wallis p=0.23; Figure S10A, Supplementary Data 4)", sig=2)
chk(4, "nuclei per animal range", f"{int(ca.sum(axis=1).min()):,}-{int(ca.sum(axis=1).max()):,}", "4,830-9,258", "4,830 to 9,258 per animal (Figure S9A)")
A4 = ca.copy(); A4.insert(0, "Genotype", geno); A4.insert(1, "All nuclei (n)", ca.sum(axis=1)); A4 = A4.reset_index().rename(columns={"Sample": "Animal"})
coldef4a = {"Denominator": "All nuclei of the animal, or its excitatory projection neurons (cell types starting with PN_)", "Cell type": "Cell type",
            "Mean % per animal, WT": "Mean over the four wild-type animals of the per-animal percentage", "Mean % per animal, mdx23": "Mean over the four mdx23 animals",
            "Mean % per animal, mdx52": "Mean over the four mdx52 animals", "SD, WT": "Standard deviation (n−1) of the per-animal percentage, wild type",
            "SD, mdx23": "Standard deviation (n−1), mdx23", "SD, mdx52": "Standard deviation (n−1), mdx52",
            "Kruskal–Wallis p (three genotypes)": "Kruskal–Wallis test of the per-animal percentages across the three genotypes",
            "Mann–Whitney p (mdx52 vs WT)": "Two-sided Mann–Whitney test, mdx52 against wild type",
            "Kruskal–Wallis q (BH within denominator)": "Benjamini–Hochberg q of the Kruskal–Wallis p over the cell types of the denominator",
            "Mann–Whitney q (BH within denominator)": "Benjamini–Hochberg q of the Mann–Whitney p over the cell types of the denominator"}
coldef4b = {"Genotype": "WT, mdx23, or mdx52", "Animals (n)": "Animals of the genotype", "PN_L6_Htr2c nuclei (n)": "PN_L6_Htr2c nuclei of the genotype",
            "Mean nuclei per animal": "Mean PN_L6_Htr2c nuclei per animal", "Minimum nuclei per animal": "Smallest per-animal number",
            "Maximum nuclei per animal": "Largest per-animal number", "Kruskal–Wallis p of per-animal counts (three genotypes)": "Kruskal–Wallis test of the per-animal numbers of PN_L6_Htr2c nuclei across the three genotypes (same value on the three rows)"}
coldef4c = {"Animal": "Animal identifier", "Genotype": "WT, mdx23, or mdx52", "All nuclei (n)": "Nuclei of the animal after quality control"}
coldef4c.update({c: f"Nuclei of the animal assigned to {c}" for c in ca.columns})
sm4 = [sheet_meta("Proportions", "Per-animal percentage of each cell type, with all nuclei (20 types) and with excitatory projection neurons (6 types) as the denominator, by genotype.", P4, coldef4a, "Animal (n=4 per genotype)",
                  "Kruskal–Wallis test across the three genotypes and two-sided Mann–Whitney test of mdx52 against wild type on the per-animal percentages; Benjamini–Hochberg within each denominator.",
                  [S4["counts"], S4["props"], S4["script"]], ["No type reaches q<0.05."]),
       sheet_meta("PN_L6_Htr2c nuclei", "PN_L6_Htr2c nuclei by genotype, with the per-animal mean and range (Figure S10A).", H4, coldef4b, "Animal (n=4 per genotype)",
                  "Kruskal–Wallis test of the per-animal numbers across the three genotypes.", [S4["counts"]], []),
       sheet_meta("Nuclei per animal", "Nuclei of each cell type in each of the 12 animals, from which the percentages are computed.", A4, coldef4c, "Animal", "", [S4["counts"]], [])]
title4 = "Per-animal cell-type proportions by genotype"
readme4 = [("Title", title4), ("Sheets", "\n".join(f"{s['name']}: {s['description']}" for s in sm4))] + readme_block(sm4) + [
    ("Abbreviations", "BH, Benjamini–Hochberg; CT, corticothalamic; IN, interneuron; IT, intratelencephalic; ODC, oligodendrocytes; OPC, oligodendrocyte precursor cells; PN, projection neuron; SD, standard deviation; WT, wild type.")]
write_book(f"{OUTDIR}/Supplementary_Data_4.xlsx", readme4, [
    ("Proportions", P4, {**{c: "d2" for c in P4.columns if c.startswith("Mean") or c.startswith("SD")}, **{c: "gen" for c in P4.columns if " p " in c + " " or " q " in c + " "}}),
    ("PN_L6_Htr2c nuclei", H4, {"Animals (n)": "int", "PN_L6_Htr2c nuclei (n)": "int", "Mean nuclei per animal": "d1", "Minimum nuclei per animal": "int",
                                "Maximum nuclei per animal": "int", "Kruskal–Wallis p of per-animal counts (three genotypes)": "gen"}),
    ("Nuclei per animal", A4, {c: "int" for c in A4.columns if c not in ("Animal", "Genotype")})])
manifest_entry(4, title4, sm4, [])

# ==============================================================================================
# Supplementary Data 5: the 50 pseudo-bulk genes
# ==============================================================================================
R = f"{A}/2026-06-12_server_analysis/results"
MGI = f"{A}/2026-09-24_mgi_strict_orthology"
S5 = dict(direct=f"{R}/01_DESeq2_PB_mdx23_vs_mdx52.csv", a=f"{R}/01_DESeq2_PB_mdx23_vs_WT.csv", b=f"{R}/01_DESeq2_PB_mdx52_vs_WT.csv",
          pattern=f"{FA}/audit_pb/data/04_three_contrast_gene_patterns.csv", orth=f"{MGI}/results/orthology_map.tsv",
          sets_script=f"{MGI}/analysis_01_reference_sets.py", auditmem=f"{MGI}/audit/results/PB50_memberships.tsv",
          comp=f"{MGI}/results/composition_50.tsv", fg=f"{ROOT}/Manuscript/Doc/manuscript.md",
          draft1=f"{RB}/lookup/tables/L13_supp_data5_sheet1_draft.tsv", draft2=f"{RB}/lookup/tables/L13_supp_data5_sheet2_draft.tsv")
sys.path.insert(0, MGI)
from analysis_00_orthology_map import load_map
from analysis_01_reference_sets import hgnc_sets, symbol_sets
d5 = pd.read_csv(S5["direct"])
a5 = pd.read_csv(S5["a"])[["gene", "log2FoldChange", "lfcSE", "padj"]]
b5 = pd.read_csv(S5["b"])[["gene", "log2FoldChange", "padj"]]
a5.columns = ["gene", "l23", "se23", "p23"]; b5.columns = ["gene", "l52", "p52"]
sig = d5[d5.padj < 0.05].merge(a5, on="gene").merge(b5, on="gene").sort_values("padj").reset_index(drop=True)
assert len(sig) == 50
pat = pd.read_csv(S5["pattern"]).set_index("direct_gene")
step = sig.gene.map(pat["three_contrast_FDR_supported_candidate"]).astype(bool)
simple = (sig.padj < 0.05) & (sig.p52 < 0.05) & ~(sig.p23 < 0.05)
assert (simple == step).all() and step.sum() == 17
ci_lo = sig.l23 - 1.645 * sig.se23; ci_hi = sig.l23 + 1.645 * sig.se23
equiv = (ci_lo > -0.25) & (ci_hi < 0.25)
assert (equiv == sig.gene.map(pat["mdx23WT_equivalent_within_abs0.25"]).astype(bool)).all()
mp = load_map().set_index("gene"); Hs = hgnc_sets(); Ss = symbol_sets()
SETS = [("SynGO", "SynGO"), ("SynGO postsynaptic-only", "SynGO_post_only"), ("SFARI Score 1+2", "SFARI"), ("GenCC (neurodevelopmental)", "GENCC"),
        ("Gene2Phenotype (all panels)", "G2P_all"), ("Gene2Phenotype (DD panel)", "G2P_DD")]
hid = sig.gene.map(mp["strict_human_hgnc"]).fillna("")
mem = {}
for col, key in SETS:
    mem[col] = pd.Series([bool(h_) and h_ in Hs[key] for h_ in hid])
    upper = pd.Series([g_.upper() in Ss[key] for g_ in sig.gene])
    assert (mem[col] == upper).all(), col       # the uppercase join (Figure 5B script) gives the same sets within the 50
# functional groups: parsed from the author's sentence in Doc/manuscript.md (Supplementary Note 3 of the current version)
sent = [l for l in open(S5["fg"], encoding="utf-8") if l.startswith("Among the 31 pseudo-bulk genes lower in mdx52, postsynaptic")][0]
def genes_after(phrase, text):
    seg = text.split(phrase, 1)[1].split(".")[0]
    seg = re.split(r", and transcriptional regulators", seg)[0]
    return re.findall(r"\*([A-Z][A-Za-z0-9]+)\*", seg)
FG = {"Postsynaptic and synapse organization": genes_after("postsynaptic and synapse-organization genes included", sent),
      "ASD risk": genes_after("ASD-risk genes included", sent),
      "Transcriptional regulator": genes_after("transcriptional regulators included", sent)}
assert FG["Postsynaptic and synapse organization"] == ["Camk2a", "Cacng2", "Sipa1l1", "Pde10a", "Ptk2", "Rapgef2", "Kcnj6", "Rock2"]
assert FG["ASD risk"] == ["Camk2a", "Cacng2", "Gpc6", "Herc1"] and FG["Transcriptional regulator"] == ["Hivep1", "Maml3"]
P5 = pd.DataFrame({
    "Gene": sig.gene.astype(str), "baseMean": sig.baseMean, "log2FC mdx23 vs mdx52": sig.log2FoldChange, "lfcSE mdx23 vs mdx52": sig.lfcSE,
    "Wald statistic mdx23 vs mdx52": sig.stat, "p mdx23 vs mdx52": sig.pvalue, "padj mdx23 vs mdx52": sig.padj,
    "log2FC mdx23 vs WT": sig.l23, "lfcSE mdx23 vs WT": sig.se23, "padj mdx23 vs WT": sig.p23,
    "90% CI lower, log2FC mdx23 vs WT": ci_lo, "90% CI upper, log2FC mdx23 vs WT": ci_hi,
    "log2FC mdx52 vs WT": sig.l52, "padj mdx52 vs WT": sig.p52,
    "Direction in mdx52": np.where(sig.log2FoldChange > 0, "Lower", "Higher"),
    "Dp140-step pattern": step.map(yn), "mdx23 equivalent to WT": equiv.map(yn),
    "Human ortholog (MGI strict one-to-one)": sig.gene.map(mp["strict_human_symbol"]).fillna("").astype(str)})
for col, _ in SETS:
    P5[col] = mem[col].map(yn).values
four = ["SynGO", "SFARI Score 1+2", "GenCC (neurodevelopmental)", "Gene2Phenotype (all panels)"]
P5["Resources of the four (n)"] = sum(mem[c].astype(int) for c in four).values
P5["Functional group (author's classification)"] = ["; ".join(k for k, v in FG.items() if g_ in v) for g_ in sig.gene]
# agreement with the lookup draft (L13) and the saved independent membership table
dr = pd.read_csv(S5["draft1"], sep="\t")
assert list(dr.gene) == list(P5.Gene)
for c_, dc in [("log2FC mdx23 vs mdx52", "log2FoldChange"), ("padj mdx23 vs mdx52", "padj"), ("log2FC mdx23 vs WT", "log2FC_mdx23_vs_WT"), ("padj mdx52 vs WT", "padj_mdx52_vs_WT")]:
    assert np.allclose(P5[c_].values, dr[dc].values, rtol=1e-12)
for c_, dc in [("SynGO", "SynGO"), ("SynGO postsynaptic-only", "SynGO_postsynaptic_only"), ("SFARI Score 1+2", "SFARI_score1_2"), ("GenCC (neurodevelopmental)", "GenCC_NDD"),
               ("Gene2Phenotype (all panels)", "G2P_all_panels"), ("Gene2Phenotype (DD panel)", "G2P_DD_panel"), ("Dp140-step pattern", "Dp140_step_pattern"), ("mdx23 equivalent to WT", "mdx23_equivalent_to_WT")]:
    assert (P5[c_].eq("Yes").values == dr[dc].values).all(), c_
# check item 7 (data_requests.md): the |log2FC|>0.25 threshold excludes no gene at padj<0.05
abs_lfc = P5["log2FC mdx23 vs mdx52"].abs()
min_lfc = float(abs_lfc.min()); min_gene = P5.Gene[abs_lfc.idxmin()]
assert abs(float(dr["log2FoldChange"].abs().min()) - min_lfc) < 1e-12
assert int(((d5.padj < 0.05) & (d5.log2FoldChange.abs() > 0.25)).sum()) == int((d5.padj < 0.05).sum()) == 50
chk(5, "smallest |log2FC| among the 50 (handoff 7)", min_lfc, 0.4435, "(minimum /log2FoldChange/ 0.4435)", src="fda", dec=4)
chk(5, "all 50 above 0.44 (handoff 7)", int((abs_lfc > 0.44).all()), 1, "All 50 had |log2FC|>0.44, so the effect-size threshold was not binding.", src="doc")
tS2 = pd.read_csv(f"{ROOT}/Manuscript/Tables/TableS2_pseudobulk_50_genes.csv", comment="#")
assert list(tS2.gene) == list(P5.Gene) and np.allclose(tS2.CI90_low_mdx23_vs_WT.values, P5["90% CI lower, log2FC mdx23 vs WT"].values)
cm = pd.read_csv(S5["auditmem"], sep="\t"); cm = cm[cm["mode"] == "MGI strict 1:1"] if "MGI strict 1:1" in set(cm["mode"]) else cm[cm["mode"] == "uppercase"]
comp = pd.read_csv(S5["comp"], sep="\t").set_index("mode").loc["strict"]
low = P5[P5["Direction in mdx52"] == "Lower"]; high = P5[P5["Direction in mdx52"] == "Higher"]
chk(5, "50 genes", len(P5), 50, "identified 50 genes that differed at the Dp140-loss step (Benjamini–Hochberg padj<0.05), 31 lower and 19 higher in mdx52")
chk(5, "31 lower", len(low), 31, "31 lower and 19 higher in mdx52 (Figure 3B, Supplementary Data 5)")
chk(5, "19 higher", len(high), 19, "31 lower and 19 higher in mdx52 (Figure 3B, Supplementary Data 5)")
steplist = sorted(P5.Gene[P5["Dp140-step pattern"] == "Yes"])
chk(5, "Dp140-step genes", ", ".join(steplist), "Adam23, Cdyl2, Cntnap5b, Galnt9, Hivep1, Lrrk2, Maml3, Pamr1, Pde10a, Pdzd2, Pitpnm2, Ppm1e, Ptk2, Rock2, Sgsm1, Sipa1l1, Spred2",
    "The 17 are Adam23, Cdyl2, Cntnap5b, Galnt9, Hivep1, Lrrk2, Maml3, Pamr1, Pde10a, Pdzd2, Pitpnm2, Ppm1e, Ptk2, Rock2, Sgsm1, Sipa1l1, and Spred2")
chk(5, "equivalence genes", ", ".join(sorted(P5.Gene[P5["mdx23 equivalent to WT"] == "Yes"])), "Ppm1e, Sipa1l1", "held for only two of the 17, *Ppm1e* and *Sipa1l1*")
chk(5, "median log2FC lower genes (mdx23 over mdx52)", low["log2FC mdx23 vs mdx52"].median(), 0.69, "(median log2FC 0.69 for mdx23 over mdx52)", dec=2)
chk(5, "median log2FC lower genes (mdx23 over WT)", low["log2FC mdx23 vs WT"].median(), 0.15, "(0.15 for mdx23 over wild type, positive in 24 of 31", dec=2)
chk(5, "positive in 24 of 31", int((low["log2FC mdx23 vs WT"] > 0).sum()), 24, "positive in 24 of 31; Supplementary Data 5")
for col, v in [("SynGO", 16), ("Gene2Phenotype (all panels)", 11), ("SFARI Score 1+2", 8), ("GenCC (neurodevelopmental)", 7)]:
    chk(5, f"{col} count", int(P5[col].eq("Yes").sum()), v, "SynGO 16, G2P 11, SFARI 8, GenCC 7; 24 of the 50 are in at least one resource and *Camk2a* in all four")
    cmk = {"SynGO": "SynGO", "Gene2Phenotype (all panels)": "G2P_all", "SFARI Score 1+2": "SFARI", "GenCC (neurodevelopmental)": "GENCC"}[col]
    assert set(P5.Gene[P5[col] == "Yes"]) == set(cm.loc[cm[cmk].astype(str) == "True", "gene"]), col
assert [int(comp[k]) for k in ("SFARI_n", "SynGO_n", "GENCC_n", "G2P_all_n", "SynGO_post_only_n", "any_of_4")] == [
    int(P5[c].eq("Yes").sum()) for c in ("SFARI Score 1+2", "SynGO", "GenCC (neurodevelopmental)", "Gene2Phenotype (all panels)", "SynGO postsynaptic-only")] + [int((P5["Resources of the four (n)"] > 0).sum())]
chk(5, "at least one resource", int((P5["Resources of the four (n)"] > 0).sum()), 24, "24 of the 50 are in at least one resource and *Camk2a* in all four")
chk(5, "all four", ", ".join(P5.Gene[P5["Resources of the four (n)"] == 4]), "Camk2a", "24 of the 50 are in at least one resource and *Camk2a* in all four")
syl = set(low.Gene[low.SynGO == "Yes"]); syh = set(high.Gene[high.SynGO == "Yes"])
chk(5, "SynGO lower examples", int({"Cacng2", "Kcnj6", "Sipa1l1"} <= syl), 1, "The SynGO genes lower in mdx52 included *Cacng2*, *Kcnj6*, and *Sipa1l1*")
chk(5, "SynGO higher examples", int({"Cttnbp2", "Homer1", "Nectin3"} <= syh), 1, "those higher included *Cttnbp2*, *Homer1*, and *Nectin3*")
chk(5, "SynGO lower 11", ", ".join(sorted(syl)), "Cacng2, Camk2a, Gpc6, Kcnj6, Lrrk2, Pde10a, Prkce, Ptk2, Rapgef2, Rock2, Sipa1l1",
    "Lower in mdx52 (11): *Cacng2*, *Camk2a*, *Gpc6*, *Kcnj6*, *Lrrk2*, *Pde10a*, *Prkce*, *Ptk2*, *Rapgef2*, *Rock2*, and *Sipa1l1*", src="spec")
chk(5, "SFARI lower = ASD-risk group", ", ".join(sorted(low.Gene[low["SFARI Score 1+2"] == "Yes"])), ", ".join(sorted(FG["ASD risk"])), "ASD-risk genes included *Camk2a*, *Cacng2*, *Gpc6*, and *Herc1*", src="doc")
chk(5, "Cntnap5b no ortholog", P5.set_index("Gene").loc["Cntnap5b", "Human ortholog (MGI strict one-to-one)"], "", "*Cntnap5b*, one of three mouse paralogs of *CNTNAP5*, has no one-to-one human ortholog", src="spec")
assert (P5["Gene2Phenotype (all panels)"] == P5["Gene2Phenotype (DD panel)"]).all()
assert set(["Homer1", "Nectin3", "Dcx", "Nr4a1", "Egr3", "Cttnbp2"]) <= set(high.Gene)
for gg in FG["Postsynaptic and synapse organization"]:
    assert P5.set_index("Gene").loc[gg, "SynGO"] == "Yes" and P5.set_index("Gene").loc[gg, "Direction in mdx52"] == "Lower"
# check item 23 (data_requests.md): Results and Discussion of the third version cite Supplementary Data 5 for the eight genes
pg = sorted(P5.Gene[P5["Functional group (author's classification)"].str.contains("Postsynaptic and synapse organization", regex=False)])
chk(5, "postsynaptic and synapse-organization group (handoff 23)", ", ".join(pg), "Cacng2, Camk2a, Kcnj6, Pde10a, Ptk2, Rapgef2, Rock2, Sipa1l1",
    "the eight postsynaptic and synapse-organization genes *Cacng2*, *Camk2a*, *Kcnj6*, *Pde10a*, *Ptk2*, *Rapgef2*, *Rock2*, and *Sipa1l1*", src="ms3")
chk(5, "the eight carry SynGO membership (handoff 23)", int(P5.set_index("Gene").loc[pg, "SynGO"].eq("Yes").sum()), 8,
    "The SynGO genes lower in mdx52 included the eight postsynaptic and synapse-organization genes", src="ms3")
chk(5, "the eight are lower in mdx52 (handoff 23)", int(P5.set_index("Gene").loc[pg, "Direction in mdx52"].eq("Lower").sum()), 8,
    "A postsynaptic complex could organize the eight postsynaptic and synapse-organization genes lower at animal-level significance", src="ms3")
n_post_only = int(P5.set_index("Gene").loc[pg, "SynGO postsynaptic-only"].eq("Yes").sum())
# sheet 2: named genes outside the 50
NAMED = ["Hivep2", "Cadm1", "Clstn2", "Lrrtm3", "Tenm4", "Dlgap2", "Nrgn", "Adgrb1", "Kcnd3", "Gria1", "Grin2b", "Zfp148"]
o5 = d5.set_index("gene").loc[NAMED].reset_index().merge(a5, on="gene", how="left").merge(b5, on="gene", how="left")
O5 = pd.DataFrame({"Gene": o5.gene.astype(str), "baseMean": o5.baseMean, "log2FC mdx23 vs mdx52": o5.log2FoldChange, "lfcSE mdx23 vs mdx52": o5.lfcSE,
                   "Wald statistic mdx23 vs mdx52": o5.stat, "p mdx23 vs mdx52": o5.pvalue, "padj mdx23 vs mdx52": o5.padj,
                   "Direction in mdx52": np.where(o5.log2FoldChange > 0, "Lower", "Higher"),
                   "log2FC mdx23 vs WT": o5.l23, "padj mdx23 vs WT": o5.p23, "log2FC mdx52 vs WT": o5.l52, "padj mdx52 vs WT": o5.p52})
dr2 = pd.read_csv(S5["draft2"], sep="\t")
assert list(dr2.gene) == NAMED and np.allclose(dr2.padj.values, O5["padj mdx23 vs mdx52"].values)
assert (O5["padj mdx23 vs mdx52"] >= 0.05).all()
oi = O5.set_index("Gene")
chk(5, "Hivep2 padj", oi.loc["Hivep2", "padj mdx23 vs mdx52"], 0.064, "*Hivep2* transcript did not reach animal-level significance (padj=0.064; Supplementary Data 5)", sig=2)
chk(5, "Cadm1 padj", oi.loc["Cadm1", "padj mdx23 vs mdx52"], 0.34, "*Cadm1* 0.34", src="spec", sig=2)
chk(5, "Clstn2/Lrrtm3/Tenm4 padj range", f"{oi.loc[['Clstn2','Lrrtm3','Tenm4'], 'padj mdx23 vs mdx52'].min():.2f}-{oi.loc[['Clstn2','Lrrtm3','Tenm4'], 'padj mdx23 vs mdx52'].max():.2f}", "0.20-0.38",
    "*Clstn2*, *Lrrtm3*, and *Tenm4* 0.20–0.38", src="spec")
chk(5, "eight genes below significance move lower in mdx52", int((oi.loc[["Dlgap2", "Nrgn", "Adgrb1", "Clstn2", "Kcnd3", "Lrrtm3", "Gria1", "Grin2b"], "Direction in mdx52"] == "Lower").all()), 1,
    "Below animal-level significance, *Dlgap2*, *Nrgn*, *Adgrb1*, *Clstn2*, *Kcnd3*, *Lrrtm3*, *Gria1*, and *Grin2b* moved in the same direction.", src="doc")
coldef5 = {"Gene": "Mouse gene symbol", "baseMean": "DESeq2 mean of normalized counts over the 12 animal pseudo-bulk samples",
           "log2FC mdx23 vs mdx52": "DESeq2 log2 fold change log2(mdx23/mdx52); positive means lower expression in mdx52",
           "lfcSE mdx23 vs mdx52": "Standard error of that log2 fold change", "Wald statistic mdx23 vs mdx52": "DESeq2 Wald statistic",
           "p mdx23 vs mdx52": "DESeq2 Wald p", "padj mdx23 vs mdx52": "Benjamini–Hochberg adjusted p (DESeq2 independent filtering)",
           "log2FC mdx23 vs WT": "log2(mdx23/WT), same DESeq2 model", "lfcSE mdx23 vs WT": "Standard error of log2(mdx23/WT)", "padj mdx23 vs WT": "Adjusted p of mdx23 vs WT",
           "90% CI lower, log2FC mdx23 vs WT": "log2FC mdx23 vs WT − 1.645 × lfcSE", "90% CI upper, log2FC mdx23 vs WT": "log2FC mdx23 vs WT + 1.645 × lfcSE",
           "log2FC mdx52 vs WT": "log2(mdx52/WT), same DESeq2 model", "padj mdx52 vs WT": "Adjusted p of mdx52 vs WT",
           "Direction in mdx52": "Lower or Higher in mdx52 than in mdx23",
           "Dp140-step pattern": "Yes if padj<0.05 in the direct contrast and in mdx52 vs WT but not in mdx23 vs WT (17 genes)",
           "mdx23 equivalent to WT": "Yes if the 90% CI of log2FC mdx23 vs WT lies within ±0.25 log2 units (2 genes)",
           "Human ortholog (MGI strict one-to-one)": "Human ortholog under MGI one-to-one orthology unique in both directions; empty where none",
           "SynGO": "Ortholog in SynGO (v1.3)", "SynGO postsynaptic-only": "Ortholog in the postsynaptic-only SynGO compartment",
           "SFARI Score 1+2": "Ortholog in SFARI Gene with score 1 or 2", "GenCC (neurodevelopmental)": "Ortholog in the GenCC neurodevelopmental set",
           "Gene2Phenotype (all panels)": "Ortholog in Gene2Phenotype, all panels (the set of Figure 5B)", "Gene2Phenotype (DD panel)": "Ortholog in the Gene2Phenotype developmental disorders panel",
           "Resources of the four (n)": "Number of SynGO, SFARI Score 1+2, GenCC, and Gene2Phenotype (all panels) containing the ortholog",
           "Functional group (author's classification)": "Group assigned by the authors to genes lower in mdx52; a gene can carry two groups (semicolon-separated); empty for other genes"}
sm5 = [sheet_meta("50 genes", "The 50 genes at padj<0.05 in the per-animal pseudo-bulk mdx23 vs mdx52 contrast in PN_L6_Htr2c, with the vs-WT estimates, the Dp140-step and equivalence flags, resource membership, and functional group.", P5, coldef5,
                  "Animal (per-mouse pseudo-bulk, four animals per genotype)", "DESeq2 Wald test on per-mouse pseudo-bulk counts (design ~ genotype, three genotypes), Benjamini–Hochberg adjustment.",
                  [S5["direct"], S5["a"], S5["b"], S5["pattern"], S5["orth"], S5["sets_script"], S5["auditmem"], S5["fg"]],
                  [f"Genes were called at padj<0.05 with |log2FC|>0.25. The smallest |log2FC| among the 50 genes is {min_lfc:.2f} ({min_lfc:.4f}, {min_gene}), so the |log2FC|>0.25 threshold excludes no gene at padj<0.05.",
                   "Resource membership is that of the MGI one-to-one human ortholog joined on the HGNC identifier; within the 50 genes it equals the uppercase-symbol join used for Figure 5B. Cntnap5b, one of three mouse paralogs of CNTNAP5, has no one-to-one human ortholog and is in none of the resources.",
                   "The functional group column is the authors' classification and not an analysis output. Every gene of the postsynaptic and synapse-organization group is a SynGO gene lower in mdx52, and the ASD-risk group is the set of SFARI Score 1+2 genes lower in mdx52.",
                   f"The Gene2Phenotype all-panel and DD-panel sets contain the same {int(P5['Gene2Phenotype (all panels)'].eq('Yes').sum())} of the 50 genes.",
                   f"The {len(high)} genes higher in mdx52 include Homer1, Nectin3, Dcx, Nr4a1, Egr3, and Cttnbp2."]),
       sheet_meta("Genes outside the 50", "Pseudo-bulk statistics of the genes named in the text that are outside the 50 (padj ≥ 0.05 in the direct contrast).", O5,
                  {k: coldef5[k] for k in O5.columns if k in coldef5}, "Animal (per-mouse pseudo-bulk)", "As in the 50 genes sheet.", [S5["direct"], S5["a"], S5["b"]],
                  ["All 12 genes have padj ≥ 0.05 in the direct contrast; Zfp148 is listed as the transcription factor of a candidate regulon."])]
title5 = "The 50 genes of the per-animal pseudo-bulk mdx23 vs mdx52 contrast in PN_L6_Htr2c, with the mdx23 vs wild-type and mdx52 vs wild-type estimates for the same genes"
readme5 = [("Title", title5), ("Sheets", "\n".join(f"{s['name']}: {s['description']}" for s in sm5))] + readme_block(sm5) + [
    ("Abbreviations", "ASD, autism spectrum disorder; CI, confidence interval; DD, developmental disorders; GenCC, Gene Curation Coalition; HGNC, HUGO Gene Nomenclature Committee; MGI, Mouse Genome Informatics; SFARI, Simons Foundation Autism Research Initiative; SynGO, synaptic gene ontology; WT, wild type.")]
fmt5 = {"baseMean": "d1", **{c: "d3" for c in P5.columns if c.startswith("log2FC") or c.startswith("lfcSE") or c.startswith("90% CI") or c.startswith("Wald")},
        **{c: "gen" for c in P5.columns if c.startswith("p ") or c.startswith("padj")}, "Resources of the four (n)": "d0"}
write_book(f"{OUTDIR}/Supplementary_Data_5.xlsx", readme5, [("50 genes", P5, fmt5), ("Genes outside the 50", O5, {k: v for k, v in fmt5.items() if k in O5.columns})])
manifest_entry(5, title5, sm5, [
    "Functional group column: parsed from the author's sentence in Doc/manuscript.md (Supplementary Note 3 of the current version): postsynaptic and synapse organization = Camk2a, Cacng2, Sipa1l1, Pde10a, Ptk2, Rapgef2, Kcnj6, Rock2; ASD risk = Camk2a, Cacng2, Gpc6, Herc1; transcriptional regulators = Hivep1, Maml3.",
    "The list of genes in the second sheet (genes named in the text outside the 50) is taken from the manuscript text; their values are computed."])

# ==============================================================================================
# Supplementary Data 6: the 136-gene cell-wise signature
# ==============================================================================================
S6 = dict(cell=f"{A}/2026-06-19_additional_9_analyses/F3_v5_DP140_effect_136.csv", direct=S5["direct"],
          conc=f"{FA}/J_pseudobulk_primary/RESULTS.md", conc_script=f"{FA}/J_pseudobulk_primary/analysis_pseudobulk_primary.py")
cw = pd.read_csv(S6["cell"])
assert len(cw) == 321
cw = cw[cw.p_val_adj < 0.05].sort_values("p_val_adj").reset_index(drop=True)
tS3 = pd.read_csv(f"{ROOT}/Manuscript/Tables/TableS3_cellwise_136_genes.csv", comment="#")
assert list(tS3.gene) == list(cw.gene) and np.allclose(tS3.avg_log2FC.values, cw.avg_log2FC.values)
# pct.1 is mdx23: FindMarkers(ident.1 = "mdx23", ident.2 = "mdx52") (lookup L12); the orientation is confirmed by the data:
# the dp140_effect label (Down = lower on Dp140 loss) follows the sign of avg_log2FC, which agrees in sign with the pseudo-bulk log2(mdx23/mdx52)
assert ((cw.avg_log2FC > 0) == (cw.dp140_effect == "DP140_loss_Down")).all()
assert (np.sign(cw.avg_log2FC) == np.sign(cw["pct.1"] - cw["pct.2"])).mean() > 0.9
dd = d5.drop_duplicates("gene").set_index("gene")
pbl = cw.gene.map(dd["log2FoldChange"]); pbp = cw.gene.map(dd["padj"]); inpb = cw.gene.isin(dd.index)
status = np.where(~inpb, "Not in the pseudo-bulk table", np.where(pbp.isna(), "Tested; padj not computed (DESeq2 independent filtering)", "Tested"))
pb50 = set(sig.gene)
C6 = pd.DataFrame({"Gene": cw.gene.astype(str), "avg log2FC mdx23 vs mdx52 (cell-wise)": cw.avg_log2FC, "p (Wilcoxon rank-sum)": cw.p_val,
                   "Bonferroni-adjusted p": cw.p_val_adj, "Fraction of nuclei expressing, mdx23": cw["pct.1"], "Fraction of nuclei expressing, mdx52": cw["pct.2"],
                   "Direction in mdx52": np.where(cw.avg_log2FC > 0, "Lower", "Higher"),
                   "Pseudo-bulk log2FC mdx23 vs mdx52": pbl, "Pseudo-bulk padj mdx23 vs mdx52": pbp, "Pseudo-bulk status": status,
                   "Among the 50 pseudo-bulk genes": cw.gene.isin(pb50).map(yn)})
assert status.tolist().count("Tested") + status.tolist().count("Tested; padj not computed (DESeq2 independent filtering)") == 136
chk(6, "136 genes", len(C6), 136, "gave a descriptive ranking of 136 genes, 113 lower and 23 higher in mdx52")
chk(6, "113 lower", int((C6["Direction in mdx52"] == "Lower").sum()), 113, "gave a descriptive ranking of 136 genes, 113 lower and 23 higher in mdx52")
chk(6, "23 higher", int((C6["Direction in mdx52"] == "Higher").sum()), 23, "gave a descriptive ranking of 136 genes, 113 lower and 23 higher in mdx52")
chk(6, "40 of the 50", int(C6["Among the 50 pseudo-bulk genes"].eq("Yes").sum()), 40, "40 of the 50 pseudo-bulk genes were among them")
chk(6, "sign agreement", int((np.sign(C6["avg log2FC mdx23 vs mdx52 (cell-wise)"]) == np.sign(C6["Pseudo-bulk log2FC mdx23 vs mdx52"])).sum()), 136,
    "All 136 genes matched the pseudo-bulk direction at the Dp140-loss step (Spearman rho=0.76)")
rho = stats.spearmanr(C6["avg log2FC mdx23 vs mdx52 (cell-wise)"], C6["Pseudo-bulk log2FC mdx23 vs mdx52"]).statistic
chk(6, "Spearman rho cell-wise vs pseudo-bulk", rho, 0.76, "All 136 genes matched the pseudo-bulk direction at the Dp140-loss step (Spearman rho=0.76)", dec=2)
jr = open(S6["conc"]).read()
rho_saved = float(re.search(r"Spearman rho of LFCs ([0-9.]+)", jr).group(1)); top5 = float(re.search(r"fraction of Down-113 in the top 5% of the ranking: ([0-9.]+)", jr).group(1))
assert abs(rho - rho_saved) < 5e-4
chk(6, "96% of the 113 lower genes in the animal-level top 5% (saved output)", top5 * 100, 96, "96% of the 113 lower genes ranked in the animal-level top 5%", dec=0)
bf = (cw.p_val_adj / cw.p_val)[cw.p_val_adj < 1]
chk(6, "Bonferroni factor = genes in the object", int(round(bf.median())), 21823, "The adjusted p is Bonferroni over all 21,823 genes in the object (Methods).", src="spec")
assert np.allclose(bf, 21823, rtol=1e-6)
ci6 = C6.set_index("Gene")
for gg, lfc, pa, snip in [("Gria1", 0.40, 4.6e-10, "*Gria1* 0.40 (4.6×10⁻¹⁰)"), ("Grm8", 0.39, 0.0042, "*Grm8* 0.39 (0.0042)"), ("Tenm4", 0.27, 0.0035, "*Tenm4* 0.27 (0.0035)")]:
    chk(6, f"{gg} cell-wise log2FC", ci6.loc[gg, "avg log2FC mdx23 vs mdx52 (cell-wise)"], lfc, snip, src="spec", dec=2)
    chk(6, f"{gg} adjusted p", ci6.loc[gg, "Bonferroni-adjusted p"], pa, snip, src="spec", sig=2)
chk(6, "nuclei in the test = mdx23 + mdx52 PN_L6_Htr2c nuclei", int(hi.loc["mdx23", "PN_L6_Htr2c nuclei (n)"] + hi.loc["mdx52", "PN_L6_Htr2c nuclei (n)"]), 2001,
    "Seurat FindMarkers, Wilcoxon rank-sum test on 2,001 nuclei.", src="spec")
coldef6 = {"Gene": "Mouse gene symbol", "avg log2FC mdx23 vs mdx52 (cell-wise)": "Seurat FindMarkers average log2 fold change, mdx23 over mdx52; positive means lower expression in mdx52",
           "p (Wilcoxon rank-sum)": "Two-sided Wilcoxon rank-sum p with nuclei as observations", "Bonferroni-adjusted p": f"p × {int(round(bf.median())):,} (all genes in the object), capped at 1",
           "Fraction of nuclei expressing, mdx23": "Fraction (0-1) of mdx23 PN_L6_Htr2c nuclei with at least one count (Seurat pct.1)",
           "Fraction of nuclei expressing, mdx52": "Fraction (0-1) of mdx52 PN_L6_Htr2c nuclei with at least one count (Seurat pct.2)",
           "Direction in mdx52": "Lower or Higher in mdx52 than in mdx23",
           "Pseudo-bulk log2FC mdx23 vs mdx52": "DESeq2 log2(mdx23/mdx52) of the per-mouse pseudo-bulk contrast (Supplementary Data 5)",
           "Pseudo-bulk padj mdx23 vs mdx52": "Adjusted p of that contrast; empty where DESeq2 independent filtering set no padj",
           "Pseudo-bulk status": "Whether the gene was in the pseudo-bulk test and received a padj",
           "Among the 50 pseudo-bulk genes": "Yes if the gene is one of the 50 genes at pseudo-bulk padj<0.05"}
sm6 = [sheet_meta("136 genes", "The 136 genes at Bonferroni-adjusted p<0.05 and |avg log2FC|>0.25 in the cell-wise mdx23 vs mdx52 comparison in PN_L6_Htr2c, with the pseudo-bulk estimates of the same contrast.", C6, coldef6,
                  "Nucleus (cell-wise; not an animal-level inference)", f"Seurat FindMarkers, two-sided Wilcoxon rank-sum test on the {int(hi.loc['mdx23', 'PN_L6_Htr2c nuclei (n)'] + hi.loc['mdx52', 'PN_L6_Htr2c nuclei (n)']):,} mdx23 and mdx52 PN_L6_Htr2c nuclei (min.pct 0.1, logfc.threshold 0.25), Bonferroni over all genes of the object; reported as a sensitivity analysis.",
                  [S6["cell"], S6["direct"], S6["conc"], S6["conc_script"]],
                  [f"All {len(C6)} genes agree in direction with the pseudo-bulk contrast (Spearman rho {rho:.2f} between the two log2 fold changes); {int(C6['Among the 50 pseudo-bulk genes'].eq('Yes').sum())} of the 50 pseudo-bulk genes are among them.",
                   f"Of the {int((C6['Direction in mdx52'] == 'Lower').sum())} genes lower in mdx52, {top5 * 100:.0f}% rank in the top 5% of the pseudo-bulk ranking by Wald statistic over the expressed genes."])]
title6 = "The 136-gene cell-wise signature of the mdx23 vs mdx52 contrast in PN_L6_Htr2c, reported as a sensitivity analysis"
readme6 = [("Title", title6), ("Sheets", "\n".join(f"{s['name']}: {s['description']}" for s in sm6))] + readme_block(sm6) + [
    ("Abbreviations", "log2FC, log2 fold change; padj, adjusted p.")]
write_book(f"{OUTDIR}/Supplementary_Data_6.xlsx", readme6, [("136 genes", C6, {
    "avg log2FC mdx23 vs mdx52 (cell-wise)": "d3", "p (Wilcoxon rank-sum)": "gen", "Bonferroni-adjusted p": "gen", "Fraction of nuclei expressing, mdx23": "d3",
    "Fraction of nuclei expressing, mdx52": "d3", "Pseudo-bulk log2FC mdx23 vs mdx52": "d3", "Pseudo-bulk padj mdx23 vs mdx52": "gen"})])
manifest_entry(6, title6, sm6, [
    "Note text: the 96% of the 113 lower genes in the pseudo-bulk top 5% is read from the saved output J_pseudobulk_primary/RESULTS.md, not recomputed here."])

# ----------------------------------------------------------------------------------------------
# report tables (b)-(d), kept in the manifest as data
UNFILLED = {
    3: [("Marker detection: a 17th marker", "The primary output (MARKERS list of analysis_pt_ct_markers.R) has 16 markers (15 layer and projection-class markers and Htr2c); no 17th exists."),
        ("Marker detection by genotype", "The primary output pools the three genotypes (lookup L10); not required by the specification.")],
    2: [("DP140 by cluster and stage: D89 DP140 cells for the 19 clusters", "The D89 run (21792_D89) has no Iso-Seq measurement; empty with a note."),
        ("Regional check: SKOR2 and FOXP2 for the organoid rows", "The joint processing of the six runs tabulated eight shared markers; SKOR2 and FOXP2 per cluster are in the Source Data of Figure 2D.")],
    1: [("Two-group contrasts: rate ratio, odds ratio, and Woolf interval of FCtx2 PacBio sub-clusters", "1 of 36 against 0 of 35; a zero cell makes them not estimable; Fisher p is given."),
        ("Layer classes: Cochran–Armitage p of the pooled rows", "The trend test is per donor; the pooled rows carry only the donor-adjusted logistic models.")],
    5: [("50 genes: human ortholog of Cntnap5b", "No MGI one-to-one ortholog (one of three mouse paralogs of CNTNAP5).")],
    6: [("136 genes: pseudo-bulk padj of 8 genes", f"DESeq2 independent filtering set no padj for {int((C6['Pseudo-bulk status'] != 'Tested').sum())} genes; log2FC is given and the status column says so.")],
    4: [],
}
DESCRIPTION_ADD = {
    1: "Add the third sheet (Two-group contrasts): HTR2C+ L5/6 against every other FCtx1 nucleus (published PacBio calls, 15 of 80 against 176 of 7,975, rate ratio 8.5, Fisher p=4.2E-10), excitatory against inhibitory neurons on Nanopore per donor, and sub-clusters 0+2 against 1+3+4 per donor and platform, all by two-sided Fisher's exact test with the sample odds ratio and Woolf interval. The second sheet holds both donors with the two-sided Cochran–Armitage trend test of each; the first sheet has a per-donor layer trend p column.",
    2: "Five sheets: Regional check (new; the six organoids of the source study with 28126_D84 marked as excluded, and the 19 clusters of the analysis), Cells per category (the categories of the annotation table), DP140 by cluster and stage, Cluster 1 vs other cells (Figure 2F Fisher tests at D137 and D145, with the pooled and forebrain-projected rows), and HTR2C by cluster and stage. All values are from the analysis without 28126_D84.",
    3: "The second sheet gives 16 markers, not six (Tshz2, Cpne7, Etv1, Rorb, Satb2, Cux2, Fezf2, Bcl11b, Crym, Npr3, Bcl6, Syt6, Foxp2, Tle4, Ntng2, Htr2c), as the percentage of nuclei pooled over genotypes.",
    4: "The mdx23 standard deviation is added; a third sheet gives the nuclei of each cell type per animal; the second sheet has the Kruskal–Wallis p of the per-animal PN_L6_Htr2c numbers.",
    5: "Added columns: direction, human ortholog (MGI strict one-to-one), postsynaptic-only SynGO, Gene2Phenotype DD panel, and the number of the four resources. The functional group column is the authors' classification. The second sheet has 12 genes named in the text outside the 50, with the log2FC and padj of all three contrasts.",
    6: "Column headers name the genotype of each expressing fraction (pct.1 = mdx23, pct.2 = mdx52); a pseudo-bulk status column and an in-the-50 flag are added; add Figure S10C to the related figures.",
}
DISCREPANCIES = [
    dict(where=f"All {sum(len(v) for v in CHECKS.values())} checks", manuscript="values of the text, legends, lookup, and specification", primary="all agree", judgment="no true discrepancy"),
    dict(where="actions.md L10 and C-section R1-23 (20 cell types x 17 markers)", manuscript="17 markers", primary="16 markers in marker_detection_by_celltype.csv", judgment="miscount in the task text; the manuscript text does not say 17"),
    dict(where="Figure 2F legend, 95% CI 3.2-13.7 and 3.0-13.6", manuscript="OR 6.7 and 6.4 with these intervals", primary="the intervals are exact conditional intervals; sample OR 6.71 and 6.43, conditional MLE OR 6.71 and 6.43", judgment="method difference only; both kinds are named in Supplementary Data 2"),
    dict(where="Supplementary Data 2, Cluster 1 vs other cells, pooled and forebrain rows", manuscript="summary document of the reanalysis (R fisher.test): 6.50 (3.90-10.77) and 6.09 (3.54-10.53)", primary="scipy conditional exact intervals 3.90-10.78 and 3.54-10.52; a root of the noncentral hypergeometric tail at xtol 1e-14 gives 10.776 and 10.523", judgment="R uniroot tolerance (about 1e-4 on the reciprocal scale) moves the upper limit by 0.01; the sheet keeps the scipy limits; counts, odds ratios, p values, and the per-stage intervals agree"),
    dict(where="Supplementary Data 2, Regional check, organoid rows", manuscript="9,018, 2,321, and 6,588 cells in the analysis", primary="9,019, 2,322, and 6,589 cells in the joint processing of the six runs", judgment="one cell with exactly 5,000 detected genes per run (checked on ncnp-linux, 2026-12-08: SRR23933209 ATTTCACAGCCTATTG-1, SRR25656343 TGTTACTGTCTCTCCA-1, SRR25656344 ATCCTATCATGCACTA-1); inclusive bounds there, strict bounds in Seurat; stated in the sheet note"),
    dict(where="09_FCtx1_meta_full.csv is_DP140", manuscript="191 published calls (15 of 80, 176 of 7,975, 45 in L4)", primary="is_DP140 flags 192 nuclei; the extra TCCGATCCAGGAGGTT (Ex_Neuron_L4, HTR2C-) is not on the published list", judgment="manuscript values are those of the published list and correct; the meta flag should not be used"),
]
# description_points: what the description of each file must say (for the writer of the Description of Additional
# Supplementary Files). Every number is taken from the tables built above.
_f1 = D1b[D1b.Donor == "FCtx1"]; _f2 = D1b[D1b.Donor == "FCtx2"]
_rates = lambda d: ", ".join(f"{r['Layer class']} {int(r['DP140+ nuclei on Nanopore (n)'])} of {int(r['Nuclei on the published DMD-positive list (n)'])} ({r['DP140+ (%)']:.1f}%)" for _, r in d.iterrows())
_c1s = H2[H2["Seurat cluster"] == 1].set_index("Stage"); _oth = H2[H2["Row type"] == "Other cells × stage"].set_index("Stage")
DESCRIPTION_POINTS = {
    1: [f"Title: {title1}.",
        f"Three sheets (the current description names two): Layer classes, DMD-positive list, Two-group contrasts. The unit is the nucleus throughout; all tests are descriptive of the two donors.",
        f"Sheet Layer classes: {len(L1)} rows, one per layer class (L2/3, L4, L5/6) of one donor and long-read call set (FCtx1 PacBio published calls, FCtx1 PacBio junction rule, FCtx1 Nanopore, FCtx2 Nanopore, FCtx2 PacBio, and both donors on Nanopore with donor as a covariate). Columns: nuclei, DP140+ nuclei, rate, median short-read UMI count, unadjusted and UMI-adjusted odds ratios against L2/3 with Wald 95% CI and p, the odds ratio per log10 UMI count, and the per-donor Cochran–Armitage trend p.",
        "Tests on Layer classes: logistic regression (binomial GLM, logit link; layer class with or without log10 short-read UMI count; donor as a covariate in the pooled rows), Wald intervals and two-sided Wald p; two-sided Cochran–Armitage trend test (scores 0, 1, 2; no continuity correction).",
        "Layer classes holds the denominators and DP140+ counts of Figure 1C; the FCtx1 PacBio published-call rows hold the rates of Figure S1C and Figure S2B. The FCtx2 PacBio rows are descriptive only (fewer than 20 DP140+ nuclei).",
        f"Sheet DMD-positive list: {len(D1b)} rows (two donors × three layer classes), restricted to nuclei on the source study's published DMD-positive barcode list; columns: listed nuclei, Nanopore DP140+ nuclei, rate, and the two-sided Cochran–Armitage z and p per donor. FCtx1: {_rates(_f1)}, z={_f1['Cochran–Armitage z (donor)'].iloc[0]:.2f}, p={_f1['Cochran–Armitage two-sided p (donor)'].iloc[0]:.1g}. FCtx2: {_rates(_f2)}, z={_f2['Cochran–Armitage z (donor)'].iloc[0]:.2f}, p={_f2['Cochran–Armitage two-sided p (donor)'].iloc[0]:.2f}. Results cites the FCtx1 rates and p.",
        f"Sheet Two-group contrasts: {len(C1)} rows: HTR2C+ Ex_Neuron_L56 nuclei against every other FCtx1 nucleus on the published PacBio calls ({x_htr['Group 1 DP140+ (n)']} of {x_htr['Group 1 nuclei (n)']}, {x_htr['Group 1 DP140+ (%)']:.1f}%, against {x_htr['Group 2 DP140+ (n)']} of {x_htr['Group 2 nuclei (n)']:,}, {x_htr['Group 2 DP140+ (%)']:.1f}%; rate ratio {x_htr['Rate ratio (group 1 / group 2)']:.1f}, which is not an odds ratio; two-sided Fisher p={x_htr['Fisher exact two-sided p']:.1e}), excitatory against inhibitory neurons per donor on Nanopore (Figure S1B), and Ex_Neuron_L56 sub-clusters 0 and 2 against 1, 3, and 4 per donor and platform (Figure S7B).",
        "Tests on Two-group contrasts: two-sided Fisher's exact test of each 2×2 table, sample odds ratio with the Woolf 95% CI, and the rate ratio; the odds ratio and interval are empty where a cell is zero (FCtx2 PacBio sub-clusters).",
        "Notes: cell types are the final annotation of the source study; HTR2C+ is at least one short-read HTR2C count; related to Figure 1C, Figure 1D, Figure S1B, Figure S1C, Figure S2B, Figure S5C, and Figure S7B."],
    2: [f"Title: {title2}.",
        "Five sheets: Regional check, Cells per category, DP140 by cluster and stage, Cluster 1 vs other cells, HTR2C by cluster and stage. The unit is the cell, with one organoid per stage, except in Regional check (organoid or cluster; descriptive). Each profiled stage came from a different iPSC line.",
        f"Sheet Regional check: {len(R2)} rows, the six organoids of the source study (28126_D84 excluded from the analysis, 19101_D81 and 28126_D154 not reanalyzed) and the {len(CL)} clusters of the analysis; columns: cells, detection of {', '.join(MK)}, and the share of cells projected to each region of a first-trimester whole-brain atlas (Braun et al. 2023). 28126_D84: {int(round(_d84['FOXG1+ cells (%)'] * _d84['Cells (n)'] / 100))} FOXG1+ cells of {int(_d84['Cells (n)']):,}, {_d84['Projected to the cerebellum or hindbrain (%)']:.1f}% projected to the cerebellum or hindbrain, against {rg.loc['19101_D137', 'Projected to the cerebellum or hindbrain (%)']:.1f}% (19101_D137) and {rg.loc['21792_D145', 'Projected to the cerebellum or hindbrain (%)']:.1f}% (21792_D145).",
        f"Sheet Cells per category: {len(C2a)} rows, the {len(CATS)} categories of the annotation with their Seurat clusters and cell types, and all cells; columns: cells in the three runs, cells with isoform data, DP140+ cells.",
        f"Sheet DP140 by cluster and stage: {len(D2)} rows, each of the {len(CL)} Seurat clusters at each of the three stages plus pooled rows per cluster and per stage; DP140+ cells among cells with isoform data. The {int((~org.iso).sum()):,} cells of 21792_D89 have no isoform measurement, so the DP140 cells and rate are empty at D89 and the DP140 denominators are the {int(org.iso.sum()):,} cells of D137 and D145.",
        f"Sheet Cluster 1 vs other cells: {len(F2)} rows (D137, D145, both pooled, and both pooled among the cells projected to the forebrain), NewbornN_DeepPN (cluster 1) against all other cells (Figure 2F). Tests: two-sided Fisher's exact test; sample odds ratio and conditional maximum-likelihood odds ratio with the exact conditional 95% CI (the interval quoted in Figure 2F).",
        f"Sheet HTR2C by cluster and stage: {len(H2)} rows, the {len(ht)} cluster × stage cells with cells plus all cells except cluster 1 and all cells per stage. A cell is HTR2C+ at one or more RNA counts; the denominator is all cells of the cluster and stage, including the {d89_all:,} cells of 21792_D89 (the DP140 denominators exclude D89).",
        "Notes: DP140 status is the source study's long-read isoform tag, not the junction rule of the adult cortex; related to Figure 2B, Figure 2C, Figure 2E, and Figure 2F."],
    3: [f"Title: {title3}.",
        f"Two sheets: Cluster assignment ({len(cl)} rows, one per Seurat cluster with its cell type, 20 types) and Marker detection ({len(M3)} rows, one per cell type).",
        f"Marker detection columns: nuclei (all 12 animals and three genotypes pooled), median UMI count per nucleus, and the percentage of nuclei with at least one raw count of each of {len(MARK)} markers, {len(MARK) - 1} layer and projection-class markers and Htr2c (the current description lists six): near-projecting Tshz2, Cpne7, Etv1; intratelencephalic Rorb, Satb2, Cux2; pyramidal-tract/extratelencephalic Fezf2, Bcl11b, Crym, Npr3, Bcl6; corticothalamic Syt6, Foxp2, Tle4, Ntng2; and Htr2c.",
        "Unit: the nucleus, genotypes pooled; no test. The median UMI count is given because detection scales with depth. The dataset contains no pyramidal-tract or extratelencephalic cluster.",
        "Related to Figure 4A and Figure S9B."],
    4: [f"Title: {title4}.",
        f"Three sheets: Proportions ({len(P4)} rows: each of the 20 cell types with all nuclei as the denominator and each of the 6 excitatory projection-neuron types with those types as the denominator), PN_L6_Htr2c nuclei ({len(H4)} rows, one per genotype), and Nuclei per animal ({len(A4)} rows, one per animal).",
        "Proportions columns: mean per-animal percentage and SD (n−1) for wild type, mdx23, and mdx52 (n=4 animals each), Kruskal–Wallis p across the three genotypes, two-sided Mann–Whitney p of mdx52 against wild type, and Benjamini–Hochberg q of each within the denominator. No type reaches q<0.05. The unit is the animal.",
        "PN_L6_Htr2c nuclei columns: animals, nuclei, per-animal mean, minimum and maximum, and the Kruskal–Wallis p of the per-animal numbers (Figure S10A).",
        "Nuclei per animal gives the counts of each cell type from which the percentages are computed. The current description lists the SD of wild type and mdx52 only; the mdx23 SD is also given."],
    5: [f"Title: {title5}.",
        f"Two sheets: 50 genes ({len(P5)} rows, one per gene at padj<0.05) and Genes outside the 50 ({len(O5)} rows, genes named in the text with padj ≥ 0.05).",
        "Unit: the animal (per-mouse pseudo-bulk, four animals per genotype). Test: DESeq2 Wald test, design ~ genotype with three levels, Benjamini–Hochberg adjustment within each contrast.",
        "50 genes columns: DESeq2 baseMean, log2FC, lfcSE, Wald statistic, p and padj of mdx23 vs mdx52; log2FC, lfcSE, padj and the 90% Wald CI of mdx23 vs wild type; log2FC and padj of mdx52 vs wild type; direction in mdx52; Dp140-step pattern (17 genes); equivalence of mdx23 to wild type (90% CI within ±0.25 log2 units, 2 genes); MGI one-to-one human ortholog; membership in SynGO, SynGO postsynaptic-only, SFARI Score 1+2, GenCC, Gene2Phenotype all panels and DD panel; number of the four resources; functional group (the authors' classification).",
        f"Genes were called at padj<0.05 with |log2FC|>0.25; the smallest |log2FC| among the 50 is {min_lfc:.2f}, so the effect-size threshold excludes no gene.",
        f"The eight postsynaptic and synapse-organization genes cited in Results and Discussion ({', '.join(pg)}) carry that functional group, are lower in mdx52, and are all SynGO members.",
        "Related to Figure 3B, Figure 3C, Figure 5B, and Figure S10E."],
    6: [f"Title: {title6}.",
        f"One sheet: {len(C6)} rows, one per gene at Bonferroni-adjusted p<0.05 and |avg log2FC|>0.25 ({int((C6['Direction in mdx52'] == 'Lower').sum())} lower and {int((C6['Direction in mdx52'] == 'Higher').sum())} higher in mdx52).",
        f"Unit: the nucleus (cell-wise; not an animal-level inference). Test: Seurat FindMarkers two-sided Wilcoxon rank-sum test on {int(hi.loc['mdx23', 'PN_L6_Htr2c nuclei (n)'] + hi.loc['mdx52', 'PN_L6_Htr2c nuclei (n)']):,} nuclei, Bonferroni over all {int(round(bf.median())):,} genes of the object; a sensitivity analysis.",
        "Columns: average log2FC (mdx23 over mdx52), p, Bonferroni-adjusted p, the fraction of expressing nuclei in mdx23 and in mdx52, direction, the pseudo-bulk log2FC and padj of the same contrast, the pseudo-bulk status, and whether the gene is one of the 50 pseudo-bulk genes.",
        f"All {len(C6)} genes agree in direction with the pseudo-bulk contrast; {int(C6['Among the 50 pseudo-bulk genes'].eq('Yes').sum())} of the 50 pseudo-bulk genes are among them; the pseudo-bulk padj is empty for {int((C6['Pseudo-bulk status'] != 'Tested').sum())} genes removed by DESeq2 independent filtering.",
        "Related to Figure 3B, Figure S10D, and Figure S10E."],
}
for f_ in MANIFEST_FILES:
    n_ = int(re.search(r"Supplementary_Data_(\d)", f_["file"]).group(1))
    f_["unfilled"] = [dict(item=a_, reason=b_) for a_, b_ in UNFILLED[n_]]
    f_["description_additions"] = DESCRIPTION_ADD[n_]
    f_["description_points"] = DESCRIPTION_POINTS[n_]
assert all(f_["description_points"] for f_ in MANIFEST_FILES) and len(MANIFEST_FILES) == 6
json.dump(dict(script=os.path.abspath(__file__), generated_by="build_supp_data_A.py", files=MANIFEST_FILES,
               total_asserts=sum(len(v) for v in CHECKS.values()), discrepancies=DISCREPANCIES,
               note="The report tables (a)-(d) are this manifest: (a) files[].sheets, (b) files[].unfilled, (c) discrepancies, (d) files[].description_additions."),
          open(MANIFEST, "w"), indent=1, ensure_ascii=False, default=lambda o: o.item() if hasattr(o, "item") else str(o))
for n in range(1, 7):
    print(f"Supplementary Data {n}: {len(CHECKS[n])} manuscript values checked")
print("total", sum(len(v) for v in CHECKS.values()))
