#!/usr/bin/env python3.13
"""Source Data for Supplementary Figures S1 to S9 (manuscript build, 2026-09-29).

One workbook per figure, candidate/source_data/parts/SuppFig<N>.xlsx, one sheet, one block per
panel laid left to right with one empty column between blocks. Row 1 of a block is its title,
row 2 the column names, row 3 onward the data.

Every value is read from the primary files by this script (the same files and the same
computations as the panel scripts named in each panel's .pdf.prov.json). Where a panel script
writes a value into the artwork as a literal, the value is recomputed from the primary output and
compared with the literal; the comparison result is recorded in the manifest.

Panel letters follow the composite specs: composite/FigureS<N>.yaml, except S3 and S8, which use
composite_nc_trial/FigureS3.yaml and FigureS8.yaml (letters reassigned to first-citation order).

Outputs
  candidate/source_data/parts/SuppFig1.xlsx ... SuppFig9.xlsx
  v3/source_data_manifest_b.json
  v3/report_D2b.md

Run:  python3.13 build_source_data_b.py
"""
import sys
sys.dont_write_bytecode = True
import os, csv, json, re, pickle, collections, datetime, math
import numpy as np
import pandas as pd
import xlsxwriter
from scipy import stats
from statsmodels.stats.contingency_tables import StratifiedTable, Table2x2
from statsmodels.nonparametric.smoothers_lowess import lowess

ROOT = (os.environ["DMD_ROOT"])
AN = f"{ROOT}/Analysis"
FF = f"{ROOT}/Manuscript/Figures/figures_for_final"
COMP = f"{ROOT}/Manuscript/Figures/composite"
COMP_NC = f"{ROOT}/Manuscript/Figures/composite_nc_trial"
RB = f"{ROOT}/Manuscript/Reviews/nc_rebuild_2026-09-28"
OUT_PARTS = f"{RB}/candidate/source_data/parts"
MANIFEST = f"{RB}/v3/source_data_manifest_b.json"
REPORT = f"{RB}/v3/report_D2b.md"
LEGENDS = f"{RB}/gen/gen2_supp_legends.md"
os.makedirs(OUT_PARTS, exist_ok=True)

N = f"{AN}/2026-09-03_full_reaudit/N_fctx_ont"
BCD = f"{AN}/2026-04-27_results_inventory/human_FCtx_longread"
META = f"{AN}/2026-06-12_server_analysis/fctx_results/09_FCtx1_meta_full.csv"
FROZEN = f"{AN}/2026-06-12_server_analysis/fctx_results/01_FCtx1_HTR2C_DP140_celltype_frozen.csv"
UMAP_H = f"{AN}/2026-09-03_full_reaudit/L_panel_data/data/fctx_umap_htr2c.csv"
UMAP_M = f"{AN}/2026-09-03_full_reaudit/L_panel_data/data/mouse_umap.csv"
TECH = f"{N}/technology_comparison.json"
SUBC = f"{N}/data/subcluster/FCtx_L56_subclusters.csv"
SUBC_MARKERS = f"{N}/data/subcluster/FCtx_L56_subcluster_markers.csv"
COVD = f"{N}/data/coverage_by_dataset"
LOCUS_NPZ = f"{N}/data/FCtx1_locus_coverage.npz"
CELLS = {("FCtx1", "PacBio"): f"{N}/data/FCtx1_PB/FCtx1_PB_cells.tsv",
         ("FCtx1", "ONT"): f"{N}/data/FCtx1_combined/FCtx1_ONT_cells.tsv",
         ("FCtx2", "PacBio"): f"{N}/data/FCtx2_PB/FCtx2_PB_cells.tsv",
         ("FCtx2", "ONT"): f"{N}/data/FCtx2_combined/FCtx2_ONT_cells.tsv"}
READS = {("FCtx1", "ONT"): f"{N}/data/FCtx1_combined/FCtx1_ONT_reads.tsv",
         ("FCtx1", "PacBio"): f"{N}/data/FCtx1_PB/FCtx1_PB_reads.tsv",
         ("FCtx2", "ONT"): f"{N}/data/FCtx2_combined/FCtx2_ONT_reads.tsv",
         ("FCtx2", "PacBio"): f"{N}/data/FCtx2_PB/FCtx2_PB_reads.tsv"}
ASSIGN1 = f"{BCD}/FCtx1_barcode_celltype_assignments.txt"
ASSIGN2 = f"{N}/audit_input/FCtx2_barcode_celltype_assignments.txt"
LISTS = {"DMD": f"{BCD}/barcodes_DMD_FCtx1.txt", "DP427": f"{BCD}/barcodes_Dp427_FCtx1.txt",
         "DP140": f"{BCD}/barcodes_Dp140_FCtx1.txt", "DP71": f"{BCD}/barcodes_Dp70_FCtx1.txt"}
ALLEN = f"{AN}/2026-09-03_full_reaudit/F_allen_htr2c/aggregated"
BS = f"{AN}/2026-06-19_additional_9_analyses/brainspan"
BS_PERSAMPLE = f"{AN}/2026-06-19_additional_9_analyses/B2_BrainSpan_persample.csv"
GS = f"{AN}/2026-09-03_full_reaudit/K_pb_modules/genesets"
EXON_PKL = f"{AN}/2026-09-03_full_reaudit/E_brainspan_exon/prototype/dmd_exon_matrix.pkl"
MOUSE_SUB = f"{AN}/2026-09-03_full_reaudit/K_pb_modules/data/PN_L6_Htr2c_subclusters_markers_modules.csv"
MOUSE_SUB_FRAC = f"{AN}/2026-09-03_full_reaudit/K_pb_modules/subcluster_marker_fractions.csv"
MH_RESULTS = f"{AN}/2026-09-25_donor_stratified_subcluster/RESULTS.md"
HTR2C_WL_RESULTS = f"{N}/RESULTS_htr2c_within_layer.md"


# ----------------------------------------------------------------------------------------------
# block, figure and manifest plumbing
# ----------------------------------------------------------------------------------------------
class Block:
    def __init__(self, label, title, df, coldefs, sources, script, notes="", hard_coded=None,
                 matrix=None, matrix_cols=None, matrix_def=None, fmts=None, untabulated=""):
        self.label, self.title, self.df = label, title, df
        self.coldefs = coldefs                 # {column: definition}
        self.sources, self.script, self.notes = sources, script, notes
        self.hard_coded = hard_coded or []
        self.matrix, self.matrix_cols, self.matrix_def = matrix, matrix_cols, matrix_def
        self.fmts = fmts or {}
        self.untabulated = untabulated
        self.extra = []                        # further blocks of the same panel, written to the right
        missing = [c for c in df.columns if c not in coldefs]
        assert not missing, (label, missing)

    @property
    def header(self):
        return list(self.df.columns) + (list(self.matrix_cols) if self.matrix is not None else [])

    @property
    def nrows(self):
        return len(self.df)

    def manifest(self):
        cols = [{"name": c, "definition": self.coldefs[c]} for c in self.df.columns]
        if self.matrix is not None:
            cols.append({"name": f"{self.matrix_cols[0]} ... {self.matrix_cols[-1]} "
                                 f"({len(self.matrix_cols)} columns)", "definition": self.matrix_def})
        return {"label": self.label, "title": self.title, "n_rows": int(self.nrows),
                "n_columns": len(self.header), "columns": cols,
                "sources": sorted(set(self.sources)), "script": self.script,
                "hard_coded": self.hard_coded, "schematic": False, "notes": self.notes,
                "not_tabulated": self.untabulated}


def _cell(v):
    if v is None:
        return None
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (np.floating, float)):
        v = float(v)
        return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(v, (np.bool_, bool)):
        return int(v)
    if isinstance(v, str):
        return v
    if pd.isna(v):
        return None
    return v


def write_figure(figname, blocks):
    path = f"{OUT_PARTS}/{figname}.xlsx"
    wb = xlsxwriter.Workbook(path, {"constant_memory": True, "strings_to_numbers": False,
                                    "strings_to_formulas": False, "strings_to_urls": False})
    wb.set_properties({"title": f"Source Data {figname}", "author": "DMD-research",
                       "created": datetime.datetime(2026, 9, 29, 0, 0, 0)})
    ws = wb.add_worksheet(figname)
    bold = wb.add_format({"bold": True})
    fcache = {}

    def fmt(spec):
        if spec is None:
            return None
        if spec not in fcache:
            fcache[spec] = wb.add_format({"num_format": spec})
        return fcache[spec]

    starts, c = [], 0
    for b in blocks:
        starts.append(c)
        c += len(b.header) + 1
    col_fmts, prepared = [], []
    for b in blocks:
        f = []
        for name in b.df.columns:
            spec = b.fmts.get(name)
            if spec is None:
                s = b.df[name]
                if pd.api.types.is_float_dtype(s):
                    spec = "0.000"
            f.append(fmt(spec))
        col_fmts.append(f)
        prepared.append([[_cell(v) for v in row] for row in b.df.itertuples(index=False, name=None)])
    maxr = max(b.nrows for b in blocks)
    for r in range(maxr + 2):
        for bi, b in enumerate(blocks):
            c0 = starts[bi]
            if r == 0:
                ws.write_string(0, c0, b.title, bold)
            elif r == 1:
                for j, h in enumerate(b.header):
                    ws.write_string(1, c0 + j, str(h), bold)
            else:
                i = r - 2
                if i >= b.nrows:
                    continue
                for j, v in enumerate(prepared[bi][i]):
                    if v is None:
                        continue
                    if isinstance(v, str):
                        ws.write_string(r, c0 + j, v)
                    else:
                        ws.write_number(r, c0 + j, v, col_fmts[bi][j])
                if b.matrix is not None:
                    ws.write_row(r, c0 + len(b.df.columns), b.matrix[i].tolist())
    wb.close()
    return path


LEGENDS_OLD = f"{RB}/gen/_before_v3/gen2_supp_legends.md"   # legend before the v3 edits (values moved to Source Data)


def _legtxt(path):
    out = {}
    for chunk in re.split(r"\n(?=\*\*Figure S\d+\.)", open(path).read().split("<!-- BODY START -->")[1]):
        m = re.match(r"\*\*Figure S(\d+)\.", chunk)
        if m:
            out[int(m.group(1))] = chunk
    return out


LEGTXT = _legtxt(LEGENDS)
LEGTXT_OLD = _legtxt(LEGENDS_OLD)

CHECKS = []          # legend-value comparisons
HARD = []            # literal values in panel scripts compared with primary outputs
PANEL_TEXT_DISC = [] # literals that do not match the primary value


def _parse_num(s):
    s = s.replace(",", "").replace("−", "-")
    m = re.match(r"^(-?[\d.]+)×10([⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+)$", s)
    if m:
        sup = str.maketrans("⁻⁰¹²³⁴⁵⁶⁷⁸⁹", "-0123456789")
        return float(m.group(1)) * 10 ** int(m.group(2).translate(sup)), m.group(1), int(m.group(2).translate(sup))
    return float(s), s, None


def _agrees(shown, computed):
    val, mant, exp = _parse_num(shown)
    if exp is not None:
        d = len(mant.split(".")[1]) if "." in mant else 0
        return f"{computed:.{d}e}" == f"{val:.{d}e}"
    d = len(mant.split(".")[1]) if "." in mant else 0
    if f"{computed:.{d}f}" == f"{val:.{d}f}":
        return True
    # a value at an exact .5 boundary is shown rounded half up in the text
    return abs(computed - val) <= 0.5 * 10 ** (-d) + 1e-9


def chk(fig, panel, snippet, shown, computed, what, explained=None):
    """Compare a number shown in the legend of Figure S<fig> with the value in the block.

    explained: text given when the two differ only because they count a different set or use a
    different statistic (both correct); such a pair is not reported as a discrepancy."""
    if snippet in LEGTXT[fig]:
        version = "current legend"
    else:
        assert snippet in LEGTXT_OLD[fig], (fig, snippet)
        version = "legend before v3 (value moved out of the legend into Source Data or Supplementary Data)"
    ok = _agrees(shown, computed)
    status = "agree" if ok else ("explained" if explained else "disagree")
    CHECKS.append(dict(figure=f"Figure S{fig}", panel=panel, legend=snippet, shown=shown,
                       computed=computed, what=what, ok=ok, status=status, explanation=explained or "",
                       legend_version=version))
    return ok


def hard(fig, panel, literal, computed, what, script, ok=None):
    if ok is None:
        ok = _agrees(str(literal), computed)
    HARD.append(dict(figure=f"Figure S{fig}", panel=panel, literal=literal, computed=computed,
                     what=what, script=script, ok=ok))
    if not ok:
        PANEL_TEXT_DISC.append(HARD[-1])
    return ok


def woolf(a, b, c, d):
    if min(a, b, c, d) == 0:
        return (np.nan, np.nan)
    se = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    lor = math.log(a * d / (b * c))
    return math.exp(lor - 1.96 * se), math.exp(lor + 1.96 * se)


def sample_or(a, b, c, d):
    return (a * d / (b * c)) if b * c else (np.inf if a * d else np.nan)


def cochran_armitage(pos, tot, scores=(0, 1, 2)):
    pos, tot, s = np.asarray(pos, float), np.asarray(tot, float), np.asarray(scores, float)
    Nn, pb = tot.sum(), pos.sum() / tot.sum()
    T = np.sum(s * (pos - tot * pb))
    V = pb * (1 - pb) * (np.sum(tot * s ** 2) - np.sum(tot * s) ** 2 / Nn)
    z = T / math.sqrt(V)
    return z, 2 * stats.norm.sf(abs(z))


FIGS = {}   # figname -> dict(figure, file, spec, panels=[...])


def prov(panel_pdf):
    d = json.load(open(panel_pdf + ".prov.json"))
    s = d.get("script")
    s = s if isinstance(s, str) else (s or {}).get("path")
    ins = [i if isinstance(i, str) else i.get("path") for i in d.get("inputs", [])]
    return s, ins, d.get("argv")


def panel_files(spec):
    import yaml
    y = yaml.safe_load(open(spec))
    out = []
    for row in y["rows"]:
        for p in row:
            out.append((p.get("label", ""), os.path.normpath(os.path.join(os.path.dirname(spec), p["file"]))))
    return out


def register(figname, fig_no, spec, blocks):
    panels = panel_files(spec)
    labels_spec = [l for l, _ in panels]
    labels_blk = [b.label for b in blocks]
    assert sorted(labels_spec) == sorted(labels_blk), (figname, labels_spec, labels_blk)
    flat = [x for b in blocks for x in [b] + b.extra]
    path = write_figure(figname, flat)
    ent = {"figure": f"Supplementary Figure {fig_no}", "file": path, "composite_spec": spec, "panels": []}
    for (lab, pdf) in panels:
        b = blocks[labels_blk.index(lab)]
        s, ins, argv = prov(pdf)
        m = b.manifest()
        if b.extra:
            subs = [b.manifest()] + [x.manifest() for x in b.extra]
            m["blocks"] = [dict(title=x["title"], n_rows=x["n_rows"], n_columns=x["n_columns"], columns=x["columns"], notes=x["notes"]) for x in subs]
            m["n_rows"] = int(sum(x["n_rows"] for x in subs))
            m["n_columns"] = int(sum(x["n_columns"] for x in subs))
            seen = [c["name"] for c in m["columns"]]
            for x in subs[1:]:
                m["columns"] += [c for c in x["columns"] if c["name"] not in seen]
                seen += [c["name"] for c in x["columns"]]
            m["sources"] = sorted(set(m["sources"]).union(*[set(x["sources"]) for x in subs[1:]]))
        m["panel_file"] = pdf
        m["panel_prov_script"] = s
        m["panel_prov_inputs"] = ins
        m["panel_prov_argv"] = argv
        ent["panels"].append(m)
    FIGS[figname] = ent
    print(f"wrote {path}  " + ", ".join(f"{b.label or '-'}:{b.nrows}" for b in flat), flush=True)


def lines_set(p):
    return {l.split()[0] for l in open(p) if l.strip()}


def dp_sets():
    return {k: {x["cb"] for x in csv.DictReader(open(v), delimiter="\t")
                if x["DP140_pos"] == "1" and int(x["exact_barcode_reads"]) > 0} for k, v in CELLS.items()}


DP = dp_sets()
meta_rows = list(csv.DictReader(open(META)))
CT1 = {r[""].split("-")[0]: r["celltype"] for r in meta_rows}
HTR1 = {r[""].split("-")[0] for r in meta_rows if r["HTR2C_pos"] == "TRUE"}
S_LISTS = {k: lines_set(v) for k, v in LISTS.items()}
umap_h = pd.read_csv(UMAP_H)
umap_h["donor"] = umap_h["cell"].str.rsplit("-", n=1).str[-1]
umap_h["bc"] = umap_h["cell"].str.rsplit("-", n=1).str[0]
NUC = umap_h.groupby("donor").size().to_dict()    # 8,055 FCtx1, 7,075 FCtx2


def ann(sample):
    """Cell type and HTR2C+ set per donor, as in _S13S14S15_supp_panels.py ann()."""
    if sample == "FCtx1":
        return CT1, HTR1
    wl = {}
    for l in open(ASSIGN2):
        f = l.rstrip("\n").split("\t")
        if f and f[0] and f[0] != "barcode":
            wl[f[0].split("-")[0]] = f[1] if len(f) > 1 else ""
    htr = {b for b, v, d in zip(umap_h.bc, umap_h.HTR2C, umap_h.donor) if d == "FCtx2" and v > 0}
    return wl, htr


DSLAB = {("FCtx1", "PacBio"): "FCtx1 PacBio", ("FCtx1", "ONT"): "FCtx1 Nanopore",
         ("FCtx2", "PacBio"): "FCtx2 PacBio", ("FCtx2", "ONT"): "FCtx2 Nanopore"}
DS4 = [("FCtx1", "PacBio"), ("FCtx1", "ONT"), ("FCtx2", "PacBio"), ("FCtx2", "ONT")]
LAY = ["Ex_Neuron_L23", "Ex_Neuron_L4", "Ex_Neuron_L56"]
LAYLAB = {"Ex_Neuron_L23": "L2/3", "Ex_Neuron_L4": "L4", "Ex_Neuron_L56": "L5/6"}
P = "0.00E+00"   # number format for p values


# ================================================================================================
# Supplementary Figure 1
# ================================================================================================
def fig_s1():
    spec = f"{COMP}/FigureS1.yaml"
    sc_umap = f"{FF}/_S1F_fctx_umap.py"
    ONTC = [CELLS[("FCtx1", "ONT")], CELLS[("FCtx2", "ONT")]]
    d = umap_h.copy()
    types = sorted(d["celltype"].unique(), key=str.lower)
    key = {t: i for i, t in enumerate(types, start=1)}
    d["dp140"] = [int(b in DP[(dn, "ONT")]) for b, dn in zip(d.bc, d.donor)]
    a = pd.DataFrame({"nucleus barcode": d["cell"], "donor": d["donor"], "UMAP 1": d["UMAP_1"],
                      "UMAP 2": d["UMAP_2"], "cell type": d["celltype"],
                      "key number": d["celltype"].map(key).astype(int)})
    cd_a = {"nucleus barcode": "10x barcode with the donor suffix, as in the Seurat object",
            "donor": "FCtx1 or FCtx2 (barcode suffix)",
            "UMAP 1": "first coordinate of the shared short-read UMAP embedding",
            "UMAP 2": "second coordinate of the shared short-read UMAP embedding",
            "cell type": "cell-type assignment of the annotated Seurat object (the annotation the isoform calls are keyed to)",
            "key number": "numeral of the cell type in the panel key (types sorted alphabetically, case-insensitive); "
                          "the numeral is drawn at the per-donor median UMAP position of each type with at least 20 nuclei in that donor"}
    bA = Block("A", "Supplementary Fig. 1a. One row per nucleus: embedding coordinates, donor, and cell type",
               a, cd_a, [UMAP_H], sc_umap,
               notes="Both donors on the shared embedding; the panel draws FCtx1 and FCtx2 side by side on the same axes.",
               fmts={"UMAP 1": "0.0000", "UMAP 2": "0.0000"})
    b = pd.DataFrame({"nucleus barcode": d["cell"], "donor": d["donor"], "UMAP 1": d["UMAP_1"],
                      "UMAP 2": d["UMAP_2"], "cell type": d["celltype"],
                      "DP140 first-exon call, Nanopore": d["dp140"]})
    cd_b = dict(cd_a)
    cd_b.pop("key number")
    cd_b["DP140 first-exon call, Nanopore"] = ("1 if the nucleus is DP140-positive in the Nanopore junction re-call of its donor "
                                               "(DP140_pos = 1 and at least one exact-match barcode read in *_ONT_cells.tsv), else 0; drawn red (1) or gray (0)")
    bB = Block("B", "Supplementary Fig. 1b. One row per nucleus: embedding coordinates and the Nanopore DP140 first-exon call",
               b, cd_b, [UMAP_H] + ONTC, sc_umap + " --mode dp140",
               notes="The legend's odds ratios (excitatory versus inhibitory) are not drawn in the panel; they can be recomputed from this block (see report).",
               fmts={"UMAP 1": "0.0000", "UMAP 2": "0.0000"})
    fr = list(csv.DictReader(open(FROZEN)))
    fr = [r for r in fr if int(r["n_total"]) >= 25]
    fr.sort(key=lambda r: -float(r["pct_DP140"]))
    c = pd.DataFrame({"cell type": [r["celltype"] for r in fr],
                      "DP140+ nuclei": [int(r["n_DP140"]) for r in fr],
                      "nuclei": [int(r["n_total"]) for r in fr]})
    c["DP140+ nuclei (%)"] = 100 * c["DP140+ nuclei"] / c["nuclei"]
    for r, v in zip(fr, c["DP140+ nuclei (%)"]):
        assert abs(float(r["pct_DP140"]) - v) < 0.006, r   # the bar length is the file's 2-decimal percentage
    cd_c = {"cell type": "cell type of FCtx1 with at least 25 nuclei (rarer types omitted), in the drawn order (highest rate first)",
            "DP140+ nuclei": "nuclei on the published PacBio DP140+ window-call list (191 nuclei)",
            "nuclei": "short-read-assigned FCtx1 nuclei of the type",
            "DP140+ nuclei (%)": "100 x DP140+ nuclei / nuclei (bar length)"}
    bC = Block("C", "Supplementary Fig. 1c. DP140+ detection rate by cell type in FCtx1 (published PacBio window calls)",
               c, cd_c, [FROZEN], f"{FF}/_F1C_celltype_rate.py",
               notes="The panel draws the file's pct_DP140 column (two decimals); the percentage here is recomputed from the counts and agrees to within 0.005.",
               fmts={"DP140+ nuclei (%)": "0.00"})
    # D: 25-bp bins around the DP140 first exon, two Nanopore libraries
    z1 = np.load(f"{COVD}/FCtx1_ONT.npz", allow_pickle=True)
    z2 = np.load(f"{COVD}/FCtx2_ONT.npz", allow_pickle=True)
    assert (z1["finebins"] == z2["finebins"]).all()
    fb = z1["finebins"].astype(int)
    fs = int(z1["finebinsize"])
    ex = z1["dp140_ex1"].astype(int)
    dd = pd.DataFrame({"bin start (chrX, hg38, 1-based)": fb + 1, "bin end (chrX, hg38, 1-based)": fb + fs,
                       "overlaps the DP140 first exon": [int((s + 1) <= ex[1] and (s + fs) >= ex[0]) for s in fb],
                       f"FCtx1 Nanopore mean reads per nucleus (n={z1['fine'].shape[0]})": z1["fine"].mean(0),
                       f"FCtx2 Nanopore mean reads per nucleus (n={z2['fine'].shape[0]})": z2["fine"].mean(0)})
    cols = list(dd.columns)
    cd_d = {cols[0]: "first base of the 25-bp bin (stored 0-based start + 1)",
            cols[1]: "last base of the 25-bp bin",
            cols[2]: f"1 if the bin overlaps the DP140 unique first exon (chrX:{ex[0]:,}-{ex[1]:,}, hg38), else 0 (shaded in the panel)",
            cols[3]: "mean over the FCtx1 Nanopore nuclei with an isoform-window or junction read of the number of aligned read blocks overlapping the bin",
            cols[4]: "the same for FCtx2 Nanopore"}
    bD = Block("D", "Supplementary Fig. 1d. Mean reads per nucleus in 25-bp bins over a 12-kb window centered on the DP140 first exon, Nanopore library of each donor",
               dd, cd_d, [f"{COVD}/FCtx1_ONT.npz", f"{COVD}/FCtx2_ONT.npz", f"{FF}/_data/dmd_refseq_exons.json"],
               f"{FF}/_S1E_dp140_zoom.py",
               notes="The upper row of the panel (RefSeq exon models of DP427, DP140 and DP71 across the locus, with the DP140 first exon and DP427 exons 44 and 45 marked) "
                     "is drawn from the annotation file _data/dmd_refseq_exons.json and carries no measured values; it is not tabulated.",
               untabulated="Upper row: RefSeq exon models of DP427, DP140 and DP71 across the locus (annotation from _data/dmd_refseq_exons.json, no measured values).",
               fmts={cols[3]: "0.0000", cols[4]: "0.0000"})
    # legend checks
    chk(1, "A", "The 8,055 FCtx1", "8,055", NUC["FCtx1"], "FCtx1 nuclei")
    chk(1, "A", "7,075 FCtx2 nuclei", "7,075", NUC["FCtx2"], "FCtx2 nuclei")
    chk(1, "B", "with the 496 nuclei", "496", int(d.dp140.sum()), "DP140+ Nanopore nuclei, both donors")
    chk(1, "B", "327 from FCtx1", "327", int(d[d.donor == "FCtx1"].dp140.sum()), "FCtx1 DP140+")
    chk(1, "B", "169 from FCtx2", "169", int(d[d.donor == "FCtx2"].dp140.sum()), "FCtx2 DP140+")
    g = d.groupby(["celltype", "donor"]).dp140.sum()
    chk(1, "B", "Ex_Neuron_L56 34 and 7", "34", int(g[("Ex_Neuron_L56", "FCtx1")]), "L56 DP140+ FCtx1")
    chk(1, "B", "Ex_Neuron_L56 34 and 7", "7", int(g[("Ex_Neuron_L56", "FCtx2")]), "L56 DP140+ FCtx2")
    chk(1, "B", "oligodendrocytes 78 and 3", "78", int(g[("Oligodendrocytes", "FCtx1")]), "oligodendrocyte DP140+ FCtx1")
    chk(1, "B", "oligodendrocytes 78 and 3", "3", int(g[("Oligodendrocytes", "FCtx2")]), "oligodendrocyte DP140+ FCtx2")
    pt = d.groupby("celltype").dp140.agg(["sum", "size"])
    for t, sh_pct, sh_k, sh_n, snip in [("Ex_Neuron_L56", "16.1", "41", "255", "16.1% of Ex_Neuron_L56 (41 of 255)"),
                                        ("Ex_Neuron_L4", "12.1", "123", "1,019", "12.1% of Ex_Neuron_L4 (123 of 1,019)"),
                                        ("Astrocyte", "0.2", "8", "3,319", "0.2% of astrocytes (8 of 3,319)"),
                                        ("Microglia", "0.3", "4", "1,498", "0.3% of microglia (4 of 1,498)")]:
        chk(1, "B", snip, sh_pct, 100 * pt.loc[t, "sum"] / pt.loc[t, "size"], f"{t} DP140+ %, both donors")
        chk(1, "B", snip, sh_k, int(pt.loc[t, "sum"]), f"{t} DP140+ n")
        chk(1, "B", snip, sh_n, int(pt.loc[t, "size"]), f"{t} nuclei")
    cls = lambda t: "exc" if t.startswith("Ex_") else ("inh" if t.startswith("In_") else "non")
    d["cls"] = d.celltype.map(cls)
    cr = d.groupby(["donor", "cls"]).dp140.agg(["sum", "size"])
    for dn, vals in [("FCtx1", ("11.1", "3.3", "2.0")), ("FCtx2", ("5.5", "2.4", "0.2"))]:
        snip = "11.1% of excitatory neurons, 3.3% of interneurons, and 2.0% of non-neuronal nuclei in FCtx1" if dn == "FCtx1" \
            else "5.5%, 2.4%, and 0.2% in FCtx2"
        for cl, sh in zip(("exc", "inh", "non"), vals):
            chk(1, "B", snip, sh, 100 * cr.loc[(dn, cl), "sum"] / cr.loc[(dn, cl), "size"], f"{dn} {cl} DP140+ %")
    for dn, sh_or, sh_p in [("FCtx1", "3.67", "9.5×10⁻¹⁷"), ("FCtx2", "2.37", "2.2×10⁻⁶")]:
        e, i = cr.loc[(dn, "exc")], cr.loc[(dn, "inh")]
        t = [[int(e["sum"]), int(e["size"] - e["sum"])], [int(i["sum"]), int(i["size"] - i["sum"])]]
        o, p = stats.fisher_exact(t)
        snip = "is 3.67 (p=9.5×10⁻¹⁷) in FCtx1" if dn == "FCtx1" else "2.37 (p=2.2×10⁻⁶) in FCtx2"
        chk(1, "B", snip, sh_or, o, f"{dn} excitatory vs inhibitory sample OR (two-sided Fisher), block annotation")
        chk(1, "B", snip, sh_p, p, f"{dn} excitatory vs inhibitory Fisher p, block annotation")
    L56 = c[c["cell type"] == "Ex_Neuron_L56"].iloc[0]
    chk(1, "C", "(14.7%, 27 of 184)", "14.7", L56["DP140+ nuclei (%)"], "L56 rate")
    chk(1, "C", "(14.7%, 27 of 184)", "27", L56["DP140+ nuclei"], "L56 DP140+")
    chk(1, "C", "(14.7%, 27 of 184)", "184", L56["nuclei"], "L56 nuclei")
    register("SuppFig1", 1, spec, [bA, bB, bC, bD])


# ================================================================================================
# Supplementary Figure 2
# ================================================================================================
FRACS = np.round(np.arange(0.05, 1.0001, 0.05), 3)
NREP, SEED = 200, 20260909


def calling_reads(path):
    return [(r["cb"], r["celltype"]) for r in csv.DictReader(open(path), delimiter="\t")
            if r["DP140"] == "1" and r["cb"] and r["cb_dist"] == "0"]


def subsample(reads, rng, keep_if=lambda r: True):
    sel = [r for r in reads if keep_if(r)]
    if not sel:
        return np.zeros((len(FRACS), NREP))
    codes = {b: k for k, b in enumerate(sorted({b for b, _ in sel}))}
    cell_of = np.array([codes[b] for b, _ in sel])
    res = np.zeros((len(FRACS), NREP))
    for fi, f in enumerate(FRACS):
        for rep in range(NREP):
            keep = rng.random(cell_of.size) < f
            res[fi, rep] = np.unique(cell_of[keep]).size if keep.any() else 0
    return res


def fig_s2():
    spec = f"{COMP}/FigureS2.yaml"
    tech = json.load(open(TECH))
    key = lambda r: (r["sample"], r["tech"])
    # A
    den_hc = {"FCtx1": 8055, "FCtx2": 7075}
    for s in den_hc:
        assert NUC[s] == den_hc[s]
        hard(2, "A", den_hc[s], NUC[s], f"{s} nuclei (denominator written into _S13_technology_comparison.py)",
             f"{FF}/_S13_technology_comparison.py")
    a = pd.DataFrame({"dataset": [DSLAB[key(r)] for r in tech],
                      "DMD-locus reads": [int(r["dmd_locus"]) for r in tech],
                      "nuclei of the donor": [NUC[r["sample"]] for r in tech]})
    a["DMD-locus reads per nucleus"] = a["DMD-locus reads"] / a["nuclei of the donor"]
    cd_a = {"dataset": "donor and long-read platform (PacBio libraries re-mapped and re-called by the Nanopore pipeline)",
            "DMD-locus reads": "reads aligned to the DMD locus in the library (technology_comparison.json, dmd_locus)",
            "nuclei of the donor": "short-read nuclei of the donor (rows of the annotated object: 8,055 FCtx1, 7,075 FCtx2)",
            "DMD-locus reads per nucleus": "DMD-locus reads / nuclei of the donor (bar height)"}
    bA = Block("A", "Supplementary Fig. 2a. DMD-locus reads per nucleus in each long-read library", a, cd_a,
               [TECH, UMAP_H], f"{FF}/_S13_technology_comparison.py --panel A",
               notes="The panel script divides by the literal denominators 8055 and 7075; these equal the nuclei counts of the annotated object (checked).",
               fmts={"DMD-locus reads per nucleus": "0.00"})
    # B
    rowsB = []
    for call, lab in [("DMD", "DMD locus (any read)"), ("DP427", "DP427 5' region proxy"),
                      ("DP140", "DP140 first exon"), ("DP71", "DP71 first exon")]:
        pos, tot = [], []
        for ct in LAY:
            cs = [b for b, t in CT1.items() if t == ct]
            pos.append(sum(1 for b in cs if b in S_LISTS[call]))
            tot.append(len(cs))
        z, p = cochran_armitage(pos, tot)
        for ct, k, n in zip(LAY, pos, tot):
            rowsB.append({"diagnostic call": lab, "layer": LAYLAB[ct], "cell type": ct, "positive nuclei": k,
                          "nuclei": n, "positive nuclei (%)": 100 * k / n,
                          "Cochran–Armitage z (layer trend)": z, "Cochran–Armitage p (two-sided)": p})
    b = pd.DataFrame(rowsB)
    cd_b = {"diagnostic call": "call of the published PacBio window analysis (FCtx1): per-isoform barcode lists barcodes_{DMD,Dp427,Dp140,Dp70}_FCtx1.txt",
            "layer": "cortical layer class", "cell type": "annotation name",
            "positive nuclei": "FCtx1 nuclei of the layer on the call's barcode list",
            "nuclei": "FCtx1 nuclei of the layer (09_FCtx1_meta_full.csv)",
            "positive nuclei (%)": "100 x positive / nuclei (plotted point)",
            "Cochran–Armitage z (layer trend)": "Cochran–Armitage trend statistic over the three layers (scores 0, 1, 2; no continuity correction), computed here from the counts",
            "Cochran–Armitage p (two-sided)": "two-sided normal p of that statistic (same value on the three rows of a call); not drawn in the panel"}
    bB = Block("B", "Supplementary Fig. 2b. Detection by cortical layer in FCtx1 for each diagnostic call of the published PacBio analysis",
               b, cd_b, [META] + list(LISTS.values()), f"{FF}/_S13S14S15_supp_panels.py --panel S13C",
               notes="The trend p is not drawn in the panel; it is computed here and compared with the legend.",
               fmts={"positive nuclei (%)": "0.00", "Cochran–Armitage z (layer trend)": "0.000", "Cochran–Armitage p (two-sided)": P})
    # C
    c = pd.DataFrame({"dataset": [DSLAB[key(r)] for r in tech],
                      "published DP140+ list (nuclei)": [int(r["published"]) for r in tech],
                      "re-called DP140+ nuclei": [int(r["dp140"]) for r in tech],
                      "published nuclei recovered": [int(r["overlap_published"]) for r in tech],
                      "nuclei of the donor": [NUC[r["sample"]] for r in tech]})
    c["published nuclei recovered (%)"] = 100 * c["published nuclei recovered"] / c["published DP140+ list (nuclei)"]
    c["re-called nuclei not on the published list"] = c["re-called DP140+ nuclei"] - c["published nuclei recovered"]
    c["overlap expected if drawn independently"] = c["re-called DP140+ nuclei"] * c["published DP140+ list (nuclei)"] / c["nuclei of the donor"]
    cd_c = {"dataset": "donor and platform",
            "published DP140+ list (nuclei)": "size of the source study's PacBio DP140+ barcode list for the donor",
            "re-called DP140+ nuclei": "DP140+ nuclei in this study's junction re-call of the library",
            "published nuclei recovered": "nuclei on both the published list and the re-call (label above each bar)",
            "nuclei of the donor": "short-read nuclei of the donor",
            "published nuclei recovered (%)": "100 x recovered / published list (bar height)",
            "re-called nuclei not on the published list": "re-called minus recovered",
            "overlap expected if drawn independently": "re-called x published / nuclei of the donor (hypergeometric mean overlap); not drawn"}
    bC = Block("C", "Supplementary Fig. 2c. Recovery of the published PacBio DP140+ barcode list by donor and platform",
               c, cd_c, [TECH, UMAP_H], f"{FF}/_S13_technology_comparison.py --panel B",
               fmts={"published nuclei recovered (%)": "0.0", "overlap expected if drawn independently": "0.00"})
    # D and E: the subsampling of _S4DE_saturation.py, reproduced with the same seeds and order
    rng = np.random.default_rng(SEED)
    rowsD, tails = [], {}
    for lab, k in [("FCtx1 Nanopore", ("FCtx1", "ONT")), ("FCtx1 PacBio", ("FCtx1", "PacBio")),
                   ("FCtx2 Nanopore", ("FCtx2", "ONT")), ("FCtx2 PacBio", ("FCtx2", "PacBio"))]:
        reads = calling_reads(READS[k])
        res = subsample(reads, rng)
        m = res.mean(1)
        tails[lab] = (m[-1] - m[-5]) / m[-1]
        for fi, f in enumerate(FRACS):
            rowsD.append({"library": lab, "DP140-calling reads with exact-match barcode": len(reads),
                          "fraction of calling reads retained": float(f),
                          "DP140+ nuclei recovered, mean": m[fi],
                          "2.5th percentile": np.percentile(res[fi], 2.5),
                          "97.5th percentile": np.percentile(res[fi], 97.5),
                          "replicates": NREP})
    dD = pd.DataFrame(rowsD)
    cd_d = {"library": "long-read library",
            "DP140-calling reads with exact-match barcode": "DP140 junction reads with an exact-match (distance 0) barcode in the library's per-read table",
            "fraction of calling reads retained": "f; each calling read kept independently with probability f",
            "DP140+ nuclei recovered, mean": "mean over replicates of the distinct nuclei with at least one retained calling read (line)",
            "2.5th percentile": "2.5th percentile over replicates (lower edge of band)",
            "97.5th percentile": "97.5th percentile over replicates (upper edge of band)",
            "replicates": "binomial subsampling replicates per f (seed 20260909)"}
    bD = Block("D", "Supplementary Fig. 2d. DP140+ nuclei recovered against the fraction of DP140-calling reads retained, four libraries",
               dD, cd_d, list(READS.values()), f"{FF}/_S4DE_saturation.py --panel D",
               notes="Recomputed with the panel script's procedure, seed (numpy default_rng(20260909)) and draw order, so the values are those drawn.",
               fmts={"fraction of calling reads retained": "0.00", "DP140+ nuclei recovered, mean": "0.00",
                     "2.5th percentile": "0.0", "97.5th percentile": "0.0"})
    rng = np.random.default_rng(SEED + 1)
    den = collections.Counter()
    for ln in open(ASSIGN1):
        p_ = ln.rstrip("\n").split("\t")
        if len(p_) >= 2:
            den[p_[1]] += 1
    reads = calling_reads(READS[("FCtx1", "ONT")])
    rowsE, curves = [], {}
    for ct in LAY:
        pct = 100.0 * subsample(reads, rng, lambda r, c_=ct: r[1] == c_) / den[ct]
        curves[ct] = pct.mean(1)
        for fi, f in enumerate(FRACS):
            rowsE.append({"layer": LAYLAB[ct], "cell type": ct, "nuclei of the layer": den[ct],
                          "fraction of calling reads retained": float(f),
                          "DP140+ nuclei (%), mean": curves[ct][fi],
                          "2.5th percentile (%)": np.percentile(pct[fi], 2.5),
                          "97.5th percentile (%)": np.percentile(pct[fi], 97.5), "replicates": NREP})
    dE = pd.DataFrame(rowsE)
    cd_e = {"layer": "cortical layer class", "cell type": "annotation name",
            "nuclei of the layer": "FCtx1 nuclei of the layer in the short-read assignment (denominator, fixed across f)",
            "fraction of calling reads retained": "f",
            "DP140+ nuclei (%), mean": "mean over replicates of 100 x recovered nuclei of the layer / nuclei of the layer (line)",
            "2.5th percentile (%)": "lower edge of band", "97.5th percentile (%)": "upper edge of band",
            "replicates": "replicates per f (seed 20260910 for this panel, as in the panel script)"}
    bE = Block("E", "Supplementary Fig. 2e. The same subsampling within the FCtx1 Nanopore library, by cortical layer",
               dE, cd_e, [READS[("FCtx1", "ONT")], ASSIGN1], f"{FF}/_S4DE_saturation.py --panel E",
               fmts={"fraction of calling reads retained": "0.00", "DP140+ nuclei (%), mean": "0.000",
                     "2.5th percentile (%)": "0.000", "97.5th percentile (%)": "0.000"})
    # legend checks
    t = {DSLAB[key(r)]: r for r in tech}
    rpn = dict(zip(a["dataset"], a["DMD-locus reads per nucleus"]))
    for ds, sh in [("FCtx1 PacBio", "1.1"), ("FCtx1 Nanopore", "8.9"), ("FCtx2 PacBio", "0.3"), ("FCtx2 Nanopore", "7.2")]:
        chk(2, "A", f"{ds} {sh}", sh, rpn[ds], f"{ds} reads per nucleus")
    chk(2, "A", "eight times as many", "8", rpn["FCtx1 Nanopore"] / rpn["FCtx1 PacBio"], "FCtx1 Nanopore/PacBio ratio")
    bb = b.set_index(["diagnostic call", "layer"])
    for call, vals, psh, snip in [("DMD locus (any read)", ("61.0", "58.0", "63.6"), "0.99", "(61.0%, 58.0%, 63.6%; two-sided Cochran–Armitage trend p=0.99)"),
                                  ("DP427 5' region proxy", ("48.0", "43.8", "35.3"), "0.0013", "(48.0%, 43.8%, 35.3%; p=0.0013)"),
                                  ("DP71 first exon", ("2.5", "1.1", "4.3"), "0.7", "(2.5%, 1.1%, 4.3%; p=0.7)"),
                                  ("DP140 first exon", ("3.9", "9.7", "14.7"), "7.7×10⁻¹⁰", "(3.9%, 9.7%, 14.7%; nuclei as the unit and descriptive of this donor; p=7.7×10⁻¹⁰)")]:
        for lay, sh in zip(("L2/3", "L4", "L5/6"), vals):
            chk(2, "B", snip, sh, bb.loc[(call, lay), "positive nuclei (%)"], f"{call} {lay} %")
        chk(2, "B", snip, psh, bb.loc[(call, "L2/3"), "Cochran–Armitage p (two-sided)"], f"{call} trend p")
    for lay, sh in zip(("L2/3", "L4", "L5/6"), ("25", "5", "8")):
        chk(2, "B", "(25, 5, and 8 nuclei)", sh, bb.loc[("DP71 first exon", lay), "positive nuclei"], f"DP71 {lay} n")
    cc = c.set_index("dataset")
    chk(2, "C", "(191 nuclei in FCtx1, 13 in FCtx2)", "191", cc.loc["FCtx1 PacBio", "published DP140+ list (nuclei)"], "published FCtx1")
    chk(2, "C", "(191 nuclei in FCtx1, 13 in FCtx2)", "13", cc.loc["FCtx2 PacBio", "published DP140+ list (nuclei)"], "published FCtx2")
    chk(2, "C", "Junction re-calling yields 189 FCtx1 PacBio DP140+ nuclei", "189", cc.loc["FCtx1 PacBio", "re-called DP140+ nuclei"], "re-called FCtx1 PB")
    chk(2, "C", "184 of them among the 191 published calls", "184", cc.loc["FCtx1 PacBio", "published nuclei recovered"], "FCtx1 PB overlap")
    chk(2, "C", "Nanopore recovers 176 of the 191 (92%", "176", cc.loc["FCtx1 Nanopore", "published nuclei recovered"], "FCtx1 ONT overlap")
    chk(2, "C", "Nanopore recovers 176 of the 191 (92%", "92", cc.loc["FCtx1 Nanopore", "published nuclei recovered (%)"], "FCtx1 ONT overlap %")
    chk(2, "C", "against 7.8 expected by chance", "7.8", cc.loc["FCtx1 Nanopore", "overlap expected if drawn independently"], "expected overlap")
    chk(2, "C", "and adds 151", "151", cc.loc["FCtx1 Nanopore", "re-called nuclei not on the published list"], "added by Nanopore")
    tv = sorted(tails.values())
    chk(2, "D", "adds 5.9% to 20.1%", "5.9", 100 * tv[0], "smallest last-fifth gain")
    chk(2, "D", "adds 5.9% to 20.1%", "20.1", 100 * tv[-1], "largest last-fifth gain")
    for ct, full, low in zip(LAY, ("7.8", "15.3", "18.5"), ("1.5", "3.5", "4.5")):
        chk(2, "E", "fall from 7.8%, 15.3%, and 18.5% at full depth to 1.5%, 3.5%, and 4.5% at the lowest", full, curves[ct][-1], f"{ct} full depth")
        chk(2, "E", "fall from 7.8%, 15.3%, and 18.5% at full depth to 1.5%, 3.5%, and 4.5% at the lowest", low, curves[ct][0], f"{ct} lowest depth")
    order_ok = int(np.sum((curves[LAY[0]] < curves[LAY[1]]) & (curves[LAY[1]] < curves[LAY[2]])))
    chk(2, "E", "holds at all twenty values of f", "20", order_ok, "fractions with L2/3 < L4 < L5/6")
    chk(2, "E", "200 replicates per value of f", "200", NREP, "replicates")
    register("SuppFig2", 2, spec, [bA, bB, bC, bD, bE])


# ================================================================================================
# Supplementary Figure 3 (composite_nc_trial letters: A coverage by class, B composition,
# C rates, D coverage by DP140 call)
# ================================================================================================
def fig_s3():
    spec = f"{COMP_NC}/FigureS3.yaml"
    z = np.load(LOCUS_NPZ, allow_pickle=True)
    bc = list(z["barcodes"])
    bins = z["bins"].astype(int)
    cov = z["cov"]
    binsize = int(z["binsize"])
    LOC_END = 33341388
    names = [f"chrX:{s + 1}-{min(s + binsize, LOC_END)}" for s in bins]
    COARSE = {"Ex_Neuron_L23": "Excitatory", "Ex_Neuron_L4": "Excitatory", "Ex_Neuron_L56": "Excitatory",
              "In_Neuron_PVALB": "Inhibitory", "In_Neuron_SST": "Inhibitory", "In_Neuron_VIP": "Inhibitory",
              "In_Neuron_LAMP5": "Inhibitory", "In_Neuron_ID2": "Inhibitory", "Astrocyte": "Astrocyte",
              "Oligodendrocytes": "Oligodendrocyte", "OPC": "OPC", "Microglia": "Microglia"}
    grp_ct = [COARSE.get(CT1.get(b, ""), "Vascular/meningeal") for b in bc]
    dp = lines_set(f"{N}/fctx1_input/barcodes_Dp140_FCtx1.txt")
    assert dp == S_LISTS["DP140"]
    grp_dp = ["DP140+" if b in dp else "DP140−" for b in bc]
    ORDER_CT = ["Excitatory", "Inhibitory", "Astrocyte", "Oligodendrocyte", "OPC", "Microglia", "Vascular/meningeal"]
    matdef = ("aligned read blocks of the nucleus overlapping the 2-kb bin (column name = 1-based inclusive bin range, chrX, hg38; "
              "the last bin ends at the locus end 33,341,388); PacBio and Nanopore libraries of FCtx1 combined. "
              "The heat map shows these counts capped at 3.")

    def cov_block(label, groups, order, gname, title, argv, gdef):
        idx = []
        for g in order:
            idx += [i for i, x in enumerate(groups) if x == g]
        df = pd.DataFrame({"heat-map row (top to bottom)": np.arange(1, len(idx) + 1),
                           "nucleus barcode": [bc[i] for i in idx],
                           "cell type": [CT1.get(bc[i]) for i in idx],
                           gname: [groups[i] for i in idx]})
        cd = {"heat-map row (top to bottom)": "row of the per-nucleus heat map, nuclei ordered by group",
              "nucleus barcode": "FCtx1 10x barcode (without suffix)",
              "cell type": "cell type of the nucleus (09_FCtx1_meta_full.csv)", gname: gdef}
        return Block(label, title, df, cd, [LOCUS_NPZ, META] + ([LISTS["DP140"]] if gname.startswith("DP140") else []),
                     f"{FF}/_S1AB_locus_coverage.py {argv}", matrix=cov[idx], matrix_cols=names, matrix_def=matdef,
                     notes="The upper track of the panel is the column mean of this matrix within each group, drawn for groups of at least 25 nuclei. "
                           "The gene models under the panel are drawn from the RefSeq GTF (N_fctx_ont/fctx1_input/DMD.gtf) and carry no measured values.",
                     untabulated="Gene models under the heat map (RefSeq GTF, annotation). The mean track above it is not a separate column set: it is the column mean of the matrix within each group of at least 25 nuclei.")
    bA = cov_block("A", grp_ct, ORDER_CT, "class group",
                   "Supplementary Fig. 3a. One row per FCtx1 nucleus with an assigned long read: class and reads per 2-kb bin across the DMD locus",
                   "--panel A", "class group of the heat map and mean tracks (cell types outside the listed classes form Vascular/meningeal)")
    bD = cov_block("D", grp_dp, ["DP140+", "DP140−"], "DP140 call (published PacBio)",
                   "Supplementary Fig. 3d. The nuclei of panel a split by the published PacBio DP140 call: reads per 2-kb bin across the DMD locus",
                   "--panel B", "DP140+ if the nucleus is on the published PacBio DP140+ list (191 nuclei), else DP140−")
    # B: composition
    coarse = lambda c_: ("Excitatory neuron" if c_.startswith("Ex_") else "Inhibitory neuron" if c_.startswith("In_") else c_)

    def category(b_):
        if b_ in S_LISTS["DP71"]:
            return "DP71"
        if b_ in S_LISTS["DP140"]:
            return "DP140"
        return "DP427"
    per = collections.defaultdict(collections.Counter)
    assigned = S_LISTS["DP427"] | S_LISTS["DP140"] | S_LISTS["DP71"]
    for b_, c_ in CT1.items():
        if b_ in assigned:
            per[coarse(c_)][category(b_)] += 1
    groups = [g for g, c_ in sorted(per.items(), key=lambda kv: -sum(kv[1].values())) if sum(c_.values()) >= 50]
    rows = []
    for g in groups:
        n_ = sum(per[g].values())
        rows.append({"class": g, "nuclei with an isoform assignment": n_,
                     "DP71 first exon (nuclei)": per[g]["DP71"], "DP71 first exon (%)": 100 * per[g]["DP71"] / n_,
                     "DP140 first exon (nuclei)": per[g]["DP140"], "DP140 first exon (%)": 100 * per[g]["DP140"] / n_,
                     "DP427 5' region, residual (nuclei)": per[g]["DP427"], "DP427 5' region, residual (%)": 100 * per[g]["DP427"] / n_})
    bdf = pd.DataFrame(rows)
    cd_b = {"class": "cell class (excitatory and inhibitory neurons pooled over types; classes with at least 50 assigned nuclei), in drawn order",
            "nuclei with an isoform assignment": "FCtx1 nuclei of the class on the DP427, DP140 or DP71 list (denominator)",
            "DP71 first exon (nuclei)": "nuclei on the DP71 list", "DP71 first exon (%)": "share of the denominator (first segment)",
            "DP140 first exon (nuclei)": "nuclei on the DP140 list and not on the DP71 list",
            "DP140 first exon (%)": "share of the denominator (second segment)",
            "DP427 5' region, residual (nuclei)": "the remaining assigned nuclei (DP427 list only)",
            "DP427 5' region, residual (%)": "share of the denominator (third segment)"}
    small = {g: sum(c_.values()) for g, c_ in per.items() if sum(c_.values()) < 50}
    bB = Block("B", "Supplementary Fig. 3b. Share of each diagnostic category among the isoform-assigned nuclei of each class (FCtx1)",
               bdf, cd_b, [META, LISTS["DP427"], LISTS["DP140"], LISTS["DP71"]], f"{FF}/_S1D_isoform_composition.py",
               notes="A nucleus on more than one list is assigned to the rarest call (DP71, then DP140), so DP427 is the residual. "
                     f"Classes below 50 assigned nuclei are not drawn: {', '.join(f'{k} ({v})' for k, v in sorted(small.items()))}.",
               fmts={k: "0.0" for k in bdf.columns if k.endswith("(%)")})
    # C: rates per cell type
    ORDER = ["Ex_Neuron_L23", "Ex_Neuron_L4", "Ex_Neuron_L56", "In_Neuron_PVALB", "In_Neuron_SST", "In_Neuron_VIP",
             "In_Neuron_LAMP5", "In_Neuron_ID2", "Astrocyte", "Oligodendrocytes", "OPC", "Microglia"]
    tot = collections.Counter(CT1.values())
    rows = []
    for call, lab in [("DMD", "DMD locus (any read)"), ("DP427", "DP427 (5' region proxy)"),
                      ("DP140", "DP140 (first exon)"), ("DP71", "DP71 (first exon)")]:
        for ct in ORDER:
            k = sum(1 for b_, t in CT1.items() if t == ct and b_ in S_LISTS[call])
            rows.append({"diagnostic call": lab, "cell type": ct, "positive nuclei": k, "nuclei": tot[ct],
                         "positive nuclei (%)": 100 * k / tot[ct]})
    cdf = pd.DataFrame(rows)
    cd_c = {"diagnostic call": "published window call (per-isoform barcode list); one sub-panel per call",
            "cell type": "FCtx1 cell type, in drawn order (vascular and meningeal types not drawn)",
            "positive nuclei": "nuclei of the type on the call's list", "nuclei": "FCtx1 nuclei of the type",
            "positive nuclei (%)": "100 x positive / nuclei (bar length)"}
    bC = Block("C", "Supplementary Fig. 3c. Isoform-positive fraction per cell type from the published window calls (FCtx1, 8,055 nuclei)",
               cdf, cd_c, [META] + list(LISTS.values()), f"{FF}/_S1C_isoform_rates.py", fmts={"positive nuclei (%)": "0.00"})
    # legend checks
    chk(3, "A", "in the 3,840 FCtx1 nuclei carrying an assigned long read", "3,840", len(bc), "nuclei in the matrix")
    chk(3, "D", "DP140+ (191 nuclei) above", "191", sum(1 for g in grp_dp if g == "DP140+"), "DP140+ nuclei in the matrix")
    chk(3, "D", "DP140− (3,649) below", "3,649", sum(1 for g in grp_dp if g == "DP140−"), "DP140− nuclei in the matrix")
    bi = bdf.set_index("class")
    chk(3, "B", "29.1% in astrocytes (n=79)", "29.1", bi.loc["Astrocyte", "DP71 first exon (%)"], "astrocyte DP71 share")
    chk(3, "B", "29.1% in astrocytes (n=79)", "79", bi.loc["Astrocyte", "nuclei with an isoform assignment"], "astrocyte n")
    others = bi.drop("Astrocyte")["DP71 first exon (%)"]
    chk(3, "B", "against 0.3–4.7% in every other class", "0.3", others.min(), "min DP71 share, other classes")
    chk(3, "B", "against 0.3–4.7% in every other class", "4.7", others.max(), "max DP71 share, other classes")
    chk(3, "B", "13.0% of excitatory neurons (n=814)", "13.0", bi.loc["Excitatory neuron", "DP140 first exon (%)"], "excitatory DP140 share")
    chk(3, "B", "13.0% of excitatory neurons (n=814)", "814", bi.loc["Excitatory neuron", "nuclei with an isoform assignment"], "excitatory n")
    chk(3, "B", "17.0% of oligodendrocytes (n=253)", "17.0", bi.loc["Oligodendrocytes", "DP140 first exon (%)"], "oligodendrocyte DP140 share")
    chk(3, "B", "17.0% of oligodendrocytes (n=253)", "253", bi.loc["Oligodendrocytes", "nuclei with an isoform assignment"], "oligodendrocyte n")
    ci = cdf.set_index(["diagnostic call", "cell type"])
    for call, vals, snip in [("DP140 (first exon)", ("3.9", "9.7", "14.7"), "DP140 rises with cortical depth (3.9%, 9.7%, and 14.7%"),
                             ("DP427 (5' region proxy)", ("48.0", "43.8", "35.3"), "DP427 declines (48.0%, 43.8%, and 35.3%)"),
                             ("DMD locus (any read)", ("61.0", "58.0", "63.6"), "DMD overall is near-uniform (61.0%, 58.0%, and 63.6%)")]:
        for ct, sh in zip(LAY, vals):
            chk(3, "C", snip, sh, ci.loc[(call, ct), "positive nuclei (%)"], f"{call} {ct}")
    k56 = ci.loc[("DP140 (first exon)", "Ex_Neuron_L56")]
    k_all = sum(1 for b_ in CT1 if b_ in S_LISTS["DP140"])
    oth_k, oth_n = k_all - k56["positive nuclei"], len(CT1) - k56["nuclei"]
    o, p = stats.fisher_exact([[int(k56["positive nuclei"]), int(k56["nuclei"] - k56["positive nuclei"])], [int(oth_k), int(oth_n - oth_k)]])
    chk(3, "C", "(14.7% against 2.1% in all other nuclei, 7.0-fold, Fisher p=1.5×10⁻¹⁴)", "2.1", 100 * oth_k / oth_n, "DP140 rate, all other nuclei (block totals)")
    chk(3, "C", "(14.7% against 2.1% in all other nuclei, 7.0-fold, Fisher p=1.5×10⁻¹⁴)", "7.0", k56["positive nuclei (%)"] / (100 * oth_k / oth_n), "rate ratio")
    chk(3, "C", "(14.7% against 2.1% in all other nuclei, 7.0-fold, Fisher p=1.5×10⁻¹⁴)", "1.5×10⁻¹⁴", p, "two-sided Fisher p")
    chk(3, "C", "The L4 and L2/3 rates rest on 45 of 464 and 38 of 985 nuclei", "45", ci.loc[("DP140 (first exon)", "Ex_Neuron_L4"), "positive nuclei"], "L4 k")
    chk(3, "C", "The L4 and L2/3 rates rest on 45 of 464 and 38 of 985 nuclei", "464", ci.loc[("DP140 (first exon)", "Ex_Neuron_L4"), "nuclei"], "L4 n")
    chk(3, "C", "The L4 and L2/3 rates rest on 45 of 464 and 38 of 985 nuclei", "38", ci.loc[("DP140 (first exon)", "Ex_Neuron_L23"), "positive nuclei"], "L23 k")
    chk(3, "C", "The L4 and L2/3 rates rest on 45 of 464 and 38 of 985 nuclei", "985", ci.loc[("DP140 (first exon)", "Ex_Neuron_L23"), "nuclei"], "L23 n")
    for ct, sh_pct, sh_k, sh_n, snip in [("In_Neuron_ID2", "3.6", "4", "110", "3.6% in In_Neuron_ID2 (4 of 110)"),
                                         ("In_Neuron_LAMP5", "3.5", "6", "170", "3.5% in In_Neuron_LAMP5 (6 of 170)"),
                                         ("Oligodendrocytes", "2.5", "43", "1,731", "2.5% in oligodendrocytes (43 of 1,731)"),
                                         ("Astrocyte", "0.1", "2", "1,776", "0.1% in astrocytes (2 of 1,776)")]:
        r_ = ci.loc[("DP140 (first exon)", ct)]
        chk(3, "C", snip, sh_pct, r_["positive nuclei (%)"], f"{ct} DP140 %")
        chk(3, "C", snip, sh_k, r_["positive nuclei"], f"{ct} DP140 k")
        chk(3, "C", snip, sh_n, r_["nuclei"], f"{ct} n")
    chk(3, "C", "and 0 of 914 in microglia", "0", ci.loc[("DP140 (first exon)", "Microglia"), "positive nuclei"], "microglia k")
    chk(3, "C", "and 0 of 914 in microglia", "914", ci.loc[("DP140 (first exon)", "Microglia"), "nuclei"], "microglia n")
    for ct, sh in [("Endothelial", "27"), ("Pericyte", "15"), ("Fibroblast", "14"), ("Mural", "5")]:
        chk(3, "C", "27 endothelial, 15 pericyte, 14 fibroblast, and 5 mural nuclei", sh, tot[ct],
            f"{ct} nuclei in the FCtx1 annotation (types not drawn in c; in panel a they form part of Vascular/meningeal)")
    register("SuppFig3", 3, spec, [bA, bB, bC, bD])


# ================================================================================================
# Supplementary Figure 4
# ================================================================================================
def fig_s4():
    spec = f"{COMP}/FigureS4.yaml"
    blocks = []
    LOC_END = 33341388
    for lab, (key, name) in zip("ABCD", [("FCtx1_PacBio", "FCtx1 PacBio"), ("FCtx1_ONT", "FCtx1 Nanopore"),
                                         ("FCtx2_PacBio", "FCtx2 PacBio"), ("FCtx2_ONT", "FCtx2 Nanopore")]):
        f = f"{COVD}/{key}.npz"
        z = np.load(f, allow_pickle=True)
        cov, bins, bs = z["cov"], z["bins"].astype(int), int(z["binsize"])
        n = cov.shape[0]
        df = pd.DataFrame({"bin start (chrX, hg38, 1-based)": bins + 1,
                           "bin end (chrX, hg38, 1-based)": np.minimum(bins + bs, LOC_END),
                           "mean reads per nucleus": cov.mean(0) if n else np.zeros(len(bins)),
                           "read blocks summed over nuclei": cov.sum(0).astype(int),
                           "nuclei in the denominator": n})
        cd = {"bin start (chrX, hg38, 1-based)": "first base of the 2-kb bin (stored 0-based start + 1)",
              "bin end (chrX, hg38, 1-based)": "last base of the bin (the last bin ends at the locus end 33,341,388)",
              "mean reads per nucleus": "mean over nuclei of the aligned read blocks overlapping the bin (filled step profile)",
              "read blocks summed over nuclei": "aligned read blocks overlapping the bin, summed over the nuclei",
              "nuclei in the denominator": "nuclei with at least one isoform-window or junction read in the dataset"}
        blocks.append(Block(lab, f"Supplementary Fig. 4{lab.lower()}. Mean reads per nucleus in 2-kb bins across the DMD locus, {name}",
                            df, cd, [f], f"{FF}/_S17_dataset_coverage.py --panel {lab}",
                            notes=f"{n} nuclei and {int(cov.sum()):,} read blocks in total (printed in the panel). "
                                  "Triangles on the axis mark the first exons of DP427, DP140 and DP71 (annotation, not tabulated).",
                            untabulated="Triangles marking the DP427, DP140 and DP71 first exons (annotation positions).",
                            fmts={"mean reads per nucleus": "0.0000"}))
        sh = {"A": ("279", "4,186"), "B": ("576", "66,631"), "C": ("19", "132"), "D": ("396", "19,468")}[lab]
        chk(4, lab, f"{sh[0]} and {sh[1]}", sh[0], n, f"{name} nuclei")
        chk(4, lab, f"{sh[0]} and {sh[1]}", sh[1], int(cov.sum()), f"{name} read blocks")
    register("SuppFig4", 4, spec, blocks)


# ================================================================================================
# Supplementary Figure 5
# ================================================================================================
def fig_s5():
    spec = f"{COMP}/FigureS5.yaml"
    d = umap_h
    a = pd.DataFrame({"nucleus barcode": d["cell"], "donor": d["donor"], "UMAP 1": d["UMAP_1"], "UMAP 2": d["UMAP_2"],
                      "cell type": d["celltype"], "HTR2C (log-normalized)": d["HTR2C"],
                      "HTR2C+ (at least one count)": (d["HTR2C"] > 0).astype(int)})
    cd_a = {"nucleus barcode": "10x barcode with donor suffix", "donor": "FCtx1 or FCtx2",
            "UMAP 1": "first UMAP coordinate", "UMAP 2": "second UMAP coordinate", "cell type": "annotation",
            "HTR2C (log-normalized)": "HTR2C log-normalized expression (color; 0 drawn gray)",
            "HTR2C+ (at least one count)": "1 if HTR2C expression > 0, else 0"}
    bA = Block("A", "Supplementary Fig. 5a. One row per nucleus: embedding coordinates and HTR2C expression", a, cd_a, [UMAP_H],
               f"{FF}/_F1B_umap_htr2c.py", notes="The color scale is capped at the 98th percentile of the positive values.",
               fmts={"UMAP 1": "0.0000", "UMAP 2": "0.0000", "HTR2C (log-normalized)": "0.0000"})
    df = pd.read_csv(FROZEN)
    ex = LAY

    def t22(sub):
        a_ = int(sub["n_DP140_HTR2C_pos"].sum()); b_ = int(sub["n_HTR2C_pos"].sum()) - a_
        c_ = int(sub["n_DP140"].sum()) - a_; d_ = int(sub["n_total"].sum()) - a_ - b_ - c_
        return np.array([[a_, b_], [c_, d_]])

    def or_ci(tab):
        tt = Table2x2(tab); lo, hi = tt.oddsratio_confint(); return tt.oddsratio, lo, hi
    rows = []
    T_all = t22(df); o, lo, hi = or_ci(T_all)
    n_dp, n_dph, n_h, n_all = int(df.n_DP140.sum()), int(df.n_DP140_HTR2C_pos.sum()), int(df.n_HTR2C_pos.sum()), int(df.n_total.sum())
    p_hg = stats.hypergeom.sf(n_dph - 1, n_all, n_h, n_dp)
    fold = (n_dph / n_dp) / (n_h / n_all)
    rows.append({"comparison": "all nuclei, unstratified", "drawn as": "unstratified (red)", "nuclei": n_all,
                 "strata": np.nan, "DP140+ HTR2C+": T_all[0, 0], "DP140- HTR2C+": T_all[0, 1], "DP140+ HTR2C-": T_all[1, 0], "DP140- HTR2C-": T_all[1, 1],
                 "odds ratio": o, "95% CI lower": lo, "95% CI upper": hi, "test": "one-sided hypergeometric (enrichment of HTR2C+ among DP140+)",
                 "p": p_hg, "fold over-representation of HTR2C+ among DP140+": fold})
    strata_ct = [ct for ct in df["celltype"] if (df.loc[df.celltype == ct, "n_HTR2C_pos"].iloc[0] > 0 and df.loc[df.celltype == ct, "n_DP140"].iloc[0] > 0)]
    st = StratifiedTable([t22(df[df.celltype == ct]) for ct in strata_ct]); lo, hi = st.oddsratio_pooled_confint()
    rows.append({"comparison": "all nuclei, stratified by cell type", "drawn as": "stratified (navy)", "nuclei": int(df[df.celltype.isin(strata_ct)].n_total.sum()),
                 "strata": len(strata_ct), "odds ratio": st.oddsratio_pooled, "95% CI lower": lo, "95% CI upper": hi,
                 "test": "Cochran–Mantel–Haenszel over informative cell types (no continuity correction)", "p": st.test_null_odds().pvalue})
    exc = df[df.celltype.isin(ex)]; T = t22(exc); o, lo, hi = or_ci(T)
    rows.append({"comparison": "excitatory neurons, unstratified", "drawn as": "unstratified (red)", "nuclei": int(exc.n_total.sum()), "strata": np.nan,
                 "DP140+ HTR2C+": T[0, 0], "DP140- HTR2C+": T[0, 1], "DP140+ HTR2C-": T[1, 0], "DP140- HTR2C-": T[1, 1],
                 "odds ratio": o, "95% CI lower": lo, "95% CI upper": hi, "test": "two-sided Fisher exact", "p": stats.fisher_exact(T)[1]})
    st_e = StratifiedTable([t22(df[df.celltype == ct]) for ct in ex]); lo, hi = st_e.oddsratio_pooled_confint()
    rows.append({"comparison": "excitatory neurons, stratified by layer", "drawn as": "stratified (navy)", "nuclei": int(exc.n_total.sum()), "strata": 3,
                 "odds ratio": st_e.oddsratio_pooled, "95% CI lower": lo, "95% CI upper": hi,
                 "test": "Cochran–Mantel–Haenszel over the three layers (no continuity correction)", "p": st_e.test_null_odds().pvalue})
    T56 = t22(df[df.celltype == "Ex_Neuron_L56"]); o, lo, hi = or_ci(T56)
    rows.append({"comparison": "Ex_Neuron_L56 only", "drawn as": "restricted (navy)", "nuclei": int(T56.sum()), "strata": np.nan,
                 "DP140+ HTR2C+": T56[0, 0], "DP140- HTR2C+": T56[0, 1], "DP140+ HTR2C-": T56[1, 0], "DP140- HTR2C-": T56[1, 1],
                 "odds ratio": o, "95% CI lower": lo, "95% CI upper": hi, "test": "two-sided Fisher exact", "p": stats.fisher_exact(T56)[1]})
    bdf = pd.DataFrame(rows)
    for col in ["DP140+ HTR2C+", "DP140- HTR2C+", "DP140+ HTR2C-", "DP140- HTR2C-", "strata"]:
        bdf[col] = bdf[col].astype("Int64") if col != "strata" else bdf[col]
    cd_b = {"comparison": "row of the forest plot, top to bottom", "drawn as": "marker color in the panel",
            "nuclei": "FCtx1 nuclei entering the comparison", "strata": "number of strata (cell types or layers) in the Mantel–Haenszel estimate",
            "DP140+ HTR2C+": "2x2 cell a (published PacBio DP140 call; HTR2C+ = at least one count)",
            "DP140- HTR2C+": "2x2 cell b", "DP140+ HTR2C-": "2x2 cell c", "DP140- HTR2C-": "2x2 cell d",
            "odds ratio": "odds of DP140 detection given HTR2C+ (sample odds ratio, or Mantel–Haenszel pooled odds ratio for stratified rows) (point)",
            "95% CI lower": "lower limit (Woolf/log-scale Wald for 2x2 rows; Robins–Breslow–Greenland for pooled rows) (whisker)",
            "95% CI upper": "upper limit (whisker)", "test": "test behind the p in the row label", "p": "p of that test",
            "fold over-representation of HTR2C+ among DP140+": "(HTR2C+ share among DP140+ nuclei) / (HTR2C+ share among all nuclei); first row only"}
    bB = Block("B", "Supplementary Fig. 5b. Odds ratio for DP140 detection given HTR2C, unstratified and stratified (FCtx1)",
               bdf, cd_b, [FROZEN], f"{FF}/_F1_panels_DE.py --panel E",
               notes="Computed with the panel script's statsmodels calls (Table2x2, StratifiedTable).",
               fmts={"odds ratio": "0.00", "95% CI lower": "0.00", "95% CI upper": "0.00", "p": P,
                     "fold over-representation of HTR2C+ among DP140+": "0.00", "strata": "0"})
    rowsC = []
    for ct in ex:
        r = df[df.celltype == ct].iloc[0]
        npos, nneg = int(r.n_HTR2C_pos), int(r.n_total - r.n_HTR2C_pos)
        rowsC.append({"layer": LAYLAB[ct], "cell type": ct, "HTR2C status": "HTR2C+", "DP140+ nuclei": int(r.n_DP140_HTR2C_pos),
                      "nuclei": npos, "DP140+ rate (%)": 100 * r.n_DP140_HTR2C_pos / npos})
        rowsC.append({"layer": LAYLAB[ct], "cell type": ct, "HTR2C status": "HTR2C−", "DP140+ nuclei": int(r.n_DP140_HTR2C_neg),
                      "nuclei": nneg, "DP140+ rate (%)": 100 * r.n_DP140_HTR2C_neg / nneg})
    cdf = pd.DataFrame(rowsC)
    cd_c = {"layer": "excitatory layer class (heat-map row)", "cell type": "annotation", "HTR2C status": "heat-map column",
            "DP140+ nuclei": "nuclei on the published PacBio DP140+ list", "nuclei": "FCtx1 nuclei of the layer with that HTR2C status",
            "DP140+ rate (%)": "100 x DP140+ / nuclei (cell value and color)"}
    bC = Block("C", "Supplementary Fig. 5c. DP140+ rate in HTR2C+ and HTR2C− nuclei of the three excitatory layer classes (FCtx1)",
               cdf, cd_c, [FROZEN], f"{FF}/_F1_panels_DE.py --panel D", fmts={"DP140+ rate (%)": "0.00"})
    # D: within layer, four datasets
    rowsD = []
    tabs = {}
    for grp, cts in [("within L5/6", ["Ex_Neuron_L56"]), ("within L2/3 and L4 (control)", ["Ex_Neuron_L23", "Ex_Neuron_L4"])]:
        for s, tch in DS4:
            wl, hp = ann(s); dp = DP[(s, tch)]
            pos = [c_ for c_, t in wl.items() if t in cts and c_ in hp]
            neg = [c_ for c_, t in wl.items() if t in cts and c_ not in hp]
            kp, kn = sum(1 for c_ in pos if c_ in dp), sum(1 for c_ in neg if c_ in dp)
            tab = [[kp, len(pos) - kp], [kn, len(neg) - kn]]
            tabs[(grp, s, tch)] = tab
            o, p = stats.fisher_exact(tab)
            rowsD.append({"layer group": grp, "dataset": DSLAB[(s, tch)], "HTR2C+ nuclei": len(pos), "HTR2C+ DP140+": kp,
                          "HTR2C+ DP140+ (%)": 100 * kp / max(len(pos), 1), "HTR2C− nuclei": len(neg), "HTR2C− DP140+": kn,
                          "HTR2C− DP140+ (%)": 100 * kn / max(len(neg), 1),
                          "odds ratio": (o if (kp + kn) > 0 and np.isfinite(o) and not (kp == 0 and o == 0) else np.nan),
                          "test": "two-sided Fisher exact", "p": p})
    for grp in ["within L5/6", "within L2/3 and L4 (control)"]:
        st2 = StratifiedTable([np.array(tabs[(grp, s, "ONT")]) for s in ("FCtx1", "FCtx2")])
        lo, hi = st2.oddsratio_pooled_confint()
        rowsD.append({"layer group": grp, "dataset": "FCtx1 and FCtx2 Nanopore, donor-stratified",
                      "HTR2C+ nuclei": sum(tabs[(grp, s, "ONT")][0][0] + tabs[(grp, s, "ONT")][0][1] for s in ("FCtx1", "FCtx2")),
                      "HTR2C+ DP140+": sum(tabs[(grp, s, "ONT")][0][0] for s in ("FCtx1", "FCtx2")),
                      "HTR2C− nuclei": sum(tabs[(grp, s, "ONT")][1][0] + tabs[(grp, s, "ONT")][1][1] for s in ("FCtx1", "FCtx2")),
                      "HTR2C− DP140+": sum(tabs[(grp, s, "ONT")][1][0] for s in ("FCtx1", "FCtx2")),
                      "odds ratio": st2.oddsratio_pooled, "test": "Cochran–Mantel–Haenszel chi-square without continuity correction (statsmodels default)",
                      "p": st2.test_null_odds(correction=False).pvalue,
                      "p, continuity-corrected Mantel–Haenszel": st2.test_null_odds(correction=True).pvalue})
    ddf = pd.DataFrame(rowsD)
    cd_d = {"layer group": "sub-panel (left: Ex_Neuron_L56; right: Ex_Neuron_L23 and Ex_Neuron_L4 pooled)",
            "dataset": "donor and platform (junction re-calls of this study); last rows: donor-stratified Nanopore estimate",
            "HTR2C+ nuclei": "nuclei of the layer group with HTR2C+ (FCtx1: HTR2C_pos of the metadata; FCtx2: HTR2C > 0 in the object)",
            "HTR2C+ DP140+": "of those, DP140+ in the dataset", "HTR2C+ DP140+ (%)": "bar height, HTR2C+ (red)",
            "HTR2C− nuclei": "nuclei of the layer group with HTR2C−", "HTR2C− DP140+": "of those, DP140+",
            "HTR2C− DP140+ (%)": "bar height, HTR2C− (gray)",
            "odds ratio": "sample odds ratio (Mantel–Haenszel pooled odds ratio on the stratified rows); blank where not estimable",
            "test": "test", "p": "p of the test (on the stratified rows: Mantel–Haenszel chi-square without continuity correction, the value written in the panel)",
            "p, continuity-corrected Mantel–Haenszel": "Mantel–Haenszel p with continuity correction (stratified rows only; not drawn)"}
    bD = Block("D", "Supplementary Fig. 5d. DP140+ rate in HTR2C+ and HTR2C− nuclei within one layer, four datasets",
               ddf, cd_d, [SUBC, META, ASSIGN2, UMAP_H] + list(CELLS.values()), f"{FF}/_S13S14S15_supp_panels.py --panel S14D",
               notes="Cell types: FCtx1 from 09_FCtx1_meta_full.csv, FCtx2 from the per-barcode assignment (audit_input/FCtx2_barcode_celltype_assignments.txt), as in the panel script. "
                     "The odds ratios and p written into the panel are literals in the script; they are compared with these rows (manifest hard_coded). "
                     "The donor-stratified p in the panel and legend (0.072) is the Mantel–Haenszel test without continuity correction; "
                     "the Mantel–Haenszel p of Figure S7B is continuity-corrected.",
               fmts={"HTR2C+ DP140+ (%)": "0.0", "HTR2C− DP140+ (%)": "0.0", "odds ratio": "0.00", "p": P,
                     "p, continuity-corrected Mantel–Haenszel": P})
    sc = f"{FF}/_S13S14S15_supp_panels.py"
    di = ddf.set_index(["layer group", "dataset"])
    L5 = "within L5/6"; UP = "within L2/3 and L4 (control)"
    hard(5, "D", "1.95", di.loc[(L5, "FCtx1 PacBio"), "odds ratio"], "OR within L5/6, FCtx1 PacBio (panel text)", sc)
    hard(5, "D", "1.85", di.loc[(L5, "FCtx1 Nanopore"), "odds ratio"], "OR within L5/6, FCtx1 Nanopore (panel text)", sc)
    hard(5, "D", "1.92", di.loc[(L5, "FCtx2 Nanopore"), "odds ratio"], "OR within L5/6, FCtx2 Nanopore (panel text)", sc)
    pmin = min(di.loc[(L5, k), "p"] for k in ("FCtx1 PacBio", "FCtx1 Nanopore", "FCtx2 Nanopore"))
    hard(5, "D", "all p>0.12", pmin, "smallest Fisher p among the three estimable L5/6 datasets (panel text)", sc, ok=pmin > 0.12)
    hard(5, "D", "1.86", di.loc[(L5, "FCtx1 and FCtx2 Nanopore, donor-stratified"), "odds ratio"], "CMH OR, Nanopore, both donors (panel text)", sc)
    hard(5, "D", "0.072", di.loc[(L5, "FCtx1 and FCtx2 Nanopore, donor-stratified"), "p"], "CMH p, Nanopore, both donors (panel text)", sc)
    up_or = sorted(round(di.loc[(UP, k), "odds ratio"], 2) for k in ("FCtx1 Nanopore", "FCtx2 Nanopore"))
    hard(5, "D", "0.92", up_or[0], "upper-layer OR, Nanopore (panel text)", sc)
    hard(5, "D", "0.93", up_or[1], "upper-layer OR, Nanopore (panel text)", sc)
    up_p = [di.loc[(UP, k), "p"] for k in ("FCtx1 Nanopore", "FCtx2 Nanopore")]
    for k, pv in zip(("FCtx1 Nanopore", "FCtx2 Nanopore"), up_p):
        hard(5, "D", "1.0", pv, f"upper-layer Fisher p, {k} (panel text 'p=1.0')", sc)
    bD.hard_coded = [h for h in HARD if h["figure"] == "Figure S5" and h["panel"] == "D"]
    # legend checks
    for dn, n_sh, k_sh, pct_sh in [("FCtx1", "8,055", "371", "4.6"), ("FCtx2", "7,075", "508", "7.2")]:
        sub = a[a.donor == dn]
        snip = "FCtx1, 8,055 nuclei, of which 371 (4.6%) are HTR2C+" if dn == "FCtx1" else "FCtx2, 7,075 nuclei, 508 (7.2%) HTR2C+"
        chk(5, "A", snip, n_sh, len(sub), f"{dn} nuclei")
        chk(5, "A", snip, k_sh, int(sub["HTR2C+ (at least one count)"].sum()), f"{dn} HTR2C+")
        chk(5, "A", snip, pct_sh, 100 * sub["HTR2C+ (at least one count)"].mean(), f"{dn} HTR2C+ %")
    s56 = a[(a.donor == "FCtx1") & (a["cell type"] == "Ex_Neuron_L56")]
    chk(5, "A", "HTR2C is detected in 43.5% of Ex_Neuron_L56 nuclei", "43.5", 100 * s56["HTR2C+ (at least one count)"].mean(), "FCtx1 L56 HTR2C+ % (object)")
    bi = bdf.set_index("comparison")
    r0 = bi.loc["all nuclei, unstratified"]
    chk(5, "B", "all nuclei unstratified OR 3.43 (2.24–5.27)", "3.43", r0["odds ratio"], "OR")
    chk(5, "B", "all nuclei unstratified OR 3.43 (2.24–5.27)", "2.24", r0["95% CI lower"], "CI lower")
    chk(5, "B", "all nuclei unstratified OR 3.43 (2.24–5.27)", "5.27", r0["95% CI upper"], "CI upper")
    chk(5, "B", "(p=5.8×10⁻⁷, HTR2C+ nuclei being 2.96-fold", "5.8×10⁻⁷", r0["p"], "hypergeometric p")
    chk(5, "B", "(p=5.8×10⁻⁷, HTR2C+ nuclei being 2.96-fold", "2.96", r0["fold over-representation of HTR2C+ among DP140+"], "fold")
    r1 = bi.loc["all nuclei, stratified by cell type"]
    for sh, v, w in [("1.56", r1["odds ratio"], "OR"), ("0.93", r1["95% CI lower"], "lo"), ("2.59", r1["95% CI upper"], "hi"), ("0.09", r1["p"], "p"), ("11", r1["strata"], "types")]:
        chk(5, "B", "Cochran–Mantel–Haenszel OR 1.56 (0.93–2.59, p=0.09, 11 informative types)", sh, v, f"CMH cell type {w}")
    r2 = bi.loc["excitatory neurons, unstratified"]
    chk(5, "B", "excitatory neurons unstratified OR 2.01 (two-sided Fisher p=0.016)", "2.01", r2["odds ratio"], "OR")
    chk(5, "B", "excitatory neurons unstratified OR 2.01 (two-sided Fisher p=0.016)", "0.016", r2["p"], "p")
    r3 = bi.loc["excitatory neurons, stratified by layer"]
    for sh, v, w in [("1.26", r3["odds ratio"], "OR"), ("0.67", r3["95% CI lower"], "lo"), ("2.39", r3["95% CI upper"], "hi"), ("0.49", r3["p"], "p")]:
        chk(5, "B", "CMH OR 1.26 (0.67–2.39, p=0.49)", sh, v, f"CMH layer {w}")
    r4 = bi.loc["Ex_Neuron_L56 only"]
    for sh, v, w in [("1.77", r4["odds ratio"], "OR"), ("0.78", r4["95% CI lower"], "lo"), ("4.03", r4["95% CI upper"], "hi"), ("0.21", r4["p"], "p")]:
        chk(5, "B", "Ex_Neuron_L56 alone OR 1.77 (0.78–4.03, two-sided Fisher p=0.21)", sh, v, f"L56 {w}")
    ci_ = cdf.set_index(["cell type", "HTR2C status"])
    chk(5, "C", "Ex_Neuron_L56 18.8% of HTR2C+ nuclei, 15 of 80", "18.8", ci_.loc[("Ex_Neuron_L56", "HTR2C+"), "DP140+ rate (%)"], "L56 HTR2C+")
    chk(5, "C", "Ex_Neuron_L56 18.8% of HTR2C+ nuclei, 15 of 80", "15", ci_.loc[("Ex_Neuron_L56", "HTR2C+"), "DP140+ nuclei"], "k")
    chk(5, "C", "Ex_Neuron_L56 18.8% of HTR2C+ nuclei, 15 of 80", "80", ci_.loc[("Ex_Neuron_L56", "HTR2C+"), "nuclei"], "n")
    chk(5, "C", "11.5% of HTR2C− nuclei, 12 of 104", "11.5", ci_.loc[("Ex_Neuron_L56", "HTR2C−"), "DP140+ rate (%)"], "L56 HTR2C−")
    chk(5, "C", "11.5% of HTR2C− nuclei, 12 of 104", "12", ci_.loc[("Ex_Neuron_L56", "HTR2C−"), "DP140+ nuclei"], "k")
    chk(5, "C", "11.5% of HTR2C− nuclei, 12 of 104", "104", ci_.loc[("Ex_Neuron_L56", "HTR2C−"), "nuclei"], "n")
    chk(5, "C", "L2/3 4.0% and 3.9%", "4.0", ci_.loc[("Ex_Neuron_L23", "HTR2C+"), "DP140+ rate (%)"], "L23 +")
    chk(5, "C", "L2/3 4.0% and 3.9%", "3.9", ci_.loc[("Ex_Neuron_L23", "HTR2C−"), "DP140+ rate (%)"], "L23 −")
    chk(5, "C", "L4 4.3% and 10.0%", "4.3", ci_.loc[("Ex_Neuron_L4", "HTR2C+"), "DP140+ rate (%)"], "L4 +")
    chk(5, "C", "L4 4.3% and 10.0%", "10.0", ci_.loc[("Ex_Neuron_L4", "HTR2C−"), "DP140+ rate (%)"], "L4 −")
    for ds, o_sh, a_, b_, c_, d_, p_sh, snip in [
            ("FCtx1 PacBio", "1.95", "15", "80", "11", "104", "0.14", "1.95 (15/80 against 11/104, p=0.14) in FCtx1 PacBio"),
            ("FCtx1 Nanopore", "1.85", "19", "80", "15", "104", "0.13", "1.85 (19/80 against 15/104, p=0.13) in FCtx1 Nanopore"),
            ("FCtx2 Nanopore", "1.92", "3", "21", "4", "50", "0.41", "1.92 (3/21 against 4/50, p=0.41) in FCtx2 Nanopore")]:
        r_ = di.loc[(L5, ds)]
        chk(5, "D", snip, o_sh, r_["odds ratio"], f"{ds} OR")
        chk(5, "D", snip, a_, r_["HTR2C+ DP140+"], f"{ds} a")
        chk(5, "D", snip, b_, r_["HTR2C+ nuclei"], f"{ds} HTR2C+ n")
        chk(5, "D", snip, c_, r_["HTR2C− DP140+"], f"{ds} c")
        chk(5, "D", snip, d_, r_["HTR2C− nuclei"], f"{ds} HTR2C− n")
        chk(5, "D", snip, p_sh, r_["p"], f"{ds} p")
    r_ = di.loc[(L5, "FCtx2 PacBio")]
    for sh, v in [("0", r_["HTR2C+ DP140+"]), ("21", r_["HTR2C+ nuclei"]), ("1", r_["HTR2C− DP140+"]), ("50", r_["HTR2C− nuclei"])]:
        chk(5, "D", "(0/21 against 1/50)", sh, v, "FCtx2 PacBio L5/6")
    chk(5, "D", "Cochran–Mantel–Haenszel p=0.072", "0.072", di.loc[(L5, "FCtx1 and FCtx2 Nanopore, donor-stratified"), "p"], "CMH p")
    chk(5, "D", "the odds ratio is 0.92 to 0.93", "0.92", up_or[0], "upper-layer OR min")
    chk(5, "D", "the odds ratio is 0.92 to 0.93", "0.93", up_or[1], "upper-layer OR max")
    register("SuppFig5", 5, spec, [bA, bB, bC, bD])


# ================================================================================================
# Supplementary Figure 6 (single panel, no letter)
# ================================================================================================
def fig_s6():
    spec = f"{COMP}/FigureS6.yaml"
    sea_all = pd.read_csv(f"{ALLEN}/SEAAD_by_subclass_donor.csv")
    sea = sea_all[sea_all.n_cells >= 20]
    ORDER_H = ["L2/3 IT", "L4 IT", "L5 IT", "L6 IT", "L6 IT Car3", "L5 ET", "L5/6 NP", "L6 CT", "L6b"]
    INH_H = ["Vip", "Sncg", "Pax6", "Sst", "Pvalb", "Lamp5"]
    whb = pd.read_csv(f"{ALLEN}/WHB_neocortex_by_supercluster.csv").set_index("supercluster")
    whbd_all = pd.read_csv(f"{ALLEN}/WHB_neocortex_by_supercluster_donor.csv")
    whbd = whbd_all[whbd_all.n_cells >= 20]
    ORDER_W = ["Upper-layer intratelencephalic", "Deep-layer intratelencephalic", "Deep-layer near-projecting", "Deep-layer corticothalamic and 6b"]
    LAB_W = ["Upper IT", "Deep IT", "Deep NP", "CT / 6b"]
    INH_W = ["CGE interneuron", "MGE interneuron"]; LABI_W = ["CGE IN", "MGE IN"]
    wmb = pd.read_csv(f"{ALLEN}/WMB_isocortex_by_subclass.csv").set_index("subclass")
    ORDER_M = ["007 L2/3 IT CTX Glut", "006 L4/5 IT CTX Glut", "005 L5 IT CTX Glut", "004 L6 IT CTX Glut", "001 CLA-EPd-CTX Car3 Glut",
               "022 L5 ET CTX Glut", "032 L5 NP CTX Glut", "030 L6 CT CTX Glut", "029 L6b CTX Glut"]
    LAB_M = ["L2/3 IT", "L4/5 IT", "L5 IT", "L6 IT", "Car3", "L5 ET", "L5 NP", "L6 CT", "L6b"]
    INH_M = ["046 Vip Gaba", "047 Sncg Gaba", "049 Lamp5 Gaba", "052 Pvalb Gaba", "053 Sst Gaba"]
    LABI_M = ["Vip", "Sncg", "Lamp5", "Pvalb", "Sst"]
    rows = []
    for sc_ in ORDER_H + INH_H:
        v = sea[sea.Subclass == sc_]
        rows.append({"atlas": "SEA-AD MTG (human)", "neuron class": "excitatory" if sc_ in ORDER_H else "inhibitory",
                     "subclass or supercluster": sc_, "axis label": sc_, "row type": "bar (mean over donors)", "donor": None,
                     "HTR2C+ (%)": v.HTR2C_pct_pos.mean(), "SD over donors": v.HTR2C_pct_pos.std(), "donors": len(v),
                     "cells": int(v.n_cells.sum())})
    for sc_ in ORDER_H + INH_H:
        for _, r in sea[sea.Subclass == sc_].iterrows():
            rows.append({"atlas": "SEA-AD MTG (human)", "neuron class": "excitatory" if sc_ in ORDER_H else "inhibitory",
                         "subclass or supercluster": sc_, "axis label": sc_, "row type": "donor point", "donor": r.donor_id,
                         "HTR2C+ (%)": r.HTR2C_pct_pos, "cells": int(r.n_cells)})
    for sc_, lab in zip(ORDER_W + INH_W, LAB_W + LABI_W):
        rows.append({"atlas": "Allen WHB neocortex (human)", "neuron class": "excitatory" if sc_ in ORDER_W else "inhibitory",
                     "subclass or supercluster": sc_, "axis label": lab, "row type": "bar (all cells)", "donor": None,
                     "HTR2C+ (%)": whb.loc[sc_, "HTR2C_pct_pos"], "donors": int((whbd.supercluster == sc_).sum()),
                     "cells": int(whb.loc[sc_, "n_cells"])})
    for sc_, lab in zip(ORDER_W + INH_W, LAB_W + LABI_W):
        for _, r in whbd[whbd.supercluster == sc_].iterrows():
            rows.append({"atlas": "Allen WHB neocortex (human)", "neuron class": "excitatory" if sc_ in ORDER_W else "inhibitory",
                         "subclass or supercluster": sc_, "axis label": lab, "row type": "donor point", "donor": r.donor_label,
                         "HTR2C+ (%)": r.HTR2C_pct_pos, "cells": int(r.n_cells)})
    for sc_, lab in zip(ORDER_M + INH_M, LAB_M + LABI_M):
        rows.append({"atlas": "Allen WMB isocortex (mouse, Htr2c)", "neuron class": "excitatory" if sc_ in ORDER_M else "inhibitory",
                     "subclass or supercluster": sc_, "axis label": lab, "row type": "bar (all cells)", "donor": None,
                     "HTR2C+ (%)": wmb.loc[sc_, "Htr2c_pct_pos"], "cells": int(wmb.loc[sc_, "n_cells"])})
    df = pd.DataFrame(rows)
    df["donors"] = df["donors"].astype("Int64")
    cd = {"atlas": "reference atlas (sub-panel, left to right)", "neuron class": "excitatory (blue) or inhibitory (gray)",
          "subclass or supercluster": "atlas label", "axis label": "tick label in the panel",
          "row type": "bar value, or one per-donor point drawn over the bar",
          "donor": "donor identifier (donor points only)",
          "HTR2C+ (%)": "percentage of cells with at least one HTR2C (human) or Htr2c (mouse) UMI; SEA-AD bars are the mean of the per-donor percentages",
          "SD over donors": "standard deviation of the per-donor percentages (SEA-AD bars; whisker)",
          "donors": "donors with at least 20 cells in the group (points drawn)", "cells": "cells in the group (bar) or of the donor in the group (point)"}
    b = Block("", "Supplementary Fig. 6. HTR2C detection by cortical neuron subclass in three reference atlases: bars and per-donor points",
              df, cd, [f"{ALLEN}/SEAAD_by_subclass_donor.csv", f"{ALLEN}/WHB_neocortex_by_supercluster.csv",
                       f"{ALLEN}/WHB_neocortex_by_supercluster_donor.csv", f"{ALLEN}/WMB_isocortex_by_subclass.csv"],
              f"{AN}/2026-09-03_full_reaudit/F_allen_htr2c/analysis_plot_htr2c_subclass.py",
              notes="Single-panel figure without a letter. Per-donor rows use only donors with at least 20 cells in the group, as drawn. "
                    "The aggregated tables omit groups of fewer than 20 cells, so their rows sum to fewer cells than the atlas totals in the legend. "
                    "The whole-mouse-brain table is aggregated over animals and has no per-animal values.",
              fmts={"HTR2C+ (%)": "0.00", "SD over donors": "0.00"})
    bars = df[df["row type"] != "donor point"].set_index(["atlas", "subclass or supercluster"])
    S = "SEA-AD MTG (human)"; W = "Allen WHB neocortex (human)"; M = "Allen WMB isocortex (mouse, Htr2c)"
    for sc_, m_sh, s_sh in [("L5/6 NP", "99.4", "1.6"), ("L5 ET", "63.2", "11.9"), ("L6 IT Car3", "37.1", "11.7"), ("L6 CT", "16.8", "8.2"),
                            ("Vip", "35.2", "9.9"), ("Pax6", "15.0", "5.7"), ("Sncg", "14.3", "5.8"), ("Sst", "13.2", "5.8"), ("Pvalb", "7.6", "2.4"), ("Lamp5", "4.0", "2.0")]:
        snip = f"{sc_} {m_sh} ± {s_sh}%"
        chk(6, "", snip, m_sh, bars.loc[(S, sc_), "HTR2C+ (%)"], f"SEA-AD {sc_} mean")
        chk(6, "", snip, s_sh, bars.loc[(S, sc_), "SD over donors"], f"SEA-AD {sc_} SD")
    rest = [bars.loc[(S, s_), "HTR2C+ (%)"] for s_ in ["L2/3 IT", "L4 IT", "L5 IT", "L6 IT", "L6b"]]
    chk(6, "", "L2/3 IT, L4 IT, L5 IT, L6 IT and L6b 4.8–6.8%", "4.8", min(rest), "SEA-AD min of five")
    chk(6, "", "L2/3 IT, L4 IT, L5 IT, L6 IT and L6b 4.8–6.8%", "6.8", max(rest), "SEA-AD max of five")
    chk(6, "", "86 for L5/6 NP", "86", bars.loc[(S, "L5/6 NP"), "donors"], "donors L5/6 NP")
    chk(6, "", "and 55 for L5 ET", "55", bars.loc[(S, "L5 ET"), "donors"], "donors L5 ET")
    others = [bars.loc[(S, s_), "donors"] for s_ in ORDER_H + INH_H if s_ not in ("L5/6 NP", "L5 ET")]
    chk(6, "", "which is 83–89 for most subclasses", "83", min(others), "min donors, other subclasses")
    chk(6, "", "which is 83–89 for most subclasses", "89", max(others), "max donors, other subclasses")
    for sc_, sh in [("Deep-layer near-projecting", "95.7"), ("Deep-layer corticothalamic and 6b", "8.4"), ("Deep-layer intratelencephalic", "8.0"),
                    ("Upper-layer intratelencephalic", "2.8"), ("CGE interneuron", "26.9"), ("MGE interneuron", "12.0")]:
        nm = {"Deep-layer near-projecting": "deep-layer near-projecting 95.7%", "Deep-layer corticothalamic and 6b": "corticothalamic and 6b 8.4%",
              "Deep-layer intratelencephalic": "deep-layer intratelencephalic 8.0%", "Upper-layer intratelencephalic": "upper-layer intratelencephalic 2.8%",
              "CGE interneuron": "CGE interneurons 26.9%", "MGE interneuron": "MGE interneurons 12.0%"}[sc_]
        chk(6, "", nm, sh, bars.loc[(W, sc_), "HTR2C+ (%)"], f"WHB {sc_}")
    npd = df[(df.atlas == W) & (df["row type"] == "donor point") & (df["subclass or supercluster"] == "Deep-layer near-projecting")]["HTR2C+ (%)"]
    chk(6, "", "deep-layer near-projecting 87.7–96.8%", "87.7", npd.min(), "WHB NP donor min")
    chk(6, "", "deep-layer near-projecting 87.7–96.8%", "96.8", npd.max(), "WHB NP donor max")
    chk(6, "", "points, the four donors", "4", len(npd), "WHB NP donors drawn")
    for sc_, snip, sh in [("032 L5 NP CTX Glut", "L5 NP CTX Glut 58.9%", "58.9"), ("001 CLA-EPd-CTX Car3 Glut", "CLA-EPd-CTX Car3 55.7%", "55.7"),
                          ("022 L5 ET CTX Glut", "L5 ET 14.0%", "14.0"), ("006 L4/5 IT CTX Glut", "L4/5 IT 12.7%", "12.7"),
                          ("005 L5 IT CTX Glut", "L5 IT 8.3%", "8.3"), ("007 L2/3 IT CTX Glut", "L2/3 IT 7.8%", "7.8"),
                          ("030 L6 CT CTX Glut", "L6 CT 6.5%", "6.5"), ("029 L6b CTX Glut", "L6b 6.3%", "6.3"), ("004 L6 IT CTX Glut", "L6 IT 3.0%", "3.0"),
                          ("047 Sncg Gaba", "Sncg 76.5%", "76.5"), ("046 Vip Gaba", "Vip 52.6%", "52.6"), ("052 Pvalb Gaba", "Pvalb 24.5%", "24.5"),
                          ("049 Lamp5 Gaba", "Lamp5 8.4%", "8.4"), ("053 Sst Gaba", "Sst 8.1%", "8.1")]:
        chk(6, "", snip, sh, bars.loc[(M, sc_), "HTR2C+ (%)"], f"WMB {sc_}")
    # values in the legend that come from the same aggregated tables but are not drawn
    sea_sub = pd.read_csv(f"{ALLEN}/SEAAD_by_subclass.csv")
    chk(6, "", "2024-02-13 release, 1,378,211 nuclei", "1,378,211", int(sea_sub.n_cells.sum()), "SEA-AD nuclei (sum over SEAAD_by_subclass.csv; not drawn)")
    chk(6, "", "(1,111,088 cells, 4 donors)", "1,111,088", int(whb.n_cells.sum()), "WHB neocortical cells (sum over superclusters; not drawn)",
        explained="The aggregation (server_scripts/aggregate_htr2c.py, summarize(min_cells=20)) drops groups of fewer than 20 cells, so the table rows "
                  "sum to fewer cells than the atlas selection; the legend total is the whole neocortical selection (F_allen_htr2c/RESULTS.md).")
    chk(6, "", "(1,456,617 cells from 84 animals)", "1,456,617", int(wmb.n_cells.sum()), "WMB isocortex cells (sum over subclasses; not drawn)",
        explained="Same reason: subclasses with fewer than 20 cells are not in WMB_isocortex_by_subclass.csv; the legend total is the whole isocortex selection (RESULTS.md).")
    chk(6, "", "is 21.7 (SEA-AD)", "21.7", float(sea_sub.set_index(sea_sub.columns[0]).loc["L5/6 NP", "HTR2C_mean_cp10k"]), "SEA-AD L5/6 NP mean CP10k (not drawn)")
    chk(6, "", "20.6 (whole human brain)", "20.6", whb.loc["Deep-layer near-projecting", "HTR2C_mean_cp10k"], "WHB NP mean CP10k (not drawn)")
    chk(6, "", "99.9% express TSHZ2 and 64% FEZF2", "99.9", whb.loc["Deep-layer near-projecting", "TSHZ2_pct_pos"], "WHB NP TSHZ2 (not drawn)")
    chk(6, "", "99.9% express TSHZ2 and 64% FEZF2", "64", whb.loc["Deep-layer near-projecting", "FEZF2_pct_pos"], "WHB NP FEZF2 (not drawn)")
    chk(6, "", "99.9% express Tshz2 and 85% Fezf2", "99.9", wmb.loc["032 L5 NP CTX Glut", "Tshz2_pct_pos"], "WMB L5 NP Tshz2 (not drawn)")
    chk(6, "", "99.9% express Tshz2 and 85% Fezf2", "85", wmb.loc["032 L5 NP CTX Glut", "Fezf2_pct_pos"], "WMB L5 NP Fezf2 (not drawn)")
    register("SuppFig6", 6, spec, [b])


# ================================================================================================
# Supplementary Figure 7
# ================================================================================================
def fig_s7():
    spec = f"{COMP}/FigureS7.yaml"
    sub = list(csv.DictReader(open(SUBC)))
    for r in sub:
        r["bc"] = r["cell"].split("-")[0]
    CL = sorted(set(r["seurat_clusters"] for r in sub), key=int)
    NAME = {"0": "NP-like", "1": "CT-like", "2": "IT-like", "3": "other", "4": "ET-like"}
    # A (dot plot; _F1CDEF_deep_layer_panels.py --panel F)
    GENES = [g for g in ["TSHZ2", "HTR2C", "FEZF2", "SYT6", "RORB", "THEMIS", "POSTN"] if f"g_{g}" in sub[0]]
    rows = []
    for c in CL:
        cs = [r for r in sub if r["seurat_clusters"] == c]
        for g in GENES:
            v = np.array([float(r[f"g_{g}"] or 0) for r in cs])
            rows.append({"sub-cluster": int(c), "sub-cluster name": NAME[c], "gene": g, "nuclei in sub-cluster": len(cs),
                         "nuclei expressing": int((v > 0).sum()), "nuclei expressing (%)": 100 * (v > 0).mean(),
                         "mean expression among expressing nuclei": v[v > 0].mean() if (v > 0).any() else 0.0})
    adf = pd.DataFrame(rows)
    cd_a = {"sub-cluster": "Ex_Neuron_L56 sub-cluster (Seurat cluster of the 255 deep-layer nuclei of both donors); row of the dot plot",
            "sub-cluster name": "label used in the panel", "gene": "marker gene (column of the dot plot)",
            "nuclei in sub-cluster": "nuclei of the sub-cluster, both donors", "nuclei expressing": "nuclei with expression > 0 (at least one UMI)",
            "nuclei expressing (%)": "dot size", "mean expression among expressing nuclei": "mean log-normalized expression among the expressing nuclei (dot color)"}
    bA = Block("A", "Supplementary Fig. 7a. Markers of the deep-layer sub-clusters: fraction of nuclei expressing and mean expression among them",
               adf, cd_a, [SUBC], f"{FF}/_F1CDEF_deep_layer_panels.py --panel F",
               fmts={"nuclei expressing (%)": "0.0", "mean expression among expressing nuclei": "0.000"})
    # A (continued): top markers of sub-cluster 0 by effect size (item 20 of data_requests.md)
    mk = pd.read_csv(SUBC_MARKERS, dtype={"gene": str})
    m0 = mk[mk.cluster == 0].copy()
    assert len(m0) == 1234, len(m0)
    m0 = m0.sort_values(["avg_log2FC", "gene"], ascending=[False, True], kind="stable").reset_index(drop=True)
    m0["rank"] = np.arange(1, len(m0) + 1)
    top = m0.head(10)
    a2 = pd.DataFrame({"rank by log2 fold change (of 1,234)": top["rank"], "gene": top.gene.astype(str),
                       "drawn in the panel": top.gene.isin(GENES).astype(int),
                       "average log2 fold change": top.avg_log2FC, "nuclei expressing, sub-cluster 0 (fraction)": top["pct.1"],
                       "nuclei expressing, other sub-clusters (fraction)": top["pct.2"], "p": top.p_val, "Bonferroni-adjusted p": top.p_val_adj})
    cd_a2 = {"rank by log2 fold change (of 1,234)": "rank among the 1,234 markers of sub-cluster 0, ordered by average log2 fold change",
             "gene": "gene symbol", "drawn in the panel": "1 = a column of the dot plot; 0 = not drawn",
             "average log2 fold change": "Seurat FindAllMarkers avg_log2FC, sub-cluster 0 against the other four sub-clusters",
             "nuclei expressing, sub-cluster 0 (fraction)": "pct.1: fraction of sub-cluster 0 nuclei with at least one UMI",
             "nuclei expressing, other sub-clusters (fraction)": "pct.2: fraction of nuclei of sub-clusters 1-4 with at least one UMI",
             "p": "two-sided Wilcoxon rank-sum p", "Bonferroni-adjusted p": "p adjusted over the genes of the dataset (Seurat p_val_adj)"}
    bA2 = Block("A", "Supplementary Fig. 7a (continued). Top ten markers of sub-cluster 0 by effect size; genes not drawn in the panel marked 0",
                a2, cd_a2, [SUBC_MARKERS], f"{AN}/2026-09-03_full_reaudit/N_fctx_ont/server_scripts/fctx_deep_subcluster.R",
                notes="FindAllMarkers(only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25), Wilcoxon, run by fctx_deep_subcluster.R on the 255 "
                      "Ex_Neuron_L56 nuclei of both donors (FCtx_L56_subcluster_markers.csv, 1,234 markers for sub-cluster 0). LINC02107 and ADAMTS12 "
                      "(ranks 2 and 3) are not drawn; the Figure S7A legend no longer names them.",
                fmts={"average log2 fold change": "0.00", "nuclei expressing, sub-cluster 0 (fraction)": "0.000",
                      "nuclei expressing, other sub-clusters (fraction)": "0.000", "p": P, "Bonferroni-adjusted p": P})
    bA.extra.append(bA2)
    t0 = top.set_index("gene")
    snip = "ahead of LINC02107 (6.5) and ADAMTS12 (6.4)"
    chk(7, "A", snip, "6.5", t0.loc["LINC02107", "avg_log2FC"], "sc0 LINC02107 log2FC (rank 2)")
    chk(7, "A", snip, "6.4", t0.loc["ADAMTS12", "avg_log2FC"], "sc0 ADAMTS12 log2FC (rank 3)")
    assert list(top.gene[:3]) == ["HTR2C", "LINC02107", "ADAMTS12"], list(top.gene[:3])
    chk(7, "A", "HTR2C ranks first by effect size (log2 fold change 7.4", "7.4", t0.loc["HTR2C", "avg_log2FC"], "sc0 HTR2C log2FC (rank 1)")
    chk(7, "A", "adjusted p=6.5×10⁻⁴³", "6.5×10⁻⁴³", t0.loc["HTR2C", "p_val_adj"], "sc0 HTR2C adjusted p")
    # B
    ds = [("FCtx1", "PacBio"), ("FCtx1", "ONT"), ("FCtx2", "PacBio"), ("FCtx2", "ONT")]
    rows, tabs = [], {}
    for s, t in ds:
        a_ = [r for r in sub if r["seurat_clusters"] in ("0", "2") and r["sample"] == s]
        b_ = [r for r in sub if r["seurat_clusters"] in ("1", "3", "4") and r["sample"] == s]
        ka = sum(1 for r in a_ if r["bc"] in DP[(s, t)]); kb = sum(1 for r in b_ if r["bc"] in DP[(s, t)])
        tab = [[ka, len(a_) - ka], [kb, len(b_) - kb]]
        tabs[(s, t)] = tab
        o, p = stats.fisher_exact(tab)
        lo, hi = woolf(ka, len(a_) - ka, kb, len(b_) - kb)
        rows.append({"dataset": DSLAB[(s, t)], "NP-like and IT-like nuclei (sub-clusters 0, 2)": len(a_), "NP-like and IT-like DP140+": ka,
                     "NP-like and IT-like DP140+ (%)": 100 * ka / max(len(a_), 1), "remainder nuclei (sub-clusters 1, 3, 4)": len(b_),
                     "remainder DP140+": kb, "remainder DP140+ (%)": 100 * kb / max(len(b_), 1),
                     "odds ratio": o if np.isfinite(o) else np.nan, "95% CI lower (Woolf)": lo, "95% CI upper (Woolf)": hi,
                     "test": "two-sided Fisher exact", "p": p})
    st = StratifiedTable([np.array(tabs[("FCtx1", "ONT")]), np.array(tabs[("FCtx2", "ONT")])])
    lo, hi = st.oddsratio_pooled_confint()
    lors, ws_ = [], []
    for s in ("FCtx1", "FCtx2"):
        (a1, b1), (c1, d1) = tabs[(s, "ONT")]
        lors.append(math.log(a1 * d1 / (b1 * c1))); ws_.append(1 / (1 / a1 + 1 / b1 + 1 / c1 + 1 / d1))
    lbar = sum(w * l for w, l in zip(ws_, lors)) / sum(ws_)
    Q = sum(w * (l - lbar) ** 2 for w, l in zip(ws_, lors))
    pQ = stats.chi2.sf(Q, len(lors) - 1)
    rows.append({"dataset": "FCtx1 and FCtx2 Nanopore, donor-stratified",
                 "NP-like and IT-like nuclei (sub-clusters 0, 2)": sum(tabs[(s, "ONT")][0][0] + tabs[(s, "ONT")][0][1] for s in ("FCtx1", "FCtx2")),
                 "NP-like and IT-like DP140+": sum(tabs[(s, "ONT")][0][0] for s in ("FCtx1", "FCtx2")),
                 "remainder nuclei (sub-clusters 1, 3, 4)": sum(tabs[(s, "ONT")][1][0] + tabs[(s, "ONT")][1][1] for s in ("FCtx1", "FCtx2")),
                 "remainder DP140+": sum(tabs[(s, "ONT")][1][0] for s in ("FCtx1", "FCtx2")),
                 "odds ratio": st.oddsratio_pooled, "95% CI lower (Woolf)": lo, "95% CI upper (Woolf)": hi,
                 "test": "Mantel–Haenszel (continuity-corrected chi-square), donors as strata", "p": st.test_null_odds(correction=True).pvalue,
                 "Breslow–Day p": st.test_equal_odds().pvalue, "Cochran's Q p": pQ})
    import statsmodels.formula.api as smf
    import statsmodels.api as sm
    lg = pd.DataFrame([{"y": int(r["bc"] in DP[(r["sample"], "ONT")]), "target": int(r["seurat_clusters"] in ("0", "2")), "sample": r["sample"]} for r in sub])
    fit = smf.glm("y ~ target + C(sample)", lg, family=sm.families.Binomial()).fit()
    lci = np.exp(fit.conf_int().loc["target"])
    rows.append({"dataset": "FCtx1 and FCtx2 Nanopore, logistic regression with donor as covariate",
                 "NP-like and IT-like nuclei (sub-clusters 0, 2)": int(lg.target.sum()), "NP-like and IT-like DP140+": int(lg[lg.target == 1].y.sum()),
                 "remainder nuclei (sub-clusters 1, 3, 4)": int((lg.target == 0).sum()), "remainder DP140+": int(lg[lg.target == 0].y.sum()),
                 "odds ratio": float(np.exp(fit.params["target"])), "95% CI lower (Woolf)": float(lci.iloc[0]), "95% CI upper (Woolf)": float(lci.iloc[1]),
                 "test": "binomial GLM (logit) y ~ sub-cluster group + donor; two-sided Wald test", "p": float(fit.pvalues["target"])})
    bdf = pd.DataFrame(rows)
    cd_b = {"dataset": "donor and platform (junction re-calls of this study); last row: donor-stratified Nanopore estimate (drawn as the panel annotation)",
            "NP-like and IT-like nuclei (sub-clusters 0, 2)": "nuclei of the donor in sub-clusters 0 and 2",
            "NP-like and IT-like DP140+": "of those, DP140+ in the dataset", "NP-like and IT-like DP140+ (%)": "bar height (red)",
            "remainder nuclei (sub-clusters 1, 3, 4)": "nuclei of the donor in sub-clusters 1, 3 and 4", "remainder DP140+": "of those, DP140+",
            "remainder DP140+ (%)": "bar height (gray)", "odds ratio": "sample odds ratio (Mantel–Haenszel pooled odds ratio on the last row); blank where infinite",
            "95% CI lower (Woolf)": "Woolf (log-scale Wald) lower limit; Robins–Breslow–Greenland on the last row",
            "95% CI upper (Woolf)": "upper limit (Wald on the logistic-regression row)", "test": "test", "p": "p",
            "Breslow–Day p": "Breslow–Day test of equal odds ratios over donors (Mantel–Haenszel row)",
            "Cochran's Q p": "Cochran's Q on the inverse-variance-weighted log odds ratios of the two donors (Mantel–Haenszel row)"}
    bB = Block("B", "Supplementary Fig. 7b. DP140 detection in the NP-like and IT-like sub-clusters against the remainder, by donor and platform",
               bdf, cd_b, [SUBC] + list(CELLS.values()), f"{FF}/_S13S14S15_supp_panels.py --panel S15B",
               fmts={"NP-like and IT-like DP140+ (%)": "0.0", "remainder DP140+ (%)": "0.0", "odds ratio": "0.00",
                     "95% CI lower (Woolf)": "0.00", "95% CI upper (Woolf)": "0.00", "p": P, "Breslow–Day p": "0.00", "Cochran's Q p": "0.00"},
               notes="The annotation written in the panel ('OR 4.06, p=8.2e-4, donor-adjusted, Nanopore') is the logistic-regression row "
                     "(OR 4.058, Wald p=8.19e-4); the legend gives the Mantel–Haenszel row (OR 4.05, continuity-corrected p=8.1e-4).")
    mh = bdf.iloc[-2]
    lgr = bdf.iloc[-1]
    mh_txt = open(MH_RESULTS).read()
    assert "MH OR = 4.05" in mh_txt
    hard(7, "B", "4.06", lgr["odds ratio"], "donor-adjusted Nanopore OR written in the panel; equals the logistic-regression row "
         "(the Mantel–Haenszel OR of the legend is 4.05, 2026-09-25_donor_stratified_subcluster/RESULTS.md)", f"{FF}/_S13S14S15_supp_panels.py")
    hard(7, "B", "8.2e-4", lgr["p"], "donor-adjusted Nanopore p written in the panel; equals the logistic-regression Wald p "
         "(the legend's continuity-corrected Mantel–Haenszel p is 8.1e-4)", f"{FF}/_S13S14S15_supp_panels.py",
         ok=f"{lgr['p']:.1e}" == "8.2e-04")
    bB.hard_coded = [h for h in HARD if h["figure"] == "Figure S7" and h["panel"] == "B"]
    # C
    rows = []
    for c in CL:
        n1 = sum(1 for r in sub if r["seurat_clusters"] == c and r["sample"] == "FCtx1")
        n2 = sum(1 for r in sub if r["seurat_clusters"] == c and r["sample"] == "FCtx2")
        rows.append({"sub-cluster": int(c), "sub-cluster name": NAME[c], "FCtx1 nuclei": n1, "FCtx2 nuclei": n2, "nuclei, both donors": n1 + n2})
    cdf = pd.DataFrame(rows)
    cd_c = {"sub-cluster": "Ex_Neuron_L56 sub-cluster (bar)", "sub-cluster name": "label", "FCtx1 nuclei": "stacked segment (red)",
            "FCtx2 nuclei": "stacked segment (blue)", "nuclei, both donors": "bar length"}
    bC = Block("C", "Supplementary Fig. 7c. Deep-layer sub-cluster sizes by donor", cdf, cd_c, [SUBC],
               f"{FF}/_S13S14S15_supp_panels.py --panel S15C")
    # D: human computed; mouse from the per-cell PN_L6_Htr2c sub-cluster table
    HG = ["TSHZ2", "HTR2C", "RORB", "SYT6", "FEZF2"]
    MG = {"TSHZ2": "Tshz2", "HTR2C": None, "RORB": "Rorb", "SYT6": "Syt6", "FEZF2": "Fezf2"}
    ms = pd.read_csv(MOUSE_SUB)
    mf = pd.read_csv(MOUSE_SUB_FRAC).set_index("subcluster")
    mou_hc = {3: [98, np.nan, 5, 0, 6], 2: [84, np.nan, 1, 0, 0], 1: [79, np.nan, 8, 0, 1], 0: [3, np.nan, 67, 0, 3]}
    rows = []
    for c in CL:
        cs = [r for r in sub if r["seurat_clusters"] == c]
        for g in HG:
            v = np.array([float(r[f"g_{g}"] or 0) for r in cs])
            rows.append({"species": "human", "sub-cluster": f"human {c} {NAME[c]}", "gene": g, "nuclei in sub-cluster": len(cs),
                         "nuclei expressing": int((v > 0).sum()), "nuclei expressing (%)": 100 * (v > 0).mean()})
    for sc_ in [3, 2, 1, 0]:
        cs = ms[ms.subcluster == sc_]
        for j, g in enumerate(HG):
            mg = MG[g]
            if mg is None:
                rows.append({"species": "mouse", "sub-cluster": f"mouse sc{sc_}", "gene": "Htr2c", "nuclei in sub-cluster": len(cs),
                             "nuclei expressing": None, "nuclei expressing (%)": None})
                continue
            k = int((cs[f"g_{mg}"] > 0).sum())
            pct = 100 * k / len(cs)
            assert abs(pct - 100 * mf.loc[sc_, f"g_{mg}"]) < 1e-9, (sc_, mg)
            hc = mou_hc[sc_][j]
            ok = abs(pct - hc) <= 0.5 + 1e-9
            HARD.append(dict(figure="Figure S7", panel="D", literal=hc, computed=pct, what=f"mouse sc{sc_} {mg} % positive (literal matrix in the panel script)",
                             script=f"{FF}/_S13S14S15_supp_panels.py", ok=ok))
            assert ok, (sc_, mg, pct, hc)
            rows.append({"species": "mouse", "sub-cluster": f"mouse sc{sc_}", "gene": mg, "nuclei in sub-cluster": len(cs),
                         "nuclei expressing": k, "nuclei expressing (%)": pct})
    ddf = pd.DataFrame(rows)
    ddf["nuclei expressing"] = ddf["nuclei expressing"].astype("Int64")
    cd_d = {"species": "human (FCtx1 and FCtx2 Ex_Neuron_L56 sub-clusters) or mouse (PN_L6_Htr2c sub-clusters)",
            "sub-cluster": "heat-map row", "gene": "heat-map column (mouse orthologue named for mouse rows)",
            "nuclei in sub-cluster": "nuclei of the sub-cluster", "nuclei expressing": "nuclei with at least one UMI (blank: mouse Htr2c, not drawn)",
            "nuclei expressing (%)": "cell value and color; blank for the mouse Htr2c column, which is drawn as a dash"}
    bD = Block("D", "Supplementary Fig. 7d. Marker correspondence between the human deep-layer sub-clusters and the mouse PN_L6_Htr2c sub-clusters",
               ddf, cd_d, [SUBC, MOUSE_SUB, MOUSE_SUB_FRAC], f"{FF}/_S13S14S15_supp_panels.py --panel S15A",
               notes="The panel script writes the mouse rows as a literal matrix (rounded percentages). They are recomputed here from the per-nucleus "
                     "PN_L6_Htr2c sub-cluster table (3,482 nuclei) and agree with the literals after rounding and with subcluster_marker_fractions.csv exactly.",
               fmts={"nuclei expressing (%)": "0.0"})
    bD.hard_coded = [h for h in HARD if h["figure"] == "Figure S7" and h["panel"] == "D"]
    # legend checks
    ai = adf.set_index(["sub-cluster", "gene"])
    chk(7, "A", "Sub-cluster 0 is TSHZ2 in 99% of nuclei", "99", ai.loc[(0, "TSHZ2"), "nuclei expressing (%)"], "sc0 TSHZ2")
    chk(7, "A", "with SYT6 in 17% and RORB in 6%", "17", ai.loc[(0, "SYT6"), "nuclei expressing (%)"], "sc0 SYT6")
    chk(7, "A", "with SYT6 in 17% and RORB in 6%", "6", ai.loc[(0, "RORB"), "nuclei expressing (%)"], "sc0 RORB")
    chk(7, "A", "sub-cluster 2 carries RORB in 55%", "55", ai.loc[(2, "RORB"), "nuclei expressing (%)"], "sc2 RORB")
    chk(7, "A", "sub-cluster 1 carries SYT6 in 55%", "55", ai.loc[(1, "SYT6"), "nuclei expressing (%)"], "sc1 SYT6")
    chk(7, "A", "sub-cluster 4 carries FEZF2 in 65% (sub-cluster 0, 70%)", "65", ai.loc[(4, "FEZF2"), "nuclei expressing (%)"], "sc4 FEZF2")
    chk(7, "A", "sub-cluster 4 carries FEZF2 in 65% (sub-cluster 0, 70%)", "70", ai.loc[(0, "FEZF2"), "nuclei expressing (%)"], "sc0 FEZF2")
    chk(7, "A", "and no SYT6", "0", ai.loc[(4, "SYT6"), "nuclei expressing (%)"], "sc4 SYT6")
    chk(7, "A", "HTR2C is positive in 97% of sub-cluster 0", "97", ai.loc[(0, "HTR2C"), "nuclei expressing (%)"], "sc0 HTR2C")
    bi = bdf.set_index("dataset")
    for ds, k_sh, n_sh, kb_sh, nb_sh, o_sh, p_sh, snip in [
            ("FCtx1 Nanopore", "27", "104", "7", "80", "3.66", "0.0036", "27 of 104 against 7 of 80 on FCtx1 Nanopore (26.0% against 8.8%, odds ratio 3.66, p=0.0036)"),
            ("FCtx1 PacBio", "22", "104", "4", "80", "5.10", "0.0023", "22 of 104 against 4 of 80 on FCtx1 PacBio (odds ratio 5.10, p=0.0023)"),
            ("FCtx2 Nanopore", "6", "36", "1", "35", "6.80", "0.11", "6 of 36 against 1 of 35 on FCtx2 Nanopore (16.7% against 2.9%, odds ratio 6.80, 95% confidence interval 0.77 to 59.75, p=0.11)")]:
        r = bi.loc[ds]
        chk(7, "B", snip, k_sh, r["NP-like and IT-like DP140+"], f"{ds} k")
        chk(7, "B", snip, n_sh, r["NP-like and IT-like nuclei (sub-clusters 0, 2)"], f"{ds} n")
        chk(7, "B", snip, kb_sh, r["remainder DP140+"], f"{ds} k rest")
        chk(7, "B", snip, nb_sh, r["remainder nuclei (sub-clusters 1, 3, 4)"], f"{ds} n rest")
        chk(7, "B", snip, o_sh, r["odds ratio"], f"{ds} OR")
        chk(7, "B", snip, p_sh, r["p"], f"{ds} p")
    r = bi.loc["FCtx1 Nanopore"]
    chk(7, "B", "(26.0% against 8.8%", "26.0", r["NP-like and IT-like DP140+ (%)"], "FCtx1 Nanopore %")
    chk(7, "B", "(26.0% against 8.8%", "8.8", r["remainder DP140+ (%)"], "FCtx1 Nanopore % rest")
    r = bi.loc["FCtx2 Nanopore"]
    chk(7, "B", "(16.7% against 2.9%", "16.7", r["NP-like and IT-like DP140+ (%)"], "FCtx2 Nanopore %")
    chk(7, "B", "(16.7% against 2.9%", "2.9", r["remainder DP140+ (%)"], "FCtx2 Nanopore % rest")
    chk(7, "B", "95% confidence interval 0.77 to 59.75", "0.77", r["95% CI lower (Woolf)"], "Woolf lo")
    chk(7, "B", "95% confidence interval 0.77 to 59.75", "59.75", r["95% CI upper (Woolf)"], "Woolf hi")
    r = bi.loc["FCtx2 PacBio"]
    chk(7, "B", "FCtx2 PacBio has one positive nucleus in the two sub-clusters and none in the remainder", "1", r["NP-like and IT-like DP140+"], "FCtx2 PB k")
    chk(7, "B", "FCtx2 PacBio has one positive nucleus in the two sub-clusters and none in the remainder", "0", r["remainder DP140+"], "FCtx2 PB k rest")
    chk(7, "B", "(FCtx1, 104 against 80 nuclei; FCtx2, 36 against 35)", "36", r["NP-like and IT-like nuclei (sub-clusters 0, 2)"], "FCtx2 n")
    chk(7, "B", "(FCtx1, 104 against 80 nuclei; FCtx2, 36 against 35)", "35", r["remainder nuclei (sub-clusters 1, 3, 4)"], "FCtx2 n rest")
    chk(7, "B", "Breslow–Day p=0.60", "0.60", mh["Breslow–Day p"], "Breslow–Day p")
    chk(7, "B", "(Cochran's Q p=0.60", "0.60", mh["Cochran's Q p"], "Cochran's Q p")
    chk(7, "B", "Mantel–Haenszel odds ratio is 4.05", "4.05", mh["odds ratio"], "MH OR")
    chk(7, "B", "(95% confidence interval 1.78 to 9.21", "1.78", mh["95% CI lower (Woolf)"], "MH lo")
    chk(7, "B", "(95% confidence interval 1.78 to 9.21", "9.21", mh["95% CI upper (Woolf)"], "MH hi")
    chk(7, "B", "continuity-corrected chi-square p=8.1×10⁻⁴", "8.1×10⁻⁴", mh["p"], "MH p")
    ci_ = cdf.set_index("sub-cluster")
    chk(7, "C", "FCtx1 supplies 184 of the 255 deep-layer nuclei", "184", ci_["FCtx1 nuclei"].sum(), "FCtx1 deep-layer nuclei")
    chk(7, "C", "FCtx1 supplies 184 of the 255 deep-layer nuclei", "255", ci_["nuclei, both donors"].sum(), "all deep-layer nuclei")
    chk(7, "C", "FCtx2 supplies 71", "71", ci_["FCtx2 nuclei"].sum(), "FCtx2 deep-layer nuclei")
    n7 = sum(1 for r in sub if r["sample"] == "FCtx2" and r["bc"] in DP[("FCtx2", "ONT")])
    chk(7, "C", "of which 7 are DP140+ on Nanopore", "7", n7, "FCtx2 deep-layer DP140+ Nanopore (from the sub-cluster table; not drawn)")
    for tch, lst, snip in [("ONT", ("22", "93", "6", "56", "11", "47", "1", "42", "1", "17"),
                            "22 of 93 (23.7%), 6 of 56 (10.7%), 11 of 47 (23.4%), 1 of 42 (2.4%), and 1 of 17 (5.9%) on Nanopore"),
                           ("PacBio", ("15", "93", "3", "56", "8", "47", "1", "42", "0", "17"), "15 of 93, 3 of 56, 8 of 47, 1 of 42, and 0 of 17 on PacBio")]:
        for i, c in enumerate(CL):
            cs = [r for r in sub if r["seurat_clusters"] == c]
            k = sum(1 for r in cs if r["bc"] in DP[(r["sample"], tch)])
            chk(7, "C", snip, lst[2 * i], k, f"sub-cluster {c} DP140+ {tch} (not drawn in c; drawn in Figure 1)")
            chk(7, "C", snip, lst[2 * i + 1], len(cs), f"sub-cluster {c} nuclei")
    di = ddf.set_index(["sub-cluster", "gene"])
    chk(7, "D", "Human sub-cluster 0 (TSHZ2 99%, RORB 6%)", "99", di.loc[("human 0 NP-like", "TSHZ2"), "nuclei expressing (%)"], "human sc0 TSHZ2")
    chk(7, "D", "Human sub-cluster 0 (TSHZ2 99%, RORB 6%)", "6", di.loc[("human 0 NP-like", "RORB"), "nuclei expressing (%)"], "human sc0 RORB")
    for sc_, sh in [("mouse sc3", "98"), ("mouse sc2", "84"), ("mouse sc1", "79")]:
        chk(7, "D", "(Tshz2 98%, 84% and 79%)", sh, di.loc[(sc_, "Tshz2"), "nuclei expressing (%)"], f"{sc_} Tshz2")
    chk(7, "D", "human sub-cluster 2 (RORB 55%)", "55", di.loc[("human 2 IT-like", "RORB"), "nuclei expressing (%)"], "human sc2 RORB")
    chk(7, "D", "mouse sc0 (Rorb 67%)", "67", di.loc[("mouse sc0", "Rorb"), "nuclei expressing (%)"], "mouse sc0 Rorb")
    register("SuppFig7", 7, spec, [bA, bB, bC, bD])


# ================================================================================================
# Supplementary Figure 8 (composite_nc_trial letters: A total DMD, B exon profile, C PB modules)
# ================================================================================================
def fig_s8():
    spec = f"{COMP_NC}/FigureS8.yaml"
    CORTEX = {"DFC", "VFC", "MFC", "OFC", "M1C", "S1C", "A1C", "V1C", "IPC", "ITC", "STC"}

    def age_to_pcw(age):
        n_, unit = age.split(); n_ = float(n_)
        return n_ if unit == "pcw" else (40 + n_ * 4.345 if unit == "mos" else (40 + n_ * 52.14 if unit == "yrs" else np.nan))
    cols = list(csv.DictReader(open(f"{BS}/columns_metadata.csv")))
    for i, c in enumerate(cols):
        c["idx"] = i; c["pcw"] = age_to_pcw(c["age"]); c["ctx"] = c["structure_acronym"] in CORTEX
    ctx_idx = [c["idx"] for c in cols if c["ctx"]]
    ctx_pcw = np.array([cols[i]["pcw"] for i in ctx_idx])
    sym2row = {}
    for r in csv.DictReader(open(f"{BS}/rows_metadata.csv")):
        sym2row.setdefault(r["gene_symbol"].upper(), int(r["row_num"]))
    down_all = [l.strip().upper() for l in open(f"{GS}/PB_Down31.txt") if l.strip()]
    up_all = [l.strip().upper() for l in open(f"{GS}/PB_Up19.txt") if l.strip()]
    down = [g for g in down_all if g in sym2row]; up = [g for g in up_all if g in sym2row]
    need = {sym2row["DMD"]} | {sym2row[g] for g in down} | {sym2row[g] for g in up}
    row2vals = {}
    with open(f"{BS}/expression_matrix.csv") as fh:
        for line in fh:
            parts = line.split(",", 1)
            rn = int(parts[0])
            if rn in need:
                row2vals[rn] = np.array(line.split(",")[1:], dtype=float)
    dmd = row2vals[sym2row["DMD"]]

    def zrows(mat):
        mu = mat.mean(1, keepdims=True); sd = mat.std(1, keepdims=True); sd[sd == 0] = 1
        return (mat - mu) / sd
    down_z = np.nanmean(zrows(np.vstack([row2vals[sym2row[g]] for g in down])), 0)
    up_z = np.nanmean(zrows(np.vstack([row2vals[sym2row[g]] for g in up])), 0)
    dmd_c = np.log2(dmd[ctx_idx] + 1); downz_c = down_z[ctx_idx]; upz_c = up_z[ctx_idx]
    # check against the per-sample record written by the panel script
    ps = pd.read_csv(BS_PERSAMPLE)
    assert len(ps) == len(ctx_idx)
    assert np.allclose(ps.DMD_log2RPKM1.values, np.round(dmd_c, 4), atol=6e-5)
    assert np.allclose(ps.Down_module_z.values, np.round(downz_c, 4), atol=6e-5)
    assert np.allclose(ps.Up_module_z.values, np.round(upz_c, 4), atol=6e-5)
    PERIODS = [("early fetal 8-12 pcw", 0, 12.5), ("mid fetal 13-18 pcw", 12.5, 18.5), ("late fetal 19-37 pcw", 18.5, 40),
               ("infancy 0-1 yr", 40, 93), ("childhood 2-11 yr", 93, 650), ("adolescence 13-19 yr", 650, 1050), ("adult 21-40 yr", 1050, 3000)]

    def period_of(p):
        for lab, lo, hi in PERIODS:
            if lo <= p < hi:
                return lab
        return None
    lx = np.log10(ctx_pcw)
    donors = [cols[i]["donor_id"] for i in ctx_idx]

    def lowess_fit(y, frac):
        fit = lowess(y, lx, frac=frac, return_sorted=False)
        srt = lowess(y, lx, frac=frac, return_sorted=True)
        o = np.lexsort((fit, lx))
        assert np.allclose(np.c_[lx[o], fit[o]], srt[np.lexsort((srt[:, 1], srt[:, 0]))])
        return fit

    def base_rows():
        return pd.DataFrame({"row type": "sample", "donor": [cols[i]["donor_id"] for i in ctx_idx],
                             "age": [cols[i]["age"] for i in ctx_idx], "structure": [cols[i]["structure_acronym"] for i in ctx_idx],
                             "age (post-conceptional weeks)": ctx_pcw, "log10 age (pcw), x axis": lx,
                             "developmental period": [period_of(p) for p in ctx_pcw]})

    def period_rows(ys):
        out = []
        for lab, lo, hi in PERIODS:
            m = (ctx_pcw >= lo) & (ctx_pcw < hi)
            r = {"row type": "period mean", "developmental period": lab, "samples in period": int(m.sum()),
                 "donors in period": len({d for d, k in zip(donors, m) if k}),
                 "period x position, log10 of median pcw": np.log10(np.median(ctx_pcw[m]))}
            for name, y in ys:
                yy = y[m]
                r[f"{name}, period mean"] = yy.mean()
                r[f"{name}, 95% CI half-width"] = 1.96 * yy.std(ddof=1) / np.sqrt(len(yy)) if len(yy) > 1 else 0
            out.append(r)
        return pd.DataFrame(out)
    cd_common = {"row type": "sample (one per cortical BrainSpan sample; gray points) or period mean (error bar)",
                 "donor": "BrainSpan donor id", "age": "age as given by BrainSpan", "structure": "neocortical structure acronym",
                 "age (post-conceptional weeks)": "age in pcw (postnatal: 40 + months x 4.345, or 40 + years x 52.14)",
                 "log10 age (pcw), x axis": "x coordinate (log10 pcw)", "developmental period": "period bin",
                 "samples in period": "samples in the period (period rows)", "donors in period": "distinct donors among them (period rows)",
                 "period x position, log10 of median pcw": "x of the period error bar (log10 of the median pcw of its samples)"}
    # A
    a = base_rows()
    a["DMD log2(RPKM+1)"] = dmd_c
    a["LOWESS fit (fraction 0.4)"] = lowess_fit(dmd_c, 0.4)
    a = pd.concat([a, period_rows([("DMD log2(RPKM+1)", dmd_c)])], ignore_index=True)
    a["samples in period"] = a["samples in period"].astype("Int64"); a["donors in period"] = a["donors in period"].astype("Int64")
    cd_a = dict(cd_common)
    cd_a.update({"DMD log2(RPKM+1)": "gene-level DMD, log2(RPKM + 1) (sample rows; gray point)",
                 "LOWESS fit (fraction 0.4)": "LOWESS trend evaluated at the sample (red line)",
                 "DMD log2(RPKM+1), period mean": "mean over the period's samples (period rows; point)",
                 "DMD log2(RPKM+1), 95% CI half-width": "1.96 x SD / sqrt(n) over samples (whisker)"})
    bA = Block("A", "Supplementary Fig. 8a. Total DMD expression per neocortical BrainSpan sample, LOWESS trend and developmental-period means",
               a, cd_a, [f"{BS}/columns_metadata.csv", f"{BS}/rows_metadata.csv", f"{BS}/expression_matrix.csv", BS_PERSAMPLE],
               f"{FF}/_B2_brainspan_PB.py --panel A",
               notes="Gene-level BrainSpan RNA-seq (Gencode v10). The 8-24 pcw band is shading, not data. Values agree with the panel script's per-sample record B2_BrainSpan_persample.csv (4 decimals).",
               fmts={k: "0.0000" for k in ["DMD log2(RPKM+1)", "LOWESS fit (fraction 0.4)", "DMD log2(RPKM+1), period mean",
                                            "DMD log2(RPKM+1), 95% CI half-width", "log10 age (pcw), x axis", "period x position, log10 of median pcw"]}
               | {"age (post-conceptional weeks)": "0.00"})
    # B: exon profile
    d = pickle.load(open(EXON_PKL, "rb")); dm, ec, M = d["dmd"], d["cols"], d["M"]
    order = np.argsort(-dm.start.values)
    S_, X = dm.start.values[order], M[order]
    E_ = dm.end.values[order]
    ctx = ec.ctx.values
    R140 = int(np.where(S_ == 32173487)[0][0]) + 1
    R71 = int(np.where(S_ == 31284926)[0][0]) + 1
    PER = [("early fetal 8-12 pcw", 0, 12.5), ("mid fetal 13-18 pcw", 12.5, 18.5), ("late fetal 19-37 pcw", 18.5, 40), ("adult 21-40 yr", 1050, 3000)]
    rk = np.arange(1, len(S_) + 1)
    region = np.where(rk < R140, "5' of the DP140 first exon (DP427, DP260)", np.where(rk < R71, "DP140 region (shared by DP427, DP260, DP140)", "DP71 region"))
    b = pd.DataFrame({"exon rank, 5' to 3'": rk, "exon start (chrX, hg19)": S_.astype(int), "exon end (chrX, hg19)": E_.astype(int),
                      "BrainSpan exon row": dm.row_num.values[order].astype(int), "region": region})
    means, nper = {}, {}
    for lab, lo, hi in PER:
        m = ((ec.pcw >= lo) & (ec.pcw < hi)).values & ctx
        means[lab] = X[:, m].mean(1); nper[lab] = int(m.sum())
        b[f"mean exon RPKM, {lab} (n={m.sum()})"] = means[lab]
    lr = np.log2((means["early fetal 8-12 pcw"] + 0.05) / (means["adult 21-40 yr"] + 0.05))
    b["log2 early fetal / adult (pseudocount 0.05)"] = lr
    cd_b = {"exon rank, 5' to 3'": "x position (union exons at even spacing, ordered 5' to 3' on the minus strand)",
            "exon start (chrX, hg19)": "exon start in the BrainSpan exon annotation (GRCh37/hg19)", "exon end (chrX, hg19)": "exon end (hg19)",
            "BrainSpan exon row": "row_num of the BrainSpan exon-level matrix", "region": "shaded region of the panel"}
    for lab in means:
        cd_b[f"mean exon RPKM, {lab} (n={nper[lab]})"] = f"mean exon RPKM over the {nper[lab]} cortical samples of the period (line, upper plot)"
    cd_b["log2 early fetal / adult (pseudocount 0.05)"] = "log2((early fetal mean + 0.05) / (adult mean + 0.05)) (bar, lower plot)"
    bB = Block("B", "Supplementary Fig. 8b. BrainSpan exon-level DMD along the gene: mean exon RPKM per developmental period and log2 early fetal over adult",
               b, cd_b, [EXON_PKL], f"{FF}/_S9C_dmd_exon_profile.py",
               notes="Exon-level RPKM from bulk tissue, not read coverage. The DP140 first exon is rank "
                     f"{R140} and the DP71 first exon rank {R71} (hg19 starts 32,173,487 and 31,284,926).",
               fmts={k: "0.0000" for k in b.columns if k.startswith("mean exon RPKM") or k.startswith("log2")})
    # C: PB module scores
    c = base_rows()
    c["PB Down module score (mean z)"] = downz_c
    c["PB Down LOWESS fit (fraction 0.45)"] = lowess_fit(downz_c, 0.45)
    c["PB Up module score (mean z)"] = upz_c
    c["PB Up LOWESS fit (fraction 0.45)"] = lowess_fit(upz_c, 0.45)
    c = pd.concat([c, period_rows([("PB Down module score (mean z)", downz_c), ("PB Up module score (mean z)", upz_c)])], ignore_index=True)
    c["samples in period"] = c["samples in period"].astype("Int64"); c["donors in period"] = c["donors in period"].astype("Int64")
    cd_c = dict(cd_common)
    cd_c.update({"PB Down module score (mean z)": f"mean over the {len(down)} mapped PB Down genes of the per-gene z-score (z over all 524 BrainSpan samples) (orange point)",
                 "PB Down LOWESS fit (fraction 0.45)": "LOWESS trend at the sample (orange line)",
                 "PB Up module score (mean z)": f"the same for the {len(up)} mapped PB Up genes (green point)",
                 "PB Up LOWESS fit (fraction 0.45)": "LOWESS trend (green line)",
                 "PB Down module score (mean z), period mean": "period mean (orange error bar)",
                 "PB Down module score (mean z), 95% CI half-width": "1.96 x SD / sqrt(n)",
                 "PB Up module score (mean z), period mean": "period mean (green error bar)",
                 "PB Up module score (mean z), 95% CI half-width": "1.96 x SD / sqrt(n)"})
    un_d = [g for g in down_all if g not in sym2row]; un_u = [g for g in up_all if g not in sym2row]
    bC = Block("C", "Supplementary Fig. 8c. Mouse PN_L6_Htr2c pseudo-bulk gene sets in BrainSpan neocortex: module score per sample, LOWESS trend and period means",
               c, cd_c, [f"{BS}/columns_metadata.csv", f"{BS}/rows_metadata.csv", f"{BS}/expression_matrix.csv", f"{GS}/PB_Down31.txt", f"{GS}/PB_Up19.txt", BS_PERSAMPLE],
               f"{FF}/_B2_brainspan_PB.py --panel B",
               notes=f"Genes without a BrainSpan symbol match: PB Down {', '.join(un_d)}; PB Up {', '.join(un_u)}.",
               fmts={k: "0.0000" for k in c.columns if ("mean z" in k or "LOWESS" in k or "log10" in k)} | {"age (post-conceptional weeks)": "0.00"})
    # legend checks
    chk(8, "A", "(352 samples)", "352", len(ctx_idx), "cortical samples")
    for lab, sh in [("early fetal 8-12 pcw", "40"), ("mid fetal 13-18 pcw", "67"), ("late fetal 19-37 pcw", "45"), ("adult 21-40 yr", "63")]:
        snip = {"early fetal 8-12 pcw": "early fetal 8–12 pcw, n=40", "mid fetal 13-18 pcw": "mid fetal 13–18, n=67",
                "late fetal 19-37 pcw": "late fetal 19–37, n=45", "adult 21-40 yr": "adult 21–40 yr, n=63"}[lab]
        chk(8, "B", snip, sh, nper[lab], f"{lab} samples")
    chk(8, "B", "mean exon RPKM of the 94 DMD union exons", "94", len(S_), "union exons")
    a5, b140 = lr[:R140 - 1], lr[R140 - 1:R71 - 1]
    chk(8, "B", "52 of the 53 exons 5′ of the DP140 first exon are lower", "52", int((a5 < 0).sum()), "5' exons lower in fetal")
    chk(8, "B", "52 of the 53 exons 5′ of the DP140 first exon are lower", "53", len(a5), "5' exons")
    chk(8, "B", "(median −3.98)", "−3.98", float(np.median(a5)), "median log2 ratio, 5' side")
    chk(8, "B", "20 of the 22 exons of the DP140 region are higher", "20", int((b140 > 0).sum()), "DP140-region exons higher")
    chk(8, "B", "20 of the 22 exons of the DP140 region are higher", "22", len(b140), "DP140-region exons")
    chk(8, "B", "(median +1.67)", "1.67", float(np.median(b140)), "median log2 ratio, DP140 region")
    chk(8, "C", "across the 352 samples of (A)", "352", len(ctx_idx), "samples")
    chk(8, "C", "the 30 of 31 PB Down genes", "30", len(down), "mapped PB Down")
    chk(8, "C", "the 30 of 31 PB Down genes", "31", len(down_all), "PB Down genes")
    chk(8, "C", "15 of 19 PB Up genes", "15", len(up), "mapped PB Up")
    chk(8, "C", "15 of 19 PB Up genes", "19", len(up_all), "PB Up genes")
    pr = c[c["row type"] == "period mean"]
    chk(8, "C", "(4–8 donors per period)", "4", int(pr["donors in period"].min()), "min donors per period")
    chk(8, "C", "(4–8 donors per period)", "8", int(pr["donors in period"].max()), "max donors per period")
    assert un_d == ["LARGE1"] and sorted(un_u) == ["BRINP3", "CEP85L", "CNTNAP5B", "NECTIN3"], (un_d, un_u)
    register("SuppFig8", 8, spec, [bA, bB, bC])


# ================================================================================================
# Supplementary Figure 9
# ================================================================================================
def fig_s9():
    spec = f"{COMP}/FigureS9.yaml"
    d = pd.read_csv(UMAP_M)
    a = pd.DataFrame({"nucleus barcode": d["cell"], "animal": d["Sample"], "genotype": d["Condition"], "UMAP 1": d["UMAP_1"], "UMAP 2": d["UMAP_2"]})
    cd_a = {"nucleus barcode": "sci-RNA-seq3 nucleus identifier", "animal": "animal (color of panel a)", "genotype": "WT, mdx23 or mdx52",
            "UMAP 1": "first coordinate of the Harmony-integrated UMAP", "UMAP 2": "second coordinate"}
    bA = Block("A", "Supplementary Fig. 9a. One row per mPFC nucleus: integrated embedding coordinates and animal", a, cd_a, [UMAP_M],
               f"{FF}/_S2_mouse_umaps.py", notes="The panel draws the nuclei in a shuffled order (random_state 0); rows here are in file order.",
               fmts={"UMAP 1": "0.0000", "UMAP 2": "0.0000"})
    cats = sorted(d["celltype"].unique(), key=str.lower)
    key = {t: i + 1 for i, t in enumerate(cats)}
    b = pd.DataFrame({"nucleus barcode": d["cell"], "UMAP 1": d["UMAP_1"], "UMAP 2": d["UMAP_2"], "cell type": d["celltype"],
                      "key number": d["celltype"].map(key).astype(int), "cluster": d["cluster"].astype(str)})
    cd_b = {"nucleus barcode": "sci-RNA-seq3 nucleus identifier", "UMAP 1": "first UMAP coordinate", "UMAP 2": "second UMAP coordinate",
            "cell type": "cell-type annotation (color of panel b)",
            "key number": "numeral of the cell type in the key and at the median position of the type (alphabetical, case-insensitive)",
            "cluster": "Seurat cluster id of the nucleus"}
    bB = Block("B", "Supplementary Fig. 9b. One row per mPFC nucleus: integrated embedding coordinates and cell type", b, cd_b, [UMAP_M],
               f"{FF}/_S2_mouse_umaps.py", fmts={"UMAP 1": "0.0000", "UMAP 2": "0.0000"})
    chk(9, "", "The 83,364 mPFC nuclei", "83,364", len(d), "nuclei")
    per = d.Sample.value_counts()
    chk(9, "A", "4,830 to 9,258 nuclei per animal", "4,830", per.min(), "min per animal")
    chk(9, "A", "4,830 to 9,258 nuclei per animal", "9,258", per.max(), "max per animal")
    chk(9, "", "of the twelve animals", "12", d.Sample.nunique(), "animals")
    ct = d.celltype.value_counts()
    for m in re.finditer(r"([A-Za-z0-9_]+) ([\d,]+)", LEGTXT[9].split("median position of each type:")[1].split(". Related")[0]):
        name, sh = m.group(1), m.group(2)
        if name in ct.index:
            chk(9, "B", f"{name} {sh}", sh, int(ct[name]), f"{name} nuclei")
    register("SuppFig9", 9, spec, [bA, bB])


# ================================================================================================
def main():
    for f in (fig_s1, fig_s2, fig_s3, fig_s4, fig_s5, fig_s6, fig_s7, fig_s8, fig_s9):
        f()
    # manifest
    for fn, ent in FIGS.items():
        for p in ent["panels"]:
            p["hard_coded"] = [{k: (float(v) if isinstance(v, (np.floating, float)) else (int(v) if isinstance(v, (np.integer,)) else v))
                                for k, v in h.items()} for h in p["hard_coded"]]
    man = {"generated_by": os.path.abspath(__file__), "date": "2026-09-29",
           "figures": [FIGS[k] for k in sorted(FIGS, key=lambda s: int(s.replace("SuppFig", "")))],
           "from_manuscript_text": [],
           "hard_coded_literal_checks": [{k: (float(v) if isinstance(v, (np.floating, float, np.integer)) and not isinstance(v, bool) else (bool(v) if isinstance(v, (bool, np.bool_)) else v))
                                          for k, v in h.items()} for h in HARD],
           "legend_checks": {"n_checked": len(CHECKS), "n_agree": sum(c["ok"] for c in CHECKS),
                             "disagreements": [{k: (float(v) if isinstance(v, (np.floating, np.integer)) else (bool(v) if isinstance(v, np.bool_) else v))
                                                for k, v in c.items()} for c in CHECKS if not c["ok"]]}}
    json.dump(man, open(MANIFEST, "w"), indent=1, ensure_ascii=False, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    write_report()
    print(f"legend checks: {len(CHECKS)} compared, {sum(c['ok'] for c in CHECKS)} agree")
    for c in CHECKS:
        if not c["ok"]:
            print(f"  {c['status'].upper()}", c["figure"], c["panel"], c["shown"], c["computed"], c["what"])
    for h in HARD:
        if not h["ok"]:
            print("  PANEL LITERAL", h["figure"], h["panel"], h["literal"], h["computed"], h["what"])


# judgments for disagreements, keyed by (figure, panel, what); filled after inspecting the first run
JUDGE = {}
JUDGE_HARD = {}


def _fmt(v):
    if isinstance(v, (float, np.floating)):
        return f"{v:.4g}" if (abs(v) < 1e-3 and v != 0) else f"{v:.4f}".rstrip("0").rstrip(".")
    return str(v)


def write_report():
    L = ["# Source Data for Supplementary Figures S1-S9: report D2b (2026-09-29)", ""]
    L += ["## (a) Blocks per figure and panel", "",
          "| Figure | Panel | Rows | Columns | Script | Sources |", "|---|---|---|---|---|---|"]
    for fn in sorted(FIGS, key=lambda s: int(s.replace("SuppFig", ""))):
        for p in FIGS[fn]["panels"]:
            src = "<br>".join(s.replace(ROOT + "/", "") for s in p["sources"])
            L.append(f"| {FIGS[fn]['figure']} | {p['label'] or '(single panel)'} | {p['n_rows']:,} | {p['n_columns']:,} | "
                     f"{os.path.basename(p['script'].split()[0])}{' ' + ' '.join(p['script'].split()[1:]) if len(p['script'].split()) > 1 else ''} | {src} |")
    L += ["", "## (b) Panels not built, and parts of panels not tabulated", "",
          "| Figure | Panel | Status | Reason |", "|---|---|---|---|"]
    L.append("| all | all | built | Every panel of the S1-S9 composite specs has a block; no schematic-only panel. |")
    for fn in sorted(FIGS, key=lambda s: int(s.replace("SuppFig", ""))):
        for p in FIGS[fn]["panels"]:
            if p.get("not_tabulated"):
                L.append(f"| {FIGS[fn]['figure']} | {p['label'] or '(single panel)'} | block built; annotation layer not tabulated | {p['not_tabulated']} |")
    L += ["", "## (c) Legend values against the blocks", "",
          "| Figure | Compared | Agree | Differ only by set or statistic | Disagree |", "|---|---|---|---|---|"]
    byf = collections.OrderedDict()
    for c in CHECKS:
        byf.setdefault(c["figure"], collections.Counter())
        byf[c["figure"]][c["status"]] += 1
    for f, k in byf.items():
        L.append(f"| {f} | {sum(k.values())} | {k['agree']} | {k['explained']} | {k['disagree']} |")
    tot = collections.Counter(c["status"] for c in CHECKS)
    L.append(f"| all | {len(CHECKS)} | {tot['agree']} | {tot['explained']} | {tot['disagree']} |")
    L += ["", "| Figure | Panel | Legend text | Legend value | Value in the block | Judgment |", "|---|---|---|---|---|---|"]
    bad = [c for c in CHECKS if c["status"] == "disagree"]
    if not bad:
        L.append("| - | - | - | - | - | none |")
    for c in bad:
        L.append(f"| {c['figure']} | {c['panel']} | {c['legend']} | {c['shown']} | {_fmt(c['computed'])} ({c['what']}) | "
                 f"{JUDGE.get((c['figure'], c['panel'], c['what']), 'to be judged')} |")
    L += ["", "Values that differ only by the set counted or the statistic (both correct; recorded in the block notes):", "",
          "| Figure | Panel | Legend or panel text | Shown | Value in the block | Reason |", "|---|---|---|---|---|---|"]
    for c in CHECKS:
        if c["status"] == "explained":
            L.append(f"| {c['figure']} | {c['panel'] or '(single panel)'} | {c['legend']} | {c['shown']} | {_fmt(c['computed'])} | {c['explanation']} |")
    L.append("| Figure S7 | B | panel annotation 'OR 4.06, p=8.2×10⁻⁴ (donor-adjusted, Nanopore)' against legend 'Mantel–Haenszel odds ratio is 4.05 ... p=8.1×10⁻⁴' | 4.06; 8.2×10⁻⁴ | "
             "4.058 and 8.19e-4 (logistic-regression row); 4.053 and 8.12e-4 (Mantel–Haenszel row) | The panel prints the logistic regression with donor as covariate, "
             "the legend the donor-stratified Mantel–Haenszel estimate; both rows are in the block. The legend does not say which statistic the panel prints. |")
    L.append("| Figure S5 | D | panel and legend 'Cochran–Mantel–Haenszel p=0.072' | 0.072 | 0.0720 (no continuity correction); 0.104 (continuity-corrected) | "
             "The value is the Mantel–Haenszel test without continuity correction, whereas the Mantel–Haenszel p of Figure S7B is continuity-corrected; both are in the block. |")
    L += ["", "Values written into the panel artwork as literals in the panel scripts, compared with the primary outputs:", "",
          "| Figure | Panel | Literal | Primary value | What | Agrees | Judgment |", "|---|---|---|---|---|---|---|"]
    for h in HARD:
        L.append(f"| {h['figure']} | {h['panel']} | {h['literal']} | {_fmt(h['computed'])} | {h['what']} | {'yes' if h['ok'] else 'no'} | "
                 f"{JUDGE_HARD.get((h['figure'], h['panel'], h['what']), '')} |")
    open(REPORT, "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
