"""Inputs of the three-GWAS polygenic analyses for the v4 supplementary builders (author decisions F2 and A-a, 2026-10-06).

The scDRS cell-type scoring and the MAGMA test of the 136 genes cover ASD (Grove et al. 2019), schizophrenia (PGC3, Trubetskoy
et al. 2022, European-ancestry file) and bipolar disorder (PGC3, Mullins et al. 2021), all with the extended MHC region
(chr6:25-34 Mb, NCBI37; 266 genes) excluded. Paths come from Analysis/2026-10-05_scdrs_scz_bd/f2_sources.json.

F2_SCZ_DRY=1 in the environment takes schizophrenia from the block dry_run_SCZ_primary of f2_sources.json (the multi-ancestry
primary file, first run). That mode exists only to test the layout before the European run has finished; every output built
in it is marked (titles, notes and manifest fields carry DRY_TAG). The dry-run block has no class-test or compute-summary
entries, so those two are taken from the same run's results_noMHC/ files.

Used by sd4_f2.py (Supplementary Data keys 7, 11 and 12) and build_source_data_v4.py (Supplementary Fig. 15).
"""
# --- stage-3 B1 copy (2026-10-22) of Manuscript/Reviews/nc_rebuild_2026-09-28/v4/f2_inputs.py: mouse-dependent inputs from the mirror of $DR_VARIANT (rerun/dr_paths.tsv,
# rerun/lib/drpaths.py guard), counts from the mirror, outputs to candidate/supplementary_data_v4/ (drsupp.py); edits in SUPP_EDITS.tsv ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.dirname(_o.path.abspath(__file__)))
import drsupp; DR, DS = drsupp.setup()
# --- end of preamble ---
import os, re, json

AN = (os.environ["DMD_ROOT"] + "/Analysis/2026-10-05_scdrs_scz_bd")
A = os.path.dirname(AN)
SRC_JSON = f"{AN}/f2_sources.json"
DRY = os.environ.get("F2_SCZ_DRY", "") == "1"
DRY_TAG = "DRY RUN (schizophrenia from the multi-ancestry PGC3 primary file; not for submission)"
TRAITS = ("ASD", "SCZ", "BD")
LONG = {"ASD": "Autism spectrum disorder", "SCZ": "Schizophrenia", "BD": "Bipolar disorder"}
SHEET = {"ASD": "ASD", "SCZ": "Schizophrenia", "BD": "Bipolar disorder"}
REF = {"ASD": "Grove et al. 2019", "SCZ": "Trubetskoy et al. 2022, European ancestry", "BD": "Mullins et al. 2021"}
N_MHC = 266

# Gene analyses before the MHC exclusion (MAGMA *.genes.out), by the trait label of the run
GENES_OUT = {"ASD": f"{A}/2026-09-15_scdrs_precision/results/asd_gene.genes.out",
             "SCZ": f"{AN}/results/SCZ_gene.genes.out", "BD": f"{AN}/results/BD_gene.genes.out",
             "SCZEUR": f"{AN}/results_scz_eur/SCZEUR_gene.genes.out"}
# ASD with the MHC region included (the earlier run, 2026-09-24): sensitivity only
ASD_MHC = dict(group=f"{A}/2026-09-24_scdrs_magma_mgi/results/group_g500_c10000_mgi.tsv",
               compute_summary=f"{A}/2026-09-24_scdrs_magma_mgi/results/scdrs_compute_summary_g500_c10000.txt",
               magma_set=f"{A}/2026-09-24_scdrs_magma_mgi/results/asd_136set_mgi.gsa.out",
               mapping=f"{A}/2026-09-24_scdrs_magma_mgi/results/mapping_summary.json",
               class_test=f"{A}/2026-09-24_scdrs_magma_mgi/results/class_level_test_g500_c10000.txt")
DEPTH_TSV = f"{AN}/results_noMHC/depth_by_trait.tsv"
CTRL_SUMMARY = f"{AN}/ctrl_noMHC/control_build_summary.json"
MHC_LIST = f"{AN}/results_noMHC/mhc_entrez_266.txt"


def load():
    """{trait: dict(paths and labels)}; paths are absolute. 'label' is the trait name used inside the run's files."""
    S = json.load(open(SRC_JSON, encoding="utf8"))
    T = {k: dict(v) for k, v in S["traits"].items()}
    if DRY:
        T["SCZ"].update({k: v for k, v in S["dry_run_SCZ_primary"].items() if k != "note"})
        T["SCZ"]["class_test"] = "results_noMHC/class_level_test_SCZ_noMHC.txt"
        T["SCZ"]["compute_summary"] = "results_noMHC/scdrs_compute_summary_g500_c10000.txt"
        T["SCZ"]["gwas"] = "Trubetskoy 2022, primary multi-ancestry file (" + DRY_TAG + ")"
    out = {}
    for t in TRAITS:
        d = dict(T[t])
        for k in ("group", "magma_set", "magma_dirs", "random_136", "random_113", "bg_expressed", "cond_expressed", "class_test", "compute_summary"):
            d[k] = os.path.join(AN, d[k])
        lab = re.search(r"group_g500_c10000_(\w+?)_noMHC\.tsv$", d["group"]).group(1)
        d["label"] = lab
        d["genes_out"] = GENES_OUT[lab]
        d["mapping"] = os.path.join(os.path.dirname(d["group"]), f"{lab}_mapping_summary_noMHC.json")
        d["empirical"] = os.path.join(os.path.dirname(d["random_136"]), "empirical_p.tsv")
        d["depth_trait"] = "SCZ_EUR" if lab == "SCZEUR" else t     # row key in depth_by_trait.tsv
        d["dry"] = DRY and t == "SCZ"
        out[t] = d
    return out


def missing(T):
    """Input files that do not exist (the European run before it has finished)."""
    keys = ("group", "magma_set", "magma_dirs", "random_136", "random_113", "bg_expressed", "cond_expressed", "class_test",
            "compute_summary", "genes_out", "mapping")
    return [T[t][k] for t in TRAITS for k in keys if not os.path.exists(T[t][k])]


def read_gsa(path):
    """MAGMA *.gsa.out: header values (TOTAL_GENES, MEAN_SAMPLE_SIZE, CONDITIONED_INTERNAL) and the table without EXPRESSED rows."""
    import pandas as pd
    head = {}
    rows = []
    for ln in open(path):
        if ln.startswith("#"):
            m = re.match(r"#\s*(\w+)\s*=\s*(.*)$", ln.rstrip("\n"))
            if m:
                head[m.group(1)] = m.group(2).strip()
        else:
            rows.append(ln.split())
    d = pd.DataFrame(rows[1:], columns=rows[0])
    expressed = d[d.VARIABLE == "EXPRESSED"].copy()
    d = d[d.VARIABLE != "EXPRESSED"].drop(columns=[c for c in ("MODEL",) if c in d.columns])
    for c in ("NGENES", "BETA", "BETA_STD", "SE", "P"):
        d[c] = pd.to_numeric(d[c])
    return head, d.set_index("VARIABLE"), expressed


def class_line(path, group_path):
    """The assoc_mcz line of analysis_class_level_test.py for the given group table: (mean PN, mean other, U, p as printed)."""
    name = os.path.basename(group_path)
    blk = None
    for ln in open(path):
        if ln.startswith("== "):
            blk = ln.split()[1]
        elif blk == name and ln.strip().startswith("assoc_mcz"):
            m = re.search(r"PN\(n=6\) ([+-][\d.]+)\s+others\(n=14\) ([+-][\d.]+)\s+U=(\d+)/84\s+one-sided p=(\S+)", ln)
            return float(m.group(1)), float(m.group(2)), int(m.group(3)), m.group(4)
    raise KeyError((path, name))


def scored_genes(path, label):
    """Genes of the disease gene set scored by scDRS and nuclei scored, from the compute summary or log."""
    txt = open(path, errors="replace").read()
    n_cell = int(re.search(r"n_cell=(\d+), n_gene=\d+", txt).group(1))
    n_gene = int(re.search(rf"Trait={label}, n_gene=(\d+)", txt).group(1))
    return n_gene, n_cell
