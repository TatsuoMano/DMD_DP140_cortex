"""Shared loaders for the LB1 scripts (2026-09-29). Reads only; writes nothing.

Mouse-human orthology: MGI strict 1:1, genes without an ortholog kept in the universe as non-members
(strict_keepU), from Analysis/2026-09-24_mgi_strict_orthology (orthology_map.tsv; reference sets keyed on
the HGNC ID of the ortholog through analysis_01_reference_sets.hgnc_sets, and on the human symbol through
audit/results/reference_memberships.tsv).
"""
import os, sys
sys.dont_write_bytecode = True          # do not write __pycache__ into the source folder
import pandas as pd

ROOT = (os.environ["DMD_ROOT"])
HERE = os.path.dirname(os.path.abspath(__file__))
MGI = f"{ROOT}/Analysis/2026-09-24_mgi_strict_orthology"
F3 = f"{ROOT}/Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"
PB_DIRECT = f"{ROOT}/Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"
ORTHO = f"{MGI}/results/orthology_map.tsv"
REFMEM = f"{MGI}/audit/results/reference_memberships.tsv"
sys.path.insert(0, MGI)
from analysis_01_reference_sets import hgnc_sets  # noqa: E402


def cellwise136():
    f = pd.read_csv(F3)
    f = f[f.dp140_effect != "NS"].copy()
    assert len(f) == 136 and f.gene.is_unique
    f["direction"] = f.dp140_effect.map({"DP140_loss_Down": "Down", "DP140_loss_Up": "Up"})
    assert (f.direction == "Down").sum() == 113 and (f.direction == "Up").sum() == 23
    return f.reset_index(drop=True)


def pb_direct():
    return pd.read_csv(PB_DIRECT).drop_duplicates("gene")


def pb50():
    pb = pb_direct()
    s = pb[pd.to_numeric(pb.padj, errors="coerce") < 0.05].copy()
    s["direction"] = (s.log2FoldChange > 0).map({True: "Down", False: "Up"})   # log2FC>0: lower in mdx52
    assert len(s) == 50 and (s.direction == "Down").sum() == 31
    return s.reset_index(drop=True)


def ortho():
    return pd.read_csv(ORTHO, sep="\t", dtype=str, keep_default_na=False).set_index("gene")
