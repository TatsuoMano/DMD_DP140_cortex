"""Shared loaders for the LB1 scripts (2026-09-29). Reads only; writes nothing.

Mouse-human orthology: MGI strict 1:1, genes without an ortholog kept in the universe as non-members
(strict_keepU), from Analysis/2026-09-24_mgi_strict_orthology (orthology_map.tsv; reference sets keyed on
the HGNC ID of the ortholog through analysis_01_reference_sets.hgnc_sets, and on the human symbol through
audit/results/reference_memberships.tsv).
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os, sys
sys.dont_write_bytecode = True          # do not write __pycache__ into the source folder
import pandas as pd

ROOT = (os.environ["DMD_ROOT"])
import drsets as DS   # retargeted (wave 2)
HERE = DR.out("2026-09-29_cellwise_primary/results/LB1")   # retargeted: the LB1 tables are written into the mirror (the original wrote next to the scripts)
MGI = DR.script_dir("06_gene_sets_genetics/mgi_strict_orthology")   # imports of the retargeted copies
MGI_RES = DR.mirror("2026-09-24_mgi_strict_orthology/results")   # M07 tables of the same mirror
MGI_DATA = DR.orig("2026-09-24_mgi_strict_orthology/data")   # HGNC and MGI downloads
F3 = DR.mirror("2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv")
PB_DIRECT = DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")
ORTHO = f"{MGI_RES}/orthology_map.tsv"
REFMEM = DR.mirror("2026-09-24_mgi_strict_orthology/audit/results/reference_memberships.tsv")   # M07h output of the same mirror
sys.path.insert(0, MGI)
from analysis_01_reference_sets import hgnc_sets  # noqa: E402


def cellwise136():
    f = pd.read_csv(F3)
    f = f[f.dp140_effect != "NS"].copy()
    _n = DS.signature()[1]   # retargeted: counts of the mirror (the old 136/113/23 asserted in the replay mirrors)
    assert len(f) == _n["called"] and f.gene.is_unique
    f["direction"] = f.dp140_effect.map({"DP140_loss_Down": "Down", "DP140_loss_Up": "Up"})
    assert (f.direction == "Down").sum() == _n["down"] and (f.direction == "Up").sum() == _n["up"]
    return f.reset_index(drop=True)


def pb_direct():
    return pd.read_csv(PB_DIRECT).drop_duplicates("gene")


def pb50():
    pb = pb_direct()
    s = pb[DS.pb_mask(pb)].copy()   # retargeted: the PB rule of the mirror
    s["direction"] = (s.log2FoldChange > 0).map({True: "Down", False: "Up"})   # log2FC>0: lower in mdx52
    _all, _dn, _up = DS.pb_sets(pb)
    assert len(s) == len(_all) and (s.direction == "Down").sum() == len(_dn)
    return s.reset_index(drop=True)


def ortho():
    return pd.read_csv(ORTHO, sep="\t", dtype=str, keep_default_na=False).set_index("gene")
