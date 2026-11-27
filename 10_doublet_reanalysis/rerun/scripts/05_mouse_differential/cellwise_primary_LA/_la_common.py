"""Shared paths and helpers for work ticket LA (gaps G3-G6). No random numbers are used in LA
(exact permutation tests enumerate all 70 splits), so no seed is needed; SEED is recorded for completeness."""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os  # code release: paths read from the environment (EDITS.md)
import itertools, numpy as np, pandas as pd
ROOT = (os.environ["DMD_ROOT"])
K = DR.mirror("2026-09-03_full_reaudit/K_pb_modules")
KD = f"{K}/data"
L = DR.orig("2026-09-03_full_reaudit/L_panel_data/data")
GENES136 = DR.mirror("2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv")
ORTHO = DR.mirror("2026-09-24_mgi_strict_orthology/results/orthology_map.tsv", must_exist=False)
OUT = DR.out("2026-09-29_cellwise_primary/results/LA")
SEED = 20260929
GENOS = ["WT", "mdx23", "mdx52"]


# Module column naming of the mirror (retargeted). Old naming (the 2026-09 outputs; the replay mirror): CW_Down113, CW_Up23,
# PB_Down31, PB_step17, PB_Up19. New naming (RERUN_PLAN.md 3-2, L06/L07 on new data): CW_Down, CW_Up, PB_Down, PB_Up,
# PB_step, PB_top12, with the frozen old sets scored alongside under the suffix _old (CW_Down113_old, ...). Detected from
# the gene-set files written by L06.
NAMING = "new" if os.path.exists(f"{K}/genesets/CW_Down.txt") else "old"
CW_SETS = ([("CW_Down113", "DP140_loss_Down"), ("CW_Up23", "DP140_loss_Up")] if NAMING == "old"
           else [("CW_Down", "DP140_loss_Down"), ("CW_Up", "DP140_loss_Up")])


def check_genesets():
    """The module columns of the cell-wise sets were scored from K_pb_modules/genesets/*.txt; confirm these are the Down/Up
    genes of the signature table of the mirror, and (new naming) that the _old sets are the frozen old 113/23."""
    d = pd.read_csv(GENES136)
    for f, k in CW_SETS:
        g = set(open(f"{K}/genesets/{f}.txt").read().split())
        assert g == set(d.gene[d.dp140_effect == k]), f
    if NAMING == "new":
        o = pd.read_csv(DR.frozen("2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"))
        for f, k in [("CW_Down113_old", "DP140_loss_Down"), ("CW_Up23_old", "DP140_loss_Up")]:
            g = set(open(f"{K}/genesets/{f}.txt").read().split())
            assert g == set(o.gene[o.dp140_effect == k]), f
    return d


def set_status(sets):
    """Number of genes of each module set (retargeted, audit stage-2 core review F02). New naming: from L06_set_sizes.tsv of
    the mirror (written by L06 next to its genesets/), each size checked against the gene-set file of the mirror; a new set
    of size 0 is not scorable (empty on this variant). Old naming (the 2026-09 outputs): the gene-set files of the mirror.
    A frozen _old set or an old-naming set is never empty."""
    out = {}
    if NAMING == "new":
        sz = pd.read_csv(DR.mirror("2026-09-03_full_reaudit/K_pb_modules/L06_set_sizes.tsv"), sep="\t").set_index("set")
    for s in sets:
        n_file = len(open(f"{K}/genesets/{s}.txt").read().split())
        if NAMING == "new":
            assert s in sz.index and int(sz.loc[s, "n_genes"]) == n_file, (s, "L06_set_sizes.tsv and the gene-set file differ")
        assert n_file > 0 or (NAMING == "new" and not s.endswith("_old")), (s, "a frozen or old-naming set is empty")
        out[s] = n_file
    return out


def exact_p(a, b):
    """Two-sided exact permutation p of the difference in means (all C(n, len(a)) splits); as K_pb_modules/analysis_pb_modules.py."""
    allv = np.concatenate([a, b]); obs = a.mean() - b.mean()
    perms = [allv[list(c)].mean() - np.delete(allv, list(c)).mean() for c in itertools.combinations(range(len(allv)), len(a))]
    return float(np.mean(np.abs(perms) >= abs(obs) - 1e-12))
