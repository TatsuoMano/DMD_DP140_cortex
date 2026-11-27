"""Shared paths and helpers for work ticket LA (gaps G3-G6). No random numbers are used in LA
(exact permutation tests enumerate all 70 splits), so no seed is needed; SEED is recorded for completeness."""
import os  # code release: paths read from the environment (EDITS.md)
import itertools, numpy as np, pandas as pd
ROOT = (os.environ["DMD_ROOT"])
K = f"{ROOT}/Analysis/2026-09-03_full_reaudit/K_pb_modules"
KD = f"{K}/data"
L = f"{ROOT}/Analysis/2026-09-03_full_reaudit/L_panel_data/data"
GENES136 = f"{ROOT}/Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"
ORTHO = f"{ROOT}/Analysis/2026-09-24_mgi_strict_orthology/results/orthology_map.tsv"
OUT = f"{ROOT}/Analysis/2026-09-29_cellwise_primary/results/LA"
SEED = 20260929
GENOS = ["WT", "mdx23", "mdx52"]


def check_genesets():
    """The module columns CW_Down113 / CW_Up23 were scored from K_pb_modules/genesets/*.txt; confirm these are the 113/23 of the canonical 136 table."""
    d = pd.read_csv(GENES136)
    for f, k in [("CW_Down113", "DP140_loss_Down"), ("CW_Up23", "DP140_loss_Up")]:
        g = set(open(f"{K}/genesets/{f}.txt").read().split())
        assert g == set(d.gene[d.dp140_effect == k]), f
    return d


def exact_p(a, b):
    """Two-sided exact permutation p of the difference in means (all C(n, len(a)) splits); as K_pb_modules/analysis_pb_modules.py."""
    allv = np.concatenate([a, b]); obs = a.mean() - b.mean()
    perms = [allv[list(c)].mean() - np.delete(allv, list(c)).mean() for c in itertools.combinations(range(len(allv)), len(a))]
    return float(np.mean(np.abs(perms) >= abs(obs) - 1e-12))
