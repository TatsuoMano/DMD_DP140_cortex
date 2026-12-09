"""Shared frame of the two same-format panels that plot, for the 136 genes, the cell-wise log2FC against an estimate
that accounts for the animal: Figure S10D (per-mouse pseudo-bulk DESeq2) and Figure S11A (negative binomial mixed model).
One page size, one axes rectangle, one key rectangle and one axis limit, computed over both panels (2026-09-29)."""
import os  # code release: paths read from the environment (EDITS.md)
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_pair_log2fc.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import numpy as np, pandas as pd
ROOT = (os.environ["DMD_ROOT"])
S = DR.mirror("2026-09-29_cellwise_primary/results/server")
CW = f"{S}/cw_full_mdx23_vs_mdx52.csv"
MM = f"{S}/cw136_mixed_model.csv"
PB = DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")
CANON = DR.mirror(DS.F3)
FS = (3.484, 1.871)
RECT = [0.1528, 0.2050, 0.3597, 0.6698]      # square axes
LRECT = [0.5364, 0.1469, 0.3597, 0.7862]     # key axes


def pair_lim():
    canon = pd.read_csv(CANON); genes = canon.gene[canon.dp140_effect != "NS"]
    assert len(genes) == DS.signature()[1]["called"]
    cw = pd.read_csv(CW).set_index("gene").loc[genes].avg_log2FC
    pb = pd.read_csv(PB).set_index("gene").loc[genes].log2FoldChange
    mm = pd.read_csv(MM); mm = mm[mm.contrast == "mdx23_vs_mdx52"].set_index("gene").loc[genes].nebula_log2FC
    return max(float(np.abs(np.r_[cw, pb, mm]).max()) * 1.05, 1.15)
