"""Shared settings for the v4 cell-wise panels (ticket FB, 2026-09-29).
Each plot_*.py draws one panel into Manuscript/Figures/composite_nc_trial_v4/panels/ on the page size and the
axes rectangle (figure fractions) of the panel it replaces. The rectangles were read from the counterpart
scripts run on their own inputs (constrained_layout resolved once, then fixed here with fig.add_axes)."""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_fb_common.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import os, sys
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import numpy as np, pandas as pd
ROOT = (os.environ["DMD_ROOT"])
A = f"{ROOT}/Analysis/2026-09-29_cellwise_primary"
LA = DR.mirror("2026-09-29_cellwise_primary/results/LA"); LB1 = DR.mirror("2026-09-29_cellwise_primary/results/LB1")
K = DR.mirror("2026-09-03_full_reaudit/K_pb_modules/data")
PANELS = drfig.PANELS
NC = drfig.counts()   # set sizes of the mirror
COL = {"WT": "#7f8c8d", "mdx23": "#3b6db5", "mdx52": "#c0392b"}
figprov.apply_arial()

def fixed_fig(figsize, rect):
    fig = plt.figure(figsize=figsize)
    return fig, fig.add_axes(rect)

def save(fig, name, inputs, script, note, extra=None):
    figprov.save_figure(fig, drfig.panel(name), inputs=inputs, script=script, note=note, extra=extra,
                        savefig_kwargs={"bbox_inches": None, "dpi": 600})
    plt.close(fig)
