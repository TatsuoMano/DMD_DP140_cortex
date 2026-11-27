"""Shared settings for the v4 cell-wise panels (ticket FB, 2026-09-29).
Each plot_*.py draws one panel into Manuscript/Figures/composite_nc_trial_v4/panels/ on the page size and the
axes rectangle (figure fractions) of the panel it replaces. The rectangles were read from the counterpart
scripts run on their own inputs (constrained_layout resolved once, then fixed here with fig.add_axes)."""
import os, sys
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import numpy as np, pandas as pd
ROOT = (os.environ["DMD_ROOT"])
A = f"{ROOT}/Analysis/2026-09-29_cellwise_primary"
LA = f"{A}/results/LA"; LB1 = f"{A}/results/LB1"
K = f"{ROOT}/Analysis/2026-09-03_full_reaudit/K_pb_modules/data"
PANELS = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels"
COL = {"WT": "#7f8c8d", "mdx23": "#3b6db5", "mdx52": "#c0392b"}
figprov.apply_arial()

def fixed_fig(figsize, rect):
    fig = plt.figure(figsize=figsize)
    return fig, fig.add_axes(rect)

def save(fig, name, inputs, script, note, extra=None):
    figprov.save_figure(fig, f"{PANELS}/{name}", inputs=inputs, script=script, note=note, extra=extra,
                        savefig_kwargs={"bbox_inches": None, "dpi": 600})
    plt.close(fig)
