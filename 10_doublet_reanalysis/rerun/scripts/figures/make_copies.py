#!/usr/bin/env python3
"""R17 figures (stage 3 section 2, 2026-10-22): make every panel-script copy of rerun/scripts/figures/ from its original.

Each recipe names the original panel script and the exact replacements: input paths through DR.mirror() (the path table of
the rerun; a missing mirror file stops the copy), old fixed counts and asserts replaced by the counts of the mirror
(drfig.counts(), drsets), count-bearing labels made from those counts, and the output stem moved to
composite_nc_trial_v4/panels/ (drfig.panel). The originals are never written. Re-running this file rebuilds the copies
and appends the replacements to FIG_EDITS.tsv (the file is reset first).

usage: python3 make_copies.py [name ...]     (no name: all recipes)
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import _patch

R = (os.environ["DMD_ROOT"])
CWP = f"{R}/Analysis/2026-09-29_cellwise_primary"
FF = f"{R}/Manuscript/Figures/figures_for_final"
M = lambda rel: f'DR.mirror("{rel}")'

RECIPES = {}

# Figure 4a: cell-wise volcano
RECIPES["plot_v4_fig3b_cw_volcano.py"] = (f"{CWP}/plot_v4_fig3b_cw_volcano.py", [
    ('CW = f"{ROOT}/Analysis/2026-09-29_cellwise_primary/results/server/cw_full_mdx23_vs_mdx52.csv"',
     'CW = DR.mirror("2026-09-29_cellwise_primary/results/server/cw_full_mdx23_vs_mdx52.csv")'),
    ('PB = f"{ROOT}/Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"',
     'PB = DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")'),
    ('CANON = f"{ROOT}/Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"',
     'CANON = DR.mirror(DS.F3)   # the signature of the mirror (old file name, new content)'),
    ('OUT = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels/v4_fig3b_cw_volcano"', 'OUT = drfig.panel("v4_fig3b_cw_volcano")'),
    ('assert set(d.gene[call]) == set(canon.gene) and d.down.sum() == 113 and d.up.sum() == 23',
     '_, NS = DS.signature()\nassert set(d.gene[call]) == set(canon.gene) and d.down.sum() == NS["down"] and d.up.sum() == NS["up"]'),
    ('assert d.pb.sum() == 40\n', 'print("signature genes with pseudo-bulk padj<0.05:", int(d.pb.sum()))\n'),
    ('xytext=(-1.2, 46.5), textcoords="data"',
     'xytext=(-1.2, 52.5 if lab.Y.values[0] < 49.5 else 46.5), textcoords="data"'),   # label above the point when it sits below 49.5
    ('note=f"Figure 3B trial v4: cell-wise volcano, mdx23 vs mdx52, PN_L6_Htr2c; 136 colored "',
     'note=f"Figure 4a (R17, {DR.VARIANT} mirror): cell-wise volcano, mdx23 vs mdx52, PN_L6_Htr2c; {int(call.sum())} colored "'),
    # stage 3 figure fixes (2026-10-22, verify_figures S9): (1) the leader lines started at the centre of each name and crossed
    # the names below (Gria1, Gpc6, Camk2a). Each name now has a short horizontal run from its end to one common x just beyond
    # the widest name of its column, and the slanted line starts there; the names go to the slots in the order that gives the
    # fewest line crossings (all orders tried, ties keep the order by height; 0 crossings in the main mirror). label_points is
    # not used: inside the dense cluster every offset it tries lands on a neighbouring point (comment of the first version).
    # (2) the dotted x = +/-0.25 line ran through the legend text: the legend gets an opaque white background.
    ('LEAD = dict(arrowstyle="-", lw=0.35, color="#777", shrinkA=0, shrinkB=2)\n',
     'LEAD = dict(arrowstyle="-", lw=0.35, color="#777", shrinkA=0, shrinkB=2)\n'
     'import itertools\n'
     'def _cross(p1, p2, p3, p4):\n'
     '    """True when the segments p1-p2 and p3-p4 cross."""\n'
     '    o = lambda a, b, c: np.sign((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))\n'
     '    return o(p1, p2, p3) * o(p1, p2, p4) < 0 and o(p3, p4, p1) * o(p3, p4, p2) < 0\n'
     'def _fewest_crossings(X, Y, ys, x0):\n'
     '    """Order of the points to put on the slots ys (ascending) with the fewest leader crossings (ties: closest to the order by height)."""\n'
     '    best = None\n'
     '    for perm in itertools.permutations(range(len(X))):\n'
     '        segs = [((x0, ys[k]), (X[i], Y[i])) for k, i in enumerate(perm)]\n'
     '        key = (sum(_cross(*segs[a], *segs[b]) for a in range(len(segs)) for b in range(a + 1, len(segs))), sum(abs(k - i) for k, i in enumerate(perm)))\n'
     '        if best is None or key < best[0]:\n'
     '            best = (key, perm)\n'
     '    return list(best[1]), best[0][0]\n'
     'def _extent(g, xt, yt, ha):\n'
     '    """Data-space extent (x0, x1) of a name drawn at (xt, yt)."""\n'
     '    t = ax.text(xt, yt, g, fontsize=6, style="italic", ha=ha, va="center"); fig.canvas.draw()\n'
     '    e = ax.transData.inverted().transform(t.get_window_extent()); t.remove()\n'
     '    return e[0][0], e[1][0]\n'),
    ('    for (g, r), yt in zip(sub.iterrows(), ys):\n'
     '        ax.annotate(g, (r.X, r.Y), xytext=(xt, yt), textcoords="data", fontsize=6, style="italic", color="#555",\n'
     '                    ha="left" if side == "L" else "right", va="center", zorder=6, arrowprops=LEAD)\n',
     '    ha = "left" if side == "L" else "right"\n'
     '    ext = {g: _extent(g, xt, 0, ha) for g in sub.index}\n'
     '    x0 = (max(e[1] for e in ext.values()) + 0.03) if side == "L" else (min(e[0] for e in ext.values()) - 0.03)\n'
     '    order, ncross = _fewest_crossings(sub.X.values, sub.Y.values, ys, x0); sub = sub.iloc[order]\n'
     '    print(f"leader lines, side {side}: order {list(sub.index)}, crossings {ncross}")\n'
     '    for (g, r), yt in zip(sub.iterrows(), ys):\n'
     '        ax.text(xt, yt, g, fontsize=6, style="italic", color="#555", ha=ha, va="center", zorder=6)\n'
     '        xe = ext[g][1] + 0.015 if side == "L" else ext[g][0] - 0.015\n'
     '        ax.plot([xe, x0], [yt, yt], lw=LEAD["lw"], color=LEAD["color"], zorder=6, solid_capstyle="butt")\n'
     '        ax.annotate("", (r.X, r.Y), xytext=(x0, yt), textcoords="data", zorder=6, arrowprops=LEAD)\n'),
    ('ax.legend(loc="upper right", frameon=False, fontsize=6, handlelength=1, labelspacing=0.3, borderaxespad=0.2)',
     'ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="none", framealpha=1, borderpad=0.2, fontsize=6, handlelength=1, labelspacing=0.3, borderaxespad=0.2)'),
    ('figprov.apply_arial()\n', 'figprov.apply_arial(); plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('ax.set_ylabel("−log10 p (cell-wise Wilcoxon)", fontsize=6.5)', 'ax.set_ylabel("−log10 p (cell-wise Wilcoxon)", fontsize=6.5, labelpad=2.5)   # R23 (RV-54): the title started 1.2 pt left of the page'),   # R23 (2026-12-09)
    ('ax.tick_params(labelsize=6)', 'ax.tick_params(labelsize=6); ax.tick_params(axis="y", pad=2)   # R23 (RV-54); the axes rectangle (shared with Supplementary Fig. 11b) is unchanged'),   # R23 (2026-12-09)
    ('rest = lab.iloc[1:]\nfor side, sub in [("L", rest[rest.X < 0]), ("R", rest[rest.X > 0])]:\n    sub = sub.sort_values("Y")\n    n = len(sub)\n    ys = np.linspace(9, 42, n) if side == "L" else np.linspace(24, 32, n)\n', 'rest = lab.iloc[1:]\n# R24 (R-L2-22, 2026-12-10): eight leader lines from one column converged on the cluster, and the Grm3 and Hunk lines\n# ended on the same spot from the same side. Six names now sit beside their points, each with its own short line;\n# Grm3 and Hunk (points 1 pt apart) are reached from opposite sides. Positions in data units (main mirror).\nPLACE = {"Camk2a": (-0.20, 24.0, "left"), "Hivep2": (-0.20, 20.0, "left"), "Grin2b": (-0.20, 16.0, "left"),\n         "Hecw2": (0.84, 22.0, "left"), "Hunk": (0.84, 17.0, "left"), "Grm3": (0.60, 21.0, "right")}\nfor g, (xt_, yt_, ha_) in PLACE.items():\n    if g not in rest.index:\n        continue\n    ax.text(xt_, yt_, g, fontsize=6, style="italic", color="#555", ha=ha_, va="center", zorder=6)\n    ax.annotate("", (rest.loc[g].X, rest.loc[g].Y), xytext=(xt_ - 0.015 if ha_ == "left" else xt_ + 0.015, yt_), textcoords="data", zorder=6, arrowprops=LEAD)\nrest = rest[~rest.index.isin(list(PLACE))]\nfor side, sub in [("L", rest[rest.X < 0]), ("R", rest[rest.X > 0])]:\n    if not len(sub):\n        continue\n    sub = sub.sort_values("Y")\n    n = len(sub)\n    ys = np.linspace(11, 35, n) if side == "L" else np.linspace(24, 32, n)\n'),   # R24 (2026-12-10) R-L2-22
])

# shared settings of the v4 cell-wise panels (imported by the copies below from this folder)
RECIPES["plot_fb_common.py"] = (f"{CWP}/plot_fb_common.py", [
    ('LA = f"{A}/results/LA"; LB1 = f"{A}/results/LB1"',
     'LA = DR.mirror("2026-09-29_cellwise_primary/results/LA"); LB1 = DR.mirror("2026-09-29_cellwise_primary/results/LB1")'),
    ('K = f"{ROOT}/Analysis/2026-09-03_full_reaudit/K_pb_modules/data"', 'K = DR.mirror("2026-09-03_full_reaudit/K_pb_modules/data")'),
    ('PANELS = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels"', 'PANELS = drfig.PANELS\nNC = drfig.counts()   # set sizes of the mirror'),
    ('figprov.save_figure(fig, f"{PANELS}/{name}",', 'figprov.save_figure(fig, drfig.panel(name),'),
])

# Figure 4b: per-mouse CPM of the 12 signature genes with the smallest cell-wise p
RECIPES["plot_v4_fig3c_cw_top12_per_mouse.py"] = (f"{CWP}/plot_v4_fig3c_cw_top12_per_mouse.py", [
    ('SRC = f"{ROOT}/Analysis/2026-09-29_cellwise_primary/results/server/cw_top12_per_mouse_cpm.csv"',
     'SRC = DR.mirror("2026-09-29_cellwise_primary/results/server/cw_top12_per_mouse_cpm.csv")'),
    ('OUT = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels/v4_fig3c_cw_top12_per_mouse"', 'OUT = drfig.panel("v4_fig3c_cw_top12_per_mouse")'),
    ('note=f"Figure 3C trial v4: per-mouse PB CPM of the 12 genes of the 136 with the smallest cell-wise p;',
     'note=f"Figure 4b (R17, {DR.VARIANT} mirror): per-mouse PB CPM of the 12 signature genes with the smallest cell-wise p;'),
])

# Figure 4c: Down module per animal
RECIPES["plot_fig3d_cw_down113_per_animal.py"] = (f"{CWP}/plot_fig3d_cw_down113_per_animal.py", [
    ('val = val[val.set == "CW_Down113"]', 'val = val[val.set == DS.mod("CW_Down113")]; SETN = f"Down-{NC[\'cw_down\']}"'),
    ('.set_index("set").loc["CW_Down113"]', '.set_index("set").loc[DS.mod("CW_Down113")]'),
    ('ax.set_ylabel("Down-113 module per animal\\n(WT mean = 1)"', 'ax.set_ylabel(f"{SETN} module per animal\\n(WT mean = 1)"'),
    ('ax.set_title(f"Down-113 per animal\\n', 'ax.set_title(f"{SETN} per animal\\n'),
    ('f"Fig 3D CW Down-113 per animal;', 'f"Fig 4c (R17, {DR.VARIANT} mirror) CW {SETN} per animal;'),
    ('ax.set_title(f"{SETN} per animal\\nWelch p={sm.welch_p_23_vs_52:.2g}\\nexact p={sm.exact_perm_p_23_vs_52:.2g}", fontsize=7)', 'ax.text(0.03, 0.02, f"mdx23 vs mdx52\\nWelch p={sm.welch_p_23_vs_52:.2g}\\nexact p={sm.exact_perm_p_23_vs_52:.2g}", transform=ax.transAxes, ha="left", va="bottom", fontsize=6.5)   # R24 (R-L2-31): the comparison named, placed as in Supplementary Fig. 11c\nax.set_title(f"{SETN} per animal", fontsize=7)'),   # R24 (2026-12-10) R-L2-31
])

# Figure 4d: steps by cell type (15 types in the main mirror: IN_Cck has an animal below 20 nuclei)
RECIPES["plot_fig3e_cw_step_by_celltype.py"] = (f"{CWP}/plot_fig3e_cw_step_by_celltype.py", [
    ('g = g[g.set == "CW_Down113"]', 'g = g[g.set == DS.mod("CW_Down113")]'),
    ('assert len(g) == 16', 'assert len(g) == g.celltype.nunique() and len(g) >= 2; print("cell types:", len(g))'),
    ('ax.set_ylim(-1.168, 16.168)', 'ax.set_ylim(-1.168, len(g) + 0.168)   # R17: as before for 16 types, top edge at the number of types'),
    ('ax.set_xlabel("step in Down-113\\n', 'ax.set_xlabel(f"step in Down-{NC[\'cw_down\']}\\n'),
    ('f"Fig 3E CW Down-113 steps by cell type;', 'f"Fig 4d (R17, {DR.VARIANT} mirror) CW Down-{NC[\'cw_down\']} steps by cell type ({len(g)} types);'),
    # stage 3 figure fixes (2026-10-22, verify_figures S10): Figure 4d and Supplementary build key S19D (S11d) are the same
    # format; the x range is now one range over both modules of the pair (CW and PB Down rows of G4), by this panel's rule
    # (bars from 0, the steps and the leave-one-animal-out whiskers, 5% margin), as for the E and F pairs
    ('lo_ = min(0, g.step140_LOO_min.min(), g.step427_LOO_min.min(), g.step140.min(), g.step427.min()); hi_ = max(0, g.step140_LOO_max.max(), g.step427_LOO_max.max())',
     '_g4 = pd.read_csv(f"{LA}/G4_celltype_steps.tsv", sep="\\t"); _pair = _g4[_g4.set.isin([DS.mod("CW_Down113"), DS.mod("PB_Down31")])]; assert _pair.set.nunique() == 2\n'
     'lo_ = min(0, _pair.step140_LOO_min.min(), _pair.step427_LOO_min.min(), _pair.step140.min(), _pair.step427.min())\n'
     'hi_ = max(0, _pair.step140_LOO_max.max(), _pair.step427_LOO_max.max(), _pair.step140.max(), _pair.step427.max())   # over both modules of the pair'),
    ('steps by cell type ({len(g)} types); figsize={FS}; axes rect {RECT}', 'steps by cell type ({len(g)} types); figsize={FS}; axes rect {RECT}; xlim {tuple(round(v, 4) for v in ax.get_xlim())} over the CW and PB Down modules of the {DR.VARIANT} mirror'),
    ('from plot_fb_common import *\ng = pd.read_csv(f"{LA}/G4_celltype_steps.tsv", sep="\\t"); g = g[g.set == DS.mod("CW_Down113")].sort_values("step140").reset_index(drop=True)\n', 'from plot_fb_common import *\nplt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels\ng = pd.read_csv(f"{LA}/G4_celltype_steps.tsv", sep="\\t"); g = g[g.set == DS.mod("CW_Down113")].sort_values("step140").reset_index(drop=True)\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('ax.set_xlabel(f"step in Down-{NC[\'cw_down\']}\\n(per-animal means, WT = 1)", fontsize=6.5)', 'ax.set_xlabel(f"step in Down-{NC[\'cw_down\']} module\\n(WT = 1)", fontsize=6.5)   # R24 (R-L2-32): the same axis name as panel e'),   # R24 (2026-12-10) R-L2-32
])

# Figure 4e and Supplementary build key S19E: steps per sub-cluster (same-format pair)
RECIPES["plot_fig4b_cw_subcluster_steps.py"] = (f"{CWP}/plot_fig4b_cw_subcluster_steps.py", [
    ('NAME = {"CW_Down113": "Down-113", "PB_Down31": "Down-31"}[MOD]', 'NAME = {"CW_Down113": f"Down-{NC[\'cw_down\']}", "PB_Down31": f"Down-{NC[\'pb_down\']}"}[MOD]'),
    ('pair = a[a.set.isin(["CW_Down113", "PB_Down31"])]', 'pair = a[a.set.isin([DS.mod("CW_Down113"), DS.mod("PB_Down31")])]'),
    ('s = a[a.set == MOD].reset_index(drop=True)', 's = a[a.set == DS.mod(MOD)].reset_index(drop=True)'),
    ('vertical range over CW Down-113 and PB Down-31', 'vertical range over the CW and PB Down modules of the {DR.VARIANT} mirror'),
    ('from plot_fb_common import *\nMOD = sys.argv[sys.argv.index("--module") + 1] if "--module" in sys.argv else "CW_Down113"\n', 'from plot_fb_common import *\nplt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels\nMOD = sys.argv[sys.argv.index("--module") + 1] if "--module" in sys.argv else "CW_Down113"\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('ax.set_ylabel(f"change in {NAME}{QUAL}\\n(WT = 1 units)", fontsize=6.5); ax.tick_params(labelsize=6.5)', 'ax.set_ylabel(f"change in {NAME}{QUAL}\\n(WT = 1 units)", fontsize=6.5, labelpad=2.5); ax.tick_params(labelsize=6.5); ax.tick_params(axis="y", pad=2)   # R23 (left edge): the y-axis title started left of the page; tick-label pad 2 pt and label pad 2.5 pt as Fig. 4a, axes rectangle unchanged (Fig. 4e and Supplementary Fig. 11e)'),   # R23 (2026-12-09)
    ('QUAL = {"CW_Down113": "", "PB_Down31": " (animal-level)"}[MOD]      # the animal-level set says so, in the axis label', 'QUAL = ""   # R24 (R-L2-51): "(animal-level)" read as the unit of the pooled-nucleus bars; the module is named "Down-23 module" as in the legend'),   # R24 (2026-12-10) R-L2-51
    ('ax.set_ylabel(f"change in {NAME}{QUAL}\\n(WT = 1 units)", fontsize=6.5, labelpad=2.5)', 'ax.set_ylabel(f"step in {NAME} module\\n(WT = 1)", fontsize=6.5, labelpad=2.5)'),   # R24 (2026-12-10) R-L2-32
])

# Figure 4f and Supplementary build key S19F: module per animal by sub-cluster (same-format pair)
RECIPES["plot_fig4c_cw_subcluster_per_animal.py"] = (f"{CWP}/plot_fig4c_cw_subcluster_per_animal.py", [
    # stage 3 figure fixes (2026-10-22, verify_figures N6): points at 0 (sc2 mdx52 in S19F) were half hidden under the x axis;
    # the y range starts 3.5% of the top below 0 for both panels of the pair, and the bottom spine stays at 0 (bar base)
    ('ax.set_xlim(-0.546, 3.546); ax.set_ylim(0, top * 1.05)',
     'ax.set_xlim(-0.546, 3.546); ax.set_ylim(-0.035 * top * 1.05, top * 1.05); ax.spines["bottom"].set_position(("data", 0)); ax.spines["left"].set_bounds(0, top * 1.05)   # stage 3: room below 0 for the points at 0; both spines start at 0'),
    ('(0 to {top * 1.05:.3f})")', '({-0.035 * top * 1.05:.3f} to {top * 1.05:.3f}, bottom spine at 0)")'),
    ('NAME = {"CW_Down113": "Down-113", "PB_Down31": "Down-31"}[MOD]', 'NAME = {"CW_Down113": f"Down-{NC[\'cw_down\']}", "PB_Down31": f"Down-{NC[\'pb_down\']}"}[MOD]'),
    ('V = f"{MOD}_eqWT_units"', 'V = f"{DS.mod(MOD)}_eqWT_units"'),
    ('top = max(p["CW_Down113_eqWT_units"].max(), p["PB_Down31_eqWT_units"].max())',
     'top = max(p[f"{DS.mod(\'CW_Down113\')}_eqWT_units"].max(), p[f"{DS.mod(\'PB_Down31\')}_eqWT_units"].max())'),
    ('vertical range over CW Down-113 and PB Down-31', 'vertical range over the CW and PB Down modules of the {DR.VARIANT} mirror'),
    ('ax.set_ylabel(f"{NAME}{QUAL}\\nmodule (WT = 1)", fontsize=6.5); ax.tick_params(labelsize=6.5)', 'ax.set_ylabel(f"{NAME}{QUAL}\\nmodule (WT = 1)", fontsize=6.5, labelpad=2.5); ax.tick_params(labelsize=6.5); ax.tick_params(axis="y", pad=2)   # R23 (left edge): the y-axis title started left of the page; tick-label pad 2 pt and label pad 2.5 pt as Fig. 4a, axes rectangle unchanged (Fig. 4f and Supplementary Fig. 11f)'),   # R23 (2026-12-09)
    ('QUAL = {"CW_Down113": "", "PB_Down31": " (animal-level)"}[MOD]      # the animal-level set says so, in the axis label', 'QUAL = ""   # R24 (R-L2-51): "Down-23 module", as in the legend'),   # R24 (2026-12-10) R-L2-51
])

# Figure 5a: class shift against the expressed universe (left) and detection-matched (right)
RECIPES["plot_v4_fig5a_cw_class_shift_universe.py"] = (f"{CWP}/plot_v4_fig5a_cw_class_shift_universe.py", [
    ('LD = f"{ROOT}/Analysis/2026-09-29_cellwise_primary/results/LD"', 'LD = DR.mirror("2026-09-29_cellwise_primary/results/LD")'),
    ('OUT = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels/v4_fig5a_cw_class_shift_universe"',
     'OUT = drfig.panel("v4_fig5a_cw_class_shift_universe")'),
    ('assert len(s) == 15 and len(a) == 15 and (s.universe == 7687).all()',
     'NU = len(DS.universe5())\nassert len(s) == 15 and len(a) == 15 and (s.universe == NU).all()'),
    ('"expressed genes (universe 7,687) with two-sided rank-sum p;', 'f"expressed genes (universe {NU:,}) with two-sided rank-sum p;'),
    ('note=("Figure 5A (trial v4, R6):', 'note=(f"Figure 5a (R17, {DR.VARIANT} mirror):'),
    # stage 3 figure fixes (2026-10-22, verify_figures N1): _pfmt.pfmt drops trailing zeros ('.2g': 0.0205 -> 'p=0.02'); the panel
    # p values keep two significant digits as in the legend (p=0.020). The exponent form below 0.001 is _pfmt's, unchanged.
    ('from _pfmt import pfmt, arial_mathtext',
     'from _pfmt import pfmt as _pfmt0, arial_mathtext\n'
     'def pfmt(p, prefix="p=", sig=2):\n'
     '    """_pfmt.pfmt with trailing zeros kept between 0.001 and 1 (two significant digits: 0.020, not 0.02)."""\n'
     '    return (prefix + f"{float(p):#.{sig}g}") if 0.001 <= float(p) < 1 else _pfmt0(p, prefix=prefix, sig=sig)'),
    ('            t = pfmt(p) if p < 0.05 else "n.s."\n', '            # R22 (R-L2-12, 2026-12-09): no draw of 20,000 reached the observed shift, so the empirical p sits at its\n            # floor 1/20,001; printed as the bound "p<5×10⁻⁵" rather than the point value "p=5.0×10⁻⁵"\n            t = (r"p<$5\\times10^{-5}$" if (pcol == "matched_p_one_sided" and p <= 1.0 / 20001 * (1 + 1e-6))\n                 else (pfmt(p) if p < 0.05 else "n.s."))\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('    ax.tick_params(labelsize=7); ax.tick_params(axis="x", labelsize=fs_tick)\n', '    ax.tick_params(labelsize=6.5); ax.tick_params(axis="x", labelsize=fs_tick)\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('bars(ax, "unmatched_shift", "ranksum_p_two_sided", 0.015, "left", 8)\n', 'bars(ax, "unmatched_shift", "ranksum_p_two_sided", 0.015, "left", 7)   # R22 (R-L2-63): 8 pt -> 7 pt; the composite scales this page by 1.035, so 7 pt prints at 7.2 pt\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('ax.set_ylabel("mean cell-wise z, class minus rest\\n(all expressed genes)", fontsize=8)\n', 'ax.set_ylabel("mean cell-wise z, class minus rest\\n(all expressed genes)", fontsize=7)\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('             "(positive = lower in the genotype lacking more isoforms)", fontsize=7.5, loc="left")\n', '             "(positive = lower in the genotype lacking more isoforms)", fontsize=7, loc="left")\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('ax.set_ylabel("shift of mean cell-wise z\\nvs detection-matched genes", fontsize=8)\nax.set_title("Detection-matched shift", fontsize=7.5, loc="left")\n', 'ax.set_ylabel("shift of mean cell-wise z\\nvs detection-matched genes", fontsize=7)\nax.set_title("Detection-matched shift", fontsize=7, loc="left")\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('                           "p_label": "_pfmt.pfmt (2 significant digits; m x 10^e below 0.001); n.s. if p >= 0.05"})\n', '                           "p_label": "_pfmt.pfmt (2 significant digits; m x 10^e below 0.001); n.s. if p >= 0.05; matched p at the floor 1/20,001 printed as p<5x10^-5 (R22)"})\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8])\nax.spines["left"].set_bounds(-0.1, 0.8)   # the axis line ends with the ticks; the space above holds the p labels and the key\n', 'ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8])   # R23 (RV-57): the axis line and ticks run the full height of the axes, so the\n# two plot areas have the same height (the line used to end at 0.8, half the height of the right one); the key and the p labels stay inside\n'),   # R23 (2026-12-09)
    ('arial_mathtext()\n', 'arial_mathtext()\nfrom _psup import ptext   # R23 (R-L2-76 form, as Supplementary Fig. 15a): exponent kept against its mantissa in the rotated p labels\n'),   # R23 (2026-12-09)
    ('            ax.text(xi + (i - 1) * w, max(v, 0) + off, t, ha="center", fontsize=6, rotation=90, va="bottom")\n', '            if t.startswith("p<"): ptext(ax, xi + (i - 1) * w, max(v, 0) + off, 5e-5, prefix="p<", sig=1, ha="center", fontsize=6, rotation=90, va="bottom")   # R23: "p<5×10" with "−5" attached\n            elif p < 0.001: ptext(ax, xi + (i - 1) * w, max(v, 0) + off, p, ha="center", fontsize=6, rotation=90, va="bottom")   # R23: m×10 with the exponent attached, as Supplementary Fig. 15a\n            else: ax.text(xi + (i - 1) * w, max(v, 0) + off, t, ha="center", fontsize=6, rotation=90, va="bottom")\n'),   # R23 (2026-12-09)
])

# Figure 5b: membership of the cell-wise signature in curated resources
RECIPES["plot_v4_fig5b_membership_136.py"] = (f"{CWP}/plot_v4_fig5b_membership_136.py", [
    ('HERE = f"{ROOT}/Analysis/2026-09-29_cellwise_primary"', 'HERE = None'),
    ('MEM = f"{HERE}/results/LB1/g9_membership_136.tsv"', 'MEM = DR.mirror("2026-09-29_cellwise_primary/results/LB1/g9_membership_136.tsv")'),
    ('CNT = f"{HERE}/results/LB1/g9_counts.tsv"', 'CNT = DR.mirror("2026-09-29_cellwise_primary/results/LB1/g9_counts.tsv")'),
    ('OUT = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels/v4_fig5b_membership_136"', 'OUT = drfig.panel("v4_fig5b_membership_136")\nNC = drfig.counts()'),
    ('assert len(m) == 136 and (m.direction == "Down").sum() == 113 and (m.direction == "Up").sum() == 23',
     'assert len(m) == NC["cw_called"] and (m.direction == "Down").sum() == NC["cw_down"] and (m.direction == "Up").sum() == NC["cw_up"]\nALL = DS.label("all136")'),
    ('cnt.loc["all136", c]', 'cnt.loc[ALL, c]'),
    ('cnt.loc["all136", "any_of_four(SFARI,SynGO,GENCC,G2P_DD)"]', 'cnt.loc[ALL, "any_of_four(SFARI,SynGO,GENCC,G2P_DD)"]'),
    ('label="lower in mdx52 (113)")', 'label=f"lower in mdx52 ({NC[\'cw_down\']})")'),
    ('label="higher in mdx52 (23)")', 'label=f"higher in mdx52 ({NC[\'cw_up\']})")'),
    ('ax_b.set_title("Membership of the 136 genes in curated resources"', 'ax_b.set_title(f"Membership of the {NC[\'cw_called\']} genes in curated resources"'),
    ('note="Figure 5B (trial v4): membership of the 136 cell-wise genes', 'note=f"Figure 5b (R17, {DR.VARIANT} mirror): membership of the {NC[\'cw_called\']} cell-wise genes'),
    ('"G2P DD (MGI strict), split by direction; layout of fig4b_pb50_membership.")', 'f"G2P DD (MGI strict), split by direction; layout of fig4b_pb50_membership.")'),
    ('ax_b.set_ylabel("genes", fontsize=8.5)\n', 'ax_b.set_ylabel("genes", fontsize=7); ax_b.tick_params(labelsize=6.5)   # R22 (R-L2-63): sizes within 6-7.3 pt after the composite\'s 1.035 scale\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('ax_b.set_title(f"Membership of the {NC[\'cw_called\']} genes in curated resources", fontsize=7.5, loc="left")\n', 'ax_b.set_title(f"Membership of the {NC[\'cw_called\']} genes in curated resources", fontsize=7, loc="left")\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('ax_m.set_yticklabels(names, fontsize=8.5)\n', 'ax_m.set_yticklabels(names, fontsize=7)\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('    ax_s.text(v + max(tot) * 0.05, j, str(v), va="center", ha="right", fontsize=7.5)\n', '    ax_s.text(v + max(tot) * 0.05, j, str(v), va="center", ha="right", fontsize=7)\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('label=f"lower in mdx52 ({NC[\'cw_down\']})")', 'label="lower in mdx52")   # R23 (RV-56): counts of all 125 dropped; the bars hold the annotated genes only, as in Supplementary Fig. 15b'),   # R23 (2026-12-09)
    ('label=f"higher in mdx52 ({NC[\'cw_up\']})")', 'label="higher in mdx52")   # R23 (RV-56)'),   # R23 (2026-12-09)
    ('    fig.text(0.24, 0.02, f"all four: {genes}", fontsize=6.5, color="#34495e", ha="left")\n', '    _t4 = fig.text(0.24, 0.02, "all four: ", fontsize=6.5, color="#34495e", ha="left")   # R23 (RV-51): gene symbols in italics, as in Supplementary Fig. 15b\n    ax_b.annotate(genes, xy=(1, 0), xycoords=_t4, ha="left", va="bottom", fontsize=6.5, color="#34495e", fontstyle="italic", annotation_clip=False)\n'),   # R23 (2026-12-09)
    ('ax_s = fig.add_axes([0.055, 0.16, 0.085, 0.30])   # per-resource totals', 'ax_s = fig.add_axes([0.02, 0.16, 0.07, 0.30])   # R24 (R-L2-30): per-resource totals moved left, room for "GenCC NDD"'),   # R24 (2026-12-10) R-L2-30
    ('ax_m.set_yticklabels(names, fontsize=7)\n', 'ax_m.set_yticklabels([{"SFARI": "SFARI 1+2", "GenCC": "GenCC NDD"}.get(n, n) for n in names], fontsize=7)   # R24 (R-L2-30): the names of panel a\n'),   # R24 (2026-12-10) R-L2-30
])

# Figure 3b: sub-cluster UMAP (T01 coordinates of the new PN_L6_Htr2c nuclei)
RECIPES["plot_subcluster_umap.py"] = (f"{R}/Analysis/2026-10-05_htr2c_subcluster_umap/plot_subcluster_umap.py", [
    ('UM = f"{HERE}/data/PN_L6_Htr2c_subcluster_umap.csv"', 'UM = DR.mirror("2026-10-05_htr2c_subcluster_umap/data/PN_L6_Htr2c_subcluster_umap.csv")'),
    ('LAB = f"{ROOT}/Analysis/2026-09-03_full_reaudit/K_pb_modules/data/PN_L6_Htr2c_subclusters_markers_modules.csv"',
     'LAB = DR.mirror("2026-09-03_full_reaudit/K_pb_modules/data/PN_L6_Htr2c_subclusters_markers_modules.csv")'),
    ('ap.add_argument("--out", default=f"{HERE}/figures/fig3b_subcluster_umap")', 'ap.add_argument("--out", default="v4_fig3b_subcluster_umap")'),
    ('A_ = ap.parse_args()', 'A_ = ap.parse_args(); A_.out = drfig.panel(A_.out)'),
    ('note=f"Figure 3B: PN_L6_Htr2c sub-cluster UMAP,', 'note=f"Figure 3b (R17, {DR.VARIANT} mirror, n={len(d):,}): PN_L6_Htr2c sub-cluster UMAP,'),
    ('figprov.apply_arial()\n', 'figprov.apply_arial(); plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('COL = {0: "#1b9e77", 1: "#d95f02", 2: "#7570b3", 3: "#e7298a"}   # colour-vision-safe (Dark2)', 'COL = {0: "#e08a1e", 1: "#c0392b", 2: "#7b241c", 3: "#f1948a"}   # R24 (R-L2-28): IT-like in the orange and NP-like in the reds of the human sub-clusters of Figure 1d (IT-like #e08a1e, NP-like #c0392b)'),   # R24 (2026-12-10) R-L2-28
    ('for s in sorted(d.subcluster.unique()):\n    q = d[d.subcluster == s]; ax.text(q.UMAP_1.median(), q.UMAP_2.median(), f"sc{int(s)}", ha="center", va="center", fontsize=6.5, fontweight="bold",\n                                      bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.75))\n', '_SIDE = {0: "left", 1: "above", 2: "above", 3: "above"}   # R24 (R-L2-23): each label beside its own cloud (was on the cluster median, over the points)\nfor s in sorted(d.subcluster.unique()):\n    q = d[d.subcluster == s]\n    if _SIDE.get(int(s), "above") == "left":\n        _x, _y, _ha, _va = q.UMAP_1.quantile(0.005) - 0.4, q.UMAP_2.median(), "right", "center"\n    else:\n        _x, _y, _ha, _va = q.UMAP_1.median(), q.UMAP_2.quantile(0.995) + 0.4, "center", "bottom"\n    ax.text(_x, _y, f"sc{int(s)}", ha=_ha, va=_va, fontsize=6.5, fontweight="bold")\n'),   # R24 (2026-12-10) R-L2-23
])

# Figure 3c: sub-cluster markers (panel a of _F7_subcluster_PB.py)
RECIPES["_F7_subcluster_PB.py"] = (f"{FF}/_F7_subcluster_PB.py", [
    ('K = f"{ROOT}/Analysis/2026-09-03_full_reaudit/K_pb_modules/data"', 'K = DR.mirror("2026-09-03_full_reaudit/K_pb_modules/data")'),
    ('OUT = f"{ROOT}/Manuscript/Figures/figures_for_final/Fig07/fig7_subclusters_pb"', 'OUT = None   # R17: --out is required (panel folder only)'),
    ('REFCSV = f"{ROOT}/Analysis/2026-09-15_pt_ct_markers/results/marker_detection_by_celltype.csv"',
     'REFCSV = DR.mirror("2026-09-15_pt_ct_markers/results/marker_detection_by_celltype.csv")'),
    ('A_ = ap.parse_args()', 'A_ = ap.parse_args(); A_.out = drfig.panel(A_.out)\nPBD = DS.mod("PB_Down31")'),
    ('.PB_Down31.mean()', '[PBD].mean()', 4),
    ('pa["norm"] = pa.PB_Down31 /', 'pa["norm"] = pa[PBD] /'),
    ('assert [round(float(v), 2) for v in e140] == [0.38, 0.27, 0.45, 0.28], e140   # Supplementary Note 3',
     'print("equal-weight Dp140-loss steps (PB Down):", [round(float(v), 2) for v in e140])   # R17: the old assert [0.38, 0.27, 0.45, 0.28] is of the old data'),
    ("note=f\"{'Figure 3B (round 5, 2026-10-05)", "note=f\"R17 {DR.VARIANT} mirror. {'Figure 3B (round 5, 2026-10-05)"),
    ('figprov.apply_arial()\n', 'figprov.apply_arial()\nsys.path.insert(0, f"{ROOT}/Manuscript/Figures/figures_for_final"); from _pfmt import arial_mathtext; arial_mathtext()\nplt.rcParams["mathtext.sf"] = "Arial:italic"   # R23 (RV-51): \\mathsf = italic Arial with italic digits (\\mathit sets digits upright)\n'),   # R23 (2026-12-09)
    ('ax.set_xticklabels([f"{g} ({c})" for g, c in GENES], rotation=90, fontsize=6)', 'ax.set_xticklabels([(rf"$\\mathsf{{{g}}}$" if g == c else rf"$\\mathsf{{{g}}}$ ({c})") for g, c in GENES], rotation=90, fontsize=6)   # R23 (RV-51): gene symbols in italics; the Htr2c column carries no class'),   # R23 (2026-12-09)
    ('cb.set_label("fraction >0", fontsize=6); cb.ax.tick_params(labelsize=6)', 'cb.set_label("% positive", fontsize=6); cb.ax.tick_params(labelsize=6)\ncb.set_ticks([0, 0.2, 0.4, 0.6, 0.8, 1.0]); cb.set_ticklabels(["0", "20", "40", "60", "80", "100"])   # R23 (RV-55): the bar in percent, as the tiles; same colour mapping (vmin 0, vmax 1)'),   # R23 (2026-12-09)
    ('ax.text(j, i, f"{100*MA[i, j]:.0f}", ha="center", va="center", fontsize=6, color="white" if MA[i, j] < 0.55 else "black")', 'ax.text(j, i, f"{100*MA[i, j]:.0f}", ha="center", va="center", fontsize=5, color="white" if MA[i, j] < 0.55 else "black")   # R24 (R-L2-39): 6 to 5 pt (5.2 pt placed); two-digit values cleared the cell edges only at 5 pt'),   # R24 (2026-12-10) R-L2-39
    ('ax.set_yticks(range(len(ROWLAB))); ax.set_yticklabels(ROWLAB, fontsize=6)', 'ax.set_yticks(range(len(ROWLAB))); ax.set_yticklabels(ROWLAB, fontsize=6); ax.tick_params(axis="y", length=0, pad=3)   # R24 (R-L2-39): no y tick mark against the first column'),   # R24 (2026-12-10) R-L2-39
])

DELTA = "2026-04-27_results_inventory/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv"   # M11 of the mirror

# Figure 6a: receiver scatter
RECIPES["_F5A_cellchat_receiver.py"] = (f"{FF}/_F5A_cellchat_receiver.py", [
    ('_A = _ap.parse_args()', '_A = _ap.parse_args(); _A.out = drfig.panel(_A.out)'),
    ('SRC = f"{ROOT}/Analysis/2026-04-27_results_inventory/mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv"', f'SRC = DR.mirror("{DELTA}")'),
    ('OUT = f"{ROOT}/Manuscript/Figures/figures_for_final/Fig05/fig5a_cellchat_receiver"', 'OUT = None   # R17: --out required'),
    ('note=("Figure 6A, scatter only,', 'note=(f"R17 {DR.VARIANT} mirror. Figure 6A, scatter only,'),
    ('figprov.apply_arial()\n', 'figprov.apply_arial(); plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('ax.set_xlabel("Δ communication (mdx23 vs WT)", fontsize=6.5); ax.set_ylabel("Δ communication (mdx52 vs WT)", fontsize=6.5)', 'ax.set_xlabel("Δ communication probability (mdx23 vs WT)", fontsize=6.5); ax.set_ylabel("Δ communication probability (mdx52 vs WT)", fontsize=6.5)'),   # R24 (2026-12-10) R-L2-32
])

# Figure 6b: top Dp140-specific ligand-receptor pairs (the composite used the fixed-name Fig05/fig5f file; new v4 name)
RECIPES["_generate_cellchat_integration.py"] = (f"{FF}/_generate_cellchat_integration.py", [
    ('_A = _ap.parse_args()', '_A = _ap.parse_args(); _A.out = drfig.panel(_A.out)'),
    (('SRC = pathlib.Path("' + os.environ["DMD_ROOT"] + '/Analysis/2026-04-27_results_inventory")'), 'SRC = None'),
    (('OUT = pathlib.Path("' + os.environ["DMD_ROOT"] + '/Manuscript/Figures/figures_for_final")'), 'OUT = None   # R17: --out required'),
    ('open(SRC/"F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv")', 'open(DR.mirror(DS.F3))'),
    ('open(SRC/"mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv")', f'open(DR.mirror("{DELTA}"))'),
    ('(* in the 136-gene cell-wise signature)', '(* in the {len(DEG_136)}-gene cell-wise signature)'),
    ('ax.set_title("Ligand-receptor pairs ranked', 'ax.set_title(f"Ligand-receptor pairs ranked'),
    ('inputs=[str(SRC/"F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"), str(SRC/"mouse_sciRNAseq3/Integrative/PN_receiver_delta_tables.csv")]',
     f'inputs=[DR.mirror(DS.F3), DR.mirror("{DELTA}")]'),
    ('note="Figure 6B top Dp140-specific', 'note=f"R17 {DR.VARIANT} mirror. Figure 6b top Dp140-specific'),
    ('\ndef stats_for_pair(ligand, receptor):\n', '\n# R22 (R-L2-13, 2026-12-09): CellChat names a multi-subunit ligand or receptor as one upper-case complex\n# (GRIN1_GRIN2B, Glu-SLC1A2_GLS), which never equalled a gene symbol of the set, so GRIN1_GRIN2B carried no\n# asterisk although Grin2b is among the 125 genes. A ligand or receptor is now in the set when any of its\n# subunits is (complex split on "_" and "-", compared case-insensitively).\n_DEG_LC = {g.lower() for g in DEG_136}\ndef in_set(name):\n    return any(part.lower() in _DEG_LC for part in name.replace("-", "_").split("_") if part)\n\ndef stats_for_pair(ligand, receptor):\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('        "receptor_in_87": v["receptor"] in DEG_136,\n        "ligand_in_87":   v["ligand"] in DEG_136,\n', '        "receptor_in_87": in_set(v["receptor"]),\n        "ligand_in_87":   in_set(v["ligand"]),\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('    rec_mark = "*" if s["receptor"] in DEG_136 else ""\n    lig_mark = "*" if s["ligand"] in DEG_136 else ""\n', '    rec_mark = "*" if in_set(s["receptor"]) else ""\n    lig_mark = "*" if in_set(s["ligand"]) else ""\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('print(f"  ✓ {out.name}  ({len(top)} top DP140-specific pairs)")\n\n', 'print(f"  ✓ {out.name}  ({len(top)} top DP140-specific pairs)")\nfor i, s_ in enumerate(top, 1):\n    print(f"    {i:>2} {s_[\'ligand\']}→{s_[\'receptor\']}  ligand_in_set={int(s_[\'ligand_in_87\'])} receptor_in_set={int(s_[\'receptor_in_87\'])}")\n\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('    "savefig.dpi":300,"savefig.bbox":None,"pdf.fonttype":42,\n})\n', '    "savefig.dpi":300,"savefig.bbox":None,"pdf.fonttype":42,\n})\nplt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",\n                     "mathtext.sf": "Arial:italic", "mathtext.default": "regular"})   # R24 (R-L2-29): \\mathsf = Arial italic (digits italic too), set before any draw\n'),   # R24 (2026-12-10) R-L2-29
    ('# y labels with receptor in 136-gene highlighted\nlabels = []\n', '# y labels with receptor in 136-gene highlighted\nlabels = []\ndef _it(g):   # R24 (R-L2-29): a gene symbol in italics; a CellChatDB complex identifier ("_" in it, or no lower-case letter) in roman\n    return g if ("_" in g or not any(ch.islower() for ch in g)) else r"$\\mathsf{" + g + "}$"\n'),   # R24 (2026-12-10) R-L2-29
    ('    labels.append(f"{lig_mark}{s[\'ligand\']}→{s[\'receptor\']}{rec_mark} ({s[\'pathway\']}, n={s[\'n\']})")\nax.set_yticks(y); ax.set_yticklabels(labels, fontsize=6, fontstyle="italic"); ax.tick_params(axis="x", labelsize=6.5)', '    labels.append(rf"{lig_mark}{_it(s[\'ligand\'])}→{_it(s[\'receptor\'])}{rec_mark} ({s[\'pathway\']}, $\\mathsf{{n}}$={s[\'n\']})")   # R24 (R-L2-29): pathway roman, n italic\nax.set_yticks(y); ax.set_yticklabels(labels, fontsize=6); ax.tick_params(axis="x", labelsize=6.5)'),   # R24 (2026-12-10) R-L2-29
    ('ax.set_title(f"Ligand-receptor pairs ranked by Dp140-specificity', 'ax.set_title(f"Ligand–receptor pairs ranked by Dp140-specificity'),   # R24 (2026-12-10) R-L2-29
])

# Figure 6c: Tenm-Adgrl heatmaps (the composite used the fixed-name Fig05/fig5h file; new v4 name). The old input
# F5_CellChat/PN_receiver_delta_tables.csv was byte-identical to the Integrative table, so the mirror's M11 table is read.
RECIPES["_A3_tenm_adgrl.py"] = (f"{FF}/_A3_tenm_adgrl.py", [
    ('SRC = ROOT / "Analysis/2026-04-27_results_inventory/F5_CellChat/PN_receiver_delta_tables.csv"', f'SRC = DR.mirror("{DELTA}")'),
    ('OUT_CSV = ROOT / "Analysis/2026-06-19_additional_9_analyses/A3_Tenm_Adgrl_pathway.csv"',
     'OUT_CSV = pathlib.Path(DR.out("2026-09-07_cellchat_rerun/data")) / "A3_Tenm_Adgrl_pathway_R17.csv"   # R17: in the mirror, never the old folder'),
    ('OUT_FIG = ROOT / "Manuscript/Figures/figures_for_final/Fig05/fig5h_Tenm_Adgrl_focused"', 'OUT_FIG = None   # R17: --out required'),
    ('    OUT_FIG = pathlib.Path(_A.out)', '    OUT_FIG = pathlib.Path(drfig.panel(_A.out))'),
    ('note=("Figure 5C: ADGRL delta heatmaps', 'note=(f"R17 {DR.VARIANT} mirror. Figure 6c: ADGRL delta heatmaps'),
    ('    g_dp140 = g52 - g23\n',
     '    g_dp140 = g52 - g23\n'
     '    # R17: the new CellChat run scores 19 source types; source columns without any scored Tenm-Adgrl interaction in\n'
     '    # either genotype are left out, so the 6 pt tick labels do not overlap (the old panel drew 15 columns, 4 of them empty)\n'
     '    _keep = [j for j in range(len(sources)) if np.isfinite(g23[:, j]).any() or np.isfinite(g52[:, j]).any()]\n'
     '    print("source columns kept:", [sources[j] for j in _keep], "dropped (no scored pair):", [s for j, s in enumerate(sources) if j not in _keep])\n'
     '    sources = [sources[j] for j in _keep]; g23, g52, g_dp140 = g23[:, _keep], g52[:, _keep], g_dp140[:, _keep]\n'),
    ('axes[-1].set_xlabel("Pre-synaptic source", fontsize=6.5)', 'axes[-1].set_xlabel("Presynaptic source", fontsize=6.5)   # R23 (RV-58)'),   # R23 (2026-12-09)
    ('        ax.set_xticklabels(sources, rotation=90, fontsize=6)\n', '        ax.set_xticklabels(sources, rotation=90, fontsize=5)   # R24 (R-L2-38): adjacent rotated labels nearly touched; 5 pt and a narrower colour bar (wider columns)\n'),   # R24 (2026-12-10) R-L2-38
    ('    cbar = fig.colorbar(im, ax=axes, fraction=0.04, pad=0.02, shrink=0.5)', '    cbar = fig.colorbar(im, ax=axes, fraction=0.03, pad=0.015, shrink=0.5)'),   # R24 (2026-12-10) R-L2-38
    ('        ax.set_yticks(range(len(pairs))); ax.set_yticklabels(pairs, fontsize=6)\n', '        ax.set_yticks(range(len(pairs))); ax.set_yticklabels([p.replace("-", "→") for p in pairs], fontsize=6, style="italic")   # R24 (R-L2-29): gene symbols italic, pair separator as in 6b\n'),   # R24 (2026-12-10) R-L2-29
])

# M12b (analysis step needed by Figure 7c; not in run_local.py): G11b regulon-target overlap with the signature of the
# mirror, written to the mirror's results/LC/. The regulons are the fixed 192 (D3), read after the md5 check against L11.
# The step-0 comparison with the stored old tables runs in the replay mirrors only.
LCD = "2026-09-29_cellwise_primary/results/LC"
RECIPES["M12b_analysis_lc_target_overlap.py"] = (f"{CWP}/results/LC/analysis_lc_target_overlap.py", [
    ('OUT = ROOT / "Analysis/2026-09-29_cellwise_primary/results/LC"', f'OUT = Path(DR.out("{LCD}"))'),
    ('F6 = ROOT / "Analysis/2026-04-27_results_inventory/F6_SCENIC"', 'F6 = Path(DR.mirror("2026-04-27_results_inventory/F6_SCENIC"))'),
    ('F3 = ROOT / "Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"', 'F3 = DR.mirror(DS.F3)'),
    ('PB = ROOT / "Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"', 'PB = DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")'),
    ('TIERS = ROOT / "Analysis/2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv"', 'TIERS = DR.mirror("2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv")'),
    ('OLD136 = ROOT / "Analysis/2026-09-03_full_reaudit/audit/data/downstream_scenic_target_overlap.csv"',
     'OLD136 = DR.orig("2026-09-03_full_reaudit/audit/data/downstream_scenic_target_overlap.csv") if DS.replay() else None'),
    ('OLD50 = ROOT / "Analysis/2026-09-03_full_reaudit/K_pb_modules/scenic_overlap_pb50.csv"',
     'OLD50 = DR.mirror("2026-09-03_full_reaudit/K_pb_modules/scenic_overlap_pb50.csv") if DS.replay() else None'),
    ('assert len(f3) == 136 and (f3.dp140_effect == "DP140_loss_Down").sum() == 113',
     '_, NS = DS.signature()\nassert len(f3) == NS["called"] and (f3.dp140_effect == "DP140_loss_Down").sum() == NS["down"]'),
    ('EXPR = set(pb.loc[pb.baseMean >= 5, "gene"]); assert len(EXPR) == 7687, len(EXPR)',
     'EXPR = set(pb.loc[pb.baseMean >= 5, "gene"]); assert {g.upper() for g in EXPR} == DS.universe5(), (len(EXPR), len(DS.universe5()))'),
    ('PB50 = {sym2gene[g] for g in tiers.gene}; assert len(PB50) == 50',
     'PB50 = {sym2gene[g] for g in tiers.gene}; assert PB50 == DS.pb_sets(pb)[0], "pb_tiers.csv and the PB rule of the mirror differ"'),
    ('raw = pd.read_csv(F6 / "mouse_regulons.csv", skiprows=3, header=None)', 'raw = pd.read_csv(drfig.regulons_file(), skiprows=3, header=None)'),
    ('cand13 = sorted(limma.loc[limma["P.Value"] < 0.05, "TF"]); assert len(cand13) == 13',
     'cand13 = sorted(limma.loc[limma["P.Value"] < 0.05, "TF"]); print("candidates (limma nominal p<0.05):", len(cand13), cand13)\n'
     'assert set(cand13) == set(pd.read_csv(OUT / "G11a_regulon_cellwise_all.tsv", sep="\\t").query("candidate13").regulon.str.replace("(+)", "", regex=False)), "G11a candidates differ"'),
    ('old136 = pd.read_csv(OLD136); old50 = pd.read_csv(OLD50)\nrep = []',
     'old136 = pd.read_csv(OLD136) if OLD136 else pd.DataFrame(columns=["TF"]); old50 = pd.read_csv(OLD50) if OLD50 else pd.DataFrame(columns=["TF"])\nrep = []'),
    ('rep = pd.DataFrame(rep); rep.to_csv(OUT / "G11b_reproduction_check.tsv", sep="\\t", index=False, float_format="%.6g")\n'
     'log.append(f"reproduction: 136 TF-counted',
     'rep = pd.DataFrame(rep, columns=["check", "TF", "overlap", "match"] if not rep else None)\n'
     'if DS.replay(): rep.to_csv(OUT / "G11b_reproduction_check.tsv", sep="\\t", index=False, float_format="%.6g")\n'
     'else: print("[drsets] G11b step 0: reproduction of the stored old values NOT RUN in the", DR.VARIANT, "mirror")\n'
     'if DS.replay(): log.append(f"reproduction: 136 TF-counted'),
    ('assert rep.match.all()', 'assert rep.match.all() if DS.replay() else True'),
    ('# Are the 13 candidates enriched', '# Are the candidates enriched'),
])

# Figure 7a: regulon activity across nuclei (G11a of the mirror)
RECIPES["plot_v4_fig7a_regulon_cellwise.py"] = (f"{CWP}/plot_v4_fig7a_regulon_cellwise.py", [
    ('SRC = f"{ROOT}/Analysis/2026-09-29_cellwise_primary/results/LC/G11a_regulon_cellwise_all.tsv"', f'SRC = DR.mirror("{LCD}/G11a_regulon_cellwise_all.tsv")'),
    ('OUT = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels/v4_fig7a_regulon_cellwise"', 'OUT = drfig.panel("v4_fig7a_regulon_cellwise")'),
    ('assert len(d) == 192 and sig.sum() == 50 and down.sum() == 22 and up.sum() == 28 and cand.sum() == 13',
     'assert len(d) == 192; print("q<0.05:", int(sig.sum()), "lower", int(down.sum()), "higher", int(up.sum()), "candidates", int(cand.sum()))'),
    ('note=f"Figure 7A trial v4: 192 regulons,', 'note=f"Figure 7a (R17, {DR.VARIANT} mirror): 192 regulons,'),
    # stage 3 figure fixes (2026-10-22, verify_figures S2): Elk3 (the old mixed-model hit, not in the text) is no longer named;
    # the names follow a rule: Hivep2 and Zfp148 (followed in the text), every regulon at mixed-model (Wald) q<0.05 (Elk4 in
    # the main mirror), and the four with the smallest Wilcoxon q (Thrb, Hdac2, Zfp148, Hivep2). Bach2 (fifth) is dropped:
    # its leader line ran over the Satb2 point next to it, and it is not in the text.
    ('Named: Hivep2, Zfp148, Elk3 and the regulons with the smallest q.',
     'Named (stage 3 rule): Hivep2, Zfp148, the regulons at mixed-model q<0.05 and the four with the smallest Wilcoxon q.'),
    ('top = d[sig].sort_values("wilcox_q").name.head(5).tolist()\nNOTE = [g for g in ["Hivep2", "Zfp148", "Elk3"] if g not in top] + top',
     'top = d[sig].sort_values("wilcox_q").name.head(4).tolist()\n'
     'LMM = d[d.lmm_q_wald < 0.05].sort_values("lmm_q_wald").name.tolist(); print("mixed-model (Wald) q<0.05:", LMM)\n'
     'NOTE = list(dict.fromkeys([g for g in ["Hivep2", "Zfp148"] + LMM if g not in top] + top))'),
    # Zfp148 and Hdac2 sit 0.025 apart at the same height, and two leader lines from the right column ended on what looked
    # like one point (label_points was tried: it put each name on a neighbouring point). Zfp148 (the left one) is named above
    # its point from the left; Hdac2 from the column above its point and Hivep2 (just below Hdac2) from below, so each line
    # reaches its point from a different side. Elk4 is named beside its point, below the Fos point.
    ('L = lab[lab.X < 0].sort_values("Y"); R = lab[lab.X > 0].sort_values("Y")\n'
     'for sub, xt, ha, ys in [(L, -0.20, "left", np.linspace(8.5, 19.5, len(L))), (R, 0.40, "right", np.linspace(9.0, 12.5, len(R)))]:\n',
     'COLY = {"Thrb": 19.8, "Hdac2": 17.7, "Hivep2": 13.6}     # left column (x=-0.20), label height by name\n'
     'ABOVE = {"Zfp148": (-0.49, 18.5)}                         # named above-left of its point\n'
     'L = lab[(lab.X < 0) & ~lab.index.isin(list(ABOVE))].sort_values("Y"); R = lab[lab.X > 0].sort_values("Y")\n'
     'ys_L = [COLY.get(g, np.nan) for g in L.index]\n'
     'if any(np.isnan(ys_L)):   # a name outside COLY (another mirror): the even column of the first version\n'
     '    ys_L = np.linspace(8.5, 19.5, len(L))\n'
     'for g, (xt, yt) in ABOVE.items():\n'
     '    if g in lab.index:\n'
     '        ax.annotate(g, (lab.loc[g].X, lab.loc[g].Y), xytext=(xt, yt), textcoords="data", fontsize=6, style="italic", color="#555",\n'
     '                    ha="left", va="bottom", zorder=6, arrowprops=dict(LEAD, relpos=(0.25, 0)))\n'
     'for sub, xt, ha, ys in [(L, -0.20, "left", ys_L), (R, 0.40, "right", np.linspace(5.6, 9.1, len(R)))]:\n'),
    ('figprov.apply_arial()\n', ('figprov.apply_arial(); plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels\nimport sys as _sx; _sx.path.insert(0, "' + os.environ["DMD_ROOT"] + '/Manuscript/Figures/figures_for_final")\nfrom _pfmt import arial_mathtext as _amt; _amt()   # R22: before any draw, or mathtext keeps its DejaVu fonts cached\n')),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('ax.set_xlabel("Cohen\'s d over nuclei (mdx52 − mdx23)", fontsize=6.5)\n', '# R22 (R-L2-61, 2026-12-09): d in italic (Arial italic through the Arial-mapped mathtext set at the top); the\n# direction mdx52 − mdx23 stays in the label, and panel d states its own direction (mdx23 − mdx52)\nax.set_xlabel(r"Cohen\'s $\\mathit{d}$ over nuclei (mdx52 − mdx23)", fontsize=6.5)\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('ax.set_ylabel("−log10 q (Wilcoxon, BH)", fontsize=6.5)', 'ax.set_ylabel("−log10 q (Wilcoxon, BH)", fontsize=6.5, labelpad=2.5)   # R23 (RV-54): the title started 1.2 pt left of the page'),   # R23 (2026-12-09)
    ('ax.tick_params(labelsize=6); ax.set_yticks([0, 5, 10, 15, 20])', 'ax.tick_params(labelsize=6); ax.tick_params(axis="y", pad=2); ax.set_yticks([0, 5, 10, 15, 20])   # R23 (RV-54)'),   # R23 (2026-12-09)
    ('fontsize=6, style="italic", color="#555",', 'fontsize=6, style="normal", color="#555",', 2),   # R24 (2026-12-10) R-L2-29
])

# Figure 7c: candidate regulon targets in the signature (G11b of the mirror, made by M12b)
RECIPES["plot_v4_fig7b_targets_136.py"] = (f"{CWP}/plot_v4_fig7b_targets_136.py", [
    ('HERE = f"{ROOT}/Analysis/2026-09-29_cellwise_primary"', 'HERE = None'),
    ('OVL = f"{HERE}/results/LC/G11b_target_overlap_candidates13.tsv"', f'OVL = DR.mirror("{LCD}/G11b_target_overlap_candidates13.tsv")'),
    ('GEN = f"{HERE}/results/LC/G11b_overlap_genes_candidates13.tsv"', f'GEN = DR.mirror("{LCD}/G11b_overlap_genes_candidates13.tsv")'),
    ('MEM = f"{HERE}/results/LB1/g9_membership_136.tsv"', 'MEM = DR.mirror("2026-09-29_cellwise_primary/results/LB1/g9_membership_136.tsv")'),
    ('OUT = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels/v4_fig7b_targets_136"', 'OUT = drfig.panel("v4_fig7b_targets_136")\nNC = drfig.counts()'),
    ('assert len(ov) == 13 and ov.candidate13.all()',
     'assert ov.candidate13.all(); print("candidates:", len(ov))\n'
     '# R17: the highlighted regulon is Zfp148 when it is a candidate (old data); in the main mirror it is not (limma p crosses\n'
     '# 0.05, D1), and Hivep2, the regulon the text leads with under D1, is highlighted instead\n'
     'HL = "Zfp148" if "Zfp148" in set(ov.TF) else "Hivep2"; print("highlighted:", HL)'),
    ('hi = tf == "Zfp148"', 'hi = tf == HL'),
    ('label="TF regulon (Zfp148)")', 'label=f"TF regulon ({HL})")'),
    ('label="target in the 136 genes")', 'label=f"target in the {NC[\'cw_called\']} genes")'),
    ('ax.set_title("Candidate regulons and their targets among the 136 genes"', 'ax.set_title(f"Candidate regulons and their targets among the {NC[\'cw_called\']} genes"'),
    ('note="Figure 7B (trial v4): candidate regulon targets in the 136 cell-wise genes, TF removed "',
     'note=f"Figure 7c (R17, {DR.VARIANT} mirror): candidate regulon targets in the {NC[\'cw_called\']} cell-wise genes, highlighted {HL}, TF removed "'),
    ('            color="black", fontweight="bold", fontstyle="italic", zorder=6)', '            color="black", fontweight="bold", fontstyle="normal", zorder=6)   # R23 (RV-52): regulon names in roman, as in Supplementary Fig. 22 and the legend'),   # R23 (2026-12-09)
])

# Figure 7b (candidate-regulon heatmap) and Supplementary build key S21 (candidate regulons and their targets among the PB
# genes; the composite used the fixed-name Fig06/fig6a_master_regulators file, new name v4_s21_master_regulators). The
# Hivep2 per-mouse panel of this script is not drawn (Figure 7d comes from _F6_v4_fig7d_hivep2.py through the M12 hook).
RECIPES["_F6_panels_PB50.py"] = (f"{FF}/_F6_panels_PB50.py", [
    ('F6 = f"{RI}/F6_SCENIC"', 'F6 = DR.mirror("2026-04-27_results_inventory/F6_SCENIC")\nREGF = drfig.regulons_file()'),
    (('OUTD = "' + os.environ["DMD_ROOT"] + '/Manuscript/Figures/figures_for_final/Fig06"'), 'OUTD = None   # R17: panel folder only'),
    (('_tiers = pd.read_csv("' + os.environ["DMD_ROOT"] + '/Analysis/2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv")'),
     '_tiers = pd.read_csv(DR.mirror("2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv"))'),
    (('_pb = pd.read_csv("' + os.environ["DMD_ROOT"] + '/Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")'),
     '_pb = pd.read_csv(DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"))'),
    ('S136 = {_s2g[g] for g in _tiers.gene}   # name kept for minimal diff; this is the PB50 set',
     'S136 = {_s2g[g] for g in _tiers.gene}   # name kept for minimal diff; this is the PB set\nassert S136 == DS.pb_sets(_pb)[0]; NPB = len(S136)'),
    ('raw = pd.read_csv(f"{F6}/mouse_regulons.csv", skiprows=3, header=None)', 'raw = pd.read_csv(REGF, skiprows=3, header=None)'),
    (('_INPUTS = [f"{F6}/mouse_regulons.csv", f"{F6}/F6C_per_mouse_AUC.csv", "' + os.environ["DMD_ROOT"] + '/Analysis/2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv",\n') +
     + ('           "' + os.environ["DMD_ROOT"] + '/Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv",'),
     '_INPUTS = [REGF, f"{F6}/F6C_per_mouse_AUC.csv", DR.mirror("2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv"),\n'
     '           DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"),'),
    ('A = pd.DataFrame(rows).sort_values(["n_ov", "n_sfari"], ascending=True).reset_index(drop=True)',
     'A = pd.DataFrame(rows).sort_values(["n_ov", "n_sfari"], ascending=True).reset_index(drop=True)\n'
     '# R17: Zfp148 is highlighted when it is a candidate (old data); otherwise Hivep2 (D1), as in Figure 7c\n'
     'HL = "Zfp148" if "Zfp148" in set(A.TF) else "Hivep2"; print("highlighted:", HL)'),
    ('    hi = tf in ("Zfp148",)', '    hi = tf == HL'),
    ('label="TF regulon (Zfp148)")', 'label=f"TF regulon ({HL})")'),
    ('label="target in the 50-gene pseudo-bulk set")', 'label=f"target in the {NPB}-gene pseudo-bulk set")'),
    ('ax.set_title(f"Candidate regulons and their targets among the 50 pseudo-bulk genes", fontsize=7)',
     'ax.set_title(f"Candidate regulons and their targets among the {NPB} pseudo-bulk genes", fontsize=7)'),
    ('figprov.save_figure(fig, f"{OUTD}/fig6a_master_regulators", inputs=_INPUTS, script=__file__, savefig_kwargs={"bbox_inches": None}, note="Figure 7B candidate regulons and their targets among the 50 pseudo-bulk genes")',
     'figprov.save_figure(fig, drfig.panel("v4_s21_master_regulators"), inputs=_INPUTS, script=__file__, savefig_kwargs={"bbox_inches": None}, note=f"R17 {DR.VARIANT} mirror. Supplementary build key S21: candidate regulons and their targets among the {NPB} pseudo-bulk genes; highlighted {HL}; figsize {fig.get_size_inches().tolist()}")'),
    ('figprov.save_figure(fig, f"{OUTD}/fig6b_hivep2_per_mouse", inputs=_INPUTS, script=__file__, savefig_kwargs={"bbox_inches": None}, note="Figure 7C Hivep2 regulon AUCell per mouse by genotype")',
     'pass   # R17: not saved; Figure 7d is drawn by _F6_v4_fig7d_hivep2.py (M12 hook)'),
    ('print("wrote fig6b_hivep2_per_mouse")', 'print("Hivep2 per-mouse panel not saved (Figure 7d has its own script)")'),
    ('figprov.save_figure(fig, (_HA.heatmap_out or f"{OUTD}/fig6c_regulon_heatmap"),', 'figprov.save_figure(fig, drfig.panel(_HA.heatmap_out or "v4_fig7b_regulon_heatmap"),'),
    ('f"Figure 7B (trial v4) per-mouse AUCell activity', 'f"Figure 7b (R17, {DR.VARIANT} mirror) per-mouse AUCell activity'),
    ('ax.set_title(f"Candidate regulons and their targets among the {NPB} pseudo-bulk genes", fontsize=7)\nax.axis("off")',
     'ax.set_title(f"Candidate regulons and their targets among the {NPB} pseudo-bulk genes", fontsize=7)\nax.set_xticks([]); ax.set_yticks([])   # R17: hidden ticks sat under the legend in the layout check (as in Figure 7c)\nax.axis("off")'),
    ('ax.set_ylim(-0.75, 1.5); ax.set_xlim(-0.08, 1.08)',
     'if HL not in tf_with:   # R17: the highlighted regulon has no target in the PB set, so it is not drawn and not in the key\n'
     '    leg = leg[1:]; leg[0].set_label("TF regulon"); print(f"{HL} has no PB target: no highlighted node")\n'
     'ax.set_ylim(-0.75, 1.5); ax.set_xlim(-0.08, 1.08)'),
    ('            color="black", fontweight="bold", fontstyle="italic", zorder=6)', '            color="black", fontweight="bold", fontstyle="normal", zorder=6)   # R22 (R-L2-81): regulon names in roman, as in the legend and Fig. 7 (italics are for the gene)'),   # R22 (2026-12-09)
    ('ax.set_yticklabels([r.replace("(+)", "") for r in reg_order], fontsize=6, fontstyle="italic")', 'ax.set_yticklabels([r.replace("(+)", "") for r in reg_order], fontsize=6, fontstyle="normal")   # R24 (R-L2-29): regulon names roman'),   # R24 (2026-12-10) R-L2-29
    ('ax.set_title(f"Per-mouse AUCell activity of the {len(reg_order)} candidate regulons (row z-score)", fontsize=7, pad=10)', 'ax.set_title(f"Per-animal mean AUCell activity of the {len(reg_order)} candidate regulons (row z score)", fontsize=7, pad=12)   # R24 (R-L2-33): 2 pt more between title and genotype bar; R-L7-03 wording (per-animal mean of nucleus AUCell, z score)'),   # R24 (2026-12-10) R-L2-33, R-L7-03
    ('cb.set_label("row z-score", fontsize=6.5)', 'cb.set_label("row z score", fontsize=6.5)'),   # R24 (2026-12-10) R-L7-03
])

SRV = "2026-09-29_cellwise_primary/results/server"

# Supplementary build key S10A: PN_L6_Htr2c nuclei per animal (L01 counts of the mirror)
RECIPES["_S3F_per_mouse_pn_counts.py"] = (f"{FF}/_S3F_per_mouse_pn_counts.py", [
    ('SRC = f"{ROOT}/Analysis/2026-04-27_results_inventory/S4_scCODA/S4_PN_L6_Htr2c_per_mouse_counts.csv"',
     'SRC = DR.mirror("2026-04-27_results_inventory/S4_scCODA/S4_PN_L6_Htr2c_per_mouse_counts.csv")'),
    ('OUT = f"{ROOT}/Manuscript/Figures/figures_for_final/SupFig04/sfig4_per_mouse_pn_counts"', 'OUT = "v4_s10a_per_mouse_pn_counts"'),
    ('A_ = ap.parse_args()', 'A_ = ap.parse_args(); A_.out = drfig.panel(A_.out)'),
    ('note=f"Figure S3F per-animal PN_L6_Htr2c counts;', 'note=f"R17 {DR.VARIANT} mirror. Supplementary build key S10A per-animal PN_L6_Htr2c counts (total {sum(sum(v) for v in by.values()):,});'),
    ('ax.set_title(f"Per-animal cell number (total above)', 'ax.set_title(f"Nuclei per animal (total above)'),   # R22 (2026-12-09)
])

# Supplementary build key S10B: cell-wise vs-WT volcanos
RECIPES["plot_v4_s10c_cw_vsWT_volcanos.py"] = (f"{CWP}/plot_v4_s10c_cw_vsWT_volcanos.py", [
    ('S = f"{ROOT}/Analysis/2026-09-29_cellwise_primary/results/server"', f'S = DR.mirror("{SRV}")'),
    ('CANON = f"{ROOT}/Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"', 'CANON = DR.mirror(DS.F3)'),
    ('OUT = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels/v4_s10c_cw_vsWT_volcanos"', 'OUT = drfig.panel("v4_s10c_cw_vsWT_volcanos")'),
    ('    OUT = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels/" + sys.argv[sys.argv.index("--out") + 1]',
     '    OUT = drfig.panel(sys.argv[sys.argv.index("--out") + 1])'),
    ('assert len(SET136) == 136', 'assert len(SET136) == drfig.counts()["cw_called"]'),
    ('label=f"in the 136 ({int(d.in136.sum())})")', 'label=f"in the {len(SET136)} ({int(d.in136.sum())})")'),
    ('note=f"Figure S10C trial v4: cell-wise vs-WT volcanos, 136 definition colored, 136 members edged;',
     'note=f"R17 {DR.VARIANT} mirror. Supplementary build key S10B: cell-wise vs-WT volcanos, signature definition colored, {len(SET136)} members edged;'),
    # stage 3 figure fixes (2026-10-22, verify_figures S9): the dotted x = +/-0.25 lines ran through the legend text; the legends
    # get an opaque white background (no data lie under them)
    ('ax.legend(loc="upper right", frameon=False, fontsize=6.0, handletextpad=0.2, borderaxespad=0.1, labelspacing=0.25, handlelength=0.8)',
     'ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="none", framealpha=1, borderpad=0.15, fontsize=6.0, handletextpad=0.2, borderaxespad=0.1, labelspacing=0.25, handlelength=0.8)'),
    ('plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})', 'plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "axes.unicode_minus": True})   # R22 (R-L2-62): U+2212 in tick labels'),   # R22 (2026-12-09)
    ('ymax = 0; summ = []', 'ymax = 0; summ = []; LIMS = []'),   # R22 (2026-12-09)
    ('    lim = np.abs(X).max() * 1.05\n    ax.set_xlim(-lim, lim)\n', '    lim = np.abs(X).max() * 1.05; LIMS.append(lim)\n'),   # R22 (2026-12-09)
    ('ax0.set_ylim(-0.03 * ymax * 1.08, ymax * 1.08)\n', 'ax0.set_ylim(-0.03 * ymax * 1.08, ymax * 1.08)\nfor ax in (ax0, ax1): ax.set_xlim(-max(LIMS), max(LIMS))   # R22 (R-L2-70): the two volcanos share one x range\n'),   # R22 (2026-12-09)
])

# Supplementary build key S10C: overlap of the three cell-wise contrasts
RECIPES["plot_v4_s10e_cw_3set.py"] = (f"{CWP}/plot_v4_s10e_cw_3set.py", [
    ('S = f"{ROOT}/Analysis/2026-09-29_cellwise_primary/results/server"', f'S = DR.mirror("{SRV}")'),
    ('CANON = f"{ROOT}/Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"', 'CANON = DR.mirror(DS.F3)'),
    ('OUT = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels/v4_s10e_cw_3set"', 'OUT = drfig.panel("v4_s10e_cw_3set")'),
    ('assert [len(s) for s in sets] == [270, 122, 136]', 'print("set sizes (mdx52 vs WT, mdx23 vs WT, mdx23 vs mdx52):", [len(s) for s in sets])'),
    ('note=f"Figure S10E trial v4: overlap of cell-wise calls, sizes 270/122/136;',
     'note=f"R17 {DR.VARIANT} mirror. Supplementary build key S10C: overlap of cell-wise calls, sizes {\'/\'.join(str(len(s)) for s in sets)};'),
])

# shared frame of the same-format pair S10D / S11A
RECIPES["plot_pair_log2fc.py"] = (f"{CWP}/plot_pair_log2fc.py", [
    ('S = f"{ROOT}/Analysis/2026-09-29_cellwise_primary/results/server"', f'S = DR.mirror("{SRV}")'),
    ('PB = f"{ROOT}/Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"', 'PB = DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")'),
    ('CANON = f"{ROOT}/Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"', 'CANON = DR.mirror(DS.F3)'),
    ('    assert len(genes) == 136', '    assert len(genes) == DS.signature()[1]["called"]'),
])

# Supplementary build key S10D: cell-wise vs pseudo-bulk log2FC of the signature
RECIPES["plot_v4_s10d_cw_vs_pb_log2fc.py"] = (f"{CWP}/plot_v4_s10d_cw_vs_pb_log2fc.py", [
    ('CW = f"{ROOT}/Analysis/2026-09-29_cellwise_primary/results/server/cw_full_mdx23_vs_mdx52.csv"', f'CW = DR.mirror("{SRV}/cw_full_mdx23_vs_mdx52.csv")'),
    ('PB = f"{ROOT}/Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"', 'PB = DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")'),
    ('CANON = f"{ROOT}/Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"', 'CANON = DR.mirror(DS.F3)'),
    ('OUT = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels/v4_s10d_cw_vs_pb_log2fc"', 'OUT = drfig.panel("v4_s10d_cw_vs_pb_log2fc")'),
    ('assert len(canon) == 136', 'N = len(canon); assert N == DS.signature()[1]["called"]'),
    ('assert df.pbsig.sum() == 40\n', 'print("pseudo-bulk padj<0.05:", int(df.pbsig.sum()))\n'),
    ('ax.set_title("136 genes, PN_L6_Htr2c", fontsize=7)', 'ax.set_title(f"{N} genes, PN_L6_Htr2c", fontsize=7)'),
    ('note = (f"Figure S10D trial v4: 136 genes, cell-wise vs PB log2FC (mdx52 vs mdx23); Spearman rho={rho:.4f} "\n'
     '        f"(p={p_rho:.2e}, n=136); Down-113 rho={rho_d:.4f}; Up-23 rho={rho_u:.4f}; same sign {same_sign}/136;',
     'note = (f"R17 {DR.VARIANT} mirror. Supplementary build key S10D: {N} genes, cell-wise vs PB log2FC (mdx52 vs mdx23); Spearman rho={rho:.4f} "\n'
     '        f"(p={p_rho:.2e}, n={N}); Down rho={rho_d:.4f}; Up rho={rho_u:.4f}; same sign {same_sign}/{N};'),
    ('figprov.apply_arial()\n', 'figprov.apply_arial()\nplt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels\n'),   # R22 (2026-12-09)
])

# Supplementary build key S10E: leave-one-animal-out re-runs
RECIPES["plot_v4_s10f_cw_loo.py"] = (f"{CWP}/plot_v4_s10f_cw_loo.py", [
    ('S = f"{ROOT}/Analysis/2026-09-29_cellwise_primary/results/server"', f'S = DR.mirror("{SRV}")\nNC = drfig.counts(); N = NC["cw_called"]'),
    ('OUT = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels/v4_s10f_cw_loo"', 'OUT = drfig.panel("v4_s10f_cw_loo")'),
    ('assert (chk.n == 136).all()', 'assert (chk.n == N).all()'),
    ('label="Down-113 kept")', 'label=f"Down-{NC[\'cw_down\']} kept")'),
    ('label="Up-23 kept")', 'label=f"Up-{NC[\'cw_up\']} kept")'),
    ('ax.set_xlim(0, 142)', 'ax.set_xlim(0, N * 142 / 136)   # R17: same margin beyond the set size as before (142 for 136)'),
    ('ax.set_xticks([0, 20, 40, 60, 80, 100, 120, 136])', 'ax.set_xticks([t for t in range(0, N, 20) if N - t >= 10] + [N])'),
    ('ax.set_xlabel("genes of the 136", fontsize=6.5)', 'ax.set_xlabel(f"genes of the {N}", fontsize=6.5)'),
    ('ax.set_title("136 genes, cell-wise re-run with one animal left out", fontsize=7)', 'ax.set_title(f"{N} genes, cell-wise re-run with one animal left out", fontsize=7)'),
    ('note = (f"Figure S10F trial v4: LOO x8 cell-wise;', 'note = (f"R17 {DR.VARIANT} mirror. Supplementary build key S10E: LOO x8 cell-wise;'),
    ('/136; genes kept in 8/8 runs', '/{N}; genes kept in 8/8 runs'),
    # stage 3 figure fixes (2026-10-22, verify_figures N5): the bars count the genes called again in the run without the animal;
    # 'kept' read like the 'log2FC sign kept' tick
    ('label=f"Down-{NC[\'cw_down\']} kept")', 'label=f"Down-{NC[\'cw_down\']} called again")'),
    ('label=f"Up-{NC[\'cw_up\']} kept")', 'label=f"Up-{NC[\'cw_up\']} called again")'),
])

# Supplementary build key S10F: cell-wise DE genes per cell type
RECIPES["plot_v4_s10b_celltype_landscape.py"] = (f"{CWP}/plot_v4_s10b_celltype_landscape.py", [
    ('HERE = f"{ROOT}/Analysis/2026-09-29_cellwise_primary"', 'HERE = None'),
    ('CSV = f"{HERE}/results/server/cw_by_celltype_overlap.csv"', f'CSV = DR.mirror("{SRV}/cw_by_celltype_overlap.csv")\nN = drfig.counts()["cw_called"]'),
    ('OUT = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels/v4_s10b_celltype_landscape"', 'OUT = drfig.panel("v4_s10b_celltype_landscape")'),
    ('    OUT = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels/" + sys.argv[sys.argv.index("--out") + 1]',
     '    OUT = drfig.panel(sys.argv[sys.argv.index("--out") + 1])'),
    ('assert len(ct) == 19 and int(ct.loc[ct.cell_type == "PN_L6_Htr2c", "n_DE"].iloc[0]) == 136',
     'assert int(ct.loc[ct.cell_type == "PN_L6_Htr2c", "n_DE"].iloc[0]) == N; print("cell types with DE genes:", len(ct))'),
    ('labs = ["PN_L6_Htr2c (the 136)", "other excitatory PN", "non-PN", "same direction as the 136"]',
     'labs = [f"PN_L6_Htr2c (the {N})", "other excitatory PN", "non-PN", f"same direction as the {N}"]'),
    ('note="Figure S10B (trial v4): cell-wise DE genes per cell type (SV4), same-direction overlap "\n'
     '                         "with the 136 darker,',
     'note=f"R17 {DR.VARIANT} mirror. Supplementary build key S10F: cell-wise DE genes per cell type (SV4), {len(ct)} types, same-direction overlap "\n'
     '                         f"with the {N} darker,'),
])

# Supplementary build key S11A: negative binomial mixed model on the signature (same-format pair of S10D)
RECIPES["plot_v4_s11d_mixed_model.py"] = (f"{CWP}/plot_v4_s11d_mixed_model.py", [
    ('S = f"{ROOT}/Analysis/2026-09-29_cellwise_primary/results/server"', f'S = DR.mirror("{SRV}")\nNC = drfig.counts(); N = NC["cw_called"]'),
    ('OUT = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels/v4_s11d_mixed_model"', 'OUT = drfig.panel("v4_s11d_mixed_model")'),
    ('assert len(mm) == 136 and', 'assert len(mm) == N and'),
    ('assert (n_sig_d, n_sig_u) == (95, 22) and df.nc.sum() == 1', 'print("q<0.05 Down/Up:", n_sig_d, n_sig_u, "not converged:", int(df.nc.sum()), list(df.index[df.nc]))'),
    ('ax.set_title("136 genes, animal as random effect", fontsize=7)', 'ax.set_title(f"{N} genes, animal as random effect", fontsize=7)'),
    ('note = (f"Figure S11D trial v4: nebula NBGMM on the 136, mdx23 vs mdx52; q<0.05 (BH within 136) Down {n_sig_d}/113, Up {n_sig_u}/23, "\n'
     '        f"total {n_sig_d + n_sig_u}/136; not converged {list(herc.index)} (q={float(herc.q.iloc[0]):.3g}); same sign cell-wise vs nebula {same_sign}/136; "',
     'note = (f"R17 {DR.VARIANT} mirror. Supplementary build key S11A: nebula NBGMM on the {N}, mdx23 vs mdx52; q<0.05 (BH within the set) Down {n_sig_d}/{NC[\'cw_down\']}, Up {n_sig_u}/{NC[\'cw_up\']}, "\n'
     '        f"total {n_sig_d + n_sig_u}/{N}; not converged {list(herc.index)}; same sign cell-wise vs nebula {same_sign}/{N}; "'),
    ('figprov.apply_arial()\n', 'figprov.apply_arial()\nplt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels\n'),   # R22 (2026-12-09)
])

# Supplementary build key S11B-D: edgeR-QLF, NEBULA convergence, fgsea on the 12-animal three-level design (L04 of the
# mirror). The composite used the fixed-name SupFig12/sfig12_de_A-C files; new v4 names v4_s11b/c/d_*.
RECIPES["_S12_de_method_sensitivity.py"] = (f"{FF}/_S12_de_method_sensitivity.py", [
    ('PA = f"{ROOT}/Analysis/2026-06-19_additional_9_analyses/passA"', 'PA = DR.mirror("2026-06-19_additional_9_analyses/passA")\nN = drfig.counts()["cw_called"]'),
    ('OUT = f"{ROOT}/Manuscript/Figures/figures_for_final/SupFig12/sfig12_de_method_sensitivity"\nos.makedirs(os.path.dirname(OUT), exist_ok=True)',
     'OUT = "v4_s11_de_method_sensitivity"   # R17: panel folder only'),
    ('FS = tuple(A_.figsize); OUT = A_.out', 'FS = tuple(A_.figsize); OUT = drfig.panel(A_.out)'),
    ('inset = [r for r in sig if r["in_set136"] == "TRUE"]', 'inset = [r for r in sig if r["in_new_signature"] == "TRUE"]   # R17: the signature of the mirror'),
    ('labs = ["tested", "FDR<0.05\\n|log2FC|>0.25", "also in the\\n136-gene set"]', 'labs = ["tested", "FDR<0.05\\n|log2FC|>0.25", f"also in the\\n{N}-gene set"]'),
    ('note="Figure S12. Replaces three outcome claims that STAR Methods carried without saved "\n'
     '         "output. Analyses run on ncnp-linux 2026-09-01 from seurat_object_withCelltype.rds.")',
     'note=f"R17 {DR.VARIANT} mirror. Supplementary build key S11 panel {A_.panel}: edgeR-QLF, NEBULA and fgsea of L04 "\n'
     '         "(12 animals, three-level design) on the analysis object of stage 1b.")'),
    ('print(f"A: {len(a1)} tested, {len(sig)} significant, {len(inset)} in the 136-gene set")',
     'print(f"A: {len(a1)} tested, {len(sig)} significant, {len(inset)} in the {N}-gene set; significant genes: {[r[\'gene\'] for r in sig]}")'),
    ('          fontsize=6, frameon=False, loc="upper center", handlelength=1.0, borderaxespad=0.2)',
     '          fontsize=6, frameon=False, loc=("upper left" if vals[-1] == max(vals) else "upper center"), handlelength=1.0, borderaxespad=0.2)   # R17: with nearly all genes converged the tallest bar is the last one, under the centred key'),
    ('ax.set_title(f"NEBULA convergence\\n{nfail:,} of {len(a2):,} genes fail ({100*nfail/len(a2):.1f}%)",',
     '_pct = 100 * nfail / len(a2); _pct = f"{_pct:.1f}" if _pct >= 0.1 or nfail == 0 else f"{_pct:.2f}"   # R17: 3 of 9,109 read 0.0%\n'
     'ax.set_title(f"NEBULA convergence\\n{nfail:,} of {len(a2):,} genes fail ({_pct}%)",'),
    ('figprov.apply_arial()\n', 'figprov.apply_arial()\nplt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels\n'),   # R22 (2026-12-09)
    ('ax.set_xticklabels(labs, fontsize=6); ax.tick_params(labelsize=6)\nfor i, v in enumerate(bars):', 'ax.set_xticklabels(labs, fontsize=6); ax.tick_params(labelsize=6)\nax.set_ylim(1, max(bars) * 3)   # R22 (R-L2-73): the bars start at 1 gene, so their heights are log counts\nfor i, v in enumerate(bars):'),   # R22 (2026-12-09)
])

# Supplementary build key S12A-B: covariate sensitivity of the Down module (G3b of the mirror)
RECIPES["plot_s12a_cw_qc_corr.py"] = (f"{CWP}/plot_s12a_cw_qc_corr.py", [
    ('SETS = ["CW_Down113", "CW_Up23", "PB_Down31"]; SL = ["Down-113", "Up-23", "Down-31\\n(animal-level)"]',
     'SETS = [DS.mod(s) for s in ["CW_Down113", "CW_Up23", "PB_Down31"]]; SL = [f"Down-{NC[\'cw_down\']}", f"Up-{NC[\'cw_up\']}", f"Down-{NC[\'pb_down\']}\\n(animal-level)"]'),
    ('n = int(t[(t.set == "CW_Down113") & (t.covariate == "log_nCount")].n_cells.iloc[0]); assert n == 3482',
     'n = int(t[(t.set == SETS[0]) & (t.covariate == "log_nCount")].n_cells.iloc[0]); assert n == NC["pn"]'),
    ('f"S12A per-cell module-covariate correlations;', 'f"R17 {DR.VARIANT} mirror. S12A per-cell module-covariate correlations (n={n:,});'),
    ('CL = ["log10 UMI", "mito %", "IEG score"]', 'CL = ["log10 UMI", "mitochondrial\\nfraction", "IEG score"]   # R22 (R-L2-74): the legend term'),   # R22 (2026-12-09)
])
RECIPES["plot_s12b_cw_qc_models.py"] = (f"{CWP}/plot_s12b_cw_qc_models.py", [
    ('m = m[m.set == "CW_Down113"]', 'm = m[m.set == DS.mod("CW_Down113")]'),
    ('ax.set_title("Dp140-loss step of the Down-113 module", fontsize=7, loc="left")', 'ax.set_title(f"Dp140-loss step of the Down-{NC[\'cw_down\']} module", fontsize=7, loc="left")'),
    ('f"S12B CW Down-113 covariate models;', 'f"R17 {DR.VARIANT} mirror. S12B CW Down-{NC[\'cw_down\']} covariate models;'),
    ('ax.set_xticklabels(["unadjusted", "adjusted for\\nlog10 UMI, mito, IEG"], fontsize=6.5)', 'ax.set_xticklabels(["unadjusted", "adjusted for log10 UMI,\\nmitochondrial fraction, IEG"], fontsize=6.5)   # R22 (R-L2-74)'),   # R22 (2026-12-09)
])

# Supplementary build key S13A: overlap with the Velmeshev HTR2C+ ASD DEGs (LB1 of the mirror)
RECIPES["plot_v4_s13a_overlap_136.py"] = (f"{CWP}/plot_v4_s13a_overlap_136.py", [
    ('HERE = f"{ROOT}/Analysis/2026-09-29_cellwise_primary"', 'HERE = None'),
    ('OVL = f"{HERE}/results/LB1/vel_overlap.tsv"', 'OVL = DR.mirror("2026-09-29_cellwise_primary/results/LB1/vel_overlap.tsv")'),
    ('GEN = f"{HERE}/results/LB1/vel_overlap_genes.tsv"', 'GEN = DR.mirror("2026-09-29_cellwise_primary/results/LB1/vel_overlap_genes.tsv")'),
    ('OUT = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels/v4_s13a_overlap_136"', 'OUT = drfig.panel("v4_s13a_overlap_136")\nQ = DS.label("all136")'),
    ('r = ov[(ov["query"] == "all136") & (ov["membership_key"] == "HGNC_ID")].iloc[0]', 'r = ov[(ov["query"] == Q) & (ov["membership_key"] == "HGNC_ID")].iloc[0]'),
    ('gn = gn[gn["query"] == "all136"]', 'gn = gn[gn["query"] == Q]'),
    ('assert k == len(hits) == 2', 'assert k == len(hits); print("hits:", hits)'),
    ('note="Figure S13A (trial v4): 136 cell-wise genes vs Velmeshev HTR2C+ ASD DEGs (MGI strict, N=7,687)")',
     'note=f"R17 {DR.VARIANT} mirror. Supplementary build key S13A: {int(r.n)} cell-wise genes vs Velmeshev HTR2C+ ASD DEGs (MGI strict, N={int(r.N):,}), overlap {k}")'),
    ('axA.set_ylabel("overlap with Velmeshev HTR2C+ ASD DEGs", fontsize=6.5)', 'axA.set_ylabel("genes in the overlap", fontsize=6.5)   # R22 (R-L2-31, R-L2-54)'),   # R22 (2026-12-09)
    ('axA.set_title("Overlap with Velmeshev HTR2C+ ASD DEGs", fontsize=7, loc="left")', ('import sys as _sy; _sy.path.insert(0, "' + os.environ["DMD_ROOT"] + '/Manuscript/Figures/figures_for_final"); from _pfmt import arial_mathtext; arial_mathtext(); import matplotlib as _mpl; _mpl.rcParams["mathtext.sf"] = "Arial:italic"   # \\mathsf = italic Arial with italic digits\naxA.set_title(r"Overlap with Velmeshev $\\mathsf{HTR2C}$+ sub-cluster ASD DEGs", fontsize=7, loc="left")   # R22 (R-L2-31, R-L2-54): the sub-cluster named, gene symbol in italics (Arial-mapped mathtext)\naxA.title.set_math_fontfamily("custom"); axA._left_title.set_math_fontfamily("custom")')),   # R22 (2026-12-09)
    ('axA.set_ylabel("genes in the overlap", fontsize=6.5)   # R22 (R-L2-31, R-L2-54); axA.tick_params(labelsize=6.5)', 'axA.set_ylabel("genes in the overlap", fontsize=6.5, labelpad=2.5); axA.tick_params(labelsize=6.5); axA.tick_params(axis="y", pad=2)   # R22 (R-L2-31, R-L2-54); R23 (left edge): the R22 comment had swallowed the tick_params call (tick labels 8 pt, title at -0.01 pt); 6.5 pt restored, pads as Fig. 4a'),   # R23 (2026-12-09)
])

# Supplementary build key S13B: Down module per Velmeshev donor (G6 rescored with the new sets, D3)
RECIPES["plot_s13b_cw_down113_donor.py"] = (f"{CWP}/plot_s13b_cw_down113_donor.py", [
    ('d = d[d.set == "CW_Down113"]', 'd = d[d.set == DS.mod("CW_Down113")]; SETN = f"Down-{NC[\'cw_down\']}"'),
    ('.set_index("set").loc["CW_Down113"]', '.set_index("set").loc[DS.mod("CW_Down113")]'),
    ('ax.set_ylabel("Down-113 module\\n(HTR2C+ L5/6 neurons, per donor)"', 'ax.set_ylabel(f"{SETN} module\\n(HTR2C+ L5/6 neurons, per donor)"'),
    ('ax.set_title(f"Down-113 module by donor group\\n', 'ax.set_title(f"{SETN} module by donor group\\n'),
    ('f"S13B CW Down-113 per donor;', 'f"R17 {DR.VARIANT} mirror. S13B CW {SETN} per donor;'),
    ('ax.set_ylabel(f"{SETN} module\\n(HTR2C+ L5/6 neurons, per donor)", fontsize=6.5)', ('import sys as _sy; _sy.path.insert(0, "' + os.environ["DMD_ROOT"] + '/Manuscript/Figures/figures_for_final"); from _pfmt import arial_mathtext; arial_mathtext(); import matplotlib as _mpl; _mpl.rcParams["mathtext.sf"] = "Arial:italic"   # \\mathsf = italic Arial with italic digits (\\mathit sets digits upright); R22 (R-L2-31, R-L2-54): the 975 HTR2C-expressing nuclei of all sub-clusters, named apart from the HTR2C+ sub-cluster of (a)\nax.set_ylabel(f"{SETN} module\\n($\\\\mathsf{{HTR2C}}$-expressing L5/6, per donor)", fontsize=6.5); ax.yaxis.label.set_math_fontfamily("custom")')),   # R22 (2026-12-09)
])

# Supplementary build key S14A-B: hypergeometric overlaps and the expression-matched null (M07 of the mirror). The
# composite used the fixed-name Fig04/sfig_enr_A/B files; new v4 names v4_s14a_enrichment, v4_s14b_matched_null.
RECIPES["_C1_enrichment_sensitivity.py"] = (f"{FF}/_C1_enrichment_sensitivity.py", [
    (('MGI = "' + os.environ["DMD_ROOT"] + '/Analysis/2026-09-24_mgi_strict_orthology/results"'),
     'MGI = DR.mirror("2026-09-24_mgi_strict_orthology/results")\nif A_.mode != "strict_keepU": raise SystemExit("R17 copy: --mode strict_keepU only (the uppercase mode writes to the original folder)")'),
    ('CW_CSV = f"{RI}/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"', 'CW_CSV = DR.mirror(DS.F3)'),
    (('PB_CSV = ("' + os.environ["DMD_ROOT"] + '/Analysis/"\n          "2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")'),
     'PB_CSV = DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")'),
    (('EXPRESSED = set(l.strip() for l in open("' + os.environ["DMD_ROOT"] + '/Analysis/2026-09-03_full_reaudit/B_expressed_universe/expressed_universe_baseMean5.txt") if l.strip())'),
     'EXPRESSED = DS.universe5()'),
    (('MATCHED = "' + os.environ["DMD_ROOT"] + '/Analysis/2026-09-03_full_reaudit/B_expressed_universe/expression_matched_null.csv"'),
     'MATCHED = None   # R17: uppercase mode only (refused in this copy)'),
    ('A_.out = A_.out or FIG_PDF[:-4]', 'A_.out = drfig.panel(A_.out)'),
    ('    qn = {"cellwise136": "136_cellwise_all", "PB50": "PBcore_padj05_all"};',
     '    qn = {DS.label("cellwise136"): "136_cellwise_all", DS.label("PB50"): "PBcore_padj05_all"};'),
    ('n_pb_sig = int(h.loc[h["query"] == "PB50", "n"].iloc[0])', 'n_pb_sig = int(h.loc[h["query"] == DS.label("PB50"), "n"].iloc[0]); NCW = int(h.loc[h["query"] == DS.label("cellwise136"), "n"].iloc[0])'),
    ('assert len(nl) == 4 and (nl["n_query"] == 136).all(), nl', 'assert len(nl) == 4 and (nl["n_query"] == NCW).all(), nl'),
    ('# grouped bars: -log10(p)', 'LAB_CW = f"{NCW}-gene cell-wise (all)"; LAB_PB = f"{n_pb_sig}-gene pseudo-bulk set (padj<0.05)"   # R17: sizes of the mirror\n# grouped bars: -log10(p)'),
    ('"136-gene cell-wise (all)"', 'LAB_CW', 2),
    ('"50-gene pseudo-bulk set (padj<0.05)"', 'LAB_PB', 2),
    ('ax.set_title(f"136-gene cell-wise vs {n_pb_sig}-gene pseudo-bulk set (fold labeled)"', 'ax.set_title(f"{NCW}-gene cell-wise vs {n_pb_sig}-gene pseudo-bulk set (fold labeled)"'),
    ('label="136-gene set (observed)")', 'label=f"{NCW}-gene set (observed)")'),
    ('ax2.set_ylabel("genes of the 136 annotated to the resource", fontsize=6.5)', 'ax2.set_ylabel(f"genes of the {NCW} annotated to the resource", fontsize=6.5)'),
    ('ax2.set_title("136 vs expression-matched random sets (20 bins; fold, empirical p)"', 'ax2.set_title(f"{NCW} vs expression-matched random sets (20 bins; fold, empirical p)"'),
    ('note=f"Figure S17 cell-wise sensitivity of gene-set overlaps; mode {A_.mode}"', 'note=f"R17 {DR.VARIANT} mirror. Supplementary build key S14{A_.panel}: cell-wise sensitivity of gene-set overlaps; mode {A_.mode}"'),
    # stage 3 figure fixes (2026-10-22, verify_figures N6): the dashed p=0.05 line ran through the '1.97x' label (the bar ends just
    # below the line); after the y range is set, a fold label that the line crosses is moved to just above the line
    ('        ax.text(b.get_x() + b.get_width() / 2, b.get_height(),\n                f"{fo:.2f}x", ha="center", va="bottom", fontsize=6)',
     '        _FOLDT.append(ax.text(b.get_x() + b.get_width() / 2, b.get_height(),\n                f"{fo:.2f}x", ha="center", va="bottom", fontsize=6))'),
    ('for i, (label, qname) in enumerate(grp.items()):\n    vals, folds = [], []', '_FOLDT = []\nfor i, (label, qname) in enumerate(grp.items()):\n    vals, folds = [], []'),
    ('ax.set_ylim(0, ax.get_ylim()[1] * 1.28); ax.legend(fontsize=6, frameon=False, loc="upper left")',
     'ax.set_ylim(0, ax.get_ylim()[1] * 1.28); ax.legend(fontsize=6, frameon=False, loc="upper left")\n'
     'fig.canvas.draw(); _thr = -np.log10(0.05); _inv = ax.transData.inverted()\n'
     'for _t in _FOLDT:   # stage 3: a fold label crossed by the dashed p=0.05 line goes just above the line\n'
     '    _e = _inv.transform(_t.get_window_extent())\n'
     '    if _e[0][1] <= _thr <= _e[1][1]:\n'
     '        _t.set_y(_thr + 0.015 * (ax.get_ylim()[1] - ax.get_ylim()[0])); print("fold label moved above the p=0.05 line:", _t.get_text())'),
    ('ax.text(len(ref_order) - 0.5, -np.log10(0.05), " p=0.05",\n        va="bottom", ha="right", fontsize=6, color="black", alpha=0.7)', 'ax.text(len(ref_order) - 0.5, -np.log10(0.05), " p=0.05",\n        va="bottom", ha="left", fontsize=6, color="black", alpha=0.7)   # R22 (R-L2-78): in the margin right of the bars, clear of the GenCC fold label\nax.set_xlim(-0.55, len(ref_order) - 0.5 + 0.42)'),   # R22 (2026-12-09)
    ('    ax2.text(xi + w / 2, obs[order2.index((k, _))] + 0.6, f"{mn.loc[k, \'fold_vs_matched\']:.2f}x\\np={mn.loc[k, \'empirical_p\']:.2f}", ha="center", fontsize=6)', '    ax2.text(xi + w / 2, obs[order2.index((k, _))] + 1.0, f"{mn.loc[k, \'fold_vs_matched\']:.2f}x\\np={mn.loc[k, \'empirical_p\']:#.2g}", ha="center", va="bottom", fontsize=6)   # R22 (R-L1-43, R-L2-78): two significant digits as in the legend (p=0.092), raised off the bar'),   # R22 (2026-12-09)
    ('f"{fo:.2f}x"', 'f"{fo:.2f}×"'),   # R24 (2026-12-10) R-L2-61
    (':.2f}x\\np=', ':.2f}×\\np='),   # R24 (2026-12-10) R-L2-61
])

# Supplementary build key S14C: STRING network of the cell-wise signature (LB2 of the mirror)
RECIPES["plot_v4_fig5c_string_136.py"] = (f"{CWP}/plot_v4_fig5c_string_136.py", [
    ('HERE = f"{ROOT}/Analysis/2026-09-29_cellwise_primary"', 'HERE = None'),
    ('EDGES = f"{HERE}/results/LB2/S136_edges.tsv"', 'EDGES = DR.mirror("2026-09-29_cellwise_primary/results/LB2/S136_edges.tsv")'),
    ('COMPS = f"{HERE}/results/LB2/S136_components.tsv"', 'COMPS = DR.mirror("2026-09-29_cellwise_primary/results/LB2/S136_components.tsv")'),
    ('MEM = f"{HERE}/results/LB1/g9_membership_136.tsv"', 'MEM = DR.mirror("2026-09-29_cellwise_primary/results/LB1/g9_membership_136.tsv")'),
    ('OUT = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels/v4_fig5c_string_136"', 'OUT = drfig.panel("v4_fig5c_string_136")\nN = drfig.counts()["cw_called"]'),
    ('assert (n_edge_genes, G.number_of_edges()) == (75, 148), (n_edge_genes, G.number_of_edges())', 'print("genes with an edge, edges:", n_edge_genes, G.number_of_edges())'),
    ('assert int((comps["size"] == 1).sum()) == 61 and len(mem) == 136', 'assert int((comps["size"] == 1).sum()) == N - n_edge_genes and len(mem) == N'),
    ('"STRING interactions among the 136 genes (score ≥ 0.4)"', 'f"STRING interactions among the {N} genes (score ≥ 0.4)"'),
    ('note="Figure 5C (trial v4): STRING v12 network of the 136 cell-wise genes (75 with an edge drawn, "\n'
     '         "61 isolates not drawn);',
     'note=f"R17 {DR.VARIANT} mirror. Supplementary build key S14C: STRING v12 network of the {N} cell-wise genes ({n_edge_genes} with an edge drawn, "\n'
     '         f"{N - n_edge_genes} isolates not drawn);'),
    ('for d_ in (1, 5, 15):', 'for d_ in (1, 5, max(deg.values())):   # R24 (R-L2-55): the key ends at the largest degree drawn (14), not 15'),   # R24 (2026-12-10) R-L2-55
    ('    for a in np.deg2rad(np.arange(0, 360, 15)):\n', '    for a in np.deg2rad([_FIX[n]] if n in _FIX else np.arange(0, 360, 15)):   # R24 (R-L2-55): Adcy9 fixed above its node; at the best-scoring ring place (lower left) it sat between its node and Dlgap2\n'),   # R24 (2026-12-10) R-L2-55
    ('worst = 0\n', 'worst = 0\n_FIX = {"Adcy9": 90}   # R24 (R-L2-55): ring angle (degrees) fixed for these labels\n'),   # R24 (2026-12-10) R-L2-55
    ('source=sorted(c, key=lambda n: -deg[n])[0]', 'source=sorted(c, key=lambda n: (-deg[n], n))[0]'),   # R24 (2026-12-10) R-L2-55: ties broken by name, so the small components no longer depend on PYTHONHASHSEED
])


# Supplementary build key S15: scDRS (T02) and MAGMA (T03) with the extended MHC region excluded. The SCZ (European) random
# controls were run by T03 and fetched by M00 into rerun/_fetched/T03/magma/, but dr_fetch_map.tsv has no row placing them
# at results_scz_eur/ctrl/ of the mirror; they are read from _fetched after the sha256 check against outputs.sha256.
RECIPES["_S15_scdrs_three_gwas.py"] = (f"{FF}/_S15_scdrs_three_gwas.py", [
    ('AN = f"{ROOT}/Analysis/2026-10-05_scdrs_scz_bd"', 'AN = DR.mirror("2026-10-05_scdrs_scz_bd")\nNC = drfig.counts()'),
    ('OUTDIR = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels"', 'OUTDIR = drfig.PANELS'),
    ('SRC = json.load(open(f"{AN}/f2_sources.json"))', 'SRC = json.load(open(DR.orig("2026-10-05_scdrs_scz_bd/f2_sources.json")))'),
    ('P = lambda t, k: os.path.join(AN, T[t][k])',
     '_FETCHED = {("SCZ", "random_136"): "magma/SCZEUR_random_all.gsa.out", ("SCZ", "random_113"): "magma/SCZEUR_random_down.gsa.out"}\n'
     'def P(t, k):\n'
     '    p = os.path.join(AN, T[t][k])\n'
     '    if not os.path.exists(p) and (t, k) in _FETCHED and not A.scz_dry_run:\n'
     '        return drfig.fetched("T03", _FETCHED[(t, k)], "SCZ European random controls; no fetch-map row")\n'
     '    return DR.mirror(os.path.relpath(p, DR.MIRROR))\n'
     'MK = (lambda k: k) if DS.replay() else (lambda k: k.rsplit("_", 1)[0])   # new data: DP140_loss, DP140_Down, DP140_Up'),
    ('    figprov.save_figure(fig, os.path.join(A.outdir, name),', '    figprov.save_figure(fig, drfig.panel(name),'),
    ('note=note + (" DRY RUN (SCZ primary file)" if A.scz_dry_run else ""))', 'note=f"R17 {DR.VARIANT} mirror. " + note + (" DRY RUN (SCZ primary file)" if A.scz_dry_run else ""))'),
    ('        for k, lab in (("DP140_loss_136", "136 genes"), ("DP140_Down_113", "Down-113"), ("DP140_Up_23", "Up-23")):\n'
     '            rows.append((t, lab, m.loc[k, "NGENES"],',
     '        for k, lab in (("DP140_loss_136", f"{NC[\'cw_called\']} genes"), ("DP140_Down_113", f"Down-{NC[\'cw_down\']}"), ("DP140_Up_23", f"Up-{NC[\'cw_up\']}")):\n'
     '            k = MK(k)\n'
     '            rows.append((t, lab, m.loc[k, "NGENES"],'),
    ('ax.set_title("MAGMA, 136 genes and arms", fontsize=FS6, pad=3)', 'ax.set_title(f"MAGMA, {NC[\'cw_called\']} genes and arms", fontsize=FS6, pad=3)'),
    ('f"S15 MAGMA 136/Down-113/Up-23 for ASD, SCZ, BD,', 'f"S15 MAGMA {NC[\'cw_called\']}/Down-{NC[\'cw_down\']}/Up-{NC[\'cw_up\']} for ASD, SCZ, BD,'),
    ('obs = read_gsa(P(t, "magma_set")).loc["DP140_loss_136"]', 'obs = read_gsa(P(t, "magma_set")).loc[MK("DP140_loss_136")]'),
    ('ax.set_title("136 genes vs 1,000 matched random sets", fontsize=FS6, pad=3)', 'ax.set_title(f"{NC[\'cw_called\']} genes vs {len(rnd):,} matched random sets", fontsize=FS6, pad=3)'),
    ('f"S15 observed 136-gene MAGMA p', 'f"S15 observed {NC[\'cw_called\']}-gene MAGMA p'),
    ('plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})\narial_mathtext()\n', 'plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "axes.unicode_minus": True})   # R22 (R-L2-62): U+2212 in tick labels\narial_mathtext()\nfrom _psup import ptext   # R22 (R-L2-76)\n'),   # R22 (2026-12-09)
    ('    fig = plt.figure(figsize=cell(1, 1))\n    ax = fig.add_axes(AX_RECT)\n', '    _FS = (cell(1, 1)[0], cell(1, 1)[1] * 1.25)   # R22 (R-L2-50): 25% taller so the 20 row labels do not touch; same margins in inches\n    fig = plt.figure(figsize=_FS)\n    ax = fig.add_axes((0.33, 0.104, 0.63, 0.824))\n'),   # R22 (2026-12-09)
    ('f"S15 scDRS per cell type, {t} ({T[t][\'gwas\']}), extended MHC region excluded; class p={pcls:.3g}; figsize={cell(1, 1)}")', 'f"S15 scDRS per cell type, {t} ({T[t][\'gwas\']}), extended MHC region excluded; class p={pcls:.3g}; figsize={_FS}")'),   # R22 (2026-12-09)
    ('        ax.text(b + se + 0.03, yi, f"p={sci(p)}", va="center", fontsize=FS55)\n', '        if p < 0.001: ptext(ax, b + se + 0.03, yi, p, va="center", fontsize=FS55)   # R22 (R-L2-76): exponent attached\n        else: ax.text(b + se + 0.03, yi, f"p={sci(p)}", va="center", fontsize=FS55)\n'),   # R22 (2026-12-09)
    ('    ax.set_title(f"MAGMA, {NC[\'cw_called\']} genes and arms", fontsize=FS6, pad=3)', '    ax.set_title(f"MAGMA, {NC[\'cw_called\']} genes, Down-{NC[\'cw_down\']} and Up-{NC[\'cw_up\']}", fontsize=FS6, pad=3)   # R22 (R-L2-76): "arms" was not defined'),   # R22 (2026-12-09)
])


# Supplementary build key S17: CellChat differential heatmaps (L10 matrices of the mirror). The composite used
# Analysis/2026-09-07_cellchat_rerun/figures/S20/ (an original analysis folder); new v4 names v4_s17_<A-F> and v4_s17_cbar_*.
RECIPES["plot_S20_diff_heatmap.py"] = (f"{R}/Analysis/2026-09-07_cellchat_rerun/plot_S20_diff_heatmap.py", [
    ('M, OUT = f"{HERE}/data/matrices", f"{HERE}/figures/S20"\nos.makedirs(OUT, exist_ok=True)',
     'M, OUT = DR.mirror("2026-09-07_cellchat_rerun/data/matrices"), drfig.PANELS'),
    ('assert VMAX["count"] == 39 and abs(VMAX["weight"] - 3.73) < 0.005, VMAX', 'print("shared scales:", VMAX)'),
    ('figprov.save_figure(fig, f"{OUT}/S20_{lab}",', 'figprov.save_figure(fig, drfig.panel(f"v4_s17_{lab}"),'),
    ('note=f"Supplementary Figure S20{lab}:', 'note=f"R17 {DR.VARIANT} mirror. Supplementary build key S17{lab}:'),
    ('figprov.save_figure(fig, f"{OUT}/S20_cbar_{k}",', 'figprov.save_figure(fig, drfig.panel(f"v4_s17_cbar_{k}"),'),
    ('note=f"Supplementary Figure S20 color scale,', 'note=f"R17 {DR.VARIANT} mirror. Supplementary build key S17 color scale,'),
    ('figprov.apply_arial()\n', 'figprov.apply_arial()\nplt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels\n'),   # R22 (2026-12-09)
    ('    cax = fig.add_axes([0.06, rect[1], 0.18, rect[3]])   # same height and position as the heatmaps of the row', '    cax = fig.add_axes([0.02, rect[1], 0.18, rect[3]])   # same height and position as the heatmaps of the row; R23 (RV-50): x 0.06 -> 0.02'),   # R23 (2026-12-09)
    ('    cb.ax.tick_params(labelsize=6, length=1.5, width=0.4); cb.outline.set_linewidth(0.4)', '    cb.ax.tick_params(labelsize=6, length=1.5, width=0.4, pad=1.5); cb.outline.set_linewidth(0.4)   # R23 (RV-50): tick-label pad 3.5 -> 1.5 pt'),   # R23 (2026-12-09)
    ('    cb.set_label(f"\\u0394 {k}", fontsize=6, labelpad=1)', '    cb.set_label(f"\\u0394 {k}", fontsize=6, labelpad=0.5)   # R23 (RV-50): "\\u0394 count" ended 2.4 pt past the 9 mm page'),   # R23 (2026-12-09)
])


# Supplementary build key S19A: per-mouse CPM of the PB top-12 genes (the composite used the fixed-name
# Fig03/fig3c_per_mouse_pb_top12 file; new v4 name v4_s19a_pb_top12_per_mouse)
KP = "2026-09-03_full_reaudit/K_pb_modules"
RECIPES["_F3C_per_mouse_PB_top12.py"] = (f"{FF}/_F3C_per_mouse_PB_top12.py", [
    ('K = f"{ROOT}/Analysis/2026-09-03_full_reaudit/K_pb_modules"', f'K = DR.mirror("{KP}")'),
    ('OUT = f"{ROOT}/Manuscript/Figures/figures_for_final/Fig03/fig3c_per_mouse_pb_top12"', 'OUT = None   # R17: --out required'),
    ('tiers = pd.read_csv(f"{ROOT}/Analysis/2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv").set_index("gene")',
     'tiers = pd.read_csv(DR.mirror("2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv")).set_index("gene")'),
    ('order = [g.strip() for g in open(f"{K}/genesets/PB_top12_by_padj.txt") if g.strip()]',
     'order = [g.strip() for g in open(f"{K}/genesets/{DS.mod(\'PB_top12_by_padj\')}.txt") if g.strip()]'),
    ('A_ = ap.parse_args()', 'A_ = ap.parse_args(); A_.out = drfig.panel(A_.out)'),
    ('note=f"Fig 3C: PB top-12 per-mouse CPM;', 'note=f"R17 {DR.VARIANT} mirror. Supplementary build key S19A: PB top-12 per-mouse CPM {order};'),
])

# Supplementary build key S19B: pseudo-bulk volcano
RECIPES["plot_v4_s19a_pb_volcano.py"] = (f"{CWP}/plot_v4_s19a_pb_volcano.py", [
    ('PB = f"{ROOT}/Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"', 'PB = DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")'),
    ('INV = f"{ROOT}/Analysis/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"', 'INV = DR.mirror(DS.F3)'),
    ('STEPF = f"{ROOT}/Analysis/2026-09-03_full_reaudit/K_pb_modules/genesets/PB_step17.txt"', f'STEPF = DR.mirror(f"{KP}/genesets/{{DS.mod(\'PB_step17\')}}.txt")'),
    ('OUT = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels/v4_s19a_pb_volcano"', 'OUT = drfig.panel("v4_s19a_pb_volcano")'),
    ('assert sig.sum() == 50 and isDown.sum() + isUp.sum() == 50', 'assert isDown.sum() + isUp.sum() == sig.sum() == len(DS.pb_sets()[0]), (int(sig.sum()), len(DS.pb_sets()[0]))'),
    ('note=f"Figure S19A trial v4: per-mouse pseudo-bulk volcano,', 'note=f"R17 {DR.VARIANT} mirror. Supplementary build key S19B: per-mouse pseudo-bulk volcano,'),
    # stage 3 figure fixes (2026-10-22, verify_figures S9): the legend sat on 1,931 background points (lower right). The page and
    # the axes rectangle are those of Figure 4a (same-format pair) and leave no room outside the axes, so the legend goes in two
    # columns above the data, with an opaque background over the two dotted lines; the y range is raised from 9.3 to 11.6 to
    # hold it (the data and the names end below 9.3)
    ('ax.set_xlim(-4.5, 6.2); ax.set_ylim(-0.3, 9.3)', 'ax.set_xlim(-4.5, 6.2); ax.set_ylim(-0.3, 11.6)   # stage 3: 9.3 -> 11.6, room for the legend above the data'),
    ('ax.legend(loc="lower right", frameon=False, fontsize=6, handlelength=1, labelspacing=0.3)',
     'ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=True, facecolor="white", edgecolor="none", framealpha=1, borderpad=0.15, fontsize=6, handlelength=0.8, labelspacing=0.3, columnspacing=0.8, handletextpad=0.4, borderaxespad=0.1)\n'
     'assert np.nanmax(Y) < 9.3, np.nanmax(Y)   # the legend band is above every point'),
    ('figprov.apply_arial()\n', 'figprov.apply_arial()\nplt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels\n'),   # R22 (2026-12-09)
    ('ax.set_ylabel("−log10 p (pseudo-bulk DESeq2)", fontsize=6.5)', 'ax.set_ylabel("−log10 p (pseudo-bulk DESeq2)", fontsize=6.5, labelpad=2.5)   # R23 (left edge): the y-axis title started left of the page; tick-label pad 2 pt and label pad 2.5 pt as Fig. 4a, axes rectangle unchanged (same-format pair)'),   # R23 (2026-12-09)
    ('ax.tick_params(labelsize=6)\n', 'ax.tick_params(labelsize=6); ax.tick_params(axis="y", pad=2)   # R23 (left edge), as Fig. 4a\n'),   # R23 (2026-12-09)
])

# Supplementary build key S19C-D: PB Down module per animal and steps by cell type (panels of analysis_pb_modules.py).
# The figure copy writes no table: the mirror's pn_per_animal_modules.csv, celltype_step_effects.csv, subcluster_*.csv and
# RESULTS.md belong to M02p. New set columns are renamed to the old names in memory only.
RECIPES["analysis_pb_modules_panels.py"] = (f"{R}/Analysis/2026-09-03_full_reaudit/K_pb_modules/analysis_pb_modules.py", [
    ('HERE = os.path.dirname(os.path.abspath(__file__)); D = f"{HERE}/data"', f'HERE = None; D = DR.mirror("{KP}/data")\nNC = drfig.counts()\n'
     '_RN = {DS.mod(o): o for o in ["PB_Down31", "PB_Up19", "PB_step17", "CW_Down113", "CW_Up23"]}   # new -> old column names (identity in the replay mirrors)'),
    ('agg = pd.read_csv(f"{D}/per_animal_celltype_modules.csv")', 'agg = pd.read_csv(f"{D}/per_animal_celltype_modules.csv").rename(columns=_RN)'),
    ('pd.DataFrame(rows).to_csv(f"{HERE}/pn_per_animal_modules.csv", index=False)', 'pass   # R17: no table written (M02p owns it)'),
    ('ct.to_csv(f"{HERE}/celltype_step_effects.csv", index=False)', 'pass   # R17: no table written'),
    ('pm = pd.read_csv(f"{D}/PN_L6_Htr2c_subclusters_markers_modules.csv")', 'pm = pd.read_csv(f"{D}/PN_L6_Htr2c_subclusters_markers_modules.csv").rename(columns=_RN)'),
    ('mk.to_csv(f"{HERE}/subcluster_marker_scores.csv"); frac[key].to_csv(f"{HERE}/subcluster_marker_fractions.csv")', 'pass   # R17: no table written'),
    ('sb = pd.DataFrame(sub_rows); sb.to_csv(f"{HERE}/subcluster_genotype_steps.csv", index=False)', 'sb = pd.DataFrame(sub_rows)   # R17: no table written'),
    ('A_ = ap.parse_args()', 'A_ = ap.parse_args(); A_.out = drfig.panel(A_.out)\nif A_.set_name == "auto": A_.set_name = f"Down-{NC[\'pb_down\']}"   # R17: set size of the mirror'),
    (('FIGD = "' + os.environ["DMD_ROOT"] + '/Manuscript/Figures/figures_for_final/Fig03"'), 'FIGD = None   # R17: --out required'),
    ('note=f"Fig 3D {NAME}{QUAL} per animal;', 'note=f"R17 {DR.VARIANT} mirror. Supplementary build key S19C {NAME}{QUAL} per animal;'),
    ('note=f"Fig 3E Dp140-loss and Dp427-only steps by cell type ({NAME}{QUAL});', 'note=f"R17 {DR.VARIANT} mirror. Supplementary build key S19D Dp140-loss and Dp427-only steps by cell type ({NAME}{QUAL}, {len(ctp)} types);'),
    # stage 3 figure fixes (2026-10-22, verify_figures S10): S19D and Figure 4d are the same format; the x range is the one range
    # of Figure 4d's rule over both modules (CW and PB Down rows of the G4 table of the mirror), and the y range is Figure 4d's
    # (-1.168 to n + 0.168). The G4 PB Down rows are checked against the steps and whiskers computed here.
    ('    ax.axvline(0, color="black", lw=0.6); ax.tick_params(labelsize=6)\n',
     '    ax.axvline(0, color="black", lw=0.6); ax.tick_params(labelsize=6)\n'
     '    G4F = DR.mirror("2026-09-29_cellwise_primary/results/LA/G4_celltype_steps.tsv"); _g4 = pd.read_csv(G4F, sep="\\t")\n'
     '    _pb = _g4[_g4.set == DS.mod("PB_Down31")].set_index("celltype").loc[list(ctp.celltype)]\n'
     '    assert np.allclose(_pb.step140, ctp.PB_Down31_step140) and np.allclose(_pb.step427, ctp.PB_Down31_step427)\n'
     '    assert np.allclose(_pb.step140_LOO_min, _lo[:, 0]) and np.allclose(_pb.step140_LOO_max, _hi[:, 0]) and np.allclose(_pb.step427_LOO_min, _lo[:, 1]) and np.allclose(_pb.step427_LOO_max, _hi[:, 1])\n'
     '    _pair = _g4[_g4.set.isin([DS.mod("CW_Down113"), DS.mod("PB_Down31")])]; assert _pair.set.nunique() == 2\n'
     '    lo_ = min(0, _pair.step140_LOO_min.min(), _pair.step427_LOO_min.min(), _pair.step140.min(), _pair.step427.min())\n'
     '    hi_ = max(0, _pair.step140_LOO_max.max(), _pair.step427_LOO_max.max(), _pair.step140.max(), _pair.step427.max())\n'
     '    ax.set_xlim(lo_ - 0.05 * (hi_ - lo_), hi_ + 0.05 * (hi_ - lo_)); ax.set_ylim(-1.168, len(ctp) + 0.168)   # the range of Figure 4d (same rule)\n'),
    ('fig3e_dp140step_by_celltype"),\n                        inputs=[f"{D}/per_animal_celltype_modules.csv"],',
     'fig3e_dp140step_by_celltype"),\n                        inputs=[f"{D}/per_animal_celltype_modules.csv", G4F],'),
    ('open(f"{HERE}/RESULTS.md", "w").write("\\n".join(out) + "\\n")', 'pass   # R17: RESULTS.md not written (M02p owns it)'),
    # stage 3 (2026-10-22, review record stage3_supp_data_final): the S19C title printed 'Welch p=0.002' for 0.0020 (the legend has
    # 0.0020): '.2g' drops the trailing zero. As for Figure 5a and 7d (stage3_figure_fixes.md), p from 0.001 to below 1 is printed with
    # two significant digits keeping the trailing zero ('#.2g'); other values keep '.2g' as before
    ('    ax.set_title((f"{NAME} per animal\\nWelch p={r.welch_p_23_vs_52:.2g}\\nexact p={r.exact_p_23_vs_52:.2g}" if FS[0] < 2.0 else\n'
     '                  f"Mean expression of the 31 down genes,\\none point per animal (PN_L6_Htr2c)\\nWelch p={r.welch_p_23_vs_52:.2g}, exact p={r.exact_p_23_vs_52:.2g}"), fontsize=7)',
     '    _p2 = lambda p: f"{float(p):#.2g}" if 0.001 <= float(p) < 1 else f"{float(p):.2g}"   # stage 3: two significant digits, trailing zero kept\n'
     '    ax.set_title((f"{NAME} per animal\\nWelch p={_p2(r.welch_p_23_vs_52)}\\nexact p={_p2(r.exact_p_23_vs_52)}" if FS[0] < 2.0 else\n'
     '                  f"Mean expression of the 31 down genes,\\none point per animal (PN_L6_Htr2c)\\nWelch p={_p2(r.welch_p_23_vs_52)}, exact p={_p2(r.exact_p_23_vs_52)}"), fontsize=7)'),
    ('figprov.apply_arial()\nr = pd.DataFrame(rows)', 'figprov.apply_arial()\nplt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels\nr = pd.DataFrame(rows)'),   # R22 (2026-12-09)
    ('    ax.set_title((f"{NAME} per animal\\nWelch p={_p2(r.welch_p_23_vs_52)}\\nexact p={_p2(r.exact_p_23_vs_52)}" if FS[0] < 2.0 else', '    if FS[0] < 2.0:   # R22 (R-L2-72): the contrast of the two p values is named; in the empty lower left of the axes, the title has no room for it\n        ax.text(0.03, 0.02, f"mdx23 vs mdx52\\nWelch p={_p2(r.welch_p_23_vs_52)}\\nexact p={_p2(r.exact_p_23_vs_52)}", transform=ax.transAxes, ha="left", va="bottom", fontsize=6.5)\n    ax.set_title((f"{NAME} per animal" if FS[0] < 2.0 else'),   # R22 (2026-12-09)
    ('NAME, QUAL = A_.set_name, A_.set_qual\n', 'NAME, QUAL = A_.set_name, ""   # R24 (R-L2-51): --set-qual " (animal-level)" no longer drawn; the axes say "Down-23 module", as the legend\n'),   # R24 (2026-12-10) R-L2-51
    ('        ax.set_xlabel(f"step in {NAME}{QUAL}\\n(per-animal means, WT = 1)", fontsize=6.5)\n', '        ax.set_xlabel(f"step in {NAME} module\\n(WT = 1)", fontsize=6.5)   # R24 (R-L2-32, R-L2-51): as Figure 4d\n'),   # R24 (2026-12-10) R-L2-32, R-L2-51
])


# Supplementary build key S20A: animal-level class shift (M07d of the mirror)
RECIPES["_F4A_ranked_shift_universe_primary.py"] = (f"{FF}/_F4A_ranked_shift_universe_primary.py", [
    ('IN = f"{ROOT}/Analysis/2026-09-24_mgi_strict_orthology/results/class_tests_A_matched_draws20000.tsv"',
     'IN = DR.mirror("2026-09-24_mgi_strict_orthology/results/class_tests_A_matched_draws20000.tsv")'),
    ('OUT = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels/v4_s20a_pa_class_shift_universe"', 'OUT = "v4_s20a_pa_class_shift_universe"'),
    ('A_ = ap.parse_args(); FS = tuple(A_.figsize)', 'A_ = ap.parse_args(); FS = tuple(A_.figsize); A_.out = drfig.panel(A_.out); NU = len(DS.universe5())'),
    ('assert len(d) == 12 and (d.universe == 7687).all()', 'assert len(d) == 12 and (d.universe == NU).all()'),
    ('sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))\nfrom _pfmt import', 'sys.path.insert(0, os.path.join(DR.DMD_ROOT, "Manuscript/Figures/figures_for_final"))   # R17: _pfmt.py of the original folder\nfrom _pfmt import'),
    ('note=(f"Figure S20A build key (final S14A), R6:', 'note=(f"R17 {DR.VARIANT} mirror. Supplementary build key S20A:'),
    ('against all expressed genes (mode {MODE}, universe 7,687)', 'against all expressed genes (mode {MODE}, universe {NU:,})'),
    ('\narial_mathtext()\n', '\narial_mathtext()\nfrom _psup import ptext   # R22 (R-L2-76): exponent kept against its mantissa in the rotated p labels\n'),   # R22 (2026-12-09)
    ('            ax.text(xi + (i - 1) * w, max(v, 0) + off, t, ha="center", fontsize=6, rotation=90, va="bottom")\n', '            if p < 0.05: ptext(ax, xi + (i - 1) * w, max(v, 0) + off, p, ha="center", fontsize=6, rotation=90, va="bottom")\n            else: ax.text(xi + (i - 1) * w, max(v, 0) + off, t, ha="center", fontsize=6, rotation=90, va="bottom")\n'),   # R22 (2026-12-09)
    ('    ax.tick_params(labelsize=7); ax.tick_params(axis="x", labelsize=fs_tick)', '    ax.tick_params(labelsize=6.5); ax.tick_params(axis="x", labelsize=fs_tick)   # R23 (RV-53): tick sizes of Fig. 5a'),   # R23 (2026-12-09)
    ('bars(ax, "unmatched_shift", "ranksum_p", 0.008, "left", 8)', 'bars(ax, "unmatched_shift", "ranksum_p", 0.008, "left", 7)   # R23 (RV-53): 8 -> 7 pt as Fig. 5a'),   # R23 (2026-12-09)
    ('ax.set_yticks([0, 0.1, 0.2, 0.3, 0.4])\nax.spines["left"].set_bounds(-0.05, 0.4)   # the axis line ends with the ticks; the space above holds the p labels and the key\n', 'ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])   # R23 (RV-57 pair): the axis line and ticks run the full height of the axes, as in Fig. 5a\n'),   # R23 (2026-12-09)
    ('ax.set_ylabel("mean Wald statistic, class minus rest\\n(all expressed genes)", fontsize=8)', 'ax.set_ylabel("mean Wald statistic, class minus rest\\n(all expressed genes)", fontsize=7)   # R23 (RV-53)'),   # R23 (2026-12-09)
    ('"(positive = lower in the genotype lacking more isoforms)", fontsize=7.5, loc="left")', '"(positive = lower in the genotype lacking more isoforms)", fontsize=7, loc="left")   # R23 (RV-53)'),   # R23 (2026-12-09)
    ('ax.set_ylabel("shift of mean Wald statistic\\nvs expression-matched genes", fontsize=8)', 'ax.set_ylabel("shift of mean Wald statistic\\nvs expression-matched genes", fontsize=7)   # R23 (RV-53)'),   # R23 (2026-12-09)
    ('ax.set_title("Expression-matched shift", fontsize=7.5, loc="left")', 'ax.set_title("Expression-matched shift", fontsize=7, loc="left")   # R23 (RV-53)'),   # R23 (2026-12-09)
])

# Supplementary build key S20B: membership of the PB set (the composite used the fixed-name Fig04/fig4b_pb50_membership;
# new v4 name v4_s20b_pb_membership)
RECIPES["_F4B_membership_PB50.py"] = (f"{FF}/_F4B_membership_PB50.py", [
    ('_A = _ap.parse_args()', '_A = _ap.parse_args(); _A.out = drfig.panel(_A.out)'),
    ('OUT = f"{ROOT}/Manuscript/Figures/figures_for_final/Fig04/fig4b_pb50_membership"', 'OUT = None   # R17: --out required'),
    ('TIERS = f"{ROOT}/Analysis/2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv"', 'TIERS = DR.mirror("2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv")'),
    ('ax_b.set_title(f"{n_ann} of 50 genes in at least one resource,', 'ax_b.set_title(f"{n_ann} of {len(DIR)} genes in at least one resource,'),
    ('note="Figure 4A rebuilt as a database-intersection plot. The retired version was an 80-row "\n'
     '         "membership matrix; this shows the same 80 genes as 15 combinations and names the eight "\n'
     '         "flagged by all four resources.")',
     'note=f"R17 {DR.VARIANT} mirror. Supplementary build key S20B: membership of the {len(DIR)} PB genes in SFARI 1+2, SynGO, GenCC and the G2P DD panel '
     '(MGI strict one-to-one ortholog, HGNC ID key: the g9 rule of Figure 5b); {n_ann} annotated in {len(order)} combinations.")'),
    # stage 3, 2026-10-22 (review record stage3_supp_data_final): the resources and the membership rule of Figure 5b. Supplementary
    # Table 2 and Methods define the fourth resource as the Gene2Phenotype developmental-disorder (DD) panel (1,419 genes), and Figure 5b
    # reads it from LB1/g9_membership_136.tsv (G2P_DD, matched on the HGNC ID of the MGI strict one-to-one ortholog). This panel read
    # G2P_all_2026-04-28.csv whole (all panels) and matched uppercase symbols. LB1 has no PB version of the g9 table, so the membership is
    # made here with the g9 rule (analysis_g9_memberships.py: hgnc_sets() of analysis_01_reference_sets.py, orthology_map.tsv of the
    # mirror) and checked: the PB genes that are also cell-wise genes have the g9 membership, and the PB-set counts of SFARI, SynGO, GenCC
    # and G2P all panels equal composition_50.tsv (strict_keepU) of the mirror.
    ('up = lambda s: {str(x).strip().upper() for x in s.dropna() if str(x).strip()}\n'
     'sf = pd.read_csv(f"{RI}/public_gene_lists/SFARI/sfari_gene_20260428.csv")\n'
     'SFARI = up(sf.loc[sf["gene-score"].isin([1, 2]), "gene-symbol"])\n'
     'SYNGO = up(pd.read_excel(f"{RI}/public_gene_lists/SynGO_extracted/genes.xlsx")["hgnc_symbol"])\n'
     'gc = pd.read_csv(f"{RI}/public_gene_lists/GENCC/gencc_submissions_20260428.csv", low_memory=False)\n'
     'GENCC = up(gc.loc[gc["disease_title"].str.contains(\n'
     '    "neurodevelopmental|intellectual|autism|developmental delay|epilep", case=False, na=False),\n'
     '    "gene_symbol"])\n'
     'G2P = up(pd.read_csv(f"{RI}/public_gene_lists/DDG2P/G2P_all_2026-04-28.csv",\n'
     '                     low_memory=False)["gene symbol"])\n',
     '# stage 3 (2026-10-22): membership by the g9 rule of Figure 5b (LB1 analysis_g9_memberships.py): SFARI Score 1+2, SynGO, GenCC\n'
     '# (neurodevelopmental titles) and the Gene2Phenotype developmental-disorder (DD) panel, matched on the HGNC ID of the MGI strict\n'
     '# one-to-one human ortholog. The sets below hold the uppercase symbols (the keys of pb_tiers.csv) of the members.\n'
     'sys.path.insert(0, DR.script_dir("06_gene_sets_genetics/mgi_strict_orthology"))\n'
     'from analysis_01_reference_sets import hgnc_sets, HGNC as HGNC_TXT, PGL\n'
     'PBT = DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")\n'
     'ORTHO = DR.mirror("2026-09-24_mgi_strict_orthology/results/orthology_map.tsv")\n'
     'G9 = DR.mirror("2026-09-29_cellwise_primary/results/LB1/g9_membership_136.tsv")          # check only\n'
     'COMP = DR.mirror("2026-09-24_mgi_strict_orthology/results/composition_50.tsv")           # check only\n'
     'HS = hgnc_sets()\n'
     '_om = pd.read_csv(ORTHO, sep="\\t", dtype=str, keep_default_na=False).set_index("gene")\n'
     'MOUSE = {g.upper(): g for g in pd.read_csv(PBT).drop_duplicates("gene").gene.astype(str)}\n'
     '_hk = {G: (_om.at[g, "strict_human_hgnc"] if g in _om.index else "") for G, g in MOUSE.items()}\n'
     '_mem = lambda key: {G for G, h in _hk.items() if h and h in HS[key]}\n'
     'SFARI, SYNGO, GENCC, G2P, G2P_ALL = _mem("SFARI"), _mem("SynGO"), _mem("GENCC"), _mem("G2P_DD"), _mem("G2P_all")\n'),
    ('REFS = [("SFARI", SFARI), ("SynGO", SYNGO), ("GenCC", GENCC), ("G2P", G2P)]',
     'assert set(DIR) <= set(MOUSE), sorted(set(DIR) - set(MOUSE))\n'
     '# stage 3: the g9 rule reproduced (Figure 5b table for the shared genes; composition_50.tsv strict_keepU for the PB set)\n'
     '_g9 = pd.read_csv(G9, sep="\\t", dtype=str, keep_default_na=False).set_index("gene")\n'
     '_sh = [MOUSE[G] for G in DIR if MOUSE[G] in _g9.index]\n'
     'assert _sh\n'
     'for _S, _c in ((SFARI, "SFARI"), (SYNGO, "SynGO"), (GENCC, "GENCC"), (G2P, "G2P_DD"), (G2P_ALL, "G2P_all")):\n'
     '    assert [g.upper() in _S for g in _sh] == [_g9.at[g, _c] == "True" for g in _sh], _c\n'
     '_cp = pd.read_csv(COMP, sep="\\t").set_index("mode").loc["strict_keepU"]\n'
     'assert [sum(G in _S for G in DIR) for _S in (SFARI, SYNGO, GENCC, G2P_ALL)] == [int(_cp[c]) for c in ("SFARI_n", "SynGO_n", "GENCC_n", "G2P_all_n")]\n'
     'print(f"g9 rule checked: {len(_sh)} PB genes shared with the cell-wise table; G2P DD {sum(G in G2P for G in DIR)}, G2P all panels {sum(G in G2P_ALL for G in DIR)}")\n'
     'REFS = [("SFARI", SFARI), ("SynGO", SYNGO), ("GenCC", GENCC), ("G2P DD", G2P)]   # stage 3: the G2P DD panel, labeled as in Figure 5b'),
    # stage 3: with the DD panel the tallest bar holds 5 genes and the automatic ticks became 0.0, 2.5, 5.0; gene counts take
    # integer ticks (at most four, as before)
    ('ax_b.set_ylim(0, max(combos.values()) * 1.28)',
     'ax_b.set_ylim(0, max(combos.values()) * 1.28)\n'
     'import matplotlib.ticker as _mt; ax_b.yaxis.set_major_locator(_mt.MaxNLocator(nbins=3, integer=True, steps=[1, 2, 5, 10]))   # stage 3: integer ticks for gene counts'),
    # stage 3: the set-size axis takes the limit of Figure 5b (1.45 x the largest total), the panel whose axes rectangles and row
    # labels (G2P DD) this one now shares
    ('ax_s.set_xlim(max(tot) * 1.28, 0)', 'ax_s.set_xlim(max(tot) * 1.45, 0)   # stage 3: as Figure 5b'),
    ('    inputs=[TIERS,\n'
     '            f"{RI}/public_gene_lists/SFARI/sfari_gene_20260428.csv",\n'
     '            f"{RI}/public_gene_lists/SynGO_extracted/genes.xlsx",\n'
     '            f"{RI}/public_gene_lists/GENCC/gencc_submissions_20260428.csv",\n'
     '            f"{RI}/public_gene_lists/DDG2P/G2P_all_2026-04-28.csv"],',
     '    inputs=[TIERS, PBT, ORTHO, HGNC_TXT,   # stage 3: the g9 rule (orthology map of the mirror, HGNC table, the four public lists)\n'
     '            f"{PGL}/SFARI/sfari_gene_20260428.csv",\n'
     '            f"{PGL}/SynGO_extracted/genes.xlsx",\n'
     '            f"{PGL}/GENCC/gencc_submissions_20260428.csv",\n'
     '            f"{PGL}/DDG2P/G2P_all_2026-04-28.csv"],'),
    ('label=f"Down ({sum(1 for d in DIR.values() if d==\'DP140_loss_Down\')})")', 'label="lower in mdx52")   # R22 (R-L2-58): counts of all 40 dropped; the bars hold 21'),   # R22 (2026-12-09)
    ('label=f"Up ({sum(1 for d in DIR.values() if d==\'DP140_loss_Up\')})")', 'label="higher in mdx52")   # R22 (R-L2-58)'),   # R22 (2026-12-09)
    ('    fig.text(0.24, 0.02, f"all four: {genes}", fontsize=6.5, color="#34495e", ha="left")\n', '    _t4 = fig.text(0.24, 0.02, "all four: ", fontsize=6.5, color="#34495e", ha="left")   # R22 (R-L2-54): gene symbols in italics\n    ax_b.annotate(genes, xy=(1, 0), xycoords=_t4, ha="left", va="bottom", fontsize=6.5, color="#34495e", fontstyle="italic", annotation_clip=False)\n'),   # R22 (2026-12-09)
    ('ax_b.set_ylabel("genes", fontsize=8.5)', 'ax_b.set_ylabel("genes", fontsize=7); ax_b.tick_params(labelsize=6.5)   # R23 (RV-53): sizes of Fig. 5b'),   # R23 (2026-12-09)
    ('{len(order)} combinations", fontsize=7.5, loc="left")', '{len(order)} combinations", fontsize=7, loc="left")   # R23 (RV-53)'),   # R23 (2026-12-09)
    ('ax_m.set_yticklabels(names, fontsize=8.5)', 'ax_m.set_yticklabels(names, fontsize=7)   # R23 (RV-53)'),   # R23 (2026-12-09)
    ('    ax_s.text(v + max(tot) * 0.05, j, str(v), va="center", ha="right", fontsize=7.5)', '    ax_s.text(v + max(tot) * 0.05, j, str(v), va="center", ha="right", fontsize=7)   # R23 (RV-53)'),   # R23 (2026-12-09)
    ('ax_s = fig.add_axes([0.055, 0.16, 0.085, 0.30])    # per-database totals', 'ax_s = fig.add_axes([0.02, 0.16, 0.07, 0.30])   # R24 (R-L2-30): per-resource totals moved left, room for "GenCC NDD"'),   # R24 (2026-12-10) R-L2-30
    ('ax_m.set_yticklabels(names, fontsize=7)   # R23 (RV-53)\n', 'ax_m.set_yticklabels([{"SFARI": "SFARI 1+2", "GenCC": "GenCC NDD"}.get(n, n) for n in names], fontsize=7)   # R24 (R-L2-30): the names of panel a\n'),   # R24 (2026-12-10) R-L2-30
])

# Supplementary build key S20C: STRING network of the PB set (the composite used the fixed-name
# Fig04/fig4c_STRING_PB50_network; new v4 name v4_s20c_pb_string). Edges and the PPI enrichment come from the LB2 STRING v12
# API query of the mirror's PB set (PB50_edges.tsv, api_reference.json), not from a new live query.
LB2 = "2026-09-29_cellwise_primary/results/LB2"
RECIPES["_F4C_string_PB50.py"] = (f"{FF}/_F4C_string_PB50.py", [
    ('_A = _ap.parse_args()', '_A = _ap.parse_args(); _A.out = drfig.panel(_A.out)'),
    ('TIERS=ROOT/"Analysis/2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv"', 'TIERS=pathlib.Path(DR.mirror("2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv"))'),
    ('OUT=ROOT/"Manuscript/Figures/figures_for_final/Fig04/fig4c_STRING_PB50_network"', 'OUT=None   # R17: --out required'),
    ('JOUT=ROOT/"Analysis/2026-09-03_full_reaudit/K_pb_modules/string_pb50_network.json"', f'JOUT=pathlib.Path(DR.mirror("{LB2}/PB50_edges.tsv")); APIJ=DR.mirror("{LB2}/api_reference.json")'),
    ('_pb=_pd.read_csv(ROOT/"Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv").drop_duplicates("gene")',
     '_pb=_pd.read_csv(DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")).drop_duplicates("gene")'),
    ('PPIJ=ROOT/"Analysis/2026-09-03_full_reaudit/K_pb_modules/string_pb50.json"   # frozen 2026-09-03 query (edges, expected, p)\n'
     'if JOUT.exists() and PPIJ.exists():   # redraw from the frozen query; delete the two files to re-query STRING live\n'
     '    net=json.load(open(JOUT)); _q=json.load(open(PPIJ))["PB50"]\n'
     '    ppi={"number_of_edges":_q["edges"],"expected_number_of_edges":_q["expected"],"p_value":_q["p"]}\n'
     'else:\n'
     '    ppi=requests.post(f"{base}/json/ppi_enrichment",data={"identifiers":ids,"species":10090},timeout=60).json()[0]\n'
     '    net=requests.post(f"{base}/json/network",data={"identifiers":ids,"species":10090},timeout=120).json()\n'
     '    json.dump(net,open(JOUT,"w"))',
     '# R17: edges and PPI enrichment of the LB2 STRING v12 query of the mirror (no live query, nothing written)\n'
     '_api=json.load(open(APIJ)); assert _api["PB"]["n_query"]==len(genes), (_api["PB"]["n_query"], len(genes))\n'
     'ppi=_api["PB"]["ppi_enrichment"]\n'
     'net=[{"preferredName_A":r["gene_A"],"preferredName_B":r["gene_B"],"score":r["combined_score"]} for r in csv.DictReader(open(JOUT), delimiter="\\t")]'),
    ('ax.set_title(f"STRING, 50 pseudo-bulk genes (score ≥ 0.4)', 'ax.set_title(f"STRING, {len(genes)} pseudo-bulk genes (score ≥ 0.4)'),
    ('inputs=[str(TIERS),str(JOUT)]', 'inputs=[str(TIERS),str(JOUT),APIJ]'),
    ('note="Figure 5C STRING (v12, mouse, score >= 0.4) network of the 50 pseudo-bulk genes, frozen query")',
     'note=f"R17 {DR.VARIANT} mirror. Supplementary build key S20C: STRING (v12, mouse, score >= 0.4) network of the {len(genes)} pseudo-bulk genes, LB2 query")'),
    ('pos=nx.spring_layout(G,seed=7,k=1.1)\n', 'pos=nx.spring_layout(G,seed=7,k=1.1)\n# R22 (R-L2-30): a node lying on an edge it is not part of (Dcx on Pde10a-Pde8b) is moved off that edge, perpendicular to it\n_span=max(np.ptp([v[0] for v in pos.values()]), np.ptp([v[1] for v in pos.values()])); _thr=0.09*_span\nfor _it in range(50):\n    _mv=False\n    for _u,_v in G.edges():\n        _a,_b=np.asarray(pos[_u],float),np.asarray(pos[_v],float); _d=_b-_a; _L=np.hypot(*_d)\n        for _w in G.nodes():\n            if _w in (_u,_v): continue\n            _c=np.asarray(pos[_w],float); _t=float((_c-_a)@_d)/_L**2\n            if not 0.05<_t<0.95: continue\n            _q=_a+_t*_d; _r=_c-_q; _dist=np.hypot(*_r)\n            if _dist<_thr:\n                _n=_r/_dist if _dist>1e-9 else np.array([-_d[1],_d[0]])/_L\n                pos[_w]=_q+_n*_thr*1.05; _mv=True; print(f"  R22: moved {_w} off the edge {_u}-{_v} ({_dist/_span:.3f} -> {_thr*1.05/_span:.3f} of the span)")\n    if not _mv: break\n'),   # R22 (2026-12-09)
    ('mp.Patch(color="#E69F00",label="Dp140-loss Down")', 'mp.Patch(color="#E69F00",label="lower in mdx52")'),   # R22 (2026-12-09)
    ('mp.Patch(color="#009E73",label="Dp140-loss Up")', 'mp.Patch(color="#009E73",label="higher in mdx52")'),   # R22 (2026-12-09)
    ('ax.set_title(f"STRING, {len(genes)} pseudo-bulk genes (score ≥ 0.4)\\n{ppi[\'number_of_edges\']} edges vs {ppi[\'expected_number_of_edges\']} expected, p={ppi_p_str}",fontsize=7)', 'ax.set_title(f"STRING, {len(genes)} pseudo-bulk genes (score ≥ 0.4)",fontsize=7,pad=12)   # R22 (R-L2-76): second line drawn below it with the exponent attached\nfrom _psup import ptext\nptext(ax, 0.5, 1.0, ppi_p, prefix=f"{ppi[\'number_of_edges\']} edges vs {ppi[\'expected_number_of_edges\']} expected, p=", fontsize=7, transform=ax.transAxes, ha="center", va="bottom")'),   # R22 (2026-12-09)
    ('from _psup import ptext\n', "from _psup import ptext\nfrom decimal import Decimal as _D, ROUND_HALF_UP as _HU\ndef _hu2(v):   # R24 (R-L1-28, audit W-04): two significant digits rounded half up from the decimal value, as the legend (4.65e-08 -> 4.7e-08; float rounding gave 4.6)\n    d = _D(repr(float(v))); e = d.adjusted(); return float(d.scaleb(-e).quantize(_D('0.1'), _HU).scaleb(e))\n"),   # R24 (2026-12-10) R-L1-28
    ('ptext(ax, 0.5, 1.0, ppi_p, prefix=', 'ptext(ax, 0.5, 1.0, _hu2(ppi_p), prefix='),   # R24 (2026-12-10) R-L1-28
])


# Supplementary build key S22: per-cell-type steps against human DP140 detection (M10 of the mirror)
RECIPES["plot_s22_gradient_panels.py"] = (f"{R}/Analysis/2026-10-13_dp140_gradient_vs_decline/plot_s22_gradient_panels.py", [
    ('PTS = f"{HERE}/results/paired_points.tsv"', 'PTS = DR.mirror("2026-10-13_dp140_gradient_vs_decline/results/paired_points.tsv")'),
    ('COR = f"{HERE}/results/correlations.tsv"', 'COR = DR.mirror("2026-10-13_dp140_gradient_vs_decline/results/correlations.tsv")'),
    ('PANELS = f"{ROOT}/Manuscript/Figures/composite_nc_trial_v4/panels"', 'PANELS = drfig.PANELS\nNDOWN = drfig.counts()["cw_down"]'),
    ('STEPLAB = {"step140": "Dp140-loss step of Down-113\\n(mdx23 − mdx52)", "step427": "Dp427-only step of Down-113\\n(WT − mdx23)"}',
     'STEPLAB = {"step140": f"Dp140-loss step of Down-{NDOWN}\\n(mdx23 − mdx52)", "step427": f"Dp427-only step of Down-{NDOWN}\\n(WT − mdx23)"}'),
    ('YLIM = (-0.07, 0.38)',
     '_mm = pts[(pts.version == "many-to-one") & pts.set.isin(list(SETLAB))]\n'
     'YLIM = (min(-0.07, float(np.floor((min(_mm.step140.min(), _mm.step427.min()) - 0.02) * 100) / 100)), max(0.38, float(np.ceil((max(_mm.step140.max(), _mm.step427.max()) + 0.06) * 100) / 100)))   # R17: as before (-0.07, 0.38) unless the data pass it\n'
     'print("YLIM", YLIM)'),
    ('    assert len(m) == 15\n    c12, c15 = stat(key, "collapsed", step), stat(key, "many-to-one", step)\n    assert c12.n == 12 and c15.n == 15',
     '    c12, c15 = stat(key, "collapsed", step), stat(key, "many-to-one", step)\n    assert len(m) == c15.n; print(key, step, "classes", int(c12.n), "types", int(c15.n))'),
    ('    st = ax.text(0.02, 0.99, f"12 classes: Spearman ρ = {r2(c12.r)}, {p2(c12.p_perm)}\\n"\n'
     '                        f"15 types: ρ = {r2(c15.r)}, {p2(c15.p_perm)}",',
     '    st = ax.text(0.02, 0.99, f"{int(c12.n)} classes: Spearman ρ = {r2(c12.r)}, {p2(c12.p_perm)}\\n"\n'
     '                        f"{int(c15.n)} types: ρ = {r2(c15.r)}, {p2(c15.p_perm)}",'),
    ('note=f"Figure S22 build key:', 'note=f"R17 {DR.VARIANT} mirror. Supplementary build key S22:'),
    ('points = 15 mouse types (many-to-one), text = Spearman over 12 classes (collapsed, primary) and 15 types"',
     'points = {int(c15.n)} mouse types (many-to-one), text = Spearman over {int(c12.n)} classes (collapsed, primary) and {int(c15.n)} types"'),
    ('Human nuclei with DP140 (%', 'Human nuclei with Dp140 (%'),   # R22 (2026-12-09)
    ('figprov.apply_arial()\n', 'figprov.apply_arial()\nplt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels\n'),   # R22 (2026-12-09)
    ('    ax.set_yticks([0, 0.1, 0.2, 0.3]);', '    ax.set_yticks([-0.1, 0, 0.1, 0.2, 0.3]);   # R22 (R-L2-75): a tick below zero, where ODC lies\n   '),   # R22 (2026-12-09)
    ('[SHORT[t] for t in m.mouse_type]', 'list(m.mouse_type)   # R22 (R-L2-75): the cell-type names of the legend and Fig. 4d (PN_ and IN_ prefixes kept)\n                         '),   # R22 (2026-12-09)
    ('        if a_.arrow_patch is not None and np.hypot(dx, dy) <= 9.5:', '        if a_.arrow_patch is not None and np.hypot(dx, dy) <= 6.5 and a_.get_text() not in RELAXED:   # R22 (R-L2-50): a label beside another marker keeps its leader line'),   # R22 (2026-12-09)
    ('RECT = [0.14, 0.23, 0.65, 0.74]', 'RECT = [0.155, 0.23, 0.635, 0.74]   # R22: the "−0.1" tick label is wider; the y-axis title stays on the page (same rectangle in all four panels)'),   # R22 (2026-12-09)
    ('    for a_ in anns:   # no leader line for a label that sits next to its point\n', '    _OVR = {("v4_s22a_step140_vs_dp140_FCtx1_PacBio", "IN_Vip"): (0, 7, "center", "bottom")}   # R22 (R-L2-50): the automatic place sat on the IN_Sst leader line; above its point, with a leader line\n    for a_ in anns:\n        if (stem, a_.get_text()) in _OVR:\n            _dx, _dy, _ha, _va = _OVR[(stem, a_.get_text())]; a_.set_position((_dx, _dy)); a_.set_ha(_ha); a_.set_va(_va); RELAXED.add(a_.get_text())\n    _ov = [c for c in check_labels(fig, ax, anns, m.x.values, m[step].values, [st, leg], ambiguity=False) if c[0] in [k[1] for k in _OVR if k[0] == stem]]\n    assert not _ov, _ov\n    for a_ in anns:   # no leader line for a label that sits next to its point\n'),   # R22 (2026-12-09)
    ('        ax.scatter(s.x, s[step], s=14, color=GCOL[g], edgecolor="black", lw=0.3, zorder=3, label=GLAB[g])', '        ax.scatter(s.x, s[step], s=14, color=GCOL[g], edgecolor="black", lw=0.3, zorder=2.9 if g == "glia" else 3, label=GLAB[g])   # R24 (R-L2-54): glia below, IN_Vip no longer under ODC; labels stay on top'),   # R24 (2026-12-10) R-L2-54
])

# Supplementary build key S8C: BrainSpan module of the cell-wise Down and Up sets (LB1 g14 of the mirror)
RECIPES["plot_s8_brainspan_cw_module.py"] = (f"{CWP}/plot_s8_brainspan_cw_module.py", [
    ('("Down_MGIstrict", "#E69F00", "Down-113, LOWESS"), ("Up_MGIstrict", "#009E73", "Up-23, LOWESS")',
     '("Down_MGIstrict", "#E69F00", f"Down-{NC[\'cw_down\']}, LOWESS"), ("Up_MGIstrict", "#009E73", f"Up-{NC[\'cw_up\']}, LOWESS")'),
    ('f"S8 CW Down-113 / Up-23 BrainSpan module;', 'f"R17 {DR.VARIANT} mirror. S8C CW Down-{NC[\'cw_down\']} / Up-{NC[\'cw_up\']} BrainSpan module;'),
    ('XL = ["8 pcw", "18", "birth"', 'XL = ["8 pcw", "18 pcw", "birth"'),   # R22 (2026-12-09)
    ('from statsmodels.nonparametric.smoothers_lowess import lowess\n', 'from statsmodels.nonparametric.smoothers_lowess import lowess\nplt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62, R-L2-71): U+2212 in tick labels; "18 pcw" carries its unit\n'),   # R22 (2026-12-09)
])


# Supplementary build key S9: global UMAP of all nuclei of the all-nuclei object (L01 of the mirror). The reinstated nuclei
# (umap_source = transferred in L01_nuclei_metadata.csv.gz; fetched by M00 into rerun/_fetched/L01/, placed in the mirror at
# 2026-04-27_results_inventory/S4_scCODA/ by M00_place_fetched.py after the fetch-map row was added in stage 3 B1, 2026-10-22) sit at their transferred coordinates and are drawn as a black overlay in both panels; the
# nuclei without a cell type (not analysis-eligible: unassigned or pending) are drawn in grey in panel B. The composite used
# the fixed-name SupFig02/sfig2a/b files; new v4 names v4_s9a_umap_by_sample and v4_s9b_umap_by_celltype.
RECIPES["_S2_mouse_umaps.py"] = (f"{FF}/_S2_mouse_umaps.py", [
    (('ROOT = "' + os.environ["DMD_ROOT"] + '"; SRC = f"{ROOT}/Analysis/2026-09-03_full_reaudit/L_panel_data/data/mouse_umap.csv"'),
     'ROOT = None; SRC = DR.mirror("2026-09-03_full_reaudit/L_panel_data/data/mouse_umap.csv")\n'
     'META = DR.mirror("2026-04-27_results_inventory/S4_scCODA/L01_nuclei_metadata.csv.gz")   # placed by M00_place_fetched.py (fetch-map row, stage 3 B1)'),
    ('OUTD = f"{ROOT}/Manuscript/Figures/figures_for_final/SupFig02"', 'OUTD = None   # R17: panel folder only'),
    ('d = pd.read_csv(SRC).sample(frac=1, random_state=0); figprov.apply_arial()',
     'd = pd.read_csv(SRC).sample(frac=1, random_state=0); figprov.apply_arial()\n'
     '_m = pd.read_csv(META, usecols=["barcode", "UMAP_1", "UMAP_2", "umap_source", "cell_type"]).set_index("barcode")\n'
     'assert len(_m) == len(d) == DR.manifest()["nuclei"]["all_total"] and set(_m.index) == set(d.cell), "L01 metadata and mouse_umap.csv differ"\n'
     'assert np.allclose(_m.loc[d.cell, "UMAP_1"].values, d.UMAP_1.values) and np.allclose(_m.loc[d.cell, "UMAP_2"].values, d.UMAP_2.values), "UMAP coordinates differ"\n'
     'd["reinstated"] = (_m.loc[d.cell, "umap_source"].values == "transferred")\n'
     'print("nuclei", len(d), "reinstated (transferred coordinates)", int(d.reinstated.sum()), "without cell type", int(d.celltype.isna().sum()))'),
    ('    ax.scatter(dd.UMAP_1, dd.UMAP_2, s=0.4, c=[PAL[c] for c in dd[col]], edgecolor="none", rasterized=True)',
     '    _na = d[d[col].isna()]   # R17: nuclei without a cell type (unassigned or pending), drawn first in grey\n'
     '    if len(_na): ax.scatter(_na.UMAP_1, _na.UMAP_2, s=0.4, c="#d0d0d0", edgecolor="none", rasterized=True)\n'
     '    ax.scatter(dd.UMAP_1, dd.UMAP_2, s=0.4, c=[PAL[c] for c in dd[col]], edgecolor="none", rasterized=True)'),
    ('    # Same limits as the partner panel of this pair, by the same rule',
     '    _r = d[d.reinstated]   # R17: reinstated nuclei at their transferred coordinates, on top in both panels\n'
     '    ax.scatter(_r.UMAP_1, _r.UMAP_2, s=1.0, c="black", edgecolor="none", rasterized=True, zorder=4)\n'
     '    from matplotlib.lines import Line2D as _L2\n'
     '    _extra = ([_L2([0], [0], marker="o", ls="", ms=2.4, color="#d0d0d0", label=f"no type ({len(_na):,})")] if len(_na) else []) + [_L2([0], [0], marker="o", ls="", ms=2.4, color="black", label=f"reinstated ({len(_r):,})")]\n'
     '    # Same limits as the partner panel of this pair, by the same rule'),
    ('ax.set_ylim(d.UMAP_2.min() - _py, d.UMAP_2.max() + _py)',
     'ax.set_ylim(d.UMAP_2.min() - _py, d.UMAP_2.max() + 2.2 * _py)   # R17: room above the cloud for the flag key; the x range sets the scale under the equal aspect, so the cloud keeps its size (same rule in A and B)'),
    ('labelspacing=0.28, borderaxespad=0, handlelength=0.6)',
     'labelspacing=0.28, borderaxespad=0, handlelength=0.6)\n'
     '    ax.add_artist(ax.get_legend())   # R17: the flag entries go in a second key in the empty upper-left corner (beside the 20-type key they ran off the page)\n'
     '    ax.legend(handles=_extra, fontsize=6, frameon=False, loc="upper left", handletextpad=0.15, borderaxespad=0.05, labelspacing=0.1, handlelength=0.6)'),
    ('ax.set_title("by animal" if col == "Sample" else "by cell type (20 types)", fontsize=7)',
     'ax.set_title(f"by animal (n={len(d):,})" if col == "Sample" else f"by cell type ({len(cats)} types)", fontsize=7)'),
    ('figprov.save_figure(fig, f"{OUTD}/{out}", inputs=[SRC], script=__file__, note=f"S2{name} redrawn locally; figsize={FS}",',
     'figprov.save_figure(fig, drfig.panel(out), inputs=[SRC, META], script=__file__, note=f"R17 {DR.VARIANT} mirror. Supplementary build key S9{name}: {len(d):,} nuclei, {int(d.reinstated.sum())} reinstated at transferred coordinates (black), {int(d.celltype.isna().sum())} without a cell type; figsize={FS}",'),
    ('("A", "Sample", plt.cm.tab20, "sfig2a_umap_by_sample", PAIR), ("B", "celltype", plt.cm.tab20, "sfig2b_umap_by_ident", PAIR)',
     '("A", "Sample", plt.cm.tab20, "v4_s9a_umap_by_sample", PAIR), ("B", "celltype", plt.cm.tab20, "v4_s9b_umap_by_celltype", PAIR)'),
    ('label=f"reinstated ({len(_r):,})")]', 'label=f"label transfer ({len(_r):,})")]'),   # R22 (2026-12-09)
    ('d = pd.read_csv(SRC).sample(frac=1, random_state=0); figprov.apply_arial()\n', 'd = pd.read_csv(SRC).sample(frac=1, random_state=0); figprov.apply_arial()\nplt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels\n'),   # R22 (2026-12-09)
    ('    for i, c in enumerate(cats):\n', '    _num = []   # R22 (R-L2-50): numerals collected, separated where they overlap, then drawn\n    for i, c in enumerate(cats):\n'),   # R22 (2026-12-09)
    ('            ax.text(_sub.UMAP_1.median(), _sub.UMAP_2.median(), str(i + 1), fontsize=6, fontweight="bold", ha="center", va="center",\n                    path_effects=[pe.withStroke(linewidth=1.6, foreground="white")], zorder=5)\n', '            _num.append([_sub.UMAP_1.median(), _sub.UMAP_2.median(), str(i + 1)])\n'),   # R22 (2026-12-09)
    ('    _r = d[d.reinstated]   # R17:', '    _R = d.UMAP_1.max() - d.UMAP_1.min()\n    for _it in range(200):   # push overlapping numeral pairs apart vertically (box about 0.04 R per digit wide, 0.065 R high)\n        _moved = False\n        for _a in range(len(_num)):\n            for _b in range(_a + 1, len(_num)):\n                _wx = 0.02 * _R * (len(_num[_a][2]) + len(_num[_b][2])) + 0.01 * _R; _hy = 0.065 * _R\n                _dx = _num[_b][0] - _num[_a][0]; _dy = _num[_b][1] - _num[_a][1]\n                if abs(_dx) < _wx and abs(_dy) < _hy:\n                    _sh = (_hy - abs(_dy)) / 2 + 1e-3; _sg = 1 if _dy >= 0 else -1\n                    _num[_b][1] += _sg * _sh; _num[_a][1] -= _sg * _sh; _moved = True\n        if not _moved: break\n    for _x, _y, _t in _num:\n        ax.text(_x, _y, _t, fontsize=6, fontweight="bold", ha="center", va="center", path_effects=[pe.withStroke(linewidth=1.6, foreground="white")], zorder=5)\n    _r = d[d.reinstated]   # R17:'),   # R22 (2026-12-09)
    ('ax.set_ylabel("UMAP 2", fontsize=6.5); ax.tick_params(labelsize=6)', 'ax.set_ylabel("UMAP 2", fontsize=6.5, labelpad=2.5); ax.tick_params(labelsize=6); ax.tick_params(axis="y", pad=2)   # R23 (left edge): the y-axis title started left of the page; tick-label pad 2 pt and label pad 2.5 pt as Fig. 4a, axes rectangle unchanged (Supplementary Fig. 9a, 9b)'),   # R23 (2026-12-09)
])


# Supplementary build key S16: Gandal 2018 cross-disorder concordance of the signature (MGI strict join). The orthology map
# comes from the retargeted analysis_00 (M07a output of the mirror); the composite used the fixed-name
# Fig04/fig4_supp_Gandal_concordance file (composite/FigureS16.yaml); new v4 name v4_s16_gandal_concordance.
RECIPES["_A6_gandal_crossdisorder.py"] = (f"{FF}/_A6_gandal_crossdisorder.py", [
    (('F3 = ("' + os.environ["DMD_ROOT"] + '/Analysis/"\n      "2026-04-27_results_inventory/F3_DP140_effect_genes/"\n      "F3_v5_DP140_effect_136.csv")'),
     'F3 = DR.mirror(DS.F3)\nNCW = drfig.counts()["cw_called"]'),
    ('OUT_CSV = os.path.join(ANALYSIS_DIR, "A6_Gandal_cross_disorder.csv")', 'OUT_CSV = None   # R17: the table is not written (an original analysis folder)'),
    (('FIG_DIR = ("' + os.environ["DMD_ROOT"] + '/Manuscript/"\n           "Figures/figures_for_final/Fig04")\nos.makedirs(FIG_DIR, exist_ok=True)'),
     'FIG_DIR = None   # R17: --out required'),
    ('sys.path.insert(0, MGI_DIR)', 'sys.path.insert(0, DR.script_dir("06_gene_sets_genetics/mgi_strict_orthology"))   # R17: the retargeted copies (orthology map of the mirror)'),
    ('out_csv.to_csv(OUT_CSV, index=False)\nprint(f"\\nWrote {OUT_CSV}")', 'pass   # R17: no table written'),
    ('panels = [("136-gene cell-wise signature (n=136)", full_stats),', 'panels = [(f"{NCW}-gene cell-wise signature (n={NCW})", full_stats),'),
    ('EXP_ASD = 100 * (_a * _q + (1 - _a) * (1 - _q)); assert round(EXP_ASD, 1) == 64.1, EXP_ASD', 'EXP_ASD = 100 * (_a * _q + (1 - _a) * (1 - _q))   # R17: old assert 64.1 is of the old set'),
    ('pdf = A_.out or os.path.join(FIG_DIR, "fig4_supp_Gandal_concordance")', 'pdf = drfig.panel(A_.out)'),
    ('note=f"Figure S16 Gandal 2018 cross-disorder', 'note=f"R17 {DR.VARIANT} mirror. Supplementary build key S16 Gandal 2018 cross-disorder'),
    ('fig, axes = plt.subplots(1, 2, figsize=FS, sharey=True, constrained_layout=True)   # Figure S8, 3x1 cell\n', '# R22 (R-L2-79, R-L2-33): the two sub-plots become panels a and b (one file each, same page and axes rectangle), the disorders\n# follow the order of the title (ASD, BD, SCZ), and the concordance expected from the two sign margins (independence) is drawn\n# for every full-set bar with its two-sided Fisher exact p on the 2x2 table of mouse sign by human sign\nDPLOT = ["ASD", "BD", "SCZ"]\nEXP = {}\nfor _d in DPLOT:\n    _v = out.dropna(subset=[f"{_d}_concordant"]); _md = _v.dp140_loss_sign < 0; _hd = _v[f"{_d}_log2FC"] < 0\n    _a = float(_md.mean()); _q = float(_hd.mean())\n    _tab = [[int((_md & _hd).sum()), int((_md & ~_hd).sum())], [int((~_md & _hd).sum()), int((~_md & ~_hd).sum())]]\n    EXP[_d] = (100 * (_a * _q + (1 - _a) * (1 - _q)), float(stats.fisher_exact(_tab)[1]), _tab, len(_v))\n    print(f"{_d} expected concordance under independence: {EXP[_d][0]:.2f}% (mouse down {_a:.3f}, {_d} down {_q:.3f}; n={len(_v)}); Fisher two-sided p={EXP[_d][1]:.3g}; table {_tab}")\nFS1 = cell(3, 2, cols=6)\nfigs = [plt.figure(figsize=FS1) for _ in range(2)]; axes = [_f.add_axes([0.155, 0.115, 0.83, 0.735]) for _f in figs]; fig = figs[0]\n'),   # R22 (2026-12-09)
    ('    xs = np.arange(len(disorders))\n    pcts = [st[d][2] for d in disorders]\n    colors = [ASD_ORANGE if d == "ASD" else GREY for d in disorders]\n', '    xs = np.arange(len(DPLOT))\n    pcts = [st[d][2] for d in DPLOT]\n    colors = [ASD_ORANGE if d == "ASD" else GREY for d in DPLOT]\n'),   # R22 (2026-12-09)
    ('    ax.set_xticklabels(disorders, fontsize=6.5)', '    ax.set_xticklabels(DPLOT, fontsize=6.5)'),   # R22 (2026-12-09)
    ('    ax.set_ylim(0, 100)\n', '    ax.set_ylim(0, 108)\n'),   # R22 (2026-12-09)
    ('    for i, d in enumerate(disorders):\n', '    for i, d in enumerate(DPLOT):\n'),   # R22 (2026-12-09)
    ('        ax.text(i, pcts[i] + 2.5, f"{pct:.1f}%\\n{k}/{n}\\n{ptxt}",', '        _top = max(pcts[i], EXP[d][0]) if ax is axes[0] else pcts[i]   # labels start above the dotted segment\n        ax.text(i, _top + 2.5, f"{pct:.1f}%\\n{k}/{n}\\n{ptxt}",'),   # R22 (2026-12-09)
    ('axes[1].set_ylabel("")\n', ''),   # R22 (2026-12-09)
    ('_v = out.dropna(subset=["ASD_concordant"]); _a = float((_v.dp140_loss_sign < 0).mean()); _q = float((_v.ASD_log2FC < 0).mean())\nEXP_ASD = 100 * (_a * _q + (1 - _a) * (1 - _q))   # R17: old assert 64.1 is of the old set\naxes[0].hlines(EXP_ASD, -0.31, 0.31, color="black", lw=0.9, ls=":", zorder=4)\naxes[0].text(0, EXP_ASD - 1.5, f"{EXP_ASD:.1f}%\\nexpected", ha="center", va="top", fontsize=6)\nprint(f"ASD expected concordance under independence: {EXP_ASD:.2f}% (mouse down {_a:.3f}, ASD down {_q:.3f})")\n', 'from matplotlib.lines import Line2D as _L2\nfor i, d in enumerate(DPLOT):\n    axes[0].hlines(EXP[d][0], i - 0.31, i + 0.31, color="black", lw=0.9, ls=":", zorder=4)\nfor _ax, _full in zip(axes, (True, False)):\n    _h = [_L2([0], [0], color="black", ls="--", lw=0.9, alpha=0.7, label="50%")] + ([_L2([0], [0], color="black", ls=":", lw=0.9, label="expected from the two sign margins")] if _full else [])\n    _ax.legend(handles=_h, loc="upper center", ncol=2, frameon=False, fontsize=6, handlelength=1.8, borderaxespad=0.1, columnspacing=1.0)\n'),   # R22 (2026-12-09)
    ('pdf = drfig.panel(A_.out)\nfigprov.save_figure(fig, pdf, inputs=[GANDAL, F3, _SFARI_CSV, OUT_MAP, HGNC_TXT], script=__file__, savefig_kwargs={"bbox_inches": None},\n                    note=f"R17 {DR.VARIANT} mirror. Supplementary build key S16 Gandal 2018 cross-disorder directional concordance, MGI strict 1:1 join (Ensembl, else Entrez, else HGNC symbol); figsize={FS}")\n', 'for _f, _sfx, _what in zip(figs, ("a", "b"), ("full set", "SFARI Score 1+2 subset")):\n    pdf = drfig.panel(A_.out + "_" + _sfx)\n    figprov.save_figure(_f, pdf, inputs=[GANDAL, F3, _SFARI_CSV, OUT_MAP, HGNC_TXT], script=__file__, savefig_kwargs={"bbox_inches": None},\n                        note=f"R22 {DR.VARIANT} mirror. Supplementary build key S16{_sfx.upper()} ({_what}) Gandal 2018 cross-disorder directional concordance, MGI strict 1:1 join (Ensembl, else Entrez, else HGNC symbol); margin-expected concordance and Fisher p (full set): " + "; ".join(f"{d} {EXP[d][0]:.1f}% p={EXP[d][1]:.2g}" for d in DPLOT) + f"; figsize={FS1}")\n'),   # R22 (2026-12-09)
    ('        ax.text(i, _top + 2.5, f"{pct:.1f}%\\n{k}/{n}\\n{ptxt}",\n                ha="center", va="bottom", fontsize=6)\n', '        from _psup import ptext   # R22 (R-L2-76): exponent kept against its mantissa\n        _tp = ptext(ax, i, _top + 2.5, p, ha="center", va="bottom", fontsize=6)\n        ax.annotate(f"{pct:.1f}%\\n{k}/{n}", xy=(0.5, 1), xycoords=_tp, xytext=(0, 2.6 if p < 0.001 else 0.6), textcoords="offset points", ha="center", va="bottom", fontsize=6, linespacing=1.2)\n'),   # R22 (2026-12-09)
])

# Supplementary build key S18: ligand/receptor dot plots (L10 dot data of the mirror). The composite used the fixed-name
# Fig07/sfig11_LR_dotplot_genotype and SupFig11/S11_ligand_dotplot_by_celltype (composite/FigureS18.yaml); new v4 names.
RECIPES["_S10AB_LR_dotplots.py"] = (f"{FF}/_S10AB_LR_dotplots.py", [
    (('ROOT = "' + os.environ["DMD_ROOT"] + '"; R = f"{ROOT}/Analysis/2026-06-19_additional_9_analyses/results/results_S11"'),
     'ROOT = None; R = DR.mirror("2026-06-19_additional_9_analyses/results/results_S11")'),
    ('OUTA = f"{ROOT}/Manuscript/Figures/figures_for_final/Fig07/sfig11_LR_dotplot_genotype"; OUTB = f"{ROOT}/Manuscript/Figures/figures_for_final/SupFig11/S11_ligand_dotplot_by_celltype"',
     'OUTA = OUTB = None   # R17: --out required'),
    ('A_ = ap.parse_args()', 'A_ = ap.parse_args(); A_.out = drfig.panel(A_.out)'),
    ('note=f"Figure S10A LR genes in PN_L6_Htr2c by genotype;', 'note=f"R17 {DR.VARIANT} mirror. Supplementary build key S18A LR genes in PN_L6_Htr2c by genotype;'),
    ('note=f"Figure S10B ligand genes by cell type in WT;', 'note=f"R17 {DR.VARIANT} mirror. Supplementary build key S18B ligand genes by cell type in WT;'),
    ('    sc = dot(ax, dB, cts, genes); ax.set_title("Scaled ligand expression across mPFC cell types (WT)", fontsize=7)', '    sc = dot(ax, dB, cts, genes); ax.set_title("Scaled ligand expression across mPFC cell types (WT)", fontsize=7)\n    _cb = fig.colorbar(sc, ax=ax, fraction=0.04, pad=0.015, shrink=0.6, aspect=12); _cb.set_label("scaled expression", fontsize=6); _cb.ax.tick_params(labelsize=6)   # R22 (R-L2-36): panel b has its own colour scale (z across the 20 types spans a wider range than in a); the dot-size key is that of a'),   # R22 (2026-12-09)
    ('figprov.apply_arial()\n', 'figprov.apply_arial()\nplt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels\n'),   # R22 (2026-12-09)
    ('    cts = sorted(dB.group.unique(), key=lambda c: (0 if c.startswith("PN") else 1 if c.startswith("IN") else 2, c))', '    cts = ["PN_L23_IT", "PN_L4_IT", "PN_L5_IT", "PN_L6_IT", "PN_L6_Htr2c", "PN_L6_CT", "IN_Pvalb", "IN_Sst", "IN_Vip", "IN_Lamp5", "IN_Cck",\n           "Astrocyte", "ODC", "OPC", "Microglia", "Endothelial", "Pericyte", "Fibroblast", "Meningeal", "Ependymal"]   # R24 (R-L2-58): the order of Supplementary Fig. 20 (ORDER of plot_S20_diff_heatmap.py)\n    assert sorted(dB.group.unique()) == sorted(cts), sorted(dB.group.unique())'),   # R24 (2026-12-10) R-L2-58
])


# Figure 3d: human-mouse sub-cluster marker correspondence (panel S15A of _S13S14S15_supp_panels.py). The human rows are read
# from the human table (unchanged); the mouse rows were typed into the script (old PN_L6_Htr2c nuclei) and are computed here
# from the mirror's PN_L6_Htr2c_extra_genes.csv, the table of Figure 3c (fraction of nuclei with a count > 0, in %).
RECIPES["_S13S14S15_supp_panels.py"] = (f"{FF}/_S13S14S15_supp_panels.py", [
    ('A_ = ap.parse_args(); figprov.apply_arial()', 'A_ = ap.parse_args(); figprov.apply_arial(); A_.out = drfig.panel(A_.out)\n'
     'if A_.panel != "S15A": raise SystemExit("R17 copy: --panel S15A only (the mouse rows of Figure 3d); the other panels are human")'),
    ('    mou = np.array([[98, np.nan, 5, 0, 6], [84, np.nan, 1, 0, 0], [79, np.nan, 8, 0, 1], [3, np.nan, 67, 0, 3]])',
     '    import pandas as _pd   # R17: mouse rows from the mirror (Figure 3c table), sc3 to sc0; HTR2C not shown for mouse, as before\n'
     '    _EX = DR.mirror("2026-09-03_full_reaudit/K_pb_modules/data/PN_L6_Htr2c_extra_genes.csv"); _ex = _pd.read_csv(_EX)\n'
     '    mou = np.array([[np.nan if g == "HTR2C" else round(100 * float((_ex.loc[_ex.subcluster.astype(str) == str(i), g[0] + g[1:].lower()] > 0).mean())) for g in HG] for i in [3, 2, 1, 0]])\n'
     '    print("mouse rows sc3..sc0 (TSHZ2, HTR2C, RORB, SYT6, FEZF2):", mou.tolist())'),
    ('         "S15 human and mouse deep-layer sub-cluster correspondence", [f"{N}/data/subcluster/FCtx_L56_subclusters.csv"], FS)',
     '         f"R17 {DR.VARIANT} mirror. Figure 3d human and mouse deep-layer sub-cluster correspondence; mouse rows {mou.tolist()}", [f"{N}/data/subcluster/FCtx_L56_subclusters.csv", _EX], FS)'),
    ('A_ = ap.parse_args(); figprov.apply_arial(); A_.out = drfig.panel(A_.out)\nif A_.panel != "S15A": raise SystemExit("R17 copy: --panel S15A only (the mouse rows of Figure 3d); the other panels are human")\n', 'A_ = ap.parse_args(); figprov.apply_arial(); A_.out = drfig.panel(A_.out)\nplt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels\nif A_.panel != "S15A": raise SystemExit("R17 copy: --panel S15A only (the mouse rows of Figure 3d); the other panels are human")\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('    sets = [("DMD locus", "DMD", "#34495e"), ("Dp427 5\' proxy", "Dp427", "#2e86c1"),\n            ("Dp140 first exon", "Dp140", "#c0392b"), ("Dp71 first exon", "Dp70", "#CC79A7")]   # isoform colours fixed across S1D, S2B, S3C, S3D (r4 PD-r4-406)\n    _MK = {"DMD locus": "o", "Dp427 5\' proxy": "s", "Dp140 first exon": "D", "Dp71 first exon": "^"}   # shape and line style as well as colour (r4 PD-r4-404)\n    _LS = {"DMD locus": "-", "Dp427 5\' proxy": "--", "Dp140 first exon": "-", "Dp71 first exon": ":"}\n    _SH = {"DMD locus": r"$\\mathit{DMD}$", "Dp427 5\' proxy": "Dp427", "Dp140 first exon": "Dp140", "Dp71 first exon": "Dp71"}\n', '    sets = [("DMD locus", "DMD", "#34495e"), ("DP427 5\' proxy", "Dp427", "#2e86c1"),\n            ("DP140 first exon", "Dp140", "#c0392b"), ("DP71 first exon", "Dp70", "#CC79A7")]   # isoform colours fixed across S1D, S2B, S3C, S3D (r4 PD-r4-406)\n    _MK = {"DMD locus": "o", "DP427 5\' proxy": "s", "DP140 first exon": "D", "DP71 first exon": "^"}   # shape and line style as well as colour (r4 PD-r4-404)\n    _LS = {"DMD locus": "-", "DP427 5\' proxy": "--", "DP140 first exon": "-", "DP71 first exon": ":"}\n    _SH = {"DMD locus": "DMD", "DP427 5\' proxy": "DP427", "DP140 first exon": "DP140", "DP71 first exon": "DP71"}\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('    axes[0].set_ylabel("Dp140+ nuclei (%)", fontsize=6.5)\n', '    axes[0].set_ylabel("DP140+ nuclei (%)", fontsize=6.5)\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('    axes[0].text(0.02, 0.99, "OR 1.95, 1.85 and 1.92 where estimable, all p>0.12\\n(FCtx2 PacBio: one Dp140+ deep-layer nucleus in total)\\nNanopore, both donors: Cochran–Mantel–Haenszel OR 1.86, p=0.072",\n', '    axes[0].text(0.02, 0.99, "OR 1.95, 1.85 and 1.92 where estimable, all p>0.12\\n(FCtx2 PacBio: one DP140+ deep-layer nucleus in total)\\nNanopore, both donors: Cochran–Mantel–Haenszel OR 1.86, p=0.072",\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('    axes[1].text(0.02, 0.99, "L2/3 and L4, Nanopore: OR 0.93 and 0.92, " + pfmt(1.0),   # R24 (R-L2-49, 2026-12-10): the pooled group is L2/3 with L4, not "upper layers"\n                   # R22 (R-L2-19): the two Nanopore datasets only; R23 (RV-48): in bar order, FCtx1 (7/73 vs 141/1,376, OR 0.929) then FCtx2 (5/101 vs 113/2,115, OR 0.923)\n', '    axes[1].text(0.02, 0.99, "Upper layers: OR 0.92 and 0.93, " + pfmt(1.0),\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('    import pandas as _pd   # R17: mouse rows from the mirror (Figure 3c table), sc3 to sc0; HTR2C not shown for mouse, as before\n', '    import pandas as _pd   # R17: mouse rows from the mirror (Figure 3c table), sc3 to sc0\n    # R22 (R-L2-10, 2026-12-09): the mouse HTR2C cells were left blank (dash). They are now filled from the\n    # Htr2c column of the same table that Figure 3c draws (fraction of nuclei with at least one count).\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('    mou = np.array([[np.nan if g == "HTR2C" else round(100 * float((_ex.loc[_ex.subcluster.astype(str) == str(i), g[0] + g[1:].lower()] > 0).mean())) for g in HG] for i in [3, 2, 1, 0]])\n', '    mou = np.array([[round(100 * float((_ex.loc[_ex.subcluster.astype(str) == str(i), g[0] + g[1:].lower()] > 0).mean())) for g in HG] for i in [3, 2, 1, 0]])\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('    ax.set_ylabel("Dp140+ nuclei (%)", fontsize=6.5); ax.tick_params(labelsize=6); ax.set_ylim(0, 36)\n    ax.set_title("Dp140 in the NP-like and IT-like\\n    sub-clusters", fontsize=7, loc="left")\n', '    ax.set_ylabel("DP140+ nuclei (%)", fontsize=6.5); ax.tick_params(labelsize=6); ax.set_ylim(0, 36)\n    ax.set_title("DP140 in the NP-like and IT-like\\n    sub-clusters", fontsize=7, loc="left")\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
    ('for g in HG] for i in [3, 2, 1, 0]])\n    print("mouse rows sc3..sc0 (TSHZ2, HTR2C, RORB, SYT6, FEZF2):", mou.tolist())\n', 'for g in HG] for i in [0, 1, 2, 3]])   # R24 (R-L2-27): mouse rows sc0 to sc3, in the order of the human rows\n    print("mouse rows sc0..sc3 (TSHZ2, HTR2C, RORB, SYT6, FEZF2):", mou.tolist())\n'),   # R24 (2026-12-10) R-L2-27
    ('    rows = [f"human {c} {NAME[c]}" for c in CL] + [f"mouse sc{i}" for i in [3, 2, 1, 0]]\n', '    _MNAME = {0: "IT-like", 1: "NP-like", 2: "NP-like", 3: "NP-like"}   # R24 (R-L2-27): the class names of Figure 3b\n    rows = [f"human {c} {NAME[c]}" for c in CL] + [f"mouse sc{i} {_MNAME[i]}" for i in [0, 1, 2, 3]]\n'),   # R24 (2026-12-10) R-L2-27
    ('    ax.set_xticks(range(len(HG))); ax.set_xticklabels(HG, rotation=90, fontsize=6, style="italic")\n', '    ax.set_xticks(range(len(HG))); ax.set_xticklabels([f"{g}/{g[0] + g[1:].lower()}" for g in HG], rotation=90, fontsize=6, style="italic")   # R24 (R-L2-26): human symbol / mouse symbol, the column holds both species\n'),   # R24 (2026-12-10) R-L2-26
])


# Figure 7d: Hivep2 regulon per mouse (stage 3 figure fixes, 2026-10-22). Until now run_panels.py ran the original
# figures_for_final/_F6_v4_fig7d_hivep2.py through rerun/scripts/new/M12_fig7d_hivep2_hook.py (inputs passed as arguments).
# The title printed p with three decimals ('p=0.005') against 0.0051 in the legend (verify_figures N1); this copy reads the
# same two L11 tables from the mirror and prints p and q with two significant digits (p=0.0051, q=0.56).
RECIPES["_F6_v4_fig7d_hivep2.py"] = (f"{FF}/_F6_v4_fig7d_hivep2.py", [
    (('ap.add_argument("--auc", default="' + os.environ["DMD_ROOT"] + '/Analysis/2026-04-27_results_inventory/F6_SCENIC/F6C_per_mouse_AUC.csv",'),
     'ap.add_argument("--auc", default=DR.mirror("2026-04-27_results_inventory/F6_SCENIC/F6C_per_mouse_AUC.csv"),'),
    (('ap.add_argument("--limma", default="' + os.environ["DMD_ROOT"] + '/Analysis/2026-04-27_results_inventory/F6_SCENIC/F6_limma_dp140_regulon_stats.csv",'),
     'ap.add_argument("--limma", default=DR.mirror("2026-04-27_results_inventory/F6_SCENIC/F6_limma_dp140_regulon_stats.csv"),'),
    (('ap.add_argument("--out", default="' + os.environ["DMD_ROOT"] + '/Manuscript/Figures/composite_nc_trial_v4/panels/v4_fig7d_hivep2_per_mouse")'),
     'ap.add_argument("--out", default="v4_fig7d_hivep2_per_mouse")'),
    ('OUT = A.out\n', 'OUT = drfig.panel(A.out)\n'),
    ('[("p", "italic"), (f"={hp:.3f}, BH ", "normal"), ("q", "italic"), (f"={hq:.2f}", "normal")],',
     '[("p", "italic"), (f"={hp:#.2g}, BH ", "normal"), ("q", "italic"), (f"={hq:#.2g}", "normal")],   # stage 3: two significant digits as in the legend'),
    ('note=(f"Figure 7d (trial v4) Hivep2 regulon AUCell per mouse;', 'note=(f"R17 {DR.VARIANT} mirror (stage 3 copy). Figure 7d Hivep2 regulon AUCell per mouse; title p and q to two significant digits;'),
    ('    [("mdx23 vs mdx52: ", "normal"), ("d", "italic"), (f"={hd:+.2f}", "normal")],\n', '    [("mdx23 − mdx52: ", "normal"), ("d", "italic"), (f"={hd:+.2f}", "normal")],   # R22 (R-L2-61): direction stated as a difference, as in the x label of panel a (mdx52 − mdx23)\n'),   # R22 (2026-12-09), direct edit of the copy folded into the recipe in R23
])

def main(names):
    if not names and os.path.exists(_patch.LOG):
        os.unlink(_patch.LOG)
    for n, (src, reps) in RECIPES.items():
        if names and n not in names:
            continue
        _patch.make(src, reps, name=n)


if __name__ == "__main__":
    main(sys.argv[1:])
