"""Module scores from the pseudobulk-derived gene sets (server_scripts/pb_modules.R on ncnp-trx40).

1. PN_L6_Htr2c per-animal module: PB_Down31 / PB_Up19 / PB_step17 versus the cell-wise CW_Down113,
   genotype means, Welch and exact permutation (mdx23 vs mdx52), normalised to the WT mean.
2. Cell-type by genotype: the DP140-loss step (mdx23 - mdx52, per-animal means) for every cell
   type with >= 20 cells per animal, for PB_Down31 and CW_Down113 (answers "are glia affected as
   much as neurons?").
3. PN_L6_Htr2c subclusters (re-derived; identical sizes to the paper's sc0-sc3): the two genotype
   steps of PB_Down31, and NP / ET / CT / IT marker scores per subcluster.
"""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-03_full_reaudit/K_pb_modules/analysis_pb_modules.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import sys as _sys, os as _os
_sys.path.insert(0, _os.path.expanduser("~/Dropbox/Research/DMD-research/Manuscript/Figures/figures_for_final"))
from _cell import cell  # composite grid; see _cell.py
import os, sys, itertools, argparse, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.expanduser("~/bin")); import figprov
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = None; D = DR.mirror("2026-09-03_full_reaudit/K_pb_modules/data")
NC = drfig.counts()
_RN = {DS.mod(o): o for o in ["PB_Down31", "PB_Up19", "PB_step17", "CW_Down113", "CW_Up23"]}   # new -> old column names (identity in the replay mirrors)
SETS = ["PB_Down31", "PB_Up19", "PB_step17", "CW_Down113", "CW_Up23"]
out = []
def p_(s=""): print(s); out.append(s)
def exact_p(a, b):
    allv = np.concatenate([a, b]); obs = a.mean() - b.mean()
    perms = [allv[list(c)].mean() - np.delete(allv, list(c)).mean() for c in itertools.combinations(range(len(allv)), len(a))]
    return float(np.mean(np.abs(perms) >= abs(obs) - 1e-12))

agg = pd.read_csv(f"{D}/per_animal_celltype_modules.csv").rename(columns=_RN)
pn = agg[agg.celltype == "PN_L6_Htr2c"].copy()
p_("# Pseudobulk-derived module scores\n\n## 1. PN_L6_Htr2c, per animal (mean log-normalised expression of the set; WT mean = 1)")
rows = []
for s in SETS:
    wt = pn.loc[pn.Condition == "WT", s].values; m23 = pn.loc[pn.Condition == "mdx23", s].values; m52 = pn.loc[pn.Condition == "mdx52", s].values
    k = wt.mean(); w = stats.ttest_ind(m23 / k, m52 / k, equal_var=False).pvalue; e = exact_p(m23, m52); kw = stats.kruskal(wt, m23, m52).pvalue
    rows.append(dict(set=s, WT=wt.mean() / k, WT_sd=wt.std(ddof=1) / k, mdx23=m23.mean() / k, mdx23_sd=m23.std(ddof=1) / k, mdx52=m52.mean() / k, mdx52_sd=m52.std(ddof=1) / k,
                     step427=(wt.mean() - m23.mean()) / k, step140=(m23.mean() - m52.mean()) / k, welch_p_23_vs_52=w, exact_p_23_vs_52=e, kruskal_p=kw))
    p_(f"  {s:11s} WT 1.00±{wt.std(ddof=1)/k:.3f}  mdx23 {m23.mean()/k:.3f}±{m23.std(ddof=1)/k:.3f}  mdx52 {m52.mean()/k:.3f}±{m52.std(ddof=1)/k:.3f} | DP427 step {(wt.mean()-m23.mean())/k:+.3f}  DP140 step {(m23.mean()-m52.mean())/k:+.3f} | Welch p={w:.4f} exact p={e:.4f} KW p={kw:.3f}")
pass   # R17: no table written (M02p owns it)

p_("\n## 2. DP140-loss step (mdx23 minus mdx52, per-animal means, WT-normalised) by cell type")
ct_rows = []
ok = agg.groupby("celltype").n_cells.min(); cts = [c for c in ok.index if ok[c] >= 20 and agg[agg.celltype == c].Sample.nunique() == 12]
for c in cts:
    sub = agg[agg.celltype == c]
    r = dict(celltype=c, n_cells_total=int(sub.n_cells.sum()))
    for s in ["PB_Down31", "CW_Down113"]:
        wt = sub.loc[sub.Condition == "WT", s].values; m23 = sub.loc[sub.Condition == "mdx23", s].values; m52 = sub.loc[sub.Condition == "mdx52", s].values; k = wt.mean()
        r[f"{s}_step140"] = (m23.mean() - m52.mean()) / k; r[f"{s}_step427"] = (wt.mean() - m23.mean()) / k
        r[f"{s}_welch_p"] = stats.ttest_ind(m23, m52, equal_var=False).pvalue; r[f"{s}_baseline_WT"] = k
    ct_rows.append(r)
ct = pd.DataFrame(ct_rows).sort_values("PB_Down31_step140", ascending=False)
pass   # R17: no table written
p_(ct[["celltype", "n_cells_total", "PB_Down31_step140", "PB_Down31_welch_p", "CW_Down113_step140", "CW_Down113_welch_p", "PB_Down31_baseline_WT"]].to_string(index=False, float_format=lambda x: f"{x:.3f}"))
exc = ct[ct.celltype.str.startswith("PN")]; glia = ct[ct.celltype.isin(["Astrocyte", "Microglia", "ODC", "OPC"])]; inh = ct[ct.celltype.str.startswith("IN")]
for s in ["PB_Down31", "CW_Down113"]:
    p_(f"  {s}: median DP140 step  excitatory PN {exc[f'{s}_step140'].median():+.3f} (n={len(exc)})  interneurons {inh[f'{s}_step140'].median():+.3f} (n={len(inh)})  glia {glia[f'{s}_step140'].median():+.3f} (n={len(glia)});  Mann-Whitney PN vs glia p={stats.mannwhitneyu(exc[f'{s}_step140'], glia[f'{s}_step140']).pvalue:.3f}")

p_("\n## 3. PN_L6_Htr2c subclusters (re-derived, sizes identical to the paper's sc0-sc3)")
pm = pd.read_csv(f"{D}/PN_L6_Htr2c_subclusters_markers_modules.csv").rename(columns=_RN)
p_(pd.crosstab(pm.subcluster, pm.Condition).to_string())
mk = pm.groupby("subcluster")[["NP", "ET_PT", "CT", "IT", "corticofugal_paper"]].mean()
frac = pm.groupby("subcluster")[[c for c in pm.columns if c.startswith("g_")]].apply(lambda d: (d > 0).mean())
p_("\nmarker-program mean score by subcluster:\n" + mk.round(3).to_string())
key = ["g_Tshz2", "g_Nxph1", "g_Slc17a8", "g_Fezf2", "g_Bcl11b", "g_Crym", "g_Fam84b", "g_Syt6", "g_Foxp2", "g_Cux2", "g_Satb2", "g_Rorb"]
key = [k for k in key if k in frac.columns]
p_("\nfraction of cells expressing (>0) key markers:\n" + frac[key].rename(columns=lambda c: c[2:]).round(2).to_string())
pass   # R17: no table written
sub_rows = []
for sc_, g in pm.groupby("subcluster"):
    for s in ["PB_Down31", "CW_Down113", "PB_step17"]:
        m = g.groupby("Condition")[s].mean(); k = m["WT"]
        sub_rows.append(dict(subcluster=sc_, set=s, WT=1.0, mdx23=m["mdx23"] / k, mdx52=m["mdx52"] / k, step427=(m["WT"] - m["mdx23"]) / k, step140=(m["mdx23"] - m["mdx52"]) / k))
sb = pd.DataFrame(sub_rows)   # R17: no table written
p_("\ngenotype steps by subcluster (cell-level means, WT=1):\n" + sb.pivot(index="subcluster", columns="set", values=["step427", "step140"]).round(3).to_string())

# ---- figures: (D) per-animal PB Down-31 in PN_L6_Htr2c, (E) the DP140-loss step by cell type ----
# Emitted as two files rather than one wide figure split by crop: the crop boundary and the axes
# boundary are not the same line, and a title that overran it put part of panel D's statistics inside
# panel E of the composite.
ap = argparse.ArgumentParser(); ap.add_argument("--panel", default="both", choices=["D", "E", "both"])
ap.add_argument("--figsize", nargs=2, type=float); ap.add_argument("--out")
# v4 options (2026-09-29, author: no CW / PB in the panels). Without them the output is the third-version panel.
ap.add_argument("--set-name", default="PB Down-31", help="set name drawn in the panel text")
ap.add_argument("--set-qual", default="", help="qualifier after the set name in the axis label, e.g. ' (animal-level)'")
ap.add_argument("--axes-rect", nargs=4, type=float, help="fixed axes rectangle (figure fractions) instead of constrained_layout")
A_ = ap.parse_args(); A_.out = drfig.panel(A_.out)
if A_.set_name == "auto": A_.set_name = f"Down-{NC['pb_down']}"   # R17: set size of the mirror
NAME, QUAL = A_.set_name, ""   # R24 (R-L2-51): --set-qual " (animal-level)" no longer drawn; the axes say "Down-23 module", as the legend
def _fig(FS):
    if A_.axes_rect:
        f_ = plt.figure(figsize=FS); return f_, f_.add_axes(A_.axes_rect)
    return plt.subplots(figsize=FS, constrained_layout=True)
FIGD = None   # R17: --out required
figprov.apply_arial()
plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62): U+2212 in tick labels
r = pd.DataFrame(rows).set_index("set").loc["PB_Down31"]
COL = {"WT": "#7f8c8d", "mdx23": "#3b6db5", "mdx52": "#c0392b"}

if A_.panel in ("D", "both"):
    FS = tuple(A_.figsize) if (A_.figsize and A_.panel == "D") else cell(1, 1)
    fig, ax = _fig(FS)
    k = pn.loc[pn.Condition == "WT", "PB_Down31"].mean()
    for i, c in enumerate(["WT", "mdx23", "mdx52"]):
        v = pn.loc[pn.Condition == c, "PB_Down31"].values / k
        ax.scatter(np.full(len(v), i) + np.random.default_rng(1).uniform(-0.12, 0.12, len(v)), v,
                   color=COL[c], s=26, edgecolor="black", lw=0.4, zorder=3)
        ax.hlines(v.mean(), i - 0.25, i + 0.25, color="black", lw=1.2)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["WT", "mdx23", "mdx52"], fontsize=6.5)
    ax.set_ylabel((f"{NAME} module per animal\n(WT mean = 1)" if not QUAL else f"{NAME}{QUAL} module\nper animal (WT mean = 1)"), fontsize=6.5); ax.tick_params(labelsize=6)
    _p2 = lambda p: f"{float(p):#.2g}" if 0.001 <= float(p) < 1 else f"{float(p):.2g}"   # stage 3: two significant digits, trailing zero kept
    if FS[0] < 2.0:   # R22 (R-L2-72): the contrast of the two p values is named; in the empty lower left of the axes, the title has no room for it
        ax.text(0.03, 0.02, f"mdx23 vs mdx52\nWelch p={_p2(r.welch_p_23_vs_52)}\nexact p={_p2(r.exact_p_23_vs_52)}", transform=ax.transAxes, ha="left", va="bottom", fontsize=6.5)
    ax.set_title((f"{NAME} per animal" if FS[0] < 2.0 else
                  f"Mean expression of the 31 down genes,\none point per animal (PN_L6_Htr2c)\nWelch p={_p2(r.welch_p_23_vs_52)}, exact p={_p2(r.exact_p_23_vs_52)}"), fontsize=7)
    for sp_ in ("top", "right"): ax.spines[sp_].set_visible(False)
    figprov.save_figure(fig, (A_.out if A_.panel == "D" and A_.out else f"{FIGD}/fig3d_pb_down31_per_animal"),
                        inputs=[f"{D}/per_animal_celltype_modules.csv"], script=__file__,
                        savefig_kwargs={"bbox_inches": None}, note=f"R17 {DR.VARIANT} mirror. Supplementary build key S19C {NAME}{QUAL} per animal; figsize={FS}; axes rect {A_.axes_rect}; ylim {ax.get_ylim()}")
    plt.close(fig)

if A_.panel in ("E", "both"):
    FS = tuple(A_.figsize) if (A_.figsize and A_.panel == "E") else cell(2, 1)
    fig, ax = _fig(FS)
    ctp = ct.sort_values("PB_Down31_step140")
    cols = ["#c0392b" if c == "PN_L6_Htr2c" else ("#e8a39a" if c.startswith("PN") else ("#bdc3c7" if c.startswith("IN") else "#7f8c8d")) for c in ctp.celltype]
    yy = np.arange(len(ctp)); hb = 0.38   # two bars per type: filled Dp140-loss step, hatched Dp427-only step
    ax.barh(yy + hb / 2, ctp.PB_Down31_step140, height=hb, color=cols, edgecolor="black", lw=0.4)
    ax.barh(yy - hb / 2, ctp.PB_Down31_step427, height=hb, color="white", edgecolor="#7f8c8d", lw=0.4, hatch="////")   # Dp427-only step: hatched grey in every figure (r4 PD-r4-391)
    # r4 PD-r4-390: animal-level spread, the range of each step over the 12 leave-one-animal-out recomputations
    def _loo(c):
        sub_ = agg[agg.celltype == c]; v_ = []
        for s_ in sub_.Sample.unique():
            m_ = sub_[sub_.Sample != s_].groupby("Condition").PB_Down31.mean()
            v_.append(((m_["mdx23"] - m_["mdx52"]) / m_["WT"], (m_["WT"] - m_["mdx23"]) / m_["WT"]))
        v_ = np.array(v_); return v_.min(0), v_.max(0)
    _lo, _hi = map(np.array, zip(*[_loo(c) for c in ctp.celltype]))
    for _k, (_col, _off) in enumerate([("PB_Down31_step140", hb / 2), ("PB_Down31_step427", -hb / 2)]):
        _v = ctp[_col].values
        ax.errorbar(_v, yy + _off, xerr=[np.clip(_v - _lo[:, _k], 0, None), np.clip(_hi[:, _k] - _v, 0, None)],
                    fmt="none", ecolor="black", elinewidth=0.6, capsize=1.2, capthick=0.6, zorder=4)
    ax.set_yticks(yy); ax.set_yticklabels(ctp.celltype, fontsize=6)
    ax.axvline(0, color="black", lw=0.6); ax.tick_params(labelsize=6)
    G4F = DR.mirror("2026-09-29_cellwise_primary/results/LA/G4_celltype_steps.tsv"); _g4 = pd.read_csv(G4F, sep="\t")
    _pb = _g4[_g4.set == DS.mod("PB_Down31")].set_index("celltype").loc[list(ctp.celltype)]
    assert np.allclose(_pb.step140, ctp.PB_Down31_step140) and np.allclose(_pb.step427, ctp.PB_Down31_step427)
    assert np.allclose(_pb.step140_LOO_min, _lo[:, 0]) and np.allclose(_pb.step140_LOO_max, _hi[:, 0]) and np.allclose(_pb.step427_LOO_min, _lo[:, 1]) and np.allclose(_pb.step427_LOO_max, _hi[:, 1])
    _pair = _g4[_g4.set.isin([DS.mod("CW_Down113"), DS.mod("PB_Down31")])]; assert _pair.set.nunique() == 2
    lo_ = min(0, _pair.step140_LOO_min.min(), _pair.step427_LOO_min.min(), _pair.step140.min(), _pair.step427.min())
    hi_ = max(0, _pair.step140_LOO_max.max(), _pair.step427_LOO_max.max(), _pair.step140.max(), _pair.step427.max())
    ax.set_xlim(lo_ - 0.05 * (hi_ - lo_), hi_ + 0.05 * (hi_ - lo_)); ax.set_ylim(-1.168, len(ctp) + 0.168)   # the range of Figure 4d (same rule)
    if FS[0] < 3.0:   # 4x6-unit cell of the NC grid: three short lines
        ax.set_xlabel(f"step in {NAME} module\n(WT = 1)", fontsize=6.5)   # R24 (R-L2-32, R-L2-51): as Figure 4d
        ax.set_title("Genotype steps by cell type\nfilled: Dp140-loss, mdx23 − mdx52\nhatched: Dp427-only, WT − mdx23", fontsize=7)
    else:
        ax.set_xlabel(f"step in the {NAME}{QUAL} module (per-animal means, WT = 1)", fontsize=6.5)
        ax.set_title(f"Genotype steps of the {NAME}{QUAL} module by cell type\nfilled: Dp140-loss step, mdx23 − mdx52; hatched: Dp427-only step, WT − mdx23", fontsize=7)
    for sp_ in ("top", "right"): ax.spines[sp_].set_visible(False)
    figprov.save_figure(fig, (A_.out if A_.panel == "E" and A_.out else f"{FIGD}/fig3e_dp140step_by_celltype"),
                        inputs=[f"{D}/per_animal_celltype_modules.csv", G4F], script=__file__,
                        savefig_kwargs={"bbox_inches": None}, note=f"R17 {DR.VARIANT} mirror. Supplementary build key S19D Dp140-loss and Dp427-only steps by cell type ({NAME}{QUAL}, {len(ctp)} types); figsize={FS}; axes rect {A_.axes_rect}; xlim {ax.get_xlim()}")
    plt.close(fig)
pass   # R17: RESULTS.md not written (M02p owns it)
