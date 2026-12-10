"""Figure S8 module panel (v4): CW Down-113 and CW Up-23 module scores (MGI-strict mapping, 113 of 113 and 23 of 23 mapped) over BrainSpan cortical samples.
Points = samples, line = LOWESS, markers = developmental-period mean +/- 95% CI (computed from the sample table). Replaces the S8 PB module panel
(same page, axes rectangle, type sizes, colors, age axis, legend to the right)."""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_s8_brainspan_cw_module.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_fb_common import *
from statsmodels.nonparametric.smoothers_lowess import lowess
plt.rcParams["axes.unicode_minus"] = True   # R22 (R-L2-62, R-L2-71): U+2212 in tick labels; "18 pcw" carries its unit
s = pd.read_csv(f"{LB1}/g14_brainspan_samples.tsv", sep="\t"); per = pd.read_csv(f"{LB1}/g14_brainspan_periods.tsv", sep="\t").set_index("period")
assert len(s) == 352 and s.Down_MGIstrict.notna().all() and s.Up_MGIstrict.notna().all()
FS = (180 / 25.4, 47.5 / 25.4); AXM = (0.44, 0.34, 1.86, 0.33); w, h = FS; l, b, r, t = AXM
RECT = [l / w, b / h, (w - l - r) / w, (h - b - t) / h]
fig, ax = fixed_fig(FS, RECT)
lx = np.log10; pcw = s.pcw.values
XT = [8, 18, 40, 93, 650, 2200]; XL = ["8 pcw", "18 pcw", "birth", "1 yr", "11 yr", "40 yr"]
ax.axvline(lx(40), color="#888", ls="--", lw=.6, zorder=1); ax.axhline(0, color="#bbb", lw=.6, zorder=1)   # R26 (2026-12-10, author decision): the shaded 8–24 pcw band (axvspan) removed
out = {}
for colname, col, lab in [("Down_MGIstrict", "#E69F00", f"Down-{NC['cw_down']}, LOWESS"), ("Up_MGIstrict", "#009E73", f"Up-{NC['cw_up']}, LOWESS")]:
    y = s[colname].values
    ax.scatter(lx(pcw), y, s=4, color=col, alpha=.25, edgecolor="none", zorder=2, rasterized=True)
    lo = lowess(y, lx(pcw), frac=.45, return_sorted=True); ax.plot(lo[:, 0], lo[:, 1], color=col, lw=1.5, zorder=4, label=lab)
    xs, ms, cis = [], [], []
    for p_, g in s.groupby("period", sort=False):
        m = g[colname].mean(); assert abs(m - per.loc[p_, colname.replace("MGIstrict", "MGIstrict_sample_mean")]) < 1e-9
        xs.append(lx(g.pcw.median())); ms.append(m); cis.append(1.96 * g[colname].std(ddof=1) / np.sqrt(len(g)))
    ax.errorbar(xs, ms, yerr=cis, fmt="o", color=col, ms=3, capsize=2, lw=0.9, alpha=.8, zorder=5)
    out[colname] = [round(v, 3) for v in ms]
ax.set_xticks([lx(v) for v in XT]); ax.set_xticklabels(XL, fontsize=6); ax.tick_params(labelsize=6)
ax.set_xlabel("age (log scale)", fontsize=6.5); ax.set_ylabel("module score (mean z)", fontsize=6.5)
ax.set_title("Dp140-loss gene sets across development", fontsize=7)
ax.legend(fontsize=6, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0), borderaxespad=0.0)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
save(fig, "v4_s8_brainspan_cw_module", [f"{LB1}/g14_brainspan_samples.tsv", f"{LB1}/g14_brainspan_periods.tsv"], __file__, f"R17 {DR.VARIANT} mirror. S8C CW Down-{NC['cw_down']} / Up-{NC['cw_up']} BrainSpan module; figsize={FS}; axes rect {RECT} from S8 PB module panel")
print("samples", len(s), "period means", out, "xlim", ax.get_xlim(), "ylim", ax.get_ylim())
