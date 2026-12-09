"""Figure S12B (v4): Dp140-loss step of the CW Down-113 module (reduction in mdx52 vs mdx23, module units, 95% CI), per-cell and per-animal
linear models, unadjusted and adjusted for log10 UMI, mito % and the IEG score. Only animal-level p values are drawn.
Replaces the S4 bar panel on its page size and axes rectangle."""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_s12b_cw_qc_models.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_fb_common import *
m = pd.read_csv(f"{LA}/G3b_covariate_models.tsv", sep="\t"); m = m[m.set == DS.mod("CW_Down113")]
def row(level, model): r = m[(m.level == level) & (m.model == model)]; assert len(r) == 1; return r.iloc[0]
MOD = ["unadjusted", "adjusted (log10 UMI, mito, IEG)"]
cell_ = [row("cell", k) for k in MOD]; anim = [row("animal", k) for k in MOD]
FS = (4.5276, 2.2047); RECT = [0.11175, 0.12583, 0.87905, 0.78572]
fig, ax = fixed_fig(FS, RECT); x = np.arange(2)
def bars(rows, off, col, lab):
    b = np.array([-r.beta_mdx52_vs_mdx23 for r in rows]); lo = np.array([-r.ci95_hi for r in rows]); hi = np.array([-r.ci95_lo for r in rows])
    ax.bar(x + off, b, 0.36, color=col, edgecolor="black", lw=0.4, yerr=[b - lo, hi - b], capsize=3, label=lab); return b, lo, hi
bc, lc, hc = bars(cell_, -0.18, "#c0392b", "per nucleus")
ba, la, ha = bars(anim, 0.18, "#7f8c8d", "per animal (n=4 vs 4)")
ax.set_xticks(x); ax.set_xticklabels(["unadjusted", "adjusted for log10 UMI,\nmitochondrial fraction, IEG"], fontsize=6.5)   # R22 (R-L2-74)
ax.set_ylabel("reduction in mdx52 vs mdx23\n(module units, ± 95% CI)", fontsize=6.5); ax.tick_params(labelsize=6)
ax.axhline(0, color="black", lw=0.6)
ax.set_ylim(-0.08, 0.62); ax.set_xlim(-0.446, 1.446)
for xi, (r, h) in enumerate(zip(anim, ha)): ax.text(xi + 0.18, h + 0.012, f"p={r.p:#.2g}", ha="center", fontsize=6)
ax.legend(fontsize=6, frameon=False, loc="upper right"); ax.set_title(f"Dp140-loss step of the Down-{NC['cw_down']} module", fontsize=7, loc="left")
for s in ("top", "right"): ax.spines[s].set_visible(False)
save(fig, "v4_s12b_cw_qc_models", [f"{LA}/G3b_covariate_models.tsv"], __file__, f"R17 {DR.VARIANT} mirror. S12B CW Down-{NC['cw_down']} covariate models; figsize={FS}; axes rect {RECT} from S4 bar panel")
for k, (rc, ra) in zip(MOD, zip(cell_, anim)):
    print(k, "| cell reduction", round(-rc.beta_mdx52_vs_mdx23, 3), (round(-rc.ci95_hi, 3), round(-rc.ci95_lo, 3)), "n", rc.n, "| animal reduction", round(-ra.beta_mdx52_vs_mdx23, 3), (round(-ra.ci95_hi, 3), round(-ra.ci95_lo, 3)), "p", f"{ra.p:.2g}", "df", ra.df_resid)
