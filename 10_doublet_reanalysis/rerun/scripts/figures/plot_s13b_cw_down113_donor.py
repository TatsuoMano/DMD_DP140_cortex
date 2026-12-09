"""Figure S13B (v4): CW Down-113 module per donor (mean over HTR2C+ L5/6 nuclei) in control and ASD donors, Velmeshev et al. 2019.
Replaces the S7 panel B (PB Down-31) on its page size, axes rectangle, type sizes and colors."""
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/plot_s13b_cw_down113_donor.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_fb_common import *
d = pd.read_csv(f"{LA}/G6_velmeshev_donor_means.tsv", sep="\t"); d = d[d.set == DS.mod("CW_Down113")]; SETN = f"Down-{NC['cw_down']}"
t = pd.read_csv(f"{LA}/G6_velmeshev_donor_tests.tsv", sep="\t").set_index("set").loc[DS.mod("CW_Down113")]
c = d[d.diagnosis == "Control"].score.values; a = d[d.diagnosis == "ASD"].score.values
assert len(c) == t.n_donors_Control == 16 and len(a) == t.n_donors_ASD == 15 and abs(a.mean() - t.mean_ASD) < 1e-9 and abs(c.mean() - t.mean_Control) < 1e-9
FS = (3.3661, 2.3937); RECT = [0.16405, 0.13907, 0.82357, 0.73602]
fig, ax = fixed_fig(FS, RECT); rng = np.random.default_rng(2)
for i, (v, col) in enumerate([(c, "#7f7f7f"), (a, "#3b6db5")]):
    ax.scatter(np.full(len(v), i) + rng.uniform(-0.12, 0.12, len(v)), v, color=col, s=16, edgecolor="black", lw=0.3, zorder=3)
    ax.hlines(v.mean(), i - 0.25, i + 0.25, color="black", lw=1.1)
lo, hi = min(c.min(), a.min()), max(c.max(), a.max()); m = 0.05 * (hi - lo)
ax.set_xlim(-0.325, 1.325); ax.set_ylim(lo - m - 0.0, hi + m)
ax.set_xticks([0, 1]); ax.set_xticklabels([f"Control\n({len(c)} donors)", f"ASD\n({len(a)} donors)"], fontsize=6.5)
import sys as _sy; _sy.path.insert(0, (os.environ["DMD_ROOT"] + "/Manuscript/Figures/figures_for_final")); from _pfmt import arial_mathtext; arial_mathtext(); import matplotlib as _mpl; _mpl.rcParams["mathtext.sf"] = "Arial:italic"   # \mathsf = italic Arial with italic digits (\mathit sets digits upright); R22 (R-L2-31, R-L2-54): the 975 HTR2C-expressing nuclei of all sub-clusters, named apart from the HTR2C+ sub-cluster of (a)
ax.set_ylabel(f"{SETN} module\n($\\mathsf{{HTR2C}}$-expressing L5/6, per donor)", fontsize=6.5); ax.yaxis.label.set_math_fontfamily("custom"); ax.tick_params(axis="y", labelsize=6)
ax.set_title(f"{SETN} module by donor group\n(Mann–Whitney p={t.p:.2f})", fontsize=7, loc="left")
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
save(fig, "v4_s13b_cw_down113_donor", [f"{LA}/G6_velmeshev_donor_means.tsv", f"{LA}/G6_velmeshev_donor_tests.tsv"], __file__, f"R17 {DR.VARIANT} mirror. S13B CW {SETN} per donor; figsize={FS}; axes rect {RECT} from S7 panel B")
print("Control mean", round(c.mean(), 3), "n", len(c), "ASD mean", round(a.mean(), 3), "n", len(a), "MW p", round(t.p, 3), "U", t.U, "nuclei", int(t.n_nuclei_Control), int(t.n_nuclei_ASD))
