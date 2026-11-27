"""Negative/positive control for the ranked competitive tests: the same tests on the mdx23-vs-WT
(DP427-loss only; 7 DEGs) and mdx52-vs-WT rankings. If SFARI/SynGO shift as strongly on the
mdx23-vs-WT ranking, the shift on the direct contrast is not specific to the DP140 step."""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os, numpy as np, pandas as pd
from scipy import stats
HERE = DR.out("2026-09-03_full_reaudit/J_pseudobulk_primary"); ROOT = os.environ["DMD_ROOT"]
R = DR.mirror("2026-06-12_server_analysis/results")
exec(open(DR.script("06_gene_sets_genetics/enrichment_rebuild/analysis_rebuild_enrichment_family.py")).read().split("# The BH family is the one A5 declared")[0])
U = EXPRESSED
REFS = {"SFARI": SFARI & U, "SynGO": SYNGO_ALL & U, "SynGO_post_only": POST_ONLY & U, "GENCC": GENCC & U}
rng = np.random.default_rng(5); rows = []
for label, fn, sign in [("mdx23_vs_WT (DP427 loss)", "01_DESeq2_PB_mdx23_vs_WT.csv", -1), ("mdx52_vs_WT (DP427+DP140 loss)", "01_DESeq2_PB_mdx52_vs_WT.csv", -1), ("mdx23_vs_mdx52 (DP140 step)", "01_DESeq2_PB_mdx23_vs_mdx52.csv", +1)]:
    t = pd.read_csv(f"{R}/{fn}").drop_duplicates("gene"); t["SYM"] = t.gene.str.upper(); t = t[t.SYM.isin(U)].reset_index(drop=True)
    statv = sign * t.stat.values   # positive = lower in the mutant with fewer isoforms (i.e. 'down on loss')
    bins = pd.qcut(t.baseMean.rank(method="first"), 20, labels=False).values; sym = t.SYM.values
    print(f"== {label}: positive stat = down in the more-deficient genotype")
    for rname, ref in REFS.items():
        inset = np.isin(sym, list(ref))
        u = stats.mannwhitneyu(statv[inset], statv[~inset]); diffs = []
        for _ in range(1000):
            ctrl = np.zeros(len(sym), bool)
            for b in np.unique(bins[inset]):
                pool = np.where((bins == b) & ~inset)[0]; k = int(((bins == b) & inset).sum()); ctrl[rng.choice(pool, min(k, len(pool)), replace=False)] = True
            diffs.append(statv[inset].mean() - statv[ctrl].mean())
        diffs = np.array(diffs); pm = (np.sum(diffs <= 0) + 1) / (len(diffs) + 1) if diffs.mean() > 0 else (np.sum(diffs >= 0) + 1) / (len(diffs) + 1)
        rows.append(dict(contrast=label, set=rname, mean_stat_in=statv[inset].mean(), mean_stat_out=statv[~inset].mean(), ranksum_p=u.pvalue, matched_shift=diffs.mean(), matched_p=pm))
        print(f"   {rname:16s} mean stat in/out {statv[inset].mean():+.2f}/{statv[~inset].mean():+.2f}  rank-sum p={u.pvalue:.2g}  matched shift {diffs.mean():+.2f} p={pm:.3g}")
pd.DataFrame(rows).to_csv(f"{HERE}/ranked_tests_control_contrasts.csv", index=False)
