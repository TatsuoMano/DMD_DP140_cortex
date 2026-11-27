"""What the paper looks like with per-animal pseudobulk as the primary statistic.

Everything here runs from the saved DESeq2 / edgeR tables (the count matrix is on ncnp-linux).
Orientation of the direct table: log2FC > 0 = higher in mdx23 = down on DP140 loss.

Sections
  1. gene-set hierarchy: PB padj<0.05 (50) -> in cell-wise 136 (40) -> also edgeR FDR<0.05 (3)
  2. curated-set enrichment of each tier on the expressed universe
  3. threshold-free competitive tests on the PB ranking: rank-sum, pre-ranked GSEA (gene-label
     permutation), expression-matched rank-sum
  4. three-genotype pattern: DP140-step-specific genes
  5. concordance cell-wise vs PB (sign, LFC correlation) and the power ceiling at 4 vs 4
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os, sys, re, numpy as np, pandas as pd
from scipy import stats
from scipy.stats import hypergeom
import drsets as DS   # retargeted (wave 2)
HERE = DR.out("2026-09-03_full_reaudit/J_pseudobulk_primary"); ROOT = os.environ["DMD_ROOT"]
R = DR.mirror("2026-06-12_server_analysis/results")
REBUILD = DR.script("06_gene_sets_genetics/enrichment_rebuild/analysis_rebuild_enrichment_family.py")
exec(open(REBUILD).read().split("# The BH family is the one A5 declared")[0])  # SFARI, SYNGO_ALL, POST_ONLY, PRE_ONLY, GENCC, G2P_DD, FULL, DOWN, UP, EXPRESSED
U = EXPRESSED
REFS = {"SFARI": SFARI & U, "SynGO": SYNGO_ALL & U, "SynGO_post_only": POST_ONLY & U, "SynGO_pre_only": PRE_ONLY & U, "GENCC": GENCC & U, "G2P_DD": G2P_DD & U}
out = []
def p_(s=""): print(s); out.append(s)

pb = pd.read_csv(f"{R}/01_DESeq2_PB_mdx23_vs_mdx52.csv").drop_duplicates("gene")
pb["SYM"] = pb.gene.str.upper(); pb = pb[pb.SYM.isin(U)].copy()
pb["padj"] = pd.to_numeric(pb.padj, errors="coerce")
ed = pd.read_csv(DR.mirror("2026-06-19_additional_9_analyses/passA/A1_edgeR_QLF_mdx23_vs_mdx52.csv")); ed["SYM"] = ed.gene.str.upper()
cw = pd.read_csv(DR.mirror("2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv")); cw = cw[cw.dp140_effect != "NS"]; cw["SYM"] = cw.gene.str.upper()
cw_dir = dict(zip(cw.SYM, cw.dp140_effect))

# ---------- 1. hierarchy ----------
_m = DS.pb_mask(pb)   # retargeted: padj < 0.05 (replay mirrors) or the L06 rule (padj < 0.05 and |log2FC| > 0.25)
PB50 = set(pb.loc[_m, "SYM"]); PB_down = set(pb.loc[_m & (pb.log2FoldChange > 0), "SYM"]); PB_up = PB50 - PB_down
if not DS.replay():
    assert PB_down == {g.upper() for g in DS.pb_sets()[1]} & U and PB_up == {g.upper() for g in DS.pb_sets()[2]} & U, "PB sets differ from L06"
ED = set(ed.loc[ed.FDR < 0.05, "SYM"])
T1 = PB50; T2 = PB50 & FULL; T3 = PB50 & ED
p_("# Pseudobulk-primary restructure\n")
p_(f"Tier 1  PB DESeq2 padj<0.05: {len(T1)} ({len(PB_down)} Down / {len(PB_up)} Up)")
p_(f"Tier 2  ... also in the cell-wise 136: {len(T2)}  (Down {len(T2 & DOWN)}, Up {len(T2 & UP)})")
p_(f"Tier 3  ... also edgeR-QLF FDR<0.05: {len(T3)}  {sorted(T3)}")
p_(f"edgeR FDR<0.05 total {len(ED)}, of which in PB50 {len(ED & PB50)}, in cell-wise {len(ED & FULL)}")
p_(f"PB50 genes not in cell-wise 136: {sorted(PB50 - FULL)}")
pd.DataFrame({"gene": sorted(PB50), "tier2_in_cellwise": [g in FULL for g in sorted(PB50)], "tier3_edgeR": [g in ED for g in sorted(PB50)],
              "PB_log2FC_mdx23_vs_mdx52": [float(pb.set_index("SYM").loc[g, "log2FoldChange"]) for g in sorted(PB50)],
              "PB_padj": [float(pb.set_index("SYM").loc[g, "padj"]) for g in sorted(PB50)]}).to_csv(f"{HERE}/pb_tiers.csv", index=False)

# ---------- 2. enrichment per tier ----------
p_("\n## Curated-set enrichment by tier (hypergeometric, expressed universe N=%d)" % len(U))
rows = []
for tname, q in [("cellwise_136", FULL & U), ("cellwise_Down_113", DOWN & U), ("PB50", T1), ("PB50_Down", PB_down), ("PB50_in_cellwise_40", T2), ("PB_edgeR_3", T3)]:
    line = f"  {tname:22s} n={len(q):3d}"
    for rname, ref in REFS.items():
        k = len(q & ref); exp = len(q) * len(ref) / len(U); p = hypergeom.sf(k - 1, len(U), len(ref), len(q)) if k else 1.0
        rows.append(dict(tier=tname, n=len(q), reference=rname, hits=k, fold=k / exp if exp else np.nan, p=p))
        line += f" | {rname[:10]:10s} {k:2d} {k/exp if exp else 0:.2f}x p={p:.2g}"
    p_(line)
DS.relabel_frame(pd.DataFrame(rows)).to_csv(f"{HERE}/enrichment_by_tier.csv", index=False)

# ---------- 3. threshold-free competitive tests on the PB ranking ----------
p_("\n## Threshold-free tests on the pseudobulk ranking (DESeq2 Wald stat; positive = down on DP140 loss)")
pb = pb.sort_values("stat", ascending=False).reset_index(drop=True); pb["rank"] = np.arange(len(pb))
statv = pb.stat.values; sym = pb.SYM.values
rng = np.random.default_rng(11)
def gsea_es(inset, weights, p_exp=1.0):
    # classic weighted KS running sum on a ranked list
    w = np.abs(weights) ** p_exp; w_in = w * inset
    nh = w_in.sum(); nm = (~inset).sum()
    hit = np.cumsum(w_in) / nh if nh > 0 else np.zeros_like(w); miss = np.cumsum(~inset) / nm
    d = hit - miss; return d[np.argmax(np.abs(d))]
def ranked_tests(name, members, nperm=5000):
    inset = np.isin(sym, list(members)); n_in = int(inset.sum())
    if n_in < 5: return None
    u = stats.mannwhitneyu(statv[inset], statv[~inset], alternative="two-sided")
    auc = u.statistic / (n_in * (~inset).sum())
    es = gsea_es(inset, statv)
    null = np.empty(nperm)
    for i in range(nperm):
        perm = np.zeros(len(sym), bool); perm[rng.choice(len(sym), n_in, replace=False)] = True
        null[i] = gsea_es(perm, statv)
    same = null[np.sign(null) == np.sign(es)]
    pperm = (np.sum(np.abs(same) >= abs(es)) + 1) / (len(same) + 1) if len(same) else np.nan
    nes = es / np.mean(np.abs(same)) if len(same) else np.nan
    # expression-matched rank-sum: for each member, a non-member from the same baseMean ventile
    bins = pd.qcut(pb.baseMean.rank(method="first"), 20, labels=False).values
    diffs = []
    for _ in range(2000):
        ctrl = np.zeros(len(sym), bool)
        for b in np.unique(bins[inset]):
            pool = np.where((bins == b) & ~inset)[0]; k = int(((bins == b) & inset).sum())
            ctrl[rng.choice(pool, min(k, len(pool)), replace=False)] = True
        diffs.append(statv[inset].mean() - statv[ctrl].mean())
    diffs = np.array(diffs)
    # one-sided empirical p in the direction of the observed shift: fraction of matched draws in which the
    # control set is at least as extreme as the member set (gene-label null; ignores inter-gene correlation)
    p_match = (np.sum(diffs <= 0) + 1) / (len(diffs) + 1) if np.mean(diffs) > 0 else (np.sum(diffs >= 0) + 1) / (len(diffs) + 1)
    r = dict(set=name, n_in_ranking=n_in, mean_stat_in=statv[inset].mean(), mean_stat_out=statv[~inset].mean(), ranksum_p=u.pvalue, AUC=auc,
             GSEA_ES=es, NES=nes, GSEA_perm_p=pperm, matched_mean_stat_diff=float(np.mean(diffs)), matched_empirical_p=float(p_match))
    p_(f"  {name:22s} n={n_in:4d}  mean stat in/out {r['mean_stat_in']:+.2f}/{r['mean_stat_out']:+.2f}  rank-sum p={u.pvalue:.2g} AUC={auc:.3f} | GSEA ES={es:+.3f} NES={nes:+.2f} p={pperm:.3g} | expression-matched shift {np.mean(diffs):+.2f}, empirical p={p_match:.3g}")
    return r
rk = [ranked_tests(n, m) for n, m in list(REFS.items()) + [("cellwise_136", FULL), ("cellwise_Down_113", DOWN), ("cellwise_Up_23", UP)]]
DS.relabel_frame(pd.DataFrame([r for r in rk if r])).to_csv(f"{HERE}/ranked_tests_pb.csv", index=False)

# ---------- 4. three-genotype pattern ----------
p_("\n## Three-genotype pseudobulk pattern")
a = pd.read_csv(f"{R}/01_DESeq2_PB_mdx23_vs_WT.csv").drop_duplicates("gene").set_index("gene")
b = pd.read_csv(f"{R}/01_DESeq2_PB_mdx52_vs_WT.csv").drop_duplicates("gene").set_index("gene")
d = pd.read_csv(f"{R}/01_DESeq2_PB_mdx23_vs_mdx52.csv").drop_duplicates("gene").set_index("gene")
sigA = set(a.index[pd.to_numeric(a.padj, errors="coerce") < 0.05]); sigB = set(b.index[pd.to_numeric(b.padj, errors="coerce") < 0.05]); sigD = set(d.index[pd.to_numeric(d.padj, errors="coerce") < 0.05])
p_(f"  significant: mdx23-vs-WT {len(sigA)}, mdx52-vs-WT {len(sigB)}, direct {len(sigD)}")
step_specific = (sigD & sigB) - sigA
p_(f"  DP140-step pattern (direct & mdx52-vs-WT significant, mdx23-vs-WT not): {len(step_specific)} -> {sorted(step_specific)}")
# LFC consistency across the 136 and PB50: mdx52-vs-WT LFC should ~ (mdx23-vs-WT) - (direct)  [orientation: direct = mdx23 - mdx52]
common = [g for g in d.index if g in a.index and g in b.index]
lfc_a = a.loc[common, "log2FoldChange"].astype(float); lfc_b = b.loc[common, "log2FoldChange"].astype(float); lfc_d = d.loc[common, "log2FoldChange"].astype(float)
pred_b = lfc_a - lfc_d
g136 = [g for g in common if g.upper() in FULL]
# how much of the mdx52-vs-WT change is the DP140 step, for the Down genes
dn = [g for g in common if cw_dir.get(g.upper()) == "DP140_loss_Down"]
frac_step = (-lfc_d[dn]) / (lfc_b[dn].replace(0, np.nan))
p_(f"  Down genes: median share of the mdx52-vs-WT change attributable to the DP140 step = {np.nanmedian(frac_step):.2f} (IQR {np.nanpercentile(frac_step,25):.2f}-{np.nanpercentile(frac_step,75):.2f}); mdx23-vs-WT LFC median {lfc_a[dn].median():+.3f}, direct median {lfc_d[dn].median():+.3f}")

# ---------- 5. concordance and power ----------
p_("\n## Cell-wise vs pseudobulk concordance, and the ceiling at 4 vs 4")
m = cw.merge(pb[["SYM", "log2FoldChange", "padj", "stat", "baseMean"]], on="SYM", how="left")
same_sign = np.sign(m.avg_log2FC) == np.sign(m.log2FoldChange)
p_(f"  sign agreement cell-wise vs PB over the 136: {same_sign.sum()}/{len(m)}; Spearman rho of LFCs {stats.spearmanr(m.avg_log2FC, m.log2FoldChange).statistic:.3f}")
p_(f"  PB padj distribution of the 136: <0.05 {int((m.padj<0.05).sum())}, <0.1 {int((m.padj<0.1).sum())}, <0.25 {int((m.padj<0.25).sum())}; PB |LFC|>0.25 with same sign: {int(((m.log2FoldChange.abs()>0.25)&same_sign).sum())}")
p_(f"  rank of the 136 in the PB ranking (n={len(pb)}): median rank {int(m.SYM.map(dict(zip(pb.SYM, pb['rank']))).median())} for Down (top = most down on DP140 loss) ; fraction of Down-113 in the top 5% of the ranking: {np.mean(m.loc[m.dp140_effect=='DP140_loss_Down','SYM'].map(dict(zip(pb.SYM, pb['rank']))) < 0.05*len(pb)):.2f}")
# exact permutation floor and a DESeq2-style projection
from math import comb
p_(f"  exact label permutations for 4 vs 4: C(8,4)={comb(8,4)} -> two-sided p floor {2/comb(8,4):.4f}; one-sided floor {1/comb(8,4):.4f}")
# per-animal module (A5) and its permutation test
if DS.replay():   # N1: the old A5 table (checked equal to the L07 PN rows by M04)
    mod = pd.read_csv(DR.mirror("2026-06-19_additional_9_analyses/results/A5_per_mouse_modules.csv"))
else:   # the PN_L6_Htr2c rows of the L07 per-animal table (DP140_Down = CW_Down)
    _l7 = pd.read_csv(DR.mirror("2026-09-03_full_reaudit/K_pb_modules/data/per_animal_celltype_modules.csv")); _l7 = _l7[_l7.celltype == "PN_L6_Htr2c"]
    mod = pd.DataFrame({"Sample": _l7.Sample, "Condition": _l7.Condition, "DP140_Down": _l7[DS.mod("CW_Down113")]})
x23 = mod.loc[mod.Condition == "mdx23", "DP140_Down"].values; x52 = mod.loc[mod.Condition == "mdx52", "DP140_Down"].values
obs = x23.mean() - x52.mean(); allv = np.concatenate([x23, x52]); import itertools
perms = [allv[list(c)].mean() - np.delete(allv, list(c)).mean() for c in itertools.combinations(range(8), 4)]
pexact = np.mean(np.abs(perms) >= abs(obs) - 1e-12)
p_(f"  per-animal Down module: mdx23 {x23.mean():.3f}±{x23.std(ddof=1):.3f}, mdx52 {x52.mean():.3f}±{x52.std(ddof=1):.3f}; diff {obs:.3f}; Welch p={stats.ttest_ind(x23, x52, equal_var=False).pvalue:.4f}; exact permutation p={pexact:.4f} (floor {2/70:.4f})")
open(f"{HERE}/RESULTS.md", "w").write("\n".join(DS.label(l) for l in out) + "\n")
