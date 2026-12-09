"""LC / G11b: overlap between SCENIC regulon targets and the 136 cell-wise Dp140-effect genes.

Targets of a regulon = union of TargetGenes over all motif rows of that TF in mouse_regulons.csv (same parsing as
audit/scripts/audit_downstream_recompute.py). All genes are mouse symbols (no orthology mapping involved).
Step 0 reproduces the stored values: 136 with the TF counted (downstream_scenic_target_overlap.csv) and the 50-gene
pseudobulk set (scenic_overlap_pb50.csv, e.g. Zfp148 5/357).
Main test: TF itself removed from its own target set. One-sided hypergeometric P(X >= k) in two populations:
  pop A "target universe": genes that are a target of any of the 192 regulons (3,176). For the TF under test the TF gene
        is removed from the population as well (N = 3,176 minus 1 if the TF is in it; n = 136 in population minus the TF).
  pop B "expressed universe": 7,687 genes with pseudobulk baseMean >= 5 in PN_L6_Htr2c
        (01_DESeq2_PB_mdx23_vs_mdx52.csv, first row per symbol, as in 2026-09-24_mgi_strict_orthology), TF removed likewise;
        K = targets in pop B, n = 136 genes in pop B.
BH q within the 13 nominal candidates and within all 192 regulons, separately per population.
No random numbers are used. Run: python3.13 analysis_lc_target_overlap.py
"""
import os  # code release: paths read from the environment (EDITS.md)
# --- R17 figure copy (stage 3 section 2, 2026-10-22) of Analysis/2026-09-29_cellwise_primary/results/LC/analysis_lc_target_overlap.py: inputs from the mirror of --mirror VARIANT
# through drpaths (rerun/dr_paths.tsv), set sizes and labels from the mirror, output to composite_nc_trial_v4/panels ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.normpath(_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../../lib")))
import drfig; DR, DS = drfig.setup()
# --- end of R17 preamble ---
import ast, re
import numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

ROOT = Path((os.environ["DMD_ROOT"]))
OUT = Path(DR.out("2026-09-29_cellwise_primary/results/LC"))
F6 = Path(DR.mirror("2026-04-27_results_inventory/F6_SCENIC"))
F3 = DR.mirror(DS.F3)
PB = DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")
TIERS = DR.mirror("2026-09-03_full_reaudit/J_pseudobulk_primary/pb_tiers.csv")
OLD136 = DR.orig("2026-09-03_full_reaudit/audit/data/downstream_scenic_target_overlap.csv") if DS.replay() else None
OLD50 = DR.mirror("2026-09-03_full_reaudit/K_pb_modules/scenic_overlap_pb50.csv") if DS.replay() else None
G11A = OUT / "G11a_regulon_cellwise_all.tsv"
bh = lambda p: multipletests(np.asarray(p, float), method="fdr_bh")[1]
hyp = lambda k, N, K, n: float(hypergeom.sf(k - 1, N, K, n)) if k > 0 else 1.0

f3 = pd.read_csv(F3); f3 = f3[f3.dp140_effect != "NS"]
_, NS = DS.signature()
assert len(f3) == NS["called"] and (f3.dp140_effect == "DP140_loss_Down").sum() == NS["down"]
S136 = set(f3.gene); DIR = dict(zip(f3.gene, f3.dp140_effect.str.replace("DP140_loss_", "")))
CWP = dict(zip(f3.gene, f3.p_val_adj)); CWFC = dict(zip(f3.gene, f3.avg_log2FC))
pb = pd.read_csv(PB).drop_duplicates("gene")
PADJ = dict(zip(pb.gene, pb.padj)); PBFC = dict(zip(pb.gene, pb.log2FoldChange))
EXPR = set(pb.loc[pb.baseMean >= 5, "gene"]); assert {g.upper() for g in EXPR} == DS.universe5(), (len(EXPR), len(DS.universe5()))
tiers = pd.read_csv(TIERS); sym2gene = {g.upper(): g for g in pb.gene}
PB50 = {sym2gene[g] for g in tiers.gene}; assert PB50 == DS.pb_sets(pb)[0], "pb_tiers.csv and the PB rule of the mirror differ"

raw = pd.read_csv(drfig.regulons_file(), skiprows=3, header=None)
raw.columns = ["TF", "Motif", "AUC", "NES", "MotifSimQ", "OrthID", "Annot", "Context", "TargetGenes", "RankAtMax"]
def parse_targets(v):
    try: return {str(g) for g, _ in ast.literal_eval(v)}
    except Exception: return set(re.findall(r"'([A-Za-z0-9]+)'", str(v)))
TT = {}
for r in raw.itertuples(index=False): TT.setdefault(str(r.TF), set()).update(parse_targets(r.TargetGenes))
limma = pd.read_csv(F6 / "F6_limma_dp140_regulon_stats.csv"); limma["TF"] = limma.regulon.str.replace("(+)", "", regex=False)
assert set(limma.TF) == set(TT) and len(TT) == 192
cand13 = sorted(limma.loc[limma["P.Value"] < 0.05, "TF"]); print("candidates (limma nominal p<0.05):", len(cand13), cand13)
assert set(cand13) == set(pd.read_csv(OUT / "G11a_regulon_cellwise_all.tsv", sep="\t").query("candidate13").regulon.str.replace("(+)", "", regex=False)), "G11a candidates differ"
UNIV = set().union(*TT.values()); assert len(UNIV) == 3176, len(UNIV)
log = [f"target universe {len(UNIV)}; 136 in target universe {len(S136 & UNIV)}; 136 in expressed universe {len(S136 & EXPR)}; "
       f"target universe in expressed universe {len(UNIV & EXPR)}; TFs that are themselves in the 136: "
       + ", ".join(sorted(t for t in TT if t in S136))]

# ---- step 0: reproduce stored values (TF counted) --------------------------------------------------------
old136 = pd.read_csv(OLD136) if OLD136 else pd.DataFrame(columns=["TF"]); old50 = pd.read_csv(OLD50) if OLD50 else pd.DataFrame(columns=["TF"])
rep = []
for r in old136.itertuples(index=False):
    t = TT[r.TF]; ov = t & S136
    p = hyp(len(ov), len(UNIV), len(t), len(S136 & UNIV))
    rep.append(dict(check="136_TF_counted", TF=r.TF, stored_n_targets=r.n_targets, n_targets=len(t),
                    stored_overlap=r.n_overlap_136, overlap=len(ov), stored_p=r.overlap_hypergeom_p_posthoc, p=p,
                    match=(r.n_targets == len(t)) and (r.n_overlap_136 == len(ov)) and abs(r.overlap_hypergeom_p_posthoc - p) < 1e-12
                          and ";".join(sorted(ov)) == (r.overlap_136 if isinstance(r.overlap_136, str) else "")))
for r in old50.itertuples(index=False):
    t = TT[r.TF]; ov = t & PB50
    rep.append(dict(check="PB50_TF_counted", TF=r.TF, stored_n_targets=r.n_targets, n_targets=len(t),
                    stored_overlap=r.overlap_PB50, overlap=len(ov), stored_p=np.nan, p=np.nan,
                    match=(r.n_targets == len(t)) and (r.overlap_PB50 == len(ov))
                          and ";".join(sorted(ov)) == (r.PB50_genes if isinstance(r.PB50_genes, str) else "")))
rep = pd.DataFrame(rep, columns=["check", "TF", "overlap", "match"] if not rep else None)
if DS.replay(): rep.to_csv(OUT / "G11b_reproduction_check.tsv", sep="\t", index=False, float_format="%.6g")
else: print("[drsets] G11b step 0: reproduction of the stored old values NOT RUN in the", DR.VARIANT, "mirror")
if DS.replay(): log.append(f"reproduction: 136 TF-counted {int(rep[rep.check=='136_TF_counted'].match.sum())}/13 match; "
           f"PB50 {int(rep[rep.check=='PB50_TF_counted'].match.sum())}/13 match; Zfp148 PB50 "
           f"{int(rep[(rep.check=='PB50_TF_counted')&(rep.TF=='Zfp148')].overlap.iloc[0])}/{len(TT['Zfp148'])}")
assert rep.match.all() if DS.replay() else True

# ---- main: TF removed, two populations, all 192 -----------------------------------------------------------
a = pd.read_csv(G11A, sep="\t"); a = a[a.contrast == "mdx23_vs_mdx52"].set_index("regulon")
rows = []
for tf in sorted(TT):
    t_all = TT[tf]; t = t_all - {tf}; self_target = tf in t_all
    ov = t & S136
    # pop A
    NA = len(UNIV - {tf}); KA = len(t & UNIV); nA = len((S136 & UNIV) - {tf}); kA = len(ov & UNIV)
    # pop B
    NB = len(EXPR - {tf}); KB = len(t & EXPR); nB = len((S136 & EXPR) - {tf}); kB = len(ov & EXPR)
    rg = f"{tf}(+)"
    rows.append(dict(TF=tf, candidate13=tf in cand13, tf_in_136=tf in S136, tf_self_target=self_target,
                     n_targets_incl_self=len(t_all), n_targets=len(t), overlap_136_incl_self=len(t_all & S136),
                     overlap_136=len(ov), overlap_down=sum(DIR[g] == "Down" for g in ov), overlap_up=sum(DIR[g] == "Up" for g in ov),
                     popA_N=NA, popA_K=KA, popA_n=nA, popA_k=kA, popA_expected=KA * nA / NA, popA_fold=(kA / (KA * nA / NA)) if KA else np.nan,
                     popA_p=hyp(kA, NA, KA, nA),
                     popB_N=NB, popB_K=KB, popB_n=nB, popB_k=kB, popB_expected=KB * nB / NB, popB_fold=(kB / (KB * nB / NB)) if KB else np.nan,
                     popB_p=hyp(kB, NB, KB, nB),
                     overlap_genes=";".join(f"{g}({DIR[g]})" for g in sorted(ov)),
                     limma_animal_p=float(limma.set_index("TF").loc[tf, "P.Value"]),
                     wilcox_nuclei_q=a.loc[rg, "wilcox_q"], lmm_q_wald=a.loc[rg, "lmm_q_wald"], mean_diff_nuclei=a.loc[rg, "mean_diff"]))
T = pd.DataFrame(rows)
for pop in ("popA", "popB"):
    T[f"{pop}_q192"] = bh(T[f"{pop}_p"])
    T[f"{pop}_rank192"] = T[f"{pop}_p"].rank(method="min").astype(int)
    T[f"{pop}_q13"] = np.nan
    m = T.candidate13; T.loc[m, f"{pop}_q13"] = bh(T.loc[m, f"{pop}_p"])
T["overlap_rank192"] = T.overlap_136.rank(method="min", ascending=False).astype(int)
T = T.sort_values(["candidate13", "popA_p"], ascending=[False, True])
T.to_csv(OUT / "G11b_target_overlap_all192.tsv", sep="\t", index=False, float_format="%.6g")
T[T.candidate13].to_csv(OUT / "G11b_target_overlap_candidates13.tsv", sep="\t", index=False, float_format="%.6g")

# long table of overlapping genes for the 13 candidates
L = []
for tf in cand13:
    for g in sorted((TT[tf] - {tf}) & S136):
        L.append(dict(TF=tf, gene=g, direction=DIR[g], cw_avg_log2FC_mdx23_vs_mdx52=CWFC[g], cw_p_val_adj=CWP[g],
                      pb_log2FC_mdx23_vs_mdx52=PBFC.get(g, np.nan), pb_padj=PADJ.get(g, np.nan), in_PB50=g in PB50,
                      in_expressed_universe=g in EXPR))
pd.DataFrame(L).to_csv(OUT / "G11b_overlap_genes_candidates13.tsv", sep="\t", index=False, float_format="%.6g")

for pop in ("popA", "popB"):
    h192 = T[T[f"{pop}_q192"] < 0.05]; h13 = T[T[f"{pop}_q13"] < 0.05]
    log.append(f"{pop}: q192<0.05 n={len(h192)} ({', '.join(h192.TF)}); q13<0.05 n={len(h13)} ({', '.join(h13.TF)}); nominal p<0.05 among 192 {int((T[f'{pop}_p']<0.05).sum())}")
c = T[T.candidate13]
log.append(f"13 candidates with >=1 target in 136 (TF removed): {int((c.overlap_136>0).sum())}/13; all 192: {int((T.overlap_136>0).sum())}/192")
log.append("candidate ranks among 192 by popA p: " + ", ".join(f"{r.TF} {r.popA_rank192}" for r in c.itertuples()))
# Are the candidates enriched among top-overlap regulons? rank-sum of candidate popA p vs the other 179
from scipy.stats import mannwhitneyu
for pop in ("popA", "popB"):
    u = mannwhitneyu(c[f"{pop}_p"], T.loc[~T.candidate13, f"{pop}_p"], alternative="less")
    log.append(f"{pop}: candidates vs other 179 regulons, overlap p lower in candidates, one-sided Mann-Whitney p={u.pvalue:.3g}")
(OUT / "G11b_log.txt").write_text("\n".join(log) + "\n")
print("\n".join(log))
print(c[["TF", "n_targets", "overlap_136", "overlap_down", "overlap_up", "popA_p", "popA_q13", "popA_q192", "popA_rank192",
         "popB_K", "popB_k", "popB_p", "popB_q13", "popB_q192", "popB_rank192", "overlap_genes"]].to_string(index=False))
