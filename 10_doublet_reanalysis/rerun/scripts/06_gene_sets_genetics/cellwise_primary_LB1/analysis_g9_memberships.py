#!/usr/bin/env python3
"""G9 (LB1, 2026-09-29): resource membership of the cell-wise 136 genes under MGI strict 1:1 (strict_keepU).

Resources: SFARI (score 1+2), SynGO (all), SynGO postsynaptic-only, GenCC (NDD-related disease titles),
G2P DD panel (plus G2P all panels, the convention of composition_50.tsv, as a secondary column).
Membership key: HGNC ID of the MGI strict 1:1 ortholog (analysis_01_reference_sets.hgnc_sets), the key that
produced enrichment_hypergeom.tsv and s17b_matched_null.tsv. The human-symbol key
(audit/results/reference_memberships.tsv joined on strict_human_symbol) is computed alongside and compared.

Tests (mouse-gene space, as in analysis_03_composition_overlaps.py):
  hypergeometric: universe = PB baseMean>=5 genes (7,687; genes without a strict ortholog stay as non-members)
  expression-matched null: universe baseMean>=1 (11,077) and >=5, 20 baseMean-rank bins, 10,000 draws,
  seed 20260903, reference sets drawn in the order SFARI, SynGO, SynGO_post_only, SynGO_pre_only, GENCC,
  G2P_DD with the generator re-seeded per (query, universe) exactly as the source script.
Outputs (this folder): g9_membership_136.tsv, g9_counts.tsv, g9_hypergeom.tsv, g9_matched_null.tsv,
g9_reproduction_checks.tsv
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os, sys
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy.stats import hypergeom
from _lb1_common import MGI_RES, DS, HERE, MGI, REFMEM, cellwise136, pb_direct, pb50, ortho, hgnc_sets

SEED = 20260903
NDRAW = 10000
RES = ["SFARI", "SynGO", "SynGO_post_only", "GENCC", "G2P_DD"]
FOUR = ["SFARI", "SynGO", "GENCC", "G2P_DD"]

cw = cellwise136()
pb = pb_direct().set_index("gene")
M = ortho()
H = hgnc_sets()
refmem = pd.read_csv(REFMEM, sep="\t")
SYM = {r: set(refmem.loc[refmem.reference == r, "human_symbol"].str.upper()) for r in refmem.reference.unique()}


def hkey(g):
    return M.at[g, "strict_human_hgnc"] if g in M.index else ""


def is_member(g, r, by="hgnc"):
    if by == "hgnc":
        k = hkey(g)
        return bool(k) and k in H[r]
    s = M.at[g, "strict_human_symbol"].upper() if g in M.index else ""
    return bool(s) and s in SYM[r]


# ---------------- gene x resource table
rows = []
for _, r in cw.iterrows():
    g = r.gene
    d = dict(gene=g, direction=r.direction,
             human_ortholog_strict=M.at[g, "strict_human_symbol"] if g in M.index else "",
             human_hgnc_strict=hkey(g),
             cellwise_avg_log2FC_mdx23_vs_mdx52=r.avg_log2FC, cellwise_p_val_adj=r.p_val_adj,
             cellwise_pct_mdx23=r["pct.1"], cellwise_pct_mdx52=r["pct.2"],
             PB_baseMean=pb.baseMean.get(g, np.nan), PB_log2FC_mdx23_vs_mdx52=pb.log2FoldChange.get(g, np.nan),
             PB_padj=pb.padj.get(g, np.nan))
    d["PB_padj_lt_0.05"] = bool(pd.notna(d["PB_padj"]) and d["PB_padj"] < 0.05)
    for res in RES + ["G2P_all"]:
        d[res] = is_member(g, res, "hgnc")
    for res in RES + ["G2P_all"]:
        d[f"{res}_symbolkey"] = is_member(g, res, "symbol")
    d["n_of_four"] = sum(d[x] for x in FOUR)
    d["any_of_four"] = d["n_of_four"] > 0
    d["all_four"] = d["n_of_four"] == 4
    d["all_four_G2Pall"] = all(d[x] for x in ["SFARI", "SynGO", "GENCC", "G2P_all"])
    rows.append(d)
T = pd.DataFrame(rows)
DS.relabel_frame(T).to_csv(f"{HERE}/g9_membership_136.tsv", sep="\t", index=False)

# ---------------- counts
cnt = []
for sub, S in [("all136", T), ("Down113", T[T.direction == "Down"]), ("Up23", T[T.direction == "Up"])]:
    d = dict(subset=sub, n=len(S))
    for res in RES + ["G2P_all"]:
        d[res] = int(S[res].sum())
    d["any_of_four(SFARI,SynGO,GENCC,G2P_DD)"] = int(S.any_of_four.sum())
    d["all_four(SFARI,SynGO,GENCC,G2P_DD)"] = ";".join(S.gene[S.all_four])
    d["any_of_four_G2Pall"] = int(S[["SFARI", "SynGO", "GENCC", "G2P_all"]].any(axis=1).sum())
    d["all_four_G2Pall"] = ";".join(S.gene[S.all_four_G2Pall])
    d["SynGO_genes"] = ";".join(S.gene[S.SynGO])
    d["SFARI_genes"] = ";".join(S.gene[S.SFARI])
    d["SynGO_post_only_genes"] = ";".join(S.gene[S.SynGO_post_only])
    cnt.append(d)
C = DS.relabel_frame(pd.DataFrame(cnt))   # retargeted: subset labels without the old counts in new-data mirrors
C.to_csv(f"{HERE}/g9_counts.tsv", sep="\t", index=False)

# ---------------- hypergeometric, universe baseMean>=5 (strict_keepU)
U5 = set(pb.index[pb.baseMean >= 5])
Q = {DS.label("all136"): set(cw.gene), DS.label("Down113"): set(cw.gene[cw.direction == "Down"]), DS.label("Up23"): set(cw.gene[cw.direction == "Up"])}
hyp = []
for qn, q in Q.items():
    for res in RES:
        RG = {g for g in U5 if is_member(g, res)}
        qq = q & U5; k = len(qq & RG); N = len(U5); exp = len(qq) * len(RG) / N
        hyp.append(dict(query=qn, reference=res, N=N, K=len(RG), n=len(qq), hits=k, expected=exp,
                        fold=k / exp, p=hypergeom.sf(k - 1, N, len(RG), len(qq)) if k else 1.0,
                        test="hypergeometric upper tail"))
HY = pd.DataFrame(hyp)
HY.to_csv(f"{HERE}/g9_hypergeom.tsv", sep="\t", index=False)

# ---------------- expression-matched null (port of analysis_03 S17B block)
REFS6 = ["SFARI", "SynGO", "SynGO_post_only", "SynGO_pre_only", "GENCC", "G2P_DD"]
nul = []
for qn, q in Q.items():
    for thr in (1, 5):
        rng = np.random.default_rng(SEED)
        Tb = pb[pb.baseMean >= thr].copy()
        Tb["decile"] = pd.qcut(Tb.baseMean.rank(method="first"), 20, labels=False)
        in_set = Tb.index.isin(q)
        comp = Tb.loc[in_set, "decile"].value_counts().sort_index()
        pools = {d: Tb.index[Tb.decile == d].to_numpy() for d in comp.index}
        for res in REFS6:
            ref = {g for g in Tb.index if is_member(g, res)}
            obs = len(set(Tb.index[in_set]) & ref)
            null = np.empty(NDRAW)
            for i in range(NDRAW):
                draw = np.concatenate([rng.choice(pools[d], size=n, replace=False) for d, n in comp.items()])
                null[i] = len(set(draw) & ref)
            nul.append(dict(query=qn, universe_thr=thr, universe_n=len(Tb), n_query=int(in_set.sum()), reference=res,
                            observed=obs, null_mean=null.mean(), fold=obs / null.mean(),
                            empirical_p=(np.sum(null >= obs) + 1) / (NDRAW + 1),
                            test=f"expression-matched null, 20 baseMean bins, {NDRAW} draws, seed {SEED}"))
NU = pd.DataFrame(nul)
NU.to_csv(f"{HERE}/g9_matched_null.tsv", sep="\t", index=False)

# ---------------- reproduction checks
chk = []
E = pd.read_csv(f"{MGI_RES}/enrichment_hypergeom.tsv", sep="\t")   # M07i, same mirror
E = E[E["mode"] == "strict_keepU"]
qmap = {DS.label("all136"): DS.label("cellwise136"), DS.label("Down113"): "cellwise_Down", DS.label("Up23"): "cellwise_Up"}
for _, r in HY.iterrows():
    e = E[(E["query"] == qmap[r["query"]]) & (E.reference == r.reference)].iloc[0]
    chk.append(dict(check=f"hypergeom {r['query']} {r.reference}", mine=f"{r.hits}/{r.n}, K={r.K}, p={r.p:.6g}",
                    existing=f"{e.hits}/{e.n}, K={e.K}, p={e.p:.6g}",
                    identical=bool(r.hits == e.hits and r.K == e.K and r.n == e.n and np.isclose(r.p, e.p, rtol=1e-10))))
S = pd.read_csv(f"{MGI_RES}/s17b_matched_null.tsv", sep="\t")
S = S[S["mode"] == "strict_keepU"]
for _, r in NU[NU["query"] == DS.label("all136")].iterrows():
    e = S[(S.universe_thr == r.universe_thr) & (S.reference == r.reference)].iloc[0]
    chk.append(dict(check=f"matched null all136 thr{r.universe_thr} {r.reference}",
                    mine=f"obs {r.observed}, null {r.null_mean:.4f}, p {r.empirical_p:.6g}",
                    existing=f"obs {e.observed}, null {e.null_mean:.4f}, p {e.empirical_p:.6g}",
                    identical=bool(r.observed == e.observed and np.isclose(r.null_mean, e.null_mean, atol=1e-12)
                                   and np.isclose(r.empirical_p, e.empirical_p, atol=1e-12))))
# symbol key vs HGNC key, per gene
for res in RES + ["G2P_all"]:
    diff = T.gene[T[res] != T[f"{res}_symbolkey"]].tolist()
    chk.append(dict(check=f"membership key agreement {res} (HGNC ID vs reference_memberships.tsv symbol)",
                    mine=f"HGNC {int(T[res].sum())}", existing=f"symbol {int(T[f'{res}_symbolkey'].sum())}",
                    identical=not diff, note=";".join(diff)))
# PB50 composition with the same membership code vs composition_50.tsv strict_keepU
p50 = pb50()
comp50 = pd.read_csv(f"{MGI_RES}/composition_50.tsv", sep="\t").set_index("mode").loc["strict_keepU"]
mine50 = {r: sum(is_member(g, r) for g in p50.gene) for r in ["SFARI", "SynGO", "GENCC", "G2P_all", "SynGO_post_only"]}
any50 = sum(any(is_member(g, r) for r in ["SFARI", "SynGO", "GENCC", "G2P_all"]) for g in p50.gene)
all50 = ";".join(sorted(g for g in p50.gene if all(is_member(g, r) for r in ["SFARI", "SynGO", "GENCC", "G2P_all"])))
m = (mine50["SFARI"], mine50["SynGO"], mine50["GENCC"], mine50["G2P_all"], mine50["SynGO_post_only"], any50, all50)
e = (int(comp50.SFARI_n), int(comp50.SynGO_n), int(comp50.GENCC_n), int(comp50.G2P_all_n), int(comp50.SynGO_post_only_n),
     int(comp50.any_of_4), comp50.all_4)
chk.append(dict(check="PB50 composition (membership code check; SFARI, SynGO, GENCC, G2P_all, post, any, all4)",
                mine=str(m), existing=str(e), identical=m == e))
CK = DS.relabel_frame(pd.DataFrame(chk))
CK.to_csv(f"{HERE}/g9_reproduction_checks.tsv", sep="\t", index=False)

pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 120)
print(C.drop(columns=["SynGO_genes", "SFARI_genes", "SynGO_post_only_genes"]).to_string(index=False))
print(HY.to_string(index=False))
print(NU.drop(columns="test").to_string(index=False))
print(CK.to_string(index=False))
