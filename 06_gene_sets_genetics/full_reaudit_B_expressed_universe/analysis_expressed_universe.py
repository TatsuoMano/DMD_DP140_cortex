"""Enrichment of the 136-gene set against an expressed-gene universe.

The manuscript's hypergeometric tests use a universe of 20,000 protein-coding genes. Neurons
express synaptic genes, so any set of genes drawn from what PN_L6_Htr2c expresses is enriched
for SynGO relative to the whole genome. The proper background is the set of genes that could
have been called: genes expressed in PN_L6_Htr2c. Here the universe is defined from the
per-mouse pseudo-bulk DESeq2 table (01_DESeq2_PB_mdx23_vs_mdx52.csv, baseMean) at several
thresholds, and every reference set is intersected with that universe before testing.
"""
import os, sys, re
import pandas as pd
from scipy.stats import hypergeom

HERE = os.path.dirname(os.path.abspath(__file__))
REBUILD = os.path.expanduser("~/Dropbox/Research/DMD-research/Analysis/2026-09-01_enrichment_rebuild/analysis_rebuild_enrichment_family.py")
src = open(REBUILD).read().split("# The BH family is the one A5 declared")[0]
exec(src)  # defines SFARI, SYNGO_ALL, SYNGO_ORG, POST_ONLY, PRE_ONLY, GENCC, G2P_DD, FULL, DOWN, UP, PB, PB_DOWN, pb table etc.

pb_all = pd.read_csv(f"{ROOT}/Analysis/2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")
pb_all["SYM"] = pb_all["gene"].str.upper()

REFS = [("SFARI_S1S2", SFARI), ("SynGO_all", SYNGO_ALL), ("SynGO_postsyn_only", POST_ONLY),
        ("SynGO_presyn_only", PRE_ONLY), ("GENCC_NDD", GENCC), ("G2P_DD", G2P_DD)]
QUERIES = [("136_full", FULL), ("Down_113", DOWN), ("Up_23", UP), ("PBcore_50", PB), ("PBcore_Down", PB_DOWN)]

rows = []
for label, thr in [("genome_20000", None), ("baseMean>=1", 1), ("baseMean>=5", 5), ("baseMean>=10", 10), ("baseMean>=20", 20)]:
    if thr is None:
        U = None; N = 20000
    else:
        U = set(pb_all.loc[pb_all.baseMean >= thr, "SYM"]); N = len(U)
    for rname, ref in REFS:
        ref_u = ref if U is None else (ref & U)
        for qname, q in QUERIES:
            q_u = q if U is None else (q & U)
            k = len(q_u & ref_u)
            exp = len(q_u) * len(ref_u) / N
            rows.append(dict(universe=label, N=N, reference=rname, ref_n=len(ref_u), query=qname, query_n=len(q_u),
                             hits=k, fold=k / exp if exp else float("nan"),
                             p=hypergeom.sf(k - 1, N, len(ref_u), len(q_u)) if k else 1.0))
df = pd.DataFrame(rows)
df.to_csv(f"{HERE}/enrichment_by_universe.csv", index=False)

# how many of the 136 are in each universe (sanity: all should be expressed)
for thr in [1, 5, 10, 20]:
    U = set(pb_all.loc[pb_all.baseMean >= thr, "SYM"])
    print(f"baseMean>={thr:2d}: universe {len(U):5d}; 136-set covered {len(FULL & U)}/136; PB50 covered {len(PB & U)}/50")

print()
piv = df[df["query"].isin(["136_full", "Down_113", "PBcore_50"])].pivot_table(
    index=["reference", "query"], columns="universe", values=["fold", "p"], aggfunc="first")
pd.set_option("display.width", 220)
for q in ["136_full", "Down_113", "PBcore_50"]:
    print(f"=== query {q} ===")
    sub = df[df["query"] == q].pivot(index="reference", columns="universe", values=["hits", "fold", "p"])
    cols = ["genome_20000", "baseMean>=1", "baseMean>=5", "baseMean>=10", "baseMean>=20"]
    out = pd.DataFrame({f"{u}": [f"{int(sub['hits'][u][r])} / {sub['fold'][u][r]:.2f}x / p={sub['p'][u][r]:.1e}" for r in sub.index] for u in cols}, index=sub.index)
    print(out.to_string()); print()

# ---- expression-matched null: random 136-gene sets drawn from the expressed universe with the
# same baseMean-decile composition as the 136-gene set (10,000 draws) ----
import numpy as np
rng = np.random.default_rng(20260903)
U = pb_all[pb_all.baseMean >= 1].copy()
U = U.drop_duplicates("SYM").set_index("SYM")
U["decile"] = pd.qcut(U.baseMean.rank(method="first"), 20, labels=False)
in_set = U.index.isin(FULL)
comp = U.loc[in_set, "decile"].value_counts().sort_index()
pools = {d: U.index[U.decile == d].to_numpy() for d in comp.index}
NDRAW = 10000
print(f"expression-matched null: universe baseMean>=1 ({len(U)} genes), 20 expression bins, {NDRAW} draws")
print(f"  median baseMean: 136-set {U.loc[in_set,'baseMean'].median():.0f} vs universe {U.baseMean.median():.0f}")
res = []
for rname, ref in REFS:
    obs = len(FULL & ref)
    null = np.empty(NDRAW)
    for i in range(NDRAW):
        draw = np.concatenate([rng.choice(pools[d], size=n, replace=False) for d, n in comp.items()])
        null[i] = len(set(draw) & ref)
    emp_p = (np.sum(null >= obs) + 1) / (NDRAW + 1)
    res.append(dict(reference=rname, observed=obs, null_mean=null.mean(), fold_vs_matched=obs / null.mean(),
                    empirical_p=emp_p, z=(obs - null.mean()) / null.std()))
    print(f"  {rname:20s} observed {obs:3d}  matched-null mean {null.mean():6.2f}  fold {obs/null.mean():.2f}x  z={ (obs-null.mean())/null.std():.1f}  empirical p={emp_p:.2g}")
pd.DataFrame(res).to_csv(f"{HERE}/expression_matched_null.csv", index=False)

# ---- robustness of the matched null: universe threshold x bin count x query set ----
print("\nmatched-null robustness (fold vs matched mean / empirical p):")
rob = []
for thr in [1, 5]:
    Ut = pb_all[pb_all.baseMean >= thr].drop_duplicates("SYM").set_index("SYM").copy()
    for nb in [10, 20]:
        Ut["b"] = pd.qcut(Ut.baseMean.rank(method="first"), nb, labels=False)
        for qname, q in [("136_full", FULL), ("Down_113", DOWN), ("PBcore_50", PB)]:
            qi = Ut.index.isin(q); compq = Ut.loc[qi, "b"].value_counts().sort_index()
            poolq = {d: Ut.index[Ut.b == d].to_numpy() for d in compq.index}
            line = f"  baseMean>={thr} bins={nb:2d} {qname:10s}"
            for rname, ref in [("SFARI_S1S2", SFARI), ("SynGO_all", SYNGO_ALL), ("SynGO_postsyn_only", POST_ONLY), ("GENCC_NDD", GENCC)]:
                obs = len(set(Ut.index[qi]) & ref)
                null = np.array([len(set(np.concatenate([rng.choice(poolq[d], size=n, replace=False) for d, n in compq.items()])) & ref) for _ in range(2000)])
                ep = (np.sum(null >= obs) + 1) / 2001
                rob.append(dict(thr=thr, bins=nb, query=qname, reference=rname, observed=obs, null_mean=null.mean(), fold=obs / null.mean(), p=ep))
                line += f" | {rname.split('_')[0]:6s} {obs/null.mean():.2f}x p={ep:.2g}"
            print(line)
pd.DataFrame(rob).to_csv(f"{HERE}/expression_matched_null_robustness.csv", index=False)
