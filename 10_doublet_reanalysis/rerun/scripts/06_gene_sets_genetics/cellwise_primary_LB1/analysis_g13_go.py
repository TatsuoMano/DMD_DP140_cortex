#!/usr/bin/env python3
"""G13 (LB1, 2026-09-29): GO BP over-representation of the cell-wise 136 genes, Down-113 and Up-23.

Port of Analysis/2026-09-03_full_reaudit/B_expressed_universe/analysis_go_expressed_universe.py (unchanged
test; only the query set varies). Mouse symbols against MSigDB m5.go.bp v2023.2.Mm (no orthology step).
  universes: all GO-annotated genes; PB baseMean>=1; PB baseMean>=5 (expressed universe, 7,687)
  terms with 10-500 universe genes; hypergeometric upper tail; BH within universe
  expression-matched null: universe baseMean>=1, 20 baseMean-rank bins, 5,000 draws, seed 3
  (generator re-seeded per query; draws shared across the terms of that query, as in the source).
Terms in the matched null: the seven terms of the source script, plus the ten smallest-p terms of the
query in the baseMean>=5 universe.
Step 1 checks that the Down-113 run reproduces GO_BP_by_universe.csv and GO_BP_expression_matched_null.csv.
Outputs: g13_GO_BP_by_universe.tsv, g13_GO_BP_matched_null.tsv, g13_GO_top_terms.tsv, g13_reproduction_checks.tsv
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
from _lb1_common import DS, HERE, ROOT, cellwise136, pb_direct

SEED = 3
NDRAW = 5000
GMT = DR.orig("2026-09-03_full_reaudit/B_expressed_universe/m5.go.bp.v2023.2.Mm.symbols.gmt")   # public MSigDB file (the folder prefix became file-level in wave 2)
TERMS7 = ["GOBP_CELL_JUNCTION_ASSEMBLY", "GOBP_SYNAPSE_ASSEMBLY", "GOBP_SYNAPSE_ORGANIZATION",
          "GOBP_REGULATION_OF_TRANS_SYNAPTIC_SIGNALING", "GOBP_REGULATION_OF_SYNAPTIC_PLASTICITY",
          "GOBP_REGULATION_OF_MEMBRANE_POTENTIAL", "GOBP_REGULATION_OF_SYNAPSE_STRUCTURE_OR_ACTIVITY"]

cw = cellwise136()
Q = {DS.label("Down113"): set(cw.gene[cw.direction == "Down"]), DS.label("all136"): set(cw.gene), DS.label("Up23"): set(cw.gene[cw.direction == "Up"])}
pb = pb_direct().set_index("gene")
gmt = {}
for l in open(GMT):
    p = l.rstrip("\n").split("\t"); gmt[p[0]] = set(p[2:])


def run(query, universe, label):
    U = set(universe); q = query & U; N = len(U)
    rows = []
    for t, s in gmt.items():
        su = s & U
        if len(su) < 10 or len(su) > 500:
            continue
        k = len(q & su)
        rows.append(dict(term=t, set_n=len(su), hits=k, fold=(k / len(q)) / (len(su) / N) if k else 0,
                         p=hypergeom.sf(k - 1, N, len(su), len(q))))
    d = pd.DataFrame(rows).sort_values("p").reset_index(drop=True)
    m = len(d); d["BH"] = (d.p * m / (d.index + 1))[::-1].cummin()[::-1].clip(upper=1)
    d.insert(0, "universe", label); d.insert(1, "N", N); d.insert(2, "n_query_in_universe", len(q))
    d["hit_genes"] = [";".join(sorted(query & gmt[t] & U)) for t in d.term]
    return d


UNIV = [(None, "all_GO_annotated"), (1, "expressed_baseMean>=1"), (5, "expressed_baseMean>=5")]
res = []
for qn, q in Q.items():
    for thr, lab in UNIV:
        U = set().union(*gmt.values()) if thr is None else set(pb.index[pb.baseMean >= thr])
        d = run(q, U, lab); d.insert(0, "query", qn); res.append(d)
ALL = pd.concat(res, ignore_index=True)
ALL.to_csv(f"{HERE}/g13_GO_BP_by_universe.tsv", sep="\t", index=False)

# matched null
Ub = pb[pb.baseMean >= 1].copy(); Ub["b"] = pd.qcut(Ub.baseMean.rank(method="first"), 20, labels=False)
nul = []
for qn, q in Q.items():
    rng = np.random.default_rng(SEED)
    qi = Ub.index.isin(q); comp = Ub.loc[qi, "b"].value_counts().sort_index()
    pools = {d: Ub.index[Ub.b == d].to_numpy() for d in comp.index}
    top = ALL[(ALL["query"] == qn) & (ALL.universe == "expressed_baseMean>=5")].head(10).term.tolist()
    terms = TERMS7 + [t for t in top if t not in TERMS7]
    draws = [set(np.concatenate([rng.choice(pools[d], size=n, replace=False) for d, n in comp.items()])) for _ in range(NDRAW)]
    for t in terms:
        s = gmt[t] & set(Ub.index); obs = len(q & s); null = np.array([len(dr & s) for dr in draws])
        nul.append(dict(query=qn, term=t, term_source="source seven" if t in TERMS7 else "top-10 baseMean>=5",
                        n_query_in_universe=int(qi.sum()), observed=obs, null_mean=null.mean(),
                        fold=obs / max(null.mean(), 1e-9), empirical_p=(np.sum(null >= obs) + 1) / (NDRAW + 1),
                        test=f"expression-matched null, universe baseMean>=1, 20 bins, {NDRAW} draws, seed {SEED}"))
NU = pd.DataFrame(nul)
NU.to_csv(f"{HERE}/g13_GO_BP_matched_null.tsv", sep="\t", index=False)

# top terms summary
top = (ALL.sort_values(["query", "universe", "p"]).groupby(["query", "universe"]).head(5)
       [["query", "universe", "N", "n_query_in_universe", "term", "set_n", "hits", "fold", "p", "BH"]])
nsig = ALL.groupby(["query", "universe"]).apply(lambda d: int((d.BH < 0.05).sum()), include_groups=False).rename("terms_BH_lt_0.05").reset_index()
top = top.merge(nsig, on=["query", "universe"])
top.to_csv(f"{HERE}/g13_GO_top_terms.tsv", sep="\t", index=False)

# reproduction checks (Down-113); retargeted: against the old GO tables in the replay mirrors only
chk = []
_ref1 = DS.old_reference(DR.mirror("2026-09-03_full_reaudit/B_expressed_universe/GO_BP_by_universe.csv", must_exist=False), "G13 Down GO tables")
_ref2 = DS.old_reference(DR.mirror("2026-09-03_full_reaudit/B_expressed_universe/GO_BP_expression_matched_null.csv", must_exist=False), "G13 Down GO matched null")
old = pd.read_csv(_ref1) if _ref1 else None
mine = ALL[ALL["query"] == "Down113"]
for lab in (["all_GO_annotated", "expressed_baseMean>=1", "expressed_baseMean>=5"] if _ref1 else []):
    a = old[old.universe == lab].set_index("term"); b = mine[mine.universe == lab].set_index("term")
    same_terms = set(a.index) == set(b.index)
    b = b.loc[a.index] if same_terms else b
    ok = same_terms and (a.hits.values == b.hits.values).all() and np.allclose(a.p.values, b.p.values, rtol=1e-9, atol=0) \
        and np.allclose(a.BH.values, b.BH.values, rtol=1e-9, atol=0)
    chk.append(dict(check=f"GO_BP_by_universe Down113 {lab}", n_terms_existing=len(a), n_terms_mine=len(b), identical=bool(ok)))
if _ref2:
    oldn = pd.read_csv(_ref2).set_index("term")
    mn = NU[(NU["query"] == "Down113") & NU.term.isin(oldn.index)].set_index("term").loc[oldn.index]
    ok = (oldn.observed.values == mn.observed.values).all() and np.allclose(oldn.null_mean.values, mn.null_mean.values, atol=1e-12) \
        and np.allclose(oldn.empirical_p.values, mn.empirical_p.values, atol=1e-12)
    chk.append(dict(check="GO_BP_expression_matched_null Down113 (7 terms)", n_terms_existing=len(oldn), n_terms_mine=len(mn), identical=bool(ok)))
CK = pd.DataFrame(chk, columns=["check", "n_terms_existing", "n_terms_mine", "identical"])
CK.to_csv(f"{HERE}/g13_reproduction_checks.tsv", sep="\t", index=False)

pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
print(CK.to_string(index=False))
print(top.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
print(NU.drop(columns="test").to_string(index=False, float_format=lambda x: f"{x:.3g}"))
