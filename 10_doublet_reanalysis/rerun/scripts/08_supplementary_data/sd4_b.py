"""Supplementary Data v4, part B: key 16 (resource overlaps, GO, STRING), including the PB50 computations.

The PB50 tests reuse the code of the LB1 scripts (analysis_g9_memberships.py, analysis_g13_go.py) line by line
(those scripts run and write on import, so the loops are ported here). The port is validated by reproducing
the written LB1 tables for the 136 / Down-113 / Up-23 queries (all rows) before the PB50 values are used.
"""
# --- stage-3 B1 copy (2026-10-22) of Manuscript/Reviews/nc_rebuild_2026-09-28/v4/sd4_b.py: mouse-dependent inputs from the mirror of $DR_VARIANT (rerun/dr_paths.tsv,
# rerun/lib/drpaths.py guard), counts from the mirror, outputs to candidate/supplementary_data_v4/ (drsupp.py); edits in SUPP_EDITS.tsv ---
import os as _o, sys as _s
_s.path.insert(0, _o.path.dirname(_o.path.abspath(__file__)))
import drsupp; DR, DS = drsupp.setup()
# --- end of preamble ---
from sd4_common import *
import gzip
sys.path.insert(0, DR.script_dir("06_gene_sets_genetics/cellwise_primary_LB1"))   # retargeted _lb1_common (reads the mirror)
from _lb1_common import cellwise136, pb_direct, pb50, ortho, hgnc_sets  # noqa: E402
MGI = f"{A}/2026-09-24_mgi_strict_orthology"   # stage-3 B1: the analysis folder in the mirror
from scipy.stats import hypergeom  # noqa: E402
import sd4_f  # noqa: E402

LB1 = f"{CP}/LB1"; LB2 = f"{CP}/LB2"
CACHE = os.path.join(DR.MIRROR, "_run_logs", "supp_data_cache_pb50")   # stage-3 B1: cache of the ported PB computations of this mirror (v4/cache_pb50 holds the 2026-09 values)
NC = drsupp.counts(); LBL = drsupp.labels()   # stage-3 B1: counts and module labels of the mirror
os.makedirs(CACHE, exist_ok=True)
SEED9, ND9 = 20260903, 10000
RES5 = ["SFARI", "SynGO", "SynGO_post_only", "GENCC", "G2P_DD"]
REFS6 = ["SFARI", "SynGO", "SynGO_post_only", "SynGO_pre_only", "GENCC", "G2P_DD"]
RESNAME = {"SFARI": "SFARI", "SynGO": "SynGO", "SynGO_post_only": "SynGO postsynaptic only", "SynGO_pre_only": "SynGO presynaptic only", "GENCC": "GenCC", "G2P_DD": "G2P developmental disorders"}
SETNAME = {"all136": f"{NC['cw']} genes (cell-wise)", "Down113": f"{NC['cw_down']} lower in mdx52 (cell-wise)", "Up23": f"{NC['cw_up']} higher in mdx52 (cell-wise)",
           "PB50": f"{NC['pb']} pseudo-bulk genes", "PB50_Down31": f"{NC['pb_down']} lower in mdx52 (pseudo-bulk)", "PB50_Up19": f"{NC['pb_up']} higher in mdx52 (pseudo-bulk)"}
GENESETS = list(SETNAME)


def load_all():
    S = {}
    cw = cellwise136(); pb = pb_direct().set_index("gene"); p50 = pb50()
    S["pb"] = pb
    S["Q"] = {"all136": set(cw.gene), "Down113": set(cw.gene[cw.direction == "Down"]), "Up23": set(cw.gene[cw.direction == "Up"]),
              "PB50": set(p50.gene), "PB50_Down31": set(p50.gene[p50.direction == "Down"]), "PB50_Up19": set(p50.gene[p50.direction == "Up"])}
    S["cw"] = cw; S["p50"] = p50
    M = ortho(); H = hgnc_sets()
    memb = {}
    for res in REFS6 + ["G2P_all"]:
        d = {}
        for g in pb.index:
            k = M.at[g, "strict_human_hgnc"] if g in M.index else ""
            d[g] = bool(k) and k in H[res]
        memb[res] = d
    S["memb"] = memb
    return S


def hypergeom_rows(S):
    pb = S["pb"]; U5 = set(pb.index[pb.baseMean >= 5]); rows = []
    for qn in GENESETS:
        q = S["Q"][qn]
        for res in REFS6:
            if res == "SynGO_pre_only":
                continue
            RG = {g for g in U5 if S["memb"][res][g]}
            qq = q & U5; k = len(qq & RG); N = len(U5); exp = len(qq) * len(RG) / N
            rows.append(dict(query=qn, reference=res, N=N, K=len(RG), n=len(qq), hits=k, expected=exp, fold=k / exp,
                             p=hypergeom.sf(k - 1, N, len(RG), len(qq)) if k else 1.0,
                             hit_genes=";".join(sorted(qq & RG))))
    return pd.DataFrame(rows)


def matched_null_rows(S):
    fn = f"{CACHE}/matched_null_g9port.tsv"
    if os.path.exists(fn):
        return pd.read_csv(fn, sep="\t")
    pb = S["pb"]; rows = []
    for qn in GENESETS:
        q = S["Q"][qn]
        for thr in (1, 5):
            rng = np.random.default_rng(SEED9)
            Tb = pb[pb.baseMean >= thr].copy()
            Tb["decile"] = pd.qcut(Tb.baseMean.rank(method="first"), 20, labels=False)
            in_set = Tb.index.isin(q)
            comp = Tb.loc[in_set, "decile"].value_counts().sort_index()
            pos = np.arange(len(Tb))
            pools = {d: pos[(Tb.decile == d).to_numpy()] for d in comp.index}
            for res in REFS6:
                refm = np.array([S["memb"][res][g] for g in Tb.index])
                obs = int(refm[in_set].sum())
                null = np.empty(ND9)
                for i in range(ND9):
                    draw = np.concatenate([rng.choice(pools[d], size=n, replace=False) for d, n in comp.items()])
                    null[i] = refm[draw].sum()
                rows.append(dict(query=qn, universe_thr=thr, universe_n=len(Tb), n_query=int(in_set.sum()), reference=res, observed=obs,
                                 null_mean=null.mean(), fold=obs / null.mean(), empirical_p=(np.sum(null >= obs) + 1) / (ND9 + 1)))
            print("  matched null", qn, thr, flush=True)
    d = pd.DataFrame(rows); d.to_csv(fn, sep="\t", index=False)
    return d


GMT = f"{ORIG}/2026-09-03_full_reaudit/B_expressed_universe/m5.go.bp.v2023.2.Mm.symbols.gmt"   # MSigDB file: not mouse-dependent
TERMS7 = ["GOBP_CELL_JUNCTION_ASSEMBLY", "GOBP_SYNAPSE_ASSEMBLY", "GOBP_SYNAPSE_ORGANIZATION", "GOBP_REGULATION_OF_TRANS_SYNAPTIC_SIGNALING",
          "GOBP_REGULATION_OF_SYNAPTIC_PLASTICITY", "GOBP_REGULATION_OF_MEMBRANE_POTENTIAL", "GOBP_REGULATION_OF_SYNAPSE_STRUCTURE_OR_ACTIVITY"]
UNIV = [(None, "all_GO_annotated"), (1, "expressed_baseMean>=1"), (5, "expressed_baseMean>=5")]


def go_rows(S):
    fn = f"{CACHE}/go_g13port.tsv"; fn2 = f"{CACHE}/go_null_g13port.tsv"
    if os.path.exists(fn) and os.path.exists(fn2):
        return pd.read_csv(fn, sep="\t", keep_default_na=False, na_values=[""]), pd.read_csv(fn2, sep="\t")
    pb = S["pb"]; gmt = {}
    for l in open(GMT):
        p = l.rstrip("\n").split("\t"); gmt[p[0]] = set(p[2:])

    def run(query, universe, label):
        U = set(universe); q = query & U; N = len(U); rows = []
        for t, s in gmt.items():
            su = s & U
            if len(su) < 10 or len(su) > 500:
                continue
            k = len(q & su)
            rows.append(dict(term=t, set_n=len(su), hits=k, fold=(k / len(q)) / (len(su) / N) if k else 0, p=hypergeom.sf(k - 1, N, len(su), len(q))))
        d = pd.DataFrame(rows).sort_values("p").reset_index(drop=True)
        m = len(d); d["BH"] = (d.p * m / (d.index + 1))[::-1].cummin()[::-1].clip(upper=1)
        d.insert(0, "universe", label); d.insert(1, "N", N); d.insert(2, "n_query_in_universe", len(q))
        d["hit_genes"] = [";".join(sorted(query & gmt[t] & U)) for t in d.term]
        return d
    qs = {"Down113": S["Q"]["Down113"], "all136": S["Q"]["all136"], "Up23": S["Q"]["Up23"], "PB50": S["Q"]["PB50"]}
    res = []
    for qn, q in qs.items():
        for thr, lab in UNIV:
            U = set().union(*gmt.values()) if thr is None else set(pb.index[pb.baseMean >= thr])
            d = run(q, U, lab); d.insert(0, "query", qn); res.append(d)
    ALL = pd.concat(res, ignore_index=True)
    Ub = pb[pb.baseMean >= 1].copy(); Ub["b"] = pd.qcut(Ub.baseMean.rank(method="first"), 20, labels=False)
    pos = np.arange(len(Ub)); nul = []
    for qn, q in qs.items():
        rng = np.random.default_rng(3)
        qi = Ub.index.isin(q); comp = Ub.loc[qi, "b"].value_counts().sort_index()
        pools = {d: pos[(Ub.b == d).to_numpy()] for d in comp.index}
        top = ALL[(ALL["query"] == qn) & (ALL.universe == "expressed_baseMean>=5")].head(10).term.tolist()
        terms = TERMS7 + [t for t in top if t not in TERMS7]
        draws = [np.concatenate([rng.choice(pools[d], size=n, replace=False) for d, n in comp.items()]) for _ in range(5000)]
        idx = set(Ub.index)
        for t in terms:
            mask = np.array([g in gmt[t] for g in Ub.index])
            obs = int(mask[qi].sum()); null = np.array([mask[dr].sum() for dr in draws])
            nul.append(dict(query=qn, term=t, term_source="source seven" if t in TERMS7 else "top-10 baseMean>=5", n_query_in_universe=int(qi.sum()),
                            observed=obs, null_mean=null.mean(), fold=obs / max(null.mean(), 1e-9), empirical_p=(np.sum(null >= obs) + 1) / 5001))
        print("  GO null", qn, flush=True)
    NU = pd.DataFrame(nul)
    ALL.to_csv(fn, sep="\t", index=False); NU.to_csv(fn2, sep="\t", index=False)
    return pd.read_csv(fn, sep="\t", keep_default_na=False, na_values=[""]), NU


def build16():
    ck = Check("SD16")
    S = load_all(); pb = S["pb"]
    # ---------------- Overlaps
    HY = hypergeom_rows(S)
    NU = matched_null_rows(S)
    g9h = drsupp.oldkeys(pd.read_csv(f"{LB1}/g9_hypergeom.tsv", sep="\t"), "query"); g9n = drsupp.oldkeys(pd.read_csv(f"{LB1}/g9_matched_null.tsv", sep="\t"), "query")
    ck.eq("g9 hypergeom rows (15)", len(g9h), 15); ck.eq("g9 matched null rows (36)", len(g9n), 36)
    h = HY[HY["query"].isin(["all136", "Down113", "Up23"])].merge(g9h, on=["query", "reference"], suffixes=("", "_g9"), validate="1:1")
    ck.eq("reproduced hypergeometric rows", len(h), 15)
    for c in ["N", "K", "n", "hits"]:
        ck.series(f"hypergeom {c} vs g9_hypergeom.tsv", h[c].values, h[c + "_g9"].values, src="LB1/g9_hypergeom.tsv")
    for c in ["expected", "fold", "p"]:
        ck.series(f"hypergeom {c} vs g9_hypergeom.tsv", h[c].values, h[c + "_g9"].values, tol=1e-12, src="LB1/g9_hypergeom.tsv")
    n_ = NU[NU["query"].isin(["all136", "Down113", "Up23"])].merge(g9n, on=["query", "universe_thr", "reference"], suffixes=("", "_g9"), validate="1:1")
    ck.eq("reproduced matched null rows", len(n_), 36)
    for c in ["universe_n", "n_query", "observed"]:
        ck.series(f"matched null {c} vs g9_matched_null.tsv", n_[c].values, n_[c + "_g9"].values, src="LB1/g9_matched_null.tsv")
    for c in ["null_mean", "fold", "empirical_p"]:
        ck.series(f"matched null {c} vs g9_matched_null.tsv", n_[c].values, n_[c + "_g9"].values, tol=1e-12, src="LB1/g9_matched_null.tsv")
    # PB50 hypergeometric vs the earlier MGI-strict analysis
    E = drsupp.oldkeys(pd.read_csv(f"{MGI}/results/enrichment_hypergeom.tsv", sep="\t"), "query"); E = E[E["mode"] == "strict_keepU"]
    for qn, en in [("PB50", "PB50"), ("PB50_Down31", "PB50_Down")]:
        for res in RES5:
            r = HY[(HY["query"] == qn) & (HY.reference == res)].iloc[0]; e = E[(E["query"] == en) & (E.reference == res)].iloc[0]
            ck.eq(f"{qn} {res} hits/K/n", (int(r.hits), int(r.K), int(r.n)), (int(e.hits), int(e.K), int(e.n)), src="Analysis/2026-09-24_mgi_strict_orthology/results/enrichment_hypergeom.tsv")
            ck.eq(f"{qn} {res} p", float(r.p), float(e.p), tol=1e-10, src="Analysis/2026-09-24_mgi_strict_orthology/results/enrichment_hypergeom.tsv")
    comp = pd.read_csv(f"{MGI}/results/composition_50.tsv", sep="\t").set_index("mode").loc["strict_keepU"]
    p50g = sorted(S["Q"]["PB50"]); mem = S["memb"]
    for res, col in [("SFARI", "SFARI_n"), ("SynGO", "SynGO_n"), ("GENCC", "GENCC_n"), ("G2P_all", "G2P_all_n"), ("SynGO_post_only", "SynGO_post_only_n")]:
        ck.eq(f"PB50 composition {res}", sum(mem[res][g] for g in p50g), int(comp[col]), src="Analysis/2026-09-24_mgi_strict_orthology/results/composition_50.tsv")
    ck.eq("PB50 any of four", sum(any(mem[r][g] for r in ["SFARI", "SynGO", "GENCC", "G2P_all"]) for g in p50g), int(comp.any_of_4), src="composition_50.tsv")
    ck.eq("PB50 all four", ";".join(g for g in p50g if all(mem[r][g] for r in ["SFARI", "SynGO", "GENCC", "G2P_all"])), comp.all_4, src="composition_50.tsv")
    ck.eq("PB set in universe baseMean>=5", int(HY[(HY["query"] == "PB50")].n.iloc[0]), NC["pb"], src="PB set of the mirror")
    # 136 overlap genes vs g9_counts
    g9c = drsupp.oldkeys(pd.read_csv(f"{LB1}/g9_counts.tsv", sep="\t"), "subset").set_index("subset")
    for qn, sub in [("all136", "all136"), ("Down113", "Down113"), ("Up23", "Up23")]:
        for res, col in [("SFARI", "SFARI_genes"), ("SynGO", "SynGO_genes"), ("SynGO_post_only", "SynGO_post_only_genes")]:
            got = HY[(HY["query"] == qn) & (HY.reference == res)].hit_genes.iloc[0]
            exp = g9c.at[sub, col]; exp = "" if pd.isna(exp) else exp
            ck.eq(f"{qn} {res} overlap genes vs g9_counts.tsv", ";".join(sorted(got.split(";"))) if got else "", ";".join(sorted(exp.split(";"))) if exp else "", src="LB1/g9_counts.tsv")
    # assemble Overlaps sheet
    rows = []
    for qn in GENESETS:
        for res in REFS6:
            d = {"Gene set": SETNAME[qn], "Genes in set": len(S["Q"][qn]), "Resource": RESNAME[res]}
            hr = HY[(HY["query"] == qn) & (HY.reference == res)]
            if len(hr):
                r = hr.iloc[0]
                d.update({"Universe genes (baseMean >= 5)": int(r.N), "Resource genes in the universe": int(r.K), "Set genes in the universe": int(r.n),
                          "Observed overlap": int(r.hits), "Expected overlap": r.expected, "Fold": r.fold, "Hypergeometric p (upper tail)": r.p, "Overlap genes": r.hit_genes})
            else:
                d.update({"Universe genes (baseMean >= 5)": None, "Resource genes in the universe": None, "Set genes in the universe": None,
                          "Observed overlap": None, "Expected overlap": None, "Fold": None, "Hypergeometric p (upper tail)": None, "Overlap genes": None})
            for thr in (1, 5):
                r = NU[(NU["query"] == qn) & (NU.universe_thr == thr) & (NU.reference == res)].iloc[0]
                pre = f"Matched null, baseMean >= {thr}: "
                d.update({pre + "universe genes": int(r.universe_n), pre + "set genes in the universe": int(r.n_query), pre + "observed overlap": int(r.observed),
                          pre + "null mean": r.null_mean, pre + "fold": r.fold, pre + "empirical p": r.empirical_p})
            rows.append(d)
    ov = pd.DataFrame(rows)
    # (checks on the assembled sheet against the source tables)
    for qn in ["all136", "Down113", "Up23"]:
        for thr in (1, 5):
            for res in REFS6:
                r = ov[(ov["Gene set"] == SETNAME[qn]) & (ov["Resource"] == RESNAME[res])].iloc[0]
                s = g9n[(g9n["query"] == qn) & (g9n.universe_thr == thr) & (g9n.reference == res)].iloc[0]
                pre = f"Matched null, baseMean >= {thr}: "
                ck.eq(f"sheet {qn} {res} thr{thr} observed", int(r[pre + "observed overlap"]), int(s.observed), src="LB1/g9_matched_null.tsv (written sheet)")
                ck.eq(f"sheet {qn} {res} thr{thr} p", float(r[pre + "empirical p"]), float(s.empirical_p), tol=1e-12, src="LB1/g9_matched_null.tsv (written sheet)")
        for res in RES5:
            r = ov[(ov["Gene set"] == SETNAME[qn]) & (ov["Resource"] == RESNAME[res])].iloc[0]
            s = g9h[(g9h["query"] == qn) & (g9h.reference == res)].iloc[0]
            ck.eq(f"sheet {qn} {res} hypergeom p", float(r["Hypergeometric p (upper tail)"]), float(s.p), tol=1e-12, src="LB1/g9_hypergeom.tsv (written sheet)")
    ck.eq("Overlaps rows", len(ov), 36)
    ov_cols = [
        ("Gene set", "Query gene set: the 136 cell-wise genes and their 113 lower / 23 higher in mdx52 subsets, and the 50 pseudo-bulk genes (padj < 0.05) and their 31 lower / 19 higher in mdx52 subsets"),
        ("Genes in set", "Number of genes in the query set"),
        ("Resource", "Reference gene set, matched by strict 1:1 MGI human-mouse orthology on the HGNC ID: SFARI (score 1 and 2), SynGO (all), SynGO postsynaptic only, SynGO presynaptic only, GenCC (neurodevelopmental disease titles), Gene2Phenotype developmental disorder panel"),
        ("Universe genes (baseMean >= 5)", "Genes with pseudo-bulk baseMean >= 5 in PN_L6_Htr2c (7,687); genes without a strict ortholog stay in it as non-members. The hypergeometric test is not defined for SynGO presynaptic only in this analysis"),
        ("Resource genes in the universe", "Universe genes belonging to the resource"),
        ("Set genes in the universe", "Query genes in the universe"),
        ("Observed overlap", "Query genes belonging to the resource"),
        ("Expected overlap", "Set genes in the universe x resource genes / universe genes"),
        ("Fold", "Observed / expected"),
        ("Hypergeometric p (upper tail)", "One-sided hypergeometric p of an overlap at least as large as observed (1 if the overlap is 0)"),
        ("Overlap genes", "Query genes belonging to the resource, sorted, separated by semicolons"),
    ]
    for thr in (1, 5):
        pre = f"Matched null, baseMean >= {thr}: "
        cols_add = [(pre + "universe genes", f"Genes with baseMean >= {thr} from which random sets were drawn"),
                    (pre + "set genes in the universe", "Query genes in that universe"),
                    (pre + "observed overlap", "Query genes belonging to the resource, within that universe"),
                    (pre + "null mean", "Mean overlap of 10,000 random gene sets with the same number of genes in each of 20 baseMean-rank bins (no replacement within a draw)"),
                    (pre + "fold", "Observed overlap / null mean"),
                    (pre + "empirical p", "(number of draws with overlap >= observed + 1) / (10,000 + 1), one-sided; numpy default_rng seed 20260903, re-seeded per gene set and universe")]
        ov_cols += cols_add
    ov = ov[[c for c, _ in ov_cols]]
    nf_ov = {c: "0.0000" for c, _ in ov_cols if c.endswith("fold") or c.endswith("null mean") or c == "Expected overlap" or c == "Fold"}
    nf_ov.update({c: "0.0000" for c, _ in ov_cols if c.endswith("empirical p") or c.startswith("Hypergeometric")})
    # ---------------- GO
    ALL, GN = go_rows(S)
    g13 = drsupp.oldkeys(pd.read_csv(f"{LB1}/g13_GO_BP_by_universe.tsv", sep="\t", keep_default_na=False, na_values=[""]), "query")
    g13n = drsupp.oldkeys(pd.read_csv(f"{LB1}/g13_GO_BP_matched_null.tsv", sep="\t"), "query")
    ck.eq("g13 null rows: 3 gene sets x (7 source terms + top-10 terms not among them)", len(g13n), sum(7 + len([t for t in g13[(g13["query"] == q) & (g13.universe == "expressed_baseMean>=5")].sort_values("p", kind="stable").head(10).term if t not in TERMS7]) for q in ["all136", "Down113", "Up23"]))
    mine = ALL[ALL["query"].isin(["Down113", "all136", "Up23"])]
    ck.eq("reproduced GO rows", len(mine), len(g13))
    k1 = ["query", "universe", "term"]
    a = g13.sort_values(k1).reset_index(drop=True); b = mine.sort_values(k1).reset_index(drop=True)
    for c in ["N", "n_query_in_universe", "set_n", "hits"]:
        ck.series(f"GO {c} vs g13_GO_BP_by_universe.tsv", b[c].values, a[c].values, src="LB1/g13_GO_BP_by_universe.tsv")
    ck.series("GO term keys", (b["query"] + "|" + b.universe + "|" + b.term).values, (a["query"] + "|" + a.universe + "|" + a.term).values, src="LB1/g13_GO_BP_by_universe.tsv")
    ck.series("GO hit genes", b.hit_genes.fillna("").values, a.hit_genes.fillna("").values, src="LB1/g13_GO_BP_by_universe.tsv")
    for c in ["fold", "p", "BH"]:
        ck.series(f"GO {c} vs g13_GO_BP_by_universe.tsv", b[c].values, a[c].values, tol=1e-12, src="LB1/g13_GO_BP_by_universe.tsv")
    # stage-3 B1: the cross-check with the 2026-09-03 expressed-universe GO tables is not run (the mirror has no rerun of those tables; the LB1 tables of the mirror are reproduced above)
    gm = GN[GN["query"].isin(["Down113", "all136", "Up23"])].merge(g13n, on=["query", "term"], suffixes=("", "_g13"), validate="1:1")
    ck.eq("reproduced GO null rows", len(gm), len(g13n))
    ck.series("GO null observed vs g13", gm.observed.values, gm.observed_g13.values, src="LB1/g13_GO_BP_matched_null.tsv")
    ck.series("GO null p vs g13", gm.empirical_p.values, gm.empirical_p_g13.values, tol=1e-12, src="LB1/g13_GO_BP_matched_null.tsv")
    ck.series("GO null mean vs g13", gm.null_mean.values, gm.null_mean_g13.values, tol=1e-12, src="LB1/g13_GO_BP_matched_null.tsv")
    ck.series("GO null source labels", gm.term_source.values, gm.term_source_g13.values, src="LB1/g13_GO_BP_matched_null.tsv")
    QN = {"all136": "all136", "Down113": "Down113", "Up23": "Up23", "PB50": "PB50"}
    ordq = ["all136", "Down113", "Up23", "PB50"]
    # rows for the sheet: the primary rows of the LB1 table for the three cell-wise sets (identical, checked above), computed rows for PB50
    srcgo = pd.concat([g13.assign(_o=0), ALL[ALL["query"] == "PB50"].assign(_o=1)], ignore_index=True)
    srcgo["_q"] = srcgo["query"].map({q: i for i, q in enumerate(ordq)}); srcgo["_u"] = srcgo.universe.map({"all_GO_annotated": 0, "expressed_baseMean>=1": 1, "expressed_baseMean>=5": 2})
    srcgo = srcgo.sort_values(["_q", "_u", "p", "term"], kind="stable").reset_index(drop=True)
    ck.eq("PB50 GO universes", sorted(ALL[ALL["query"] == "PB50"].universe.unique()), sorted(["all_GO_annotated", "expressed_baseMean>=1", "expressed_baseMean>=5"]))
    ck.eq("PB genes in expressed baseMean>=5 universe", int(ALL[(ALL["query"] == "PB50") & (ALL.universe == "expressed_baseMean>=5")].n_query_in_universe.iloc[0]), NC["pb"], src="pseudo-bulk table")
    go = pd.DataFrame({"Gene set": srcgo["query"].map(SETNAME), "Universe": srcgo.universe.map({"all_GO_annotated": "All GO-annotated genes", "expressed_baseMean>=1": "Expressed genes, baseMean >= 1", "expressed_baseMean>=5": "Expressed genes, baseMean >= 5"}),
                       "Universe genes": srcgo.N, "Set genes in the universe": srcgo.n_query_in_universe, "GO term": srcgo.term, "Term genes in the universe": srcgo.set_n,
                       "Hits": srcgo.hits, "Fold": srcgo.fold, "p (hypergeometric, upper tail)": srcgo.p, "BH q within the universe": srcgo.BH, "Hit genes": srcgo.hit_genes})
    ck.eq("GO BP rows", len(go), len(g13) + int((ALL["query"] == "PB50").sum()))
    go_cols = [("Gene set", "Query gene set (136 and its two subsets: cell-wise; 50: pseudo-bulk)"),
               ("Universe", "Background: all genes annotated to any GO BP term of the collection, or expressed genes with pseudo-bulk baseMean >= 1 or >= 5 in PN_L6_Htr2c"),
               ("Universe genes", "Genes in the background"), ("Set genes in the universe", "Query genes in the background"),
               ("GO term", "MSigDB m5.go.bp v2023.2.Mm term (mouse symbols); terms with 10-500 genes in the background were tested"),
               ("Term genes in the universe", "Term genes in the background"), ("Hits", "Query genes in the term"),
               ("Fold", "(hits / set genes in the universe) / (term genes / universe genes); 0 if no hit"),
               ("p (hypergeometric, upper tail)", "One-sided hypergeometric p"), ("BH q within the universe", "Benjamini-Hochberg q over all tested terms of that gene set and background"),
               ("Hit genes", "Query genes in the term, sorted, separated by semicolons")]
    gnu = pd.concat([g13n.assign(_o=0), GN[GN["query"] == "PB50"].assign(_o=1)], ignore_index=True)
    gnu["_q"] = gnu["query"].map({q: i for i, q in enumerate(ordq)}); gnu = gnu.sort_values(["_q", "_o"], kind="stable").reset_index(drop=True)
    gnu2 = pd.DataFrame({"Gene set": gnu["query"].map(SETNAME), "GO term": gnu.term, "Term selection": gnu.term_source.map({"source seven": "Seven terms selected before doublet removal", "top-10 baseMean>=5": "Ten smallest p in the baseMean >= 5 background"}),
                         "Set genes in the universe": gnu.n_query_in_universe, "Observed hits": gnu.observed, "Null mean": gnu.null_mean, "Fold": gnu.fold, "Empirical p": gnu.empirical_p})
    ck.eq("GO null rows", len(gnu2), len(g13n) + int((GN["query"] == "PB50").sum()))
    ck.eq("GO null: every PB50 term is a GO term", int(gnu2[gnu2["Gene set"] == SETNAME["PB50"]]["GO term"].str.startswith("GOBP_").all()), 1)
    gn_cols = [("Gene set", "Query gene set"), ("GO term", "MSigDB m5.go.bp v2023.2.Mm term"),
               ("Term selection", "Seven terms selected from the results for the lower genes before doublet removal, plus the ten terms with the smallest p in the baseMean >= 5 background for that gene set"),
               ("Set genes in the universe", "Query genes among the genes with baseMean >= 1 (the background of the null)"),
               ("Observed hits", "Query genes in the term (term restricted to the baseMean >= 1 background)"),
               ("Null mean", "Mean hits of 5,000 random gene sets with the same number of genes in each of 20 baseMean-rank bins (baseMean >= 1 background, numpy default_rng seed 3 re-seeded per gene set; the same draws serve all terms of a gene set)"),
               ("Fold", "Observed hits / max(null mean, 1e-9)"), ("Empirical p", "(number of draws with hits >= observed + 1) / (5,000 + 1), one-sided")]
    # ---------------- STRING
    ed = {}
    for nm, fn in [("all136", "S136_edges.tsv"), ("PB50", "PB50_edges.tsv")]:
        ed[nm] = pd.read_csv(f"{LB2}/{fn}", sep="\t")
    cp = {nm: pd.read_csv(f"{LB2}/{fn}", sep="\t") for nm, fn in [("all136", "S136_components.tsv"), ("PB50", "PB50_components.tsv")]}
    ns = drsupp.oldkeys(pd.read_csv(f"{LB2}/null_summary.tsv", sep="\t"), "set")
    ck.eq("null_summary rows", len(ns), 24, src="LB2/null_summary.tsv")
    for nm, sname in [("all136", "S136"), ("PB50", "PB50")]:
        main = ns[(ns.set == sname) & (ns.setting == "baseMean_20bins")].set_index("metric")
        e = ed[nm]
        ck.eq(f"{nm} edges = null_summary observed edges", len(e), int(main.at["edges", "observed"]), src="LB2/null_summary.tsv")
        ck.eq(f"{nm} genes with an edge", len(set(e.gene_A) | set(e.gene_B)), int(main.at["genes_with_edge", "observed"]), src="LB2/null_summary.tsv")
        ck.eq(f"{nm} largest component", int(cp[nm]["size"].max()), int(main.at["largest_cc", "observed"]), src="LB2/null_summary.tsv")
        ck.eq(f"{nm} component edges sum to edges", int(cp[nm].n_edges.sum()), len(e), src="LB2/S136_components.tsv / PB50_components.tsv")
        ck.eq(f"{nm} component genes = all query genes (singletons included)", sorted(";".join(cp[nm].genes).split(";")), sorted(S["Q"][nm]), src="LB2 components vs gene set")
        ck.eq(f"{nm} non-singleton component genes = edge genes", sorted(";".join(cp[nm][cp[nm]["size"] > 1].genes).split(";")), sorted(set(e.gene_A) | set(e.gene_B)), src="LB2 components vs edges")
        ck.eq(f"{nm} scores >= 0.4", int((e.combined_score >= 0.4).all()), 1, src="LB2 edges (STRING required score 400)")
        ck.eq(f"{nm} edge genes in the set", int(set(e.gene_A) | set(e.gene_B) <= S["Q"][nm]), 1, src="LB1/LB2 gene sets")
        ck.eq(f"{nm} no duplicate edges", int(len({tuple(sorted(x)) for x in zip(e.gene_A, e.gene_B)})), len(e))
    ee = pd.concat([ed["all136"].assign(g="all136"), ed["PB50"].assign(g="PB50")], ignore_index=True)
    ed2 = pd.DataFrame({"Gene set": ee.g.map(SETNAME), "Gene A": ee.gene_A, "Gene B": ee.gene_B, "STRING ID A": ee.stringId_A, "STRING ID B": ee.stringId_B, "Combined score": ee.combined_score})
    ed_cols = [("Gene set", "Query gene set"), ("Gene A", "Mouse gene symbol of one end of the edge"), ("Gene B", "Mouse gene symbol of the other end"),
               ("STRING ID A", "STRING v12.0 protein ID of gene A (species 10090)"), ("STRING ID B", "STRING v12.0 protein ID of gene B"),
               ("Combined score", "STRING combined score (0-1); only edges with score >= 0.4 (required score 400) are listed")]
    cc = pd.concat([cp["all136"].assign(g="all136"), cp["PB50"].assign(g="PB50")], ignore_index=True)
    cc2 = pd.DataFrame({"Gene set": cc.g.map(SETNAME), "Component": cc.component, "Genes": cc["size"], "Edges": cc.n_edges, "Gene symbols": cc.genes})
    cc_cols = [("Gene set", "Query gene set"), ("Component", "Connected component of the edge list (numbered by size; genes without an edge are single-gene components)"),
               ("Genes", "Genes in the component"), ("Edges", "Edges within the component"), ("Gene symbols", "Genes of the component, sorted, separated by semicolons")]
    nl = ns.rename(columns={"set": "Gene set", "setting": "Matching setting", "role": "Role", "n_query_matched": "Query genes in the universe", "n_universe": "Universe genes",
                            "n_bins": "Bins", "n_draws": "Draws", "metric": "Metric", "observed": "Observed", "null_mean": "Null mean", "null_sd": "Null SD", "null_median": "Null median",
                            "null_q025": "Null 2.5th percentile", "null_q975": "Null 97.5th percentile", "ratio_obs_over_mean": "Observed / null mean",
                            "n_null_ge_obs": "Draws with metric >= observed", "p_empirical": "Empirical p", "seed": "Seed"})
    nl["Gene set"] = nl["Gene set"].map({"S136": SETNAME["all136"], "PB50": SETNAME["PB50"]})
    nl["Matching setting"] = nl["Matching setting"].map({"baseMean_20bins": "baseMean, 20 bins", "baseMean_10bins": "baseMean, 10 bins", "baseMean_40bins": "baseMean, 40 bins", "cellwise_detection_20bins": "Cell-wise detection, 20 bins"})
    nl["Metric"] = nl["Metric"].map({"edges": "Edges", "genes_with_edge": "Genes with an edge", "largest_cc": "Largest connected component (genes)"})
    nl["Role"] = nl["Role"].map({"main": "Main", "sensitivity": "Sensitivity"})
    nl_cols = [("Gene set", "Query gene set"), ("Matching setting", "Quantity in which random sets were matched to the query: pseudo-bulk baseMean bins (20 main; 10 and 40 sensitivity), or the cell-wise detection rate (mean of the fractions of nuclei expressing in mdx23 and mdx52, from the all-gene cell-wise table, 20 bins)"),
               ("Role", "Main or sensitivity setting"), ("Query genes in the universe", "Query genes found in the STRING-mapped universe"),
               ("Universe genes", f"Genes with baseMean >= 1 that map to a STRING protein ({int(ns.n_universe.iloc[0]):,})"), ("Bins", "Number of matching bins"), ("Draws", "Number of random gene sets"),
               ("Metric", "Network statistic computed on the STRING edges (score >= 0.4) among the genes of a set"),
               ("Observed", "Value for the query set"), ("Null mean", "Mean over the random sets"), ("Null SD", "Standard deviation over the random sets"),
               ("Null median", "Median over the random sets"), ("Null 2.5th percentile", "2.5th percentile"), ("Null 97.5th percentile", "97.5th percentile"),
               ("Observed / null mean", "Observed value divided by the null mean"), ("Draws with metric >= observed", "Number of random sets with a value at least as large as observed"),
               ("Empirical p", "(draws with value >= observed + 1) / (draws + 1), one-sided"), ("Seed", "Random generator seed sequence, numpy default_rng([20260929, gene set index, setting index])")]
    ck.eq("STRING null rows", len(nl), 24)
    ck.series("STRING null empirical p = (n_ge + 1)/(draws + 1)", nl["Empirical p"].values, ((nl["Draws with metric >= observed"] + 1) / (nl.Draws + 1)).values, tol=1e-6, src="recomputed from LB2/null_summary.tsv")
    ck.series("STRING null ratio", nl["Observed / null mean"].values, (nl.Observed / nl["Null mean"]).values, tol=2e-3, src="recomputed from LB2/null_summary.tsv")
    nf_nl = {c: "0.000" for c in ["Null mean", "Null SD", "Null median", "Null 2.5th percentile", "Null 97.5th percentile", "Observed / null mean", "Empirical p"]}
    src_ov = [f"{LB1}/g9_hypergeom.tsv", f"{LB1}/g9_matched_null.tsv", f"{LB1}/g9_membership_136.tsv", f"{MGI}/results/enrichment_hypergeom.tsv", f"{MGI}/results/composition_50.tsv", f"{LB1}/analysis_g9_memberships.py", f"{V4}/sd4_b.py"]
    src_go = [f"{LB1}/g13_GO_BP_by_universe.tsv", f"{LB1}/g13_GO_BP_matched_null.tsv", f"{LB1}/analysis_g13_go.py", GMT, f"{V4}/sd4_b.py"]
    src_st = [f"{LB2}/S136_edges.tsv", f"{LB2}/PB50_edges.tsv", f"{LB2}/S136_components.tsv", f"{LB2}/PB50_components.tsv", f"{LB2}/null_summary.tsv", f"{LB2}/REPORT.md"]
    sheets = [
        dict(name="Overlaps", df=ov, columns=ov_cols, numfmt=nf_ov, widths={"Gene set": 32, "Resource": 28, "Overlap genes": 60},
             description="Overlap of the 136 cell-wise genes, the 50 pseudo-bulk genes and their subsets with five disease and synapse resources, by a hypergeometric test and by expression-matched random sets.",
             unit="Gene (each gene set is a list of genes; the gene lists come from the nucleus-level test (136) and the animal-level test (50))",
             tests=["Hypergeometric upper tail against the 7,687 genes with baseMean >= 5", "Expression-matched random gene sets (10,000 draws, 20 baseMean-rank bins, baseMean >= 1 and >= 5 backgrounds)"], sources=src_ov,
             notes=["The 136 genes were selected by the cell-wise test, which treats nuclei as independent; the overlap tests are gene-level and do not depend on that assumption.",
                    "Hypergeometric rows are absent for SynGO presynaptic only (not tested by that method); it appears in the matched null."]),
        dict(name="GO BP", df=go, columns=go_cols, numfmt={"Fold": "0.000", "p (hypergeometric, upper tail)": "0.00E+00", "BH q within the universe": "0.0000"}, widths={"Gene set": 32, "Universe": 30, "GO term": 60, "Hit genes": 60},
             description="Gene Ontology biological process over-representation for the 136, 113, 23 and 50 gene sets against three backgrounds (all annotated genes; expressed genes with baseMean >= 1 and >= 5).",
             unit="Gene (each gene set is a list of genes)", tests=["Hypergeometric upper tail per term with BH over the terms of each gene set and background"], sources=src_go,
             notes=["Terms with fewer than 10 or more than 500 genes in the background were not tested."]),
        dict(name="GO matched null", df=gnu2, columns=gn_cols, numfmt={"Null mean": "0.000", "Fold": "0.000", "Empirical p": "0.0000"}, widths={"Gene set": 32, "GO term": 60, "Term selection": 44},
             description="Expression-matched random-set test for selected GO terms of each gene set.",
             unit="Gene (each gene set is a list of genes)", tests=["Expression-matched random gene sets (5,000 draws, 20 baseMean-rank bins, baseMean >= 1 background)"], sources=src_go,
             notes=["Terms are the seven selected from the results for the lower genes before doublet removal plus the ten smallest-p terms per gene set in the baseMean >= 5 background, so p values are not adjusted for that selection."]),
        dict(name="STRING edges", df=ed2, columns=ed_cols, numfmt={"Combined score": "0.000"}, widths={"Gene set": 32, "STRING ID A": 30, "STRING ID B": 30},
             description=f"STRING v12.0 edges (combined score >= 0.4) among the {NC['cw']} cell-wise genes ({len(ed['all136'])} edges) and among the {NC['pb']} pseudo-bulk genes ({len(ed['PB50'])} edges).",
             unit="Gene (each row is a gene pair)", tests=["No test; observed network"], sources=src_st[:2] + src_st[5:],
             notes=["STRING v12.0, mouse (species 10090); the local links file gave the same edge set and scores as the STRING API."]),
        dict(name="STRING components", df=cc2, columns=cc_cols, numfmt={}, widths={"Gene set": 32, "Gene symbols": 80},
             description="Connected components of the edge lists.", unit="Gene", tests=["No test; observed network"], sources=src_st[2:4] + src_st[5:], notes=[]),
        dict(name="STRING null", df=nl[[c for c, _ in nl_cols]], columns=nl_cols, numfmt=nf_nl, widths={"Gene set": 32, "Matching setting": 30, "Metric": 34, "Seed": 30},
             description="Observed network statistics against expression-matched random gene sets (2,000 draws) in four matching settings.",
             unit="Gene (network statistics of a gene set)", tests=["Expression-matched random gene sets (2,000 draws)"], sources=src_st[4:],
             notes=["The main setting matches on pseudo-bulk baseMean in 20 bins; the other three settings are sensitivity analyses."]),
    ]
    sheets += sd4_f.sheets_gandal(ck)
    title = "Overlaps of the 136 cell-wise genes and the 50 pseudo-bulk genes with disease resources, Gene Ontology terms and the STRING network, with expression-matched null models"
    unit = {"Gene": "Each test takes a list of genes as its unit. The 136-gene list comes from the cell-wise (nucleus-level) test, which treats nuclei as independent; the 50-gene list comes from the animal-level (pseudo-bulk DESeq2, 4 vs 4 animals) test."}
    tests = [("Hypergeometric (primary)", "One-sided upper tail against the tested universe of expressed genes"), ("Expression-matched null (sensitivity)", "To account for expression level, random gene sets with the same number of genes per baseMean-rank bin as the query"),
             ("STRING", "STRING v12.0 mouse, combined score >= 0.4"), ("Binomial, Fisher exact", "Cross-disorder concordance sheet: sign concordance with Gandal et al. 2018 cortical estimates, BH over six tests per gene set")]
    unit["Cross-disorder concordance"] = sheets[-2]["unit"]; unit["Concordance by gene"] = sheets[-1]["unit"]
    finish(16, title, sheets, unit, tests, "BH, Benjamini-Hochberg; GO BP, Gene Ontology biological process; SFARI, SFARI Gene; SynGO, synaptic gene ontology; GenCC, Gene Curation Coalition; G2P, Gene2Phenotype; STRING, Search Tool for the Retrieval of Interacting Genes/Proteins.",
           ["Resources are matched to mouse genes through strict 1:1 MGI orthology on the HGNC ID; genes without a strict ortholog stay in the universe as non-members.",
            "The 50 pseudo-bulk genes are the genes with DESeq2 padj < 0.05 in the mdx23 vs mdx52 contrast; the 31 and 19 are those lower and higher in mdx52.",
            "The overlap and GO computations for the 136, 113 and 23 gene sets reproduce the written tables of the cell-wise analysis exactly; the 50 pseudo-bulk gene sets use the same code."],
           ck, ["Overlaps: hypergeometric and expression-matched tests for 6 gene sets by 6 resources.", "GO BP: all tested terms for four gene sets in three backgrounds, plus a matched null for selected terms.",
                "STRING: edges, components and expression-matched null of the network statistics.",
                f"Cross-disorder concordance (added): sign concordance of the {NC['cw']} and the {NC['pb']} genes with the ASD, schizophrenia and bipolar disorder cortical estimates (24 rows), and the gene-level rows behind it ({NC['cw'] + NC['pb']} rows)."],
           extra={"reproduction_note": "The PB50 computations use the LB1 g9/g13 code; all 136/Down-113/Up-23 rows of g9_hypergeom.tsv, g9_matched_null.tsv, g13_GO_BP_by_universe.tsv and g13_GO_BP_matched_null.tsv are reproduced and asserted."})
