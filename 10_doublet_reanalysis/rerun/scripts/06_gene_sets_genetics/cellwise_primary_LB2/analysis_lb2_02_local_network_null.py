"""LB2 / G10 step 2: local STRING v12.0 (mouse, 10090) edge counting and expression-matched null.
Inputs: data/string/10090.protein.{links,info,aliases}.v12.0.txt.gz (stringdb-downloads.org, v12.0),
        F3_v5_DP140_effect_136.csv (136 = DP140_loss_Down 113 + DP140_loss_Up 23, no added genes),
        01_DESeq2_PB_mdx23_vs_mdx52.csv (PB50 = padj < 0.05; universe = baseMean >= 1 with a STRING mapping),
        PN_L6_Htr2c_mdx23_vs_mdx52 FindMarkers table (pct.1, pct.2) for the detection-matched sensitivity,
        api_reference.json (step 1) for the API concordance check.
Edge = combined_score >= 400 (same as API required_score 400). Symbol -> protein: STRING preferred_name (exact),
else a unique exact alias. Null: 2,000 draws per setting, sampling without replacement within bins so that the
bin composition equals the query's; statistics: edges, genes with >= 1 edge, largest connected component (nodes).
Empirical p = (1 + #null >= obs) / (1 + 2000), one-sided. Seeds fixed below."""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os, json, gzip, numpy as np, pandas as pd, networkx as nx
from scipy import sparse
from scipy.sparse.csgraph import connected_components
import drsets as DS   # retargeted (wave 2)
ROOT = os.environ["DMD_ROOT"]; HERE = DR.out("2026-09-29_cellwise_primary/results/LB2")
SD = DR.orig("2026-09-29_cellwise_primary/data/string")   # public STRING v12.0 files
NDRAW = 2000; SCORE = 400; BASE_SEED = 20260929

# ---------- inputs ----------
f3 = pd.read_csv(DR.mirror("2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"))
f3 = f3[f3.dp140_effect.isin(["DP140_loss_Down", "DP140_loss_Up"])]
S136 = sorted(f3.gene); _n = DS.signature()[1]; assert len(S136) == _n["called"] and (f3.dp140_effect == "DP140_loss_Down").sum() == _n["down"]
pb = pd.read_csv(DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")).drop_duplicates("gene")
PB50 = sorted(pb.loc[DS.pb_mask(pb), "gene"]); assert set(PB50) == DS.pb_sets(pb)[0]
# 2026-09-29: detection rates from the all-gene cell-wise table of SV1 (min.pct 0, logfc.threshold 0; 21,823 genes).
# The first run used a pre-filtered FindMarkers table (2,725 genes); its outputs are kept in _prefiltered_detection/.
pct = pd.read_csv(DR.mirror("2026-09-29_cellwise_primary/results/server/cw_full_mdx23_vs_mdx52.csv")).drop_duplicates("gene")
pct["det"] = (pct["pct.1"] + pct["pct.2"]) / 2
api = json.load(open(f"{HERE}/api_reference.json"))

info = pd.read_csv(f"{SD}/10090.protein.info.v12.0.txt.gz", sep="\t", usecols=[0, 1]); info.columns = ["pid", "name"]
pid2name = dict(zip(info.pid, info.name))
name2pid = info.groupby("name").pid.apply(list).to_dict()
al = pd.read_csv(f"{SD}/10090.protein.aliases.v12.0.txt.gz", sep="\t", usecols=[0, 1]); al.columns = ["pid", "alias"]
al = al.drop_duplicates(); alias2pid = al.groupby("alias").pid.apply(lambda s: sorted(set(s))).to_dict()
def local_map(g):
    if g in name2pid and len(name2pid[g]) == 1: return name2pid[g][0], "preferred_name"
    a = alias2pid.get(g, [])
    if len(a) == 1: return a[0], "alias_unique"
    return None, ("alias_ambiguous" if len(a) > 1 else "unmapped")

# ---------- universe ----------
U = pb[pb.baseMean >= 1].copy()
mp = [local_map(g) for g in U.gene]; U["pid"] = [m[0] for m in mp]; U["how"] = [m[1] for m in mp]
api_u = pd.read_csv(f"{HERE}/api_universe_mapping.tsv", sep="\t").fillna("")
U = U.merge(api_u, on="gene", how="left")
map_audit = {"universe_baseMean_ge1": int(len(U)), "local_mapped": int(U.pid.notna().sum()),
             "api_mapped": int((U.api_stringId != "").sum()),
             "both_mapped_same": int(((U.pid == U.api_stringId) & U.pid.notna()).sum()),
             "both_mapped_different": int((U.pid.notna() & (U.api_stringId != "") & (U.pid != U.api_stringId)).sum()),
             "local_only": int((U.pid.notna() & (U.api_stringId == "")).sum()),
             "api_only": int((U.pid.isna() & (U.api_stringId != "")).sum()),
             "how_counts": U.how.value_counts().to_dict()}
U[["gene", "baseMean", "pid", "how", "api_stringId"]].to_csv(f"{HERE}/universe_mapping_local_vs_api.tsv", sep="\t", index=False)
Um = U[U.pid.notna()].copy()
# one gene per protein: keep query genes first, then the highest baseMean
qset = set(S136) | set(PB50)
Um["_q"] = Um.gene.isin(qset); Um = Um.sort_values(["_q", "baseMean"], ascending=False)
dup_dropped = Um[Um.pid.duplicated()].gene.tolist(); Um = Um[~Um.pid.duplicated()].reset_index(drop=True)
map_audit["duplicate_protein_genes_dropped"] = dup_dropped; map_audit["universe_final"] = int(len(Um))
gi = {g: i for i, g in enumerate(Um.gene)}; pi = {p: i for i, p in enumerate(Um.pid)}

# ---------- adjacency over universe proteins ----------
lk = pd.read_csv(f"{SD}/10090.protein.links.v12.0.txt.gz", sep=" ")
lk = lk[lk.combined_score >= SCORE]
lk = lk[lk.protein1.isin(pi) & lk.protein2.isin(pi)]
r = lk.protein1.map(pi).to_numpy(); c = lk.protein2.map(pi).to_numpy()
A = sparse.csr_matrix((np.ones(len(r), dtype=np.int8), (r, c)), shape=(len(Um), len(Um)))
assert (A != A.T).nnz == 0
Sc = sparse.csr_matrix((lk.combined_score.to_numpy(), (r, c)), shape=(len(Um), len(Um)))

def stats(idx):
    sub = A[idx][:, idx]; deg = np.asarray(sub.sum(axis=1)).ravel()
    ncc, lab = connected_components(sub, directed=False)
    return int(sub.nnz // 2), int((deg > 0).sum()), int(np.bincount(lab).max())

summ, nullrows, apicheck = [], [], []
for _k, (label, genes) in enumerate([(DS.label("S136"), S136), (DS.label("PB50"), PB50)]):
    # --- mapping + API concordance ---
    lm = {g: local_map(g)[0] for g in genes}
    am = {g: v[0] for g, v in api[label]["mapping"].items()}
    notinU = [g for g in genes if g not in gi]
    idx = np.array([gi[g] for g in genes if g in gi])
    e, n, l = stats(idx)
    sub = Sc[idx][:, idx].tocoo(); names = Um.gene.to_numpy()[idx]; pids = Um.pid.to_numpy()[idx]
    E = pd.DataFrame({"gene_A": names[sub.row], "gene_B": names[sub.col], "stringId_A": pids[sub.row], "stringId_B": pids[sub.col],
                      "combined_score": sub.data / 1000})
    E = E[E.gene_A < E.gene_B].sort_values("combined_score", ascending=False)
    E.to_csv(f"{HERE}/{('S136', 'PB50')[_k]}_edges.tsv", sep="\t", index=False)   # retargeted: file names kept for the builders
    local_pairs = {tuple(sorted((a, b))): s for a, b, s in zip(E.stringId_A, E.stringId_B, E.combined_score)}
    api_pairs = {tuple(sorted((a, b))): s for a, b, s in api[label]["edges"]}
    score_diff = [k for k in local_pairs.keys() & api_pairs.keys() if abs(local_pairs[k] - api_pairs[k]) > 0.0015]
    apicheck.append(dict(set=label, n_query=len(genes), local_mapped=sum(v is not None for v in lm.values()),
                         api_mapped=len(am), mapping_mismatch=";".join(f"{g}:{lm[g]}|{am.get(g)}" for g in genes if lm[g] != am.get(g)),
                         query_not_in_universe=";".join(notinU), local_edges=len(local_pairs), api_network_edges=api[label]["n_edges_network"],
                         api_ppi_enrichment_edges=api[label]["ppi_enrichment"]["number_of_edges"],
                         api_expected_edges=api[label]["ppi_enrichment"]["expected_number_of_edges"],
                         api_ppi_p=api[label]["ppi_enrichment"]["p_value"], edges_local_only=len(local_pairs.keys() - api_pairs.keys()),
                         edges_api_only=len(api_pairs.keys() - local_pairs.keys()), edges_score_diff=len(score_diff),
                         identical=(local_pairs.keys() == api_pairs.keys()) and not score_diff))
    G = nx.Graph(); G.add_nodes_from(names); G.add_edges_from(zip(E.gene_A, E.gene_B))
    comps = sorted(nx.connected_components(G), key=lambda s: (-len(s), sorted(s)[0]))
    pd.DataFrame([dict(component=k + 1, size=len(cc), n_edges=G.subgraph(cc).number_of_edges(), genes=";".join(sorted(cc)))
                  for k, cc in enumerate(comps)]).to_csv(f"{HERE}/{('S136', 'PB50')[_k]}_components.tsv", sep="\t", index=False)
    obs = {"edges": e, "genes_with_edge": n, "largest_cc": l}
    # --- settings ---
    settings = []
    for nb in (20, 10, 40):
        b = pd.qcut(Um.baseMean.rank(method="first"), nb, labels=False).to_numpy()
        settings.append((f"baseMean_{nb}bins", "main" if nb == 20 else "sensitivity", b, np.arange(len(Um)), idx))
    P = Um.merge(pct[["gene", "det"]], on="gene", how="inner")
    pidx = P.gene.map(gi).to_numpy(); bP = pd.qcut(P.det.rank(method="first"), 20, labels=False).to_numpy()
    q_in = [g for g in genes if g in set(P.gene)]
    settings.append(("cellwise_detection_20bins", "sensitivity", bP, pidx, np.array([gi[g] for g in q_in])))
    for k, (sname, role, bins, pool_idx, qidx) in enumerate(settings):
        # bins are indexed over pool_idx order
        bin_of = dict(zip(pool_idx, bins))
        qbins = pd.Series([bin_of[i] for i in qidx]).value_counts().sort_index()
        pools = {d: pool_idx[bins == d] for d in qbins.index}
        o = stats(qidx); oo = dict(zip(["edges", "genes_with_edge", "largest_cc"], o))
        rng = np.random.default_rng([BASE_SEED, _k, k])
        null = np.array([stats(np.concatenate([rng.choice(pools[d], size=m, replace=False) for d, m in qbins.items()])) for _ in range(NDRAW)])
        for dr, (ne, nn, nl) in enumerate(null):
            nullrows.append(dict(set=label, setting=sname, draw=dr + 1, edges=ne, genes_with_edge=nn, largest_cc=nl))
        for j, met in enumerate(["edges", "genes_with_edge", "largest_cc"]):
            x = null[:, j]
            summ.append(dict(set=label, setting=sname, role=role, n_query_matched=len(qidx), n_universe=len(pool_idx), n_bins=len(set(bins)),
                             n_draws=NDRAW, metric=met, observed=oo[met], null_mean=round(x.mean(), 3), null_sd=round(x.std(ddof=1), 3),
                             null_median=float(np.median(x)), null_q025=float(np.quantile(x, .025)), null_q975=float(np.quantile(x, .975)),
                             ratio_obs_over_mean=round(oo[met] / x.mean(), 3), n_null_ge_obs=int((x >= oo[met]).sum()),
                             p_empirical=(1 + int((x >= oo[met]).sum())) / (1 + NDRAW),
                             seed=f"default_rng([{BASE_SEED},{_k},{k}])"))
        print(label, sname, oo, {m: round(null[:, j].mean(), 1) for j, m in enumerate(["e", "n", "l"])}, flush=True)

pd.DataFrame(summ).to_csv(f"{HERE}/null_summary.tsv", sep="\t", index=False)
pd.DataFrame(nullrows).to_csv(f"{HERE}/null_distributions.tsv.gz", sep="\t", index=False)
pd.DataFrame(apicheck).to_csv(f"{HERE}/api_concordance.tsv", sep="\t", index=False)
json.dump(map_audit, open(f"{HERE}/mapping_audit.json", "w"), indent=1)
print(pd.DataFrame(apicheck).T); print(json.dumps({k: v for k, v in map_audit.items() if k != "duplicate_protein_genes_dropped"}, indent=1), len(dup_dropped))
