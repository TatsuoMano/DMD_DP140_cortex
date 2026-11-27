#!/usr/bin/env python3
"""Curated human gene sets in two keys, and the mouse gene sets they are tested against.

Symbol key (uppercase mode). The sets are taken by executing the definition block of
2026-09-01_enrichment_rebuild/analysis_rebuild_enrichment_family.py, exactly as every script that
produced a manuscript number did, so the reproduction starts from byte-identical sets.

HGNC-ID key (MGI modes). The ortholog that MGI gives is an HGNC gene, so the human side is joined on
the HGNC ID rather than on a symbol. Symbols move: HGNC renamed several genes between the release
of the gene lists and the 2026-09-01 MGI report (NCL is NUCLEOLIN in that report). IDs come from the
list itself where it carries one (SynGO hgnc_id, GENCC gene_curie, G2P hgnc id); SFARI is joined on
its Ensembl ID and the Velmeshev list, which carries only symbols from a 2019 annotation, on
symbol, both through the HGNC complete set (downloaded 2026-09-24, data/hgnc_complete_set.txt):
approved symbol first, then a unique previous symbol, then a unique alias.

Run as a script it writes results/reference_sets_summary.tsv (set sizes in both keys and the entries
that do not reach an HGNC ID).
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os, collections
import pandas as pd

ROOT = (os.environ["DMD_ROOT"])
HERE = os.path.dirname(os.path.abspath(__file__))
RI = f"{ROOT}/Analysis/2026-04-27_results_inventory"
PGL = f"{RI}/public_gene_lists"
REBUILD = DR.script("06_gene_sets_genetics/enrichment_rebuild/analysis_rebuild_enrichment_family.py")
HGNC = DR.orig("2026-09-24_mgi_strict_orthology/data/hgnc_complete_set.txt")
GENCC_PATTERN = "neurodevelopmental|intellectual|autism|developmental delay|epilep"
_cache = {}


def symbol_namespace():
    """Execute the definition block of the rebuild script; return its namespace."""
    if "sym" not in _cache:
        ns = {}
        exec(open(REBUILD).read().split("# The BH family is the one A5 declared")[0], ns)
        _cache["sym"] = ns
    return _cache["sym"]


def symbol_sets():
    ns = symbol_namespace()
    return dict(SFARI=ns["SFARI"], SynGO=ns["SYNGO_ALL"], SynGO_post_only=ns["POST_ONLY"],
                SynGO_pre_only=ns["PRE_ONLY"], SynGO_org=ns["SYNGO_ORG"], GENCC=ns["GENCC"],
                G2P_all=ns["G2P_ALL"], G2P_DD=ns["G2P_DD"], Velmeshev=ns["VEL"])


def _hgnc_lookup():
    h = pd.read_csv(HGNC, sep="\t", dtype=str, keep_default_na=False)
    approved = dict(zip(h.symbol.str.upper(), h.hgnc_id))
    prev, alias = collections.defaultdict(set), collections.defaultdict(set)
    for hid, p, a in zip(h.hgnc_id, h.prev_symbol, h.alias_symbol):
        for x in p.split("|"):
            if x:
                prev[x.upper()].add(hid)
        for x in a.split("|"):
            if x:
                alias[x.upper()].add(hid)
    ens = {e: hid for e, hid in zip(h.ensembl_gene_id, h.hgnc_id) if e}
    return approved, prev, alias, ens


def _sym2hgnc(sym, lk):
    approved, prev, alias, _ = lk
    s = str(sym).strip().upper()
    if s in approved:
        return approved[s], "approved"
    if len(prev.get(s, ())) == 1:
        return next(iter(prev[s])), "previous"
    if len(alias.get(s, ())) == 1:
        return next(iter(alias[s])), "alias"
    return None, "unmapped"


def split_semicolons(values):
    out = set()
    for v in values:
        out.update(p.strip() for p in str(v).split(";") if p.strip())
    return out


def hgnc_sets(report=None):
    """Return {name: set of HGNC IDs}. `report` (list) collects per-set mapping diagnostics."""
    if "hgnc" in _cache and report is None:
        return _cache["hgnc"]
    lk = _hgnc_lookup()
    sets, rep = {}, []

    # SFARI Score 1+2: Ensembl ID, falling back to symbol
    sf = pd.read_csv(f"{PGL}/SFARI/sfari_gene_20260428.csv")
    sf = sf[sf["gene-score"].isin([1, 2])]
    ids, how = set(), collections.Counter()
    for sym, e in zip(sf["gene-symbol"], sf["ensembl-id"]):
        if isinstance(e, str) and e in lk[3]:
            ids.add(lk[3][e]); how["ensembl"] += 1
        else:
            hid, m = _sym2hgnc(sym, lk); how[m] += 1
            if hid:
                ids.add(hid)
    sets["SFARI"] = ids; rep.append(("SFARI", sf["gene-symbol"].str.upper().nunique(), len(ids), dict(how)))

    # SynGO: IDs in the release tables; gene-group rows are split on semicolons
    sg = f"{PGL}/SynGO_extracted"
    genes = pd.read_excel(f"{sg}/genes.xlsx")
    sets["SynGO"] = set(genes.hgnc_id.dropna())
    ann = pd.read_excel(f"{sg}/annotations.xlsx")
    ont = pd.read_excel(f"{sg}/ontologies.xlsx")
    kids = collections.defaultdict(list)
    for p, c in zip(ont.parent_id, ont.id):
        kids[p].append(c)

    def desc(t, seen=None):
        seen = set() if seen is None else seen
        if t in seen:
            return seen
        seen.add(t)
        for c in kids.get(t, []):
            desc(c, seen)
        return seen

    term = lambda go: split_semicolons(ann.loc[ann.go_id.isin(desc(go)), "hgnc_id"].dropna())
    post, pre = term("GO:0098794"), term("GO:0098793")
    sets["SynGO_post_only"], sets["SynGO_pre_only"] = post - pre, pre - post
    sets["SynGO_org"] = term("GO:0050808")
    rep.append(("SynGO", genes.hgnc_symbol.nunique(), len(sets["SynGO"]), {"release_hgnc_id": len(sets["SynGO"])}))

    # GENCC NDD: gene_curie is the HGNC ID
    gc = pd.read_csv(f"{PGL}/GENCC/gencc_submissions_20260428.csv", low_memory=False)
    gc = gc[gc.disease_title.str.contains(GENCC_PATTERN, case=False, na=False)]
    sets["GENCC"] = set(gc.gene_curie.dropna())
    rep.append(("GENCC", gc.gene_symbol.str.upper().nunique(), len(sets["GENCC"]), {"gene_curie": len(sets["GENCC"])}))

    # G2P: numeric hgnc id
    g2p = pd.read_csv(f"{PGL}/DDG2P/G2P_all_2026-04-28.csv", low_memory=False)
    to_id = lambda s: {f"HGNC:{int(x)}" for x in s.dropna()}
    sets["G2P_all"] = to_id(g2p["hgnc id"])
    sets["G2P_DD"] = to_id(g2p.loc[g2p["panel"].astype(str).str.contains("DD", na=False), "hgnc id"])
    rep.append(("G2P_all", g2p["gene symbol"].str.upper().nunique(), len(sets["G2P_all"]), {"hgnc_id": len(sets["G2P_all"])}))

    # Velmeshev HTR2C+ ASD DEGs: symbols only
    vel = pd.read_csv(f"{PGL}/Velmeshev_2019_ASD/velmeshev_2019_HTR2C_subcluster_significant.csv", index_col=0)
    ids, how, miss = set(), collections.Counter(), []
    for sym in vel.index:
        hid, m = _sym2hgnc(sym, lk); how[m] += 1
        if hid:
            ids.add(hid)
        else:
            miss.append(sym)
    sets["Velmeshev"] = ids; rep.append(("Velmeshev", vel.index.str.upper().nunique(), len(ids), dict(how, unmapped_symbols=miss)))
    if report is not None:
        report.extend(rep)
    _cache["hgnc"] = sets
    return sets


def mouse_query_sets():
    """Mouse gene symbols (dataset symbols, not uppercased) of the query sets."""
    f3 = pd.read_csv(DR.mirror("2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"))
    f3 = f3[f3.dp140_effect != "NS"]
    pb = pd.read_csv(DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"))
    if DR.VARIANT in DR.REPLAY_VARIANTS:
        # retargeted (audit stage-2 core review F03): the 2026-09 names (with counts) and PB rule (padj < 0.05 alone), kept
        # for the replay mirrors only, where they reproduce the old sets
        pb = pb[pd.to_numeric(pb.padj, errors="coerce") < 0.05]
        return dict(cellwise136=set(f3.gene), cellwise_Down=set(f3.gene[f3.dp140_effect == "DP140_loss_Down"]),
                    cellwise_Up=set(f3.gene[f3.dp140_effect == "DP140_loss_Up"]),
                    PB50=set(pb.gene), PB50_Down=set(pb.gene[pb.log2FoldChange > 0]),
                    PB50_Up=set(pb.gene[pb.log2FoldChange < 0]))
    # new-data mirrors: the L06 gene sets of the same mirror (names without counts, RERUN_PLAN 3-2) are the query sets;
    # the signature and the DESeq2 table under the fixed L06 rule (padj < 0.05 and |log2FC| > 0.25) must give the same sets.
    # Not used by the current core (M07b-g, G3a); its caller analysis_03 is not retargeted yet.
    pb = pb[(pd.to_numeric(pb.padj, errors="coerce") < 0.05) & (pd.to_numeric(pb.log2FoldChange, errors="coerce").abs() > 0.25)]
    built = dict(CW_Down=set(f3.gene[f3.dp140_effect == "DP140_loss_Down"]), CW_Up=set(f3.gene[f3.dp140_effect == "DP140_loss_Up"]),
                 PB_Down=set(pb.gene[pb.log2FoldChange > 0]), PB_Up=set(pb.gene[pb.log2FoldChange < 0]))
    l06 = {k: set(open(DR.mirror(f"2026-09-03_full_reaudit/K_pb_modules/genesets/{k}.txt")).read().split()) for k in built}
    for k in built:
        assert built[k] == l06[k], f"query set {k}: the L06 file of the {DR.VARIANT} mirror and the fixed rule differ"
    return dict(CW=l06["CW_Down"] | l06["CW_Up"], CW_Down=l06["CW_Down"], CW_Up=l06["CW_Up"],
                PB=l06["PB_Down"] | l06["PB_Up"], PB_Down=l06["PB_Down"], PB_Up=l06["PB_Up"])


# ---------------------------------------------------------------------------------------------
# Mapping modes shared by the analysis scripts
#   uppercase     key = uppercased mouse symbol, symbol-key gene sets, universe = all expressed genes
#   strict        key = HGNC ID of the MGI strict 1:1 ortholog; genes without one leave the universe
#   class         key = HGNC ID of the MGI class 1:1 ortholog (paralogue-inclusive); same rule
#   *_keepU       as strict / class, but genes without an ortholog stay in the universe as
#                 non-members (the treatment that uppercase conversion implicitly applies)
# ---------------------------------------------------------------------------------------------
MODES = ["uppercase", "strict", "class"]
SENS_MODES = ["strict_keepU", "class_keepU"]


def gene_key(mode):
    """Return ({mouse symbol: key or ''}, keep_unmapped_in_universe)."""
    from analysis_00_orthology_map import load_map
    m = load_map()
    if mode == "uppercase":
        return dict(zip(m.gene, m.uppercase)), True
    col = "strict_human_hgnc" if mode.startswith("strict") else "class_human_hgnc"
    return dict(zip(m.gene, m[col])), mode.endswith("keepU")


def mode_refs(mode):
    return symbol_sets() if mode == "uppercase" else hgnc_sets()


if __name__ == "__main__":
    rep = []
    hs = hgnc_sets(report=rep)
    ss = symbol_sets()
    rows = []
    for name in ss:
        rows.append(dict(set=name, n_symbols_uppercase=len(ss[name]), n_hgnc_ids=len(hs[name])))
    df = pd.DataFrame(rows)
    df["mapping_detail"] = df.set.map({r[0]: str(r[3]) for r in rep}).fillna("")
    df.to_csv(f"{DR.out('2026-09-24_mgi_strict_orthology/results')}/reference_sets_summary.tsv", sep="\t", index=False)
    print(df.to_string(index=False))

