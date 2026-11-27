#!/usr/bin/env python3
"""Rebuild every enrichment reference set from its source file, under one declared rule each.

An independent audit found the manuscript, A5_enrichment_BH_family.csv, and the Figure 4 artwork
carrying three different SynGO sizes and three different GENCC sizes. Tracing each to source:

SynGO. Two tables ship with the SynGO release. genes.xlsx holds 1,789 gene records.
annotations.xlsx holds 1,796 distinct hgnc_symbol strings, but 20 of those strings are
semicolon-joined gene groups ("TENM1;TENM2;TENM3;TENM4"). Splitting them yields exactly the 1,789
of genes.xlsx and nothing outside it. So 1,789 is the gene count and 1,796 is a counting artifact.
Every SynGO set here splits on semicolons, which also shifts the compartment sub-ontologies.

GENCC. The filter the scripts declare, disease_title matching
neurodevelopmental|intellectual|autism|developmental delay|epilep, applied to the submissions file
in this repository, gives 1,282 genes. The 1,289 and 1,305 in circulation are not reproducible
from any artifact here and are presumed to come from earlier downloads.

Universe is 20,000 protein-coding genes throughout, matching the existing scripts. The BH family is
the same 7 references x 6 query sets used by A5.
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os, re
import pandas as pd
from scipy.stats import hypergeom

ROOT = (os.environ["DMD_ROOT"])
RI = f"{ROOT}/Analysis/2026-04-27_results_inventory"
SG = f"{RI}/public_gene_lists/SynGO_extracted"
OUT = DR.mirror("2026-09-01_enrichment_rebuild/results", must_exist=False)
EXPRESSED = set(l.strip() for l in open(DR.mirror("2026-09-03_full_reaudit/B_expressed_universe/expressed_universe_baseMean5.txt")) if l.strip())
UNIVERSE = len(EXPRESSED)
GENCC_PATTERN = "neurodevelopmental|intellectual|autism|developmental delay|epilep"

up = lambda s: set(x.strip().upper() for x in s.dropna().astype(str) if x.strip())

def split_semicolons(symbols):
    """SynGO annotation rows may name a gene group; the members are the genes."""
    out = set()
    for s in symbols:
        out.update(p.strip().upper() for p in str(s).split(";") if p.strip())
    return out

# ---- SynGO, including the compartment sub-ontologies by ontology descent ----
ann = pd.read_excel(f"{SG}/annotations.xlsx")
ont = pd.read_excel(f"{SG}/ontologies.xlsx")
kids = {}
for _, r in ont.iterrows():
    kids.setdefault(r["parent_id"], []).append(r["id"])

def descendants(term, seen=None):
    seen = set() if seen is None else seen
    if term in seen:
        return seen
    seen.add(term)
    for c in kids.get(term, []):
        descendants(c, seen)
    return seen

def syngo_term(go_id):
    return split_semicolons(ann.loc[ann["go_id"].isin(descendants(go_id)), "hgnc_symbol"].dropna())

SYNGO_ALL = up(pd.read_excel(f"{SG}/genes.xlsx")["hgnc_symbol"])
POST, PRE = syngo_term("GO:0098794"), syngo_term("GO:0098793")
POST_ONLY, PRE_ONLY = POST - PRE, PRE - POST
SYNGO_ORG = syngo_term("GO:0050808")

# ---- the other references ----
sfari = pd.read_csv(f"{RI}/public_gene_lists/SFARI/sfari_gene_20260428.csv")
SFARI = up(sfari.loc[sfari["gene-score"].isin([1, 2]), "gene-symbol"])
gencc = pd.read_csv(f"{RI}/public_gene_lists/GENCC/gencc_submissions_20260428.csv", low_memory=False)
GENCC = up(gencc.loc[gencc["disease_title"].str.contains(GENCC_PATTERN, case=False, na=False),
                     "gene_symbol"])
g2p = pd.read_csv(f"{RI}/public_gene_lists/DDG2P/G2P_all_2026-04-28.csv", low_memory=False)
G2P_ALL = up(g2p["gene symbol"])
# the DD panel is named in the `panel` column, which may list several panels per record
G2P_DD = up(g2p.loc[g2p["panel"].astype(str).str.contains("DD", na=False), "gene symbol"])

# ---- query sets ----
f3 = pd.read_csv(DR.mirror("2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"))
f3 = f3[f3["dp140_effect"] != "NS"]
FULL = up(f3["gene"])
DOWN = up(f3.loc[f3["dp140_effect"] == "DP140_loss_Down", "gene"])
UP = up(f3.loc[f3["dp140_effect"] == "DP140_loss_Up", "gene"])

pb = pd.read_csv(DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv"))
if DR.VARIANT in DR.REPLAY_VARIANTS:   # retargeted (audit F03): the 2026-09 PB rule (padj < 0.05 alone), replay mirrors only
    pb = pb[pd.to_numeric(pb["padj"], errors="coerce") < 0.05]
else:   # new-data mirrors: the fixed L06 rule (padj < 0.05 and |log2FC| > 0.25), checked against the L06 sets below
    pb = pb[(pd.to_numeric(pb["padj"], errors="coerce") < 0.05) & (pd.to_numeric(pb["log2FoldChange"], errors="coerce").abs() > 0.25)]
PB = up(pb["gene"])
# The pseudo-bulk contrast is mdx23 versus mdx52, so a gene down-regulated on DP140 loss is higher
# in mdx23 and carries a positive log2FoldChange. Checked against the cell-wise labels: all 31
# genes with log2FC > 0 that appear in the 136-gene set are labelled DP140_loss_Down, and the
# negative ones are DP140_loss_Up. Taking the sign at face value reverses the two arms.
PB_DOWN = up(pb.loc[pb["log2FoldChange"] > 0, "gene"])
PB_UP = up(pb.loc[pb["log2FoldChange"] < 0, "gene"])
if DR.VARIANT not in DR.REPLAY_VARIANTS:   # retargeted (audit F03): the query sets must equal the L06 sets of the same mirror
    for _k, _s in (("CW_Down", DOWN), ("CW_Up", UP), ("PB_Down", PB_DOWN), ("PB_Up", PB_UP)):
        assert _s == up(pd.Series(open(DR.mirror(f"2026-09-03_full_reaudit/K_pb_modules/genesets/{_k}.txt")).read().split(), dtype=str)), \
            f"query set {_k} differs from the L06 set of the {DR.VARIANT} mirror"

# the gene symbol is the unnamed index column of this table
vel = pd.read_csv(f"{RI}/public_gene_lists/Velmeshev_2019_ASD/"
                  "velmeshev_2019_HTR2C_subcluster_significant.csv", index_col=0)
VEL = up(pd.Series(vel.index))

# The BH family is the one A5 declared and the manuscript reports: seven references by six query
# sets. Its membership is kept unchanged so that q values stay comparable with what is already in
# the paper; only the two mis-sized references are corrected. The postsynaptic/presynaptic
# decomposition is a separate focused re-enrichment and is reported below on raw p, not folded
# into this family, which is how the Results describes it.
import drsets as DS   # retargeted (wave 2, local rest): below the definition block that analysis_01 and M05 execute
DR.out("2026-09-01_enrichment_rebuild/results")   # the results folder in the mirror
REFS = [("SFARI_S1S2", SFARI), ("SynGO_all", SYNGO_ALL), ("SynGO_organization", SYNGO_ORG),
        ("Velmeshev_ASD_DEG", VEL), ("GENCC_NDD", GENCC), ("G2P_all", G2P_ALL), ("G2P_DD", G2P_DD)]
QUERIES = [("136_full", FULL), ("Down_113", DOWN), ("Up_23", UP),
           ("PBcore", PB), ("PBcore_Down", PB_DOWN), ("PBcore_Up", PB_UP)]

rows = []
REFS = [(n, s & EXPRESSED) for n, s in REFS]
QUERIES = [(n, s & EXPRESSED) for n, s in QUERIES]
for rname, ref in REFS:
    for qname, q in QUERIES:
        k = len(q & ref)
        exp = len(q) * len(ref) / UNIVERSE
        rows.append({"reference": rname, "ref_n": len(ref), "query": qname, "query_n": len(q),
                     "hits": k, "fold": round(k / exp, 3) if exp else 0.0,
                     "p": hypergeom.sf(k - 1, UNIVERSE, len(ref), len(q)) if k else 1.0})
df = pd.DataFrame(rows).sort_values("p").reset_index(drop=True)
m = len(df)
raw = df["p"] * m / (df.index + 1)
# BH enforces monotonicity from the largest p downward, so the running minimum is taken in reverse
df["BH_q"] = raw[::-1].cummin()[::-1].clip(upper=1.0)
df = df.sort_values(["reference", "query"]).reset_index(drop=True)
df.to_csv(f"{OUT}/A5_enrichment_BH_family_rebuilt.csv", index=False)
# SynGO postsynaptic-only / presynaptic-only polarity of the Down and Up subsets (Fig 4C), same universe
pol = []
for qname, q in [("Down_113", DOWN & EXPRESSED), ("Up_23", UP & EXPRESSED)]:
    for cname, cset in [("postsynaptic_only", POST_ONLY & EXPRESSED), ("presynaptic_only", PRE_ONLY & EXPRESSED)]:
        k = len(q & cset); exp = len(q) * len(cset) / UNIVERSE
        pol.append({"query": qname, "query_n": len(q), "compartment": cname, "ref_n": len(cset), "hits": k,
                    "fold": round(k / exp, 3) if exp else 0.0, "p": hypergeom.sf(k - 1, UNIVERSE, len(cset), len(q)) if k else 1.0})
pd.DataFrame(pol).to_csv(f"{OUT}/A5_synGO_polarity.csv", index=False)

print(f"reference sizes: SFARI {len(SFARI)}, SynGO {len(SYNGO_ALL)}, "
      f"SynGO-organization {len(SYNGO_ORG)}, GENCC {len(GENCC)}, G2P_all {len(G2P_ALL)}, "
      f"G2P_DD {len(G2P_DD)}")
print(f"SynGO compartments: postsynapse {len(POST)}, presynapse {len(PRE)}, "
      f"shared {len(POST & PRE)}, post-only {len(POST_ONLY)}, pre-only {len(PRE_ONLY)}")
print(f"query sizes: 136 {len(FULL)}, Down {len(DOWN)}, Up {len(UP)}, PB {len(PB)}\n")
for _, r in df[df["query"] == "136_full"].iterrows():
    print(f"  {r['reference']:<22}{r['hits']:>3}/{r['ref_n']:<6}{r['fold']:>6.2f}x  "
          f"p={r['p']:.2e}  q={r['BH_q']:.2e}")

print("\nFocused SynGO compartment re-enrichment (raw p, reported separately):")
comp = []
for cname, cref in (("postsynapse_only", POST_ONLY & EXPRESSED), ("presynapse_only", PRE_ONLY & EXPRESSED)):
    for qname, q in (("136_full", FULL & EXPRESSED), ("Down_113", DOWN & EXPRESSED)):
        k = len(q & cref); exp = len(q) * len(cref) / UNIVERSE
        comp.append({"compartment": cname, "ref_n": len(cref), "query": qname, "query_n": len(q),
                     "hits": k, "fold": round(k / exp, 3), 
                     "p": hypergeom.sf(k - 1, UNIVERSE, len(cref), len(q))})
        print(f"  {cname:<18}{qname:<10}{k:>3}/{len(cref):<5}{k/exp:>6.2f}x  p={comp[-1]['p']:.2e}")
pd.DataFrame(comp).to_csv(f"{OUT}/synGO_compartment_focused.csv", index=False)
if not DS.replay():   # retargeted (wave 2): query names without the old counts in new-data mirrors (audit F03)
    for _f in ("A5_enrichment_BH_family_rebuilt.csv", "A5_synGO_polarity.csv", "synGO_compartment_focused.csv"):
        DS.relabel_frame(pd.read_csv(f"{OUT}/{_f}"), cols=["query"]).to_csv(f"{OUT}/{_f}", index=False)
    print("[retarget] query names written without the old counts: 136_full -> CW_full, Down_113 -> CW_Down, Up_23 -> CW_Up")
