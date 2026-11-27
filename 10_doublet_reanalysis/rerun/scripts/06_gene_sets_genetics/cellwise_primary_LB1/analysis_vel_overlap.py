#!/usr/bin/env python3
"""VEL (LB1, 2026-09-29): overlap of the cell-wise 136 genes with the Velmeshev 2019 idiopathic-ASD DEGs of the
HTR2C+ L5/6 subcluster (63 genes), MGI strict 1:1 (strict_keepU), expressed universe.

Port of the Velmeshev rows of Analysis/2026-09-24_mgi_strict_orthology/analysis_03_composition_overlaps.py
(which ports _S7_velmeshev_null.py panel A): mouse-gene space, universe N = PB baseMean>=5 genes (7,687; genes
without a strict ortholog stay as non-members), K = universe genes whose strict HGNC ortholog is a Velmeshev
DEG (the Velmeshev symbols joined to HGNC IDs through the HGNC complete set: approved, unique previous, unique
alias), n = query genes in the universe; hypergeometric upper tail. The symbol key
(audit/results/reference_memberships.tsv, Velmeshev rows, on strict_human_symbol) is computed as a check.
Queries: 136, Down-113, Up-23, and PB 50 (reproduction: 0 overlap, expected 0.33, p = 1).
Outputs: vel_overlap.tsv, vel_overlap_genes.tsv, vel_reproduction_checks.tsv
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
from _lb1_common import MGI_RES, DS, HERE, ROOT, MGI, REFMEM, cellwise136, pb_direct, pb50, ortho, hgnc_sets

VELF = DR.orig("2026-04-27_results_inventory/public_gene_lists/Velmeshev_2019_ASD/velmeshev_2019_HTR2C_subcluster_significant.csv")
cw = cellwise136(); p50 = pb50()
pb = pb_direct().set_index("gene")
M = ortho()
VEL_H = hgnc_sets()["Velmeshev"]
rm = pd.read_csv(REFMEM, sep="\t"); VEL_S = set(rm.loc[rm.reference == "Velmeshev", "human_symbol"].str.upper())
vel = pd.read_csv(VELF, index_col=0)
U = set(pb.index[pb.baseMean >= 5])
hk = lambda g: M.at[g, "strict_human_hgnc"] if g in M.index else ""
hs = lambda g: M.at[g, "strict_human_symbol"] if g in M.index else ""
RG_H = {g for g in U if hk(g) and hk(g) in VEL_H}
RG_S = {g for g in U if hs(g) and hs(g).upper() in VEL_S}
Q = {DS.label("all136"): set(cw.gene), DS.label("Down113"): set(cw.gene[cw.direction == "Down"]), DS.label("Up23"): set(cw.gene[cw.direction == "Up"]),
     DS.label("PB50"): set(p50.gene)}
rows, genes = [], []
for qn, q in Q.items():
    for key, RG in [("HGNC_ID", RG_H), ("symbol", RG_S)]:
        qq = q & U; hits = sorted(qq & RG); N = len(U); exp = len(qq) * len(RG) / N; k = len(hits)
        rows.append(dict(query=qn, membership_key=key, N=N, K=len(RG), n=len(qq), hits=k, expected=exp,
                         fold=k / exp if exp else np.nan, p=hypergeom.sf(k - 1, N, len(RG), len(qq)) if k else 1.0,
                         hit_genes=";".join(hits), test="hypergeometric upper tail"))
        if key == "HGNC_ID":
            for g in hits:
                h = hs(g)
                vr = vel.loc[[i for i in vel.index if i.upper() == h.upper()]]
                d = cw.set_index("gene").direction.get(g, p50.set_index("gene").direction.get(g, ""))
                genes.append(dict(query=qn, gene=g, human_strict=h, mouse_direction_dp140_loss=d,
                                  mouse_cellwise_avg_log2FC_mdx23_vs_mdx52=cw.set_index("gene").avg_log2FC.get(g, np.nan),
                                  PB_padj=pb.padj.get(g, np.nan),
                                  velmeshev_symbol=";".join(vr.index), velmeshev_avg_log2FC=";".join(f"{x:.3f}" for x in vr.avg_log2FC),
                                  velmeshev_p_val_adj=";".join(f"{x:.3g}" for x in vr.p_val_adj)))
R = pd.DataFrame(rows); R.to_csv(f"{HERE}/vel_overlap.tsv", sep="\t", index=False)
G = pd.DataFrame(genes); G.to_csv(f"{HERE}/vel_overlap_genes.tsv", sep="\t", index=False)

E = pd.read_csv(f"{MGI_RES}/enrichment_hypergeom.tsv", sep="\t")   # M07i, same mirror
E = E[(E["mode"] == "strict_keepU") & (E.reference == "Velmeshev")].set_index("query")
qmap = {DS.label("all136"): DS.label("cellwise136"), DS.label("Down113"): "cellwise_Down", DS.label("Up23"): "cellwise_Up", DS.label("PB50"): DS.label("PB50")}
chk = []
for qn in Q:
    a = R[(R["query"] == qn) & (R.membership_key == "HGNC_ID")].iloc[0]; b = E.loc[qmap[qn]]
    bh = "" if pd.isna(b.hit_genes) else b.hit_genes
    chk.append(dict(check=f"{qn} vs enrichment_hypergeom.tsv strict_keepU Velmeshev",
                    value=f"mine {a.hits}, K {a.K}, exp {a.expected:.4f}, p {a.p:.4g}, {a.hit_genes} / saved {b.hits}, K {b.K}, exp {b.expected:.4f}, p {b.p:.4g}, {bh}",
                    identical=bool(a.hits == b.hits and a.K == b.K and np.isclose(a.p, b.p, rtol=1e-10) and a.hit_genes == bh)))
    s = R[(R["query"] == qn) & (R.membership_key == "symbol")].iloc[0]
    chk.append(dict(check=f"{qn} symbol key vs HGNC key", value=f"symbol {s.hits} (K {s.K}) / HGNC {a.hits} (K {a.K})",
                    identical=bool(s.hits == a.hits and s.K == a.K)))
chk.append(dict(check="Velmeshev DEGs: listed / with HGNC ID / in universe via strict ortholog",
                value=f"{len(vel)} / {len(VEL_H)} / {len(RG_H)}", identical=None))
CK = pd.DataFrame(chk); CK.to_csv(f"{HERE}/vel_reproduction_checks.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 200)
print(CK.to_string(index=False)); print(R.to_string(index=False)); print(G.to_string(index=False))
