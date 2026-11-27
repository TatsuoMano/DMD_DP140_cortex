#!/usr/bin/env python3
"""scDRS and MAGMA with vs without the extended MHC region (chr6:25-34 Mb, NCBI37), for ASD, SCZ and BD (2026-10-06).

With MHC  : ASD ../2026-09-24_scdrs_magma_mgi/results/ (group_g500_c10000_mgi.tsv, asd_136set_mgi / asd_136dirs_mgi.gsa.out,
            asd_top500_mgi.gs); SCZ and BD results/ (group_g500_c10000_{T}.tsv, {T}_136set_mgi / {T}_136dirs_mgi.gsa.out,
            scz_bd_top500_mgi.gs)
Without   : results_noMHC/ (group_g500_c10000_{T}_noMHC.tsv, {T}_136set_mgi_noMHC / {T}_136dirs_mgi_noMHC.gsa.out,
            asd_scz_bd_top500_mgi_noMHC.gs), from scripts/run_scdrs_noMHC.sh
MHC membership of a top-500 mouse gene: its MGI strict human ortholog (orthology_map.tsv) lies on chr6 25,000,000-34,000,000 in
the trait's MAGMA gene analysis (NCBI37.3 positions in *.genes.out).
Class test: one-sided Mann-Whitney of assoc_mcz, the six PN_* types against the other 14 (as analysis_class_level_test.py).
Outputs: results_noMHC/compare_celltype.tsv, compare_summary.tsv, compare_noMHC.md
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

HERE = os.path.dirname(os.path.abspath(__file__))
ASD = os.path.join(HERE, "..", "2026-09-24_scdrs_magma_mgi", "results")
RES, NOM = os.path.join(HERE, "results"), os.path.join(HERE, "results_noMHC")
MAP = os.path.join(HERE, "..", "2026-09-24_mgi_strict_orthology", "results", "orthology_map.tsv")
GENES_OUT = {"ASD": os.path.join(HERE, "..", "2026-09-15_scdrs_precision", "results", "asd_gene.genes.out"),  # md5 f515b218...
             "SCZ": os.path.join(RES, "SCZ_gene.genes.out"), "BD": os.path.join(RES, "BD_gene.genes.out")}
TRAITS = ("ASD", "SCZ", "BD")


def group(path):
    g = pd.read_csv(path, sep="\t", index_col=0)
    g["q"] = multipletests(g.assoc_mcp, method="fdr_bh")[1]
    g["rank"] = g.assoc_mcz.rank(ascending=False, method="first").astype(int)
    return g


def class_test(g):
    pn, ot = g.loc[g.index.str.startswith("PN_"), "assoc_mcz"], g.loc[~g.index.str.startswith("PN_"), "assoc_mcz"]
    u, p = mannwhitneyu(pn, ot, alternative="greater")
    return pn.mean(), ot.mean(), u, p


def gsa(path):
    rows = [ln.split() for ln in open(path) if not ln.startswith("#")]
    d = pd.DataFrame(rows[1:], columns=rows[0]).set_index("VARIABLE")
    return d[["NGENES", "BETA", "P"]].apply(pd.to_numeric)


def gs(path):
    d = pd.read_csv(path, sep="\t")
    return {r.TRAIT: [x.split(":")[0] for x in r.GENESET.split(",")] for r in d.itertuples()}


ent = pd.read_csv(MAP, sep="\t").dropna(subset=["strict_human_entrez"]).drop_duplicates("gene").set_index("gene")["strict_human_entrez"]
ent = ent.astype(int).astype(str)


def mhc_mouse(trait):
    go = pd.read_csv(GENES_OUT[trait], sep=r"\s+", dtype={"GENE": str})
    hm = set(go[(go.CHR.astype(str) == "6") & (go.START >= 25_000_000) & (go.START <= 34_000_000)].GENE)
    return set(ent[ent.isin(hm)].index)


paths = {("with", "ASD"): (os.path.join(ASD, "group_g500_c10000_mgi.tsv"), os.path.join(ASD, "asd_136set_mgi.gsa.out"),
                           os.path.join(ASD, "asd_136dirs_mgi.gsa.out"))}
for t in ("SCZ", "BD"):
    paths[("with", t)] = (os.path.join(RES, f"group_g500_c10000_{t}.tsv"), os.path.join(RES, f"{t}_136set_mgi.gsa.out"),
                          os.path.join(RES, f"{t}_136dirs_mgi.gsa.out"))
for t in TRAITS:
    paths[("without", t)] = (os.path.join(NOM, f"group_g500_c10000_{t}_noMHC.tsv"), os.path.join(NOM, f"{t}_136set_mgi_noMHC.gsa.out"),
                             os.path.join(NOM, f"{t}_136dirs_mgi_noMHC.gsa.out"))

gs_with = {**gs(os.path.join(ASD, "asd_top500_mgi.gs")), **gs(os.path.join(RES, "scz_bd_top500_mgi.gs"))}
gs_without = gs(os.path.join(NOM, "asd_scz_bd_top500_mgi_noMHC.gs"))

ct_rows, sum_rows, missing = [], [], []
for t in TRAITS:
    mhc = mhc_mouse(t)
    for cond in ("with", "without"):
        gp, sp, dp = paths[(cond, t)]
        top = gs_with[t] if cond == "with" else gs_without[t]
        s = {"trait": t, "MHC": cond, "top500_n": len(top), "top500_in_MHC": len(set(top) & mhc)}
        if cond == "without":
            s["top500_shared_with_withMHC"] = len(set(top) & set(gs_with[t]))
        if not os.path.exists(gp):
            missing.append(gp); sum_rows.append(s); continue
        g = group(gp)
        for ct, r in g.iterrows():
            ct_rows.append({"trait": t, "MHC": cond, "cell_type": ct, "n_cell": int(r.n_cell), "rank": int(r["rank"]),
                            "mc_z": r.assoc_mcz, "mc_p": r.assoc_mcp, "q": r.q})
        m1, m2, u, p = class_test(g)
        top3 = ", ".join(f"{ct} ({g.loc[ct, 'assoc_mcz']:.2f})" for ct in g.sort_values("rank").index[:3])
        s.update({"class_PN_mean_z": m1, "class_other_mean_z": m2, "class_U": u, "class_p": p, "min_q": g.q.min(),
                  "PN_L6_IT_rank": int(g.loc["PN_L6_IT", "rank"]), "PN_L6_IT_q": g.loc["PN_L6_IT", "q"],
                  "PN_L6_Htr2c_rank": int(g.loc["PN_L6_Htr2c", "rank"]), "PN_L6_Htr2c_q": g.loc["PN_L6_Htr2c", "q"],
                  "top3": top3})
        if os.path.exists(sp) and os.path.exists(dp):
            m = pd.concat([gsa(sp), gsa(dp)])
            for k, lab in (("DP140_loss_136", "136"), ("DP140_Down_113", "Down113"), ("DP140_Up_23", "Up23")):
                s[f"magma_{lab}_p"], s[f"magma_{lab}_ngenes"] = m.loc[k, "P"], int(m.loc[k, "NGENES"])
        else:
            missing += [x for x in (sp, dp) if not os.path.exists(x)]
        sum_rows.append(s)

ct = pd.DataFrame(ct_rows)
sm = pd.DataFrame(sum_rows)
os.makedirs(NOM, exist_ok=True)
ct.to_csv(os.path.join(NOM, "compare_celltype.tsv"), sep="\t", index=False, float_format="%.4g")
sm.to_csv(os.path.join(NOM, "compare_summary.tsv"), sep="\t", index=False, float_format="%.4g")


def i(x):
    return "–" if x is None or pd.isna(x) else str(int(x))


def f(x, d=2):
    if pd.isna(x):
        return "–"
    return f"{x:.1e}".replace("e-0", "e-") if x < 1e-3 else f"{x:.{d}g}" if x < 0.1 else f"{x:.2f}"


lines = ["# scDRS and MAGMA with vs without the extended MHC region", ""]
if missing:
    lines += ["Missing inputs (run not finished?):", *[f"- {m}" for m in missing], ""]
lines += ["| trait | MHC | top-500 genes in MHC | class test p (PN vs other) | PN mean z / other mean z | top 3 types (MC z) | PN_L6_IT rank / q | PN_L6_Htr2c rank / q | min q | MAGMA 136 p | Down-113 p | Up-23 p |",
          "|---|---|---:|---:|---|---|---|---|---:|---:|---:|---:|"]
for r in sm.itertuples():
    g = r._asdict()
    lines.append(f"| {r.trait} | {r.MHC} | {r.top500_in_MHC}/{r.top500_n}"
                 + (f" (shared {i(g.get('top500_shared_with_withMHC'))})" if r.MHC == "without" else "")
                 + f" | {f(g.get('class_p', np.nan))} | {g.get('class_PN_mean_z', np.nan):+.2f} / {g.get('class_other_mean_z', np.nan):+.2f}"
                 + f" | {g.get('top3') if isinstance(g.get('top3'), str) else '–'} | {i(g.get('PN_L6_IT_rank'))} / {f(g.get('PN_L6_IT_q', np.nan))}"
                 + f" | {i(g.get('PN_L6_Htr2c_rank'))} / {f(g.get('PN_L6_Htr2c_q', np.nan))} | {f(g.get('min_q', np.nan))}"
                 + f" | {f(g.get('magma_136_p', np.nan))} | {f(g.get('magma_Down113_p', np.nan))} | {f(g.get('magma_Up23_p', np.nan))} |")
if len(ct):
    w = ct.pivot_table(index=["cell_type"], columns=["trait", "MHC"], values="mc_z")
    lines += ["", "MC z per cell type (columns trait / MHC)", "", "| cell type | " + " | ".join(f"{a} {b}" for a, b in w.columns) + " |",
              "|---|" + "---:|" * len(w.columns)]
    order = w[("ASD", "with")].sort_values(ascending=False).index if ("ASD", "with") in w.columns else w.index
    for c in order:
        lines.append(f"| {c} | " + " | ".join(f"{w.loc[c, k]:.2f}" for k in w.columns) + " |")
open(os.path.join(NOM, "compare_noMHC.md"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
