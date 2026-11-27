#!/usr/bin/env python3
"""G16 (work ticket LD): decomposition of the Down-113 / Up-23 genes into the two genotype steps, on the
cell-wise (nucleus-level Wilcoxon, Seurat avg_log2FC) and the animal-level (PB DESeq2 log2FoldChange) contrasts.

Native log2FC (as in the files): direct = mdx23 - mdx52, d23 = mdx23 - WT, d52 = mdx52 - WT.
Steps, oriented as mutant minus reference (reported in the *_step columns):
  Dp140-loss step = mdx52 - mdx23 = -direct;  Dp427-only step = mdx23 - WT = d23;  total = mdx52 - WT = d52.
Cell-wise avg_log2FC is log2(mean(expm1(data)) + 1) per group, so direct - d23 + d52 = 0 exactly (checked);
DESeq2 shrink-free Wald LFCs satisfy it to rounding (checked, residual reported).
Share of the Dp140-loss step in the total = (-direct) / d52, per gene; median and IQR over the group.
Cell-wise definition for a contrast: Bonferroni p_val_adj < 0.05, |avg_log2FC| > 0.25, max(pct.1, pct.2) >= 0.1
(the 136 definition, server_scripts/_common.R). Animal-level significance: DESeq2 padj < 0.05.
Dp140-step pattern (17 genes at animal level; analysis_audit_pb.py three_contrast_analysis): direct significant,
sign(direct) == -sign(d52), |d23| < |d52|, d23 not significant, d52 significant; universe = PB baseMean >= 5
(7,687 genes). Applied to the cell-wise contrasts with (i) the cell-wise definition as "significant" and
(ii) BH FDR < 0.05 over all 21,823 Wilcoxon p (the literal FDR substitute); universe 7,687 and all genes.
No random numbers. Outputs: G16_genewise_136.tsv, G16_summary.tsv, G16_pattern_genes.tsv.
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os
import numpy as np, pandas as pd

ROOT = (os.environ["DMD_ROOT"])
import drsets as DS   # retargeted (wave 2)
OUT = DR.out("2026-09-29_cellwise_primary/results/LD")
PB = DR.mirror("2026-06-12_server_analysis/results")
CW = DR.mirror("2026-09-29_cellwise_primary/results/server")
G136 = DR.mirror("2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv")
PAT = DR.mirror("2026-09-03_full_reaudit/audit_pb/data/04_three_contrast_gene_patterns.csv", must_exist=False)   # M04 output of the same mirror


def bh(p):
    p = np.asarray(p, float); o = np.argsort(p); r = p[o] * len(p) / np.arange(1, len(p) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]; out = np.empty_like(r); out[o] = np.clip(r, 0, 1); return out


def load_cw():
    f = {}
    for k, fn in [("direct", "mdx23_vs_mdx52"), ("d23", "mdx23_vs_WT"), ("d52", "mdx52_vs_WT")]:
        d = pd.read_csv(f"{CW}/cw_full_{fn}.csv").set_index("gene")
        x = pd.DataFrame({f"{k}_lfc": d.avg_log2FC, f"{k}_p": d.p_val, f"{k}_padj_bonf": d.p_val_adj,
                          f"{k}_maxpct": np.maximum(d["pct.1"], d["pct.2"])})
        x[f"{k}_def"] = (d.p_val_adj < 0.05) & (d.avg_log2FC.abs() > 0.25) & (x[f"{k}_maxpct"] >= 0.1)
        x[f"{k}_fdr"] = bh(d.p_val.values) < 0.05
        f[k] = x
    return f["direct"].join(f["d23"]).join(f["d52"])


def load_pb():
    f = {}
    for k, fn in [("direct", "mdx23_vs_mdx52"), ("d23", "mdx23_vs_WT"), ("d52", "mdx52_vs_WT")]:
        d = pd.read_csv(f"{PB}/01_DESeq2_PB_{fn}.csv").drop_duplicates("gene").set_index("gene")
        x = pd.DataFrame({f"{k}_lfc": d.log2FoldChange, f"{k}_padj": pd.to_numeric(d.padj, errors="coerce"), "baseMean": d.baseMean})
        x[f"{k}_sig"] = x[f"{k}_padj"] < 0.05
        f[k] = x
    return f["direct"].join(f["d23"].drop(columns="baseMean")).join(f["d52"].drop(columns="baseMean"))


def q(x, a):
    return float(np.nanquantile(x, a))


def main():
    g = pd.read_csv(G136); g = g[g.dp140_effect.isin(["DP140_loss_Down", "DP140_loss_Up"])]
    _sig, _n = DS.signature()   # retargeted: counts of the mirror (the old 113/23 asserted in the replay mirrors)
    assert (g.dp140_effect == "DP140_loss_Down").sum() == _n["down"] and (g.dp140_effect == "DP140_loss_Up").sum() == _n["up"]
    GD, GU = DS.label("Down-113"), DS.label("Up-23")   # retargeted: group labels without the old counts in new-data mirrors
    grp = dict(zip(g.gene, g.dp140_effect.map({"DP140_loss_Down": GD, "DP140_loss_Up": GU})))
    cw, pb = load_cw(), load_pb()
    res_cw = (cw.direct_lfc - cw.d23_lfc + cw.d52_lfc).abs().max()
    assert res_cw < 1e-9, res_cw
    res_pb = (pb.direct_lfc - pb.d23_lfc + pb.d52_lfc).abs()
    print(f"identity residual: cell-wise max {res_cw:.2e}; PB max {res_pb.max():.2e} (over 136: {res_pb.loc[list(grp)].max():.2e})")
    # gene-wise table
    gw = pd.DataFrame({"gene": list(grp), "group": [grp[x] for x in grp]}).set_index("gene")
    for lab, t, lc in [("cw", cw, "lfc"), ("pb", pb, "lfc")]:
        gw[f"{lab}_direct_mdx23_minus_mdx52"] = t.loc[gw.index, "direct_lfc"]
        gw[f"{lab}_d23_mdx23_minus_WT"] = t.loc[gw.index, "d23_lfc"]
        gw[f"{lab}_d52_mdx52_minus_WT"] = t.loc[gw.index, "d52_lfc"]
        gw[f"{lab}_Dp140_loss_step_mdx52_minus_mdx23"] = -gw[f"{lab}_direct_mdx23_minus_mdx52"]
        gw[f"{lab}_Dp427_only_step_mdx23_minus_WT"] = gw[f"{lab}_d23_mdx23_minus_WT"]
        gw[f"{lab}_share_Dp140_step_of_total"] = gw[f"{lab}_Dp140_loss_step_mdx52_minus_mdx23"] / gw[f"{lab}_d52_mdx52_minus_WT"]
    gw["cw_d23_def"] = cw.loc[gw.index, "d23_def"]; gw["cw_d23_bonf"] = cw.loc[gw.index, "d23_padj_bonf"]
    gw["cw_d52_def"] = cw.loc[gw.index, "d52_def"]; gw["cw_direct_def"] = cw.loc[gw.index, "direct_def"]
    gw["pb_direct_padj"] = pb.loc[gw.index, "direct_padj"]; gw["pb_d23_padj"] = pb.loc[gw.index, "d23_padj"]; gw["pb_d52_padj"] = pb.loc[gw.index, "d52_padj"]
    assert gw.cw_direct_def.all()
    DS.relabel_frame(gw.reset_index()).to_csv(f"{OUT}/G16_genewise_136.tsv", sep="\t", index=False)

    rows = []
    add = lambda **k: rows.append(k)
    for lab, unit in [("cw", "cell-wise avg_log2FC"), ("pb", "animal-level DESeq2 log2FoldChange")]:
        for G in [GD, GU]:
            s = gw[gw.group == G]
            for col, name in [("direct_mdx23_minus_mdx52", "direct mdx23 - mdx52 (native)"),
                              ("d23_mdx23_minus_WT", "Dp427-only step mdx23 - WT"),
                              ("d52_mdx52_minus_WT", "total mdx52 - WT"),
                              ("Dp140_loss_step_mdx52_minus_mdx23", "Dp140-loss step mdx52 - mdx23"),
                              ("share_Dp140_step_of_total", "share of Dp140-loss step in mdx52 - WT")]:
                v = s[f"{lab}_{col}"]
                add(unit=unit, group=G, n=len(s), quantity=name, median=v.median(), IQR_low=q(v, .25), IQR_high=q(v, .75),
                    n_positive=int((v > 0).sum()), n_negative=int((v < 0).sum()))
            if lab == "cw":
                hit = s[s.cw_d23_def]
                add(unit=unit, group=G, n=len(s), quantity="Dp427-only step meets cell-wise definition (mdx23 vs WT)",
                    median=np.nan, IQR_low=np.nan, IQR_high=np.nan,
                    n_positive=int((hit.cw_d23_mdx23_minus_WT > 0).sum()), n_negative=int((hit.cw_d23_mdx23_minus_WT < 0).sum()),
                    count=len(hit), genes=";".join(f"{x}({'+' if v > 0 else '-'})" for x, v in hit.cw_d23_mdx23_minus_WT.sort_values().items()))
                hit52 = s[s.cw_d52_def]
                add(unit=unit, group=G, n=len(s), quantity="mdx52 vs WT meets cell-wise definition", median=np.nan, IQR_low=np.nan, IQR_high=np.nan,
                    n_positive=int((hit52.cw_d52_mdx52_minus_WT > 0).sum()), n_negative=int((hit52.cw_d52_mdx52_minus_WT < 0).sum()), count=len(hit52), genes="")
            else:
                hit = s[s.pb_d23_padj < 0.05]
                add(unit=unit, group=G, n=len(s), quantity="Dp427-only step DESeq2 padj < 0.05 (mdx23 vs WT)",
                    median=np.nan, IQR_low=np.nan, IQR_high=np.nan,
                    n_positive=int((hit.pb_d23_mdx23_minus_WT > 0).sum()), n_negative=int((hit.pb_d23_mdx23_minus_WT < 0).sum()),
                    count=len(hit), genes=";".join(f"{x}({'+' if v > 0 else '-'})" for x, v in hit.pb_d23_mdx23_minus_WT.items()))
                for c, nm in [("pb_direct_padj", "direct padj < 0.05"), ("pb_d52_padj", "mdx52 vs WT padj < 0.05")]:
                    add(unit=unit, group=G, n=len(s), quantity=nm, median=np.nan, IQR_low=np.nan, IQR_high=np.nan,
                        n_positive=np.nan, n_negative=np.nan, count=int((s[c] < 0.05).sum()), genes="")
    # PB Down-31 share, the gene set of J_pseudobulk_primary/RESULTS.md ("median share 1.06")
    d31 = pb[pb.index.isin(DS.pb_sets()[1])]   # retargeted: the PB Down set of the mirror (padj < 0.05 and log2FC > 0 in the replay mirrors, the L06 rule elsewhere)
    sh = (-d31.direct_lfc) / d31.d52_lfc
    add(unit="animal-level DESeq2 log2FoldChange", group=DS.label("PB Down-31 (direct padj<0.05, higher in mdx23)"), n=len(d31),
        quantity="share of Dp140-loss step in mdx52 - WT", median=sh.median(), IQR_low=q(sh, .25), IQR_high=q(sh, .75),
        n_positive=int((sh > 0).sum()), n_negative=int((sh < 0).sum()))
    # genome-wide cell-wise definition counts in mdx23 vs WT
    add(unit="cell-wise avg_log2FC", group=f"all {len(cw):,} genes", n=len(cw), quantity="mdx23 vs WT meets cell-wise definition",
        median=np.nan, IQR_low=np.nan, IQR_high=np.nan, n_positive=int((cw.d23_def & (cw.d23_lfc > 0)).sum()),
        n_negative=int((cw.d23_def & (cw.d23_lfc < 0)).sum()), count=int(cw.d23_def.sum()), genes="")
    S = pd.DataFrame(rows)

    # Dp140-step pattern
    expr5 = set(pb.index[pb.baseMean >= 5])
    def pattern(t, sig, lfc="lfc"):
        d, a, b = t[f"direct_{lfc}"], t[f"d23_{lfc}"], t[f"d52_{lfc}"]
        return sig("direct") & (np.sign(d) == -np.sign(b)) & (a.abs() < b.abs()) & ~sig("d23") & sig("d52")
    pbu = pb.loc[pb.index.isin(expr5)]
    pbpat = pattern(pbu, lambda k: pbu[f"{k}_sig"])
    _pat = DS.same_mirror_reference(PAT, "G16 animal-level pattern vs M04 04_three_contrast_gene_patterns.csv")
    if _pat:   # retargeted: the same mirror's M04 table; 17 asserted in the replay mirrors only
        ref = pd.read_csv(_pat); ref17 = set(ref.direct_gene[ref.three_contrast_FDR_supported_candidate])
        assert set(pbpat.index[pbpat]) == ref17 and (len(ref17) == 17 or not DS.replay()), (sorted(set(pbpat.index[pbpat]) ^ ref17))
    else:
        ref17 = set(pbpat.index[pbpat])
    prow = [dict(variant="animal-level (reproduction of 04_three_contrast_gene_patterns.csv)", universe=len(pbu), count=int(pbpat.sum()),
                 genes=";".join(sorted(pbpat.index[pbpat])), in_136=int(pbpat[pbpat].index.isin(list(grp)).sum()))]
    for uni_lab, t in [(f"PB baseMean>=5 ({len(expr5):,})", cw.loc[cw.index.isin(expr5)]), (f"all genes ({len(cw):,})", cw)]:
        for sl, sig in [("cell-wise definition (Bonferroni<0.05, |log2FC|>0.25, max pct>=0.1)", lambda k, t=t: t[f"{k}_def"]),
                        (f"BH FDR<0.05 on Wilcoxon p (all {len(cw):,} genes)", lambda k, t=t: t[f"{k}_fdr"])]:
            m = pattern(t, sig); gl = sorted(m.index[m])
            prow.append(dict(variant=f"cell-wise, significance = {sl}", universe=len(t), count=len(gl), genes=";".join(gl),
                             in_136=int(pd.Index(gl).isin(list(grp)).sum()),
                             n_Down113=sum(grp.get(x) == GD for x in gl), n_Up23=sum(grp.get(x) == GU for x in gl),
                             overlap_with_PB17=len(set(gl) & ref17), PB17_overlap_genes=";".join(sorted(set(gl) & ref17))))
    P = pd.DataFrame(prow)
    S = DS.relabel_frame(S); P = DS.relabel_frame(P)   # retargeted: labels without the old counts in new-data mirrors
    S.to_csv(f"{OUT}/G16_summary.tsv", sep="\t", index=False)
    P.to_csv(f"{OUT}/G16_pattern_genes.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 400)
    print(S.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    print(P.to_string(index=False))


if __name__ == "__main__":
    main()
