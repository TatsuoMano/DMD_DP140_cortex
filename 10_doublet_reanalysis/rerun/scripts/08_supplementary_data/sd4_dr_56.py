"""Base sheets of build keys 5 and 6 from the mirror (stage 3, B1; 2026-10-22).

The v4 builders sd4_c.build5 and build6 start from the v3 workbooks (sheets '50 genes', 'Genes outside the 50', '136 genes')
and re-assert their values. In the rerun the gene sets change, so the base sheets are computed here from the mirror with the
code of v3/build_supp_data_A.py (Supplementary Data 5 and 6 blocks): same columns, same definitions. The v3 workbooks are
read only for their number formats, column widths and column definitions (sd4_c keeps reading them for that).

Not ported: the column 'Functional group (author's classification)' of key 5. It was parsed from the authors' sentence on the
31 genes of the earlier analysis and has no counterpart for the new set; the column is left out (report, open issue).
Sheet 2 (genes named in the text outside the PB set): since the audit of 2026-10-22 the list is that of the current text
(gen_v4/gen_results_B.md and gen_discussion.md after R17 and R17b; the Figure 4 legend names no gene), not the v3 list. The rule
of v3 is kept: a mouse gene named in the text as a gene of the genotype comparison, outside the PB set. Left out, as in v3:
cell-type markers and genes named for a published mouse model (Rorb, Htr2c), and transcription factors or ligands named only as
the name of a regulon or of a ligand-receptor pathway (non-italic; Tcf4, Pou3f2, Satb2, Elk4, Klf7, Thrb, Adgrl1, Adgrl3, Tenm1).
Zfp148 is kept as in v3 (named in the Discussion as a neurodevelopmental-disorder gene). named_check() reads the text and
checks the list both ways (every listed gene is named; every italic gene outside the PB set is listed or left out above)."""
from sd4_common import *
import sys as _sys
_sys.path.insert(0, DR.script_dir("06_gene_sets_genetics/mgi_strict_orthology"))
from analysis_01_reference_sets import hgnc_sets, symbol_sets   # noqa: E402  (retargeted copy)

PBD = f"{A}/2026-06-12_server_analysis/results"
F3 = f"{A}/2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"
MGIR = f"{A}/2026-09-24_mgi_strict_orthology/results"
NAMED = ["Tenm4", "Cacng2", "Grin2b", "Cadm1", "Clstn2", "Lrrtm3", "Hivep2", "Zfp148", "Kcnd3", "Ntrk3", "Prkca"]   # genes named in the current text outside the PB set, in the order of first mention (stage-3 audit, 2026-10-22)
NAMED_V3 = ["Hivep2", "Cadm1", "Clstn2", "Lrrtm3", "Tenm4", "Dlgap2", "Nrgn", "Adgrb1", "Kcnd3", "Gria1", "Grin2b", "Zfp148"]   # list of v3 (2026-09 text), for the record
NAMED_LEFT_OUT = {"Rorb": "cell-type marker of the IT-like sub-cluster", "Htr2c": "named for the published Htr2c-null mice",
                  # R23 (2026-12-09): the R22 Discussion names the retrograde-profiled ventral mPFC types by their markers (L5 S100b, L6 Npy, L2/3 Rorb);
                  # cell-type markers, left out by the rule above (no workbook cell changes)
                  "S100b": "cell-type marker of a retrograde-profiled mPFC type (Discussion)", "Npy": "cell-type marker of a retrograde-profiled mPFC type (Discussion)"}
TEXT_FILES = [f"{NR}/gen_v4/gen_results_B.md", f"{NR}/gen_v4/gen_discussion.md", f"{NR}/gen_v4/gen_main_legends.md"]


def named_check(ck):
    """The genes named in the text (BODY of Results B and Discussion, and the Figure 4 legend): every gene of NAMED is named,
    and every italic gene symbol of the PB table that is outside the PB set is in NAMED or NAMED_LEFT_OUT."""
    import re as _re
    d5 = pd.read_csv(f"{PBD}/01_DESeq2_PB_mdx23_vs_mdx52.csv").drop_duplicates("gene")
    genes_pb = set(d5.gene.astype(str)); allg = set(DS.pb_sets(d5)[0])
    txt = []
    for f in TEXT_FILES:
        b_ = open(f, encoding="utf8").read().split("<!-- BODY START -->")[1].split("<!-- BODY END -->")[0]
        if f.endswith("gen_main_legends.md"):
            b_ = b_[b_.index("**Figure 4."):b_.index("**Figure 5.")]
        txt.append(b_)
    t = "\n".join(txt)
    named = {g for g in NAMED if _re.search(r"(?<![\w])\*?" + g + r"\*?(?![\w])", t)}
    ck.eq("sheet 2: every listed gene is named in the text", sorted(named), sorted(NAMED), src="gen_v4 Results B, Discussion, Figure 4 legend")
    ital = {x for x in _re.findall(r"\*([A-Za-z][A-Za-z0-9\-]+)\*", t) if x in genes_pb and x not in allg}
    ck.eq("sheet 2: italic genes outside the PB set are listed or left out by rule", sorted(ital - set(NAMED)), sorted(NAMED_LEFT_OUT), src="gen_v4 Results B, Discussion, Figure 4 legend")
    pj = d5.set_index("gene").loc[NAMED, "padj"]
    ck.eq("sheet 2: the listed genes have padj >= 0.05 or no padj in the direct contrast", bool(((pj >= 0.05) | pj.isna()).all()), True, src="01_DESeq2_PB_mdx23_vs_mdx52.csv")
    INFO["named_text_files"] = TEXT_FILES
SETS = [("SynGO", "SynGO"), ("SynGO postsynaptic-only", "SynGO_post_only"), ("SFARI Score 1+2", "SFARI"), ("GenCC (neurodevelopmental)", "GENCC"),
        ("Gene2Phenotype (all panels)", "G2P_all"), ("Gene2Phenotype (DD panel)", "G2P_DD")]
INFO = {}


def base5():
    d5 = pd.read_csv(f"{PBD}/01_DESeq2_PB_mdx23_vs_mdx52.csv").drop_duplicates("gene")
    a5 = pd.read_csv(f"{PBD}/01_DESeq2_PB_mdx23_vs_WT.csv")[["gene", "log2FoldChange", "lfcSE", "padj"]].drop_duplicates("gene")
    b5 = pd.read_csv(f"{PBD}/01_DESeq2_PB_mdx52_vs_WT.csv")[["gene", "log2FoldChange", "padj"]].drop_duplicates("gene")
    a5.columns = ["gene", "l23", "se23", "p23"]; b5.columns = ["gene", "l52", "p52"]
    allg, dn, up = DS.pb_sets(d5)
    sig = d5[d5.gene.isin(allg)].merge(a5, on="gene").merge(b5, on="gene").sort_values("padj").reset_index(drop=True)
    assert len(sig) == len(allg), (len(sig), len(allg))
    pat = pd.read_csv(f"{A}/2026-09-03_full_reaudit/audit_pb/data/04_three_contrast_gene_patterns.csv").set_index("direct_gene")
    step = sig.gene.map(pat["three_contrast_FDR_supported_candidate"]).fillna(False).astype(bool)
    simple = (sig.padj < 0.05) & (sig.p52 < 0.05) & ~(sig.p23 < 0.05)
    assert (simple == step).all(), "Dp140-step flag of 04_three_contrast_gene_patterns.csv differs from the three padj"
    ci_lo = sig.l23 - 1.645 * sig.se23; ci_hi = sig.l23 + 1.645 * sig.se23
    equiv = (ci_lo > -0.25) & (ci_hi < 0.25)
    if "mdx23WT_equivalent_within_abs0.25" in pat.columns:
        assert (equiv == sig.gene.map(pat["mdx23WT_equivalent_within_abs0.25"]).fillna(False).astype(bool)).all()
    mp = pd.read_csv(f"{MGIR}/orthology_map.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("gene")
    Hs = hgnc_sets(); Ss = symbol_sets()
    hid = sig.gene.map(mp["strict_human_hgnc"]).fillna("")
    mem = {}
    for col, key in SETS:
        mem[col] = pd.Series([bool(h_) and h_ in Hs[key] for h_ in hid])
    P5 = pd.DataFrame({
        "Gene": sig.gene.astype(str), "baseMean": sig.baseMean, "log2FC mdx23 vs mdx52": sig.log2FoldChange, "lfcSE mdx23 vs mdx52": sig.lfcSE,
        "Wald statistic mdx23 vs mdx52": sig.stat, "p mdx23 vs mdx52": sig.pvalue, "padj mdx23 vs mdx52": sig.padj,
        "log2FC mdx23 vs WT": sig.l23, "lfcSE mdx23 vs WT": sig.se23, "padj mdx23 vs WT": sig.p23,
        "90% CI lower, log2FC mdx23 vs WT": ci_lo, "90% CI upper, log2FC mdx23 vs WT": ci_hi,
        "log2FC mdx52 vs WT": sig.l52, "padj mdx52 vs WT": sig.p52,
        "Direction in mdx52": np.where(sig.log2FoldChange > 0, "Lower", "Higher"),
        "Dp140-step pattern": step.map(yn), "mdx23 equivalent to WT": equiv.map(yn),
        "Human ortholog (MGI strict one-to-one)": sig.gene.map(mp["strict_human_symbol"]).fillna("").astype(str)})
    for col, _ in SETS:
        P5[col] = mem[col].map(yn).values
    # stage 3 (2026-10-22, review record stage3_supp_data_final): the four resources of Figure S20B, redrawn with the Gene2Phenotype
    # developmental-disorder (DD) panel as Figure 5B and key 6 (Supplementary Table 2 and Methods define the resource as the DD panel);
    # was Gene2Phenotype all panels, which differs for Lama4 of the PB set
    four = ["SynGO", "SFARI Score 1+2", "GenCC (neurodevelopmental)", "Gene2Phenotype (DD panel)"]
    P5["Resources of the four (n)"] = sum(mem[c].astype(int) for c in four).values
    assert set(P5.Gene[P5["Direction in mdx52"] == "Lower"]) == dn and set(P5.Gene[P5["Direction in mdx52"] == "Higher"]) == up
    named_out = [g for g in NAMED if g not in allg]
    INFO["named_inside"] = [g for g in NAMED if g in allg]
    assert not INFO["named_inside"], INFO["named_inside"]   # the current list holds genes outside the PB set only
    o5 = d5.set_index("gene").loc[named_out].reset_index().merge(a5, on="gene", how="left").merge(b5, on="gene", how="left")
    O5 = pd.DataFrame({"Gene": o5.gene.astype(str), "baseMean": o5.baseMean, "log2FC mdx23 vs mdx52": o5.log2FoldChange, "lfcSE mdx23 vs mdx52": o5.lfcSE,
                       "Wald statistic mdx23 vs mdx52": o5.stat, "p mdx23 vs mdx52": o5.pvalue, "padj mdx23 vs mdx52": o5.padj,
                       "Direction in mdx52": np.where(o5.log2FoldChange > 0, "Lower", "Higher"),
                       "log2FC mdx23 vs WT": o5.l23, "padj mdx23 vs WT": o5.p23, "log2FC mdx52 vs WT": o5.l52, "padj mdx52 vs WT": o5.p52})
    obj = lambda df: df.astype(object).where(df.notna(), None)
    return obj(P5), obj(O5)


def base6():
    cw = pd.read_csv(F3)
    cw = cw[cw.dp140_effect != "NS"].sort_values("p_val_adj", kind="stable").reset_index(drop=True)
    _, NS = DS.signature()
    assert len(cw) == NS["called"]
    assert ((cw.avg_log2FC > 0) == (cw.dp140_effect == "DP140_loss_Down")).all()
    d5 = pd.read_csv(f"{PBD}/01_DESeq2_PB_mdx23_vs_mdx52.csv").drop_duplicates("gene").set_index("gene")
    allg, _, _ = DS.pb_sets()
    pbl = cw.gene.map(d5["log2FoldChange"]); pbp = cw.gene.map(d5["padj"]); inpb = cw.gene.isin(d5.index)
    status = np.where(~inpb, "Not in the pseudo-bulk table", np.where(pbp.isna(), "Tested; padj not computed (DESeq2 independent filtering)", "Tested"))
    C6 = pd.DataFrame({"Gene": cw.gene.astype(str), "avg log2FC mdx23 vs mdx52 (cell-wise)": cw.avg_log2FC, "p (Wilcoxon rank-sum)": cw.p_val,
                       "Bonferroni-adjusted p": cw.p_val_adj, "Fraction of nuclei expressing, mdx23": cw["pct.1"], "Fraction of nuclei expressing, mdx52": cw["pct.2"],
                       "Direction in mdx52": np.where(cw.avg_log2FC > 0, "Lower", "Higher"),
                       "Pseudo-bulk log2FC mdx23 vs mdx52": pbl, "Pseudo-bulk padj mdx23 vs mdx52": pbp, "Pseudo-bulk status": status,
                       "Among the 50 pseudo-bulk genes": cw.gene.isin(allg).map(yn)})
    return C6.astype(object).where(C6.notna(), None)
