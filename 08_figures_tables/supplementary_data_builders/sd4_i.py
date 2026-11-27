"""Genetic background sheets added to key 3 (final Supplementary Data 4) (2026-10-15, edits R14).
The mouse animals' genotypes at C57BL/10J and C57BL/6NJ variant sites were read from their own sci-RNA-seq3 reads in
Analysis/2026-10-15_mouse_substrain_check (README there; scripts analysis_snp_*.py, analysis_136_vs_segments.py,
analysis_segment_cis_test.py, analysis_class_tests_without_segments.py). Key 3 is otherwise carried over from v3 by
sd4_a.copy_unchanged; this part opens the copied file, appends five sheets, and inserts their README rows into the README
sections (Title, Sheet, Rows, Column, Independent unit, Abbreviations, Note) without changing the existing rows."""
import os, hashlib
import numpy as np, pandas as pd, openpyxl
from openpyxl.styles import Alignment
from sd4_common import OUTDIR, MAN

A = os.path.expanduser("~/Dropbox/Research/DMD-research/Analysis/2026-10-15_mouse_substrain_check/results")
ANIMALS = ["WT_1", "WT_2", "WT_3", "WT_4", "mdx23_1", "mdx23_2", "mdx23_3", "mdx23_4", "mdx52_1", "mdx52_2", "mdx52_3", "mdx52_4"]
GENO = {"WT": "Wild type", "mdx23": "mdx23", "mdx52": "mdx52"}
CONTRAST = {"mdx23_vs_WT (DP427 loss)": "mdx23 vs WT (Dp427 loss)", "mdx52_vs_WT (DP427+DP140 loss)": "mdx52 vs WT (Dp427 + Dp140 loss)",
            "mdx23_vs_mdx52 (DP140 step)": "mdx23 vs mdx52 (Dp140-loss step)"}
CLASS = {"SFARI": "SFARI Score 1+2", "SynGO": "SynGO", "SynGO_post_only": "SynGO postsynaptic-only", "GENCC": "GenCC NDD"}
STATUS = {"none": "no line-specific locus within 3 Mb", "near, other line": "only loci of the other line nearby",
          "follows line": "follows the line", "undetermined": "undetermined"}


def _status(s):
    s = str(s)
    if s in ("-", "nan", ""):
        return "not typed"
    return s.replace("(", " (")


def sheets():
    # 1. per animal
    b = pd.read_csv(f"{A}/snp_summary_per_animal.tsv", sep="\t").query("strain == 'C57BL_10J'").set_index("animal")
    n6 = pd.read_csv(f"{A}/snp_6N_specific_per_animal.tsv", sep="\t").set_index("animal")
    per = pd.DataFrame({
        "Animal": ANIMALS,
        "Genotype": [GENO[a.split("_")[0]] for a in ANIMALS],
        "C57BL/10J sites typed (n)": [int(b.loc[a, "typed"]) for a in ANIMALS],
        "C57BL/10J allele, homozygous (n)": [int(b.loc[a, "alt_homozygous"]) for a in ANIMALS],
        "C57BL/10J allele, homozygous (%)": [round(100 * b.loc[a, "alt_homozygous"] / b.loc[a, "typed"], 2) for a in ANIMALS],
        "C57BL/6NJ-only sites typed (n)": [int(n6.loc[a, "typed"]) for a in ANIMALS],
        "C57BL/6NJ allele, homozygous (n)": [int(n6.loc[a, "hom"]) for a in ANIMALS],
        "C57BL/6NJ allele, heterozygous (n)": [int(n6.loc[a, "het"]) for a in ANIMALS]})
    # 2. segments and isolated loci
    s = pd.read_csv(f"{A}/snp_segments.tsv", sep="\t")
    m = pd.read_csv(f"{A}/snp_segment_strain_match.tsv", sep="\t")
    m["n_every"] = m.strains_with_every_site.fillna("").map(lambda x: len([y for y in str(x).split(",") if y]))
    s = s.merge(m[["list", "line", "segment", "n_loci", "C57BL_10J", "C57BL_6NJ", "129S5SvEvBrd", "n_every"]],
                left_on=["list", "line", "inner_Mb", "n_loci"], right_on=["list", "line", "segment", "n_loci"], how="left")
    seg = pd.DataFrame({
        "Line": s.line, "Site list": s.list.map({"B10": "C57BL/10J", "6N": "C57BL/6NJ-only"}), "Chromosome": s.chr,
        "First marked locus (bp)": s.first_site, "Last marked locus (bp)": s.last_site,
        "Outer bound, start (bp)": s.outer_start, "Outer bound, end (bp)": s.outer_end,
        "Informative loci (n)": s.informative_loci, "Marked loci (n)": s.n_loci,
        "Segment (3 or more marked loci)": s.n_loci >= 3, "Homozygous in all four animals of the line": s.line_wide.astype(bool),
        **{f"{a} status (sites)": s[a].map(_status) for a in ANIMALS},
        "Share of marked sites carried by C57BL/10J": s.C57BL_10J, "Share carried by C57BL/6NJ": s.C57BL_6NJ,
        "Share carried by 129S5SvEvBrd": s["129S5SvEvBrd"], "MGP strains carrying every marked site (n)": s.n_every,
        "Protein-coding genes in the inner span (n)": s.n_genes_inner.astype(int),
        "136 genes in the inner span": s.in_136_inner})
    seg = seg.sort_values(["Line", "Segment (3 or more marked loci)", "Chromosome", "First marked locus (bp)"], ascending=[True, False, True, True],
                          key=lambda c: c.map(lambda v: int(v[3:]) if isinstance(v, str) and v.startswith("chr") and v[3:].isdigit() else (99 if v == "chrX" else v)) if c.name == "Chromosome" else c)
    # 3. 136 genes
    g = pd.read_csv(f"{A}/genes136_vs_segments.tsv", sep="\t")
    gen = pd.DataFrame({
        "Gene": g.gene, "Direction at the Dp140-loss step": g.canon_dir.map({"DP140_loss_Down": "lower in mdx52", "DP140_loss_Up": "higher in mdx52"}),
        "Chromosome": g.chr, "Start (Mb)": g.start_Mb, "End (Mb)": g.end_Mb,
        "Segment containing the gene": g.inside_segment.replace({"-": ""}), "Marked loci within 3 Mb (line: n)": g.marked_loci_3Mb.replace({"-": ""}),
        "Wild type, mean log2 CPM": g.WT, "mdx23, mean log2 CPM": g.mdx23, "mdx52, mean log2 CPM": g.mdx52,
        "Line apart from wild type": g.apart_from_WT, "Status": g.status.map(STATUS), "Carriers and non-carriers": g.detail.fillna(""),
        **{f"{a}, log2 CPM": g[a] for a in ANIMALS}})
    # 4. cis test
    c = pd.read_csv(f"{A}/segment_cis_test.tsv", sep="\t")
    cis = pd.DataFrame({"Segment (inner span)": c.segment, "Carrier": c.carrier, "Description": c.note,
                        "Contrast": c.contrast.map({"mdx52_vs_mdx23": "mdx52 vs mdx23", "mdx23_vs_WT": "mdx23 vs WT", "mdx52_vs_WT": "mdx52 vs WT"}),
                        "Role": c.role.map({"carrier involved": "carrier line in the contrast", "control": "control (neither group carries the segment)"}),
                        "Genes tested (n)": c.tested, "Significant genes (n)": c.significant, "Expected (n)": c.expected, "Binomial p (one-sided)": c.p,
                        "Significant genes": c.genes.fillna("")})
    # 5. class tests
    k = pd.read_csv(f"{A}/class_tests_without_segments_strict_keepU_draws20000.tsv", sep="\t")
    cls = pd.DataFrame({"Gene universe": k.universe_label.map({"all expressed genes": "all expressed genes (manuscript)", "segment genes removed": "segment genes removed"}),
                        "Contrast": k.contrast.map(CONTRAST), "Class": k.set.map(CLASS), "Genes in the universe (n)": k.universe, "Class genes (n)": k.n_in,
                        "Mean statistic, class": k.mean_stat_in, "Mean statistic, rest": k.mean_stat_out, "Class minus rest": k.class_minus_rest,
                        "Rank-sum p (two-sided)": k.ranksum_p, "Matched shift": k.matched_shift, "Matched p (one-sided empirical)": k.matched_p})
    return [("Background per animal", per), ("Background segments", seg), ("136 genes and segments", gen), ("Segment cis test", cis), ("Class tests without segments", cls)]


COLDESC = {
    "Background per animal": {"Animal": "Animal", "Genotype": "Genotype",
        "C57BL/10J sites typed (n)": "Sites at which C57BL/10J differs from the C57BL/6J reference (positions also listed for C57BL/6NJ excluded) with at least four reads in the animal",
        "C57BL/10J allele, homozygous (n)": "Typed C57BL/10J sites at which at least 80% of the reads carried the C57BL/10J allele",
        "C57BL/10J allele, homozygous (%)": "The same as a percentage of the typed C57BL/10J sites",
        "C57BL/6NJ-only sites typed (n)": "Sites at which only C57BL/6NJ differs from the reference (not listed for C57BL/10J), typed in the animal and carrying the reference allele in every typed wild-type animal",
        "C57BL/6NJ allele, homozygous (n)": "Typed C57BL/6NJ-only sites with at least 80% of the reads carrying the C57BL/6NJ allele",
        "C57BL/6NJ allele, heterozygous (n)": "Typed C57BL/6NJ-only sites with 30% to 80% of the reads carrying the C57BL/6NJ allele"},
    "Background segments": {"Line": "Line in which the run of marked loci was found", "Site list": "C57BL/10J sites or C57BL/6NJ-only sites; runs are called separately in each list",
        "Chromosome": "Chromosome (mm10)", "First marked locus (bp)": "Position of the first marked locus (mm10, 1-based)", "Last marked locus (bp)": "Position of the last marked locus",
        "Outer bound, start (bp)": "Neighboring informative unmarked locus before the run (0 at the chromosome start)", "Outer bound, end (bp)": "Neighboring informative unmarked locus after the run (or the chromosome end)",
        "Informative loci (n)": "Informative loci from the first to the last marked locus", "Marked loci (n)": "Loci at which an animal of the line carried the other allele at 30% of reads or more",
        "Segment (3 or more marked loci)": "yes for runs of three or more marked loci (segments), no for isolated loci",
        "Homozygous in all four animals of the line": "yes when every animal of the line was typed in the run and homozygous",
        "Status (sites)": "Per animal (12 columns): median allele fraction over the informative sites typed in the animal inside the run, hom (0.8 or more), het (0.3 to 0.8), ref (below 0.1), ? (0.1 to 0.3, uncertain); number of sites in parentheses; not typed when the animal has no typed site. As the status is a median over the sites of the run, a run marked at one site can show ref in every animal",
        "Share of marked sites carried by C57BL/10J": "Fraction of the line's marked sites in the run at which the Mouse Genomes Project C57BL/10J genome carries the allele",
        "Share carried by C57BL/6NJ": "The same for C57BL/6NJ", "Share carried by 129S5SvEvBrd": "The same for 129S5SvEvBrd (the closest strain in the release to the 129S/SvEv embryonic stem cells of mdx52)",
        "MGP strains carrying every marked site (n)": "Number of the 36 Mouse Genomes Project strains carrying the allele at every marked site of the run",
        "Protein-coding genes in the inner span (n)": "Protein-coding genes (GENCODE vM23) overlapping the inner span", "136 genes in the inner span": "Genes of the 136 cell-wise genes overlapping the inner span"},
    "136 genes and segments": {"Gene": "Gene of the 136 cell-wise genes", "Direction at the Dp140-loss step": "Lower or higher in mdx52 than in mdx23",
        "Chromosome": "Chromosome (mm10)", "Start (Mb)": "Gene start (GENCODE vM23)", "End (Mb)": "Gene end",
        "Segment containing the gene": "Segment of three or more marked loci whose inner span overlaps the gene (line, site list, span, homozygous in all four animals)",
        "Marked loci within 3 Mb (line: n)": "Marked loci of each line within 3 Mb of the gene body",
        "Mean log2 CPM": "Wild type, mdx23 and mdx52 (three columns): mean over the four animals of log2(1 + counts per million) in the PN_L6_Htr2c pseudo-bulk",
        "Line apart from wild type": "The line whose mean differs more from the wild-type mean",
        "Status": "no line-specific locus within 3 Mb; only loci of the other line nearby; follows the line (a typed non-carrier of the line apart from wild type differs from wild type in the same direction by at least half of the line's mean difference); undetermined (the line apart from wild type carries non-C57BL/6J alleles nearby and no typed non-carrier of that line stands apart)",
        "Carriers and non-carriers": "Animals of the line apart from wild type carrying the non-C57BL/6J allele nearby, typed non-carriers, and the non-carriers that stand apart",
        "log2 CPM": "Per animal (12 columns): log2(1 + counts per million) in the PN_L6_Htr2c pseudo-bulk"},
    "Segment cis test": {"Segment (inner span)": "Segment of three or more marked loci homozygous in all four animals of one line, and the region around Dmd carried by both lines",
        "Carrier": "Line carrying the segment", "Description": "Strain type and number of marked loci", "Contrast": "Contrast of the all-nuclei per-animal pseudo-bulk DESeq2 analysis (12 animals)",
        "Role": "Whether the carrier line is in the contrast, or neither group carries the segment (control)",
        "Genes tested (n)": "Genes of the DESeq2 analysis with an adjusted p whose body overlaps the inner span", "Significant genes (n)": "Of these, genes with Benjamini-Hochberg adjusted p below 0.05",
        "Expected (n)": "Genes tested times the genome-wide share of significant genes in the contrast", "Binomial p (one-sided)": "Binomial test of an excess of significant genes in the segment",
        "Significant genes": "The significant genes"},
    "Class tests without segments": {"Gene universe": "All 7,687 expressed genes (the values reported in the manuscript), or the 4,744 left after removing the segment genes",
        "Contrast": "Genotype contrast of the PN_L6_Htr2c per-animal pseudo-bulk", "Class": "Gene class (MGI strict one-to-one orthologs; unmapped genes kept in the universe)",
        "Genes in the universe (n)": "Expressed genes in the universe", "Class genes (n)": "Class genes in the universe",
        "Mean statistic, class": "Mean DESeq2 Wald statistic of the class genes (positive, lower in the genotype lacking more isoforms)", "Mean statistic, rest": "Mean statistic of the other genes of the universe",
        "Class minus rest": "Difference of the two means", "Rank-sum p (two-sided)": "Wilcoxon rank-sum test of the class against the other genes of the universe",
        "Matched shift": "Mean statistic of the class minus that of expression-matched random genes (20 baseMean bins), averaged over 20,000 draws",
        "Matched p (one-sided empirical)": "Share of draws at or beyond zero"}}
UNIT = {"Background per animal": "Animal", "Background segments": "Run of marked loci of one line",
        "136 genes and segments": "Gene", "Segment cis test": "Gene within a segment", "Class tests without segments": "Gene (class against the other genes of the universe)"}
SHEETDESC = {
    "Background per animal": "Per animal, the variant sites typed from its own sci-RNA-seq3 reads and the sites carrying the C57BL/10J or the C57BL/6NJ allele.",
    "Background segments": "Runs of loci at which animals of one line carried a non-C57BL/6J allele that no wild-type animal carried, with the genotype of each animal and the Mouse Genomes Project strains that carry the alleles.",
    "136 genes and segments": "Each of the 136 cell-wise genes against the runs, with its expression per animal in PN_L6_Htr2c.",
    "Segment cis test": "Excess of differentially expressed genes inside the segments carried by all four animals of one line, against the genome-wide share.",
    "Class tests without segments": "The class-level tests of the gene-set analysis with all expressed genes and with the genes in or near the runs removed."}
NOTES = [
    ("Background per animal", "Alleles were counted in each animal's reads (nuclei tagged with their animal) with bcftools mpileup v1.13 (mapping quality 255, base quality 20 or more) at the 354,472 single-nucleotide variant positions at which C57BL/10J or C57BL/6NJ differs from the C57BL/6J reference in the Mouse Genomes Project release REL-1505 (PASS, homozygous calls). A site was typed in an animal at four reads or more."),
    ("Background per animal", "The purchased C57BL/6J wild-type mice give the background rate of homozygous non-reference calls (0.05% to 0.11% of their typed C57BL/10J sites)."),
    ("Background segments", "A site was informative for a line when at least one wild-type animal and one animal of the line were typed and every typed wild-type animal carried the reference allele (below 0.1). Sites within 1 kb were merged into one locus. Runs were broken by two consecutive informative unmarked loci."),
    ("Background segments", "Outer bounds widen where informative sites are sparse, so the inner span is the supported extent. Genotyping covers expressed genes only. Of the 44 5-Mb bins holding 200 or more C57BL/10J sites, 39 had three or more sites each typed in at least two animals of every group."),
    ("136 genes and segments", "A background segment can produce the 136-gene call only when the line apart from wild type carries the non-C57BL/6J allele at or near the gene. Carriers are animals with an allele fraction of 0.3 or more at a marked site within 3 Mb, or hom or het in the segment containing the gene. Typed non-carriers are animals below 0.1 at every typed marked site, or ref in that segment."),
    ("Segment cis test", "The test checks that a cis effect of a background segment is detectable. The segment around Dmd is listed for completeness and holds one tested gene."),
    ("Class tests without segments", "Removed: genes overlapping the outer bounds of any run (segments and isolated loci), genes within 3 Mb of any of the 517 line-specific sites, and genes between 78 and 92 Mb on chromosome X, 2,943 of the 7,687 expressed genes in all. Section A of the class-level tests otherwise unchanged (seed 5)."),
]
ABBREV_ADD = "CPM, counts per million; MGI, Mouse Genome Informatics; MGP, Mouse Genomes Project; NDD, neurodevelopmental disorder; SFARI, Simons Foundation Autism Research Initiative; WT, wild type"


def add_background():
    path = f"{OUTDIR}/Supplementary_Data_3.xlsx"
    wb = openpyxl.load_workbook(path)
    data = sheets()
    wrap = Alignment(wrap_text=True, vertical="top")
    for name, df in data:
        assert name not in wb.sheetnames and len(name) <= 31, name
        ws = wb.create_sheet(name)
        ws.append(list(df.columns))
        for row in df.itertuples(index=False, name=None):
            out = []
            for v in row:
                if isinstance(v, (bool, np.bool_)):
                    out.append("yes" if v else "no")
                elif isinstance(v, (np.integer,)):
                    out.append(int(v))
                elif isinstance(v, (float, np.floating)):
                    out.append(None if np.isnan(v) else float(v))
                elif isinstance(v, str):
                    out.append(v if v != "" else None)
                else:
                    out.append(v)
            ws.append(out)
        for j, c in enumerate(df.columns, start=1):
            ws.column_dimensions[openpyxl.utils.get_column_letter(j)].width = max(12, min(45, len(str(c)) * 0.6 + 6))
        ws.freeze_panes = "A2"
    # README: insert the new rows into their sections
    R = wb["README"]
    rows = [list(r) for r in R.iter_rows(values_only=True)]
    head, body = rows[0], rows[1:]
    order = ["Title", "Sheet", "Rows", "Column", "Independent unit", "Abbreviations", "Note"]
    new = {k: [] for k in order}
    for name, df in data:
        new["Sheet"].append(["Sheet", name, SHEETDESC[name]])
        new["Rows"].append(["Rows", name, str(len(df))])
        for c in df.columns:
            key = next((k for k in COLDESC[name] if c == k or (k in ("Status (sites)", "log2 CPM", "Mean log2 CPM") and k.split(" (")[0].lower() in c.lower())), None)
            assert key, (name, c)
            if key in ("Status (sites)", "log2 CPM", "Mean log2 CPM"):
                label = {"Status (sites)": f"{name}: Status per animal (sites)", "log2 CPM": f"{name}: log2 CPM per animal", "Mean log2 CPM": f"{name}: Mean log2 CPM per genotype"}[key]
                if any(r[1] == label for r in new["Column"]):
                    continue
                new["Column"].append(["Column", label, COLDESC[name][key]])
            else:
                new["Column"].append(["Column", f"{name}: {c}", COLDESC[name][key]])
        new["Independent unit"].append(["Independent unit", name, UNIT[name]])
    cnt = {}
    for sheet, text in NOTES:
        cnt[sheet] = cnt.get(sheet, 0) + 1
        new["Note"].append(["Note", f"{sheet}: {cnt[sheet]}", text])
    out = [head]
    for sec in order:
        part = [r for r in body if r and r[0] == sec]
        if sec == "Title":
            part = [[r[0], r[1], r[2] + "; genetic background of the 12 animals from their sequencing reads"] for r in part]
        if sec == "Abbreviations":   # merged and kept in alphabetical order
            part = [[r[0], r[1], "; ".join(sorted(set(r[2].rstrip(".").split("; ") + ABBREV_ADD.split("; ")), key=str.lower)) + "."] for r in part]
        if sec == "Note":
            named = [r for r in part if not str(r[1]).isdigit()]; numbered = [r for r in part if str(r[1]).isdigit()]
            part = named + new["Note"] + numbered
        else:
            part = part + new[sec]
        out += part
    assert len(out) == len(rows) + sum(len(v) for v in new.values()), "README rows lost"
    R.delete_rows(1, R.max_row)
    for r in out:
        R.append(r)
    for row in R.iter_rows():
        for c in row:
            c.alignment = wrap
    wb.save(path)
    sha = hashlib.sha256(open(path, "rb").read()).hexdigest()
    for e in MAN["files"]:
        if e.get("key") == 3:
            e["status"] = "carried over from v3 (cell-type sheets identical); README notes appended in v4; five genetic background sheets added on 2026-10-15 (sd4_i, edits R14)"
            e["sha256"] = sha
            e["v4_background_sheets"] = {name: len(df) for name, df in data}
            e["sheets"] = list(e.get("sheets", [])) + [dict(name=name, n_rows=len(df), added="2026-10-15 (sd4_i, R14)") for name, df in data]
    print("Supplementary_Data_3.xlsx: background sheets added:", {name: len(df) for name, df in data})
