"""Class-level tests with the genes of the non-C57BL/6J segments removed (2026-10-15).
Sensitivity analysis for the genetic background: section A of 2026-09-24_mgi_strict_orthology/analysis_02_class_tests.py
(per-animal pseudo-bulk DESeq2 Wald statistic in PN_L6_Htr2c; rank-sum test of each class against the other expressed genes,
and the expression-matched shift, 20 baseMean bins), run unchanged except that the expressed-gene universe loses every gene
that overlaps a segment found from the reads (results/snp_segments.tsv, outer bounds, which reach to the flanking informative
B6J sites and so are wide where sites are sparse), the chr13 region around Homer1, Pde8b and Iqgap2 (92-96.5 Mb, pooled
low-depth reads), and the region around Dmd (chrX 78-92 Mb). The full run is repeated alongside as the reference, with the
same seed and draws, so that the two differ only in the universe."""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os, sys, argparse
import pandas as pd
import drsets as DS   # retargeted (wave 2)
H = os.path.dirname(os.path.abspath(__file__)); R = DR.out("2026-10-15_mouse_substrain_check/results")   # L14 inputs and M14 outputs in the mirror
PUB = DR.orig("2026-10-15_mouse_substrain_check/results")   # public inputs of the same folder: sites_B10_6NJ.tsv (MGP REL-1505), gencode_vM23_genes.tsv
S = DR.script_dir("06_gene_sets_genetics/mgi_strict_orthology")   # the retargeted analysis_02 (its inputs are the mirror's)
sys.path.insert(0, S); os.chdir(S)
import analysis_02_class_tests as a02
ap = argparse.ArgumentParser(); ap.add_argument("--draws", type=int, default=20000); ap.add_argument("--mode", default="strict")
args = ap.parse_args()
genes = pd.read_csv(f"{PUB}/gencode_vM23_genes.tsv", sep="\t")
seg = pd.read_csv(f"{R}/snp_segments.tsv", sep="\t")
reg = [(r.chr, r.outer_start, r.outer_end, f"{r.line} {r.outer_Mb}") for r in seg.itertuples()]
reg += [("chr13", 92.0e6, 96.5e6, "mdx52 chr13 Homer1-Iqgap2 (pooled reads)"), ("chrX", 78.0e6, 92.0e6, "both, around Dmd")]
# and every gene within 3 Mb of any site where an animal of either line carries a non-B6J allele that no wild-type animal carries
d = pd.read_csv(f"{R}/snp_allele_counts.tsv.gz", sep="\t"); d = d[d.depth >= 4]; d = d.assign(af=d.alt_reads / d.depth)
wt = d[d.group == "WT"].groupby(["chr", "pos"]).af.max(); mu = d[d.group != "WT"].groupby(["chr", "pos"]).af.max()
lone = [k for k in mu[mu >= 0.3].index if k in wt.index and wt[k] < 0.1]
reg += [(c, p - 3e6, p + 3e6, "within 3 Mb of a line-specific site") for c, p in lone]
drop = set()
for c, a, b, lab in reg:
    drop |= set(genes[(genes.chr == c) & (genes.end >= a) & (genes.start <= b)].gene_name)
full = a02.EXPR5
removed = full & drop
print(f"universe before mapping: {len(full)} expressed genes; removed {len(removed)} in {len(reg)} regions ({len(lone)} line-specific sites)")
out = []
for label, uni in [("all expressed genes", full), ("segment genes removed", full - drop)]:
    a02.EXPR5 = uni
    A = a02.section_A(args.mode, draws=args.draws)
    A.insert(0, "universe_label", label); out.append(A)
a02.EXPR5 = full
A = pd.concat(out)
A["class_minus_rest"] = A.mean_stat_in - A.mean_stat_out
A.to_csv(f"{R}/class_tests_without_segments_{args.mode}_draws{args.draws}.tsv", sep="\t", index=False)
pd.DataFrame(sorted(removed), columns=["gene"]).to_csv(f"{R}/class_tests_removed_genes.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
cols = ["universe_label", "contrast", "set", "universe", "n_in", "class_minus_rest", "ranksum_p", "matched_shift", "matched_p"]
print(A[cols].to_string(index=False, float_format=lambda v: f"{v:.3g}"))
