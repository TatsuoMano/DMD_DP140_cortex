# SysNDD Definitive as a sixth gene class (sensitivity analysis, 2026-11-04)

The decision to run this analysis and its definition were fixed before any result was seen (author decision 2026-11-04). Script: `analysis_sysndd_class_tests.py` (python 3.13.12, numpy 2.4.3, pandas 3.0.1, scipy 1.17.1). Run time 59 s (`results/run_log.txt`, with input SHA256 values).

## Method as implemented

The SysNDD Definitive set (1,838 HGNC IDs; SysNDD panel browse, max_category = Definitive, database update 2026-09-01, retrieved 2026-11-04; `Analysis/2026-04-27_results_inventory/public_gene_lists/SysNDD/`) was joined on HGNC ID to the mouse genes through the MGI strict one-to-one orthology map of the rerun (`orthology_map.tsv`, column `strict_human_hgnc`), with genes lacking an ortholog kept in the universe as non-members (mode strict_keepU, the manuscript's primary mapping). The universe was the genes with pseudo-bulk baseMean >= 5 in `01_DESeq2_PB_mdx23_vs_mdx52.csv` of the rerun mirror (7,384 genes; all of them are also in the cell-wise tables, so both rankings use the same 7,384 genes), and 1,254 SysNDD genes fell in it. On the animal-level ranking the statistic was the signed pseudo-bulk DESeq2 Wald statistic of each of the three contrasts, the rank-sum p was the two-sided Mann-Whitney p of members against non-members, and the matched shift was the mean over 20,000 draws of the member mean minus the mean of random non-members drawn within 20 baseMean quantile bins (section A of `analysis_02_class_tests.py`, `matched_diffs` copied unchanged). On the cell-wise ranking (setting "main" of `analysis_G2_cellwise_class_tests.py`) the statistic was z = sign x Phi^-1(1 - p/2) of the nucleus-level Wilcoxon p, matching was within 20 quantile bins of the detection rate (pct.1 + pct.2)/2, and 20,000 null means were drawn with the copied `null_means` sampler. In both rankings a positive shift means lower expression in the mutant of interest (mdx52 at the Dp140-loss step), and the matched p is one-sided in the direction of the observed shift, (count beyond the observed value + 1)/(20,000 + 1). The seed was `np.random.default_rng(20261104)`, one generator per ranking, consumed in the order contrasts x (SysNDD_def, GENCC, SFARI). The gene-set construction for GENCC, SFARI and G2P DD was copied from `analysis_01_reference_sets.py`. No multiplicity adjustment with the five manuscript classes was applied.

## Reproduction control (GENCC and SFARI through the same code)

This run (seed 20261104) against the saved strict_keepU values (animal-level: `class_tests_A_matched_draws20000.tsv`, seed 5; cell-wise: `G2_class_tests_main_summary.tsv`, seeds [20260929, 1, contrast, class]). n and rank-sum p are equal to full precision in all 12 rows. Matched shift and p differ only by Monte Carlo error (largest |difference|/SE of the difference: 1.66 for the shift, 2.08 for p; criterion |z| < 4). In addition, the copied code run with the original seeds reproduced all 18 saved matched shifts and p values (12 animal-level rows over the four original classes in their original order, 6 cell-wise rows) to 1e-12 (`results/reproduction_exact_seed_port.tsv`).

| Ranking | Contrast | Set | n (this / saved) | Rank-sum p (this / saved) | Matched shift (this / saved) | MC SE shift | Matched p (this / saved) | MC SE p |
|---|---|---|---|---|---|---|---|---|
| animal-level | mdx23_vs_WT (DP427 loss) | GENCC | 945 / 945 | 0.980209 / 0.980209 | −0.0308 / −0.0309 | 0.0002 | 0.1344 / 0.1329 | 0.0024 |
| animal-level | mdx23_vs_WT (DP427 loss) | SFARI | 657 / 657 | 0.398669 / 0.398669 | 0.0246 / 0.0251 | 0.0002 | 0.2332 / 0.2298 | 0.0030 |
| animal-level | mdx52_vs_WT (DP427+DP140 loss) | GENCC | 945 / 945 | 0.00241923 / 0.00241923 | −0.0220 / −0.0220 | 0.0002 | 0.2622 / 0.2638 | 0.0031 |
| animal-level | mdx52_vs_WT (DP427+DP140 loss) | SFARI | 657 / 657 | 2.34358e−10 / 2.34358e−10 | 0.1042 / 0.1042 | 0.0003 | 0.0088 / 0.0083 | 0.0006 |
| animal-level | mdx23_vs_mdx52 (DP140 step) | GENCC | 945 / 945 | 0.000368648 / 0.000368648 | 0.0068 / 0.0069 | 0.0002 | 0.4115 / 0.4106 | 0.0035 |
| animal-level | mdx23_vs_mdx52 (DP140 step) | SFARI | 657 / 657 | 8.74823e−12 / 8.74823e−12 | 0.0787 / 0.0780 | 0.0003 | 0.0189 / 0.0188 | 0.0010 |
| cell-wise | Dp140-loss step (mdx23 vs mdx52) | GENCC | 945 / 945 | 0.0170416 / 0.0170416 | −0.0115 / −0.0111 | 0.0004 | 0.4146 / 0.4202 | 0.0035 |
| cell-wise | Dp140-loss step (mdx23 vs mdx52) | SFARI | 657 / 657 | 2.16638e−07 / 2.16638e−07 | 0.1424 / 0.1426 | 0.0005 | 0.0187 / 0.0205 | 0.0010 |
| cell-wise | Dp427-only step (mdx23 vs WT) | GENCC | 945 / 945 | 0.290192 / 0.290192 | −0.0061 / −0.0061 | 0.0004 | 0.4575 / 0.4554 | 0.0035 |
| cell-wise | Dp427-only step (mdx23 vs WT) | SFARI | 657 / 657 | 0.287004 / 0.287004 | −0.0054 / −0.0051 | 0.0005 | 0.4675 / 0.4728 | 0.0035 |
| cell-wise | mdx52 vs WT | GENCC | 945 / 945 | 0.0219915 / 0.0219915 | −0.0502 / −0.0490 | 0.0005 | 0.2526 / 0.2550 | 0.0031 |
| cell-wise | mdx52 vs WT | SFARI | 657 / 657 | 5.28673e−07 / 5.28673e−07 | 0.2035 / 0.2040 | 0.0007 | 0.0178 / 0.0153 | 0.0009 |

MC SE shift: SD of the 20,000 draws / sqrt(20,000) of this run. MC SE p: sqrt(p(1 − p)/20,000) at the saved p.

## SysNDD Definitive results

Universe 7,384 genes; 1,254 SysNDD Definitive members; 20,000 draws; seed 20261104 (`results/sysndd_class_tests.tsv`).

| Ranking | Contrast | n in universe | Rank-sum p | Matched shift | Matched p (one-sided) |
|---|---|---|---|---|---|
| animal-level | mdx23_vs_WT (DP427 loss) | 1,254 | 0.271 | 0.0060 | 0.401 |
| animal-level | mdx52_vs_WT (DP427+DP140 loss) | 1,254 | 0.042 | −0.0154 | 0.301 |
| animal-level | mdx23_vs_mdx52 (DP140 step) | 1,254 | 0.194 | −0.0207 | 0.213 |
| cell-wise | Dp140-loss step (mdx23 vs mdx52) | 1,254 | 0.664 | −0.0525 | 0.120 |
| cell-wise | Dp427-only step (mdx23 vs WT) | 1,254 | 0.197 | 0.0117 | 0.396 |
| cell-wise | mdx52 vs WT | 1,254 | 0.274 | −0.0581 | 0.170 |

Positive shift = lower in the mutant of interest. The matched p is one-sided in the direction of the observed shift, so for a negative shift it refers to an upward displacement.

## Overlap of SysNDD Definitive with GenCC NDD and G2P DD

Mouse genes of the universe whose strict ortholog is in each set (`results/overlap.tsv`; per-gene membership of the 125 genes in `results/overlap_125_genes.tsv`).

| Gene set | Universe (7,384; 7,096 with a strict ortholog) | 125 cell-wise genes (Supplementary Data 6; all 125 with a strict ortholog) |
|---|---|---|
| SysNDD Definitive | 1,254 | 26 |
| GenCC NDD | 945 | 29 |
| G2P DD | 1,419 | 30 |
| SysNDD and GenCC | 664 | 17 |
| SysNDD and G2P DD | 1,027 | 20 |
| GenCC and G2P DD | 655 | 18 |
| All three | 565 | 15 |
| Jaccard SysNDD, GenCC | 0.433 | 0.447 |
| Jaccard SysNDD, G2P DD | 0.624 | 0.556 |
| Jaccard GenCC, G2P DD | 0.383 | 0.439 |
| SysNDD only (in neither GenCC nor G2P DD) | 128 | 4 (Rap1gds1, Prkcg, Wls, Baiap2) |
| SysNDD, not GenCC | 590 | 9 (Kcnj6, Spred2, Rap1gds1, Herc1, Prkcg, Xylt1, Wls, Spred1, Baiap2) |

SysNDD members among the 125 genes: Hecw2, Gria1, Camk2a, Large1, Kcnj6, Hivep2, Tnr, Spred2, Grin2b, Rapgef2, Rap1gds1, Ntrk2, Herc1, Atp2b1, Meis2, Kcnq2, Myt1l, Dip2c, Prkcg, Rorb, Xylt1, Wls, Pbx1, Spred1, Gabbr2, Baiap2.

## Result

The SysNDD Definitive class (1,254 genes in the universe) did not shift downward at the Dp140-loss step on the cell-wise ranking (matched shift −0.053, one-sided p = 0.12 in the upward direction; rank-sum p = 0.66) or on the animal-level ranking (matched shift −0.021, p = 0.21; rank-sum p = 0.19). At the other two contrasts the matched shifts were between −0.058 and 0.012, with matched p from 0.17 to 0.40. In the same run SFARI shifted downward at the Dp140-loss step (cell-wise 0.142, p = 0.019; animal-level 0.079, p = 0.019) and GenCC NDD did not (cell-wise −0.011, p = 0.41; animal-level 0.007, p = 0.41), as in the saved manuscript values.
