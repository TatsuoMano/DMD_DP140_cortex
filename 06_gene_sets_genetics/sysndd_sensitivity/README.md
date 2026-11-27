# SysNDD Definitive gene list

- File: `sysndd_definitive_2026-11-04.tsv` (1,838 genes, one row per gene; columns category, inheritance, symbol, hgnc_id, entrez_id, ensembl_gene_id, ucsc_id, bed_hg19, bed_hg38)
- Source: SysNDD API, https://sysndd.dbmr.unibe.ch/api/panels/browse (default panel)
- Filter: max_category = Definitive (genes whose highest SysNDD category is Definitive)
- Retrieved: 2026-11-04
- Database last update (as reported by SysNDD): 2026-09-01
- SHA256: 89e3ef97f3554d55f974e87c6bd0bd7c4b38952c8312fc0c60def7c22d427ac0
- Citation: Popp B, et al. SysNDD. bioRxiv 2026. doi:10.64898/2026.09.29.755401
- Predecessor database: SysID, Kochinke K, et al. Systematic phenomics analysis deconvolutes genes mutated in intellectual disability into biologically coherent modules. Am J Hum Genet 2016.
- Used by: `Analysis/2026-11-04_sysndd_sensitivity/analysis_sysndd_class_tests.py` (joined on `hgnc_id`)
