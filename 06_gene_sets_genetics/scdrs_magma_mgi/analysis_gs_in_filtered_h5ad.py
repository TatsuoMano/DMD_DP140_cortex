#!/usr/bin/env python3
"""How many genes of each scDRS gene set survive scDRS's own data filter.

compute-score with --flag-filter-data True keeps cells with >=250 genes and genes
detected in >=50 cells (scdrs 1.0.2), then intersects the gene set with the
remaining var names. The log reports n_gene=438 (MGI strict) and 439 (old map);
this recomputes both from the h5ad so the manuscript can say where the number
comes from (the filter, not the ortholog mapping).

Usage: analysis_gs_in_filtered_h5ad.py H5AD NEW.gs OLD_ZSCORE.tsv OUT.tsv
"""
import sys
import numpy as np
import anndata as ad
import scanpy as sc

h5ad, new_gs, old_z, out = sys.argv[1:5]
a = ad.read_h5ad(h5ad)
n0 = a.n_vars
sc.pp.filter_cells(a, min_genes=250)
sc.pp.filter_genes(a, min_cells=50)
kept = set(a.var_names)
print(f"h5ad {n0} genes; after scDRS filter n_cell={a.n_obs} n_gene={a.n_vars}")

new = [x.split(":")[0] for x in open(new_gs).read().splitlines()[1].split("\t")[1].split(",")]
rows = [l.split("\t") for l in open(old_z).read().splitlines()[1:]]
old = [g for g, _ in sorted(((g, float(z)) for g, z in rows), key=lambda t: -t[1])[:500]]
with open(out, "w") as fh:
    fh.write("set\tn_genes\tin_filtered_h5ad\tdropped_by_filter\n")
    for tag, gs in (("mgi_strict_top500", new), ("old_map_top500", old)):
        drop = sorted(g for g in gs if g not in kept)
        fh.write(f"{tag}\t{len(gs)}\t{len(gs) - len(drop)}\t{','.join(drop)}\n")
        print(f"{tag}: {len(gs)} genes, {len(gs) - len(drop)} in filtered data, {len(drop)} dropped")
