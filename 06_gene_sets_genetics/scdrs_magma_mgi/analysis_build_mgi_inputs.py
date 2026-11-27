#!/usr/bin/env python3
"""Build the scDRS and MAGMA inputs from the MGI strict one-to-one ortholog map.

Author decision 2026-09-24: scDRS and MAGMA are rerun with the MGI strict 1:1
human-mouse orthology that the other gene-set analyses moved to, replacing the
mygene.info HomoloGene first-hit map of 2026-06-12 (build_ortho.py in
server_analysis_2026-06-19/B1_scDRS_MAGMA) and the uppercase-symbol map of the
136-gene MAGMA set (magma_136.sh).

Ortholog map
  orthology_map.tsv from DMD-research/Analysis/2026-09-24_mgi_strict_orthology
  (analysis_00_orthology_map.py). One row per gene of the TL0234 count matrix,
  i.e. per var name of tl0234.h5ad, in the same order. The strict_human_* columns
  are filled only when the MGI homology class holds exactly one mouse and one
  human gene and that human gene (by HGNC ID) sits in no other class, so each
  pair is unique in both directions. Only these columns are used here.

What is built
  1. asd_zscore_mouse_mgi.tsv  the MAGMA gene z statistic (asd_gene.genes.out,
     ZSTAT) assigned to the h5ad gene whose strict ortholog has that human
     Entrez ID. Same format as the old asd_zscore_mouse.tsv (GENE, ASD), whose
     15,252 genes were likewise all h5ad var names, so only the map changes.
  2. dp140_136_mgi.set, dp140_136_dirs_mgi.set  the cell-wise 136-gene DP140
     signature (113 Down, 23 Up) as human Entrez IDs of the strict orthologs,
     kept if the ID is in NCBI37.3.gene.loc (the annotation MAGMA was run on).
  3. mapping_summary.json and mapping tables recording every count.

The join to MAGMA is on Entrez ID, because MAGMA's genes are NCBI37.3 Entrez IDs.
A second route through the HGNC ID (MAGMA Entrez -> HGNC complete set -> strict
HGNC ID) is computed only as a cross-check and reported; it is not used.

Standard library only, so it runs in the scdrs conda env or any python3.
"""
import argparse, collections, csv, hashlib, json, math, os, sys


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def one_sided_p(z):
    """MAGMA gene P is the upper tail of ZSTAT."""
    return 0.5 * math.erfc(z / math.sqrt(2.0))


def read_magma(path):
    rows = []
    with open(path) as fh:
        head = fh.readline().split()
        iG, iZ, iP = head.index("GENE"), head.index("ZSTAT"), head.index("P")
        for line in fh:
            p = line.split()
            if p:
                rows.append((p[iG], p[iZ], float(p[iZ]), float(p[iP])))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--map", required=True, help="orthology_map.tsv")
    ap.add_argument("--magma-genes", required=True, help="asd_gene.genes.out")
    ap.add_argument("--h5ad-genes", required=True, help="genes.txt, the var names of tl0234.h5ad")
    ap.add_argument("--gene-loc", required=True, help="NCBI37.3.gene.loc")
    ap.add_argument("--set136", required=True, help="F3_v5_DP140_effect_136.csv")
    ap.add_argument("--hgnc", default=None, help="hgnc_complete_set.txt (cross-check only)")
    ap.add_argument("--old-zscore", default=None, help="old asd_zscore_mouse.tsv (comparison only)")
    ap.add_argument("--old-set", default=None, help="old dp140_136.set (comparison only)")
    ap.add_argument("--n-top", type=int, default=500)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    S = collections.OrderedDict()
    S["inputs"] = {k: dict(path=os.path.abspath(v), md5=md5(v)) for k, v in
                   dict(map=a.map, magma_genes=a.magma_genes, h5ad_genes=a.h5ad_genes, gene_loc=a.gene_loc,
                        set136=a.set136, hgnc=a.hgnc, old_zscore=a.old_zscore, old_set=a.old_set).items() if v}

    # ---- ortholog map: strict rows, checked unique in both directions ----
    with open(a.map) as fh:
        M = list(csv.DictReader(fh, delimiter="\t"))
    genes_map = [r["gene"] for r in M]
    h5ad = [l.strip() for l in open(a.h5ad_genes) if l.strip()]
    assert genes_map == h5ad, "orthology_map.tsv genes are not the h5ad var names in order"
    strict = [r for r in M if r["strict_human_entrez"]]
    ez2mouse = {}
    for r in strict:
        assert r["strict_human_entrez"] not in ez2mouse, "strict map not unique on the human side: " + r["strict_human_entrez"]
        ez2mouse[r["strict_human_entrez"]] = r["gene"]
    hgnc2mouse = {r["strict_human_hgnc"]: r["gene"] for r in strict}
    assert len(hgnc2mouse) == len(strict), "strict map not unique on HGNC ID"
    mouse2row = {r["gene"]: r for r in M}
    S["map"] = dict(h5ad_genes=len(h5ad), strict_1to1_h5ad_genes=len(strict))

    # ---- MAGMA gene z -> mouse ----
    mg = read_magma(a.magma_genes)
    magma_ids = {g for g, _, _, _ in mg}
    mapped = [(ez2mouse[g], g, zs, z, p) for g, zs, z, p in mg if g in ez2mouse]
    S["magma_to_mouse"] = dict(magma_genes=len(mg), mapped_strict_entrez=len(mapped),
                               strict_pairs_absent_from_magma=len(strict) - len(mapped))
    if a.hgnc:
        with open(a.hgnc) as fh:
            H = list(csv.DictReader(fh, delimiter="\t"))
        ez2hgnc = {r["entrez_id"]: r["hgnc_id"] for r in H if r.get("entrez_id")}
        via_hgnc = {g: hgnc2mouse[ez2hgnc[g]] for g in magma_ids if g in ez2hgnc and ez2hgnc[g] in hgnc2mouse}
        via_ez = {g: m for m, g, _, _, _ in mapped}
        S["magma_to_mouse"]["crosscheck_via_hgnc_id"] = dict(
            mapped=len(via_hgnc),
            same_mouse_gene_as_entrez_route=sum(1 for g in via_ez if via_hgnc.get(g) == via_ez[g]),
            entrez_route_only=sorted(set(via_ez) - set(via_hgnc)),
            hgnc_route_only=sorted(set(via_hgnc) - set(via_ez)),
            different_mouse_gene=sorted(g for g in via_ez if g in via_hgnc and via_hgnc[g] != via_ez[g]))
    out_z = os.path.join(a.outdir, "asd_zscore_mouse_mgi.tsv")
    with open(out_z, "w") as o:          # MAGMA file order, as the old file
        o.write("GENE\tASD\n")
        for m, g, zs, z, p in mapped:
            o.write(f"{m}\t{zs}\n")
    with open(os.path.join(a.outdir, "asd_zscore_mouse_mgi_map.tsv"), "w") as o:
        o.write("mouse_gene\tmgi_id\tresolution\thuman_entrez\thuman_hgnc\thuman_symbol\tZSTAT\tP\n")
        for m, g, zs, z, p in mapped:
            r = mouse2row[m]
            o.write(f"{m}\t{r['mgi_id']}\t{r['resolution']}\t{g}\t{r['strict_human_hgnc']}\t{r['strict_human_symbol']}\t{zs}\t{p}\n")

    # ---- the top-N gene set that munge-gs will take (largest z = smallest P) ----
    N = a.n_top
    hum_rank = sorted(mg, key=lambda t: -t[2])
    top_h = hum_rank[:N]
    new_rank = sorted(mapped, key=lambda t: -t[3])
    top_new = new_rank[:N]
    T = dict(n_top=N,
             human_top_by_magma=dict(max_P=max(t[3] for t in top_h),
                                     mapped_strict=sum(1 for t in top_h if t[0] in ez2mouse)),
             after_mapping=dict(n=len(top_new), max_P=max(t[4] for t in top_new), min_z=min(t[3] for t in top_new),
                                human_rank_of_last=1 + [t[0] for t in hum_rank].index(top_new[-1][1])))
    if a.old_zscore:
        with open(a.old_zscore) as fh:
            next(fh)
            old = [(l.split("\t")[0], float(l.split("\t")[1])) for l in fh if l.strip()]
        old_top = sorted(old, key=lambda t: -t[1])[:N]
        new_set = {t[0] for t in top_new}
        old_set = {t[0] for t in old_top}
        T["old_map"] = dict(zscore_genes=len(old), top_max_P=one_sided_p(min(t[1] for t in old_top)),
                            top_overlap_with_new=len(new_set & old_set),
                            only_new=len(new_set - old_set), only_old=len(old_set - new_set))
        S["magma_to_mouse"]["old_map_zscore_genes"] = len(old)
    S["top_set"] = T

    # ---- 136-gene MAGMA set by strict Entrez ----
    loc_ez, loc_sym2ez = set(), {}
    for line in open(a.gene_loc):
        p = line.split()
        if len(p) >= 6:
            loc_ez.add(p[0])
            loc_sym2ez[p[5].upper()] = p[0]
    with open(a.set136) as fh:
        F = [r for r in csv.DictReader(fh) if r["dp140_effect"] in ("DP140_loss_Down", "DP140_loss_Up")]
    rows136, sets = [], {"DP140_loss_136": [], "DP140_Down_113": [], "DP140_Up_23": []}
    for r in F:
        g = r["gene"]
        m = mouse2row.get(g)
        ez = m["strict_human_entrez"] if m else ""
        use = bool(ez) and ez in loc_ez
        old_ez = loc_sym2ez.get(g.upper(), "")          # the 2026-06-16 uppercase route
        rows136.append(dict(gene=g, direction=r["dp140_effect"], in_map=bool(m),
                            resolution=(m["resolution"] if m else ""), strict_human_symbol=(m["strict_human_symbol"] if m else ""),
                            strict_human_entrez=ez, in_gene_loc=use, in_magma_genes=bool(ez) and ez in magma_ids,
                            uppercase_route_entrez=old_ez,
                            status=("used" if use else "no strict 1:1 ortholog" if not ez else "ortholog Entrez not in NCBI37.3")))
        if use:
            sets["DP140_loss_136"].append(ez)
            sets["DP140_Down_113" if r["dp140_effect"] == "DP140_loss_Down" else "DP140_Up_23"].append(ez)
    with open(os.path.join(a.outdir, "dp140_136_mgi.set"), "w") as o:
        o.write("DP140_loss_136 " + " ".join(sets["DP140_loss_136"]) + "\n")
    with open(os.path.join(a.outdir, "dp140_136_dirs_mgi.set"), "w") as o:
        o.write("DP140_Down_113 " + " ".join(sets["DP140_Down_113"]) + "\n")
        o.write("DP140_Up_23 " + " ".join(sets["DP140_Up_23"]) + "\n")
    with open(os.path.join(a.outdir, "dp140_136_mapping.tsv"), "w") as o:
        w = csv.DictWriter(o, fieldnames=list(rows136[0]), delimiter="\t")
        w.writeheader(); w.writerows(rows136)
    n_dir = collections.Counter(r["direction"] for r in rows136)
    S136 = dict(n_genes=len(rows136), n_down=n_dir["DP140_loss_Down"], n_up=n_dir["DP140_loss_Up"],
                strict_entrez_in_gene_loc=len(sets["DP140_loss_136"]),
                strict_entrez_in_magma_genes=sum(r["in_magma_genes"] for r in rows136),
                down_in_gene_loc=len(sets["DP140_Down_113"]), up_in_gene_loc=len(sets["DP140_Up_23"]),
                not_used={r["gene"]: r["status"] for r in rows136 if not r["in_gene_loc"]},
                uppercase_route_in_gene_loc=sum(1 for r in rows136 if r["uppercase_route_entrez"]),
                changed_entrez_vs_uppercase=sorted(r["gene"] for r in rows136 if r["in_gene_loc"]
                                                   and r["uppercase_route_entrez"] and r["uppercase_route_entrez"] != r["strict_human_entrez"]))
    if a.old_set:
        old_ids = set(open(a.old_set).read().split()[1:])
        S136["old_set_ids"] = len(old_ids)
        S136["added_vs_old_set"] = sorted(r["gene"] for r in rows136 if r["in_gene_loc"] and r["strict_human_entrez"] not in old_ids)
        S136["dropped_vs_old_set"] = sorted(r["gene"] for r in rows136 if r["uppercase_route_entrez"] in old_ids and not r["in_gene_loc"])
    S["set136"] = S136

    json.dump(S, open(os.path.join(a.outdir, "mapping_summary.json"), "w"), indent=2)
    print(json.dumps(S, indent=2))
    assert len(mapped) > 10000 and S136["strict_entrez_in_gene_loc"] > 120, "mapping counts implausibly low"


if __name__ == "__main__":
    sys.exit(main())
