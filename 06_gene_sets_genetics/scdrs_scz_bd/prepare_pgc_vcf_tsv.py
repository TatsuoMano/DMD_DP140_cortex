#!/usr/bin/env python3
"""PGC vcf.tsv.gz (PGC3 SCZ 2022, PGC3 BD 2021) -> MAGMA inputs.
   prepare_pgc_vcf_tsv.py <in.vcf.tsv.gz> <out.pval.txt> <out.snploc>
pval: SNP P N (N = NCAS + NCON per SNP; the header names differ between releases and are matched case-insensitively).
snploc: SNP CHR BP. Rows without an rs ID, without a numeric P, or with P outside (0, 1] are dropped and counted."""
import gzip, sys
src, out_p, out_loc = sys.argv[1:4]
want = {"id": ["ID", "SNP"], "chr": ["CHROM", "#CHROM", "CHR"], "pos": ["POS", "BP"], "p": ["PVAL", "P"], "ncas": ["NCAS", "NCA"], "ncon": ["NCON", "NCO"], "neff": ["NEFF", "NEFFDIV2"]}
n_in = n_out = n_bad = 0
with gzip.open(src, "rt") as fh, open(out_p, "w") as op, open(out_loc, "w") as ol:
    for line in fh:
        if line.startswith("##"): continue
        head = line.lstrip("#").rstrip("\n").split("\t"); break
    up = {h.upper(): i for i, h in enumerate(head)}
    col = {}
    for k, names in want.items():
        for nm in names:
            if nm.upper().lstrip("#") in up: col[k] = up[nm.upper().lstrip("#")]; break
    assert all(k in col for k in ("id", "chr", "pos", "p")), (head, col)
    use_n = "ncas" in col and "ncon" in col
    print("header:", head); print("columns used:", {k: head[v] for k, v in col.items()}, "| N per SNP from NCAS+NCON" if use_n else "| N: NEFF" if "neff" in col else "| N missing")
    op.write("SNP\tP\tN\n")
    for line in fh:
        n_in += 1; f = line.rstrip("\n").split("\t")
        try:
            snp = f[col["id"]]; p = float(f[col["p"]]); chrom = f[col["chr"]].replace("chr", ""); pos = int(float(f[col["pos"]]))
            n = (float(f[col["ncas"]]) + float(f[col["ncon"]])) if use_n else float(f[col["neff"]])
        except Exception:
            n_bad += 1; continue
        if not snp.startswith("rs") or not (0 < p <= 1) or n <= 0: n_bad += 1; continue
        op.write(f"{snp}\t{p:.6g}\t{int(round(n))}\n"); ol.write(f"{snp}\t{chrom}\t{pos}\n"); n_out += 1
print(f"rows in {n_in}, written {n_out}, dropped {n_bad}")
