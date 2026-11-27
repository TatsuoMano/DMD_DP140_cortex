"""Site list for the read-based genotyping (2026-10-15): SNPs at which C57BL/10J or C57BL/6NJ differs from the C57BL/6J
reference (GRCm38/mm10), from the Mouse Genomes Project REL-1505 strain VCFs (PASS, biallelic single-nucleotide, homozygous
alternative, FI=1). The strain VCFs are downloaded once to ~/Library/Caches/mgp_rel1505/ from
ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-1505-SNPs_Indels/strain_specific_vcfs/<strain>.mgp.v5.snps.dbSNP142.vcf.gz.
Outputs: results/sites_B10_6NJ.tsv (chr, pos, ref, alt, strain; 349,702 C57BL/10J and 14,507 C57BL/6NJ rows, 9,737 positions
in both) and results/sites_positions.tsv (unique positions for bcftools mpileup -R, copied to the server folder)."""
import gzip, os, subprocess
H = os.path.dirname(os.path.abspath(__file__)); R = f"{H}/results"
C = os.path.expanduser("~/Library/Caches/mgp_rel1505")
URL = "https://ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-1505-SNPs_Indels/strain_specific_vcfs"
os.makedirs(C, exist_ok=True)
n = {}
with open(f"{R}/sites_B10_6NJ.tsv", "w") as out:
    for strain in ("C57BL_10J", "C57BL_6NJ"):
        f = f"{C}/{strain}.mgp.v5.snps.dbSNP142.vcf.gz"
        if not os.path.exists(f):
            subprocess.run(["curl", "-sSf", "-o", f, f"{URL}/{strain}.mgp.v5.snps.dbSNP142.vcf.gz"], check=True)
        k = 0
        with gzip.open(f, "rt") as fh:
            for line in fh:
                if line[0] == "#":
                    continue
                c = line.rstrip("\n").split("\t")
                if c[6] != "PASS" or len(c[3]) != 1 or len(c[4]) != 1:
                    continue
                d = dict(zip(c[8].split(":"), c[9].split(":")))
                if d.get("GT") != "1/1" or d.get("FI", "1") != "1":
                    continue
                out.write(f"chr{c[0]}\t{c[1]}\t{c[3]}\t{c[4]}\t{strain}\n"); k += 1
        n[strain] = k
print(n)
pos = sorted({tuple(l.split("\t")[:2]) for l in open(f"{R}/sites_B10_6NJ.tsv")}, key=lambda x: (x[0], int(x[1])))
with open(f"{R}/sites_positions.tsv", "w") as o:
    for c, p in pos:
        o.write(f"{c}\t{p}\n")
print(len(pos), "positions")
