"""Origin of the non-C57BL/6J alleles and coverage of the read-based genotyping (2026-10-15).
1. C57BL/6N-specific alleles per animal: sites in the C57BL/6NJ list and not in the C57BL/10J list, at which every typed
   wild-type animal carries the reference allele (>=4 reads; alt >=0.8 homozygous, 0.3-0.8 heterozygous).
2. Strain match of the line-specific sites: every site where an animal of a line carries the other allele (>=0.3) and no typed
   wild-type animal does (<0.1) is looked up in the merged MGP REL-1505 SNP file (36 strains, remote tabix through pysam), and
   per run of results/snp_segments.tsv (its own site list; isolated loci included) the share of sites at which each strain carries the allele is reported.
3. Around Dmd (chrX 78-92 Mb): reads pooled per group at every site, with the strains carrying the allele.
4. Coverage: 5-Mb bins with >=200 C57BL/10J-vs-C57BL/6J sites (where C57BL/10 DNA would be visible), and the bins with >=3 sites
   typed in >=2 animals of every group."""
# --- retargeted copy (stage-3 B1, rerun/scripts/08_supplementary_data/make_supp_copies.py; edits in SUPP_EDITS.tsv) of Analysis/2026-10-15_mouse_substrain_check/analysis_snp_origin.py ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os
import numpy as np, pandas as pd, pysam
R = DR.mirror("2026-10-15_mouse_substrain_check/results")   # allele counts and runs of the mirror (L14, M14); outputs under the snp_ prefix of the mirror
MGP = "https://ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-1505-SNPs_Indels/mgp.v5.merged.snps_all.dbSNP142.vcf.gz"
s = pd.read_csv(DR.orig("2026-10-15_mouse_substrain_check/results/sites_B10_6NJ.tsv"), sep="\t", header=None, names=["chr", "pos", "ref", "alt", "strain"])
d = pd.read_csv(f"{R}/snp_allele_counts.tsv.gz", sep="\t")
t = d[d.depth >= 4].copy(); t["af"] = t.alt_reads / t.depth
# 1. 6N-specific alleles
b10 = set(zip(s[s.strain == "C57BL_10J"].chr, s[s.strain == "C57BL_10J"].pos))
six = s[(s.strain == "C57BL_6NJ")]; priv = {k for k in zip(six.chr, six.pos) if k not in b10}
u = t[(t.strain == "C57BL_6NJ").values & np.array([k in priv for k in zip(t.chr, t.pos)])]
wtmax = u[u.group == "WT"].groupby(["chr", "pos"]).af.max(); ok = set(wtmax[wtmax < 0.1].index)
u = u[np.array([k in ok for k in zip(u.chr, u.pos)], dtype=bool)]
n6 = u.groupby(["group", "animal"]).agg(typed=("pos", "size"), hom=("af", lambda x: int((x >= 0.8).sum())), het=("af", lambda x: int(((x >= 0.3) & (x < 0.8)).sum()))).reset_index()
n6.to_csv(f"{R}/snp_6N_specific_per_animal.tsv", sep="\t", index=False)
u[u.af >= 0.3].sort_values(["chr", "pos", "animal"])[["animal", "chr", "pos", "ref_reads", "alt_reads"]].to_csv(f"{R}/snp_6N_specific_carriers.tsv", sep="\t", index=False)
print("1. C57BL/6N-specific sites (6N-only, wild type reference)"); print(n6.to_string(index=False))
print(u[u.af >= 0.3].sort_values(["chr", "pos", "animal"])[["animal", "chr", "pos", "ref_reads", "alt_reads"]].to_string(index=False))
# 2. strain match per segment
v = pysam.VariantFile(MGP); S = list(v.header.samples)
wt = t[t.group == "WT"].groupby(["chr", "pos"]).af.agg(["max", "size"])
seg = pd.read_csv(f"{R}/snp_segments.tsv", sep="\t")
rows = []
LISTS = {"B10": ("C57BL_10J", "both"), "6N": ("C57BL_6NJ",)}
for r in seg.itertuples():   # each run against its own site list; runs of 1-2 loci (isolated sites) included
    x = t[t.strain.isin(LISTS[r.list]) & (t.group == r.line) & (t.chr == r.chr) & (t.pos >= r.first_site) & (t.pos <= r.last_site) & (t.af >= 0.3)]
    for p in sorted(set(x.pos)):
        k = (r.chr, p)
        if k not in wt.index or wt.loc[k, "max"] >= 0.1:
            continue
        for rec in v.fetch(r.chr.replace("chr", ""), p - 1, p):
            if rec.pos != p:
                continue
            carriers = {sm for sm in S if rec.samples[sm]["GT"] and rec.samples[sm]["GT"][0] not in (0, None)}
            rows.append(dict(list=r.list, line=r.line, segment=r.inner_Mb, n_loci=r.n_loci, pos=p, n_strains=len(carriers), **{sm: sm in carriers for sm in S}))
m = pd.DataFrame(rows)
show = ["C57BL_10J", "C57BL_6NJ", "129S5SvEvBrd", "129S1_SvImJ", "129P2_OlaHsd", "CBA_J", "C3H_HeJ", "DBA_2J", "BALB_cJ", "C58_J"]
agg = m.groupby(["list", "line", "segment", "n_loci"]).agg(sites=("pos", "size"), median_strains=("n_strains", "median"), **{c: (c, "mean") for c in show}).round(2)
agg["strains_with_every_site"] = m.groupby(["list", "line", "segment", "n_loci"]).apply(lambda g: ",".join(c for c in S if g[c].all()) if len(g) else "", include_groups=False)
agg.to_csv(f"{R}/snp_segment_strain_match.tsv", sep="\t")
pd.set_option("display.width", 300); pd.set_option("display.max_colwidth", 120)
print("\n2. share of the line's non-B6J sites at which each MGP strain carries the allele"); print(agg.to_string())
# 3. around Dmd: not run in this copy (snp_chrX_Dmd_region.tsv is used by no Supplementary Data sheet; it needs one remote MGP query per site)
# 4. coverage
b = s[s.strain == "C57BL_10J"].copy(); b["bin"] = b.pos // 5_000_000
dd = t[t.strain == "C57BL_10J"].copy(); dd["bin"] = dd.pos // 5_000_000
nb = b.groupby(["chr", "bin"]).size(); dense = nb[nb >= 200]
ty = {g: dd[dd.group == g].groupby(["chr", "bin", "pos"]).animal.nunique().loc[lambda x: x >= 2].reset_index().groupby(["chr", "bin"]).size() for g in ("WT", "mdx23", "mdx52")}
cov = pd.DataFrame([dict(chr=c, bin_Mb=bn * 5, sites=n, **{g: int(ty[g].get((c, bn), 0)) for g in ty}) for (c, bn), n in dense.items()])
cov["typed_all3"] = (cov.WT >= 3) & (cov.mdx23 >= 3) & (cov.mdx52 >= 3)
cov.to_csv(f"{R}/snp_coverage_dense_bins.tsv", sep="\t", index=False)
print(f"\n4. dense bins: {len(cov)} holding {int(cov.sites.sum())} of {len(b)} C57BL/10J sites; typed in all three groups: {int(cov.typed_all3.sum())}")
print(cov[~cov.typed_all3].to_string(index=False))
