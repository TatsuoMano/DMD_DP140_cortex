"""Probe ambiguities left unspecified by the manuscript's primer-matching rule."""
from audit_alignments import *
import pandas as pd

def candidates(seq,whitelist,neighbors):
    results=[]
    for orientation,s in enumerate((seq,seq.translate(COMPLEMENT)[::-1])):
        hit=edlib.align(PRIMER,s[:250],mode='HW',task='locations',k=5)
        if hit['editDistance']<0:continue
        for index,(start,end) in enumerate(hit['locations']):
            raw=s[end+1:end+17]
            edit=0 if raw in whitelist else 1 if len(neighbors.get(raw,()))==1 else -1
            if edit>=0:
                results.append(dict(barcode=raw if edit==0 else next(iter(neighbors[raw])),barcode_edit=edit,
                    primer_edit=hit['editDistance'],orientation=orientation,location_index=index,
                    offset30=s[end+31:end+47]))
    return results

def main():
    rows=[];counts=[]
    for donor in ('FCtx1','FCtx2'):
        p=DATA/('FCtx1_whitelist_authoritative.txt' if donor=='FCtx1' else 'FCtx2_barcode_celltype_assignments.txt')
        wl=dict(line.split()[:2] for line in p.read_text().splitlines());neighbors=defaultdict(set)
        for bc in wl:
            for i in range(16):
                for b in 'ACGT':
                    if b!=bc[i]:neighbors[bc[:i]+b+bc[i+1:]].add(bc)
        paths=[DATA/f'{donor}_PacBio.dmd.bam']+[DATA/f'SRR148087{x}.dmd.bam' for x in ((43,44,45) if donor=='FCtx1' else (46,47))]
        for p in paths:
            for a in pysam.AlignmentFile(p):
                if a.flag&2308:continue
                hits=cigar_features(a)
                cc=candidates(a.query_sequence or '',wl,neighbors)
                dataset=donor+('_PacBio' if 'PacBio' in p.name else '_Nanopore')
                for mode in ('exact','edit1'):
                    cand=[c for c in cc if c['barcode_edit']==0 or mode=='edit1']
                    # Require a unique barcode across all equally optimal primer endpoints
                    # in either orientation. Prefer an exact barcode if also Hamming-1 hits.
                    if mode=='edit1' and any(c['barcode_edit']==0 for c in cand):cand=[c for c in cand if c['barcode_edit']==0]
                    barcodes={c['barcode'] for c in cand}
                    if len(barcodes)!=1:continue
                    c=min(cand,key=lambda c:(c['barcode_edit'],c['primer_edit'],c['orientation'],c['location_index']))
                    rows.append(dict(dataset=dataset,bam=p.name,read=a.query_name,mode=mode,**c,**hits))
        print(donor,'done',flush=True)
    d=pd.DataFrame(rows);d.to_csv(OUT/'barcode_sensitivity_reads.csv.gz',index=False)
    for (ds,mode),s in d.groupby(['dataset','mode']):
        counts.append(dict(dataset=ds,mode=mode,assigned=len(s),nuclei=s.barcode.nunique(),dp140_reads=int(s.DP140_junc.sum()),dp140_nuclei=s[s.DP140_junc>0].barcode.nunique(),dp427_nuclei=s[s.DP427_junc>0].barcode.nunique()))
    pd.DataFrame(counts).to_csv(OUT/'barcode_sensitivity_summary.csv',index=False)
    print(pd.DataFrame(counts).to_string(index=False))
if __name__=='__main__':main()
