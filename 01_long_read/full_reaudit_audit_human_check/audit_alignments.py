"""Independent DMD-locus audit. Run: PYTHONPATH=<deps dir> python3 audit_alignments.py

Uses only BAM SEQ/CIGAR, DMD.gtf, and the supplied barcode whitelists.
No published/derived isoform calls are consulted in this script.
Coordinates internally are 0-based, half-open. Junctions are CIGAR N edges.
"""
from pathlib import Path
from collections import Counter, defaultdict
import csv, gzip, json, re, hashlib, sys
import pysam, edlib

ROOT = Path(__file__).resolve().parent
DATA, OUT = ROOT/'data', ROOT/'audit_results'
OUT.mkdir(exist_ok=True)
PRIMER = 'CTACACGACGCTCTTCCGATCT'
COMPLEMENT = str.maketrans('ACGTN', 'TGCAN')
WINDOWS = {'DP140_win': (32155364,32155474), 'Dp71_win': (31266799,31266970),
           'DP427_win': (32155499,33341388), 'DMD_win': (31117221,33341388)}
TX = {'DP427':'NM_000109.4','DP140':'NM_004020.4','Dp71':'NM_004015.3'}
exons = defaultdict(dict)
for line in (DATA/'DMD.gtf').read_text().splitlines():
    a = line.split('\t')
    if a[2] == 'exon':
        tx = re.search(r'transcript_id "([^"]+)"',a[8])[1]
        en = int(re.search(r'exon_number "(\d+)"',a[8])[1])
        exons[tx][en] = (int(a[3])-1,int(a[4]))
JUNCTIONS = {iso:(exons[tx][2][1],exons[tx][1][0]) for iso,tx in TX.items()}

def recover(seq, whitelist, neighbors):
    """Best primer over both ends/orientations; first location on ties.
    Exact and unique Hamming-1 barcode outcomes are kept separately.
    No barcode-driven shifting of the primer boundary is performed.
    """
    best = None
    for orientation,s in enumerate((seq,seq.translate(COMPLEMENT)[::-1])):
        hit=edlib.align(PRIMER,s[:250],mode='HW',task='locations',k=5)
        if hit['editDistance'] < 0: continue
        end=hit['locations'][0][1]+1
        candidate=(hit['editDistance'],orientation,end,s)
        if best is None or candidate[:2]<best[:2]: best=candidate
    if best is None: return '',-1,-1,'','',0
    distance,orientation,end,s=best
    raw=s[end:end+16]; decoy=s[end+30:end+46]
    if raw in whitelist: return raw,0,distance,raw,decoy,orientation
    matches=neighbors.get(raw,())
    if len(matches)==1: return next(iter(matches)),1,distance,raw,decoy,orientation
    return '',(2 if len(matches)>1 else -1),distance,raw,decoy,orientation

def cigar_features(a):
    pos=a.reference_start; blocks=[]; gaps=[]; segments=[]; segment_start=pos
    for op,n in a.cigartuples or []:
        if op in (0,7,8): blocks.append((pos,pos+n));pos+=n
        elif op==2: pos+=n
        elif op==3:
            gaps.append((pos,pos+n));segments.append((segment_start,pos));pos+=n;segment_start=pos
    segments.append((segment_start,pos))
    hits={k:int(any(x<e and y>s for x,y in blocks)) for k,(s,e) in WINDOWS.items()}
    for iso,(left,right) in JUNCTIONS.items():
        hits[iso+'_junc']=int(any(abs(x-left)<=12 and abs(y-right)<=12 for x,y in gaps))
        hits[iso+'_junc_exact']=int((left,right) in gaps)
    # Diagnostic first-exon plus >100 bp of upstream and downstream genomic flanks
    s,e=exons[TX['DP140']][1]
    # Small sequencing deletions (D) do not interrupt an unspliced alignment.
    # Only splice skips (N) split these segments. Requiring one M block alone
    # would incorrectly classify noisy Nanopore readthrough as absent.
    hits['DP140_readthrough']=int(any(x<=s-100 and y>=e+100 for x,y in segments))
    hits['DMD_span']=int(a.reference_start<33341388 and a.reference_end>31117221)
    return hits

def main():
    inventory=[]; summary=[]
    feature_names=list(WINDOWS)+[x+y for x in TX for y in ('_junc','_junc_exact')]+['DP140_readthrough','DMD_span']
    fields=['dataset','bam','read','flag','start','end','mapq','cigar','barcode','barcode_edit',
            'primer_edit','raw_barcode','offset30_barcode','orientation']+feature_names
    with gzip.open(OUT/'alignment_evidence.csv.gz','wt') as handle:
        writer=csv.DictWriter(handle,fieldnames=fields);writer.writeheader()
        for donor in ('FCtx1','FCtx2'):
            p=DATA/('FCtx1_whitelist_authoritative.txt' if donor=='FCtx1' else 'FCtx2_barcode_celltype_assignments.txt')
            whitelist=dict(line.split()[:2] for line in p.read_text().splitlines())
            neighbors=defaultdict(set)
            for bc in whitelist:
                for i in range(16):
                    for base in 'ACGT':
                        if base!=bc[i]: neighbors[bc[:i]+base+bc[i+1:]].add(bc)
            for platform in ('PacBio','Nanopore'):
                paths=[DATA/f'{donor}_PacBio.dmd.bam'] if platform=='PacBio' else [DATA/f'SRR148087{x}.dmd.bam' for x in ((43,44,45) if donor=='FCtx1' else (46,47))]
                counts=Counter();nuclei=defaultdict(lambda:Counter()); assigned=defaultdict(set)
                for path in paths:
                    if not path.exists(): continue
                    bam=pysam.AlignmentFile(path)
                    inv=Counter()
                    for a in bam:
                        inv['records']+=1
                        if a.is_unmapped:inv['unmapped']+=1;continue
                        primary=not(a.is_secondary or a.is_supplementary)
                        inv['primary' if primary else 'nonprimary']+=1
                        bc,edit,pedit,raw,decoy,orientation=recover(a.query_sequence or '',whitelist,neighbors)
                        hits=cigar_features(a)
                        writer.writerow(dict(dataset=f'{donor}_{platform}',bam=path.name,read=a.query_name,
                            flag=a.flag,start=a.reference_start,end=a.reference_end,mapq=a.mapping_quality,
                            cigar=a.cigarstring,barcode=bc,barcode_edit=edit,primer_edit=pedit,
                            raw_barcode=raw,offset30_barcode=decoy,orientation=orientation,**hits))
                        if not primary:continue
                        counts['primary']+=1
                        counts['primer_found']+=int(pedit>=0)
                        counts['offset30_exact']+=int(decoy in whitelist)
                        counts['offset30_hamming1']+=int(decoy in neighbors)
                        for k,v in hits.items():counts['all_'+k]+=v
                        if edit==2:counts['ambiguous_hamming1']+=1
                        if not bc:continue
                        for mode in (['exact','edit1'] if edit==0 else ['edit1']):
                            counts[mode+'_assigned']+=1;assigned[mode].add(bc)
                            for k,v in hits.items():
                                counts[mode+'_'+k]+=v
                                nuclei[(bc,mode)][k]+=v
                            nuclei[(bc,mode)]['locus_records']+=1
                    inventory.append(dict(bam=path.name,bytes=path.stat().st_size,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),**inv))
                    print(path.name,dict(inv),flush=True)
                for mode in ('exact','edit1'):
                    counts[mode+'_nuclei']=len(assigned[mode])
                    for k in feature_names:counts[mode+'_'+k+'_nuclei']=sum(c[k]>0 for (bc,m),c in nuclei.items() if m==mode)
                summary.append(dict(dataset=f'{donor}_{platform}',**counts))
                with (OUT/f'{donor}_{platform}_recomputed.csv').open('w') as f:
                    w=csv.DictWriter(f,fieldnames=['barcode','celltype','barcode_rule','locus_records']+feature_names);w.writeheader()
                    for bc,ct in whitelist.items():
                        for mode in ('exact','edit1'):
                            w.writerow(dict(barcode=bc,celltype=ct,barcode_rule=mode,**{k:nuclei[(bc,mode)][k] for k in ['locus_records']+feature_names}))
                print(f'{donor}_{platform}',{k:v for k,v in counts.items() if k.endswith('_nuclei') or k=='primary'},flush=True)
    (OUT/'alignment_summary.json').write_text(json.dumps(summary,indent=2))
    (OUT/'bam_inventory.json').write_text(json.dumps(inventory,indent=2))
    (OUT/'reference_junctions.json').write_text(json.dumps({'junctions':JUNCTIONS,'windows':WINDOWS},indent=2))
if __name__=='__main__':main()
