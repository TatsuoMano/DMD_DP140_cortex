"""Read-level witnesses and additional cross-checks used in AUDIT_REPORT.md."""
from audit_alignments import *
from audit_barcode_sensitivity import candidates
from audit_statistics import binary, cmh, trend, json_safe
import pandas as pd
import numpy as np

def main():
    r=pd.read_csv(OUT/'primer_policy_reads.csv.gz').query('policy=="best_valid"')
    evidence=pd.read_csv(OUT/'alignment_evidence.csv.gz');primary=evidence[(evidence.flag&2308)==0]
    meta=pd.read_csv(DATA/'09_FCtx1_meta_full.csv');meta['barcode']=meta.iloc[:,0].str[:16]
    rr=r.merge(meta[['barcode','celltype']],on='barcode')
    z=rr.query('dataset=="FCtx1_Nanopore" and Dp71_junc>0 and celltype in ["Microglia","OPC","Oligodendrocytes"]')
    z=z.merge(primary[['bam','read','mapq','cigar','start','end']],on=['bam','read']);z.to_csv(OUT/'Dp71_nonastrocyte_witnesses.csv',index=False)
    counts=[];extensions=[];through=[]
    for donor in ('FCtx1','FCtx2'):
        c=Counter()
        for k in ((43,44,45) if donor=='FCtx1' else (46,47)):
            path=DATA/f'SRR148087{k}.dmd.bam'
            for a in pysam.AlignmentFile(path):
                if a.flag&2308 or a.get_overlap(32155370,32155469)==0:continue
                features=cigar_features(a);c['first_exon_overlap']+=1
                c['diagnostic_tolerance12']+=features['DP140_junc'];c['literal_exact_junction']+=features['DP140_junc_exact']
                c['unspliced_100bp_each_flank']+=features['DP140_readthrough']
                pos=start=a.reference_start;segments=[]
                for op,n in a.cigartuples:
                    if op==3:segments.append((start,pos));pos+=n;start=pos
                    elif op in [0,2,7,8]:pos+=n
                segments.append((start,pos))
                for x,y in segments:
                    if x<32155370<y:
                        extensions.append(dict(donor=donor,read=a.query_name,start=x,end=y,intronic_extension=32155370-x,upstream_extension=y-32155469,cigar=a.cigarstring))
                if features['DP140_readthrough']:
                    through.append(dict(dataset=donor+'_Nanopore',bam=path.name,read=a.query_name,mapq=a.mapping_quality,start=a.reference_start,end=a.reference_end,cigar=a.cigarstring,max_deletion=max([n for op,n in a.cigartuples if op==2] or [0])))
        counts.append(dict(donor=donor,**c))
    pd.DataFrame(counts).to_csv(OUT/'first_exon_read_audit.csv',index=False)
    pd.DataFrame(extensions).to_csv(OUT/'DP140_intronic_extension_reads.csv',index=False)
    t=pd.DataFrame(through).merge(r[['dataset','bam','read','barcode','primer_edit','DP140_junc']],on=['dataset','bam','read'],how='left');t.to_csv(OUT/'DP140_readthrough_witnesses.csv',index=False)
    extras={}
    for donor in ('FCtx1','FCtx2'):
        dd=t[t.dataset.eq(donor+'_Nanopore')];aa=dd.dropna(subset=['barcode'])
        extras[donor+'_readthrough']=dict(all_reads=len(dd),assigned_reads=len(aa),assigned_nuclei=aa.barcode.nunique(),primer_exact_reads=int((aa.primer_edit==0).sum()),mapq_min=int(dd.mapq.min()),largest_small_deletion=int(dd.max_deletion.max()))
    # Cell types condition the test, not raw marker validation.
    sub=pd.read_csv(DATA/'FCtx_L56_subclusters.csv')
    for donor in ('FCtx1','FCtx2'):
        for platform in ('PacBio','Nanopore'):
            d=pd.read_csv(OUT/f'{donor}_{platform}_audited_nuclei.csv');s=sub.merge(d[['cell','y']],on='cell')
            extras[donor+'_'+platform+'_subgroup_fisher']=binary(s.y,s.seurat_clusters.isin([0,2]))
    for platform in ('PacBio','Nanopore'):
        d=pd.concat([pd.read_csv(OUT/f'{donor}_{platform}_audited_nuclei.csv') for donor in ('FCtx1','FCtx2')])
        for layer in ['Ex_Neuron_L23','Ex_Neuron_L4','Ex_Neuron_L56']:
            s=d[d.celltype.eq(layer)];extras[platform+'_'+layer+'_pooled_fisher']=binary(s.y,s.h)
    # Published DMD-positive restriction must use both numerator and denominator
    # from the same platform/call set.
    dp=set((DATA/'barcodes_Dp140_FCtx1.txt').read_text().split());dm=set((DATA/'barcodes_DMD_FCtx1.txt').read_text().split())
    pp=meta[meta.barcode.isin(dm)].copy();pp['dp']=pp.barcode.isin(dp)
    l=pp[pp.celltype.isin(['Ex_Neuron_L23','Ex_Neuron_L4','Ex_Neuron_L56'])].groupby('celltype').agg(n=('dp','size'),positive=('dp','sum'))
    extras['published_within_DMD']=dict(layers=l.to_dict('index'),trend=trend(l.positive,l.n))
    ont=pd.read_csv(OUT/'FCtx1_Nanopore_audited_nuclei.csv')
    mixed=ont[ont.barcode.isin(dm)&ont.celltype.isin(['Ex_Neuron_L23','Ex_Neuron_L4','Ex_Neuron_L56'])]
    ml=mixed.groupby('celltype').agg(n=('y','size'),positive=('y','sum'))
    extras['Nanopore_within_published_PacBio_DMD']=dict(layers=ml.to_dict('index'),trend=trend(ml.positive,ml.n))
    # Cell-weighted atlas expression vs donor-mean percentages.
    sea=pd.read_csv(DATA/'SEAAD_by_subclass_donor.csv');a=sea.query('Subclass=="L5/6 NP"')
    extras['SEAAD_NP_weighted_mean_cp10k']=float(np.average(a.HTR2C_mean_cp10k,weights=a.n_cells))
    extras['transcript_exonic_lengths']={iso:sum(e-s for s,e in exons[tx].values()) for iso,tx in TX.items()}
    f=r[r.dataset.str.startswith('FCtx1')];extras['S1_combined']=dict(assigned_reads=len(f),assigned_nuclei=f.barcode.nunique(),published_DP140_in_covered=len(dp&set(f.barcode)),window_positive=f[f.DP140_win>0].barcode.nunique(),junction_positive=f[f.DP140_junc>0].barcode.nunique())
    # Contrasts in supplied metadata labels and published isoform lists are exported by statistics.py.
    (OUT/'followup_statistics.json').write_text(json.dumps(json_safe(extras),indent=2,allow_nan=False))
    # Also test all alignment flags in the supplied *remapped* PacBio BAMs.
    # A barcode recovered from another record with the same read name can
    # assign a hard-clipped supplementary record; exact candidates only.
    # This cannot recreate the unavailable original per-cell alignment files.
    allcheck={}
    for donor in ('FCtx1','FCtx2'):
        p=DATA/('FCtx1_whitelist_authoritative.txt' if donor=='FCtx1' else 'FCtx2_barcode_celltype_assignments.txt')
        wl=dict(line.split()[:2] for line in p.read_text().splitlines())
        records=[];byname=defaultdict(list)
        for a in pysam.AlignmentFile(DATA/f'{donor}_PacBio.dmd.bam'):
            if a.is_unmapped:continue
            records.append(a)
            for c in candidates(a.query_sequence or '',wl,{}):
                byname[a.query_name].append((c['primer_edit'],bool(a.is_secondary or a.is_supplementary),c['orientation'],c['location_index'],c['barcode']))
        assigned={name:min(cc)[-1] for name,cc in byname.items()}
        calls=defaultdict(set)
        for a in records:
            bc=assigned.get(a.query_name)
            if bc:
                for key,value in cigar_features(a).items():
                    if value:calls[key].add(bc)
        out={}
        for iso,key in [('DMD','DMD_win'),('Dp427','DP427_win'),('Dp140','DP140_win'),('Dp70','Dp71_win')]:
            old=set((DATA/f'barcodes_{iso}_{donor}.txt').read_text().split())
            out[iso]=dict(total=len(calls[key]),old_recovered=len(calls[key]&old),old_total=len(old),old_missing=sorted(old-calls[key]))
        allcheck[donor]=out
    (OUT/'remapped_all_alignment_check.json').write_text(json.dumps(allcheck,indent=2))
    # Inventory all inputs, without changing them.
    files=[ROOT/'manuscript.md']+sorted(DATA.glob('*'))
    pd.DataFrame([dict(file=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in files if p.is_file()]).to_csv(OUT/'input_manifest.csv',index=False)
    print(json.dumps({k:v for k,v in extras.items() if 'readthrough' in k or k=='S1_combined'},indent=2))
if __name__=='__main__':main()
