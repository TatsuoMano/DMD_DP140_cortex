#!/usr/bin/env python3
"""Re-derive all comparisons from saved inputs, preserving the original RNG order.

All analyses use mouse genes as sampling units, including class 1:1 sensitivity:
paralogues are retained separately, but no many-to-one rows are created by joining.
Unmapped genes are excluded from BOTH the query and the sampling universe.
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os
import sys
from pathlib import Path
BASE = Path(DR.out('2026-09-24_mgi_strict_orthology/audit/results/_runtmp'))   # retargeted: caches and temporary files inside the mirror
os.environ.setdefault('MPLCONFIGDIR', str(BASE/'.cache/matplotlib'))
os.environ.setdefault('TMPDIR', str(BASE/'tmp'))
sys.dont_write_bytecode = True
import json
from datetime import datetime
from zoneinfo import ZoneInfo
import platform
import numpy as np
import pandas as pd
import scipy
from scipy import stats
import drsets as DS   # retargeted (wave 2)
from common import (ROOT, RI, RA, OUT, MODES, KEYS, SIX, FILES, use, read_csv,
                    bh, inputs, references, Orthology, mapped_table)

SEEDS = {'class_1000': 5, 'legacy_GSEA5000_and_match2000': 11,
         'sweep5': 20261005, 'sweep10': 20261010, 'sweep20': 20261020,
         'S17B10000_and_robustness2000': 20260903}
nulls = {}

def save(rows, name):
    df = pd.DataFrame(rows)
    df.to_csv(OUT/f'{name}.tsv', sep='\t', index=False)
    return df

def matched_diffs(t, inset, rng, draws):
    vals = t.stat.to_numpy()
    bins = pd.qcut(t.baseMean.rank(method='first'), 20, labels=False).to_numpy()
    strata = [(np.where((bins==b)&~inset)[0], int(((bins==b)&inset).sum())) for b in np.unique(bins[inset])]
    # Preserve the archived sampling calls and the summation in original row order.
    assert all(k <= len(pool) for pool,k in strata)
    obs = vals[inset].mean()
    result = np.empty(draws)
    for i in range(draws):
        ctrl = np.zeros(len(t), bool)
        for pool,k in strata:
            ctrl[rng.choice(pool, k, replace=False)] = True
        result[i] = obs - vals[ctrl].mean()
    return result

def empirical_directional(d):
    r = (d <= 0).sum() if d.mean() > 0 else (d >= 0).sum()
    return (int(r)+1)/(len(d)+1)

def class_tests(tables, audit, mode, universe, refs):
    rng = np.random.default_rng(SEEDS['class_1000'])
    rows = []
    for contrast, sign in [('mdx23_vs_WT', -1), ('mdx52_vs_WT', -1), ('mdx23_vs_mdx52', 1)]:
        t = mapped_table(tables[contrast], audit, mode, universe)
        t['stat'] *= sign
        assert np.isfinite(t.stat).all()
        for key in KEYS:
            inset = t.human_symbol.isin(refs[key]).to_numpy()
            u = stats.mannwhitneyu(t.stat[inset], t.stat[~inset], alternative='two-sided')
            d = matched_diffs(t, inset, rng, 1000)
            nulls[f'{mode}_class_{contrast}_{key}'] = d
            rows.append(dict(mode=mode, contrast=contrast, reference=key, universe_n=len(t), n=int(inset.sum()),
                             mean_in=t.stat[inset].mean(), mean_out=t.stat[~inset].mean(),
                             rank_p=u.pvalue, AUC=u.statistic/(inset.sum()*(~inset).sum()),
                             matched_shift=d.mean(), matched_p=empirical_directional(d), draws=1000, seed=5))
    return rows

def gsea_es(inset, vals):
    weights = np.abs(vals)*inset
    hit = np.cumsum(weights)/weights.sum()
    miss = np.cumsum(~inset)/(~inset).sum()
    d = hit-miss
    return d[np.argmax(np.abs(d))]

def legacy_ranked(t, refs, mode):
    t = t.sort_values('stat', ascending=False).reset_index(drop=True)
    rng = np.random.default_rng(11)
    rows = []
    vals = t.stat.to_numpy()
    for key in SIX:
        inset = t.human_symbol.isin(refs[key]).to_numpy()
        es = gsea_es(inset, vals)
        null = np.empty(5000)
        for i in range(5000):
            perm = np.zeros(len(t), bool)
            perm[rng.choice(len(t), int(inset.sum()), replace=False)] = True
            null[i] = gsea_es(perm, vals)
        same = null[np.sign(null)==np.sign(es)]
        p = ((np.abs(same)>=abs(es)).sum()+1)/(len(same)+1)
        nes = es/np.abs(same).mean()
        # The 2,000 matched draws between classes are essential to the legacy RNG stream.
        diffs = matched_diffs(t, inset, rng, 2000)
        nulls[f'{mode}_GSEA_{key}'] = null
        nulls[f'{mode}_legacy_match2000_{key}'] = diffs
        u = stats.mannwhitneyu(vals[inset], vals[~inset])
        rows.append(dict(mode=mode, reference=key, n=int(inset.sum()), rank_p=u.pvalue,
                         AUC=u.statistic/(inset.sum()*(~inset).sum()), ES=es, NES=nes, GSEA_p=p,
                         matched_shift=diffs.mean(), matched_p=empirical_directional(diffs), seed=11))
    return rows

def batched_null_means(vals, bins, inset, rng, draws=10000):
    counts = pd.Series(bins[inset]).value_counts().sort_index()
    pools = {b: vals[(bins==b)&~inset] for b in counts.index}
    assert all(k <= len(pools[b]) for b,k in counts.items())
    result = np.empty(draws)
    # This batching and random-key method exactly matches the saved bin sweep.
    for offset in range(0, draws, 250):
        size = min(250, draws-offset)
        total = np.zeros(size)
        for b,k in counts.items():
            pool = pools[b]
            if k == len(pool):
                total += pool.sum()
            else:
                matrix = rng.random((size, len(pool)))
                chosen = np.argpartition(matrix, kth=k-1, axis=1)[:,:k]
                total += pool[chosen].sum(axis=1)
        result[offset:offset+size] = total/inset.sum()
    return result

def bh_mc_se(p, draws):
    """Plug-in Monte Carlo SE, conditional on the active BH minimum/ranks.

    As in the comparison implementation, treat each empirical tail count as
    binomial; this approximation does not propagate estimation of the null median.
    """
    p = np.asarray(p, dtype=float)
    order = np.argsort(p)
    ranks = np.empty(len(p), dtype=int)
    ranks[order] = np.arange(1, len(p)+1)
    result = np.empty(len(p))
    for i in range(len(p)):
        eligible = np.flatnonzero(ranks >= ranks[i])
        j = min(eligible, key=lambda j: (p[j]*len(p)/ranks[j], ranks[j]))
        result[i] = len(p)/ranks[j] * np.sqrt(p[j]*(1-p[j])/draws)
    return result

def sweep(t, refs, mode, draws=10000, bin_counts=(5,10,20)):
    t = t.sort_values('stat', ascending=False).reset_index(drop=True)
    vals = t.stat.to_numpy()
    assert np.isfinite(vals).all()
    rows = []
    for nbin in bin_counts:
        rng = np.random.default_rng(20261000+nbin)
        bins = pd.qcut(t.baseMean.rank(method='first'), nbin, labels=False).to_numpy(dtype=int)
        group = []
        for key in KEYS:
            inset = t.human_symbol.isin(refs[key]).to_numpy()
            null = batched_null_means(vals, bins, inset, rng, draws=draws)
            obs = vals[inset].mean()
            center = np.median(null)
            extreme = int((np.abs(null-center)>=abs(obs-center)).sum())
            p = (extreme+1)/(draws+1)
            nulls[f'{mode}_sweep{nbin}_{key}'] = null
            group.append(dict(mode=mode, bins=nbin, reference=key, n=int(inset.sum()), observed=obs,
                              null_mean=null.mean(), shift=obs-null.mean(), p=p, draws=draws, seed=20261000+nbin))
            if draws != 10000:
                group[-1].update(universe_n=len(t), null_median=center, extreme=extreme,
                                 mc_se_p=np.sqrt(p*(1-p)/draws))
        for row,q in zip(group,bh([r['p'] for r in group])): row['q'] = q
        if draws != 10000:
            for row,se in zip(group,bh_mc_se([r['p'] for r in group],draws)):
                row['mc_se_q'] = se
        rows.extend(group)
    return rows

def enrichment(t, cw, pb50, refs, mode):
    rows = []
    cwset = set(cw.gene)
    for label, query in [(DS.label('PB50'), pb50), (DS.label('cellwise136'), cwset)]:
        qi = t.gene.isin(query)
        for key, human in refs.items():
            member = t.human_symbol.isin(human)
            n,k,K,N = int(qi.sum()), int((qi&member).sum()), int(member.sum()), len(t)
            expected = n*K/N
            rows.append(dict(mode=mode, query=label, reference=key, N=N, query_n=n, reference_n=K,
                             hits=k, expected=expected, fold=k/expected if expected else np.nan,
                             p=stats.hypergeom.sf(k-1,N,K,n) if k else 1.,
                             mouse_hits=';'.join(sorted(t.loc[qi&member,'gene'])),
                             human_hits=';'.join(sorted(t.loc[qi&member,'human_symbol']))))
    mem = t[t.gene.isin(pb50)].copy()
    for key in ['SFARI','SynGO','GENCC','G2P_all']:
        mem[key] = mem.human_symbol.isin(refs[key])
    mem['any_resource'] = mem[['SFARI','SynGO','GENCC','G2P_all']].any(axis=1)
    mem['all_four'] = mem[['SFARI','SynGO','GENCC','G2P_all']].all(axis=1)
    mem['mode'] = mode
    return rows, mem

def draw_overlap_null(t, query, ref, bins_n, draws, rng):
    bins = pd.qcut(t.baseMean.rank(method='first'), bins_n, labels=False).to_numpy()
    qi = t.gene.isin(query).to_numpy()
    member = t.human_symbol.isin(ref).to_numpy()
    counts = pd.Series(bins[qi]).value_counts().sort_index()
    pools = {b: np.flatnonzero(bins==b) for b in counts.index}
    null = np.empty(draws)
    for i in range(draws):
        draw = np.concatenate([rng.choice(pools[b], size=int(k), replace=False) for b,k in counts.items()])
        null[i] = member[draw].sum()
    observed = int((qi&member).sum())
    return dict(universe_n=len(t), query_n=int(qi.sum()), observed=observed, null_mean=null.mean(),
                fold=observed/null.mean(), p=((null>=observed).sum()+1)/(draws+1),
                z=(observed-null.mean())/null.std(), draws=draws), null

def cellwise_matched(direct, audit, mode, cw, pb50, refs):
    rng = np.random.default_rng(20260903)
    query = set(cw.gene)
    rows = []
    t1 = mapped_table(direct[direct.baseMean>=1], audit, mode)
    t5 = mapped_table(direct[direct.baseMean>=5], audit, mode)
    for key in SIX:
        row, null = draw_overlap_null(t1, query, refs[key],20,10000,rng)
        row.update(mode=mode, reference=key, seed=20260903)
        rows.append(row)
        nulls[f'{mode}_S17B_{key}'] = null
    # Reproduce the original 2,000-draw robustness grid, including its RNG order.
    robust = []
    down = set(cw.loc[cw.dp140_effect=='DP140_loss_Down','gene'])
    for threshold,t in [(1,t1),(5,t5)]:
        for bins in [10,20]:
            for label,q in [(DS.label('cellwise136'),query),(DS.label('Down113'),down),(DS.label('PB50'),pb50)]:
                for key in KEYS:
                    row,_ = draw_overlap_null(t,q,refs[key],bins,2000,rng)
                    row.update(mode=mode,threshold=threshold,bins=bins,query=label,reference=key,seed=20260903)
                    robust.append(row)
    return rows,robust

def gandal(cw, audit, refs, mode):
    g = read_csv(ROOT/'Analysis/2026-06-19_additional_9_analyses/gandal_2022/Gandal2018_TableS1_Microarray_MetaAnalyses.csv')
    t = mapped_table(cw,audit,mode)
    t['mouse_sign'] = t.dp140_effect.map({'DP140_loss_Down':-1,'DP140_loss_Up':1})
    if mode == 'uppercase':
        alias = {'LARGE1':'LARGE','ADGRB1':'BAI1','CNTNAP5A':'CNTNAP5','RSRP1':'C1orf63'}
        t['join_key'] = t.human_symbol.replace(alias)
        gg = g.dropna(subset=['hgnc_symbol'])
        gg = gg[gg.hgnc_symbol.astype(str).str.len()>0].sort_values('ASD.FDR').drop_duplicates('hgnc_symbol')
        t = t.merge(gg, left_on='join_key',right_on='hgnc_symbol',how='left',validate='many_to_one')
    else:
        gg = g.dropna(subset=['entrezgene']).copy()
        gg['human_entrez'] = gg.entrezgene.astype(int).astype(str)
        gg = gg.sort_values('ASD.FDR').drop_duplicates('human_entrez')
        t = t.merge(gg,on='human_entrez',how='left',validate='many_to_one')
    t['mode'] = mode
    rows = []
    for subset in ['full','SFARI']:
        frame = t if subset=='full' else t[t.human_symbol.isin(refs['SFARI'])]
        for d in ['ASD','SCZ','BD']:
            value = f'{d}.beta_log2FC'
            valid = frame[frame[value].notna() & frame[value].ne(0)].copy()
            n = len(valid)
            sign = np.sign(valid[value])
            concordant = valid.mouse_sign == sign
            k = int(concordant.sum())
            md,hd = valid.mouse_sign.lt(0), sign.lt(0)
            contingency = [[int((md&hd).sum()), int((md&~hd).sum())],
                           [int((~md&hd).sum()),int((~md&~hd).sum())]]
            rho = stats.spearmanr(valid.mouse_sign*valid.avg_log2FC.abs(),valid[value])
            rows.append(dict(mode=mode,subset=subset,disorder=d,query_n=len(frame),n=n,k=k,pct=100*k/n,
                             p=stats.binomtest(k,n,.5,alternative='two-sided').pvalue,
                             down_k=int((concordant&md).sum()),down_n=int(md.sum()),
                             up_k=int((concordant&~md).sum()),up_n=int((~md).sum()),
                             expected_concordance=md.mean()*hd.mean()+(1-md.mean())*(1-hd.mean()),
                             fisher_p=stats.fisher_exact(contingency).pvalue,
                             median_abs_lfc=valid[value].abs().median(), significant=int((valid[f'{d}.FDR']<.05).sum()),
                             rho=rho.statistic,rho_p=rho.pvalue))
    for row,q in zip(rows,bh([r['p'] for r in rows])): row['q']=q
    return rows,t

def main():
    tables,universe,cw,pb50 = inputs()
    refs = references()
    ortho = Orthology()
    direct = tables['mdx23_vs_mdx52']
    genes = list(dict.fromkeys([g for t in tables.values() for g in t.gene] + list(cw.gene)))
    audit = ortho.audit(genes)
    audit['expressed_baseMean5'] = audit.gene.str.upper().isin(universe)
    audit['expressed_baseMean1'] = audit.gene.isin(direct.loc[direct.baseMean>=1,'gene'])
    audit[DS.label('PB50')] = audit.gene.isin(pb50)
    audit[DS.label('cellwise136')] = audit.gene.isin(cw.gene)
    audit.to_csv(OUT/'mapping_audit.tsv',sep='\t',index=False)
    dup = audit[audit.expressed_baseMean1 & audit.strict_human_entrez.notna()].copy()
    dup = dup[dup.mouse_mgi_id.duplicated(keep=False)].copy()
    dup['baseMean'] = dup.gene.map(direct.set_index('gene').baseMean)
    selected = set(dup.sort_values(['baseMean','gene'],ascending=[False,True]).drop_duplicates('mouse_mgi_id').gene)
    dup['retained'] = dup.gene.isin(selected)
    dup.to_csv(OUT/'duplicate_mouse_identity_resolution.tsv',sep='\t',index=False)
    classes, legacy, sweeps, enrich, memberships, cellnull, robustness, concordance, joins, sizes = [[] for _ in range(10)]
    for mode in MODES:
        print(f'{datetime.now(ZoneInfo("Asia/Tokyo")).isoformat()} {mode}: start',flush=True)
        t = mapped_table(direct,audit,mode,universe)
        t1 = mapped_table(direct[direct.baseMean>=1],audit,mode)
        sizes.append(dict(mode=mode,baseMean5=len(t),baseMean1=len(t1),**{DS.label('PB50'): int(t.gene.isin(pb50).sum()),
                          DS.label('cellwise136'): int(t.gene.isin(cw.gene).sum())},unique_human_baseMean5=t.human_symbol.nunique(),
                          unique_human_baseMean1=t1.human_symbol.nunique()))
        print('  universes:',sizes[-1],flush=True)
        print('  class tests',flush=True)
        classes.extend(class_tests(tables,audit,mode,universe,refs))
        print('  legacy GSEA and 2,000-draw match',flush=True)
        legacy.extend(legacy_ranked(t,refs,mode))
        print('  10,000-draw bin sweep',flush=True)
        sweeps.extend(sweep(t,refs,mode))
        er,mem = enrichment(t,cw,pb50,refs,mode)
        enrich.extend(er); memberships.append(mem)
        print('  S17B and threshold/bin robustness',flush=True)
        cn,rob = cellwise_matched(direct,audit,mode,cw,pb50,refs)
        cellnull.extend(cn); robustness.extend(rob)
        cc,join = gandal(cw,audit,refs,mode)
        concordance.extend(cc);joins.append(join)
        print(f'  completed {mode}',flush=True)
    for rows,name in [(classes,'class_tests'),(legacy,'legacy_ranked'),(sweeps,'bin_sweep'),(enrich,'enrichment'),
                      (cellnull,'S17B_matched_null'),(robustness,'S17B_robustness'),(concordance,'gandal'),(sizes,'universe_sizes')]:
        save(rows,name)
    pd.concat(memberships).to_csv(OUT/'PB50_memberships.tsv',sep='\t',index=False)
    pd.concat(joins).to_csv(OUT/'gandal_gene_joins.tsv',sep='\t',index=False)
    np.savez_compressed(OUT/'null_distributions.npz',**nulls)
    # Verify all 31 module members have identical targets; read-only reuse is then valid.
    down31 = direct.loc[direct.gene.isin(pb50)&direct.log2FoldChange.gt(0),'gene']
    da = audit.set_index('gene').loc[down31]
    down_equal = bool((da.uppercase == da.strict_human_symbol).all())
    if DS.replay():   # the saved Velmeshev donor scores are of the old PB Down-31 set (N10)
        v = read_csv(Path(DR.mirror('2026-09-03_full_reaudit/L_panel_data/data/velmeshev_L56_modules.csv')))
        donors = v[v.HTR2C>0].groupby(['individual','diagnosis']).PB_Down31.mean().reset_index()
        a = donors.loc[donors.diagnosis=='ASD','PB_Down31']
        c = donors.loc[donors.diagnosis=='Control','PB_Down31']
        module = {'all_31_strict_targets_identical_to_uppercase':down_equal,'ASD_mean':a.mean(),'Control_mean':c.mean(),
                  'ASD_n':len(a),'Control_n':len(c),'p':stats.mannwhitneyu(a,c).pvalue,
                  'scoring':'not rerun: mapping identity checked and saved donor scores reused'}
    else:   # retargeted (stage 3, D3): the Velmeshev nuclei rescored on ncnp-trx40 (T04) with the PB Down set of the mirror
        _vf = Path(DR.mirror('2026-09-03_full_reaudit/L_panel_data/data/velmeshev_L56_modules.csv', must_exist=False))
        if _vf.exists():
            v = read_csv(_vf); vh = v[v.HTR2C>0]
            def _donor_test(col):
                donors = vh.groupby(['individual','diagnosis'])[col].mean().reset_index()
                a = donors.loc[donors.diagnosis=='ASD',col]; c = donors.loc[donors.diagnosis=='Control',col]
                return {'ASD_mean':a.mean(),'Control_mean':c.mean(),'ASD_n':len(a),'Control_n':len(c),'p':stats.mannwhitneyu(a,c).pvalue}
            old = _donor_test('PB_Down31_old')   # the frozen old set in the same table must give the 2026-09 test
            assert round(old['ASD_mean'],3)==0.808 and round(old['Control_mean'],3)==0.825 and round(old['p'],2)==0.31 and (old['ASD_n'],old['Control_n'])==(15,16), old
            module = {'all_strict_targets_identical_to_uppercase':down_equal,'n_PB_Down':int(len(down31)),**_donor_test('PB_Down'),
                      'old_set_PB_Down31_old':old,
                      'scoring':'rescored on ncnp-trx40 (T04, stage 3 D3): mean log-normalised expression of the upper-cased PB Down genes in the Velmeshev L5/6 object; donor means of HTR2C>0 nuclei'}
        else:   # T04 not fetched into this mirror
            module = {'all_strict_targets_identical_to_uppercase':down_equal,'n_PB_Down':int(len(down31)),
                      'scoring':'not computed: no Velmeshev module table in this mirror (T04 not fetched)'}
            print('[retarget] S13B donor test NOT RUN: no Velmeshev module table in this mirror (T04 not fetched)')
    (OUT/'S13B_module_identity.json').write_text(json.dumps(module,indent=2)+'\n')
    (OUT/'run_metadata.json').write_text(json.dumps({'completed_at_JST':datetime.now(ZoneInfo('Asia/Tokyo')).isoformat(),
       'seeds':SEEDS,'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,
       'scipy':scipy.__version__,'orthology':ortho.summary,'sampling_unit':'mouse gene in every mode; class paralogues remain separate',
       'human_reference_symbols':'snapshot symbols uppercased for case normalization; no inferred human aliases',
       'unmapped_policy':'exclude from query AND universe before re-binning',
       'duplicate_mouse_identity_policy':'largest baseMean then lexical symbol; retain original row order; no effect/p-value selection'},indent=2)+'\n')
    for path in Path(os.path.dirname(os.path.abspath(__file__))).glob('*.py'): use(path)   # retargeted: the copies run
    pd.DataFrame([dict(path=p,**v) for p,v in FILES.items()]).to_csv(OUT/'input_manifest.tsv',sep='\t',index=False)
    if not DS.replay():   # retargeted: string cells without the old count-bearing labels
        for f in OUT.glob('*.tsv'):
            DS.relabel_frame(pd.read_csv(f, sep='\t', low_memory=False)).to_csv(f, sep='\t', index=False)
    print('All calculations saved.',flush=True)

if __name__ == '__main__':
    main()
