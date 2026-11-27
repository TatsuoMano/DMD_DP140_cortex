"""Data loading and auditable mouse-unit orthology. No original files are executed."""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
from pathlib import Path
from collections import defaultdict
import csv
import hashlib
import json
import numpy as np
import pandas as pd
import drsets as DS   # retargeted (wave 2)

BASE = Path(DR.orig("2026-09-24_mgi_strict_orthology/audit"))   # retargeted: inputs/ (MGI downloads) read from the original folder
ROOT = BASE.parents[2]
RI = ROOT / 'Analysis/2026-04-27_results_inventory'
RA = ROOT / 'Analysis/2026-09-03_full_reaudit'
OUT = Path(DR.out('2026-09-24_mgi_strict_orthology/audit/results'))   # retargeted: outputs in the mirror
MODES = ['uppercase', 'MGI strict 1:1', 'MGI class 1:1']
KEYS = ['SFARI', 'SynGO', 'SynGO_post_only', 'GENCC']
SIX = ['SFARI', 'SynGO', 'SynGO_post_only', 'SynGO_pre_only', 'GENCC', 'G2P_DD']
FILES = {}

def use(path):
    path = Path(path)
    FILES[str(path)] = {'md5': hashlib.file_digest(path.open('rb'), 'md5').hexdigest(), 'bytes': path.stat().st_size}
    return path

def read_csv(path, **kwargs):
    return pd.read_csv(use(path), **kwargs)

def bh(p):
    p = np.asarray(p, dtype=float)
    order = np.argsort(p)
    q = np.empty(len(p))
    q[order] = np.minimum(1, np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p)+1))[::-1])[::-1])
    return q

def inputs():
    folder = Path(DR.mirror('2026-06-12_server_analysis/results'))
    tables = {name: read_csv(folder / f'01_DESeq2_PB_{name}.csv').drop_duplicates('gene')
              for name in ['mdx23_vs_WT', 'mdx52_vs_WT', 'mdx23_vs_mdx52']}
    direct = tables['mdx23_vs_mdx52']
    u = set(use(Path(DR.mirror('2026-09-03_full_reaudit/B_expressed_universe/expressed_universe_baseMean5.txt'))).read_text().split())
    assert (len(u) == 7687 or not DS.replay()) and u == set(direct.loc[direct.baseMean >= 5, 'gene'].str.upper())
    assert not direct.gene.str.upper().duplicated().any()
    cw = read_csv(Path(DR.mirror('2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv')))
    cw = cw[cw.dp140_effect != 'NS'].copy()
    pb50 = DS.pb_sets(direct)[0]   # retargeted: padj < .05 (replay mirrors; 50 asserted there) or the L06 rule
    assert (len(cw) == 136 and len(pb50) == 50) or not DS.replay()
    if not DS.replay():
        assert len(cw) == DS.signature()[1]['called']
    return tables, u, cw, pb50

def references():
    folder = Path(DR.orig('2026-04-27_results_inventory/public_gene_lists'))
    upper = lambda values: {str(s).strip().upper() for s in values.dropna() if str(s).strip()}
    ann = pd.read_excel(use(folder / 'SynGO_extracted/annotations.xlsx'))
    ont = pd.read_excel(use(folder / 'SynGO_extracted/ontologies.xlsx'))
    kids = defaultdict(list)
    for _, r in ont.iterrows():
        kids[r.parent_id].append(r.id)
    def descendants(term, seen=None):
        seen = set() if seen is None else seen
        if term not in seen:
            seen.add(term)
            for c in kids[term]:
                descendants(c, seen)
        return seen
    def term(go):
        return {s.strip().upper() for group in ann.loc[ann.go_id.isin(descendants(go)), 'hgnc_symbol'].dropna()
                for s in str(group).split(';') if s.strip()}
    post, pre = term('GO:0098794'), term('GO:0098793')
    sf = read_csv(folder / 'SFARI/sfari_gene_20260428.csv')
    gc = read_csv(folder / 'GENCC/gencc_submissions_20260428.csv', low_memory=False)
    gp = read_csv(folder / 'DDG2P/G2P_all_2026-04-28.csv', low_memory=False)
    vel = read_csv(folder / 'Velmeshev_2019_ASD/velmeshev_2019_HTR2C_subcluster_significant.csv', index_col=0)
    refs = {
        'SFARI': upper(sf.loc[sf['gene-score'].isin([1,2]), 'gene-symbol']),
        'SynGO': upper(pd.read_excel(use(folder / 'SynGO_extracted/genes.xlsx')).hgnc_symbol),
        'SynGO_post_only': post - pre, 'SynGO_pre_only': pre - post,
        'GENCC': upper(gc.loc[gc.disease_title.str.contains('neurodevelopmental|intellectual|autism|developmental delay|epilep', case=False, na=False), 'gene_symbol']),
        'G2P_DD': upper(gp.loc[gp.panel.astype(str).str.contains('DD', na=False), 'gene symbol']),
        'G2P_all': upper(gp['gene symbol']), 'Velmeshev': upper(pd.Series(vel.index)),
    }
    pd.DataFrame([{'reference': k, 'n': len(v)} for k,v in refs.items()]).to_csv(OUT / 'reference_sizes.tsv', sep='\t', index=False)
    pd.DataFrame([(k,g) for k,gs in refs.items() for g in sorted(gs)], columns=['reference','human_symbol']).to_csv(OUT/'reference_memberships.tsv', sep='\t', index=False)
    return refs

class Orthology:
    def __init__(self):
        report = read_csv(BASE/'inputs/HOM_MouseHumanSequence.rpt', sep='\t', dtype=str, keep_default_na=False)
        m_adj, h_adj = defaultdict(set), defaultdict(set)
        pairs = set()
        mouse, human = {}, {}
        duplicate_classes = []
        # The sensitivity definition exactly preserves the 2026-09-01 script:
        # one mouse record and one human record per class. Full-table degrees
        # use gene identities and also include classes rejected here.
        for _, group in report.groupby('DB Class Key', sort=False):
            m = group[group['NCBI Taxon ID'] == '10090']
            h = group[group['NCBI Taxon ID'] == '9606']
            mi = set(m['Mouse MGI ID']) - {''}
            hi = set(h['EntrezGene ID']) - {''}
            for _, row in m.iterrows():
                mouse[row['Mouse MGI ID']] = row.to_dict()
            for _, row in h.iterrows():
                human[row['EntrezGene ID']] = row.to_dict()
            for a in mi:
                m_adj[a].update(hi)
            for b in hi:
                h_adj[b].update(mi)
            if len(mi) == len(hi) == 1 and (len(m) != 1 or len(h) != 1):
                duplicate_classes.append(dict(class_key=group['DB Class Key'].iloc[0],
                    mouse_records=len(m),human_records=len(h),mouse_symbols=';'.join(m.Symbol),
                    mouse_entrez=';'.join(m['EntrezGene ID']),reason='excluded to preserve archived class definition'))
            if len(m) == len(h) == 1 and len(mi) == len(hi) == 1:
                pairs.add((next(iter(mi)), next(iter(hi))))
        candidates = defaultdict(set)
        for a,b in pairs:
            candidates[a].add(b)
        self.class_map = {a: next(iter(bs)) for a,bs in candidates.items() if len(bs)==1}
        assert len(self.class_map) == 18782, 'Archived class definition must reproduce 2026-09-01 map'
        self.strict_map = {a:b for a,b in self.class_map.items() if len(m_adj[a]) == len(h_adj[b]) == 1}
        assert len(set(self.strict_map.values())) == len(self.strict_map)
        self.mouse, self.human = mouse, human
        self.snapshot_symbol = {row['Symbol']: mi for mi,row in mouse.items()}
        current = defaultdict(set)
        aliases = defaultdict(set)
        self.current_symbol = {}
        with use(BASE/'inputs/MRK_List2.rpt').open() as f:
            for r in csv.DictReader(f, delimiter='\t'):
                # Official current records only. Withdrawn symbols can still occur as
                # synonyms on an official gene; an ambiguous alias is never guessed.
                if r['Status'] != 'O':
                    continue
                mi = r['MGI Accession ID']
                self.current_symbol[mi] = r['Marker Symbol']
                current[r['Marker Symbol']].add(mi)
                for s in r['Marker Synonyms (pipe-separated)'].split('|'):
                    if s.strip(): aliases[s.strip()].add(mi)
        self.current, self.aliases = current, aliases
        pair_rows = []
        for a,b in sorted(pairs):
            pair_rows.append(dict(mouse_mgi_id=a, mouse_symbol=mouse[a]['Symbol'], mouse_entrez=mouse[a]['EntrezGene ID'],
                                  human_entrez=b, human_symbol=human[b]['Symbol'],
                                  human_degree=len(h_adj[b]), mouse_degree=len(m_adj[a]),
                                  strict=self.strict_map.get(a)==b, class_one_to_one=self.class_map.get(a)==b))
        pd.DataFrame(pair_rows).to_csv(OUT/'mgi_candidate_pairs.tsv', sep='\t', index=False)
        pd.DataFrame(duplicate_classes).to_csv(OUT/'excluded_duplicate_homology_classes.tsv',sep='\t',index=False)
        self.summary = {'homology_classes': report['DB Class Key'].nunique(), 'class_pairs': len(pairs),
                        'class_mouse_genes': len(self.class_map), 'strict_pairs': len(self.strict_map),
                        'multiply_mapped_human_genes': sum(len(v)>1 for v in h_adj.values()),
                        'ambiguous_class_mouse_genes': sum(len(v)>1 for v in candidates.values())}

    def resolve(self, gene):
        if gene in self.snapshot_symbol:
            return self.snapshot_symbol[gene], 'exact_snapshot_symbol', ''
        ids = self.current.get(gene, set())
        if len(ids) == 1:
            return next(iter(ids)), 'current_symbol_by_MGI_ID', ''
        ids = self.aliases.get(gene, set())
        if len(ids) == 1:
            return next(iter(ids)), 'MGI_synonym', ''
        return None, 'ambiguous_synonym' if ids else 'unresolved', ';'.join(sorted(ids))

    def audit(self, genes):
        rows = []
        for gene in genes:
            mi, how, ambiguous = self.resolve(gene)
            row = dict(gene=gene, mouse_mgi_id=mi, resolution=how, ambiguous_mgi_ids=ambiguous,
                       snapshot_mouse_symbol=self.mouse.get(mi, {}).get('Symbol'), current_mouse_symbol=self.current_symbol.get(mi),
                       uppercase=gene.upper())
            for tag, mapping in [('strict',self.strict_map), ('class',self.class_map)]:
                hi = mapping.get(mi)
                row[f'{tag}_human_entrez'] = hi
                row[f'{tag}_human_symbol'] = self.human[hi]['Symbol'] if hi else None
                row[f'{tag}_reason'] = 'mapped' if hi else ('nonunique_global_orthology' if mi in self.class_map else 'no_single_mouse_single_human_class')
            rows.append(row)
        return pd.DataFrame(rows)

def mapped_table(table, audit, mode, universe=None):
    t = table.copy()
    if universe is not None:
        t = t[t.gene.str.upper().isin(universe)].copy()
    a = audit.set_index('gene')
    if mode == 'uppercase':
        t['human_symbol'] = t.gene.str.upper()
        t['human_entrez'] = None
    else:
        tag = 'strict' if mode == 'MGI strict 1:1' else 'class'
        t['human_symbol'] = t.gene.map(a[f'{tag}_human_symbol'])
        t['human_entrez'] = t.gene.map(a[f'{tag}_human_entrez'])
        t['mouse_mgi_id'] = t.gene.map(a.mouse_mgi_id)
        t = t[t.human_symbol.notna()].copy()
        # Two annotation symbols can denote the same MGI gene. Keep the row
        # with the largest baseMean (then lexical symbol), without using an
        # effect or p value, and preserve original row order for the RNG stream.
        if t.mouse_mgi_id.duplicated().any():
            assert 'baseMean' in t, 'Duplicate mouse identities require an expression value'
            retained = t.sort_values(['baseMean','gene'], ascending=[False,True]).drop_duplicates('mouse_mgi_id').index
            t = t.loc[t.index.isin(retained)].copy()
        assert not t.mouse_mgi_id.duplicated().any()
        if tag == 'strict':
            assert not t.human_entrez.duplicated().any()
    return t.reset_index(drop=True)
