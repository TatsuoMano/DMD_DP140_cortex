#!/usr/bin/env python3
"""Mouse-to-human gene map for the gene-set analyses: uppercase symbol, MGI strict 1:1, MGI class 1:1.

Author decision 2026-09-24: every locally reproducible mouse-to-human gene-set analysis moves from
uppercase symbol conversion to MGI curated one-to-one orthology.

Sources
  HOM_MouseHumanSequence.rpt, the MGI report retrieved 2026-09-01 and already used for the TF
  orthology of the regulon analysis (2026-04-27_results_inventory/public_gene_lists/MGI/).
  MRK_List1.rpt (all MGI markers including withdrawn symbols, with synonyms), downloaded into
  data/ on 2026-09-24 and used only to resolve outdated mouse symbols of the sequencing annotation.
  data/HOM_MouseHumanSequence_current.rpt (downloaded 2026-09-24) is read only to report how much
  the map would change with the current release.

Definitions
  class 1:1   the MGI homology class (DB Class Key) of the mouse gene holds exactly one mouse gene
              and one human gene. The human gene may also sit in other classes, so several mouse
              paralogues can share one human gene (Cntnap5a/b/c -> CNTNAP5). This is the definition
              of 2026-09-01_crossspecies_mgi/analysis_mgi_crossspecies.py.
  strict 1:1  class 1:1 and the human gene belongs to no other class, so the pair is unique in both
              directions (one mouse gene <-> one human gene).
  uppercase   the mouse symbol of the sequencing annotation, uppercased (what the manuscript used).

Symbol resolution (dataset symbol -> MGI marker), in order of precedence
  1. exact      the symbol is a mouse symbol of the HOM report (MGI ID taken from the report)
  2. current    the symbol is an official (status O) MGI symbol in MRK_List1; its MGI ID is looked
                up in the HOM report (a gene absent from the report has no human homology class)
  3. withdrawn  the symbol is a withdrawn MGI symbol whose "current MGI accession" is unique
  4. synonym    the symbol is listed as a synonym of exactly one official marker
  Symbols matching none are 'unresolved'; symbols pointing to several markers are 'ambiguous'.
  If two dataset symbols resolve to one MGI marker, the exact match keeps it and the other is
  flagged 'collision' and left unmapped.

Output: results/orthology_map.tsv (one row per gene of the DESeq2 table) and
results/orthology_map_summary.json. Importable: load_map() returns the table.
"""
# --- retargeted copy (rerun/retarget_local.py; edits in rerun/EDITS.tsv) ---
import os as _dr_os, sys as _dr_sys
if "drpaths" not in _dr_sys.modules:
    _dr_sys.path.insert(0, _dr_os.path.normpath(_dr_os.path.join(_dr_os.path.dirname(_dr_os.path.abspath(__file__)), '../../../lib')))
import drpaths as DR
DR.install_guard()
# --- end of retargeting preamble ---
import os, json, hashlib, collections
import pandas as pd

ROOT = (os.environ["DMD_ROOT"])
HERE = os.path.dirname(os.path.abspath(__file__))
HOM = f"{ROOT}/Analysis/2026-04-27_results_inventory/public_gene_lists/MGI/HOM_MouseHumanSequence.rpt"
HOM_CURRENT = DR.orig("2026-09-24_mgi_strict_orthology/data/HOM_MouseHumanSequence_current.rpt")
MRK = DR.orig("2026-09-24_mgi_strict_orthology/data/MRK_List1.rpt")
DIRECT = DR.mirror("2026-06-12_server_analysis/results/01_DESeq2_PB_mdx23_vs_mdx52.csv")
UNIVERSE_FILE = DR.mirror("2026-09-03_full_reaudit/B_expressed_universe/expressed_universe_baseMean5.txt")
OUT_MAP = DR.mirror("2026-09-24_mgi_strict_orthology/results/orthology_map.tsv", must_exist=False)
OUT_SUM = DR.mirror("2026-09-24_mgi_strict_orthology/results/orthology_map_summary.json", must_exist=False)


def md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def hom_tables(path):
    """Return (mouse rows keyed by MGI ID, class-level strict/class maps)."""
    H = pd.read_csv(path, sep="\t", dtype=str)
    mouse = H[H["Common Organism Name"].str.startswith("mouse")].drop_duplicates(["DB Class Key", "Mouse MGI ID"])
    human = H[H["Common Organism Name"] == "human"].drop_duplicates(["DB Class Key", "HGNC ID"])
    n_m = mouse.groupby("DB Class Key").size()
    n_h = human.groupby("DB Class Key").size()
    classes_of_human = human.groupby("HGNC ID")["DB Class Key"].nunique()
    one = set(n_m.index[n_m == 1]) & set(n_h.index[n_h == 1])
    hum1 = human[human["DB Class Key"].isin(one)].set_index("DB Class Key")
    cls = {}
    for key, r in hum1.iterrows():
        cls[key] = dict(symbol=r["Symbol"], entrez=r["EntrezGene ID"], hgnc=r["HGNC ID"],
                        strict=bool(classes_of_human[r["HGNC ID"]] == 1))
    mouse_by_id = mouse.set_index("Mouse MGI ID")
    return H, mouse, human, mouse_by_id, cls


def resolve_symbols(symbols, mouse_hom, mrk):
    """dataset symbol -> (MGI ID or None, resolved symbol, method)."""
    hom_sym2id = dict(zip(mouse_hom["Symbol"], mouse_hom["Mouse MGI ID"]))
    off = mrk[mrk["Status"] == "O"]
    off_sym2id = dict(zip(off["Marker Symbol"], off["MGI Accession ID"]))
    id2sym = dict(zip(off["MGI Accession ID"], off["Marker Symbol"]))
    wd = mrk[mrk["Status"] == "W"]
    wd_map = wd.groupby("Marker Symbol")["Current MGI Accession ID (if withdrawn)"].agg(
        lambda s: sorted(set(x for x in s.dropna() if x and x != "NULL")))
    syn = collections.defaultdict(set)
    for acc, s in zip(off["MGI Accession ID"], off["Marker Synonyms (pipe-separated)"].fillna("")):
        for x in s.split("|"):
            if x:
                syn[x].add(acc)
    out = {}
    for g in symbols:
        if g in hom_sym2id:
            out[g] = (hom_sym2id[g], g, "exact")
        elif g in off_sym2id:
            out[g] = (off_sym2id[g], g, "current")
        elif g in wd_map.index and len(wd_map[g]) == 1:
            acc = wd_map[g][0]
            out[g] = (acc, id2sym.get(acc, acc), "withdrawn")
        elif g in wd_map.index and len(wd_map[g]) > 1:
            out[g] = (None, "", "ambiguous")
        elif len(syn.get(g, ())) == 1:
            acc = next(iter(syn[g]))
            out[g] = (acc, id2sym.get(acc, acc), "synonym")
        elif len(syn.get(g, ())) > 1:
            out[g] = (None, "", "ambiguous")
        else:
            out[g] = (None, "", "unresolved")
    # collisions: two dataset symbols -> one MGI marker; the exact/current match keeps it
    by_id = collections.defaultdict(list)
    for g, (acc, _, meth) in out.items():
        if acc:
            by_id[acc].append(g)
    for acc, gs in by_id.items():
        if len(gs) > 1:
            keep = [g for g in gs if out[g][2] in ("exact", "current")]
            keep = keep[0] if len(keep) == 1 else None
            for g in gs:
                if g != keep:
                    out[g] = (None, out[g][1], "collision")
    return out


def build(hom_path=HOM):
    H, mouse, human, mouse_by_id, cls = hom_tables(hom_path)
    mrk = pd.read_csv(MRK, sep="\t", dtype=str, keep_default_na=False)
    genes = pd.read_csv(DIRECT)["gene"].drop_duplicates().tolist()
    res = resolve_symbols(genes, mouse, mrk)
    rows = []
    for g in genes:
        acc, rsym, meth = res[g]
        in_hom = bool(acc) and acc in mouse_by_id.index
        key = mouse_by_id.loc[acc, "DB Class Key"] if in_hom else None
        c = cls.get(key) if key is not None else None
        rows.append(dict(
            gene=g, uppercase=g.upper(), mgi_id=acc or "", mgi_symbol=rsym, resolution=meth,
            in_hom_class=in_hom, hom_class=key or "",
            class_human_symbol=(c["symbol"] if c else ""), class_human_entrez=(c["entrez"] if c else ""),
            class_human_hgnc=(c["hgnc"] if c else ""),
            strict_human_symbol=(c["symbol"] if c and c["strict"] else ""),
            strict_human_entrez=(c["entrez"] if c and c["strict"] else ""),
            strict_human_hgnc=(c["hgnc"] if c and c["strict"] else "")))
    return pd.DataFrame(rows), H, cls


def load_map():
    """Read the saved map (build it first by running this script)."""
    m = pd.read_csv(OUT_MAP, sep="\t", dtype=str, keep_default_na=False)
    m["in_hom_class"] = m["in_hom_class"] == "True"
    return m


if __name__ == "__main__":
    M, H, cls = build()
    os.makedirs(DR.out("2026-09-24_mgi_strict_orthology/results"), exist_ok=True)
    M.to_csv(OUT_MAP, sep="\t", index=False)
    pb = pd.read_csv(DIRECT)
    universe_file = set(l.strip() for l in open(UNIVERSE_FILE) if l.strip())
    expr5 = set(pb.loc[pb.baseMean >= 5, "gene"])
    expr1 = set(pb.loc[pb.baseMean >= 1, "gene"])
    assert {g.upper() for g in expr5} == universe_file, "expressed universe file != baseMean>=5 genes"

    def counts(sub):
        s = M[M.gene.isin(sub)]
        return dict(n=len(s), resolution=s.resolution.value_counts().to_dict(),
                    renamed_resolved=int(s.resolution.isin(["withdrawn", "synonym"]).sum()),
                    renamed_resolved_into_hom=int((s.resolution.isin(["withdrawn", "synonym"]) & s.in_hom_class).sum()),
                    current_symbol_without_hom_class=int((s.resolution.eq("current") & ~s.in_hom_class).sum()),
                    in_hom_but_not_1to1=int((s.in_hom_class & (s.class_human_symbol == "")).sum()),
                    renamed_resolved_to_strict=int((s.resolution.isin(["withdrawn", "synonym", "current"])
                                                    & (s.strict_human_symbol != "")).sum()),
                    in_hom_class=int(s.in_hom_class.sum()),
                    class_1to1=int((s.class_human_symbol != "").sum()),
                    strict_1to1=int((s.strict_human_symbol != "").sum()),
                    class_minus_strict=int(((s.class_human_symbol != "") & (s.strict_human_symbol == "")).sum()),
                    uppercase_differs_from_strict=int(((s.strict_human_symbol != "")
                                                       & (s.strict_human_symbol.str.upper() != s.uppercase)).sum()),
                    uppercase_differs_from_class=int(((s.class_human_symbol != "")
                                                      & (s.class_human_symbol.str.upper() != s.uppercase)).sum()),
                    dropped_unresolved_or_ambiguous=int(s.resolution.isin(["unresolved", "ambiguous", "collision"]).sum()))

    # sensitivity of the strict map to the current HOM release (2026-09-24 download)
    Mc, Hc, _ = build(HOM_CURRENT)
    a = M.set_index("gene").loc[sorted(expr5)]; b = Mc.set_index("gene").loc[sorted(expr5)]
    diff_strict = int((a.strict_human_symbol != b.strict_human_symbol).sum())
    diff_class = int((a.class_human_symbol != b.class_human_symbol).sum())

    summary = dict(
        hom_file=HOM, hom_md5=md5(HOM), hom_rows_excl_header=len(H),
        hom_retrieved="2026-09-01 (stored copy)",
        mrk_file=MRK, mrk_md5=md5(MRK), mrk_rows_excl_header=sum(1 for _ in open(MRK)) - 1,
        mrk_downloaded=open(DR.orig("2026-09-24_mgi_strict_orthology/data/download_date.txt")).read().strip(),
        hom_current_file=HOM_CURRENT, hom_current_md5=md5(HOM_CURRENT), hom_current_rows_excl_header=len(Hc),
        hom_classes_1mouse_1human=len(cls), hom_classes_strict=sum(v["strict"] for v in cls.values()),
        all_genes=counts(set(M.gene)), expressed_baseMean5=counts(expr5), expressed_baseMean1=counts(expr1),
        current_release_changes_in_expressed5=dict(strict=diff_strict, class_=diff_class))
    json.dump(summary, open(OUT_SUM, "w"), indent=2, default=str)
    print(json.dumps(summary, indent=2, default=str))
    s5 = M[M.gene.isin(expr5)]
    print("\nrenamed symbols resolved in the 7,687 expressed genes (examples):")
    print(s5[s5.resolution.isin(["withdrawn", "synonym"]) | (s5.resolution.eq("current") & s5.in_hom_class)]
          [["gene", "mgi_symbol", "resolution", "strict_human_symbol"]].head(25).to_string(index=False))
