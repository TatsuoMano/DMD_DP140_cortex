"""Build keys 11 (final Supplementary Data 15 or by first citation: datasets and resources) and 13 (curated gene sets) for the
doublet rerun (stage 3, B1; 2026-10-22).

Both files describe external resources; only a few cells depend on the mouse data:
  key 11  'Cross-disorder cortical expression' (genes of the signature located in the cortical table) and 'MGI homology and
          marker lists' (expressed genes resolved to current symbols); since 2026-12-08 also 'Cerebral organoid scISO-seq' (28126_D84
          excluded from the organoid analysis as not telencephalic; counts from the per-cell export of the analysis without it) and, since 2026-12-09, a row for the first-trimester whole-brain atlas of the regional check (braun2023; release, collection and counts read from the projection script and log). The other cells are those of the v4 build of 2026-10-15
          (sd4_f2.build11, read from candidate/supplementary_data_v4.bak_before_DR/, the copy made before this rebuild); the two
          cells are recomputed from the mirror (gandal_gene_table.tsv, orthology_map_summary.json of M07).
  key 13  the two columns 'Expressed in PN_L6_Htr2c ...' are recomputed with the code of v3/build_supp_data_B.sd13 on the expressed
          universe and the orthology map of the mirror (M06, M07); the other columns are the v3 cells (source lists, versions,
          definitions), re-read from the public gene lists where the code of sd13 computes them.
"""
from sd4_common import *
import collections, re
sys.path.insert(0, DR.script_dir("06_gene_sets_genetics/mgi_strict_orthology"))
import analysis_01_reference_sets as ar   # noqa: E402  (retargeted copy)

NR_ = os.path.join(DR.DMD_ROOT, "Manuscript", "Reviews", "nc_rebuild_2026-09-28")
BAK = os.path.join(NR_, "candidate", "supplementary_data_v4.bak_before_DR")
MGIR = f"{A}/2026-09-24_mgi_strict_orthology"
PGL = f"{ORIG}/2026-04-27_results_inventory/public_gene_lists"
NC = drsupp.counts()


def _read(path):
    wb = openpyxl.load_workbook(path)
    readme = [tuple("" if x is None else str(x) for x in r) for r in wb["README"].iter_rows(min_row=2, values_only=True)]
    sheets = {}
    for name in wb.sheetnames[1:]:
        rows = list(wb[name].iter_rows(values_only=True))
        sheets[name] = pd.DataFrame(rows[1:], columns=[str(h) for h in rows[0]], dtype=object)
    return readme, sheets


def _cols(readme, sheet, df):
    d = {r[1].split(": ", 1)[1]: r[2] for r in readme if r[0] == "Column" and r[1].startswith(sheet + ": ")}
    return [(c, d[c]) for c in df.columns]


def build11():
    ck = Check("SD11")
    readme, S = _read(f"{BAK}/Supplementary_Data_11.xlsx"); df = S["Datasets and resources"].copy()
    ck.eq("template rows", len(df), 17, src="supplementary_data_v4.bak_before_DR/Supplementary_Data_11.xlsx")
    g = pd.read_csv(f"{MGIR}/results/gandal_gene_table.tsv", sep="\t"); g = g[g["mode"] == "strict/hybrid"]
    ck.eq("gandal gene rows = signature", len(g), NC["cw"], src="gandal_gene_table.tsv")
    vc = g.join_route.value_counts()
    loc = [int(vc.get(k, 0)) for k in ("ensembl", "entrez", "symbol")]; nless = len(g) - sum(loc)
    i = df.index[df["Dataset or resource"] == "Cross-disorder cortical expression"][0]
    df.at[i, "Size"] = f"{loc[0]}, {loc[1]}, and {loc[2]} of the {NC['cw']} genes located by Ensembl gene identifier, Entrez Gene identifier, and current or former HGNC symbol"
    df.at[i, "Labels and notes"] = (f"{nless} gene{'s have' if nless != 1 else ' has'} no row. Each located gene matches a single row of the table, so no duplicate records are combined")
    om = json.load(open(f"{MGIR}/results/orthology_map_summary.json"))["expressed_baseMean5"]
    ck.eq("orthology summary universe = mirror", int(om["n"]), NC["univ"], src="orthology_map_summary.json")
    j = df.index[df["Dataset or resource"] == "MGI homology and marker lists"][0]
    old = str(df.at[j, "Size"]); assert "resolved to current symbols" in old, old
    df.at[j, "Size"] = f"{om['renamed_resolved']} of the {NC['univ']:,} expressed genes resolved to current symbols (for example Pak7 to Pak5), {om['dropped_unresolved_or_ambiguous']} unresolved"
    # 2026-12-08 (28126_D84 excluded as non-telencephalic; a summary document of the reanalysis, not included): 28126_D84 is not telencephalic and left the
    # organoid analysis; the row keeps the run and marks it as excluded. Cell counts from the per-cell export of the analysis without it
    # and from the four-run export (28126_D84); organoid data do not depend on the mouse mirror (original Analysis/ folder).
    o = df.index[df["Dataset or resource"] == "Cerebral organoid scISO-seq"]
    ck.eq("organoid row", len(o), 1, src="supplementary_data_v4.bak_before_DR/Supplementary_Data_11.xlsx"); o = o[0]
    ck.eq("organoid row of the template (four runs)", (df.at[o, "Files, release, or accession"], df.at[o, "Size"]),
          ("PRJNA947248; 28126_D84 (SRR23933209), 19101_D137 (SRR23933210), 21792_D89 (SRR25656343), and 21792_D145 (SRR25656344)",
           "9,018, 4,383, 2,321, and 6,588 cells (22,310 in total)"), src="supplementary_data_v4.bak_before_DR/Supplementary_Data_11.xlsx")
    ck.eq("organoid notes of the template end as expected", str(df.at[o, "Labels and notes"]).endswith(
          "The source study profiled six organoids and presented four in its main analysis. Counts generated with Cell Ranger 8.0.1 against refdata-gex-GRCh38-2020-A"), True,
          src="supplementary_data_v4.bak_before_DR/Supplementary_Data_11.xlsx")
    NOD = f"{ORIG}/2026-12-07_organoid_D84_regional"
    oc = pd.read_csv(f"{NOD}/F2_noD84/organoid_umap_coords.csv", usecols=["days", "sample"])
    o4 = pd.read_csv(f"{ORIG}/2026-09-03_full_reaudit/L_panel_data/data/organoid_umap_coords.csv", usecols=["days"])
    on = oc.groupby("days").size(); n84 = int((o4.days == 84).sum())
    ck.eq("organoid cells per run (D89, D137, D145; excluded D84)", (int(on[89]), int(on[137]), int(on[145]), n84), (2321, 4383, 6588, 9018),
          src="F2_noD84/organoid_umap_coords.csv; four-run organoid_umap_coords.csv; summary document of the reanalysis")
    ck.eq("runs of the organoid analysis", {int(d): set(oc[oc.days == d]["sample"]) for d in (89, 137, 145)},
          {89: {"SRR25656343"}, 137: {"SRR23933210"}, 145: {"SRR25656344"}}, src="F2_noD84/organoid_umap_coords.csv")
    df.at[o, "Files, release, or accession"] = ("PRJNA947248; analyzed: 21792_D89 (SRR25656343), 19101_D137 (SRR23933210), and 21792_D145 (SRR25656344); "
                                                "excluded from the analysis as not telencephalic: 28126_D84 (SRR23933209)")
    df.at[o, "Size"] = f"{int(on[89]):,}, {int(on[137]):,}, and {int(on[145]):,} cells analyzed ({len(oc):,} in total); 28126_D84, {n84:,} cells, excluded"
    df.at[o, "Labels and notes"] = ("Two iPSC lines in the analysis (21792 at D89 and D145, 19101 at D137). Iso-Seq for 19101_D137 and 21792_D145, and none for 21792_D89. "
                                    "28126_D84 also had Iso-Seq but was excluded because no cell had a FOXG1 count and most of its cells projected to the fetal cerebellum "
                                    "or hindbrain (Supplementary Data 2, sheet Regional check). The source study profiled six organoids and presented four in its main analysis. "
                                    "Counts generated with Cell Ranger 8.0.1 against refdata-gex-GRCh38-2020-A")
    # 2026-12-09 (author): the first-trimester whole-brain atlas used for the regional check (Methods, braun2023) gets its own row.
    # The release and the cell counts are read from the projection log. The drpaths guard refuses reading the original script, so the
    # collection id, the sampling cap, the neighbour count and the component count (project_to_braun.py: COLLECTION, CAP, K, PCA) are
    # written here and checked against the Regional check note of key 2 and the Data availability statement of the candidate.
    plog = open(f"{NOD}/logs/projection.log", encoding="utf8").read()
    rel = re.search(r"\] census (\d{4}-\d{2}-\d{2})", plog).group(1)
    n_all = int(re.search(r"Braun primary cells in Census: ([\d,]+)", plog).group(1).replace(",", ""))
    n_ref = int(re.search(r"stratified reference subsample: ([\d,]+) cells", plog).group(1).replace(",", ""))
    mrow, n_gen = (int(x) for x in re.search(r"reference matrix: \((\d+), (\d+)\)", plog).groups())
    coll, cap, kk, npc = "4d8fed08-2d6d-4692-b5ea-464f1d072077", 1500, 30, 50
    ck.eq("reference matrix rows = stratified subsample", mrow, n_ref, src="logs/projection.log")
    ck.eq("atlas release and counts as in the Methods and the summary document of the reanalysis", (rel, n_all, n_ref, n_gen), ("2025-11-08", 1665937, 218505, 3532), src="logs/projection.log; summary document of the reanalysis")
    k2 = _read(f"{OUTDIR}/Supplementary_Data_2.xlsx")[0]   # key 2 (final Supplementary Data 3), copied by sd4_a.copy_unchanged() earlier in this run
    note4 = [r[2] for r in k2 if r[0] == "Note" and r[1] == "Regional check: 4"][0]
    for phrase in (f"CELLxGENE Census release {rel}", f"at most {cap:,} cells per dissection region and cell type", f"from {n_all:,} cells", f"{n_ref:,} cells",
                   f"{n_gen:,} genes", f"{npc} principal components", f"{kk} nearest atlas cells"):
        ck.eq(f"Regional check note 4 states: {phrase}", phrase in note4, True, src="candidate/supplementary_data_v4/Supplementary_Data_2.xlsx (README)")
    cand = open(os.path.join(NR_, "candidate", "manuscript_nc_trial_v4.md"), encoding="utf8").read()
    ck.eq("Data availability names the collection and the release", f"collection {coll}" in cand and f"CELLxGENE Census release {rel}" in cand, True, src="candidate/manuscript_nc_trial_v4.md")
    brow = {"Dataset or resource": "First-trimester human whole-brain atlas (regional check of the organoids)", "Citation key": "braun2023",
            "Files, release, or accession": f"CELLxGENE Census release {rel}, collection {coll} (primary cells of the collection, read with the cellxgene_census API)",
            "Size": f"{n_all:,} primary cells in the Census; {n_ref:,} sampled for the projection (at most {cap:,} per dissection region and cell type) on {n_gen:,} genes",
            "Labels and notes": ("Dissection region of each atlas cell, grouped as telencephalon, forebrain (not split), diencephalon, midbrain, hindbrain, cerebellum, "
                                 f"choroid plexus, and whole brain (not split); {npc} principal components learned on the atlas alone, and the region of each organoid cell "
                                 f"taken from its {kk} nearest atlas cells by cosine distance (Supplementary Data 2, sheet Regional check; settings in Supplementary Data 12)")}
    ck.eq("atlas row has the sheet columns", set(brow), set(df.columns), src="supplementary_data_v4.bak_before_DR/Supplementary_Data_11.xlsx")
    pos = df.index.get_loc(o)
    df = pd.concat([df.iloc[:pos + 1], pd.DataFrame([brow], columns=df.columns), df.iloc[pos + 1:]], ignore_index=True)
    ck.eq("rows after the atlas row", len(df), 18, src="template 17 rows + 1")
    # R17m (2026-10-26): the Methods no longer say how the short-read matrices were made (review record R17m); the FCtx row says it
    import r17m_notes
    k = df.index[df["Dataset or resource"] == "Human frontal cortex single-nucleus isoform RNA sequencing (donors FCtx1 and FCtx2)"]
    ck.eq("FCtx row", len(k), 1, src="supplementary_data_v4.bak_before_DR/Supplementary_Data_11.xlsx")
    df.at[k[0], "Labels and notes"] = r17m_notes.fctx_cell(str(df.at[k[0], "Labels and notes"]))
    title = [r[2] for r in readme if r[0] == "Title"][0]
    sh = dict(name="Datasets and resources", df=df, columns=_cols(readme, "Datasets and resources", df), description=[r[2] for r in readme if r[0] == "Sheet"][0].replace("(17 rows)", "(18 rows)"),
              unit="Not applicable (list of resources).", tests=["None"], sources=[f"{BAK}/Supplementary_Data_11.xlsx", f"{MGIR}/results/gandal_gene_table.tsv", f"{MGIR}/results/orthology_map_summary.json",
                                                                                f"{NOD}/F2_noD84/organoid_umap_coords.csv", f"{ORIG}/2026-09-03_full_reaudit/L_panel_data/data/organoid_umap_coords.csv",
                                                                                f"{NOD}/scripts/project_to_braun.py", f"{NOD}/logs/projection.log"], notes=[])
    notes = [r[2] for r in readme if r[0] == "Note"]
    # R17m (2026-10-26): the template README already holds the CC2 notes, which finish() appends again (Notes 2-5 were repeated as
    # 6-9); the template copies are dropped so that each CC2 note appears once, in its finish() form
    # (the template holds them as written on 2026-10-15, before the counts of the mirror; compared after the same rewrite)
    cc2 = cc2_readme_notes(11)
    tpl = [drsupp.drtext(x, "key 11: CC2 notes") for x in notes]
    ck.eq("template notes = Note 1 + the CC2 notes", tpl[1:], cc2, src="supplementary_data_v4.bak_before_DR/Supplementary_Data_11.xlsx; v4/supp_additions_CC2.json")
    notes = [x for x, t in zip(notes, tpl) if t not in cc2]
    abbrev = [r[2] for r in readme if r[0] == "Abbreviations"][0]
    finish(11, title, [sh], "Not applicable (list of resources).", [("None", "Descriptive table.")], abbrev, notes, ck,
           ["One sheet (18 rows); the cells on the signature genes in the cortical table and on the expressed genes resolved by MGI are recomputed from the rerun; the organoid row lists 28126_D84 as excluded from the analysis (2026-12-08); the row of the first-trimester whole-brain atlas used for the regional check was added (2026-12-09); the other cells are those of the 2026-10-15 build."],
           extra=dict(dr_variant=DR.VARIANT, template=f"{BAK}/Supplementary_Data_11.xlsx"))


def build13():
    ck = Check("SD13")
    v3 = read_v3(13); e3 = v3_manifest_entry(13); base = v3["sheets"]["Gene sets"]["df"].copy()
    U = set(open(f"{A}/2026-09-03_full_reaudit/B_expressed_universe/expressed_universe_baseMean5.txt").read().split())
    ck.eq("universe = mirror", len(U), NC["univ"], src="expressed_universe_baseMean5.txt")
    mp = pd.read_csv(f"{MGIR}/results/orthology_map.tsv", sep="\t", dtype=str, keep_default_na=False)
    mp = mp[mp.uppercase.isin(U)]
    ck.eq("universe rows in the map", mp.uppercase.nunique(), NC["univ"], src="orthology_map.tsv")
    hs = dict(ar.hgnc_sets())
    ann = pd.read_excel(f"{PGL}/SynGO_extracted/annotations.xlsx"); ont = pd.read_excel(f"{PGL}/SynGO_extracted/ontologies.xlsx")
    kids = collections.defaultdict(list)
    for p_, c_ in zip(ont.parent_id, ont.id):
        kids[p_].append(c_)

    def desc(t, seen=None):
        seen = set() if seen is None else seen
        if t in seen:
            return seen
        seen.add(t)
        for c_ in kids.get(t, []):
            desc(c_, seen)
        return seen
    term = lambda go: ar.split_semicolons(ann.loc[ann.go_id.isin(desc(go)), "hgnc_id"].dropna())
    hs["SynGO_AZ"] = term("GO:0048786"); hs["SynGO_SV"] = term("GO:0008021")
    expr_strict = {k: sum(1 for h in mp.strict_human_hgnc if h and h in v) for k, v in hs.items()}
    mem = pd.read_csv(f"{MGIR}/audit/results/reference_memberships.tsv", sep="\t")
    expr_upper = {k: len(set(gg.human_symbol) & U) for k, gg in mem.groupby("reference")}
    ct = pd.read_csv(f"{A}/2026-09-29_cellwise_primary/results/LD/G2_class_tests_all.tsv", sep="\t"); ct = ct[(ct.setting == "main") & ct.contrast.str.startswith("Dp140")].set_index("set")
    for k in ["SFARI", "SynGO", "SynGO_post_only", "GENCC", "G2P_DD"]:
        ck.eq(f"strict expressed {k} = class test of the mirror", expr_strict[k], int(ct.loc[k, "n_in"]), src="LD/G2_class_tests_all.tsv")
    KEY = {"SFARI Gene Score 1 and Score 2": "SFARI", "SynGO synapse-annotated genes": "SynGO", "SynGO synapse organization": "SynGO_org", "SynGO postsynaptic-only": "SynGO_post_only",
           "SynGO presynaptic-only": "SynGO_pre_only", "SynGO presynaptic active zone": "SynGO_AZ", "SynGO synaptic vesicle": "SynGO_SV", "Gene2Phenotype, all panels": "G2P_all",
           "Gene2Phenotype, developmental-disorder panel": "G2P_DD", "GenCC neurodevelopmental-disorder genes": "GENCC", "ASD HTR2C+ sub-cluster differentially expressed genes": "Velmeshev"}
    ck.eq("v3 gene-set rows", list(base["Gene set"]), list(KEY), src="v3 Supplementary_Data_13.xlsx")
    cs, cu = "Expressed in PN_L6_Htr2c, MGI strict one-to-one ortholog in the set (n)", "Expressed in PN_L6_Htr2c, uppercase symbol in the set (n)"
    for k in base.index:
        kk = KEY[base.at[k, "Gene set"]]
        ck.eq(f"{kk}: genes with an HGNC identifier = v3 cell (resource unchanged)", int(base.at[k, "Genes with an HGNC identifier (n)"]), len(hs[kk]), src="analysis_01_reference_sets.hgnc_sets")
        base.at[k, cs] = expr_strict[kk]
        base.at[k, cu] = expr_upper.get(kk) if base.at[k, cu] is not None else None
    for c in base.columns:
        if c.endswith("(n)"):
            base[c] = [None if v is None or (isinstance(v, float) and math.isnan(v)) else int(v) for v in base[c]]
    sh0 = e3["sheets"][0]
    sh = dict(name="Gene sets", df=base.astype(object).where(base.notna(), None), columns=[(c["name"], c["definition"]) for c in sh0["columns"]], numfmt=v3["sheets"]["Gene sets"]["numfmt"], widths=v3["sheets"]["Gene sets"]["widths"],
              description=[r[2] for r in v3["readme"] if r[0] == "Sheet"][0], unit=sh0["unit"], tests=sh0["tests"],
              sources=list(sh0["sources"]) + [f"{A}/2026-09-03_full_reaudit/B_expressed_universe/expressed_universe_baseMean5.txt", f"{MGIR}/results/orthology_map.tsv", f"{MGIR}/audit/results/reference_memberships.tsv"], notes=sh0.get("notes", []))
    notes = [r[2] for r in v3["readme"] if r[0] == "Note"]
    # stage-3 audit (2026-10-22): the v3 note counts the universe genes without a strict one-to-one ortholog (311 of the 7,687);
    # the count of the rerun universe, from the same map (and = n - strict_1to1 of orthology_map_summary.json)
    n_no = int((mp.strict_human_hgnc == "").sum())
    osum = json.load(open(f"{MGIR}/results/orthology_map_summary.json"))["expressed_baseMean5"]
    ck.eq("universe genes without a strict ortholog = n - strict_1to1", (int(osum["n"]), n_no), (NC["univ"], int(osum["n"]) - int(osum["strict_1to1"])), src="orthology_map_summary.json")
    a311 = "and the 311 of them without a one-to-one human ortholog"
    assert sum(a311 in x for x in notes) == 1, notes
    notes = [x.replace(a311, f"and the {n_no:,} of them without a one-to-one human ortholog") for x in notes]
    abbrev = [r[2] for r in v3["readme"] if r[0] == "Abbreviations"][0]
    tests = [(r[1], r[2]) for r in v3["readme"] if r[0] == "Test"]
    unit = [r[2] for r in v3["readme"] if r[0] == "Independent unit"][0]
    finish(13, v3["title"], [sh], unit, tests, abbrev, notes, ck,
           [f"One sheet (11 rows); the two columns of expressed genes are recomputed on the {NC['univ']:,} expressed genes of the rerun; the source-list columns are unchanged."], extra=dict(dr_variant=DR.VARIANT))
