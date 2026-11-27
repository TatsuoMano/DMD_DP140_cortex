"""drsets: variant-aware gene sets, set sizes, cell types and labels for the retargeted local scripts of stage 2 wave 2
(the local steps outside the core: M01, M02 rest, M03, M04, M05, M07 rest, M08, M09, M10, M13, M14, M15).

Written 2026-10-21 for RERUN_PLAN.md 3-2 and 5-3 (wave 2, local rest). It reads only through drpaths (the mirror of
$DR_VARIANT, the frozen old inputs), so the run-time guard of drpaths applies to everything read here.

Two kinds of mirror (drpaths.REPLAY_VARIANTS):
  replay mirrors (replay, replay_e2e)   the old object; every old count (136, 113, 23, 50, 31, 19, 3,482, 7,687 ...) must be
                                        reproduced, so the old asserts stay and are checked here; labels keep the old
                                        count-bearing names, so outputs are byte-identical to the 2026-09 files
  new-data mirrors (main, r05, r15, noreinst, smoke)
                                        counts come from the files of the same mirror: signature_summary.json (L02w) for the
                                        cell-wise signature, L06_set_sizes.tsv and the L06 gene-set files for the module and
                                        pseudo-bulk sets, dr_manifest.json (L00) for nuclei and cell types; labels lose the
                                        counts (RERUN_PLAN 3-2: "CW_Down", not "CW_Down113"); comparisons with old values are
                                        never made (a check against an old output is skipped with a message, a check against
                                        an output of the same mirror is kept)
"""
import os, re, json
import pandas as pd
import drpaths as DR

F3 = "2026-04-27_results_inventory/F3_DP140_effect_genes/F3_v5_DP140_effect_136.csv"
SIGSUM = "2026-04-27_results_inventory/F3_DP140_effect_genes/signature_summary.json"
PB_DIR = "2026-06-12_server_analysis/results"
K = "2026-09-03_full_reaudit/K_pb_modules"
OLD_COUNTS = dict(cw_down=113, cw_up=23, cw_called=136, pb_all=50, pb_down=31, pb_up=19, universe5=7687, pn=3482)


def replay():
    """True in the replay mirrors (old object, old counts and names)."""
    return DR.VARIANT in DR.REPLAY_VARIANTS


def naming():
    """Module-column naming of the mirror: 'new' when L06 wrote genesets/CW_Down.txt (server L06, RERUN_PLAN 3-2; also the
    replay_e2e mirror), else 'old' (the 2026-09 outputs of the replay mirror)."""
    return "new" if os.path.exists(os.path.join(DR.MIRROR, K, "genesets", "CW_Down.txt")) else "old"


# old module column -> new module column (RERUN_PLAN 3-2); the frozen old sets are scored under <old>_old
NEW_OF = {"CW_Down113": "CW_Down", "CW_Up23": "CW_Up", "PB_Down31": "PB_Down", "PB_Up19": "PB_Up", "PB_step17": "PB_step",
          "PB_top12_by_padj": "PB_top12"}


def mod(old):
    """Module column of the mirror for an old column name: identity in the old naming, the new name otherwise."""
    return old if naming() == "old" else NEW_OF[old]


def mod_with_old(olds):
    """The module columns a per-set analysis runs over: the old names (old naming), or the new names followed by the frozen
    old sets with the suffix _old (new naming; RERUN_PLAN 5-3 M02: new and old sets in separate rows/columns)."""
    if naming() == "old":
        return list(olds)
    return [NEW_OF[o] for o in olds] + [o + "_old" for o in olds]


def set_sizes():
    """{set: n_genes} of the mirror. New naming: L06_set_sizes.tsv, each size checked against its gene-set file; old naming:
    the gene-set files."""
    gdir = os.path.join(DR.mirror(K + "/genesets"))
    files = {f[:-4]: len([l for l in open(os.path.join(gdir, f)).read().split() if l]) for f in os.listdir(gdir) if f.endswith(".txt")}
    if naming() == "new":
        sz = pd.read_csv(DR.mirror(K + "/L06_set_sizes.tsv"), sep="\t").set_index("set")
        assert set(sz.index) == set(files), ("L06_set_sizes.tsv and the gene-set files of the mirror differ", sorted(set(sz.index) ^ set(files)))
        for s, n in files.items():
            assert int(sz.loc[s, "n_genes"]) == n, (s, "L06_set_sizes.tsv and the gene-set file differ")
    return files


def scorable(sets):
    """The sets of the list that are not empty (an empty new set is 'not scorable: empty set', audit F02); a frozen _old set
    or an old-naming set must never be empty."""
    sz = set_sizes()
    out = []
    for s in sets:
        assert s in sz, (s, "no gene-set file in the mirror")
        if sz[s] == 0:
            assert naming() == "new" and not s.endswith("_old"), (s, "a frozen or old-naming set is empty")
            print(f"[drsets] {s}: not scorable: empty set (L06); left out")
            continue
        out.append(s)
    return out


def signature():
    """The called genes of the cell-wise signature of the mirror (L02w; in the replay mirror the old 136) with the counts.
    Replay mirrors: the old 113/23 are asserted. New-data mirrors: the counts must equal signature_summary.json."""
    f = pd.read_csv(DR.mirror(F3))
    f = f[f.dp140_effect != "NS"].copy()
    nd, nu = int((f.dp140_effect == "DP140_loss_Down").sum()), int((f.dp140_effect == "DP140_loss_Up").sum())
    assert nd + nu == len(f) and f.gene.is_unique, "signature: only DP140_loss_Down/Up besides NS, unique genes"
    if replay():
        assert (nd, nu) == (OLD_COUNTS["cw_down"], OLD_COUNTS["cw_up"]), ("replay mirror: the old 113/23", nd, nu)
    else:
        s = json.load(open(DR.mirror(SIGSUM)))
        assert (nd, nu, nd + nu) == (int(s["n_down"]), int(s["n_up"]), int(s["n_called"])), \
            ("signature_summary.json and the signature of the mirror differ", (nd, nu), s)
    return f.reset_index(drop=True), dict(down=nd, up=nu, called=nd + nu)


def pb_mask(pb):
    """PB query rule: padj < 0.05 (the 2026-09 rule, replay mirrors) or padj < 0.05 and |log2FC| > 0.25 (the fixed L06 rule,
    new-data mirrors; on the old table both give the same 50 genes, addendum 3)."""
    p = pd.to_numeric(pb["padj"], errors="coerce")
    if replay():
        return p < 0.05
    return (p < 0.05) & (pd.to_numeric(pb["log2FoldChange"], errors="coerce").abs() > 0.25)


def pb_sets(pb=None):
    """(all, down, up) PB query genes (mouse symbols as in the table) of the mirror's DESeq2 mdx23 vs mdx52 table. Replay
    mirrors: 50/31/19 asserted. New-data mirrors: Down/Up must equal the L06 files PB_Down/PB_Up of the same mirror."""
    if pb is None:
        pb = pd.read_csv(DR.mirror(PB_DIR + "/01_DESeq2_PB_mdx23_vs_mdx52.csv")).drop_duplicates("gene")
    s = pb[pb_mask(pb)]
    allg, down, up = set(s.gene), set(s.gene[s.log2FoldChange > 0]), set(s.gene[s.log2FoldChange < 0])
    if replay():
        assert (len(allg), len(down), len(up)) == (50, 31, 19), ("replay mirror: the old 50/31/19", len(allg), len(down), len(up))
    else:
        for k, v in (("PB_Down", down), ("PB_Up", up)):
            g = set(l for l in open(DR.mirror(f"{K}/genesets/{k}.txt")).read().split() if l)
            assert g == v, (k, "the PB rule on the DESeq2 table and the L06 gene set of the mirror differ")
    return allg, down, up


def universe5():
    """The expressed universe (baseMean >= 5) of the mirror (M06u). Replay mirrors: 7,687 asserted."""
    u = set(l.strip() for l in open(DR.mirror("2026-09-03_full_reaudit/B_expressed_universe/expressed_universe_baseMean5.txt")) if l.strip())
    if replay():
        assert len(u) == OLD_COUNTS["universe5"], len(u)
    return u


def allowed_types():
    """Cell types of the per-type analyses (RERUN_PLAN 2-1: never taken from the data): allowed_cell_types of the L00
    manifest, or (replay mirror built from old outputs by M00) the 20 old types of n_by_cell_type."""
    m = DR.manifest()
    if "allowed_cell_types" in m:
        return list(m["allowed_cell_types"])
    if "n_by_cell_type" in m and replay():
        return sorted(m["n_by_cell_type"])
    raise SystemExit("[drsets] dr_manifest.json names no allowed cell types")


def zero_animal_types():
    return list(DR.manifest().get("types_zero_animal", []))


# Count-bearing labels of the 2026-09 scripts -> count-free labels for new-data mirrors (RERUN_PLAN 3-2; audit F03).
# Tokens (bounded by non-alphanumerics; a token followed by _old is a frozen old set and keeps its count), then phrases.
# Replay mirrors keep every label unchanged.
_TOKENS = [
    ("cellwise136_Down113", "cellwise_Down"), ("cellwise136_Up23", "cellwise_Up"), ("cellwise136_full", "cellwise_full"),
    ("cellwise136", "cellwise"), ("cellwise_136", "cellwise"), ("cellwise_Down_113", "cellwise_Down"), ("cellwise_Up_23", "cellwise_Up"),
    ("PB50_in_cellwise_40", "PB_in_cellwise"), ("PB50_Down", "PB_Down"), ("PB50_Up", "PB_Up"), ("PB50", "PB"), ("PB_edgeR_3", "PB_edgeR"),
    ("CW_Down113", "CW_Down"), ("CW_Up23", "CW_Up"), ("PB_Down31", "PB_Down"), ("PB_Up19", "PB_Up"), ("PB_step17", "PB_step"),
    ("PB_top12_by_padj", "PB_top12"),
    ("136_full", "CW_full"), ("Down_113", "CW_Down"), ("Up_23", "CW_Up"), ("Down113", "Down"), ("Up23", "Up"), ("all136", "all"),
    ("PB Down-31", "PB Down"), ("PB Up-19", "PB Up"), ("Down-113", "Down"), ("Up-23", "Up"), ("Down-31", "PB Down"), ("Up-19", "PB Up"),
    ("PB17", "PB_pattern"), ("Down31", "PB_Down"), ("down113", "down"), ("up23", "up"),
    ("alias113", "alias"), ("alias23", "alias"), ("original108", "original"), ("original21", "original"),
    ("DESeq2_FDR50", "DESeq2_FDR"), ("edgeR_FDR5", "edgeR_FDR"), ("S136", "CW"),
]
_PHRASES = [
    (r"\b136-gene\b", "cell-wise-set"), (r"\b50-gene\b", "PB-set"), (r"\bthe 136\b", "the cell-wise set"), (r"\bthe 50\b", "the PB set"),
    (r"\bof the 136\b", "of the cell-wise set"), (r"\bof the 50\b", "of the PB set"), (r"\bstep-17\b", "step"), (r"\b136 genes\b", "cell-wise genes"),
    (r"\bcell-wise 136\b", "cell-wise set"), (r"\bPB50\b", "PB"), (r"\bMAGMA 136\b", "MAGMA set"),
]


def label(s):
    """A label of an output: unchanged in the replay mirrors; without the old counts in new-data mirrors."""
    if replay() or not isinstance(s, str):
        return s
    for a, b in _TOKENS:
        s = re.sub(r"(?<![A-Za-z0-9])" + re.escape(a) + r"(?![A-Za-z0-9]|_old)", b, s)
    for a, b in _PHRASES:
        s = re.sub(a, b, s)
    return s


def label_key(k):
    """A key or column name: label() plus a bare 136 between underscores dropped (kept_136_same_def -> kept_same_def)."""
    if replay() or not isinstance(k, str):
        return k
    return label(re.sub(r"_136(?=_|$)", "", k))


def relabel_frame(df, cols=None):
    """label() over the string cells (and the column names) of a table; identity in the replay mirrors."""
    if replay():
        return df
    df = df.rename(columns=lambda c: label_key(c) if isinstance(c, str) else c)
    for c in (cols if cols is not None else [c for c in df.columns if df[c].dtype == object or pd.api.types.is_string_dtype(df[c])]):
        df[c] = df[c].map(lambda v: label(v) if isinstance(v, str) else v)
    return df


def old_reference(path, what):
    """An old output read only as a reproduction reference (not an input of a computed value); path = DR.mirror(rel,
    must_exist=False). Replay mirrors: required (placed by M00 from the original folder, step local_ref of
    dr_fetch_map.tsv). New-data mirrors: None, and the caller skips the comparison with a message (a comparison with old
    values would fail by design)."""
    if replay():
        if not os.path.exists(path):
            raise SystemExit(f"[drsets] replay mirror lacks the old reference {path} ({what})")
        return path
    print(f"[drsets] {what}: reproduction check against the old output {os.path.relpath(path, DR.MIRROR)} NOT RUN in the {DR.VARIANT} mirror")
    return None


def same_mirror_reference(path, what):
    """An output of another local step of the same mirror used as a consistency check (e.g. M04 for G16); path =
    DR.mirror(rel, must_exist=False). Required in every mirror (audit wave-2 review F15, 2026-10-21): a consistency check
    within the same run is not optional on new data, so an absent reference stops the step ("pending: run its producing step
    first"; run_local.py ORDER_FULL runs the producers first). Unlike old_reference, it never compares with old values."""
    if os.path.exists(path):
        return path
    raise SystemExit(f"[drsets] PENDING: {what}: {os.path.relpath(path, DR.MIRROR)} absent in the {DR.VARIANT} mirror; "
                     "run its producing step first (the same-run consistency check is required in every mirror)")
