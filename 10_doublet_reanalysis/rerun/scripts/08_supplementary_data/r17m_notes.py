"""R17m hand-over (2026-10-26): README notes and cells for settings that the shortened Methods (edits R17m-A and R17m-B,
the R17m review records, "Supplementary notes to add") no longer give.

Nothing is typed by hand. A value either is computed here from a source file (the DP427 lengths from the UCSC hg38 NCBI RefSeq
track of DMD; the removal rule of the class tests without segments from the analysis script of the mirror), or is a phrase of the
current Methods paragraph, read from the 'old' text of the edit that removes it (the Methods edit list of round R17m-A, not included; md5 recorded) and checked
to occur there once.

  adjust(n, notes)   README notes of key n, called at the end of sd4_common.extra_readme_notes (copy recipe):
                       key 10 (final Supplementary Data 1): a note on the full-length filter of the source study (review record R17m)
                       key 11 (final Supplementary Data 15): the BrainSpan note gains the detection rule (review record R17m)
  fctx_cell()        key 11, Datasets and resources, FCtx row, Labels and notes: the short-read matrices (review record R17m)
  removal_rule()     key 3 (final Supplementary Data 4): the removal rule of the sheet Class tests without segments (review record R17m)
"""
import hashlib, json, os, re

ROOT = (os.environ["DMD_ROOT"])
V4 = f"{ROOT}/Manuscript/Reviews/nc_rebuild_2026-09-28/v4"
EDITS_A = f"{V4}/edits_R17m_A.json"   # the Methods edit list of the manuscript round (not included)
REFSEQ = f"{ROOT}/Analysis/2026-09-03_full_reaudit/audit/data/gtex_v9_long_read/ucsc_hg38_ncbiRefSeq_DMD.json"
SOURCES = {}   # path -> md5, for the manifest and the report


def _md5(p):
    h = hashlib.md5(open(p, "rb").read()).hexdigest()
    SOURCES[os.path.relpath(p, ROOT)] = h
    return h


def _old(tag):
    _md5(EDITS_A)
    e = [x for x in json.load(open(EDITS_A, encoding="utf8")) if x["tag"] == tag]
    assert len(e) == 1, tag
    return e[0]["old"]


def _phrase(tag, s):
    """A phrase of the Methods paragraph that the edit removes; it must occur there once."""
    o = _old(tag)
    assert o.count(s) == 1, (tag, s)
    return s


def dp427_lengths():
    """Genomic span (Mb, one decimal) and transcript length (kb, integer) of NM_000109.4 (DP427) from the UCSC hg38 ncbiRefSeq
    track; checked against the values of the Methods sentence removed by R17m-A03."""
    _md5(REFSEQ)
    d = json.load(open(REFSEQ))

    def walk(x):
        if isinstance(x, dict):
            if str(x.get("name", "")).startswith("NM_000109."):
                yield x
            for v in x.values():
                yield from walk(v)
        elif isinstance(x, list):
            for v in x:
                yield from walk(v)
    t = list(walk(d))
    assert len(t) == 1 and t[0]["name"] == "NM_000109.4", [x.get("name") for x in t]
    t = t[0]
    st = [int(a) for a in str(t["exonStarts"]).strip(",").split(",")]; en = [int(a) for a in str(t["exonEnds"]).strip(",").split(",")]
    span_mb = round((int(t["txEnd"]) - int(t["txStart"])) / 1e6, 1); tx_kb = round(sum(b - a for a, b in zip(st, en)) / 1e3)
    _phrase("R17m-A03", f"DP427 spanned {span_mb} Mb of genome and {tx_kb} kb of transcript")
    return span_mb, tx_kb


def fl_note():
    span_mb, tx_kb = dp427_lengths()
    _phrase("R17m-A03", "The source study's full-length filter (cap analysis of gene expression and poly(A) evidence) was not applied")
    _phrase("R17m-A03", "so a call reported a transcript initiated at the promoter of that isoform and not a complete molecule")
    return ("The full-length filter of the source study (cap analysis of gene expression and poly(A) evidence) was not applied. "
            f"DP427 spans {span_mb} Mb of genome and {tx_kb} kb of transcript, and the filter would discard the 3′-biased reads that carry "
            "most of the locus signal, so a call reports a transcript initiated at the promoter of that isoform and not a complete molecule.")


def brainspan_rule():
    return _phrase("R17m-A11", "A sample detected the DP140 first exon when its RPKM was above zero") + "."


def fctx_cell(old):
    _phrase("R17m-A04", "Cell Ranger 3.1.0 [@zheng2017] (reference package and intron handling not reported)")
    _phrase("R17m-A04", "and were not reprocessed here")
    add = "Short-read count matrices as produced by the source study with Cell Ranger 3.1.0 (reference package and intron handling not reported) and not reprocessed."
    assert add not in old, old
    return old.rstrip().rstrip(".") + ". " + add


def removal_rule(script):
    """The rule of analysis_class_tests_without_segments.py (copy in the mirror), parsed from the script: the two fixed regions,
    the depth, the allele fractions of the lines and of the wild-type animals, and the distance to a line-specific site."""
    _md5(script)
    s = open(script).read()
    m13 = re.findall(r'\("chr13", ([\d.]+)e6, ([\d.]+)e6, "mdx52 chr13 Homer1-Iqgap2', s)
    mx = re.findall(r'\("chrX", ([\d.]+)e6, ([\d.]+)e6, "both, around Dmd"\)', s)
    dep = re.findall(r"d = d\[d\.depth >= (\d+)\]", s)
    afl = re.findall(r"mu\[mu >= ([\d.]+)\]", s)
    afw = re.findall(r"wt\[k\] < ([\d.]+)\]", s)
    win = re.findall(r'\(c, p - (\d+)e6, p \+ (\d+)e6, "within', s)
    assert all(len(x) == 1 for x in (m13, mx, dep, afl, afw, win)), (m13, mx, dep, afl, afw, win)
    assert win[0][0] == win[0][1]
    f1 = lambda v: f"{float(v):.1f}"; f0 = lambda v: f"{float(v):g}"
    words = {2: "two", 3: "three", 4: "four", 5: "five"}
    return dict(chr13=(f1(m13[0][0]), f1(m13[0][1])), chrx=(f0(mx[0][0]), f0(mx[0][1])), depth=words[int(dep[0])], af_line=afl[0], af_wt=afw[0], mb=win[0][0])


def adjust(n, notes):
    n = int(n)
    if n == 10:
        t = fl_note()
        assert not any(t[:60] in x for x in notes)
        return list(notes) + [t]
    if n == 11:
        rule = brainspan_rule(); out = []; k = 0
        for x in notes:
            if x.startswith("BrainSpan:") and rule not in x:
                x = x.rstrip() + " " + rule; k += 1
            out.append(x)
        assert k == 1, k
        return out
    return notes
