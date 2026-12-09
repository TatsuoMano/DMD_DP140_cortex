"""Replacements of build_supp_data_v4.py (the driver) for the stage-3 B1 copy. Imported by make_supp_copies.py."""


def reps():
    return [
        ('import sd4_h\nsd4_h.annotate(MAN)',
         'import sd4_h\nsd4_h.annotate(MAN)\nimport sd4_dr_r22\nsd4_dr_r22.apply(MAN)   # R22 (2026-12-09): changes after the final pre-submission check (each logged in the manifest, r22_patches)',
         1, "R22 (2026-12-09): text, row, column and sheet changes of the final pre-submission check applied to the built workbooks (sd4_dr_r22.py)"),
        ('import sd4_a, sd4_b, sd4_c, sd4_d, sd4_e, sd4_f, sd4_g, sd4_f2\nimport openpyxl',
         'import sd4_a, sd4_b, sd4_c, sd4_e, sd4_f, sd4_g\nimport sd4_dr_3, sd4_dr_4, sd4_dr_7, sd4_dr_8, sd4_dr_9, sd4_dr_11_13   # stage-3 B1 and F: parts built from the mirror\nimport openpyxl\nDEFERRED = {}   # key -> reason (none since stage-3 F: key 9 is built by sd4_dr_9)',
         1, "parts of the rerun; sd4_f2 (2026-10-05 server runs) replaced by sd4_dr_7 and sd4_dr_11_13; sd4_d (copies of the v3 regulon sheets with 2026-09 asserts) replaced by sd4_dr_9 (stage-3 F)"),
        ('REPORT = f"{V4}/report_supp_data_v4.md"', 'REPORT = drsupp.REPORT', 1, "report path through drsupp"),
        ('sd4_a.copy_unchanged()\nimport sd4_i\nsd4_i.add_background()   # 2026-10-15 (R14): genetic background sheets added to key 3 (final Supplementary Data 4)\nsd4_c.build5()\nsd4_c.build6()\nsd4_f2.build7()    # 2026-10-06: three GWAS (was a copy of v3)\nsd4_d.build9()\nsd4_f2.build11()   # 2026-10-06: two PGC rows added, ASD row rewritten (was a copy of v3)\nsd4_e.build12()\nsd4_a.build14()\nsd4_a.build15()\nsd4_b.build16()',
         'sd4_a.copy_unchanged()          # keys 1, 2, 10 (human data only), byte-identical to v3\nsd4_dr_3.build3()               # doublet calls, cell types, genetic background (rerun)\nsd4_dr_4.build4()               # cell-type proportions (rerun)\nsd4_c.build5()\nsd4_c.build6()\nsd4_dr_7.build7()               # scDRS (T02 of the rerun)\nsd4_dr_8.build8()               # CellChat pathway ranking (M11 of the rerun)\n'
         'sd4_dr_9.build9()               # regulons (L11, M12a-M12e2 of the rerun; stage-3 F; a failure stops the build)\n'
         'sd4_dr_11_13.build11()          # datasets and resources (two cells of the rerun)\nsd4_e.build12()\nsd4_dr_11_13.build13()          # curated gene sets (expressed counts of the rerun)\nsd4_a.build14()\nsd4_a.build15()\nsd4_b.build16()',
         1, "build order of the rerun; key 9 from sd4_dr_9 (stage-3 F; was deferred in B1)"),
        ('sd4_f2.annotate(MAN)\nsd4_g.dump_numbers(f"{V4}/extra2_numbers_check.json")', 'sd4_g.dump_numbers(drsupp.NUMBERS)\nMAN["text_rewrites"] = drsupp.text_log()\nMAN["deferred"] = DEFERRED',
         1, "numbers file through drsupp; the log of the count-phrase rewrites and the deferred keys in the manifest"),
        ('json.dump(out, open(MANIFEST, "w"), indent=1, ensure_ascii=False, default=str)\n',
         'json.dump(out, open(MANIFEST, "w"), indent=1, ensure_ascii=False, default=str)\n'
         '# stage-3 audit (2026-10-22): no old() mark may reach a workbook, and every count phrase must have a decision (DRTEXT_DECISIONS.tsv)\n'
         'for e in files:\n'
         '    _wb = openpyxl.load_workbook(e["file"], read_only=True)\n'
         '    for _ws in _wb.worksheets:\n'
         '        for _row in _ws.iter_rows(values_only=True):\n'
         '            assert not any(isinstance(_v, str) and (drsupp.OPEN in _v or drsupp.CLOSE in _v) for _v in _row), (e["key"], _ws.title, "old() mark left in a cell")\n'
         '    _wb.close()\n'
         '_unrev = drsupp.unreviewed()\n'
         'if _unrev:\n'
         '    print(f"[drtext] {len(_unrev)} count phrase(s) without a decision in {drsupp.DECISIONS_FILE} (not rewritten; listed in the manifest, text_sites):")\n'
         '    for _x in _unrev[:40]:\n'
         '        print(f"  {_x[\'site\']}  {_x[\'where\']}  {_x[\'context\']}")\n'
         '    if os.environ.get("DRTEXT_ALLOW_UNREVIEWED") != "1":\n'
         '        raise SystemExit("[drtext] unreviewed count phrases: add a decision (rewrite or keep, with a reason) for each site, or write the text through drsupp.old()")\n',
         1, "stage-3 audit: workbooks free of old() marks; build stops on a count phrase without a decision (DRTEXT_ALLOW_UNREVIEWED=1 only for the review run that lists the sites)"),
        ('assert [e["key"] for e in files] == list(range(1, 17)), [e["key"] for e in files]', 'assert [e["key"] for e in files] == [k for k in range(1, 17) if k not in DEFERRED], [e["key"] for e in files]', 1, "deferred keys allowed"),
        ('    v3 = count(f"{V3DIR}/Supplementary_Data_{e[\'key\']}.xlsx") if e["key"] <= 13 else None', '    v3 = None   # stage-3 B1: no comparison with the v3 workbooks (different data)', 1, "no v3 comparison"),
        ('out = dict(script=MAN["script"], generated_by="python3.13 build_supp_data_v4.py (parts sd4_common, sd4_a, sd4_b, sd4_c, sd4_d, sd4_e, sd4_f, sd4_g, sd4_h, sd4_f2)" + (" with F2_SCZ_DRY=1" if sd4_f2.F.DRY else ""),\n           dry_run_SCZ=bool(sd4_f2.F.DRY), dry_run_note=(sd4_f2.F.DRY_TAG if sd4_f2.F.DRY else ""),',
         'out = dict(script=MAN["script"], generated_by=f"DR_VARIANT={DR.VARIANT} python3.13 rerun/scripts/08_supplementary_data/build_supp_data_v4.py (stage-3 B1 copy; parts sd4_common, sd4_a, sd4_b, sd4_c, sd4_e, sd4_f, sd4_g, sd4_h and sd4_dr_3, 4, 7, 8, 9, 11_13, 12, 56)",\n           dry_run_SCZ=False, dry_run_note="", dr_variant=DR.VARIANT, dr_counts=drsupp.counts(), deferred=DEFERRED, text_rewrites=drsupp.text_log(), text_sites=drsupp.text_sites(),',
         1, "provenance of the rerun"),
        ('only23 = int((c1 & c2.reindex(d1.index) & ~c3.reindex(d1.index)).sum())\nassert only23 == 15, only23', 'only23 = int((c1 & c2.reindex(d1.index) & ~c3.reindex(d1.index)).sum())   # stage-3 B1: count of the mirror (was asserted as 15)', 1, "working-definition count of the mirror"),
        ('L = ["# Supplementary Data, fourth version (build keys 1 to 16)", "",', 'L = ["# Supplementary Data, fourth version (build keys 1 to 16), rebuilt from the doublet rerun (stage 3, B1)", "", f"Mirror: {DR.MIRROR} (DR_VARIANT={DR.VARIANT}). Deferred keys: {DEFERRED or \'none\'}.", "",', 1, "report header"),
        ('if sd4_f2.F.DRY:\n    L.insert(1, "")\n    L.insert(1, f"**{sd4_f2.F.DRY_TAG}.** Built with F2_SCZ_DRY=1: the schizophrenia values of keys 7, 11 and 12 come from the multi-ancestry primary file. Rebuild without the variable once the European-ancestry run has finished.")\n', '', 1, "no dry-run mode"),
        ('def change(k):\n    return {', 'def change(k):\n    return CHANGE_DR.get(k) or {', 1, "change descriptions of the rerun"),
        ('L = ["# Supplementary Data, fourth version', 'CHANGE_DR = {1: "None (byte-identical to v3; human data)", 2: "None (byte-identical to v3; human data)", 3: "Rebuilt from the doublet rerun: doublet calls, label transfer, relabeling, re-clustered clusters, display clusters and markers, marker detection, genetic background (sd4_dr_3)",\n'
         '             4: "Rebuilt from the rerun (sd4_dr_4)", 5: "Rebuilt from the rerun; the authors\' functional-group column not carried over", 6: "Rebuilt from the rerun (base sheet sd4_dr_56)", 7: "Rebuilt from T02 of the rerun (sd4_dr_7)", 8: "Rebuilt from M11 of the rerun (sd4_dr_8)",\n'
         '             9: "Rebuilt from the rerun (sd4_dr_9: the eight v3 sheets ported to the mirror, the nucleus-level and target-overlap sheets of sd4_d and the Test family rows of sd4_g.patch9 with the counts of the mirror)", 10: "None (byte-identical to v3; human data)", 11: "2026-10-15 cells with two cells recomputed from the rerun (sd4_dr_11_13)", 12: "Rebuilt from the rerun (sd4_dr_12 rows; sheets AUCell seeds, Earlier 8-animal design, Rerun comparison)",\n'
         '             13: "v3 cells with the expressed counts recomputed from the rerun", 14: "Rebuilt from the rerun", 15: "Rebuilt from the rerun", 16: "Rebuilt from the rerun"}\n'
         'L = ["# Supplementary Data, fourth version', 1, "change descriptions of the rerun"),
        ('    chk = f"{int(e[\'asserts\']):,}" + (" (v3 asserts, copied)" if e["key"] in sd4_a.UNCHANGED else "")', '    chk = f"{int(e[\'asserts\'] or 0):,}" + (" (v3 asserts, copied)" if e["key"] in sd4_a.UNCHANGED else "")', 1, "copied files"),
        ('      "2. The regulon target-overlap report (`LC/REPORT.md`) states 31 overlap genes for the 13 candidates; `G11b_overlap_genes_candidates13.tsv` has 30 rows. The sheets use the file.",',
         '      f"2. Key 9 is built from the tables of the mirror (sd4_dr_9); its counts are asserted against the logs and summaries that the steps wrote (LC/G11a_log.txt, LC/G11b_log.txt, regulon_depth/summary.txt, scenic_power/S3, crossspecies_mgi/summary.txt). The candidate detail file holds {sd4_dr_9.INFO[\'overlap\'][\'detail_rows\']} rows. The LC/REPORT.md of 2026-09 is not used.",',
         1, "key-9 discrepancy note of the 2026-09 data replaced (stage-3 F)"),
    ]
