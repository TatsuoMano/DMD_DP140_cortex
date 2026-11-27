#!/usr/bin/env Rscript
# L06: writes the module gene sets by fixed rules (RERUN_PLAN.md 5-1 L06, 9 D-c and D-d). New script (stage 2,
# 2026-10-21); replaces the missing generator of Analysis/2026-09-03_full_reaudit/K_pb_modules/genesets/*.txt (GAPS 8).
#
# Rules (fixed before any main run; D-c settled by the replay of 2026-10-21, see review record stage2_wave1_server_core):
#   CW_Down, CW_Up   the DP140_loss_Down / DP140_loss_Up genes of the re-derived signature (L02w, DR_SIGNATURE), in the
#                    order of the signature file
#   PB_Down, PB_Up   per-animal DESeq2 mdx23 vs mdx52 (L03): padj < 0.05 and |log2FC| > 0.25 (Methods, the rule of the
#                    manuscript), log2FC > 0 (higher in mdx23 = lower in mdx52) = Down, < 0 = Up; written in C-locale order
#   PB_step          PB_Down or PB_Up genes that are also padj < 0.05 in mdx52 vs WT and not padj < 0.05 in mdx23 vs WT
#                    (NA padj = not significant); the Dp140-step pattern of the Supplementary Fig. 11b legend and of
#                    J_pseudobulk_primary/analysis_pseudobulk_primary.py line 110; C-locale order
#   PB_top12         the 12 genes with the smallest padj in mdx23 vs mdx52 (non-NA padj; ties by pvalue, then gene name),
#                    in that order (Supplementary Fig. 11a legend)
# The replay could not tell apart the candidate PB rules (padj < 0.05 alone; with |log2FC| > 0.25; with baseMean >= 5):
# on the old DESeq2 table all give the same 50 genes, and all step variants give the same 17. The Methods rule is the one
# fixed here; the other rules are computed on every run and written to L06_rule_audit.tsv (size and equality with the
# fixed set) so that a divergence on new data is visible. They are not used downstream.
# Names (D-d): the new sets carry no count. The frozen old sets (DR_OLD_GENESETS, sha256 checked against
# inputs_frozen/SHA256SUMS) are copied beside them with the suffix _old (CW_Down113_old, ..., PB_top12_by_padj_old), so
# that L07 scores both.
# Set sizes (audit stage-2 core review F02, 2026-10-21): L06_set_sizes.tsv lists every set written here (new and _old) with
# its number of genes and its status. A new set may be empty on new data (no gene passes its rule); it is still written
# (an empty file) and marked "not scorable: empty set", so that L07, G3a and C1 can leave that set alone and keep testing
# the others. The frozen _old sets are never empty (an empty one stops the step). L06 itself never stops on an empty new set.

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "_dr_env.R"))
sig_f <- dr_env("DR_SIGNATURE"); pb_dir <- dr_env("DR_PB_DIR"); old_dir <- dr_env("DR_OLD_GENESETS")
for (f in c(sig_f, file.path(pb_dir, paste0("01_DESeq2_PB_", c("mdx23_vs_mdx52", "mdx52_vs_WT", "mdx23_vs_WT"), ".csv"))))
  dr_check(file.exists(f), "input not found: ", f)
sg <- read.csv(sig_f, stringsAsFactors = FALSE)
ss <- fromJSON(file.path(dirname(sig_f), "signature_summary.json"))
dr_check(identical(dr_md5(sig_f), ss$signature_md5), "signature file differs from its signature_summary.json")
rd <- function(k) { x <- read.csv(file.path(pb_dir, paste0("01_DESeq2_PB_", k, ".csv")), stringsAsFactors = FALSE)
  dr_check(anyDuplicated(x$gene) == 0, "duplicated genes in DESeq2 ", k); x }
d <- rd("mdx23_vs_mdx52"); b <- rd("mdx52_vs_WT"); a <- rd("mdx23_vs_WT")
dr_check(setequal(d$gene, b$gene) && setequal(d$gene, a$gene), "the three DESeq2 tables cover different genes")
sig <- function(x, lfc = 0) !is.na(x$padj) & x$padj < 0.05 & abs(x$log2FoldChange) > lfc
csort <- function(g) sort(g, method = "radix")

pb_sel <- sig(d, 0.25)
sets <- list(
  CW_Down = sg$gene[sg$dp140_effect == "DP140_loss_Down"],
  CW_Up   = sg$gene[sg$dp140_effect == "DP140_loss_Up"],
  PB_Down = csort(d$gene[pb_sel & d$log2FoldChange > 0]),
  PB_Up   = csort(d$gene[pb_sel & d$log2FoldChange < 0]))
dr_check(length(sets$CW_Down) == ss$n_down && length(sets$CW_Up) == ss$n_up, "CW set sizes differ from signature_summary.json")
sigB <- b$gene[sig(b)]; sigA <- a$gene[sig(a)]
sets$PB_step <- csort(setdiff(intersect(c(sets$PB_Down, sets$PB_Up), sigB), sigA))
o12 <- d[!is.na(d$padj), ]; o12 <- o12[order(o12$padj, o12$pvalue, o12$gene, method = "radix"), ]
sets$PB_top12 <- head(o12$gene, 12)
dr_check(length(sets$PB_top12) == 12, "fewer than 12 genes with a padj")
if (nrow(o12) > 12 && o12$padj[12] == o12$padj[13]) dr_log("note: padj tie at the 12th/13th gene; broken by pvalue (",
                                                         signif(o12$pvalue[12], 4), " vs ", signif(o12$pvalue[13], 4), ")")
for (n in names(sets)) { f <- dr_out(file.path("genesets", paste0(n, ".txt"))); writeLines(sets[[n]], f); dr_log(n, length(sets[[n]]), "genes ->", f) }

# frozen old sets, copied with the suffix _old after their sha256 is checked against inputs_frozen/SHA256SUMS
sums <- read.table(file.path(DR$frozen, "SHA256SUMS"), col.names = c("sha256", "path"), stringsAsFactors = FALSE)
sums$path <- sub("^\\./", "", sums$path)
old_files <- list.files(old_dir, pattern = "\\.txt$", full.names = TRUE)
dr_check(length(old_files) == 6, "expected the 6 frozen old gene sets in ", old_dir)
for (f in old_files) {
  rel <- sub(paste0("^", normalizePath(DR$frozen), "/"), "", normalizePath(f))
  h <- system2("sha256sum", shQuote(f), stdout = TRUE); h <- sub(" .*$", "", h)
  dr_check(rel %in% sums$path && sums$sha256[sums$path == rel] == h, "frozen gene set ", f, " differs from SHA256SUMS")
  g <- readLines(f); g <- g[nzchar(g)]
  writeLines(g, dr_out(file.path("genesets", paste0(sub("\\.txt$", "", basename(f)), "_old.txt"))))
}

# audit of the candidate PB rules (not used downstream)
pb_alt <- list(padj_only = sig(d, 0), padj_lfc025 = pb_sel, padj_baseMean5 = sig(d, 0) & d$baseMean >= 5)
aud <- do.call(rbind, lapply(names(pb_alt), function(r) {
  s <- d$gene[pb_alt[[r]]]
  data.frame(set = "PB (Down + Up)", rule = r, n = length(s), n_down = sum(pb_alt[[r]] & d$log2FoldChange > 0),
             n_up = sum(pb_alt[[r]] & d$log2FoldChange < 0), equal_to_fixed = setequal(s, c(sets$PB_Down, sets$PB_Up)))
}))
st_alt <- list(fixed = sets$PB_step,
               lfc025_in_mdx52_vs_WT = csort(setdiff(intersect(c(sets$PB_Down, sets$PB_Up), b$gene[sig(b, 0.25)]), sigA)),
               opposite_sign_mdx52_vs_WT = {
                 bb <- b[match(c(sets$PB_Down, sets$PB_Up), b$gene), ]; dd <- d[match(c(sets$PB_Down, sets$PB_Up), d$gene), ]
                 csort(setdiff(bb$gene[sig(bb) & sign(bb$log2FoldChange) == -sign(dd$log2FoldChange)], sigA)) },
               without_mdx23_vs_WT_condition = csort(intersect(c(sets$PB_Down, sets$PB_Up), sigB)))
aud <- rbind(aud, do.call(rbind, lapply(names(st_alt), function(r) data.frame(set = "PB_step", rule = r, n = length(st_alt[[r]]),
             n_down = sum(st_alt[[r]] %in% sets$PB_Down), n_up = sum(st_alt[[r]] %in% sets$PB_Up), equal_to_fixed = setequal(st_alt[[r]], sets$PB_step)))))
dr_write_tsv(aud, "L06_rule_audit.tsv")
# F02: sizes and status of every set (new and frozen _old), read by L07 and, through the mirror, by G3a
old_sizes <- setNames(sapply(old_files, function(f) { g <- readLines(f); length(g[nzchar(g)]) }), sub("\\.txt$", "_old", basename(old_files)))
dr_check(all(old_sizes > 0), "a frozen old gene set is empty: ", paste(names(old_sizes)[old_sizes == 0], collapse = ","))
sz <- data.frame(set = c(names(sets), names(old_sizes)), kind = c(rep("new", length(sets)), rep("old", length(old_sizes))),
                 n_genes = c(as.integer(sapply(sets, length)), as.integer(old_sizes)), stringsAsFactors = FALSE)
sz$status <- ifelse(sz$n_genes == 0, "not scorable: empty set", "scorable")
for (k in sz$set[sz$n_genes == 0]) dr_log("note: new set", k, "is empty on this variant; written as an empty file, marked not scorable")
dr_write_tsv(sz, "L06_set_sizes.tsv")
rules <- list(variant = DR$variant, mode = DR$mode, signature = sig_f, signature_md5 = dr_md5(sig_f), deseq2_dir = pb_dir,
              deseq2_md5 = as.list(setNames(dr_md5(file.path(pb_dir, paste0("01_DESeq2_PB_", c("mdx23_vs_mdx52", "mdx52_vs_WT", "mdx23_vs_WT"), ".csv"))),
                                            c("mdx23_vs_mdx52", "mdx52_vs_WT", "mdx23_vs_WT"))),
              sizes = lapply(sets, length),
              rules = list(CW = "signature dp140_effect", PB = "padj < 0.05 & |log2FC| > 0.25 (mdx23 vs mdx52)",
                           PB_step = "PB & padj < 0.05 in mdx52 vs WT & not padj < 0.05 in mdx23 vs WT",
                           PB_top12 = "12 smallest padj in mdx23 vs mdx52 (ties: pvalue, gene)"),
              old_sets = setNames(lapply(old_files, function(f) length(readLines(f)[nzchar(readLines(f))])), sub("\\.txt$", "_old", basename(old_files))))
dr_write_json(rules, "L06_rules.json")
dr_session()
dr_log("L06 COMPLETE:", paste(names(sets), sapply(sets, length), sep = "=", collapse = " "))
