#!/usr/bin/env Rscript
# 01 Corrected doublet calls, per animal (2026-10-20). Settings: PREREGISTRATION.md section 2 and addendum 1 (A1, A2, A4, A5).
#
# Replaces the DoubletFinder block of 030_gene_count_processing_sciRNAseq_DbFinder.R (lines 278-311). The error there was
# line 284, `bcmvn$pK[which.max(bcmvn$BCmetric)] |> as.numeric()`, which passed the factor level code (33) as pK.
# Here pK is taken as a value (as.numeric(as.character(...))), the calls run per animal (12 runs), pANN is computed once
# per animal and reused for the three expected rates, and scDblFinder runs as a cross-check.
#
# Random numbers (addendum A4, audit F01): RNGkind("L'Ecuyer-CMRG") is set below before any set.seed, and paramSweep_v3
# always uses DF_SWEEP_CORES = 6 fork workers (mclapply hands each worker its own L'Ecuyer stream, so the artificial
# doublets are reproducible for a fixed seed and worker count). The seed of each animal is 20261020 + animal index, set
# before paramSweep_v3, before doubletFinder_v3 and before scDblFinder. BLAS/OpenMP threads are set to 1 here (the driver
# also exports 1 for this step), so the 6 workers stay within the 8-thread cap.
#
# pK (section 2, addendum A5): the pK with the largest BCmetric, as a value. When several pK tie for the maximum, the
# smallest of them is used (which.max on the grid sorted by pK). Flags in the per-animal table:
#   edge_grid            maximum at either end of the grid DoubletFinder actually tested (0.005 and 0.30 at these counts)
#   edge_prereg_literal  maximum at 0.0005 or 0.30, as written in the preregistration (reported)
#   n_tied_max           number of pK values sharing the maximum
#   edge_for_rule        edge_grid | n_tied_max > 1: the flag rule 3-1a counts (a tie counts as an edge, section 2)
# pANN (addendum A2): pANN is the share of artificial doublets among k neighbours, so it takes at most k + 1 values.
#   nCells_total = n + round(n / (1 - pN) - n) and k = round(nCells_total * pK), exactly as doubletFinder_v3 2.0.3 computes
#   them (function body read on ncnp-linux); both are written per animal, with the addendum threshold
#   pANN_distinct_required_addendum = min(100, ceiling((k + 1) / 2)).
# nExp = round(rate * n * (1 - homotypic proportion)), one rounding (R rounds half to even), as section 2 states.
# Ties at the pANN boundary (addendum A5, audit R09): doubletFinder_v3 calls the nExp nuclei with the largest pANN, through
# order(pANN, decreasing = TRUE)[1:nExp]. R's order is stable, so nuclei tied at the boundary are taken in their order in the
# animal's subset, which is their order in the frozen QC object (asserted below for a full run). The selection is the
# package default and is not changed. For each rate (5, 10, 15%) the per-animal table records the boundary pANN
# (pANN_threshold_<rate>, the smallest pANN among the doublets), the nuclei above it (n_above_threshold_<rate>), the nuclei
# tied at it (n_tied_at_threshold_<rate>) and the number taken from the tie (n_taken_from_tie_<rate> = nExp - above).
#
# Inputs (read only, md5 checked): R_output/seurat_object_original.rds, R_output/seurat_object_withCelltype.rds
# Outputs (under --out, never overwritten):
#   01_doublet_calls_per_nucleus.tsv   one row per QC-passed nucleus
#   01_doublet_calls_per_animal.tsv    one row per animal
#   01_bcmvn_<animal>.tsv, 01_sweep_stats_<animal>.tsv, 01_bcmvn_curves.pdf
#   01_doublet_calls.log, 01_doublet_calls_sessionInfo.txt
#
#   Rscript 01_doublet_calls.R --out <dir under OUT_ROOT> [--threads 8] [--animals all|WT_1,...] [--max_nuclei 0]
# --threads must be >= 6 (the sweep's fixed worker count) and <= 8.
# --max_nuclei > 0 draws that many nuclei at random from each selected animal (smoke test only; not a result).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "_common.R"))
RNGkind(DF_RNG_KIND)   # before any set.seed (F01)
args <- parse_args(list(out = file.path(OUT_ROOT, "stage1"), threads = "8", animals = "all", max_nuclei = "0"))
threads <- as.integer(args$threads)
stop_if(is.na(threads) || threads > 8 || threads < DF_SWEEP_CORES, "threads must be ", DF_SWEEP_CORES, "-8 (the sweep uses ", DF_SWEEP_CORES, " workers)")
max_nuclei <- as.integer(args$max_nuclei); stop_if(is.na(max_nuclei) || max_nuclei < 0, "max_nuclei must be >= 0")
args$out <- prep_out_dir(args$out)
# one BLAS/OpenMP thread in this process and in every worker (fork workers inherit it; PSOCK workers read the env)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OMP_THREAD_LIMIT = "1")
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) { RhpcBLASctl::blas_set_num_threads(1); RhpcBLASctl::omp_set_num_threads(1) }
zz <- file(out_path(args$out, "01_doublet_calls.log"), open = "wt")
sink(zz, split = TRUE); sink(zz, type = "message")
suppressMessages({library(Seurat); library(Matrix); library(DoubletFinder); library(scDblFinder); library(SingleCellExperiment)})
t0 <- Sys.time()
logf("start 01_doublet_calls; out =", args$out, "; threads =", threads, "; animals =", args$animals, "; max_nuclei =", max_nuclei)
logf("RNG kind:", paste(RNGkind(), collapse = " / "), "; paramSweep_v3 workers:", DF_SWEEP_CORES, "; BLAS threads:",
     if (requireNamespace("RhpcBLASctl", quietly = TRUE)) RhpcBLASctl::blas_get_num_procs() else Sys.getenv("OPENBLAS_NUM_THREADS"))
stop_if(RNGkind()[1] != DF_RNG_KIND, "RNG kind is not ", DF_RNG_KIND)
if (max_nuclei > 0 || args$animals != "all") logf("SMOKE-TEST SETTINGS: the values below are not results")
logf("versions: Seurat", as.character(packageVersion("Seurat")), "DoubletFinder", as.character(packageVersion("DoubletFinder")),
     "scDblFinder", as.character(packageVersion("scDblFinder")))
stop_if(as.character(packageVersion("DoubletFinder")) != "2.0.3", "DoubletFinder must be 2.0.3")
stop_if(as.character(packageVersion("scDblFinder")) != "1.16.0", "scDblFinder must be 1.16.0")

o <- load_qc_object()
logf("QC-passed nuclei:", ncol(o), "(asserted", N_QC_EXPECTED, ")")
old <- read_frozen_rds(OBJ_OLD)
stop_if(ncol(old) != N_OLD_EXPECTED, "old object has ", ncol(old), " nuclei")
lab <- old_labels(old); rm(old); invisible(gc())
stop_if(!all(lab$barcode %in% colnames(o)), "old nuclei missing from the QC set")
o$in_old_set <- colnames(o) %in% lab$barcode
o$old_cell_type <- lab$old_cell_type[match(colnames(o), lab$barcode)]
o$old_cluster <- lab$old_cluster[match(colnames(o), lab$barcode)]
logf("in old set:", sum(o$in_old_set), "; not in old set:", sum(!o$in_old_set))

animals <- if (args$animals == "all") ANIMALS else strsplit(args$animals, ",")[[1]]
stop_if(!all(animals %in% ANIMALS) || anyDuplicated(animals) > 0, "unknown or repeated animal")

pdf(out_path(args$out, "01_bcmvn_curves.pdf"), width = 6, height = 4)
curve_dev <- dev.cur()
per_nucleus <- list(); per_animal <- list()

for (a in animals) {
  ta <- Sys.time()
  idx <- match(a, ANIMALS); seed <- SEED_BASE + idx
  cells <- colnames(o)[o$Sample == a]
  if (max_nuclei > 0 && length(cells) > max_nuclei) { set.seed(seed); cells <- sort(sample(cells, max_nuclei)) }
  s <- subset(o, cells = cells)
  n <- ncol(s)
  # full run: the animal's nuclei in their order in the frozen QC object (the order that resolves pANN ties)
  if (max_nuclei == 0) stop_if(!identical(colnames(s), colnames(o)[o$Sample == a]), a, ": nucleus order differs from the QC object")
  logf(a, ": index", idx, "seed", seed, "nuclei", n)
  # Preprocessing that DoubletFinder 2.0.3 replays from s@commands (NormalizeData, FindVariableFeatures, ScaleData, RunPCA)
  s <- NormalizeData(s, verbose = FALSE)
  s <- FindVariableFeatures(s, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  s <- ScaleData(s, verbose = FALSE)
  s <- RunPCA(s, npcs = max(DF_PCS), verbose = FALSE)

  # pK sweep, seeded
  set.seed(seed)
  sweep_res <- paramSweep_v3(s, PCs = DF_PCS, sct = FALSE, num.cores = DF_SWEEP_CORES)
  sweep_stats <- summarizeSweep(sweep_res, GT = FALSE)
  rm(sweep_res); invisible(gc())
  pdf(NULL); bcmvn <- find.pK(sweep_stats); invisible(dev.off()); dev.set(curve_dev)
  bcmvn$pK_value <- as.numeric(as.character(bcmvn$pK))
  bcmvn <- bcmvn[order(bcmvn$pK_value), ]
  stop_if(anyNA(bcmvn$pK_value) || anyDuplicated(bcmvn$pK_value) > 0 || !all(is.finite(bcmvn$BCmetric)), a, ": malformed BCmvn table")
  imax <- which.max(bcmvn$BCmetric)                 # ties: the first (smallest pK) maximum, used as is (addendum A5)
  pK <- bcmvn$pK_value[imax]
  n_max <- sum(bcmvn$BCmetric == max(bcmvn$BCmetric))
  edge_grid <- imax %in% c(1L, nrow(bcmvn))         # maximum at either end of the grid DoubletFinder actually tested
  edge_literal <- any(abs(pK - PK_PREREG_EDGES) < 1e-12)  # maximum at 0.0005 or 0.30, as written in the preregistration
  edge_for_rule <- edge_grid || n_max > 1           # rule 3-1a: a tied maximum counts as an edge (F02)
  stop_if(!(is.finite(pK) && pK > 0 && pK <= 0.3), a, ": pK out of range: ", pK)
  logf(a, ": grid", min(bcmvn$pK_value), "-", max(bcmvn$pK_value), "(", nrow(bcmvn), "values ); pK =", pK,
       "; BCmetric max", signif(max(bcmvn$BCmetric), 4), "; ties", n_max, "; edge(grid)", edge_grid, "; edge(0.0005/0.30)", edge_literal,
       "; edge for rule 3-1a", edge_for_rule)
  write_tsv(transform(bcmvn, animal = a, selected = seq_len(nrow(bcmvn)) == imax), out_path(args$out, paste0("01_bcmvn_", a, ".tsv")))
  write_tsv(transform(sweep_stats, animal = a), out_path(args$out, paste0("01_sweep_stats_", a, ".tsv")))
  plot(bcmvn$pK_value, bcmvn$BCmetric, type = "b", pch = 16, cex = 0.6, xlab = "pK", ylab = "BCmetric",
       main = sprintf("%s (n=%d): pK=%g%s%s", a, n, pK, if (edge_grid) ", grid edge" else "", if (n_max > 1) ", tie" else ""))
  abline(v = pK, lty = 2, col = "grey40")

  # Homotypic proportion from the animal's old cell_type labels (non-missing)
  labs <- s$old_cell_type[!is.na(s$old_cell_type)]
  hom <- modelHomotypic(labs)
  nexp_raw <- round(DF_RATES * n)
  nexp <- round(DF_RATES * n * (1 - hom))
  names(nexp) <- names(DF_RATES)
  logf(a, ": homotypic proportion", signif(hom, 4), "from", length(labs), "labelled nuclei; nExp", paste(names(nexp), nexp, sep = "=", collapse = " "))

  # DoubletFinder: pANN once (primary rate), then reuse it for the other rates
  set.seed(seed)
  s <- doubletFinder_v3(s, PCs = DF_PCS, pN = DF_PN, pK = pK, nExp = nexp[[PRIMARY_RATE]], reuse.pANN = FALSE, sct = FALSE)
  pann_col <- grep("^pANN_", colnames(s@meta.data), value = TRUE)
  stop_if(length(pann_col) != 1, a, ": expected one pANN column, found ", length(pann_col))
  calls <- list()
  calls[[PRIMARY_RATE]] <- s@meta.data[[grep("^DF.classifications_", colnames(s@meta.data), value = TRUE)[1]]]
  for (r in setdiff(names(DF_RATES), PRIMARY_RATE)) {
    before <- colnames(s@meta.data)
    s <- doubletFinder_v3(s, PCs = DF_PCS, pN = DF_PN, pK = pK, nExp = nexp[[r]], reuse.pANN = pann_col, sct = FALSE)
    newcol <- setdiff(colnames(s@meta.data), before)
    stop_if(length(newcol) != 1, a, ": expected one new classification column for ", r)
    calls[[r]] <- s@meta.data[[newcol]]
  }
  pann <- s@meta.data[[pann_col]]
  dbl <- lapply(calls, function(x) x == "Doublet")
  stop_if(!all(sapply(names(nexp), function(r) sum(dbl[[r]]) == nexp[[r]])), a, ": call counts differ from nExp")
  stop_if(any(dbl$r05 & !dbl$r10) || any(dbl$r10 & !dbl$r15), a, ": calls are not nested across rates")
  bnd <- list()   # boundary of the pANN ranking at each rate (R09)
  for (r in names(DF_RATES)) {
    th <- min(pann[dbl[[r]]]); ab <- sum(pann > th)
    stop_if(!all(dbl[[r]][pann > th]) || any(dbl[[r]][pann < th]), a, ": calls at ", r, " are not the top pANN nuclei")
    bnd[[paste0("pANN_threshold_", r)]] <- th; bnd[[paste0("n_above_threshold_", r)]] <- ab
    bnd[[paste0("n_tied_at_threshold_", r)]] <- sum(pann == th); bnd[[paste0("n_taken_from_tie_", r)]] <- sum(dbl[[r]]) - ab
  }
  logf(a, ": pANN boundary per rate:", paste(sprintf("%s threshold %.4g, above %d, tied %d, taken from tie %d", names(DF_RATES),
       unlist(bnd[paste0("pANN_threshold_", names(DF_RATES))]), unlist(bnd[paste0("n_above_threshold_", names(DF_RATES))]),
       unlist(bnd[paste0("n_tied_at_threshold_", names(DF_RATES))]), unlist(bnd[paste0("n_taken_from_tie_", names(DF_RATES))])), collapse = "; "))
  pann_distinct <- length(unique(pann))
  stop_if(!all(is.finite(pann)) || any(pann < 0 | pann > 1), a, ": pANN not finite in [0, 1]")
  # neighbour count of doubletFinder_v3 2.0.3 (addendum A2): nCells = real + artificial, k = round(nCells * pK)
  nCells_total <- n + round(n / (1 - DF_PN) - n)
  k_nn <- round(nCells_total * pK)
  pann_req_add <- min(100, ceiling((k_nn + 1) / 2))
  stop_if(pann_distinct > k_nn + 1, a, ": more distinct pANN values than k + 1; the k formula does not match doubletFinder_v3")
  logf(a, ": nCells_total", nCells_total, "; k", k_nn, "; pANN distinct", pann_distinct, "of at most", k_nn + 1,
       "; required (addendum)", pann_req_add, "; required (literal) 100")

  # scDblFinder, per animal (equivalent to samples = animal in the default split mode), same seed
  sce <- SingleCellExperiment(assays = list(counts = GetAssayData(s, slot = "counts")))
  set.seed(seed)
  sce <- scDblFinder(sce, dbr = SCDBL_DBR, verbose = FALSE)
  sd_score <- sce$scDblFinder.score; sd_class <- as.character(sce$scDblFinder.class)
  stop_if(!identical(colnames(sce), colnames(s)), a, ": scDblFinder changed the nucleus order")
  stop_if(anyNA(sd_class) || !all(sd_class %in% c("singlet", "doublet")) || !all(is.finite(sd_score)), a, ": scDblFinder returned NA or unexpected values")
  rm(sce)

  um <- s$nCount_RNA
  df <- data.frame(barcode = colnames(s), animal = a, genotype = as.character(s$Condition), animal_index = idx, seed = seed,
                   in_old_set = s$in_old_set, old_cell_type = s$old_cell_type, old_cluster = s$old_cluster,
                   pK = pK, pANN = pann,
                   DF_r05 = calls$r05, DF_r10 = calls$r10, DF_r15 = calls$r15,
                   scDbl_score = sd_score, scDbl_class = sd_class,
                   nUMI = um, nFeature = s$nFeature_RNA, percent_mt = s$percent.mt, stringsAsFactors = FALSE)
  per_nucleus[[a]] <- df
  per_animal[[a]] <- data.frame(
    animal = a, genotype = df$genotype[1], animal_index = idx, seed = seed, n = n, n_in_old_set = sum(df$in_old_set),
    n_grid = nrow(bcmvn), grid_min = min(bcmvn$pK_value), grid_max = max(bcmvn$pK_value),
    max_nuclei = max_nuclei, rng_kind = RNGkind()[1], sweep_cores = DF_SWEEP_CORES,
    pK = pK, BCmetric_max = max(bcmvn$BCmetric), n_tied_max = n_max, edge_grid = edge_grid, edge_prereg_literal = edge_literal,
    edge_for_rule = edge_for_rule, nCells_total = nCells_total, k = k_nn, pANN_max_possible = k_nn + 1,
    pANN_distinct_required_addendum = pann_req_add,
    homotypic_prop = hom, n_labelled = length(labs),
    nExp_raw_r05 = nexp_raw[["r05"]], nExp_raw_r10 = nexp_raw[["r10"]], nExp_raw_r15 = nexp_raw[["r15"]],
    nExp_r05 = nexp[["r05"]], nExp_r10 = nexp[["r10"]], nExp_r15 = nexp[["r15"]],
    calls_r05 = sum(dbl$r05), calls_r10 = sum(dbl$r10), calls_r15 = sum(dbl$r15),
    rate_r10 = mean(dbl$r10), pANN_distinct = pann_distinct,
    scDbl_calls = sum(sd_class == "doublet"), scDbl_rate = mean(sd_class == "doublet"),
    median_UMI_doublet_r10 = median(um[dbl$r10]), median_UMI_singlet_r10 = median(um[!dbl$r10]),
    median_UMI_doublet_scDbl = median(um[sd_class == "doublet"]), median_UMI_singlet_scDbl = median(um[sd_class != "doublet"]),
    as.data.frame(bnd),
    minutes = round(as.numeric(difftime(Sys.time(), ta, units = "mins")), 2), stringsAsFactors = FALSE)
  logf(a, ": pANN distinct", pann_distinct, "; DF calls", paste(names(dbl), sapply(dbl, sum), sep = "=", collapse = " "),
       "; scDblFinder calls", sum(sd_class == "doublet"), "; median UMI doublet/singlet (r10)",
       median(um[dbl$r10]), "/", median(um[!dbl$r10]), "; minutes", per_animal[[a]]$minutes)
  rm(s); invisible(gc())
}
invisible(dev.off(curve_dev))

pn <- do.call(rbind, per_nucleus); pa <- do.call(rbind, per_animal)
rownames(pn) <- NULL; rownames(pa) <- NULL
if (args$animals == "all" && max_nuclei == 0) stop_if(nrow(pn) != N_QC_EXPECTED, "per-nucleus table has ", nrow(pn), " rows")
stop_if(anyDuplicated(pn$barcode) > 0, "duplicated barcodes in the per-nucleus table")
write_tsv(pn, out_path(args$out, "01_doublet_calls_per_nucleus.tsv"))
write_tsv(pa, out_path(args$out, "01_doublet_calls_per_animal.tsv"))
print(pa[, c("animal", "n", "pK", "edge_grid", "n_tied_max", "edge_for_rule", "k", "nCells_total", "pANN_distinct", "pANN_distinct_required_addendum",
             "homotypic_prop", "nExp_r10", "calls_r10", "scDbl_calls", "minutes")])
logf("rows written: per nucleus", nrow(pn), "; per animal", nrow(pa))
logf("total minutes", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2))
write_session(args$out, "01_doublet_calls")
logf("done 01_doublet_calls")
sink(type = "message"); sink()
