# _dr_env.R: shared helpers of the stage-2 downstream step scripts written new for the doublet reanalysis (2026-10-21).
# Sourced by L00_preflight.R, L01_export_metadata.R, L02w_write_signature.R, L06_write_genesets.R, L07_module_scores.R.
# Plan: Analysis/2026-10-20_doublet_reanalysis/RERUN_PLAN.md (sections 2-1, 3, 5-1). The driver run_downstream.sh sets the
# environment; a step script never takes an object or an output folder from anywhere else.
#
# Environment read here (set by run_downstream.sh; RERUN_PLAN.md 2-1 and 3-1):
#   DR_STEP, DR_MODE (main | sensitivity | replay), VARIANT, DR_STEP_OUT, DR_OBJ (the object of this step), DR_OBJ_ALL,
#   DR_OBJ_ANALYSIS, DR_OBJ_ROLE (analysis | all | both | -), DR_ALLOWED_TYPES, DR_EXCLUDED_TYPES, DR_TYPES_ZERO_ANIMAL,
#   DR_CELLTYPE_COL (cell_type), DR_RUN_MANIFEST (L00/dr_manifest.json of the variant), DR_DESIGN_MANIFEST (06 manifest),
#   DR_STAGE1_DIR, FROZEN, DR_CANON_OLD, DR_OLD_GENESETS, DR_OLD_SUBCLUSTERS, DR_CW_DIR, DR_SIGNATURE, DR_PB_DIR, DR_GENESETS.
#
# Write rules (RERUN_PLAN.md section 1): every output goes through dr_out(), which resolves the path with realpath -m,
# requires it to lie under the fixed root of the reanalysis on this host and under DR_STEP_OUT, refuses R_output/,
# stage1/, stage1b_designA/, inputs_frozen/ and smoke_test/_sealed*, and never overwrites an existing file.

suppressPackageStartupMessages({ library(Matrix); library(jsonlite) })

dr_log <- function(...) { cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n"); flush.console() }
dr_stop <- function(...) stop(paste0(...), call. = FALSE)
# a check that cannot be evaluated is a failed check
dr_check <- function(ok, ...) {
  if (!is.logical(ok) || length(ok) != 1 || is.na(ok)) dr_stop("invalid check (", paste(class(ok), length(ok)), ") for: ", ...)
  if (!ok) dr_stop(...)
  invisible(TRUE)
}
dr_env <- function(k, required = TRUE, default = "") {
  v <- Sys.getenv(k, unset = NA)
  if (is.na(v) || !nzchar(v)) { if (required) dr_stop("environment variable ", k, " is not set (run through run_downstream.sh)"); return(default) }
  v
}
dr_split <- function(x) { x <- trimws(strsplit(x, ",", fixed = TRUE)[[1]]); x[nzchar(x)] }
dr_real <- function(p) {
  r <- suppressWarnings(system2("realpath", c("-m", shQuote(path.expand(p))), stdout = TRUE, stderr = FALSE))
  dr_check(length(r) == 1 && nzchar(r), "realpath failed for ", p)
  r
}
DR_HOST <- Sys.info()[["nodename"]]
DR_FIXED_ROOT <- dr_real(if (grepl("trx40", DR_HOST, ignore.case = TRUE)) "~/projects/DMD-research/doublet_reanalysis_2026-10-20"
                         else paste0(Sys.getenv("DMD_SCI3_ROOT"), "/doublet_reanalysis_2026-10-20"))

DR <- list(
  step = dr_env("DR_STEP"), mode = dr_env("DR_MODE"), variant = dr_env("VARIANT"),
  out = dr_real(dr_env("DR_STEP_OUT")), obj = dr_env("DR_OBJ", FALSE), obj_all = dr_env("DR_OBJ_ALL", FALSE),
  obj_analysis = dr_env("DR_OBJ_ANALYSIS", FALSE), role = dr_env("DR_OBJ_ROLE", FALSE),
  allowed = dr_split(dr_env("DR_ALLOWED_TYPES", FALSE)), excluded = dr_split(dr_env("DR_EXCLUDED_TYPES", FALSE)),
  zero_animal = dr_split(dr_env("DR_TYPES_ZERO_ANIMAL", FALSE)), ct_col = dr_env("DR_CELLTYPE_COL", FALSE, "cell_type"),
  run_manifest = dr_env("DR_RUN_MANIFEST", FALSE), design_manifest = dr_env("DR_DESIGN_MANIFEST", FALSE),
  stage1_dir = dr_env("DR_STAGE1_DIR", FALSE), frozen = dr_env("FROZEN", FALSE))
dr_check(DR$mode %in% c("main", "sensitivity", "replay"), "DR_MODE must be main, sensitivity or replay, not ", DR$mode)
dr_check(startsWith(DR$out, paste0(DR_FIXED_ROOT, "/")), "DR_STEP_OUT ", DR$out, " is not under ", DR_FIXED_ROOT)
FORBIDDEN_DIRS <- c("R_output", "stage1", "stage1b_designA", "inputs_frozen", "inputs")
for (fd in FORBIDDEN_DIRS) dr_check(!grepl(paste0("/", fd, "(/|$)"), sub(DR_FIXED_ROOT, "", DR$out, fixed = TRUE)),
                                    "DR_STEP_OUT ", DR$out, " lies in a read-only folder (", fd, ")")
dr_check(!grepl("_sealed", DR$out), "DR_STEP_OUT points into a sealed folder")
dir.create(DR$out, recursive = TRUE, showWarnings = FALSE)

dr_out <- function(name) {
  p <- dr_real(file.path(DR$out, name))
  dr_check(startsWith(p, paste0(DR$out, "/")), "refusing to write outside DR_STEP_OUT: ", p)
  dr_check(!file.exists(p), "refusing to overwrite an existing output: ", p)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  p
}
dr_md5 <- function(f) unname(tools::md5sum(f))
dr_write_csv <- function(x, name, ...) { f <- dr_out(name); write.csv(x, f, row.names = FALSE, ...); dr_log("wrote", f, nrow(x), "rows"); invisible(f) }
dr_write_tsv <- function(x, name) { f <- dr_out(name); write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"); dr_log("wrote", f, nrow(x), "rows"); invisible(f) }
dr_write_json <- function(x, name) { f <- dr_out(name); writeLines(toJSON(x, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null", na = "null"), f); dr_log("wrote", f); invisible(f) }
dr_session <- function() writeLines(capture.output(sessionInfo()), dr_out(paste0("sessionInfo_", DR$step, ".txt")))

# Objects: read with the md5 logged. The driver has already checked the md5 against the 06 manifest (main, sensitivity)
# or the frozen value (replay) before the step started.
dr_read_obj <- function(path) {
  dr_check(nzchar(path) && file.exists(path), "object not found: ", path)
  dr_log("reading", path, "md5", dr_md5(path))
  o <- readRDS(path)
  dr_log("object:", ncol(o), "nuclei x", nrow(o), "genes")
  o
}
# cell type of every nucleus (NA kept as NA)
dr_celltype <- function(o) {
  dr_check(DR$ct_col %in% colnames(o@meta.data), "column ", DR$ct_col, " is missing from the object")
  as.character(o@meta.data[[DR$ct_col]])
}
# The analysis object never holds NA in cell_type (2-1); the all-nuclei object may.
dr_assert_no_na_types <- function(o, what = "object") {
  n_na <- sum(is.na(dr_celltype(o)))
  dr_check(n_na == 0, what, " holds ", n_na, " nuclei with NA in ", DR$ct_col, ": per-type steps must read the analysis object")
}
# Permission list for per-type aggregation and tests (audit C06-02): never derived from the data.
dr_allowed_types <- function() {
  dr_check(length(DR$allowed) > 0, "DR_ALLOWED_TYPES is empty for a step that aggregates by cell type")
  DR$allowed
}

# Run manifest of the variant (L00 output). Steps after L00 take every expected count from here, never a constant.
dr_run_manifest <- function() {
  f <- DR$run_manifest
  dr_check(nzchar(f) && file.exists(f), "run manifest (L00 dr_manifest.json) not found: ", f, "; run L00 first")
  m <- fromJSON(f, simplifyVector = FALSE)
  dr_check(identical(m$variant, DR$variant) && identical(m$mode, DR$mode), "run manifest ", f, " belongs to variant ",
           m$variant, "/", m$mode, ", not ", DR$variant, "/", DR$mode)
  m
}

ANIMALS12 <- c(paste0("WT_", 1:4), paste0("mdx23_", 1:4), paste0("mdx52_", 1:4))
GENOTYPES3 <- c("WT", "mdx23", "mdx52")
HTR2C <- "PN_L6_Htr2c"
# The 14 design-B types and the six design-A types of addendum 2 (B1).
DESIGN_A_TYPES <- c("Astrocyte", "IN_Pvalb", "Microglia", "ODC", "OPC", "PN_L6_CT")
OLD20_TYPES <- c("Astrocyte", "Endothelial", "Ependymal", "Fibroblast", "IN_Cck", "IN_Lamp5", "IN_Pvalb", "IN_Sst", "IN_Vip",
                 "Meningeal", "Microglia", "ODC", "OPC", "PN_L23_IT", "PN_L4_IT", "PN_L5_IT", "PN_L6_CT", "PN_L6_Htr2c",
                 "PN_L6_IT", "Pericyte")
DESIGN_B_TYPES <- setdiff(OLD20_TYPES, DESIGN_A_TYPES)

dr_check_animals <- function(sample, condition, what) {
  s2c <- unique(data.frame(s = as.character(sample), c = as.character(condition), stringsAsFactors = FALSE))
  dr_check(!anyNA(s2c$s) && !anyNA(s2c$c), what, ": NA in Sample or Condition")
  dr_check(anyDuplicated(s2c$s) == 0, what, ": an animal maps to more than one genotype")
  dr_check(setequal(s2c$s, ANIMALS12), what, ": not the 12 animals (", paste(sort(s2c$s), collapse = ","), ")")
  dr_check(all(sub("_[0-9]+$", "", s2c$s) == s2c$c), what, ": genotype does not match the animal name")
  invisible(s2c)
}
dr_log("step", DR$step, "mode", DR$mode, "variant", DR$variant, "out", DR$out, "| R", R.version.string,
       "| Seurat", tryCatch(as.character(packageVersion("Seurat")), error = function(e) "absent"))
