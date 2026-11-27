#!/usr/bin/env Rscript
# sv4_cw_by_celltype_old136.R: frozen-136 tracking run of sv4_cw_by_celltype.R (doublet reanalysis, stage 2 wave 2, 2026-10-21;
# RERUN_PLAN.md 5-1 L05: "旧 136 での追跡は同じ台本を DR_SET_FILE=$DR_CANON_OLD で回す"). Step L05c_old136 of
# run_downstream.sh (own output folder L05c_old136/). It only points DR_SET_FILE at the frozen old 136 (DR_CANON_OLD,
# checked by the driver against inputs_frozen/SHA256SUMS; canon136() then asserts 113 Down and 23 Up) and sources
# sv4_cw_by_celltype.R next to this file, which reads the object of the variant. Nothing else differs from step L05c.
local({
  co <- Sys.getenv("DR_CANON_OLD"); if (!nzchar(co) || !file.exists(co)) stop("DR_CANON_OLD is not set or missing (run through run_downstream.sh)")
  if (nzchar(Sys.getenv("DR_SET_FILE")) && normalizePath(Sys.getenv("DR_SET_FILE")) != normalizePath(co)) stop("DR_SET_FILE is set to another file: ", Sys.getenv("DR_SET_FILE"))
  Sys.setenv(DR_SET_FILE = co)
})
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "sv4_cw_by_celltype.R"))
