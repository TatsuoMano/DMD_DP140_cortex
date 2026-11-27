# _w2_extras.R: helpers of the stage-2 wave-2 copies of sv2-sv5 (L05a-L05d and their frozen-136 tracking runs), doublet
# reanalysis, 2026-10-21. Sourced after the shared retargeted _common.R (which is not edited: the core chain uses it).
#   w2_listed_input(path)   stop unless `path` is listed with the same sha256 in the outputs.sha256 of the step folder that
#                           wrote it (the driver writes outputs.sha256 only after a step succeeded), so that a step never
#                           reads a partial or foreign input; returns the sha256
#   w2_set_record(can, sf)  write L05_set_used.json in RES: which gene set the run used (the re-derived signature of L02w,
#                           or the frozen old 136 when DR_SET_FILE = DR_CANON_OLD), its md5 and Down/Up counts, and the run
#                           environment (step, variant, mode, object path, allowed types)
# Nothing here changes a computed value; the outputs of sv2-sv5 keep their old names and columns.
.w2_sha256 <- function(f) {
  r <- system2("sha256sum", shQuote(f), stdout = TRUE)
  if (length(r) != 1) stop("sha256sum failed for ", f)
  sub(" .*$", "", r)
}
w2_listed_input <- function(path) {
  if (!file.exists(path)) stop("input not found: ", path)
  p <- normalizePath(path); d <- dirname(p)
  while (!file.exists(file.path(d, "outputs.sha256"))) {
    if (d %in% c("/", ".") || dirname(d) == d) stop("no outputs.sha256 above ", p, ": the step that wrote it has not finished")
    d <- dirname(d)
  }
  l <- readLines(file.path(d, "outputs.sha256"))
  rel <- paste0("./", substring(p, nchar(d) + 2))
  hit <- l[sub("^[0-9a-f]+ [ *]?", "", l) == rel]
  if (length(hit) != 1) stop(rel, " is not listed in ", file.path(d, "outputs.sha256"))
  h <- .w2_sha256(p)
  if (sub(" .*$", "", hit) != h) stop(p, " differs from its line in ", file.path(d, "outputs.sha256"))
  logm("input %s matches %s/outputs.sha256 (sha256 %s)", p, d, substr(h, 1, 12))
  h
}
w2_set_record <- function(can, sf = NULL) {
  if (is.null(sf)) { sf <- Sys.getenv("DR_SET_FILE"); if (!nzchar(sf)) sf <- Sys.getenv("DR_SIGNATURE") }
  f <- file.path(RES, "L05_set_used.json")
  if (file.exists(f)) stop("refusing to overwrite ", f)
  frozen <- normalizePath(sf) == normalizePath(CANON)
  rec <- list(step = Sys.getenv("DR_STEP"), variant = Sys.getenv("VARIANT"), mode = Sys.getenv("DR_MODE"),
              set_file = normalizePath(sf), set_md5 = unname(tools::md5sum(sf)),
              set_kind = if (frozen) "frozen old 136 (DR_CANON_OLD; tracking run)" else "re-derived signature (L02w, DR_SIGNATURE)",
              n_down = sum(can$dp140_effect == "DP140_loss_Down"), n_up = sum(can$dp140_effect == "DP140_loss_Up"),
              object = Sys.getenv("DR_OBJ"), allowed_types = Sys.getenv("DR_ALLOWED_TYPES"),
              excluded_types = Sys.getenv("DR_EXCLUDED_TYPES"), types_zero_animal = Sys.getenv("DR_TYPES_ZERO_ANIMAL"),
              written = format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"))
  writeLines(jsonlite::toJSON(rec, auto_unbox = TRUE, pretty = TRUE), f)
  logm("set record %s: %s, %d Down, %d Up", f, rec$set_kind, rec$n_down, rec$n_up)
  invisible(rec)
}
