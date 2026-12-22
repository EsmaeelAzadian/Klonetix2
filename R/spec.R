# Barcode technology specifications ---------------------------------------------
#
# A spec is a small YAML file that describes one barcoding technology. The
# extraction engine reads only the spec, so a new technology needs a new spec
# file, not new code. Built-in specs live in inst/specs/.

.IUPAC <- c("A", "C", "G", "T", "N", "R", "Y", "S", "W", "K", "M", "B", "D", "H", "V")

#' Read and check a barcode specification
#'
#' A spec describes a barcoding technology: barcode length, the valid IUPAC
#' pattern of each library, and for each read where the barcode starts (after
#' an anchor sequence, or at a fixed position), in which orientation it is
#' read, and optionally which sequence must follow it (`after`). See `system.file("specs", "SPLINTR.yaml", package = "Klonetix")` for a
#' commented example.
#'
#' @param spec Name of a built-in spec (e.g. `"SPLINTR"`), a path to a YAML
#'   file, or an already-read spec (returned unchanged after checking).
#' @return A `klonetix_spec` (a list).
#' @export
read_barcode_spec <- function(spec = "SPLINTR") {
  if (inherits(spec, "klonetix_spec")) return(validate_barcode_spec(spec))
  if (is.list(spec)) return(validate_barcode_spec(structure(spec, class = c("klonetix_spec", "list"))))
  if (!is.character(spec) || length(spec) != 1) stop("`spec` must be a spec name or a YAML file path.")
  # 0.7.15: a built-in name first, and a path only when it is a file (a folder called SPLINTR in
  # the working folder made spec = "SPLINTR" fail with "cannot open the connection")
  builtin <- system.file("specs", paste0(spec, ".yaml"), package = "Klonetix")
  path <- if (nzchar(builtin) && !grepl("[/\\]|\\.ya?ml$", spec, ignore.case = TRUE)) builtin else spec
  if (!utils::file_test("-f", path)) {
    path <- builtin
    if (!nzchar(path)) {
      known <- sub("\\.ya?ml$", "", list.files(system.file("specs", package = "Klonetix"), "\\.ya?ml$"))
      stop("Unknown spec '", spec, "'. Built-in specs: ", paste(known, collapse = ", "),
           ". Or give the path to a YAML file.")
    }
  }
  s <- yaml::read_yaml(path)
  s$source <- normalizePath(path)
  validate_barcode_spec(structure(s, class = c("klonetix_spec", "list")))
}

#' @rdname read_barcode_spec
#' @noRd
validate_barcode_spec <- function(spec) {
  err <- character()
  chk <- function(ok, msg) if (!isTRUE(ok)) err <<- c(err, msg)
  chk(!is.null(spec$name) && nzchar(spec$name), "`name` is missing.")
  if (is.null(spec$assay)) spec$assay <- "bulk_amplicon"
  b <- spec$barcode
  chk(is.list(b), "`barcode` section is missing.")
  if (is.list(b)) {
    chk(is.numeric(b$length) && length(b$length) == 1 && b$length >= 4, "`barcode$length` must be a number >= 4.")
    if (is.null(b$min_length)) b$min_length <- b$length
    chk(is.numeric(b$min_length) && b$min_length <= b$length, "`barcode$min_length` must be <= `barcode$length`.")
    if (is.null(b$libraries)) b$libraries <- list(default = strrep("N", b$length))
    libs <- unlist(b$libraries)
    chk(!is.null(names(b$libraries)) && all(nzchar(names(b$libraries))), "Every library needs a name.")
    for (nm in names(libs)) {
      p <- toupper(libs[[nm]])
      chk(nchar(p) == b$length, sprintf("Library '%s' pattern has %d positions, barcode length is %d.", nm, nchar(p), b$length))
      bad <- setdiff(strsplit(p, "")[[1]], .IUPAC)
      chk(length(bad) == 0, sprintf("Library '%s' pattern has non-IUPAC letters: %s", nm, paste(bad, collapse = "")))
      b$libraries[[nm]] <- p
    }
    if (is.null(b$pattern_mismatches)) b$pattern_mismatches <- if (isTRUE(b$length >= 20)) 2L else 0L
    chk(is.numeric(b$pattern_mismatches) && b$pattern_mismatches >= 0 &&
          (b$pattern_mismatches == 0 || b$pattern_mismatches <= b$length / 10),
        "`barcode$pattern_mismatches` must be 0, or at most a tenth of the barcode length.")
    spec$barcode <- b
  }
  r <- spec$reads
  chk(is.list(r) && length(r) > 0 && all(names(r) %in% c("R1", "R2")),
      "`reads` must have an `R1` and/or `R2` entry.")
  for (rn in names(r)) {
    x <- r[[rn]]
    if (is.null(x$anchor)) x$anchor <- ""
    if (is.null(x$after)) x$after <- ""
    x$anchor <- toupper(x$anchor); x$after <- toupper(x$after)
    if (is.null(x$anchor_mismatches)) x$anchor_mismatches <- 0
    if (is.null(x$start)) x$start <- 0
    if (is.null(x$orientation)) x$orientation <- "forward"
    chk(grepl("^[ACGT]*$", x$anchor), sprintf("%s anchor must contain only A/C/G/T.", rn))
    chk(grepl("^[ACGT]*$", x$after), sprintf("%s after must contain only A/C/G/T.", rn))
    chk(x$orientation %in% c("forward", "reverse"), sprintf("%s orientation must be 'forward' or 'reverse'.", rn))
    chk(x$anchor_mismatches >= 0 && x$anchor_mismatches < max(1, nchar(x$anchor)) / 3,
        sprintf("%s anchor_mismatches must be >= 0 and below a third of the anchor length.", rn))
    chk(x$start >= 0, sprintf("%s start must be >= 0.", rn))
    r[[rn]] <- x
  }
  spec$reads <- r
  # single-cell specs: cell barcode and UMI at fixed positions in a read
  for (fld in c("cell_barcode", "umi")) {
    x <- spec[[fld]]
    if (is.null(x)) next
    if (is.null(x$start)) x$start <- 0
    chk(identical(x$read, "R1") || identical(x$read, "R2"), sprintf("`%s$read` must be R1 or R2.", fld))
    chk(is.numeric(x$length) && x$length >= 4, sprintf("`%s$length` must be a number >= 4.", fld))
    chk(is.numeric(x$start) && x$start >= 0, sprintf("`%s$start` must be >= 0.", fld))
    spec[[fld]] <- x
  }
  chk(is.null(spec$umi) || !is.null(spec$cell_barcode), "`umi` needs a `cell_barcode` section too.")
  if (!is.null(spec$cell_barcode) && identical(spec$assay, "bulk_amplicon")) spec$assay <- "single_cell"
  if (length(err)) stop("Invalid barcode spec '", spec$name, "':\n  - ", paste(err, collapse = "\n  - "), call. = FALSE)
  spec
}

#' @exportS3Method print klonetix_spec
print.klonetix_spec <- function(x, ...) {
  cat("<klonetix_spec>", x$name, "(", x$assay, ")\n")
  cat("  barcode:", x$barcode$length, "bp, min", x$barcode$min_length, "bp; libraries:",
      paste(names(x$barcode$libraries), collapse = ", "), "\n")
  for (rn in names(x$reads)) {
    r <- x$reads[[rn]]
    loc <- if (nzchar(r$anchor)) sprintf("after anchor %s (%d mismatch)", r$anchor, r$anchor_mismatches)
           else sprintf("at position %d", r$start)
    if (nzchar(r$after)) loc <- paste0(loc, ", followed by ", r$after)
    cat(sprintf("  %s: %s, read %s\n", rn, loc, r$orientation))
  }
  for (fld in c("cell_barcode", "umi")) if (!is.null(x[[fld]]))
    cat(sprintf("  %s: %s positions %d-%d\n", fld, x[[fld]]$read, x[[fld]]$start + 1, x[[fld]]$start + x[[fld]]$length))
  invisible(x)
}

# parameters for the C++ engine, for the reads that are actually used
.spec_engine_args <- function(spec, libraries) {
  rd <- function(rn) {
    x <- spec$reads[[rn]]
    if (is.null(x)) return(list(use = FALSE, anchor = "", mm = 0L, start = 0L, reverse = FALSE, after = ""))
    list(use = TRUE, anchor = x$anchor, mm = as.integer(x$anchor_mismatches),
         start = as.integer(x$start), reverse = identical(x$orientation, "reverse"), after = x$after)
  }
  libs <- spec$barcode$libraries[libraries]
  pos <- function(fld) {
    x <- spec[[fld]]
    if (is.null(x)) return(list(read = 0L, start = 0L, length = 0L))
    list(read = if (x$read == "R1") 1L else 2L, start = as.integer(x$start), length = as.integer(x$length))
  }
  pmm <- spec$barcode$pattern_mismatches
  list(r1 = rd("R1"), r2 = rd("R2"), lib_names = names(libs), lib_patterns = unname(unlist(libs)),
       cb = pos("cell_barcode"), umi = pos("umi"), pattern_mm = if (is.null(pmm)) 0L else as.integer(pmm))
}
