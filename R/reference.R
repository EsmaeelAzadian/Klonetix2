#' Read and prepare a SPLINTR reference library
#'
#' Reads a reference library from FASTA or CSV, removes duplicates and, optionally, flags near-identical
#' "twin" barcodes with Starcode. Twins that differ by one base are often
#' artefacts of sequencing the library itself; flagged twins are reported in
#' the output and, with `collapse_twins = TRUE`, merged into the more common
#' member (by name order, as the library has no abundance).
#'
#' **The file.** A FASTA file (`.fasta`, `.fa`, `.fna`): any name after `>` works (`>bc1`,
#' `>GFP_Barcode_1`, ...); the names only label the clones. A table (`.csv`, `.tsv`, `.txt`,
#' for example saved from Excel): the sequences are taken from a column called `Sequence`,
#' `Seq`, `Barcode` or `Barcode_sequence` (any capitals), or else from the column that holds
#' only DNA sequences; the names from a column called `Name`, `ID`, `Barcode_name` or
#' `Barcode_ID`, else they are numbered (`ref_1`, `ref_2`, ...). A list of sequences with no
#' header, one per line, works too. Either may be gzipped (`.gz`). The columns used are printed.
#' Sequences are made upper case; one with letters other than A, C, G, T or N is left out,
#' and named.
#'
#' @param reference Path to a FASTA (optionally gzipped) or table
#'   file, several such paths (combined, e.g. GFP + BFP + mCherry), or a
#'   character vector of sequences (optionally named).
#' @param flag_twins Run Starcode at `twin_distance` to flag near-identical pairs.
#' @param twin_distance Edit distance used for twins (default 1).
#' @param collapse_twins Merge flagged twins into a single reference entry.
#' @return A data.table with `ref_name`, `ref_seq`, and `twin_group`.
#' @export
prepare_reference <- function(reference, flag_twins = FALSE, twin_distance = 1,
                              collapse_twins = FALSE) {
  if (inherits(reference, "klonetix_reference")) return(reference)
  if (is.character(reference) && length(reference) > 1 && all(file.exists(reference))) {
    # several files (e.g. the GFP, BFP and mCherry libraries): read and combine
    parts <- lapply(reference, function(f) data.table::as.data.table(prepare_reference(f))[, list(ref_name, ref_seq)])
    return(prepare_reference(stats::setNames(unlist(lapply(parts, `[[`, "ref_seq")),
                                             unlist(lapply(parts, `[[`, "ref_name"))),
                             flag_twins, twin_distance, collapse_twins))
  }
  # A single string that looks like a file path but is not there is a typo, not a barcode sequence.
  # Without this it became a one-entry reference whose "sequence" was the path.
  if (is.character(reference) && length(reference) == 1 && !file.exists(reference) &&
      (grepl("[/\\\\]", reference) || grepl("\\.(fa|fasta|fna|txt|tsv|csv)(\\.gz)?$", reference, ignore.case = TRUE)))
    stop("Reference file not found: ", reference,
         "\nIf you meant a barcode sequence rather than a file, pass it without a path or extension; ",
         "if you meant a file, check the path. reference = NULL finds barcodes de novo.", call. = FALSE)
  if (is.character(reference) && length(reference) == 1 && file.exists(reference)) {
    if (grepl("\\.(fa|fasta|fna)(\\.gz)?$", reference, ignore.case = TRUE)) {
      if (file.size(reference) == 0)                     # fread() returns NULL here, so check first
        stop("The reference file is empty: ", basename(reference),
             ". A reference must be a FASTA of the barcode sequences in your library. ",
             "Pass reference = NULL to find barcodes de novo instead.", call. = FALSE)
      lines <- if (grepl("\\.gz$", reference, ignore.case = TRUE) && !requireNamespace("R.utils", quietly = TRUE))
        trimws(.read_lines_gz(reference))
      else data.table::fread(reference, header = FALSE, sep = "\n", quote = "", strip.white = TRUE,
                             colClasses = "character", showProgress = FALSE)[[1]]
      lines <- lines[nzchar(lines)]
      hdr <- startsWith(lines, ">")
      if (!length(lines))
        stop("The reference file is empty: ", basename(reference),
             ". A reference must be a FASTA of the barcode sequences in your library (a '>' name line ",
             "followed by the sequence). Pass reference = NULL to find barcodes de novo instead.",
             call. = FALSE)
      if (!any(hdr))
        stop("No FASTA header ('>') in ", basename(reference), ", so no barcode names could be read. ",
             "Check the file is a FASTA, not a table of sequences; a table is accepted too if it has a ",
             "'sequence' column.", call. = FALSE)
      nm <- trimws(substring(lines[hdr], 2L), "left")
      if (length(lines) == 2L * sum(hdr) && all(hdr[c(TRUE, FALSE)])) {
        sq <- lines[c(FALSE, TRUE)]                       # single-line FASTA (SPLINTR libraries)
        if (any(grepl("[a-z]", sq))) sq <- toupper(sq)
        ref <- data.table::data.table(ref_name = nm, ref_seq = sq)
      } else {                                            # multi-line FASTA: join
        grp <- cumsum(hdr)
        sq <- tapply(lines[!hdr], grp[!hdr], paste, collapse = "")
        ref <- data.table::data.table(ref_name = nm[as.integer(names(sq))], ref_seq = toupper(unname(sq)))
      }
    } else {
      ref <- .read_reference_table(reference)
    }
  } else if (is.character(reference)) {
    ref <- data.table::data.table(ref_name = if (is.null(names(reference))) paste0("ref_", seq_along(reference)) else names(reference),
                                  ref_seq = toupper(unname(reference)))
  } else if (is.data.frame(reference)) {
    return(prepare_reference(stats::setNames(reference[[grep("^(ref_)?seq", names(reference), ignore.case = TRUE)[1]]],
                                             reference[[grep("name", names(reference), ignore.case = TRUE)[1]]]),
                             flag_twins, twin_distance, collapse_twins))
  } else stop("Unsupported reference input.")

  n0 <- nrow(ref)
  ref <- ref[!duplicated(ref_seq)]
  if (nrow(ref) < n0) message("Removed ", n0 - nrow(ref), " duplicated reference sequences.")
  ref[, twin_group := NA_character_]
  if (flag_twins) {
    cl <- .run_starcode(ref$ref_seq, rep(1L, nrow(ref)), distance = twin_distance, algorithm = "connected")
    cl[, size := .N, by = centroid]
    tw <- cl[size > 1]
    ref[tw, twin_group := i.centroid, on = c(ref_seq = "seq")]
    message(sprintf("Reference: %s barcodes, %s in twin groups (<= %d edit).",
                    format(nrow(ref), big.mark = ","), format(sum(!is.na(ref$twin_group)), big.mark = ","), twin_distance))
    if (collapse_twins && nrow(tw)) {
      keep <- ref[is.na(twin_group) | !duplicated(twin_group)]
      message("Collapsed twins: ", nrow(ref) - nrow(keep), " entries merged.")
      ref <- keep
    }
  }
  class(ref) <- c("klonetix_reference", class(ref))
  # content hash: independent of file format, names and order
  attr(ref, "sha256") <- digest::digest(paste(sort(ref$ref_seq, method = "radix"), collapse = "\n"), algo = "sha256", serialize = FALSE)
  if (is.character(reference) && length(reference) == 1 && file.exists(reference))
    attr(ref, "file") <- normalizePath(reference)
  ref
}

# 0.7.12: a reference table with whatever column names a lab uses (the guide's users are not
# programmers): the sequence column by name, else by content; the name column by name, else
# numbered; a headerless list of sequences too. Says which columns it used.
.read_reference_table <- function(path) {
  dna <- function(v, share = 0.95) { v <- trimws(as.character(v)); v <- v[!is.na(v) & nzchar(v)]
    length(v) > 0 && mean(grepl("^[ACGTNacgtn]{8,}$", v)) >= share }
  d <- data.table::fread(path, colClasses = "character", showProgress = FALSE)
  # no header: fread takes the first sequence as a column name
  if (any(grepl("^[ACGTNacgtn]{8,}$", names(d)))) {
    d <- data.table::fread(path, header = FALSE, colClasses = "character", showProgress = FALSE)
  }
  if (!ncol(d) || !nrow(d)) stop("The reference file is empty: ", basename(path), call. = FALSE)
  nm <- tolower(gsub("[ ._-]+", "_", trimws(names(d))))
  sc <- names(d)[match(c("sequence", "seq", "barcode", "barcode_sequence", "barcode_seq", "ref_seq", "sequences"), nm)]
  sc <- sc[!is.na(sc)][1]
  # a column found by its name is used when most of it is DNA (bad rows are left out below)
  if (is.na(sc) || !dna(d[[sc]], 0.5)) {
    is_dna <- vapply(d, dna, logical(1))
    if (!any(is_dna))
      stop("No column of DNA sequences found in ", basename(path), ". Columns: ",
           paste(names(d), collapse = ", "), ". The barcode sequences should be in one column, ",
           "best called 'Sequence'.", call. = FALSE)
    if (sum(is_dna) > 1)
      stop("More than one column of DNA sequences in ", basename(path), " (",
           paste(names(d)[is_dna], collapse = ", "), "). Call the barcode column 'Sequence'.", call. = FALSE)
    sc <- names(d)[is_dna]
  }
  nc <- names(d)[match(c("name", "id", "barcode_name", "barcode_id", "ref_name", "names"), nm)]
  nc <- nc[!is.na(nc) & nc != sc][1]
  seqs <- toupper(trimws(as.character(d[[sc]])))
  nms <- if (is.na(nc)) paste0("ref_", seq_along(seqs)) else as.character(d[[nc]])
  nms[is.na(nms) | !nzchar(nms)] <- paste0("ref_", which(is.na(nms) | !nzchar(nms)))
  bad <- is.na(seqs) | !grepl("^[ACGTN]+$", seqs)
  if (any(bad)) {
    warning(sprintf("%d row(s) of %s hold no DNA sequence and were left out, e.g. row %s: '%s'.",
                    sum(bad), basename(path), which(bad)[1], seqs[bad][1]), call. = FALSE)
    seqs <- seqs[!bad]; nms <- nms[!bad]
  }
  hdr <- grepl("^V[0-9]+$", sc)
  message(sprintf("Reference %s: %s sequences from %s; names %s.", basename(path),
                  format(length(seqs), big.mark = ","),
                  if (hdr) "the one column of sequences" else paste0("column '", sc, "'"),
                  if (is.na(nc)) "numbered ref_1, ref_2, ..." else paste0("from column '", nc, "'")))
  data.table::data.table(ref_name = nms, ref_seq = seqs)
}
