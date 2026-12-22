# ---- helpers ----------------------------------------------------------------

# accept a SummarizedExperiment, or wrap a plain matrix/data.frame (old API)
# 0.7.16: a sparse count matrix (Matrix package) is made an ordinary one; every function
# used to fail on it with an unclear error
.dense_counts <- function(se) {
  for (a in SummarizedExperiment::assayNames(se)) {
    v <- SummarizedExperiment::assay(se, a, withDimnames = FALSE)
    if (methods::is(v, "Matrix") || methods::is(v, "DelayedArray")) SummarizedExperiment::assay(se, a, withDimnames = FALSE) <- as.matrix(v)
  }
  se
}

.ensure_se <- function(x, replicate_pattern = "[_.-]?(PCR|pcr|Pcr)[0-9]+$") {
  if (methods::is(x, "SummarizedExperiment")) return(.dense_counts(x))
  m <- if (methods::is(x, "Matrix")) as.matrix(x) else as.matrix(as.data.frame(x)); m[is.na(m)] <- 0
  cd <- .build_coldata(colnames(m), replicate_pattern, NULL, NULL)
  SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = m),
    rowData = S4Vectors::DataFrame(sequence = rownames(m), row.names = rownames(m)),
    colData = S4Vectors::DataFrame(cd, row.names = colnames(m), check.names = FALSE))
}

.get_assay <- function(x, assay = NULL) {
  if (!methods::is(x, "SummarizedExperiment")) {
    m <- as.matrix(as.data.frame(x)); m[is.na(m)] <- 0; return(m)
  }
  x <- .dense_counts(x)
  an <- SummarizedExperiment::assayNames(x)
  if (is.null(assay)) assay <- if ("logcpm" %in% an) "logcpm" else an[1]
  if (!assay %in% an) {
    if (assay %in% c("cpm", "logcpm")) x <- normalize_counts(x)
    else stop("Assay '", assay, "' not found. Available: ", paste(an, collapse = ", "))
  }
  m <- SummarizedExperiment::assay(x, assay)
  m <- as.matrix(m); m[is.na(m)] <- 0
  m
}

# display labels for barcodes (BC1.. if a legend exists)
.bc_labels <- function(x) {
  if (methods::is(x, "SummarizedExperiment") && "bc_abr" %in% names(SummarizedExperiment::rowData(x)))
    return(SummarizedExperiment::rowData(x)$bc_abr)
  r <- rownames(x)
  # raw sequences are unreadable as plot labels: shorten long ones to a unique prefix
  if (length(r) && max(nchar(r)) > 16) r <- make.unique(substr(r, 1, 10), sep = "_")
  r
}

.bc_colors <- function(x) {
  if (methods::is(x, "SummarizedExperiment") && "color" %in% names(SummarizedExperiment::rowData(x)))
    return(stats::setNames(SummarizedExperiment::rowData(x)$color, .bc_labels(x)))
  NULL
}

# ---- step 2: PCR replicate filtering ------------------------------------------

#' Filter PCR replicates
#'
#' Keeps samples that have at least two PCR replicates and, within each
#' sample, keeps a barcode only if it is detected in every replicate (a barcode
#' seen in one replicate only is set to 0 in all of them). Replicates are taken
#' from `colData(se)$sample` and `colData(se)$replicate`.
#'
#' @param se A Klonetix SummarizedExperiment (or a count matrix, old API).
#' @param id Replicate labels to use. `NULL` (default): all replicates of every sample, however
#'   they are labelled (`PCR1`/`PCR2`/`PCR3`, `1`/`2`, `rep1`/`rep2`, ...). Given, such as
#'   `c("PCR1", "PCR2")`, only those are used, and the PCRs left out are named.
#' @param min_replicates Minimum replicates per sample.
#' @param log_scale_plot,save_pdf,pdf_width,pdf_height Reads-per-sample plot options.
#' @param plot Draw the reads-per-sample plot.
#' @return The filtered SummarizedExperiment.
#' @export
filter_pcr_replicates <- function(se, id = NULL, min_replicates = 2,
                                  log_scale_plot = TRUE, save_pdf = FALSE,
                                  pdf_width = 10, pdf_height = 8, plot = TRUE) {
  se <- .ensure_se(se)
  cd <- as.data.frame(SummarizedExperiment::colData(se), optional = TRUE)
  if (all(is.na(cd$replicate))) stop("No PCR replicate labels found in the sample names (colData$replicate).")
  use <- !is.na(cd$replicate) & (is.null(id) | toupper(cd$replicate) %in% toupper(id))
  # 0.7.15: PCRs left out by `id` are named (a third PCR used to vanish without a word)
  not_id <- !is.na(cd$replicate) & !use
  if (any(not_id))
    message("Left out, not in id = c(", paste0('"', id, '"', collapse = ", "), "): ",
            paste(colnames(se)[not_id], collapse = ", "))
  nrep <- table(cd$sample[use])
  ok_samples <- names(nrep)[nrep >= min_replicates]
  bad <- setdiff(unique(cd$sample), ok_samples)
  if (length(bad)) message("Left out (fewer than ", min_replicates, " PCRs): ", paste(bad, collapse = ", "))
  keep_col <- use & cd$sample %in% ok_samples
  if (!any(keep_col))
    stop("No sample has ", min_replicates, " or more PCR replicates", if (!is.null(id)) paste0(" among id = c(", paste0('"', id, '"', collapse = ", "), ")") else "",
         ". Replicate labels found: ", paste(unique(stats::na.omit(cd$replicate)), collapse = ", "),
         ". Check the sample and replicate columns of the sample sheet.", call. = FALSE)
  if (plot) {
    p <- plot_reads_per_sample(se, log = log_scale_plot,
                               cols_with_replicates = colnames(se)[keep_col],
                               cols_without_replicates = colnames(se)[!keep_col],
                               save_pdf = save_pdf, pdf_width = pdf_width, pdf_height = pdf_height)
    .show_plot(p)
  }
  se <- se[, keep_col]
  m <- SummarizedExperiment::assay(se, "counts")
  smp <- SummarizedExperiment::colData(se)$sample
  n_zeroed <- 0
  for (s in unique(smp)) {
    j <- which(smp == s)
    miss <- rowSums(m[, j, drop = FALSE] == 0) > 0
    n_zeroed <- n_zeroed + sum(m[miss, j] > 0)
    m[miss, j] <- 0L
  }
  SummarizedExperiment::assay(se, "counts") <- m
  # drop stale normalised assays
  SummarizedExperiment::assays(se) <- SummarizedExperiment::assays(se)["counts"]
  se <- se[rowSums(m) > 0, ]
  SummarizedExperiment::colData(se)$lib_size <- colSums(SummarizedExperiment::assay(se, "counts"))
  message(sprintf("Kept the clones seen in every PCR of a sample: %s clones in %d samples (%d PCRs). %s counts seen in only some PCRs of a sample were set to 0.",
                  format(nrow(se), big.mark = ","), length(unique(smp)), ncol(se), format(n_zeroed, big.mark = ",")))
  se
}

# ---- step 3: normalisation ------------------------------------------------------

#' Normalize barcode counts
#'
#' Adds assays `cpm` (counts per million) and `logcpm` (`log1p(cpm)`).
#'
#' @param se A Klonetix SummarizedExperiment (a plain matrix returns a log1p-CPM matrix, old API).
#' @return The SummarizedExperiment with the extra assays.
#' @export
normalize_counts <- function(se) {
  if (!methods::is(se, "SummarizedExperiment")) {
    m <- as.matrix(as.data.frame(se)); m[is.na(m)] <- 0
    return(log1p(sweep(m, 2, pmax(colSums(m), 1), "/") * 1e6))
  }
  se <- .dense_counts(se)
  m <- SummarizedExperiment::assay(se, "counts")
  cpm <- sweep(m, 2, pmax(colSums(m), 1), "/") * 1e6
  SummarizedExperiment::assay(se, "cpm") <- cpm
  SummarizedExperiment::assay(se, "logcpm") <- log1p(cpm)
  .detail(sprintf("Added assays 'cpm' and 'logcpm' (log1p CPM) for %d barcodes x %d samples.", nrow(se), ncol(se)))
  se
}

# ---- step 7: combine PCR replicates -------------------------------------------------

#' Combine PCR replicates
#'
#' Collapses PCR-replicate columns into one column per sample
#' (`colData(se)$sample`). By default raw counts are summed and `cpm`/`logcpm`
#' are recomputed (`method = "sum"`). `method = "mean_logcpm"` reproduces the
#' older Klonetix behaviour (average of the replicates' log1p CPM; the
#' `counts` assay is still the sum).
#'
#' @param se A Klonetix SummarizedExperiment.
#' @param method `"sum"` or `"mean_logcpm"`.
#' @param id Ignored (kept for compatibility with the old API).
#' @return A SummarizedExperiment with one column per sample.
#' @export
combine_PCR <- function(se, method = c("sum", "mean_logcpm"), id = NULL) {
  method <- match.arg(method)
  if (!methods::is(se, "SummarizedExperiment")) {
    # the old tutorial passed log1p-CPM values here; summing those and rounding to integers
    # gives numbers that are neither counts nor CPM, silently
    v <- as.matrix(as.data.frame(se)); v <- v[!is.na(v)]
    if (length(v) && any(abs(v - round(v)) > 1e-8))
      stop("combine_PCR() adds raw read counts, but these values are not whole numbers ",
           "(normalised or log values?). Pass the count object (or the raw count matrix); ",
           "it computes CPM itself after combining.", call. = FALSE)
  }
  se <- .ensure_se(se)
  # 0.7.16: an object already combined is returned as it is ("undefined columns selected" before)
  if (!is.null(S4Vectors::metadata(se)$combined_from)) {
    message("The PCR replicates of this object are already combined; returned unchanged.")
    return(se)
  }
  cd <- as.data.frame(SummarizedExperiment::colData(se), optional = TRUE)
  smp <- cd$sample
  lv <- unique(smp)
  m <- SummarizedExperiment::assay(se, "counts")
  summed <- vapply(lv, function(s) rowSums(m[, smp == s, drop = FALSE]), numeric(nrow(m)))
  if (nrow(m) == 1) summed <- matrix(summed, nrow = 1)
  dimnames(summed) <- list(rownames(m), lv)
  # 0.7.15: a sum above the integer limit stays a double instead of becoming NA
  if (max(summed, 0, na.rm = TRUE) <= .Machine$integer.max) storage.mode(summed) <- "integer"
  # collapse colData: keep columns constant within a sample
  first <- cd[match(lv, smp), , drop = FALSE]
  const <- vapply(names(cd), function(v) all(tapply(cd[[v]], smp, function(z) length(unique(z)) == 1)), logical(1))
  newcd <- first[, const & !names(cd) %in% c("sample_name", "replicate", "lib_size"), drop = FALSE]
  newcd$sample_name <- lv
  newcd$n_replicates <- as.integer(table(smp)[lv])
  newcd$replicates <- vapply(lv, function(s) paste(cd$replicate[smp == s], collapse = ","), "")
  newcd <- newcd[, c("sample_name", setdiff(names(newcd), "sample_name")), drop = FALSE]
  newcd$lib_size <- colSums(summed)
  out <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = summed),
    rowData = SummarizedExperiment::rowData(se),
    colData = S4Vectors::DataFrame(newcd, row.names = lv, check.names = FALSE),
    metadata = S4Vectors::metadata(se))
  out <- normalize_counts(out)
  if (method == "mean_logcpm") {
    lc <- .get_assay(normalize_counts(se), "logcpm")
    ml <- vapply(lv, function(s) rowMeans(lc[, smp == s, drop = FALSE]), numeric(nrow(lc)))
    SummarizedExperiment::assay(out, "logcpm") <- matrix(ml, nrow = nrow(lc), dimnames = list(rownames(lc), lv))
  }
  S4Vectors::metadata(out)$combined_from <- as.data.frame(cd[, c("sample_name", "sample", "replicate")])
  # INS-033: the PCRs are one column now, so the design no longer has a PCR replicate column;
  # leaving the role in made every later test stop with "pcr_replicate column not in colData"
  d <- S4Vectors::metadata(out)$design
  if (!is.null(d$pcr_replicate) && !d$pcr_replicate %in% names(newcd)) {
    d$pcr_replicate <- NULL; S4Vectors::metadata(out)$design <- d
  }
  message(sprintf("Added the PCRs of each sample together: %d PCRs became %d samples.", ncol(se), ncol(out)))
  out
}

# ---- step 11: legend --------------------------------------------------------------

#' Abbreviate barcode names and assign colours
#'
#' Adds `bc_abr` (BC1, BC2, ... ordered by total abundance, BC1 = most
#' abundant) and `color` to `rowData`. Colours are stored with the object, so
#' every plot uses the same colour for the same barcode. Optionally also
#' writes the legend to CSV (as in the old API).
#'
#' @param se A Klonetix SummarizedExperiment.
#' @param seed Seed for reproducible colours.
#' @param write_csv Optional path to write the legend CSV.
#' @return The SummarizedExperiment with `bc_abr` and `color` in `rowData`.
#' @export
generate_barcode_legend <- function(se, seed = 123, write_csv = NULL) {
  se <- .ensure_se(se)
  tot <- rowSums(SummarizedExperiment::assay(se, "counts"))
  ord <- order(-tot)
  abr <- character(nrow(se)); abr[ord] <- paste0("BC", seq_len(nrow(se)))
  .keep_user_seed()
  set.seed(seed)
  n <- nrow(se)
  # Strong, distinct colours for the most abundant barcodes; random hues for the
  # rest. The Set1 / Dark2 / Paired concatenation used before contained pairs
  # that are indistinguishable even to normal vision (Set1 blue vs Paired blue,
  # dE = 0.4), so two top clones could share a colour. This list is pruned to a
  # minimum perceptual distance of 18 dE and starts with the colour-blind-safe
  # Okabe-Ito colours, so the most abundant clones stay distinct under
  # deuteranopia and protanopia too.
  strong <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#666666", "#F0E442",
              "#E41A1C", "#4DAF4A", "#984EA3", "#A65628", "#999999", "#7570B3", "#E7298A", "#A6761D",
              "#A6CEE3", "#B2DF8A", "#FB9A99", "#FDBF6F", "#CAB2D6", "#FFFF99")
  rest <- max(0, n - length(strong))
  cols <- c(strong, grDevices::hcl(h = stats::runif(rest, 0, 360), c = stats::runif(rest, 40, 80),
                                   l = stats::runif(rest, 45, 75)))[seq_len(n)]
  col <- character(n); col[ord] <- cols
  SummarizedExperiment::rowData(se)$bc_abr <- abr
  SummarizedExperiment::rowData(se)$color <- col
  if (!is.null(write_csv)) {
    utils::write.csv(data.frame(sequence = rownames(se), bc_abr = abr, color = col), write_csv, row.names = FALSE)
    message("Barcode legend written to ", write_csv)
  }
  se
}

#' The clone names and colours, as a small table
#'
#' The names ([generate_barcode_legend()] makes them if they are missing), colours and sizes
#' of the largest clones: one row per clone, no sequences.
#'
#' @param se The count object.
#' @param n How many clones, largest first (default 10; `Inf` for all).
#' @return A data.frame: `clone`, `colour`, `reads`, `share` (percent of all reads), `samples`
#'   (in how many samples the clone has reads).
#' @export
barcode_labels <- function(se, n = 10) {
  se <- .ensure_se(se)
  if (!"color" %in% names(SummarizedExperiment::rowData(se))) se <- generate_barcode_legend(se)
  m <- SummarizedExperiment::assay(se, "counts")
  tot <- rowSums(m)
  out <- data.frame(clone = SummarizedExperiment::rowData(se)$bc_abr, colour = SummarizedExperiment::rowData(se)$color,
                    reads = tot, share = round(100 * tot / max(sum(tot), 1), 2), samples = rowSums(m > 0),
                    stringsAsFactors = FALSE, row.names = NULL)
  out <- out[order(-out$reads), , drop = FALSE]
  rownames(out) <- NULL
  utils::head(out, n)
}

#' Save the results as tables
#'
#' Writes, into `folder`: `clone_counts.csv` (reads of every clone in every sample),
#' `clone_shares.csv` (the same as percent of each sample's reads), `samples.csv` (the sample
#' information), `clones.csv` (name, colour, sequence and whether it is on the reference
#' list) and `klonetix_object.rds` (the count object, for R). Clones are named BC1, BC2, ...
#' as in the plots; the sequence is in `clones.csv`.
#'
#' @param se The count object.
#' @param folder Folder to write to (made if missing).
#' @return The paths written, invisibly.
#' @export
export_results <- function(se, folder) {
  se <- .ensure_se(se)
  if (!"color" %in% names(SummarizedExperiment::rowData(se))) se <- generate_barcode_legend(se)
  dir.create(folder, showWarnings = FALSE, recursive = TRUE)
  rd <- as.data.frame(SummarizedExperiment::rowData(se))
  m <- SummarizedExperiment::assay(se, "counts")
  lab <- rd$bc_abr
  cnt <- data.frame(clone = lab, as.data.frame(as.matrix(m)), check.names = FALSE, row.names = NULL)
  shr <- data.frame(clone = lab, round(100 * sweep(as.matrix(m), 2, pmax(colSums(m), 1), "/"), 4),
                    check.names = FALSE, row.names = NULL)
  cl <- data.frame(clone = lab, colour = rd$color, sequence = rownames(se),
                   on_reference_list = if ("in_reference" %in% names(rd)) rd$in_reference else NA,
                   reads = rowSums(m), row.names = NULL)
  cd <- as.data.frame(SummarizedExperiment::colData(se), optional = TRUE)
  f <- file.path(folder, c("clone_counts.csv", "clone_shares.csv", "samples.csv", "clones.csv", "klonetix_object.rds"))
  utils::write.csv(cnt, f[1], row.names = FALSE)
  utils::write.csv(shr, f[2], row.names = FALSE)
  utils::write.csv(cd, f[3], row.names = FALSE)
  utils::write.csv(cl, f[4], row.names = FALSE)
  saveRDS(se, f[5])
  message(sprintf("Wrote %d files to %s: %s.", length(f), folder, paste(basename(f), collapse = ", ")))
  invisible(f)
}

# ---- QC ------------------------------------------------------------------------

