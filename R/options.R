#' Settings that are normally decided from the data
#'
#' [fastq_to_counts()] and [generate_count_matrix()] decide these from the reads, the spec
#' and the machine, and print what they decided. Change one only when the printed choice is
#' wrong for your data: `generate_count_matrix(counts, options = klonetix_options(accept_rule =
#' "read_count"))`.
#'
#' @param reads_mode Step 1. Which reads hold the barcode: `"auto"` (default; decided per
#'   sample from the reads, including R1/R2 swaps and reads in both orientations),
#'   `"BOTH"`, `"R1_ONLY"` or `"R2_ONLY"`. A value other than `"auto"` is applied to every
#'   sample as given and turns the per-sample detection off.
#' @param recursive Step 1. `NA` (default) or `TRUE`: FASTQ files in sub-folders are
#'   counted too, and the sub-folders that hold them are named. `FALSE`: only the folder
#'   itself.
#' @param allow_single_cell Step 1. Counting stops when the reads look like a 10x
#'   single-cell library (R1 holds a cell barcode and UMI, not the anchor), because bulk
#'   counting would pool all cells. `TRUE` counts
#'   them as bulk anyway.
#' @param libraries The barcode libraries (patterns) of the spec to use, e.g. `"GFP"`.
#'   Default `NULL`: in step 1 every library of the spec is extracted; in step 1b the
#'   libraries holding at least 5% of the barcode reads are counted (printed). In step 1,
#'   reads of a library left out are not extracted and are reported among the reads that
#'   break the library pattern. In step 1b they are reported in the `other_FP_reads`
#'   column of the QC table.
#' @param threads Processes for extraction and Starcode. Default `NULL`: the
#'   `klonetix.threads` R option if set, else the SLURM allocation
#'   (`SLURM_CPUS_PER_TASK`), else the number of cores minus one. The same rule in both
#'   steps. Threads never change a result.
#' @param outside_reference Step 1b, with a reference only. What happens to a barcode that
#'   matches no reference entry (not exactly, not on its window, not within the Starcode
#'   distance). `"reject"` (default): it is removed **only if it is seen in a single
#'   library (one column)**; seen in two or more columns it is kept and flagged
#'   `outside_reference`, because a sequencing error does not repeat itself in an
#'   independent library. `"flag"`: every such barcode is kept and flagged.
#' @param accept_rule Step 1b. `"structure"` (default): read count alone never removes a
#'   barcode. `"read_count"`: the pre-0.5.0 rule, in which a de novo barcode needs at least
#'   10 reads and 2 columns or is dropped; **it also sets `min_reads_barcode` to 10** unless
#'   you give `min_reads_barcode`. Kept so old analyses can be reproduced.
#' @param min_reads_barcode Step 1b. Entries (barcode x sample) below this are set to 0.
#'   Default `NULL`: 0 (off), or 10 under `accept_rule = "read_count"`. INS-008 measured
#'   the cost of 10: recall 0.60-0.66 against about 1.00 for CellBarcode and genBaRcode.
#' @param satellite_ratio Step 1b. Largest size of an error copy relative to its parent
#'   in every sample (default 0.01); 0 turns satellite merging off.
#' @param satellite_scope Step 1b. Which rows may be merged as error copies: `"de_novo"`
#'   (default) or `"all"` (reference entries too; for short barcodes such as CellTag v1,
#'   where an error can land exactly on another library member).
#' @param min_reads_sample Step 1b. Samples with fewer assigned reads are **flagged**
#'   (`colData$low_reads`) and printed, never removed: whether to drop them is a later
#'   step's decision. Default 1000.
#' @return A list of class `klonetix_options`.
#' @examples
#' klonetix_options()
#' klonetix_options(outside_reference = "flag", threads = 4)
#' @export
klonetix_options <- function(reads_mode = c("auto", "BOTH", "R1_ONLY", "R2_ONLY"),
                             recursive = NA,
                             allow_single_cell = FALSE,
                             libraries = NULL,
                             threads = NULL,
                             outside_reference = c("reject", "flag"),
                             accept_rule = c("structure", "read_count"),
                             min_reads_barcode = NULL,
                             satellite_ratio = 0.01,
                             satellite_scope = c("de_novo", "all"),
                             min_reads_sample = 1000) {
  o <- list(reads_mode = match.arg(reads_mode), recursive = recursive,
            allow_single_cell = isTRUE(allow_single_cell), libraries = libraries, threads = threads,
            outside_reference = match.arg(outside_reference), accept_rule = match.arg(accept_rule),
            min_reads_barcode = min_reads_barcode,
            satellite_ratio = if (is.null(satellite_ratio)) 0 else satellite_ratio,
            satellite_scope = match.arg(satellite_scope), min_reads_sample = min_reads_sample)
  if (!(length(recursive) == 1 && (is.na(recursive) || is.logical(recursive))))
    stop("recursive must be NA, TRUE or FALSE.", call. = FALSE)
  structure(o, class = "klonetix_options")
}

#' @export
print.klonetix_options <- function(x, ...) {
  cat("<klonetix_options>\n")
  for (k in names(x)) cat(sprintf("  %-18s %s\n", k, if (is.null(x[[k]])) "NULL (decided from the data)"
                                  else paste(format(x[[k]]), collapse = ", ")))
  invisible(x)
}

.check_options <- function(options) {
  if (!inherits(options, "klonetix_options"))
    stop("options must come from klonetix_options(), e.g. options = klonetix_options(threads = 4).", call. = FALSE)
  options
}

# INS-030: threads are decided, not asked for. The klonetix.threads R option wins, then the
# SLURM allocation of this job, then all cores but one.
.auto_threads <- function(threads = NULL) {
  if (!is.null(threads)) return(list(n = max(1L, as.integer(threads)), why = "given in klonetix_options()"))
  o <- getOption("klonetix.threads")
  if (!is.null(o)) return(list(n = max(1L, as.integer(o)), why = "the klonetix.threads R option"))
  s <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")))
  if (!is.na(s) && s > 0) return(list(n = s, why = "the SLURM allocation"))
  n <- parallel::detectCores()
  if (is.na(n)) n <- 2L
  list(n = max(1L, n - 1L), why = "the cores of this machine minus one")
}

# INS-030: arguments that left the signature. Renamed ones and the settings that moved to
# klonetix_options() still work for one version, with a warning that names the new form.
# Settings that are now decided from the data are accepted only at their old default (and
# ignored, with a warning); any other value stops with the reason, so an old script never
# silently gets a different result.
.legacy_args <- function(dots, fun, renamed = character(), to_options = character(),
                         fixed = list(), stop_msgs = list(), pass = character()) {
  out <- list(renamed = list(), options = list(), pass = list())
  if (!length(dots)) return(out)
  nm <- names(dots)
  if (is.null(nm) || any(!nzchar(nm)))
    stop(fun, "(): too many unnamed arguments.", call. = FALSE)
  for (k in nm) {
    v <- dots[[k]]
    if (k %in% pass) {
      out$pass[[k]] <- v
    } else if (k %in% names(renamed)) {
      warning(sprintf("%s(%s = ) is deprecated; it is now `%s`. The old name will be removed in the next version.",
                      fun, k, renamed[[k]]), call. = FALSE)
      out$renamed[[renamed[[k]]]] <- v
    } else if (k %in% names(to_options)) {
      warning(sprintf("%s(%s = ) is deprecated; pass it as options = klonetix_options(%s = ...). It still works in this version.",
                      fun, k, to_options[[k]]), call. = FALSE)
      out$options[[to_options[[k]]]] <- v
    } else if (k %in% names(stop_msgs)) {
      if (!is.null(v)) stop(sprintf("%s(%s = ) has been removed. %s", fun, k, stop_msgs[[k]]), call. = FALSE)
    } else if (k %in% names(fixed)) {
      if (!identical(as.character(v), as.character(fixed[[k]])))
        stop(sprintf("%s(%s = ) has been removed: it is decided from the data now (%s). The value %s cannot be set.",
                     fun, k, attr(fixed[[k]], "why"), paste(format(v), collapse = ", ")), call. = FALSE)
      warning(sprintf("%s(%s = ) has been removed; %s is what Klonetix uses anyway, so it was ignored.",
                      fun, k, paste(format(v), collapse = ", ")), call. = FALSE)
    } else {
      stop(sprintf("%s(): unused argument `%s`.", fun, k), call. = FALSE)
    }
  }
  out
}

.why <- function(value, why) structure(value, why = why)

#' Merge one barcode row into another
#'
#' Adds the counts of row `from` to row `into` and removes `from`. Klonetix never does this
#' by itself for two reference entries: when [generate_count_matrix()] finds a pair of
#' entries that look like an error copy in the reference list, it reports the pair and
#' prints this call, and the decision is yours. Every merge is recorded in
#' `metadata(se)$merged_barcodes`.
#'
#' @param se A count object from [generate_count_matrix()].
#' @param from,into Row names (barcode sequences).
#' @return `se` without the `from` row; `into` holds the sum.
#' @export
merge_barcodes <- function(se, from, into) {
  m <- SummarizedExperiment::assay(se, "counts")
  if (!from %in% rownames(m) || !into %in% rownames(m))
    stop("Both rows must be in the object: ", if (!from %in% rownames(m)) from else into, call. = FALSE)
  if (identical(from, into)) stop("from and into are the same row.", call. = FALSE)
  m[into, ] <- m[into, ] + m[from, ]
  keep <- rownames(m) != from
  se2 <- se[keep, ]
  SummarizedExperiment::assay(se2, "counts") <- m[keep, , drop = FALSE]
  rd <- SummarizedExperiment::rowData(se2)
  if ("total_reads" %in% names(rd)) rd[into, "total_reads"] <- sum(m[into, ])
  SummarizedExperiment::rowData(se2) <- rd
  md <- S4Vectors::metadata(se2)
  md$merged_barcodes <- rbind(md$merged_barcodes,
                              data.frame(from = from, into = into, reads_moved = sum(m[from, ]), stringsAsFactors = FALSE))
  S4Vectors::metadata(se2) <- md
  # 0.7.15: cpm/logcpm were left from before the merge; recompute them if they were there
  if (length(setdiff(SummarizedExperiment::assayNames(se2), "counts"))) {
    SummarizedExperiment::assays(se2) <- SummarizedExperiment::assays(se2)["counts"]
    se2 <- normalize_counts(se2)
  }
  se2
}

#' Add a sample sheet to a count object
#'
#' Joins the columns of `sheet` to `colData(se)` by `sample_name`, as the `sample_sheet`
#' argument of [generate_count_matrix()] did before 0.7.0. A `sample` or `replicate` column in
#' the sheet replaces the one read from the sample names, and `rowData(se)$support_samples` is
#' recounted with the sheet's `sample`, so the support record and `colData` agree on what a
#' biological sample is. Samples missing from the sheet are left out (see `drop_unlisted`).
#'
#' Since 0.7.2 it also:
#' * renames the samples to readable names, `<sample>_<replicate>` (or `<sample>` when there
#'   is no replicate), when the sheet gives a `sample`; the file name is kept in
#'   `colData(se)$file_name`, and every table in `metadata(se)` that names samples is renamed
#'   with it. `rename = FALSE` keeps the file names.
#' * records the design from the template's columns when they are filled in: `unit` (the
#'   animal or culture), `group`, `tissue`, `time` and `replicate`.
#'
#' @param se A count object from [generate_count_matrix()].
#' @param sheet A data.frame from [read_sample_sheet()], or the path to a CSV file, with a
#'   `sample_name` column.
#' @param rename Rename the samples to the sheet's names (default `TRUE`).
#' @param drop_unlisted Leave out the samples that have no row in the sheet, with one line
#'   naming them, so deleting a row from the sheet leaves that sample out. Default: the same as
#'   `rename`; with `FALSE` they are kept and named in a warning.
#' @return `se` with the sheet's columns in `colData`.
#' @export
add_sample_sheet <- function(se, sheet, rename = TRUE, drop_unlisted = rename) {
  if (is.character(sheet) && length(sheet) == 1L) sheet <- read_sample_sheet(sheet, quiet = TRUE)
  sheet <- as.data.frame(sheet, stringsAsFactors = FALSE)
  if ("sample_name" %in% names(sheet)) sheet$sample_name <- .match_sheet_names(as.character(sheet$sample_name), colnames(se))
  # INS-034: a sample whose row was deleted from the sheet is left out, in one plain line
  if (isTRUE(drop_unlisted) && "sample_name" %in% names(sheet)) {
    out <- setdiff(colnames(se), as.character(sheet$sample_name))
    if (length(out) == ncol(se)) stop("No sample of the count object is in the sample sheet: check the sample_name column.", call. = FALSE)
    if (length(out)) {
      message("Left out (no row in the sample sheet): ", paste(out, collapse = ", "))
      se <- se[, !colnames(se) %in% out]
    }
  }
  if ("pcr_replicate" %in% names(sheet) && !"replicate" %in% names(sheet))
    names(sheet)[names(sheet) == "pcr_replicate"] <- "replicate"
  if ("sample_name" %in% names(sheet)) sheet$sample_name <- as.character(sheet$sample_name)
  # an empty `sample` means "the same as the file": keep the name rather than make it NA
  if ("sample" %in% names(sheet)) {
    s <- as.character(sheet$sample); s[is.na(s) | !nzchar(trimws(s))] <- sheet$sample_name[is.na(s) | !nzchar(trimws(s))]
    sheet$sample <- s
  }
  if ("replicate" %in% names(sheet)) {
    r <- as.character(sheet$replicate); r[!is.na(r) & !nzchar(trimws(r))] <- NA; sheet$replicate <- r
  }
  cd0 <- as.data.frame(SummarizedExperiment::colData(se), optional = TRUE)
  keep_cols <- setdiff(names(cd0), c("sample", "replicate"))
  base <- .build_coldata(colnames(se), "[_.-]?(PCR|pcr|Pcr)[0-9]+$", sheet, NULL)
  extra <- cd0[, setdiff(keep_cols, names(base)), drop = FALSE]
  cd <- cbind(base[, c("sample_name", setdiff(names(base), "sample_name")), drop = FALSE],
              extra[match(base$sample_name, colnames(se)), , drop = FALSE])
  # keep the original column order first, then the sheet's new columns
  first <- intersect(names(cd0), names(cd)); cd <- cd[, c(first, setdiff(names(cd), first)), drop = FALSE]
  rownames(cd) <- colnames(se)
  SummarizedExperiment::colData(se) <- S4Vectors::DataFrame(cd, check.names = FALSE)
  rd <- SummarizedExperiment::rowData(se)
  if ("support_samples" %in% names(rd)) {
    m <- SummarizedExperiment::assay(se, "counts")
    bio <- as.character(cd$sample); bio[is.na(bio)] <- colnames(se)[is.na(bio)]
    rd$support_samples <- as.integer(apply(m > 0, 1, function(x) length(unique(bio[x]))))
    SummarizedExperiment::rowData(se) <- rd
  }
  if (isTRUE(rename) && "sample" %in% names(sheet)) se <- .rename_samples(se)
  # INS-034: remember the sheet's own label columns (strain, tissue, ...) for tables and plots
  S4Vectors::metadata(se)$sheet_labels <- setdiff(names(sheet), c("sample_name", "fastq_files", "sample", "replicate"))
  .design_from_sheet(se, sheet)
}

# 0.7.7: sheet names written as a file name (SRR1.fastq.gz) are matched to the sample; rows that
# still match no sample are named, each with the closest sample name, so a typo is seen at once.
.match_sheet_names <- function(nm, samples) {
  bare <- sub("\\.(fastq|fq)(\\.gz)?$", "", nm, ignore.case = TRUE)
  fix <- !nm %in% samples & bare %in% samples
  nm[fix] <- bare[fix]
  miss <- unique(nm[!is.na(nm) & !nm %in% samples])
  if (length(miss)) {
    near <- vapply(miss, function(x) samples[which.min(utils::adist(x, samples))], "")
    warning(sprintf("%d row(s) of the sample sheet match no sample and are not used: %s. ",
                    length(miss), paste(sprintf("'%s' (closest sample: '%s')", utils::head(miss, 10), utils::head(near, 10)),
                                        collapse = ", ")),
            "sample_name must be the name Klonetix gave the sample, as sample_sheet_template() writes it.", call. = FALSE)
  }
  nm
}

# INS-033: readable sample names from the sheet. Every metadata table that names samples
# (read accounting, libraries, assignment) is renamed with the columns, so later steps
# (qc_summary, klonetix_qc, the report) still find their rows.
.rename_samples <- function(se) {
  old <- colnames(se)
  smp <- as.character(se$sample); rep <- as.character(se$replicate)
  smp[is.na(smp)] <- old[is.na(smp)]
  new <- ifelse(is.na(rep) | !nzchar(rep), smp, paste(smp, rep, sep = "_"))
  if (identical(new, old)) return(se)
  if (anyDuplicated(new)) {
    d <- unique(new[duplicated(new)])
    warning("Samples not renamed: the sheet gives two files the same sample and replicate (",
            paste(utils::head(d, 5), collapse = ", "), "). Give each file its own replicate label.", call. = FALSE)
    return(se)
  }
  map <- stats::setNames(new, old)
  se$file_name <- old
  colnames(se) <- new
  se$sample_name <- new
  ren <- function(x) {
    if (is.data.frame(x) && "sample_name" %in% names(x)) {
      hit <- as.character(x$sample_name) %in% old
      if (data.table::is.data.table(x)) { x <- data.table::copy(x); x[hit, sample_name := map[as.character(sample_name)]] }
      else x$sample_name[hit] <- map[as.character(x$sample_name[hit])]
    }
    x
  }
  md <- S4Vectors::metadata(se)
  for (k in names(md)) {
    md[[k]] <- ren(md[[k]])
    if (is.list(md[[k]]) && !is.data.frame(md[[k]])) md[[k]] <- lapply(md[[k]], ren)
  }
  S4Vectors::metadata(se) <- md
  message(sprintf("Renamed the %d samples to the sample sheet's names, e.g. %s -> %s.", length(old), old[1], new[1]))
  se
}

.design_from_sheet <- function(se, sheet) {
  filled <- function(v) v %in% names(sheet) && any(!is.na(sheet[[v]]) & nzchar(as.character(sheet[[v]])))
  roles <- list()
  if (filled("unit")) roles$subject <- "unit"
  if (filled("group")) roles$group <- "group"
  if (filled("tissue")) roles$tissue <- "tissue"
  if (filled("time") && suppressWarnings(!anyNA(as.numeric(stats::na.omit(sheet$time[nzchar(sheet$time)])))))
    roles$time <- "time"
  if (filled("replicate")) roles$pcr_replicate <- "replicate"
  if (!length(roles) || is.null(roles$subject)) return(se)
  if (!is.null(roles$time)) se$time <- suppressWarnings(as.numeric(se$time))
  do.call(set_design, c(list(se), roles))
}

#' Read a filled-in sample sheet
#'
#' Reads the CSV that [sample_sheet_template()] wrote and you filled in. Every column is read
#' as text, spaces around values are removed and empty cells become `NA`; `time` is read as a
#' number. It stops with a plain message when `sample_name` is missing or repeated.
#'
#' @param file Path to the CSV file.
#' @param quiet Do not print the one-line summary.
#' @return The sample sheet as a data.frame, ready for [add_sample_sheet()].
#' @export
read_sample_sheet <- function(file, quiet = FALSE) {
  if (!file.exists(file)) stop("No such file: ", file, call. = FALSE)
  ss <- utils::read.csv(file, colClasses = "character", check.names = FALSE, fileEncoding = "UTF-8-BOM",
                        na.strings = c("", "NA"))
  names(ss) <- trimws(names(ss))
  for (v in names(ss)) { x <- trimws(ss[[v]]); x[!is.na(x) & !nzchar(x)] <- NA; ss[[v]] <- x }
  if ("pcr_replicate" %in% names(ss) && !"replicate" %in% names(ss)) names(ss)[names(ss) == "pcr_replicate"] <- "replicate"
  if (!"sample_name" %in% names(ss))
    stop("The sample sheet needs a 'sample_name' column; it has: ", paste(names(ss), collapse = ", "), call. = FALSE)
  if (anyNA(ss$sample_name)) stop("Some rows of the sample sheet have no sample_name.", call. = FALSE)
  if (anyDuplicated(ss$sample_name))
    stop("These sample_name values appear twice: ", paste(unique(ss$sample_name[duplicated(ss$sample_name)]), collapse = ", "),
         call. = FALSE)
  if ("time" %in% names(ss)) {
    tn <- suppressWarnings(as.numeric(ss$time))
    if (any(is.na(tn) & !is.na(ss$time))) stop("The 'time' column must hold numbers (for example days).", call. = FALSE)
    ss$time <- tn
  }
  empty <- vapply(ss, function(v) all(is.na(v)), logical(1))
  ss <- ss[, !empty | names(ss) %in% c("sample_name", "sample"), drop = FALSE]
  if (!quiet) {
    n_s <- if ("sample" %in% names(ss)) length(unique(stats::na.omit(ss$sample))) else nrow(ss)
    message(sprintf("Sample sheet: %d files, %d samples; columns %s.", nrow(ss), n_s, paste(names(ss), collapse = ", ")))
  }
  ss
}

# Messages only a developer needs. Shown when options(klonetix.verbose = TRUE).
.detail <- function(...) {
  if (isTRUE(getOption("klonetix.verbose", FALSE))) return(message(...))
  con <- getOption("klonetix.log_con")
  if (!is.null(con)) tryCatch({ writeLines(paste0("  [detail] ", paste0(..., collapse = "")), con); flush(con) },
                              error = function(e) NULL)
}

# 0.7.12: a log file of a counting step: everything it prints, plus the details that are not
# printed (the settings it decided), so a long or scrolled-away output can be read later.
# `args` are the values the function was called with, so nothing is evaluated twice.
.with_log <- function(file, fun, args, call) {
  con <- file(file, open = "w")
  on.exit(close(con), add = TRUE)
  old <- options(klonetix.log_con = con); on.exit(options(old), add = TRUE)
  ver <- tryCatch(as.character(utils::packageVersion("Klonetix")), error = function(e) "?")
  writeLines(c(sprintf("Klonetix %s, %s", ver, format(Sys.time(), "%Y-%m-%d %H:%M")),
               paste("Call:", paste(deparse(call, width.cutoff = 200L), collapse = " ")), ""), con)
  # 0.7.13: keep the function's own visibility, so a call that returns its table invisibly
  # (fastq_to_counts) does not print it when not assigned
  res <- withCallingHandlers(withVisible(do.call(fun, args)),
    message = function(m) { writeLines(sub("\n$", "", conditionMessage(m)), con); flush(con) },
    warning = function(w) { writeLines(paste("Warning:", conditionMessage(w)), con); flush(con) },
    error = function(e) { writeLines(paste("Error:", conditionMessage(e)), con); flush(con) })
  message("This output, with more detail, is also in ", file.path(basename(dirname(file)), basename(file)), ".")
  if (res$visible) res$value else invisible(res$value)
}

# 0.7.15: functions that draw random numbers with their own seed (for reproducible colours,
# subsampling and maps) put the user's random number state back when they finish, so later
# random numbers in the user's script are not the same every time. Call before set.seed();
# calling it again in the same function does nothing.
.keep_user_seed <- function(envir = parent.frame()) {
  if (isTRUE(get0(".kx_seed_kept", envir = envir, inherits = FALSE))) return(invisible())
  assign(".kx_seed_kept", TRUE, envir = envir)
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv(), inherits = FALSE) else NULL
  restore <- function() {
    if (had) assign(".Random.seed", old, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
  }
  do.call(on.exit, list(as.call(list(restore)), add = TRUE), envir = envir)
  invisible()
}

# reverse complement (moved here from simulate.R in 0.7.16: counting uses it too)
.revcomp <- function(x) {
  vapply(x, function(s) paste(rev(strsplit(chartr("ACGTN", "TGCAN", s), "")[[1]]), collapse = ""), "", USE.NAMES = FALSE)
}
