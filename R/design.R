# Experimental design roles -------------------------------------------------------
#
# In vivo and time-course analyses need to know which sample-annotation column
# is the animal, the tissue, the time point, the group and so on. They are
# declared once with set_design() and stored in metadata(se)$design, so every
# later function finds them without being told again. combine_PCR() and
# subsetting keep the metadata, so the roles survive.

# Two kinds of replicate, and the difference decides what a p-value means.
#
#   replicate      an independent biological replicate: a well, a flask, a dish
#                  seeded separately. Two of them are two observations.
#   pcr_replicate  a technical replicate: the same material amplified or
#                  sequenced twice. Two of them are ONE observation, measured
#                  twice, and treating them as two inflates n without adding
#                  information.
#
# Before 0.4.1 there was one role, `replicate`, documented as the technical one --
# but no function ever read it, so it declared an intention and did nothing. The
# roles below are both read: .collapse_pcr() is called by every claim-producing
# function, and `replicate` is available as a unit of replication where no subject
# is declared. Because the old role was inert, giving `replicate` its biological
# meaning changes no existing result; what it does change is that a design which
# means the technical one must now say `pcr_replicate`, and .warn_replicate_meaning()
# says so when a column looks technical.

#' Declare the experimental design (which column is the mouse, tissue, time ...)
#'
#' @param se SummarizedExperiment from [generate_count_matrix()] or [combine_PCR()].
#' @param subject Column with the animal / patient / independent culture (the
#'   unit of replication).
#' @param tissue Column with the tissue or organ (e.g. blood, lung, primary).
#' @param time Column with the time point (numeric, e.g. day).
#' @param group Column with the experimental group or treatment arm.
#' @param replicate Column with the independent **biological** replicate (a well,
#'   a flask, a separately seeded dish). Two biological replicates are two
#'   observations. Before 0.4.1 this role was documented as the technical
#'   replicate, but no function read it; declare `pcr_replicate` for that.
#' @param pcr_replicate Column with the **technical** replicate: the same material
#'   amplified or sequenced more than once. Two technical replicates are one
#'   observation measured twice, so every claim-producing function collapses them
#'   before testing and says in its output that it did.
#' @param cells Column with the number of cells the sample came from (used for
#'   detection limits and for bottleneck-aware sharing tests).
#' @param reference Optional reference samples, such as a pre-injection pool:
#'   an expression evaluated in `colData` (e.g. `"tissue == 'pool'"`), a
#'   TRUE/FALSE vector with one value per sample, or sample names. A vector or
#'   names are stored as the colData column `kx_reference`.
#' @return `se` with the roles stored in `metadata(se)$design`.
#' @examples
#' \dontrun{
#' se <- set_design(se, subject = "mouse", tissue = "tissue", time = "day",
#'                  group = "treatment", cells = "cells", reference = "tissue == 'pool'")
#' }
#' @noRd
set_design <- function(se, subject = NULL, tissue = NULL, time = NULL, group = NULL,
                       replicate = NULL, pcr_replicate = NULL, cells = NULL,
                       reference = NULL) {
  se <- .ensure_se(se)
  cd <- as.data.frame(SummarizedExperiment::colData(se), optional = TRUE)
  roles <- list(subject = subject, tissue = tissue, time = time, group = group,
                replicate = replicate, pcr_replicate = pcr_replicate, cells = cells)
  roles <- roles[!vapply(roles, is.null, logical(1))]
  miss <- unlist(roles)[!unlist(roles) %in% names(cd)]
  if (length(miss))
    stop("Not in colData: ", paste(miss, collapse = ", "), ". Columns are: ", paste(names(cd), collapse = ", "))
  if (!is.null(time) && anyNA(suppressWarnings(as.numeric(as.character(cd[[time]][!is.na(cd[[time]])])))))
    stop("The time column '", time, "' must be numeric (e.g. day 7, not 'D7').")
  if (!is.null(cells) && !is.numeric(cd[[cells]])) stop("The cells column '", cells, "' must be numeric.")
  if (!is.null(reference)) {
    if (is.logical(reference) || (is.character(reference) && (length(reference) > 1 || reference %in% colnames(se)))) {
      if (is.character(reference)) {
        bad <- setdiff(reference, colnames(se))
        if (length(bad)) stop("`reference` names not among the samples: ", paste(bad, collapse = ", "))
        reference <- colnames(se) %in% reference
      }
      if (length(reference) != ncol(se)) stop("`reference` as TRUE/FALSE needs one value per sample (", ncol(se), ").")
      reference[is.na(reference)] <- FALSE
      SummarizedExperiment::colData(se)$kx_reference <- reference
      cd$kx_reference <- reference
      reference <- "kx_reference"
    }
    if (!is.character(reference) || length(reference) != 1)
      stop("`reference` must be an expression string, a TRUE/FALSE vector or sample names.")
    r <- .eval_in_coldata(reference, cd)
    if (!any(r)) stop("`reference` selects no samples: ", reference)
    roles$reference <- reference
  }
  S4Vectors::metadata(se)$design <- roles
  words <- c(subject = "unit (one per animal or culture)", group = "groups", tissue = "tissue",
             time = "time", pcr_replicate = "PCR replicate", replicate = "replicate",
             cells = "cell numbers", reference = "reference samples")
  w <- ifelse(is.na(words[names(roles)]), names(roles), words[names(roles)])
  message("Design recorded. ", paste(sprintf("%s: column '%s'", .title_case(w), unlist(roles)), collapse = "; "), ".")
  se
}

.eval_in_coldata <- function(expr, cd) {
  r <- tryCatch(eval(parse(text = expr), envir = cd, enclos = baseenv()),
                error = function(e) stop("Could not evaluate '", expr, "' on colData: ", conditionMessage(e), call. = FALSE))
  r <- as.logical(r); r[is.na(r)] <- FALSE
  if (length(r) != nrow(cd)) stop("'", expr, "' must give one TRUE/FALSE per sample.")
  r
}

# column name for a role: explicit argument wins, then the declared design,
# then NULL (or an error when required)
.role_col <- function(se, role, value = NULL, required = FALSE) {
  if (!is.null(value)) {
    if (!value %in% names(SummarizedExperiment::colData(se)))
      stop("Column '", value, "' (", role, ") not in colData.")
    return(value)
  }
  v <- S4Vectors::metadata(se)$design[[role]]
  if (is.null(v) && required)
    stop("This analysis needs a '", role, "' column: pass ", role, " = \"<column>\".", call. = FALSE)
  v
}

.role_values <- function(se, role, value = NULL, required = FALSE) {
  col <- .role_col(se, role, value, required)
  if (is.null(col)) return(NULL)
  v <- SummarizedExperiment::colData(se)[[col]]
  if (role == "time") v <- as.numeric(as.character(v))  # 0.7.15: a factor gave its level codes
  v
}

# detection: a barcode is present in a sample when it has >= min_reads reads
# and >= min_freq of the sample's reads

