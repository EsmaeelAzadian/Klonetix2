# Clonal diversity with correction for sequencing depth ---------------------------

.hill <- function(x, q) {
  x <- x[x > 0]; if (!length(x)) return(0)
  p <- x / sum(x)
  if (q == 0) return(length(p))
  if (q == 1) return(exp(-sum(p * log(p))))
  sum(p^q)^(1 / (1 - q))
}

#' Clonal diversity (Hill numbers) corrected for sequencing depth
#'
#' Raw diversity grows with sequencing depth, so samples sequenced to
#' different depths cannot be compared directly. Each sample is rarefied
#' (reads drawn without replacement) to a common depth `n_boot` times, and
#' Hill numbers are computed on each draw:
#'
#' * q = 0: richness (number of clones);
#' * q = 1: exp(Shannon entropy), the number of "typical" clones;
#' * q = 2: inverse Simpson, the number of dominant clones.
#'
#' Also reported per sample: observed values on all reads, the Chao1 richness
#' estimate, sample coverage (Good-Turing, 1 - singletons / reads) and
#' evenness (q1 / q0).
#'
#' @param se SummarizedExperiment (raw counts are used).
#' @param q Orders of diversity.
#' @param depth `"min"` (the smallest library among the kept samples), `"none"`
#'   (no rarefaction) or a number of reads.
#' @param min_depth Samples with fewer reads are excluded from rarefaction
#'   (reported with `rarefied = NA`), so one tiny sample does not force all
#'   others down to its depth.
#' @param n_boot Number of rarefaction draws (gives the 95% interval).
#' @param seed Random seed. Each sample's draws are seeded from this and the sample's name,
#'   and barcodes are drawn in name order, so the result does not depend on row or column order.
#' @return data.frame: one row per sample and q, with design columns.
#' @section What the interval is, and is not:
#'   The interval is over repeated read resampling within each sample, so it shows how
#'   much the estimate depends on sequencing depth. It is not a spread over animals or
#'   cultures, and two non-overlapping intervals here are **not** evidence that two
#'   groups differ. A between-group claim needs one value per animal and a test over
#'   animals.
#' @noRd
clonal_diversity <- function(se, q = c(0, 1, 2), depth = "min", min_depth = 1000, n_boot = 20, seed = 1) {
  se <- .ensure_se(se)
  m <- SummarizedExperiment::assay(se, "counts")
  storage.mode(m) <- "integer"
  ls <- colSums(m)
  keep <- ls >= min_depth
  if (identical(depth, "none")) D <- NA_integer_
  else if (identical(depth, "min")) {
    if (!any(keep)) stop("No sample has at least min_depth = ", min_depth, " reads.")
    D <- unname(min(ls[keep]))
  } else D <- as.integer(depth)
  if (!is.na(D)) {
    keep <- keep & ls >= D
    if (any(!keep)) message("Every sample was subsampled to ", format(D, big.mark = ","), " reads, so samples of different depth compare fairly. ",
                            "These have fewer reads and were not subsampled: ", paste(colnames(se)[!keep], collapse = ", "))
    else message("Every sample was subsampled to ", format(D, big.mark = ","), " reads, so samples of different depth compare fairly.")
  }
  # INS-023 C10. The draws must not depend on the order of rows or columns: rarefy_cpp
  # draws barcode by barcode, so each sample's barcodes are put in name order first, and
  # each sample gets its own seed from `seed` and its name rather than its position.
  bc_ord <- if (!is.null(rownames(m)) && !anyDuplicated(rownames(m))) order(rownames(m), method = "radix") else seq_len(nrow(m))
  m <- m[bc_ord, , drop = FALSE]
  .sample_seed <- function(nm) {
    v <- utf8ToInt(enc2utf8(as.character(nm)))
    as.integer((seed + sum(as.numeric(v) * seq_along(v) * 31)) %% .Machine$integer.max)
  }
  res <- list()
  for (j in seq_len(ncol(m))) {
    .keep_user_seed()
    set.seed(.sample_seed(if (is.null(colnames(m))) j else colnames(m)[j]))
    x <- m[, j]
    f1 <- sum(x == 1); f2 <- sum(x == 2)
    chao1 <- sum(x > 0) + f1 * (f1 - 1) / (2 * (f2 + 1))
    cover <- if (ls[j] > 0) unname(1 - f1 / ls[j]) else NA_real_
    obs <- vapply(q, function(qq) .hill(x, qq), numeric(1))
    if (!is.na(D) && keep[j]) {
      xb <- x[x > 0]
      boot <- vapply(seq_len(n_boot), function(b) {
        r <- rarefy_cpp(xb, D); vapply(q, function(qq) .hill(r, qq), numeric(1))
      }, numeric(length(q)))
      boot <- matrix(boot, nrow = length(q))
      rar <- rowMeans(boot)
      lo <- apply(boot, 1, stats::quantile, 0.025); hi <- apply(boot, 1, stats::quantile, 0.975)
    } else rar <- lo <- hi <- rep(NA_real_, length(q))
    res[[j]] <- data.frame(sample_name = colnames(se)[j], q = q, observed = obs, rarefied = rar,
                           lower = lo, upper = hi, depth = if (!is.na(D) && keep[j]) D else NA_integer_,
                           lib_size = unname(ls[j]), chao1 = chao1, coverage = cover,
                           evenness = obs[match(1, q)] / max(obs[match(0, q)], 1), stringsAsFactors = FALSE)
  }
  out <- do.call(rbind, res)
  for (r in c("subject", "tissue", "time", "group")) {
    v <- .role_values(se, r)
    if (!is.null(v)) out[[r]] <- v[match(out$sample_name, colnames(se))]
  }
  lab <- c(`0` = "richness (q0)", `1` = "Shannon (q1)", `2` = "inverse Simpson (q2)")
  ml <- ifelse(as.character(q) %in% names(lab), lab[as.character(q)], paste0("Hill q", q))
  out$measure <- factor(ml[match(out$q, q)], levels = ml)
  # INS-007 0.3. The interval here is over repeated read resampling WITHIN a sample, so
  # it describes how much the estimate moves with sequencing depth. It says nothing
  # about how much diversity varies between animals, which is what a between-group
  # claim needs, and two non-overlapping intervals from this function are not evidence
  # of a group difference: that needs one value per subject and a test over subjects.
  attr(out, "interval_caveat") <- paste0(
    "The interval is over read resampling within each sample (rarefaction), not over ",
    "animals or cultures. It shows how much the estimate depends on sequencing depth. ",
    "Do NOT compare groups by whether these intervals overlap: a comparison of groups ",
    "needs one value per animal and a test over animals.")
  if (isTRUE(getOption("klonetix.diversity_caveat", TRUE)))
    message("The ranges (lower, upper) come from resampling reads within each sample, not from comparing ",
            "animals. Do not compare groups by whether these ranges overlap.")
  rownames(out) <- NULL
  out
}

# Comparing diversity between groups -----------------------------------------------

