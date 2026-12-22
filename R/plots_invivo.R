# Plots for in vivo and longitudinal analyses ---------------------------------------

#' Plot depth-corrected clonal diversity
#'
#' @param div The count object (diversity is then computed with its defaults).
#' @param x Column for the x axis (default `time` if present, else `sample_name`).
#' @param colour Column for colour (default `group`, else `tissue`, else none).
#' @param facet Column for panels (default `tissue` if present and not used for colour).
#' @param value `"rarefied"` (with 95% interval) or `"observed"`.
#' @param measure Optional: one measure only, as one plot without panels by measure:
#'   `"richness"` (the number of clones), `"shannon"` (Shannon diversity as the effective number
#'   of clones) or `"simpson"` (inverse Simpson). `NULL` (the default) draws all measures as panels.
#' @param ranges Draw the resampling range of each value. Default: `TRUE` for all measures,
#'   `FALSE` for one `measure`.
#' @param depth Used when `div` is the count object: the reads every sample is subsampled to
#'   before the diversity is worked out. `"min"` (default): the smallest sample (of at least
#'   1,000 reads); a number: that many reads; `"none"`: no subsampling, every sample on all its
#'   reads. Subsampling draws reads at random without replacement, 20 times, and averages.
#' @return ggplot.
#' @export
plot_diversity <- function(div, x = NULL, colour = NULL, facet = NULL, value = c("rarefied", "observed"),
                           measure = NULL, ranges = is.null(measure), depth = "min") {
  value <- match.arg(value)
  one <- NULL
  if (!is.null(measure)) {
    one <- .diversity_measure(measure)
  }
  # INS-033: the count object itself works too (one call in the guide)
  if (methods::is(div, "SummarizedExperiment")) {
    se <- div
    # without ranges on the plot the note about what the ranges mean is not needed
    div <- if (ranges) clonal_diversity(se, depth = depth) else .quiet_diversity(se, depth = depth)
    div <- .add_sheet_labels(div, se)
  }
  div <- as.data.frame(div)
  if (!is.null(one)) {
    div <- div[div$q == one$q, , drop = FALSE]
    if (!nrow(div)) stop("The diversity table has no ", one$name, " (q = ", one$q, ").", call. = FALSE)
  }
  if (!nrow(div))
    .stop_empty("the diversity table is empty",
                "clonal_diversity() returns no rows when no sample reaches min_depth")
  if (value == "rarefied" && all(is.na(div$rarefied))) value <- "observed"
  if (is.null(x)) x <- if ("time" %in% names(div)) "time" else "sample_name"
  if (!x %in% names(div)) stop("The diversity table has no column '", x, "'.", call. = FALSE)
  if (is.null(colour)) colour <- intersect(c("group", if (!x %in% c("sample_name", "time", "tissue")) x, "tissue"), names(div))[1]
  if (is.null(facet) && "tissue" %in% names(div) && !identical(colour, "tissue") && x != "sample_name") facet <- "tissue"
  div$y <- div[[value]]
  div$xv <- div[[x]]
  div$cv <- if (!is.na(colour %||% NA)) as.character(div[[colour]]) else "all"
  # an NA group would be dropped from the manual colour scale and drawn grey
  div$cv[is.na(div$cv)] <- "NA"
  # INS-033: rows with no value on the x axis (e.g. the baseline, which belongs to no group)
  # are left out with one plain line, instead of a warning about points not drawn
  none <- is.na(div$xv) | (is.character(div$xv) & !nzchar(div$xv %||% ""))
  if (any(none)) {
    message("Not shown (no ", x, "): ", paste(unique(div$sample_name[none]), collapse = ", "))
    div <- div[!none, , drop = FALSE]
    if (!nrow(div)) .stop_empty(sprintf("no sample has a value in '%s'", x))
  }
  pd <- ggplot2::position_dodge(width = if (is.numeric(div$xv)) 1.5 else 0.5)
  p <- ggplot(div, aes(xv, y, colour = cv)) +
    geom_point(size = 2.2, position = pd)
  if (value == "rarefied" && ranges) p <- p + ggplot2::geom_errorbar(aes(ymin = lower, ymax = upper), width = 0, position = pd)
  if (is.numeric(div$xv) && "subject" %in% names(div))
    p <- p + ggplot2::geom_line(aes(group = interaction(subject, cv)), alpha = 0.4, position = pd)
  fac <- if (!is.null(one)) { if (!is.null(facet)) stats::as.formula(paste(". ~", facet)) else NULL }
         else if (!is.null(facet)) stats::as.formula(paste("measure ~", facet)) else stats::as.formula("measure ~ .")
  cv_lv <- sort(unique(div$cv))
  cap <- .legend_cap(cv_lv, 20)
  if (!is.null(fac)) p <- p + ggplot2::facet_grid(fac, scales = "free_y", labeller = ggplot2::labeller(measure = ggplot2::label_wrap_gen(12)))
  ylab <- if (!is.null(one)) one$ylab else if (value == "rarefied" && ranges) "Diversity (subsampled reads, 95% range)"
          else if (value == "rarefied") "Diversity (subsampled reads)" else "Diversity (all reads)"
  p <- p +
    scale_color_manual(values = .group_palette(cv_lv), name = .title_case(colour %||% ""), breaks = cap$breaks) +
    labs(title = if (!is.null(one)) one$title else "Clone diversity per sample", x = if (x == "sample_name") NULL else .title_case(x),
         y = ylab,
         subtitle = if (value == "rarefied") sprintf("Subsampled to %s reads", format(stats::median(div$depth, na.rm = TRUE), big.mark = ",")) else NULL) +
    theme_klonetix(x_angle = if (is.numeric(div$xv)) 0 else 45)
  if (!is.numeric(div$xv)) p <- p + ggplot2::scale_x_discrete(labels = .wrap_labels(16))
  .add_caption(p, cap$note)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# INS-034: one diversity measure by its plain name
.diversity_measure <- function(measure) {
  m <- tolower(measure[1])
  tab <- list(richness = list(q = 0, name = "richness", title = "Clone richness per sample", ylab = "Clones (richness)"),
              shannon = list(q = 1, name = "Shannon diversity", title = "Shannon diversity per sample",
                             ylab = "Shannon diversity (effective number of clones)"),
              simpson = list(q = 2, name = "inverse Simpson", title = "Inverse Simpson diversity per sample",
                             ylab = "Inverse Simpson (effective number of clones)"))
  if (!m %in% names(tab)) stop("measure must be \"richness\", \"shannon\" or \"simpson\".", call. = FALSE)
  tab[[m]]
}

# INS-034: the sample sheet's own label columns (strain, tissue, ...) next to the diversity values
.add_sheet_labels <- function(div, se) {
  cd <- as.data.frame(SummarizedExperiment::colData(se), optional = TRUE)
  labs <- intersect(S4Vectors::metadata(se)$sheet_labels %||% character(), names(cd))
  labs <- setdiff(labs, names(div))
  for (l in labs) div[[l]] <- as.character(cd[[l]])[match(div$sample_name, colnames(se))]
  div
}

#' Diversity of every sample, as a table
#'
#' One row per sample: its label columns from the sample sheet, the number of reads every
#' sample was subsampled to, the number of clones (richness) and Shannon diversity as the
#' effective number of clones (the number of equally large clones that would give the same
#' diversity). Both are computed on the subsampled reads, so samples of different depth
#' compare fairly.
#'
#' @param se The count object, best after [combine_PCR()].
#' @param depth Reads to subsample every sample to: `"min"` (the default) is the smallest sample
#'   (of at least 1,000 reads); a number gives that many reads; `"none"` uses all the reads of
#'   every sample, with no subsampling. Subsampling draws reads at random without replacement,
#'   20 times, and the values are averaged over the 20 draws.
#' @return A data.frame.
#' @export
diversity_table <- function(se, depth = "min") {
  div <- .quiet_diversity(se, q = c(0, 1), depth = depth)
  div <- .add_sheet_labels(as.data.frame(div), se)
  labs <- intersect(S4Vectors::metadata(se)$sheet_labels %||% character(), names(div))
  w <- div[div$q == 0, c("sample_name", labs, "depth"), drop = FALSE]
  # with no subsampling (depth = "none"): the values on all reads, and every sample's own reads.
  # A sample too small to subsample stays NA, so it is never compared on more reads than the others
  none <- identical(depth, "none")
  val <- if (none) div$observed else div$rarefied
  if (none) w$depth <- div$lib_size[div$q == 0]
  w$clones <- round(val[div$q == 0][match(w$sample_name, div$sample_name[div$q == 0])])
  w$shannon <- round(val[div$q == 1][match(w$sample_name, div$sample_name[div$q == 1])], 1)
  names(w)[names(w) == "sample_name"] <- "sample"
  names(w)[names(w) == "depth"] <- "reads"
  rownames(w) <- NULL
  w
}

# clonal_diversity() without the note about resampling ranges (for outputs that show no ranges)
.quiet_diversity <- function(se, ...) {
  old <- options(klonetix.diversity_caveat = FALSE); on.exit(options(old))
  clonal_diversity(se, ...)
}
