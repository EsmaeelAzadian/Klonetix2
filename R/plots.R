# All plotting functions accept a Klonetix SummarizedExperiment (preferred)
# or, for backwards compatibility, a plain barcode x sample matrix.

#' Klonetix ggplot theme
#'
#' Clean publication theme used by all Klonetix plots: white background, no
#' grid, black axis lines, bold black text. Add it to your own plots with
#' `+ theme_klonetix()`.
#'
#' @param base_size Base font size.
#' @param x_angle Angle of x-axis labels.
#' @param axis_y Draw the y axis line and ticks.
#' @return A ggplot2 theme.
#' @noRd
theme_klonetix <- function(base_size = 11, x_angle = 45, axis_y = TRUE) {
  th <- ggplot2::theme_classic(base_size = base_size) +
    theme(
      panel.grid = element_blank(),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      axis.line = element_line(linewidth = 0.5, colour = "black"),
      axis.ticks = element_line(colour = "black"),
      axis.text = element_text(colour = "black", face = "bold", size = base_size * 0.8),
      axis.text.x = element_text(angle = x_angle, hjust = if (x_angle == 0) 0.5 else 1,
                                 vjust = if (x_angle == 90) 0.5 else 1),
      axis.title = element_text(face = "bold", size = base_size * 0.9),
      plot.title = element_text(face = "bold", size = base_size * 1.1),
      plot.subtitle = element_text(colour = "black", size = base_size * 0.8),
      plot.caption = element_text(colour = "black"),
      legend.title = element_text(face = "bold", size = base_size * 0.8),
      legend.text = element_text(face = "bold", size = base_size * 0.75),
      legend.key = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = base_size * 0.9))
  if (!axis_y) th <- th + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())
  th
}

# 0.7.12: x labels at 45 degrees hang to the left of their column, so the first one ran off the
# plot when the y axis has no text to make room. A left margin from the label's width (in points:
# about 0.6 of the font size per character of its longest line, times cos 45).
.angled_label_margin <- function(first_label, size = 8.8, base = 5.5) {
  w <- max(nchar(strsplit(as.character(first_label), "\n", fixed = TRUE)[[1]]), 1)
  ggplot2::margin(base, base, base, max(base, 0.68 * size * w * 0.72), unit = "pt")
}

# add the hover-text aesthetic only for interactive (plotly) plots, so static
# plots do not warn about an unknown aesthetic
.with_text <- function(mapping, interactive) {
  if (!isTRUE(interactive)) return(mapping)
  structure(c(unclass(mapping), unclass(aes(text = text))), class = class(mapping))
}

.save_gg <- function(p, save_pdf, pdf_name, w, h) {
  if (isTRUE(save_pdf)) {
    ggplot2::ggsave(pdf_name, plot = p, width = w, height = h)
    message(pdf_name, " saved in ", normalizePath(dirname(pdf_name)))
  }
}

.sample_order <- function(se, samples, order_by) {
  if (is.null(order_by) || !methods::is(se, "SummarizedExperiment")) return(samples)
  cd <- as.data.frame(SummarizedExperiment::colData(se), optional = TRUE)[samples, , drop = FALSE]
  if (!all(order_by %in% names(cd))) stop("colData has no column(s): ", paste(setdiff(order_by, names(cd)), collapse = ", "))
  samples[do.call(order, unname(as.list(cd[, order_by, drop = FALSE])))]
}

# ---- palettes and label helpers ------------------------------------------------
#
# Qualitative colours are taken from the Okabe-Ito palette, which stays
# distinguishable under deuteranopia and protanopia. The old hand-picked set
# had pairs that collapse for red-green colour blindness (teal vs grey,
# blue vs purple), so groups could not be told apart.

# CVD-safe qualitative colours; yellow last (it is weak on a white panel)
.KX_QUAL <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7",
              "#E69F00", "#56B4E9", "#666666", "#F0E442")

# n qualitative colours: the safe set first, then a ramp through it
.qual_colors <- function(n) {
  if (n <= 0) return(character(0))
  if (n <= length(.KX_QUAL)) return(.KX_QUAL[seq_len(n)])
  colorRampPalette(.KX_QUAL)(n)
}

# distinct, strong colours for groups (flask, condition, ...)
.group_palette <- function(lv, colors = NULL) {
  if (!is.null(colors)) return(colors[lv])
  stats::setNames(rep(.KX_QUAL, length.out = length(lv)), lv)
}

# Shorten long labels (60-nt barcode sequences are unreadable as axis labels
# and, truncated naively, several clones collapse onto one row). Uniqueness is
# always preserved, so two clones never share a label.

# Wrap (never truncate) sample names, which carry meaning. scales::label_wrap()
# only breaks on whitespace, which never happens in names like
# "M1_blood_D28_rep2", so break on the usual separators and, failing that, hard
# wrap: a 54-character label running off the panel is worse than two lines.
.wrap_labels <- function(width = 16) {
  function(x) {
    x <- as.character(x)
    vapply(x, function(s) {
      if (is.na(s) || nchar(s) <= width) return(s)
      parts <- unlist(strsplit(s, "(?<=[_ .+-])", perl = TRUE))
      out <- character(0); cur <- ""
      for (p in parts) {
        while (nchar(p) > width) {
          if (nzchar(cur)) { out <- c(out, cur); cur <- "" }
          out <- c(out, substr(p, 1, width)); p <- substr(p, width + 1, nchar(p))
        }
        if (nchar(cur) + nchar(p) > width) { out <- c(out, cur); cur <- p } else cur <- paste0(cur, p)
      }
      if (nzchar(cur)) out <- c(out, cur)
      paste(out, collapse = "\n")
    }, character(1), USE.NAMES = FALSE)
  }
}

# The breaks to show in a legend, plus a note when some are left out.
# Not capping must give waiver(), not NULL: in a scale, breaks = NULL removes
# the legend altogether.
.legend_cap <- function(keys, max_keys = 20) {
  keys <- unique(as.character(keys[!is.na(keys)]))
  if (length(keys) <= max_keys)
    return(list(breaks = ggplot2::waiver(), note = NULL, capped = FALSE))
  list(breaks = keys[seq_len(max_keys)], capped = TRUE,
       note = sprintf("Legend: showing top %d of %d", max_keys, length(keys)))
}

# add a line to a plot's caption without dropping what is already there
.add_caption <- function(p, note) {
  if (is.null(note) || !length(note)) return(p)
  old <- p$labels$caption
  p + labs(caption = paste(c(old, note), collapse = "\n"))
}

# nothing left to draw: say what to change instead of returning an empty panel
.stop_empty <- function(what, hint = NULL) {
  stop("Nothing to plot: ", what, if (!is.null(hint)) paste0(". ", hint) else "", call. = FALSE)
}

# ---- reads per sample -----------------------------------------------------------

#' Plot total reads per sample
#'
#' @param x SummarizedExperiment or count matrix.
#' @param log Use log10 scale.
#' @param cols_with_replicates,cols_without_replicates Columns to colour as
#'   kept (blue) or removed (red).
#' @param save_pdf,pdf_width,pdf_height PDF options (file `reads_per_sample.pdf`).
#' @return ggplot object.
#' @export
plot_reads_per_sample <- function(x, log = TRUE, cols_with_replicates = NULL, cols_without_replicates = NULL,
                                  save_pdf = FALSE, pdf_width = 10, pdf_height = 8) {
  m <- .get_assay(x, if (methods::is(x, "SummarizedExperiment")) "counts" else NULL)
  if (!ncol(m)) .stop_empty("the object has no samples")
  df <- data.frame(Sample = colnames(m), TotalReads = colSums(m))
  if (all(df$TotalReads == 0))
    .stop_empty("every sample has 0 reads", "Check the extraction / assignment step before plotting")
  df$status <- ifelse(df$Sample %in% cols_with_replicates, "Kept",
                      ifelse(df$Sample %in% cols_without_replicates, "Removed", "Sample"))
  df$Sample <- stats::reorder(df$Sample, -df$TotalReads)
  # a sample with 0 reads has no place on a log axis: its bar would simply
  # disappear, so draw it one decade below the smallest real bar and label it
  zero <- df$TotalReads == 0
  df$y <- df$TotalReads
  if (log && any(zero)) {
    df$y[zero] <- min(df$TotalReads[!zero]) / 10
    message(sum(zero), " sample(s) with 0 reads cannot be drawn on a log scale and are marked \"0\": ",
            paste(as.character(df$Sample[zero]), collapse = ", "))
  }
  p <- ggplot(df, aes(x = Sample, y = y, fill = status)) +
    geom_col(width = 0.75) +
    scale_fill_manual(values = c(Kept = "#0072B2", Removed = "#C0392B", Sample = "grey40"),
                      guide = if (is.null(cols_with_replicates) && is.null(cols_without_replicates)) "none" else "legend") +
    ggplot2::scale_x_discrete(labels = .wrap_labels(16)) +
    labs(title = "Total reads per sample", x = NULL, y = if (log) "Reads (log10 scale)" else "Reads", fill = NULL) +
    theme_klonetix(x_angle = 90) + theme(legend.position = "top")
  if (any(zero))
    p <- p + ggplot2::geom_text(data = df[zero, , drop = FALSE], aes(x = Sample, y = y, label = "0"),
                                vjust = -0.4, size = 3, fontface = "bold", inherit.aes = FALSE)
  if (log) p <- p + ggplot2::scale_y_log10(labels = scales::label_comma(), expand = ggplot2::expansion(mult = c(0, 0.08)))
  else p <- p + scale_y_continuous(labels = scales::label_comma(), expand = ggplot2::expansion(mult = c(0, 0.08)))
  if (any(zero))
    p <- .add_caption(p, if (log) "Bars marked 0: no reads at all (drawn below the smallest real bar)."
                         else "Bars marked 0: no reads at all.")
  .save_gg(p, save_pdf, if (log) "log_reads_per_sample.pdf" else "reads_per_sample.pdf", pdf_width, pdf_height)
  p
}

# ---- correlation -----------------------------------------------------------------

#' Sample correlation matrix
#'
#' The numbers behind [plot_sample_correlation()]. Samples with no variation (no reads, or
#' one barcode) have an undefined correlation and are dropped with a message, because
#' plotting them as 0 would read as "uncorrelated".
#'
#' @param x SummarizedExperiment or normalised matrix.
#' @param assay Assay to use (default `"logcpm"`).
#' @param method Correlation method.
#' @return A numeric correlation matrix, samples x samples.
#' @noRd
sample_correlation <- function(x, assay = "logcpm", method = "pearson") {
  m <- .get_assay(x, assay)
  if (nrow(m) < 3)
    stop("A sample correlation needs at least 3 barcodes (this object has ", nrow(m), ").", call. = FALSE)
  # a sample with no variation (e.g. 0 reads) has an undefined correlation;
  # silently plotting it as 0 would read as "uncorrelated", so drop it and say so
  flat <- apply(m, 2, function(v) !any(is.finite(v)) || stats::sd(v) == 0)
  if (any(flat)) {
    message("Dropped ", sum(flat), " sample(s) with no variation (correlation undefined): ",
            paste(colnames(m)[flat], collapse = ", "))
    m <- m[, !flat, drop = FALSE]
  }
  if (ncol(m) < 2)
    stop("A sample correlation needs at least 2 samples with variation (", ncol(m), " left).", call. = FALSE)
  cm <- stats::cor(m, method = method); cm[is.na(cm)] <- 0
  cm
}

#' Plot sample correlation heatmap
#'
#' Pearson correlation between samples (on `logcpm` by default), as a ggplot heatmap with
#' the samples ordered by complete-linkage clustering of `1 - r`.
#'
#' INS-013 B2: this used to draw with corrplot, which writes to the graphics device, and to
#' return the correlation MATRIX. Every other `plot_*` in the package returns a ggplot, so
#' callers that treat the result as one -- `ggsave`, `grid.draw`, saving a figure as `.rds`
#' for later editing -- failed on this one alone. The INS-012 figure export hit it: `ggsave`
#' had already written a PDF that was not a figure of anything before `grid.draw` errored.
#' The matrix is still available with `return_matrix = TRUE`.
#'
#' @param x SummarizedExperiment or normalised matrix.
#' @param assay Assay to use (default `"logcpm"`).
#' @param type `"full"` draws the whole matrix; `"upper"` leaves the lower triangle blank.
#' @param method Correlation method.
#' @param return_matrix Return the correlation matrix instead of the plot.
#' @param save_pdf,pdf_name,pdf_width,pdf_height PDF options.
#' @return A `ggplot`, or the correlation matrix when `return_matrix = TRUE`.
#' @export
plot_sample_correlation <- function(x, assay = "logcpm", type = c("full", "upper"), method = "pearson",
                                    return_matrix = FALSE,
                                    save_pdf = FALSE, pdf_name = "correlation_plot.pdf",
                                    pdf_width = 8, pdf_height = 6) {
  type <- match.arg(type)
  cm <- sample_correlation(x, assay = assay, method = method)
  if (isTRUE(return_matrix)) return(cm)
  # The same ordering corrplot(order = "hclust", hclust.method = "complete") used, computed
  # here so the figure does not depend on a plotting package to decide its axes.
  ord <- if (ncol(cm) > 2) stats::hclust(stats::as.dist(1 - cm), method = "complete")$order
         else seq_len(ncol(cm))
  lv <- colnames(cm)[ord]
  df <- data.frame(a = rep(lv, times = length(lv)), b = rep(lv, each = length(lv)),
                   r = as.vector(cm[lv, lv]), stringsAsFactors = FALSE)
  if (type == "upper") {
    i <- match(df$a, lv); j <- match(df$b, lv)
    df <- df[i <= j, , drop = FALSE]
  }
  df$a <- factor(df$a, levels = lv); df$b <- factor(df$b, levels = rev(lv))
  lo <- min(0, min(cm))
  p <- ggplot(df, aes(x = a, y = b, fill = r)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.3) +
    ggplot2::scale_fill_gradientn(
      colours = c("#2166AC", "#67A9CF", "#F7F7F7", "#EF8A62", "#B2182B"),
      limits = c(lo, 1), name = "Correlation") +
    ggplot2::scale_x_discrete(labels = .wrap_labels(16)) +
    labs(x = NULL, y = NULL, title = "Correlation between samples",
         subtitle = sprintf("%s correlation of %s", .title_case(method), .assay_words(assay))) +
    theme_klonetix() +
    theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 7),
          axis.text.y = ggplot2::element_text(size = 7),
          panel.grid = ggplot2::element_blank())
  .save_gg(p, save_pdf, pdf_name, pdf_width, pdf_height)
  p
}

# ---- scatter ------------------------------------------------------------------------

#' Scatterplot of barcode abundance between two samples
#'
#' @param x SummarizedExperiment or normalised matrix.
#' @param sample1,sample2 Column names.
#' @param assay Assay (default `"logcpm"`).
#' @param color_by_barcode Colour points with the barcode colours (if a legend exists).
#' @param save_pdf,pdf_name,pdf_width,pdf_height PDF options.
#' @return ggplot object.
#' @export
plot_barcode_scatter <- function(x, sample1, sample2, assay = "logcpm", color_by_barcode = TRUE,
                                 save_pdf = FALSE, pdf_name = NULL, pdf_width = 6, pdf_height = 6) {
  m <- .get_assay(x, assay)
  if (!all(c(sample1, sample2) %in% colnames(m))) stop("Both samples must be columns of x. Available: ", paste(colnames(m), collapse = ", "))
  df <- data.frame(a = m[, sample1], b = m[, sample2], Barcode = .bc_labels(x))
  n_all <- nrow(df)
  df <- df[df$a > 0 | df$b > 0, , drop = FALSE]
  if (!nrow(df))
    .stop_empty(sprintf("no barcode has any signal in %s or %s", sample1, sample2),
                "Both samples are empty in this assay")
  # cor() on a sample with no variation (or a single point) is NA and warns;
  # report that instead of printing "r = NA" next to a warning
  flat <- function(v) nrow(df) < 3 || !isTRUE(stats::sd(v) > 0)
  r <- if (flat(df$a) || flat(df$b)) NA_real_ else stats::cor(df$a, df$b)
  cols <- .bc_colors(x)
  lim <- range(c(df$a, df$b))
  if (diff(lim) == 0) lim <- lim + c(-1, 1) * max(abs(lim[1]) * 0.05, 0.5)   # single point / all equal
  p <- ggplot(df, aes(a, b)) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "grey55", linewidth = 0.4)
  p <- if (color_by_barcode && !is.null(cols)) {
    p + geom_point(aes(colour = Barcode), alpha = 0.8, size = 1.8) + scale_color_manual(values = cols, guide = "none")
  } else p + geom_point(colour = "#2E86C1", alpha = 0.6, size = 1.6)
  rtxt <- if (is.na(r)) "Pearson r = not defined (no variation)" else sprintf("Pearson r = %.3f", r)
  p <- p + ggplot2::coord_equal(xlim = lim, ylim = lim) +
    labs(title = if (nchar(sample1) + nchar(sample2) > 34) paste0(sample1, "\nvs ", sample2) else paste(sample1, "vs", sample2),
         subtitle = sprintf("%s (on %s)\n%s clones shown: those found in at least one of the two",
                            rtxt, .assay_words(assay), format(nrow(df), big.mark = ",")),
         x = paste0(sample1, " (", .assay_words(assay), ")"), y = paste0(sample2, " (", .assay_words(assay), ")")) +
    theme_klonetix(x_angle = 0)
  .save_gg(p, save_pdf, if (is.null(pdf_name)) paste0("barcode_scatter_", sample1, "_vs_", sample2, ".pdf") else pdf_name,
           pdf_width, pdf_height)
  p
}

# ---- heatmap ----------------------------------------------------------------------------

#' Barcode heatmap
#'
#' @param x SummarizedExperiment or normalised matrix.
#' @param assay Assay (default `"logcpm"`).
#' @param title Title (also the PDF file name).
#' @param color_palette Colours.
#' @param scale `"row"`, `"column"` or `"none"`.
#' @param top_n Show only the `top_n` most abundant barcodes (all if `NULL`).
#' @param annotation_col A colData column; the samples are split into panels by its values.
#' @param save_pdf,pdf_width,pdf_height PDF options.
#' @return A ggplot (a pheatmap object before 0.7.2).
#' @export
plot_barcode_heatmap <- function(x, assay = "logcpm", title = "Clone sizes across samples",
                                 color_palette = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(100),
                                 scale = c("row", "column", "none"), top_n = NULL, annotation_col = NULL,
                                 save_pdf = FALSE, pdf_width = 10, pdf_height = 8) {
  scale <- match.arg(scale)
  m <- .get_assay(x, assay)
  if (!is.null(top_n)) {
    if (top_n < 1) stop("`top_n` must be at least 1.", call. = FALSE)
    m <- m[order(-rowSums(m)), , drop = FALSE][seq_len(min(top_n, nrow(m))), , drop = FALSE]
  } else if (nrow(m) > 5000) {
    # 0.7.16: clustering compares every clone with every other; 100,000 clones needed ~40 GB
    message("The heat map shows the 5,000 largest of ", format(nrow(m), big.mark = ","),
            " clones (clustering all of them needs too much memory). Set top_n to choose another number.")
    m <- m[order(-rowSums(m)), , drop = FALSE][seq_len(5000), , drop = FALSE]
  }
  if (scale == "row") {
    if (ncol(m) < 2)
      .stop_empty("a single sample cannot be row-scaled", "Use scale = \"none\" or scale = \"column\"")
    keep <- !is.na(apply(m, 1, stats::sd)) & apply(m, 1, stats::sd) > 0
    if (!any(keep))
      .stop_empty("every barcode has the same value in every sample, so nothing can be row-scaled",
                  "Use scale = \"none\"")
    if (!all(keep)) message("Dropped ", sum(!keep), " barcode(s) with no variation (cannot be row-scaled).")
    m <- m[keep, , drop = FALSE]
  }
  if (!nrow(m) || !ncol(m)) .stop_empty("the matrix has no rows or no columns")
  # pheatmap dies with "'breaks' are not unique" on a constant matrix
  if (diff(range(m, na.rm = TRUE)) == 0)
    .stop_empty(sprintf("every value of the '%s' matrix is %g, so the heat map would be one flat block",
                        assay, m[1]))
  # INS-033: a ggplot like every other plot here (it was a pheatmap object), so a title,
  # colours or sizes can be changed with `+`. Rows and columns are ordered by complete-linkage
  # clustering of the scaled values, as pheatmap did; the dendrograms are not drawn.
  z <- switch(scale, row = t(scale(t(m))), column = scale(m), none = m)
  z[!is.finite(z)] <- 0
  ro <- if (nrow(z) > 1) stats::hclust(stats::dist(z), method = "complete")$order else 1L
  co <- if (ncol(z) > 1) stats::hclust(stats::dist(t(z)), method = "complete")$order else 1L
  clone <- if (methods::is(x, "SummarizedExperiment")) .bc_labels(x)[match(rownames(m), rownames(x))] else rownames(m)
  clone <- make.unique(as.character(clone))
  df <- data.frame(Clone = factor(rep(clone, times = ncol(z)), levels = clone[ro]),
                   Sample = factor(rep(colnames(z), each = nrow(z)), levels = colnames(z)[co]),
                   value = as.vector(z), stringsAsFactors = FALSE)
  if (!is.null(annotation_col)) {
    if (!methods::is(x, "SummarizedExperiment")) stop("`annotation_col` needs the count object, not a matrix.", call. = FALSE)
    cd <- as.data.frame(SummarizedExperiment::colData(x), optional = TRUE)
    if (!annotation_col[1] %in% names(cd)) stop("colData has no column '", annotation_col[1], "'.", call. = FALSE)
    g <- as.character(cd[as.character(df$Sample), annotation_col[1]]); g[is.na(g)] <- "none"
    df$panel <- g
  }
  lim <- if (scale == "none") range(df$value) else c(-1, 1) * max(abs(df$value))
  p <- ggplot(df, aes(x = Sample, y = Clone, fill = value)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradientn(colours = color_palette, limits = lim,
                                  name = if (scale == "row") "Clone size\n(relative to\nits mean)" else .assay_words(assay)) +
    ggplot2::scale_x_discrete(labels = .wrap_labels(16), expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    labs(title = title, x = NULL, y = sprintf("Clone (%s)", format(nrow(m), big.mark = ","))) +
    theme_klonetix() +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line = element_blank(),
          plot.margin = .angled_label_margin(.wrap_labels(16)(levels(df$Sample))[1]))
  if (!is.null(annotation_col)) p <- p + facet_grid(~ panel, scales = "free_x", space = "free_x")
  .save_gg(p, save_pdf, paste0(gsub(" ", "_", title), ".pdf"), pdf_width, pdf_height)
  p
}

# ---- stacked bar ------------------------------------------------------------------------

#' Stacked bar plot of clonal composition
#'
#' Bars show each barcode's share of the sample's reads (computed from raw
#' counts, so bar heights are true proportions). Colours come from
#' [generate_barcode_legend()].
#'
#' @param x SummarizedExperiment.
#' @param top_n Colour the `top_n` most abundant barcodes; the rest are grouped
#'   as "Other" (grey). `NULL` shows all.
#' @param sample_order_by colData column(s) to order samples by.
#' @param facet_by colData column to split samples into panels.
#' @param col_ref Ignored when colours are stored in the object (old API: CSV path).
#' @param save_pdf,pdf_width,pdf_height PDF options (`stacked_bar_plot.pdf`).
#' @return ggplot object.
#' @export
plot_stacked_bar <- function(x, top_n = NULL, sample_order_by = NULL, facet_by = NULL, col_ref = NULL,
                             save_pdf = FALSE, pdf_width = 8, pdf_height = 6) {
  se <- .ensure_se(x)
  if (!"color" %in% names(SummarizedExperiment::rowData(se))) se <- generate_barcode_legend(se)
  m <- SummarizedExperiment::assay(se, "counts")
  if (!ncol(m)) .stop_empty("the object has no samples")
  depth <- colSums(m)
  if (all(depth == 0))
    .stop_empty("every sample has 0 reads, so no composition can be shown",
                "Check the extraction / assignment step before plotting")
  prop <- sweep(m, 2, pmax(depth, 1), "/")
  lab <- .bc_labels(se); col <- .bc_colors(se)
  rownames(prop) <- lab
  if (!is.null(top_n) && top_n < nrow(prop)) {
    keep <- names(sort(rowSums(prop), decreasing = TRUE))[seq_len(top_n)]
    other <- colSums(prop[!rownames(prop) %in% keep, , drop = FALSE])
    prop <- rbind(prop[keep, , drop = FALSE], Other = other)
    col <- c(col[keep], Other = "grey88")
  }
  df <- as.data.frame(as.table(prop)); names(df) <- c("Barcode", "Sample", "Proportion")
  df <- df[df$Proportion > 0, ]
  lv <- rownames(prop)[order(-rowSums(prop))]; if ("Other" %in% lv) lv <- c(setdiff(lv, "Other"), "Other")
  df$Barcode <- factor(df$Barcode, levels = rev(lv))
  lvl <- .sample_order(se, colnames(se), sample_order_by)
  df$Sample <- factor(df$Sample, levels = lvl)
  cd <- as.data.frame(SummarizedExperiment::colData(se), optional = TRUE)
  if (!is.null(facet_by)) {
    if (!facet_by %in% names(cd)) stop("colData has no column '", facet_by, "'.", call. = FALSE)
    df$facet <- cd[as.character(df$Sample), facet_by]
  }
  # a sample with 0 reads contributes no bar; without an explicit marker it
  # vanishes from the axis and reads as "never sequenced"
  empty <- names(depth)[depth == 0]
  zdf <- NULL
  if (length(empty)) {
    zdf <- data.frame(Sample = factor(empty, levels = lvl), Proportion = 0, stringsAsFactors = FALSE)
    if (!is.null(facet_by)) zdf$facet <- cd[empty, facet_by]
    message(length(empty), " sample(s) with 0 reads are shown as empty bars labelled \"no reads\": ",
            paste(empty, collapse = ", "))
  }
  p <- ggplot(df, aes(x = Sample, y = Proportion, fill = Barcode)) +
    geom_col(width = 0.8, colour = NA) +
    scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0)) +
    scale_fill_manual(values = col, guide = "none") +
    ggplot2::scale_x_discrete(drop = FALSE, labels = .wrap_labels(16)) +
    labs(x = NULL, y = "Share of the sample's reads", title = "Clone sizes in each sample",
         subtitle = if (!is.null(top_n) && top_n < nrow(m)) sprintf("The %d largest clones in colour; all others in light grey", top_n)) +
    theme_klonetix()
  if (!is.null(zdf)) {
    p <- p + ggplot2::geom_text(data = zdf, aes(x = Sample, y = 0.5, label = "no reads"),
                                inherit.aes = FALSE, angle = 90, size = 2.8, colour = "black",
                                fontface = "bold")
    p <- .add_caption(p, "Empty bars labelled \"no reads\": the sample has no reads at all.")
  }
  if (!is.null(facet_by)) p <- p + facet_grid(~ facet, scales = "free_x", space = "free_x")
  .save_gg(p, save_pdf, "stacked_bar_plot.pdf", pdf_width, pdf_height)
  p
}

# ---- bubble plot -----------------------------------------------------------------------

#' Barcode bubble plot
#'
#' Two layouts:
#'
#' * `layout = "clone_map"` (default). Every clone has a **fixed vertical
#'   position** in all samples (random, by abundance, or by first appearance),
#'   so a clone can be followed from left to right. Bubble **area** is the
#'   clone's frequency in the sample. Samples can be grouped (`group_by`), with
#'   coloured group headers and dashed separators, or laid out as a **timeline**
#'   (`x_by = "day"`) with sub-groups side by side (`dodge_by = "flask"`).
#' * `layout = "ranked"`. One labelled row per barcode (BC1, BC2, ...), useful
#'   for a small number of named clones.
#'
#' @param x SummarizedExperiment (barcode colours from [generate_barcode_legend()]).
#' @param samples Samples (columns) to show; default all.
#' @param layout `"clone_map"` or `"ranked"`.
#' @param top_n Show only the `top_n` clones (by mean frequency in the shown
#'   samples, or each sample's own top `top_n` with `top_by = "per_sample"`);
#'   `NULL` = all clones (default for `clone_map`).
#' @param top_by `"overall"` or `"per_sample"`.
#' @param min_freq Hide bubbles below this frequency (fraction, e.g. `1e-4`).
#' @param y_order `clone_map`: `"random"` (default, as in Klonetix figures),
#'   `"abundance"` (largest at the top) or `"first_seen"`.
#' @param group_by colData column; consecutive samples with the same value
#'   share a coloured header and are separated by dashed lines.
#' @param x_by colData column giving the x position (e.g. `"day"`): timeline layout.
#' @param dodge_by colData column; samples with the same `x_by` value are
#'   placed side by side and labelled in colour (e.g. `"flask"`).
#' @param sample_order_by colData column(s) to order the samples.
#' @param label_by colData column used as x-axis label (default: sample name).
#' @param group_colors Named colours for `group_by` / `dodge_by` values.
#' @param highlight Barcodes (bc_abr labels or sequences) to colour, or the
#'   name of a clone set; all others light grey.
#' @param size_breaks Frequency breaks (in %) shown in the size legend.
#' @param max_size Size of the largest bubble.
#' @param bubble_alpha Transparency.
#' @param seed Seed for the random clone positions.
#' @param title,subtitle Titles.
#' @param order_by,direction,size_by,show_labels,bubble_range `layout = "ranked"` only:
#'   row order (`"size"`, `"alphabet"`, `"first_seen"`), direction, size scale
#'   (`"proportion"`, `"cpm"`, `"logcpm"`, `"counts"`), axis labels, maximum size.
#' @param interactive Return a plotly object with hover information.
#' @param save_pdf,pdf_name,pdf_width,pdf_height PDF options.
#' @param col_ref Ignored (old API).
#' @param point_colour Outline colour of the bubbles (`layout = "clone_map"`). Default
#'   `NA`: no outline. `"black"` gives the classic outlined bubble.
#' @param point_stroke Outline width when `point_colour` is set.
#' @return ggplot (or plotly) object.
#' @export
plot_barcode_bubbles <- function(x, samples = NULL, layout = c("clone_map", "ranked"),
                                 top_n = NULL, top_by = c("overall", "per_sample"), min_freq = 0,
                                 y_order = c("random", "abundance", "first_seen"),
                                 group_by = NULL, x_by = NULL, dodge_by = NULL,
                                 sample_order_by = NULL, label_by = NULL, group_colors = NULL,
                                 highlight = NULL, size_breaks = c(0.01, 0.1, 1, 5, 15, 30),
                                 max_size = 14, bubble_alpha = 0.83, seed = 42,
                                 title = NULL, subtitle = NULL,
                                 order_by = c("size", "alphabet", "first_seen"), direction = c("desc", "asc"),
                                 size_by = c("proportion", "cpm", "logcpm", "counts"),
                                 show_labels = TRUE, bubble_range = c(1, 10),
                                 interactive = FALSE, save_pdf = FALSE, pdf_name = NULL,
                                 pdf_width = 9, pdf_height = 8, col_ref = NULL,
                                 point_colour = NA, point_stroke = 0.3) {
  layout <- match.arg(layout); top_by <- match.arg(top_by); y_order <- match.arg(y_order)
  # NA means "no outline". On a filled point ggplot drops every point whose colour is NA
  # (field report 2026-12-08 item 8), so the outline is drawn as its own layer, only when asked.
  if (length(point_colour) != 1) stop("point_colour must be one colour or NA.")
  se <- .ensure_se(x)
  highlight <- .resolve_clones(se, highlight)
  if (!"color" %in% names(SummarizedExperiment::rowData(se))) se <- generate_barcode_legend(se)
  if (is.null(samples)) samples <- colnames(se)
  miss <- setdiff(samples, colnames(se))
  if (length(miss)) stop("Samples not found: ", paste(miss, collapse = ", "))
  cd <- as.data.frame(SummarizedExperiment::colData(se), optional = TRUE)
  ord_cols <- unique(c(sample_order_by, if (is.null(sample_order_by)) c(group_by, x_by, dodge_by)))
  ord_cols <- ord_cols[!is.null(ord_cols)]
  if (length(ord_cols)) samples <- .sample_order(se, samples, ord_cols)

  counts <- SummarizedExperiment::assay(se, "counts")
  prop <- sweep(counts, 2, pmax(colSums(counts), 1), "/")[, samples, drop = FALSE]
  lab <- .bc_labels(se); names(lab) <- rownames(se)
  cols <- .bc_colors(se)

  present <- rowSums(prop > min_freq) > 0
  if (!any(present))
    .stop_empty(sprintf("no barcode is above min_freq = %g in any of the %d sample(s) shown",
                        min_freq, length(samples)),
                "Lower `min_freq`, or check that the samples have reads")
  score <- rowMeans(prop)
  keep <- if (is.null(top_n)) rownames(prop)[present] else if (top_by == "overall") {
    names(sort(score[present], decreasing = TRUE))[seq_len(min(top_n, sum(present)))]
  } else {
    unique(unlist(lapply(samples, function(s) { v <- prop[, s]; v <- v[v > min_freq]
      names(sort(v, decreasing = TRUE))[seq_len(min(top_n, length(v)))] })))
  }
  if (!length(keep)) .stop_empty("no clone is left after `top_n` / `min_freq` filtering")

  if (layout == "ranked") {
    return(.bubbles_ranked(se, samples, keep, prop, lab, cols, order_by, direction, size_by,
                           show_labels, bubble_range, bubble_alpha, highlight, min_freq,
                           group_by, interactive, save_pdf, pdf_name, pdf_width, pdf_height, title))
  }

  # ---- clone_map ------------------------------------------------------------
  n <- length(keep)
  ypos <- switch(y_order,
                 random = { .keep_user_seed(); set.seed(seed); stats::setNames(stats::runif(n, 0.02, 0.98), keep) },
                 abundance = stats::setNames(seq(0.98, 0.02, length.out = max(n, 2))[seq_len(n)],
                                             keep[order(-score[keep])]),
                 first_seen = {
                   first <- apply(prop[keep, , drop = FALSE] > min_freq, 1, function(z) which(z)[1])
                   o <- keep[order(first, -score[keep])]
                   stats::setNames(seq(0.98, 0.02, length.out = max(n, 2))[seq_len(n)], o)
                 })

  # x positions
  sample_lab <- if (!is.null(label_by)) as.character(cd[samples, label_by]) else samples
  sub_lab <- NULL
  if (!is.null(x_by)) {
    if (!x_by %in% names(cd)) stop("colData has no column '", x_by, "'.", call. = FALSE)
    xv <- cd[samples, x_by]
    # samples with no x value cannot be placed: they would be dropped silently
    if (anyNA(xv)) {
      message(sum(is.na(xv)), " sample(s) dropped: no value in '", x_by, "': ",
              paste(samples[is.na(xv)], collapse = ", "))
      samples <- samples[!is.na(xv)]
      if (!length(samples)) .stop_empty(paste0("every sample has NA in '", x_by, "'"))
      prop <- prop[, samples, drop = FALSE]
      xv <- cd[samples, x_by]
    }
    xl <- sort(unique(xv))
    base <- match(xv, xl)
    if (!is.null(dodge_by)) {
      dv <- as.character(cd[samples, dodge_by]); dl <- unique(dv)
      k <- stats::ave(seq_along(samples), base, FUN = seq_along)
      nk <- stats::ave(seq_along(samples), base, FUN = length)
      xpos <- base + (k - (nk + 1) / 2) * 0.32
      sub_lab <- data.frame(x = xpos, lab = dv, stringsAsFactors = FALSE)
      sub_cols <- .group_palette(dl, group_colors)
    } else xpos <- base
    axis_breaks <- seq_along(xl)
    axis_labels <- if (is.numeric(xl)) paste(.title_case(x_by), xl) else as.character(xl)
  } else {
    xpos <- seq_along(samples)
    axis_breaks <- xpos; axis_labels <- sample_lab
  }
  names(xpos) <- samples

  df <- data.frame(id = rep(keep, times = length(samples)), sample = rep(samples, each = n),
                   freq = as.vector(prop[keep, , drop = FALSE]), stringsAsFactors = FALSE)
  df <- df[df$freq > min_freq, , drop = FALSE]
  df$x <- xpos[df$sample]; df$y <- ypos[df$id]
  df$pct <- 100 * df$freq
  df$Barcode <- lab[df$id]
  df <- df[order(-df$pct), , drop = FALSE]           # small bubbles drawn on top
  fill_vals <- cols
  df$colour_key <- df$Barcode
  if (!is.null(highlight)) {
    hl <- lab[rownames(se) %in% highlight | lab %in% highlight]
    df$colour_key <- ifelse(df$Barcode %in% hl, df$Barcode, "other")
    fill_vals <- c(cols[hl], other = "grey85")
    df <- df[order(df$colour_key != "other", -df$pct), , drop = FALSE]
  }
  df$text <- sprintf("%s<br>%s<br>%.3f%%", df$Barcode, df$sample, df$pct)
  if (!nrow(df))
    .stop_empty(sprintf("no bubble is above min_freq = %g", min_freq), "Lower `min_freq`")

  brks <- size_breaks[size_breaks <= max(df$pct) * 1.05]
  if (!length(brks)) brks <- signif(max(df$pct), 1)
  y_top <- 1.0
  p <- ggplot(df, aes(x = x, y = y))

  # group headers + dashed separators (group_by, or x_by levels with dodge)
  if (!is.null(group_by) && is.null(x_by)) {
    if (!group_by %in% names(cd)) stop("colData has no column '", group_by, "'.", call. = FALSE)
    g <- as.character(cd[samples, group_by])
    # an NA group would get no colour and no header at all
    if (anyNA(g)) { message("Samples with no value in '", group_by, "' are grouped as \"NA\".")
      g[is.na(g)] <- "NA" }
    r <- rle(g); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
    gcol <- .group_palette(unique(g), group_colors)
    if (length(ends) > 1) for (b in (xpos[ends[-length(ends)]] + xpos[starts[-1]]) / 2)
      p <- p + ggplot2::geom_vline(xintercept = b, linetype = "dashed", colour = "grey60", linewidth = 0.4)
    hdr <- data.frame(x = (xpos[starts] + xpos[ends]) / 2, lab = r$values, col = gcol[r$values])
    p <- p + ggplot2::annotate("text", x = hdr$x, y = 1.035, label = hdr$lab, colour = hdr$col,
                               fontface = "bold", size = 3.4, vjust = 0)
    y_top <- 1.09
  }
  y_bot <- 0
  if (!is.null(sub_lab)) {
    p <- p + ggplot2::annotate("text", x = sub_lab$x, y = -0.012, label = sub_lab$lab,
                               colour = sub_cols[sub_lab$lab], fontface = "bold", size = 2.8, vjust = 1)
    y_bot <- -0.04
  }

  p <- p + geom_point(.with_text(aes(size = pct, colour = colour_key), interactive), alpha = bubble_alpha, stroke = 0)
  if (!is.na(point_colour) && !identical(point_colour, "transparent"))
    p <- p + geom_point(aes(size = pct), shape = 21, fill = NA, colour = point_colour, stroke = point_stroke)
  p <- p +
    scale_color_manual(values = fill_vals, guide = "none") +
    scale_size_area(max_size = max_size, name = "Share of the\nsample's reads (%)", breaks = brks,
                    labels = format(brks, drop0trailing = TRUE, scientific = FALSE),
                    limits = c(0, max(df$pct))) +
    guides(size = guide_legend(override.aes = list(colour = "black", alpha = 1))) +
    ggplot2::scale_x_continuous(breaks = axis_breaks,
                       labels = .wrap_labels(16)(as.character(axis_labels)),
                       expand = ggplot2::expansion(add = 0.6)) +
    scale_y_continuous(limits = c(y_bot, y_top), expand = c(0, 0)) +
    labs(x = NULL, y = sprintf("Clone (%s position, fixed across samples)",
                                switch(y_order, random = "random", abundance = "abundance-ranked",
                                       first_seen = "first-seen")),
         title = title %||% "Clones in each sample",
         subtitle = if (is.null(subtitle)) sprintf("%s clones; bubble area = share of the sample's reads", format(n, big.mark = ",")) else subtitle) +
    theme_klonetix(axis_y = FALSE, x_angle = if (is.null(x_by)) 45 else 0) +
    theme(axis.text.y = element_blank(), legend.position = "right")
  # 0.7.12: room for the first label at 45 degrees, which ran off the left edge
  if (is.null(x_by) && length(axis_labels))
    p <- p + theme(plot.margin = .angled_label_margin(.wrap_labels(16)(as.character(axis_labels[which.min(axis_breaks)]))))

  .save_gg(p, save_pdf, if (is.null(pdf_name)) "barcode_bubbles.pdf" else pdf_name, pdf_width, pdf_height)
  if (interactive) {
    if (!requireNamespace("plotly", quietly = TRUE)) stop("Install 'plotly' for interactive = TRUE.")
    return(plotly::ggplotly(p, tooltip = "text"))
  }
  p
}

.title_case <- function(s) paste0(toupper(substr(s, 1, 1)), substr(s, 2, nchar(s)))

.bubbles_ranked <- function(se, samples, keep, prop, lab, cols, order_by, direction, size_by,
                            show_labels, bubble_range, bubble_alpha, highlight, min_freq,
                            group_by, interactive, save_pdf, pdf_name, pdf_width, pdf_height, title) {
  order_by <- match.arg(order_by, c("size", "alphabet", "first_seen"))
  direction <- match.arg(direction, c("desc", "asc"))
  size_by <- match.arg(size_by, c("proportion", "cpm", "logcpm", "counts"))
  val <- switch(size_by, proportion = prop,
                counts = SummarizedExperiment::assay(se, "counts")[, samples, drop = FALSE],
                cpm = .get_assay(se, "cpm")[, samples, drop = FALSE],
                logcpm = .get_assay(se, "logcpm")[, samples, drop = FALSE])
  score <- rowMeans(prop)
  df <- data.frame(id = rep(keep, times = length(samples)), Sample = rep(samples, each = length(keep)),
                   value = as.vector(val[keep, , drop = FALSE]), prop = as.vector(prop[keep, , drop = FALSE]),
                   stringsAsFactors = FALSE)
  df$Barcode <- lab[df$id]
  df <- df[df$prop > min_freq & df$value > 0, , drop = FALSE]
  if (!nrow(df))
    .stop_empty(sprintf("no clone is above min_freq = %g with a non-zero %s value", min_freq, size_by),
                "Lower `min_freq`, or check that the samples have reads")
  ord <- switch(order_by,
                size = keep[order(score[keep], decreasing = direction == "desc")],
                # "alphabet" means BC1, BC2, ... when a barcode legend exists;
                # without one the labels are sequences, so sort them as text
                alphabet = {
                  i <- suppressWarnings(as.integer(sub("^BC", "", lab[keep])))
                  if (anyNA(i)) keep[order(lab[keep], decreasing = direction == "desc")]
                  else keep[order(i, decreasing = direction == "desc")]
                },
                first_seen = {
                  first <- apply(prop[keep, , drop = FALSE] > 0, 1, function(z) which(z)[1])
                  keep[order(first, -score[keep])]
                })
  df$Barcode <- factor(df$Barcode, levels = rev(unname(lab[ord])))
  df$Sample <- factor(df$Sample, levels = samples)
  df$colour_key <- as.character(df$Barcode); vals <- cols
  if (!is.null(highlight)) {
    hl <- lab[rownames(se) %in% highlight | lab %in% highlight]
    df$colour_key <- ifelse(df$colour_key %in% hl, df$colour_key, "other")
    vals <- c(cols[hl], other = "grey85")
  }
  if (!is.null(group_by)) df$facet <- as.data.frame(SummarizedExperiment::colData(se), optional = TRUE)[as.character(df$Sample), group_by]
  size_lab <- switch(size_by, proportion = "Frequency (%)", cpm = "CPM", logcpm = "log1p CPM", counts = "Reads")
  if (size_by == "proportion") df$value <- 100 * df$value
  df$text <- sprintf("%s<br>%s<br>%.3f%%", df$Barcode, df$Sample, 100 * df$prop)
  n_row <- length(unique(as.character(df$Barcode)))
  p <- ggplot(df, .with_text(aes(x = Sample, y = Barcode, size = value, colour = colour_key), interactive)) +
    geom_point(alpha = bubble_alpha, stroke = 0) +
    scale_size_area(max_size = bubble_range[2], name = size_lab) +
    scale_color_manual(values = vals, guide = "none") +
    guides(size = guide_legend(override.aes = list(colour = "black", alpha = 1))) +
    ggplot2::scale_x_discrete(labels = .wrap_labels(16)) +
    labs(x = NULL, y = NULL, title = title) +
    theme_klonetix(axis_y = FALSE) + theme(axis.line.y = element_blank())
  # one unreadable label per row is worse than none: above 60 clones say so
  if (!show_labels || n_row > 60) {
    p <- p + theme(axis.text.y = element_blank())
    if (show_labels && n_row > 60)
      p <- .add_caption(p, sprintf("%s clones; row labels hidden above 60 (use top_n to label fewer)",
                                   format(n_row, big.mark = ",")))
  } else p <- p + theme(axis.text.y = element_text(size = if (n_row > 40) 5 else 8, face = "bold"))
  if (!is.null(group_by)) p <- p + facet_grid(~ facet, scales = "free_x", space = "free_x")
  .save_gg(p, save_pdf, if (is.null(pdf_name)) "barcode_bubbles_ranked.pdf" else pdf_name, pdf_width, pdf_height)
  if (interactive) return(plotly::ggplotly(p, tooltip = "text"))
  p
}

# ---- UMAP ---------------------------------------------------------------------------------

#' Prepare a matrix for sample UMAP (samples as rows)
#' @param count_matrix SummarizedExperiment or matrix.
#' @param assay Assay to use.
#' @return Transposed numeric matrix.
#' @noRd
preprocess_for_umap <- function(count_matrix, assay = "logcpm") t(.get_assay(count_matrix, assay))

#' PCA of samples
#'
#' A principal component analysis (PCA) of the samples: each sample is a point, placed by the
#' shares of all its clones, so samples with similar clones sit close together. The axes are
#' the two directions along which the samples differ most, and each says how much of the
#' differences between samples it shows (in %). Unlike UMAP, PCA has no random element, and
#' the distances on the plot mean the same everywhere, so it suits a small number of samples.
#'
#' @param x SummarizedExperiment.
#' @param assay Assay (default `"logcpm"`).
#' @param color_by A column of the sample information for colour (default `"sample"`).
#' @param label Write sample names next to the points.
#' @param save_pdf,pdf_width,pdf_height PDF options.
#' @return A ggplot; its data (`p$data`) holds the coordinates.
#' @export
plot_sample_pca <- function(x, assay = "logcpm", color_by = "sample", label = TRUE,
                            save_pdf = FALSE, pdf_width = 8, pdf_height = 6) {
  m <- preprocess_for_umap(x, assay)
  if (nrow(m) < 3) stop("A PCA needs at least 3 samples.", call. = FALSE)
  m <- m[, apply(m, 2, stats::var) > 0, drop = FALSE]
  if (ncol(m) < 2) .stop_empty("fewer than 2 clones differ between the samples")
  pc <- stats::prcomp(m, center = TRUE, scale. = FALSE)
  ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  df <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2], Sample = rownames(m))
  grp <- if (methods::is(x, "SummarizedExperiment") && color_by %in% names(SummarizedExperiment::colData(x)))
    as.character(SummarizedExperiment::colData(x)[[color_by]])[match(df$Sample, colnames(x))]
  else sub("[_.-]?(PCR|pcr)[0-9]+$", "", df$Sample)
  grp[is.na(grp) | !nzchar(grp)] <- "none"
  df$group <- grp
  lv <- unique(grp)
  cap <- .legend_cap(lv, 24)
  p <- ggplot(df, aes(PC1, PC2, colour = group)) +
    geom_point(size = 3.5, alpha = 0.9) +
    scale_color_manual(values = stats::setNames(.qual_colors(length(lv)), lv), breaks = cap$breaks) +
    labs(title = "PCA of samples", subtitle = "Samples with similar clones sit close together",
         x = sprintf("PC1 (%.0f%% of the differences)", ve[1]), y = sprintf("PC2 (%.0f%% of the differences)", ve[2]),
         colour = .title_case(color_by)) + theme_klonetix(x_angle = 0)
  if (cap$capped) p <- .add_caption(p, cap$note)
  if (label && nrow(df) <= 60)
    p <- p + ggplot2::geom_text(aes(label = Sample), size = 2.5, vjust = -1.1, show.legend = FALSE,
                                check_overlap = TRUE, colour = "black") +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.2)) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.1))
  .save_gg(p, save_pdf, "pca_samples.pdf", pdf_width, pdf_height)
  p
}

#' UMAP of samples
#'
#' @param x SummarizedExperiment.
#' @param type `"PCR_replicates"` (colour replicates of a sample alike) or `"PCR_combined"`.
#' @param assay Assay (default `"logcpm"`).
#' @param color_by colData column for colour (default `"sample"`).
#' @param label Write sample names next to the points.
#' @param seed Random seed.
#' @param save_pdf,pdf_width,pdf_height PDF options.
#' @return A ggplot; its data (`p$data`, or `attr(p, "data")`) holds the UMAP coordinates.
#' @export
run_sample_umap <- function(x, type = c("PCR_replicates", "PCR_combined"), assay = "logcpm",
                            color_by = "sample", label = TRUE, seed = 123,
                            save_pdf = FALSE, pdf_width = 8, pdf_height = 6) {
  type <- match.arg(type)
  m <- preprocess_for_umap(x, assay)
  if (nrow(m) < 3) stop("UMAP needs at least 3 samples.")
  .keep_user_seed()
  set.seed(seed)
  u <- uwot::umap(m, n_neighbors = min(15, nrow(m) - 1), metric = "cosine", n_components = 2)
  df <- data.frame(UMAP1 = u[, 1], UMAP2 = u[, 2], Sample = rownames(m))
  grp <- if (methods::is(x, "SummarizedExperiment") && color_by %in% names(SummarizedExperiment::colData(x)))
    as.character(SummarizedExperiment::colData(x)[[color_by]]) else sub("[_.-]?(PCR|pcr)[0-9]+$", "", df$Sample)
  grp[is.na(grp)] <- "NA"
  df$group <- grp
  lv <- unique(grp)
  pal <- .qual_colors(length(lv))
  cap <- .legend_cap(lv, 24)
  p <- ggplot(df, aes(UMAP1, UMAP2, colour = group)) +
    geom_point(size = 3.5, alpha = 0.9) +
    scale_color_manual(values = stats::setNames(pal, lv), breaks = cap$breaks) +
    labs(title = "UMAP of samples", subtitle = "Samples with similar clones sit close together",
         x = "UMAP 1", y = "UMAP 2", colour = .title_case(color_by)) + theme_klonetix(x_angle = 0)
  if (cap$capped) p <- .add_caption(p, cap$note)
  # sample names on top of each other are unreadable; say so instead of drawing them
  if (label && nrow(df) > 60) {
    message(nrow(df), " samples: sample labels omitted (they would overlap). Pass label = FALSE to silence this.")
    label <- FALSE
  }
  if (label) p <- p + ggplot2::geom_text(aes(label = Sample), size = 2.5, vjust = -1.1, show.legend = FALSE, colour = "black")
  .save_gg(p, save_pdf, paste0("umap_", type, ".pdf"), pdf_width, pdf_height)
  p
}

#' PCA of clones
#'
#' The clone equivalent of [plot_sample_pca()], and the PCA counterpart of
#' [run_barcode_umap()]: each of the `top_n` largest clones is a point, placed by its share
#' of every sample, so clones that grow in the same samples sit close together. The axes are
#' the two directions along which the clones differ most, each with the share of the
#' differences it shows. A point's size is the clone's share of all reads.
#'
#' @inheritParams run_barcode_umap
#' @return A ggplot; its data (`p$data`) holds the coordinates.
#' @export
plot_barcode_pca <- function(x, assay = "logcpm", top_n = 500, color_by = NULL, label = 10,
                             title = "PCA of clones", save_pdf = FALSE, pdf_width = 8, pdf_height = 6) {
  se <- .ensure_se(x)
  if (!"color" %in% names(SummarizedExperiment::rowData(se))) se <- generate_barcode_legend(se)
  d <- .clone_map_data(se, assay, top_n, color_by)
  m <- d$m
  if (ncol(m) < 2) stop("A PCA of clones needs at least 2 samples.", call. = FALSE)
  pc <- stats::prcomp(m, center = TRUE, scale. = FALSE)
  ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  df <- d$df; df$PC1 <- pc$x[, 1]; df$PC2 <- pc$x[, 2]
  p <- .clone_map_plot(df, "PC1", "PC2", se, color_by, label, title,
                       sprintf("PC1 (%.0f%% of the differences)", ve[1]),
                       sprintf("PC2 (%.0f%% of the differences)", ve[2]))
  .save_gg(p, save_pdf, "pca_barcodes_across_samples.pdf", pdf_width, pdf_height)
  p
}

# the clones drawn on a clone map (PCA or UMAP): the top_n largest, with their share of all
# reads, the sample where each is largest, and the group to colour by
.clone_map_data <- function(se, assay, top_n, color_by) {
  cnt <- as.matrix(SummarizedExperiment::assay(se, "counts"))
  tot <- rowSums(cnt)
  if (sum(tot) == 0)
    .stop_empty("every barcode has 0 reads, so there is nothing to embed",
                "Check the extraction / assignment step before plotting")
  keep <- order(-tot)[seq_len(min(nrow(se), top_n))]
  keep <- keep[tot[keep] > 0]
  m <- .get_assay(se, assay)[keep, , drop = FALSE]
  if (nrow(m) < 3) stop("A map of clones needs at least 3 barcodes (this object has ", nrow(m), ").", call. = FALSE)
  share <- sweep(cnt[keep, , drop = FALSE], 2, pmax(colSums(cnt), 1), "/")
  top_sample <- colnames(se)[max.col(share, ties.method = "first")]
  df <- data.frame(Barcode = .bc_labels(se)[keep], freq = 100 * tot[keep] / sum(tot), largest_in = top_sample)
  cd <- SummarizedExperiment::colData(se)
  if (!is.null(color_by)) {
    if (!color_by %in% c("sample", names(cd)))
      stop(sprintf("color_by = '%s' is not a column of the sample information. Columns: %s.",
                   color_by, paste(names(cd), collapse = ", ")), call. = FALSE)
    g <- if (color_by %in% names(cd)) as.character(cd[[color_by]])[match(top_sample, colnames(se))] else top_sample
    g[is.na(g) | g == ""] <- "none"
    df$group <- g
  }
  list(m = m, df = df)
}

.clone_map_plot <- function(df, xv, yv, se, color_by, label, title, xlab, ylab) {
  df <- df[order(-df$freq), ]
  df$name <- ifelse(seq_len(nrow(df)) <= label, df$Barcode, "")
  df$X <- df[[xv]]; df$Y <- df[[yv]]
  p <- if (is.null(color_by)) {
    ggplot(df, aes(X, Y, colour = Barcode, size = freq)) +
      scale_color_manual(values = .bc_colors(se), guide = "none")
  } else {
    lv <- sort(unique(df$group))
    ggplot(df, aes(X, Y, colour = group, size = freq)) +
      scale_color_manual(values = stats::setNames(.qual_colors(length(lv)), lv),
                         name = paste0("Largest in\n(", color_by, ")")) +
      guides(colour = guide_legend(override.aes = list(size = 4, alpha = 1)))
  }
  p + geom_point(data = df[rev(seq_len(nrow(df))), ], alpha = 0.75, stroke = 0) +
    ggplot2::geom_text(aes(label = name), colour = "black", size = 3, fontface = "bold",
                       vjust = -1, check_overlap = TRUE, show.legend = FALSE) +
    ggplot2::scale_size(range = c(1, 9), name = "Share of all\nreads (%)") +
    guides(size = guide_legend(override.aes = list(colour = "black"))) +
    labs(title = title,
         subtitle = sprintf("The %d largest clones. Clones that grow in the same samples sit close together", nrow(df)),
         x = xlab, y = ylab) + theme_klonetix(x_angle = 0)
}

#' UMAP of barcodes
#'
#' Each barcode (clone) is a point, placed by its share of every sample, so clones that
#' grow in the same samples sit close together. Only the `top_n` largest clones are drawn:
#' the many small ones carry almost no information and hide the rest. A point's size is
#' the clone's share of all reads, and the largest clones are named.
#'
#' @param x SummarizedExperiment (with a barcode legend for colours).
#' @param assay Assay (default `"logcpm"`).
#' @param top_n The number of largest clones drawn (default 500); `Inf` draws all.
#' @param color_by A column of the sample information, such as `"tissue"`: each clone is
#'   coloured by its value in the sample where the clone is largest. `NULL` (default) gives
#'   each clone its own colour from [generate_barcode_legend()].
#' @param label The number of largest clones named on the plot (default 10).
#' @param barcode_legend Ignored when colours are stored in the object (old API).
#' @param title Title.
#' @param seed Random seed.
#' @param save_pdf,pdf_width,pdf_height PDF options.
#' @return A ggplot; its data (`p$data`, or `attr(p, "data")`) holds the coordinates.
#' @export
run_barcode_umap <- function(x, assay = "logcpm", top_n = 500, color_by = NULL, label = 10,
                             barcode_legend = NULL, title = "UMAP of clones",
                             seed = 123, save_pdf = FALSE, pdf_width = 8, pdf_height = 6) {
  se <- .ensure_se(x)
  if (!"color" %in% names(SummarizedExperiment::rowData(se))) se <- generate_barcode_legend(se)
  d <- .clone_map_data(se, assay, top_n, color_by)
  .keep_user_seed()
  set.seed(seed)
  u <- uwot::umap(d$m, n_neighbors = min(15, nrow(d$m) - 1), metric = "cosine", n_components = 2)
  df <- d$df; df$UMAP1 <- u[, 1]; df$UMAP2 <- u[, 2]
  p <- .clone_map_plot(df, "UMAP1", "UMAP2", se, color_by, label, title, "UMAP 1", "UMAP 2")
  .save_gg(p, save_pdf, "umap_barcodes_across_samples.pdf", pdf_width, pdf_height)
  p
}

# ---- UpSet ------------------------------------------------------------------------------------

#' Prepare presence/absence data for UpSet plots
#' @param count_matrix SummarizedExperiment or matrix (raw counts are used for an SE).
#' @param min_reads Minimum reads to call a barcode present.
#' @param return `"binary"` or `"counts"`.
#' @return data.frame with a `Barcode` column.
#' @noRd
prepare_upset_data <- function(count_matrix, min_reads = 1, return = c("binary", "counts")) {
  return <- match.arg(return)
  # 0.7.17: dense first, so a sparse count matrix works
  m <- if (methods::is(count_matrix, "SummarizedExperiment")) as.matrix(SummarizedExperiment::assay(.dense_counts(count_matrix), "counts")) else .get_assay(count_matrix)
  if (is.null(rownames(m)))
    stop("`count_matrix` has no row names, so barcodes cannot be identified. ",
         "Set rownames() to the barcode sequences or ids.", call. = FALSE)
  if ("Barcode" %in% colnames(m))
    stop("A sample is called 'Barcode', which clashes with the barcode column. Rename that sample.",
         call. = FALSE)
  out <- if (return == "binary") as.data.frame(m >= min_reads) else as.data.frame(ifelse(m >= min_reads, m, 0))
  data.frame(Barcode = rownames(m), out, check.names = FALSE)
}

#' UpSet plot of barcode overlap across samples
#' @param x SummarizedExperiment or matrix.
#' @param min_reads Reads needed to call a barcode present (raw counts).
#' @param min_intersection_size Hide smaller intersections.
#' @param title Title.
#' @param save_pdf,pdf_width,pdf_height PDF options (`upsetPlot_barcodes.pdf`).
#' @return The ComplexUpset plot.
#' @export
upsetplot_barcode_overlap <- function(x, min_reads = 1, min_intersection_size = 5,
                                      title = "Clones shared between samples",
                                      save_pdf = FALSE, pdf_width = 12, pdf_height = 10) {
  d <- prepare_upset_data(x, min_reads = min_reads)
  sets <- setdiff(names(d), "Barcode")
  if (length(sets) < 2)
    stop("An UpSet plot needs at least 2 samples to intersect (this object has ", length(sets), ").",
         call. = FALSE)
  d <- d[rowSums(d[, sets, drop = FALSE]) > 0, , drop = FALSE]
  if (!nrow(d))
    .stop_empty(sprintf("no barcode reaches min_reads = %g in any sample", min_reads),
                "Lower `min_reads`")
  # 0.7.16: ComplexUpset needs memory far beyond the clone count (100,000 clones: 74.5 GB)
  if (nrow(d) > 5000) {
    cnt <- prepare_upset_data(x, min_reads = min_reads, return = "counts")
    tot <- rowSums(cnt[match(d$Barcode, cnt$Barcode), sets, drop = FALSE])
    keep <- order(-tot)[seq_len(5000)]
    message("The UpSet plot uses the 5,000 largest of ", format(nrow(d), big.mark = ","),
            " clones (all of them need too much memory). Raise min_reads to leave out small clones instead.")
    d <- d[keep, , drop = FALSE]
    title <- paste0(title, "\n(the 5,000 largest clones)")
  }
  clean <- theme(panel.grid = element_blank(), axis.text = element_text(colour = "black", face = "bold"),
                 axis.title = element_text(face = "bold"))
  p <- ComplexUpset::upset(
    d, intersect = sets, name = "Samples the clones are found in", min_size = min_intersection_size,
    # 0.7.17: memory grows with the number of sample combinations, so at most 60 are drawn
    n_intersections = 60,
    keep_empty_groups = TRUE, warn_when_dropping_groups = FALSE, wrap = TRUE,
    # 0.7.10: ComplexUpset's default stripe layer is geom_segment(size = 7), deprecated in ggplot2
    # 3.4 (a warning on every plot); the same layer with linewidth
    stripes = ComplexUpset::upset_stripes(geom = ggplot2::geom_segment(linewidth = 7), colors = c("white", "white")),
    base_annotations = list("Clones" = ComplexUpset::intersection_size(
      fill = "#0072B2", text = list(size = 3))),
    set_sizes = ComplexUpset::upset_set_size(geom = geom_bar(fill = "grey45", width = 0.7)) +
      ggplot2::ylab("Clones in the sample"),
    matrix = ComplexUpset::intersection_matrix(geom = geom_point(size = 2.4)),
    themes = .upset_themes(clean)) +
    ggplot2::ggtitle(title)
  .save_gg(p, save_pdf, "upsetPlot_barcodes.pdf", pdf_width, pdf_height)
  p
}

# 0.7.9: ComplexUpset's default themes (ComplexUpset::upset_themes) are theme objects saved when
# ComplexUpset was built. A binary built with ggplot2 < 4 (the CRAN Mac binary) holds old S3
# themes, and ggplot2 4 stops on them ("Can't merge the `axis.text` theme element ... must be an
# <S7_object>"). The same themes are made here, when the plot is drawn, with the ggplot2 in use;
# the result is what upset_modify_themes() gave.
.upset_themes <- function(clean) {
  m <- ggplot2::theme_minimal()
  b <- ggplot2::element_blank()
  list(
    intersections_matrix = list(m, theme(axis.title.y = b, axis.text.x = b, axis.ticks.x = b), clean),
    Clones = list(m, theme(axis.title.x = b, axis.text.x = b, axis.ticks.x = b), clean),
    overall_sizes = list(m, theme(axis.title.y = b, axis.text.y = b, axis.ticks.y = b),
                         clean + theme(axis.text.x = element_text(angle = 90))),
    "Intersection size" = list(m, theme(axis.title.x = b, axis.text.x = b)),
    default = list(m, theme(axis.title.x = b, axis.text.x = b)))
}

# ---- assignment QC ----------------------------------------------------------------------------

# Field report 2026-12-08 item 9: plot functions used to call print(p) unconditionally,
# which in a script (Rscript, a cluster job) opens a device and leaves a stray Rplots.pdf
# in the working directory on every call. A plot is drawn here only where someone can see
# it: an interactive session or a knitted document. Everywhere else the object is returned
# and the caller decides.
# Plain words for an assay name, for titles and axis labels.
.assay_words <- function(assay) {
  w <- c(logcpm = "log CPM", cpm = "CPM", counts = "reads")[assay]
  if (is.na(w)) assay else unname(w)
}

.plot_now <- function() interactive() || isTRUE(getOption("knitr.in.progress"))
.show_plot <- function(p) {
  if (.plot_now()) print(p)
  invisible(p)
}
