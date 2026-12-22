pdf(NULL)

on.exit(try(dev.off(), silent = TRUE), add = TRUE)

p_se <- function(m, cd = NULL, legend = TRUE) {
  if (is.null(cd)) cd <- data.frame(sample_name = colnames(m))
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = m),
    colData = S4Vectors::DataFrame(cd, row.names = colnames(m)))
  if (any(c("mouse", "tissue", "day", "group") %in% names(cd)))
    se <- suppressMessages(set_design(
      se,
      subject = if ("mouse" %in% names(cd)) "mouse" else NULL,
      tissue  = if ("tissue" %in% names(cd)) "tissue" else NULL,
      time    = if ("day" %in% names(cd)) "day" else NULL,
      group   = if ("group" %in% names(cd)) "group" else NULL))
  if (legend) se <- generate_barcode_legend(se)
  se
}

p_basic <- function() {
  cd <- expand.grid(day = c(7, 14), tissue = c("blood", "tumour"), mouse = c("M1", "M2"),
                    stringsAsFactors = FALSE)
  cd$sample_name <- sprintf("%s_%s_D%d", cd$mouse, cd$tissue, cd$day)
  cd$group <- ifelse(cd$mouse == "M1", "ctrl", "treat")
  set.seed(1)
  m <- matrix(rpois(8 * nrow(cd), 60), nrow = 8,
              dimnames = list(paste0("CL", 1:8), cd$sample_name))
  m[6:8, 1] <- 0
  p_se(m, cd)
}

p_zeroed <- function(se, j = 3) {         # one sample with no reads at all
  a <- SummarizedExperiment::assay(se, "counts"); a[, j] <- 0
  SummarizedExperiment::assay(se, "counts") <- a; se
}

p_all_zero <- function(se) {
  a <- SummarizedExperiment::assay(se, "counts"); a[] <- 0
  SummarizedExperiment::assay(se, "counts") <- a; se
}

p_one_sample <- function() {
  m <- matrix(c(100, 50, 10, 0), ncol = 1, dimnames = list(paste0("CL", 1:4), "S1"))
  p_se(m, data.frame(sample_name = "S1", mouse = "M1", tissue = "blood", day = 7, group = "a"))
}

p_one_clone <- function() {
  m <- matrix(c(100, 80, 60), nrow = 1, dimnames = list("CL1", c("S1", "S2", "S3")))
  p_se(m, data.frame(sample_name = c("S1", "S2", "S3"), mouse = "M1", tissue = "blood",
                     day = c(7, 14, 21), group = "a"))
}

p_ties <- function() {                     # every clone identical everywhere
  m <- matrix(50L, nrow = 6, ncol = 4, dimnames = list(paste0("CL", 1:6), paste0("S", 1:4)))
  p_se(m, data.frame(sample_name = paste0("S", 1:4), mouse = rep(c("M1", "M2"), each = 2),
                     tissue = "blood", day = rep(c(7, 14), 2), group = "a"))
}

p_many <- function(n = 520) {              # legend / axis-label stress
  cd <- data.frame(sample_name = paste0("S", 1:4), mouse = rep(c("M1", "M2"), each = 2),
                   tissue = "blood", day = rep(c(7, 14), 2), group = rep(c("a", "b"), each = 2))
  set.seed(2)
  m <- matrix(rpois(n * 4, 20), nrow = n, dimnames = list(paste0("CL", seq_len(n)), cd$sample_name))
  p_se(m, cd)
}

p_long_names <- function(legend = FALSE) {
  pre <- c("AACTCTTTCATA", "AACTCTTTCATA", "AACTCTTTCATA", "CCGTGCTTGTTT", "GTCTCGCAGTGG", "GTCTCGCAGTGG")
  set.seed(3)
  rn <- paste0(pre, vapply(seq_along(pre), function(i) paste(sample(c("A", "C", "G", "T"), 48, TRUE),
                                                             collapse = ""), ""))
  cd <- data.frame(sample_name = paste0("S", 1:4), mouse = rep(c("M1", "M2"), each = 2),
                   tissue = rep(c("blood", "tumour"), 2), day = 7, group = "a")
  m <- matrix(rpois(length(rn) * 4, 40), nrow = length(rn), dimnames = list(rn, cd$sample_name))
  p_se(m, cd, legend = legend)
}

p_na_design <- function() {
  se <- p_basic(); cd <- SummarizedExperiment::colData(se)
  cd$mouse[2] <- NA; cd$day[5] <- NA; cd$group[7] <- NA
  SummarizedExperiment::colData(se) <- cd; se
}

p_lone_tissue <- function() {
  cd <- rbind(
    data.frame(sample_name = c("M1_blood", "M1_tumour"), mouse = "M1",
               tissue = c("blood", "tumour"), day = 7, group = "a"),
    data.frame(sample_name = c("M2_blood", "M2_liver"), mouse = "M2",
               tissue = c("blood", "liver"), day = 7, group = "a"))
  set.seed(4)
  m <- matrix(rpois(6 * 4, 50), nrow = 6, dimnames = list(paste0("CL", 1:6), cd$sample_name))
  p_se(m, cd)
}

p_one_group_one_subject <- function() {
  cd <- data.frame(sample_name = c("A1", "A2", "B1"), mouse = c("MA", "MA", "MB"),
                   tissue = "blood", day = c(7, 14, 7), group = c("g1", "g2", "g2"))
  set.seed(5)
  m <- matrix(rpois(5 * 3, 400), nrow = 5, dimnames = list(paste0("CL", 1:5), cd$sample_name))
  p_se(m, cd)
}

p_two_tissue_many_mice <- function(n_bc = 10, legend = TRUE) {
  cd <- expand.grid(tissue = c("blood", "tumour"), mouse = paste0("M", 1:8), stringsAsFactors = FALSE)
  cd$sample_name <- paste0(cd$mouse, "_", cd$tissue); cd$day <- 7; cd$group <- "a"
  set.seed(11)
  m <- matrix(rpois(n_bc * nrow(cd), 40), nrow = n_bc,
              dimnames = list(paste0("CL", seq_len(n_bc)), cd$sample_name))
  p_se(m, cd, legend = legend)
}

geoms_of <- function(p) vapply(p$layers, function(l) class(l$geom)[1], character(1))

n_keys <- function(p, aes) {
  g <- tryCatch(ggplot2::get_guide_data(ggplot2::ggplot_build(p), aes), error = function(e) NULL)
  if (is.null(g)) 0L else nrow(g)
}

axis_labels <- function(p, which = "x") {
  pp <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]
  lv <- tryCatch(pp[[which]]$get_labels(), error = function(e) NULL)
  as.character(lv[!is.na(lv)])
}

y_transform <- function(p) {
  s <- ggplot2::ggplot_build(p)$plot$scales$get_scales("y")
  tt <- s$trans; if (is.null(tt)) tt <- s$transform
  if (is.null(tt) || is.function(tt)) "identity" else if (is.character(tt)) tt else tt$name
}

test_that("theme_klonetix is a theme and respects its arguments", {
  expect_s3_class(theme_klonetix(), "theme")
  expect_equal(theme_klonetix(x_angle = 90)$axis.text.x$angle, 90)
  expect_s3_class(theme_klonetix(axis_y = FALSE)$axis.line.y, "element_blank")
})

test_that("the qualitative palette is colour-blind safe", {
  skip_if_not_installed("colorspace")
  cols <- Klonetix:::.KX_QUAL
  dE <- function(x) {
    lab <- methods::as(colorspace::hex2RGB(x), "LAB")@coords
    d <- as.matrix(stats::dist(lab)); diag(d) <- Inf; min(d)
  }
  expect_gt(dE(cols), 12)
  expect_gt(dE(colorspace::deutan(cols)), 12)
  expect_gt(dE(colorspace::protan(cols)), 12)
})

test_that("plot_reads_per_sample: structure, log scale and 0-read samples", {
  se <- p_basic()
  p <- plot_reads_per_sample(se)
  expect_s3_class(p, "ggplot")
  expect_equal(unname(geoms_of(p)), "GeomCol")
  expect_equal(nrow(ggplot2::layer_data(p, 1)), ncol(se))
  expect_equal(y_transform(p), "log-10")
  expect_match(p$labels$y, "log10")
  expect_equal(y_transform(plot_reads_per_sample(se, log = FALSE)), "identity")

  # a 0-read sample must stay visible and be labelled, not silently vanish
  z <- p_zeroed(se)
  expect_message(pz <- plot_reads_per_sample(z), "0 reads")
  expect_true("GeomText" %in% geoms_of(pz))
  expect_equal(nrow(ggplot2::layer_data(pz, 1)), ncol(z))
  expect_true(all(is.finite(ggplot2::layer_data(pz, 1)$y)))
  expect_match(pz$labels$caption, "no reads")

  expect_error(plot_reads_per_sample(p_all_zero(se)), "every sample has 0 reads")
  expect_s3_class(plot_reads_per_sample(p_one_sample()), "ggplot")       # single sample
  expect_s3_class(plot_reads_per_sample(p_ties()), "ggplot")             # ties
  # long sample names are wrapped, never truncated
  colnames(se) <- paste0(colnames(se), "_", strrep("Z", 40))
  expect_true(any(grepl("\n", axis_labels(plot_reads_per_sample(se), "x"))))
})

test_that("plot_sample_correlation: a ggplot, with the matrix still reachable (INS-013 B2)", {
  se <- suppressMessages(normalize_counts(p_basic()))
  p <- plot_sample_correlation(se)
  expect_s3_class(p, "ggplot")
  expect_equal(unname(geoms_of(p)), "GeomTile")
  # every pair is drawn once by default, and the diagonal is r = 1
  d <- ggplot2::layer_data(p, 1)
  expect_equal(nrow(d), ncol(se)^2)
  # "upper" leaves the lower triangle blank rather than drawing it
  expect_equal(nrow(ggplot2::layer_data(plot_sample_correlation(se, type = "upper"), 1)),
               ncol(se) * (ncol(se) + 1) / 2)
  # the numbers are still available, two ways, and they agree
  cm <- plot_sample_correlation(se, return_matrix = TRUE)
  expect_true(is.matrix(cm))
  expect_equal(dim(cm), c(ncol(se), ncol(se)))
  expect_equal(unname(diag(cm)), rep(1, ncol(se)))
  expect_equal(cm, sample_correlation(se))
  # a 0-read sample has an undefined correlation: say so instead of showing 0
  z <- suppressMessages(normalize_counts(p_zeroed(p_basic())))
  expect_message(cm2 <- sample_correlation(z), "no variation")
  expect_equal(ncol(cm2), ncol(se) - 1)
  expect_message(p2 <- plot_sample_correlation(z), "no variation")
  expect_s3_class(p2, "ggplot")
  expect_error(plot_sample_correlation(p_one_sample()), "at least 2 samples")
  expect_error(plot_sample_correlation(p_one_clone()), "at least 3 barcodes")
})

test_that("plot_barcode_scatter: structure, zeros, ties and empty input", {
  se <- p_basic()
  p <- suppressMessages(plot_barcode_scatter(se, "M1_blood_D7", "M2_blood_D7"))
  expect_s3_class(p, "ggplot")
  expect_equal(unname(geoms_of(p)), c("GeomAbline", "GeomPoint"))
  # barcodes absent from both samples are not drawn, and the count is reported
  m <- Klonetix:::.get_assay(se, "logcpm")
  expect_equal(nrow(ggplot2::layer_data(p, 2)),
               sum(m[, "M1_blood_D7"] > 0 | m[, "M2_blood_D7"] > 0))
  expect_match(p$labels$subtitle, "clones shown")
  expect_match(p$labels$subtitle, "Pearson r = 0")

  # no variation -> r is reported as undefined, with no warning
  p2 <- suppressMessages(plot_barcode_scatter(p_one_clone(), "S1", "S2"))
  expect_match(p2$labels$subtitle, "not defined")
  expect_s3_class(p2, "ggplot")

  expect_error(plot_barcode_scatter(se, "M1_blood_D7", "nope"), "Both samples must be columns")
  z <- suppressMessages(normalize_counts(p_all_zero(se)))
  expect_error(suppressMessages(plot_barcode_scatter(z, colnames(z)[1], colnames(z)[2])),
               "no barcode has any signal")
  expect_s3_class(suppressMessages(plot_barcode_scatter(p_many(), "S1", "S2")), "ggplot")
})

test_that("plot_barcode_heatmap: a ggplot (0.7.2), and degenerate inputs fail clearly", {
  se <- p_basic()
  h <- suppressMessages(plot_barcode_heatmap(se))
  expect_s3_class(h, "ggplot")
  expect_equal(length(unique(h$data$Clone)), nrow(se))      # one row per barcode
  expect_equal(length(unique(h$data$Sample)), ncol(se))
  expect_s3_class(suppressMessages(plot_barcode_heatmap(se, scale = "none")), "ggplot")
  expect_s3_class(suppressMessages(plot_barcode_heatmap(se, annotation_col = "tissue")), "ggplot")
  expect_s3_class(suppressMessages(plot_barcode_heatmap(p_na_design(), annotation_col = "group")), "ggplot")
  expect_s3_class(suppressMessages(plot_barcode_heatmap(p_many(), top_n = 20)), "ggplot")
  expect_error(suppressMessages(plot_barcode_heatmap(p_one_sample())), "single sample cannot be row-scaled")
  expect_s3_class(suppressMessages(plot_barcode_heatmap(p_one_sample(), scale = "none")), "ggplot")
  expect_error(suppressMessages(plot_barcode_heatmap(p_one_clone(), scale = "none")), "one flat block")
  expect_s3_class(suppressMessages(plot_barcode_heatmap(p_basic()[1:2, ], scale = "none")), "ggplot")
  expect_error(suppressMessages(plot_barcode_heatmap(p_ties())), "row-scaled")
  expect_error(suppressMessages(plot_barcode_heatmap(se, top_n = 0)), "at least 1")
  # every built plot must draw
  expect_silent(ggplot2::ggplot_build(h))
})

test_that("plot_stacked_bar: proportions, top_n, and 0-read samples keep their place", {
  se <- p_basic()
  p <- plot_stacked_bar(se)
  expect_s3_class(p, "ggplot")
  expect_equal(unname(geoms_of(p)), "GeomCol")
  d <- ggplot2::layer_data(p, 1)
  expect_equal(nrow(d), sum(SummarizedExperiment::assay(se, "counts") > 0))
  expect_equal(max(d$ymax), 1, tolerance = 1e-8)                 # true proportions
  expect_equal(length(axis_labels(p, "x")), ncol(se))

  p3 <- plot_stacked_bar(se, top_n = 3)
  expect_equal(nlevels(droplevels(factor(ggplot2::layer_data(p3, 1)$fill))), 4)   # 3 + Other

  # a 0-read sample keeps its slot on the axis and is labelled
  z <- p_zeroed(se)
  expect_message(pz <- plot_stacked_bar(z), "no reads")
  expect_true("GeomText" %in% geoms_of(pz))
  expect_equal(length(axis_labels(pz, "x")), ncol(z))
  expect_error(plot_stacked_bar(p_all_zero(se)), "every sample has 0 reads")

  expect_s3_class(plot_stacked_bar(p_one_sample()), "ggplot")
  expect_s3_class(plot_stacked_bar(p_one_clone()), "ggplot")
  expect_s3_class(plot_stacked_bar(p_many()), "ggplot")
  expect_s3_class(plot_stacked_bar(p_long_names()), "ggplot")
  expect_s3_class(plot_stacked_bar(p_na_design(), facet_by = "group"), "ggplot")
  expect_error(plot_stacked_bar(se, facet_by = "nope"), "no column")
  expect_error(plot_stacked_bar(se, sample_order_by = "nope"), "no column")
})

test_that("plot_barcode_bubbles clone_map: structure, groups, timeline and empties", {
  se <- p_basic()
  p <- plot_barcode_bubbles(se)
  expect_s3_class(p, "ggplot")
  expect_equal(unname(geoms_of(p)), "GeomPoint")
  expect_equal(nrow(ggplot2::layer_data(p, 1)), sum(SummarizedExperiment::assay(se, "counts") > 0))
  expect_match(p$labels$subtitle, "8 clones")
  expect_equal(length(axis_labels(p, "x")), ncol(se))

  pg <- plot_barcode_bubbles(se, group_by = "mouse")
  expect_equal(unname(geoms_of(pg)), c("GeomVline", "GeomText", "GeomPoint"))
  px <- plot_barcode_bubbles(se, x_by = "day", dodge_by = "mouse")
  expect_true("GeomText" %in% geoms_of(px))
  expect_equal(length(axis_labels(px, "x")), 2)                   # two time points

  # NA in a design column is reported, never silently dropped
  expect_message(plot_barcode_bubbles(p_na_design(), x_by = "day"), "no value in 'day'")
  expect_message(plot_barcode_bubbles(p_na_design(), group_by = "mouse"), "grouped as")

  expect_error(plot_barcode_bubbles(p_all_zero(se)), "no barcode is above min_freq")
  expect_error(plot_barcode_bubbles(se, min_freq = 0.9), "no barcode is above min_freq")
  expect_error(plot_barcode_bubbles(se, x_by = "nope"), "no column")
  expect_s3_class(plot_barcode_bubbles(p_one_sample()), "ggplot")
  expect_s3_class(plot_barcode_bubbles(p_one_clone(), y_order = "abundance"), "ggplot")
  expect_s3_class(plot_barcode_bubbles(p_one_clone(), y_order = "first_seen"), "ggplot")
  expect_s3_class(plot_barcode_bubbles(p_many()), "ggplot")
})

test_that("plot_barcode_bubbles ranked: row labels are capped and ordering falls back", {
  se <- p_basic()
  p <- plot_barcode_bubbles(se, layout = "ranked")
  expect_s3_class(p, "ggplot")
  expect_equal(unname(geoms_of(p)), "GeomPoint")
  expect_equal(length(axis_labels(p, "y")), nrow(se))
  expect_false(inherits(p$theme$axis.text.y, "element_blank"))

  big <- plot_barcode_bubbles(p_many(), layout = "ranked")
  expect_true(inherits(big$theme$axis.text.y, "element_blank"))    # 520 labels are unreadable
  expect_match(big$labels$caption, "row labels hidden")

  # "alphabet" without a BC legend sorts the labels instead of doing nothing
  se2 <- p_long_names(legend = FALSE)
  expect_s3_class(plot_barcode_bubbles(se2, layout = "ranked", order_by = "alphabet"), "ggplot")
  expect_s3_class(plot_barcode_bubbles(se, layout = "ranked", size_by = "counts"), "ggplot")
  expect_error(plot_barcode_bubbles(p_all_zero(se), layout = "ranked"), "no barcode is above min_freq")
})

test_that("run_sample_umap / run_barcode_umap: coordinates, and too-small inputs fail clearly", {
  se <- p_basic()
  p <- suppressMessages(suppressWarnings(run_sample_umap(se)))
  expect_s3_class(p, "ggplot")                 # 0.7.2: the plot, coordinates in its data
  d <- p$data
  expect_true(is.data.frame(d))
  expect_equal(nrow(d), ncol(se))
  expect_true(all(c("UMAP1", "UMAP2", "Sample", "group") %in% names(d)))
  expect_error(suppressMessages(run_sample_umap(se[, 1:2])), "at least 3 samples")

  b <- suppressMessages(suppressWarnings(run_barcode_umap(se)))$data
  expect_equal(nrow(b), nrow(se))
  expect_error(suppressMessages(run_barcode_umap(p_one_clone())), "at least 3 barcodes")
  expect_error(suppressMessages(run_barcode_umap(se[1:2, ])), "at least 3 barcodes")
  expect_error(suppressMessages(run_barcode_umap(p_all_zero(se))), "nothing to embed")
})

test_that("prepare_upset_data: shape, and ambiguous input is rejected", {
  se <- p_basic()
  d <- prepare_upset_data(se)
  expect_equal(nrow(d), nrow(se))
  expect_equal(names(d), c("Barcode", colnames(se)))
  expect_true(all(vapply(d[-1], is.logical, logical(1))))
  dc <- prepare_upset_data(se, return = "counts")
  expect_true(all(vapply(dc[-1], is.numeric, logical(1))))
  expect_true(all(nchar(prepare_upset_data(p_long_names())$Barcode) == 60))  # data keeps full ids

  expect_error(prepare_upset_data(matrix(1:6, nrow = 2, dimnames = list(NULL, c("a", "b", "c")))),
               "no row names")
  expect_error(prepare_upset_data(matrix(1:4, nrow = 2, dimnames = list(c("x", "y"), c("Barcode", "b")))),
               "clashes")
})

test_that("upsetplot_barcode_overlap: plot, and degenerate inputs fail clearly", {
  se <- p_basic()
  p <- suppressWarnings(upsetplot_barcode_overlap(se, min_intersection_size = 1))
  expect_s3_class(p, "ggplot")
  expect_error(upsetplot_barcode_overlap(p_one_sample()), "at least 2 samples")
  expect_error(upsetplot_barcode_overlap(se, min_reads = 1e6), "no barcode reaches min_reads")
  expect_error(upsetplot_barcode_overlap(p_all_zero(se)), "no barcode reaches min_reads")
})

test_that("plot_diversity: points, intervals, facets and empty tables", {
  div <- suppressMessages(clonal_diversity(p_basic(), min_depth = 10))
  p <- plot_diversity(div)
  expect_s3_class(p, "ggplot")
  expect_true("GeomErrorbar" %in% geoms_of(p))
  expect_equal(nrow(ggplot2::layer_data(p, 1)), nrow(div))
  expect_match(p$labels$y, "subsampled")
  expect_match(p$labels$subtitle, "Subsampled to")

  obs <- plot_diversity(div, value = "observed")
  expect_false("GeomErrorbar" %in% geoms_of(obs))
  expect_match(obs$labels$y, "all reads")

  expect_error(plot_diversity(div[0, ]), "diversity table is empty")
  expect_error(plot_diversity(div, x = "nope"), "no column 'nope'")
  expect_message(plot_diversity(suppressMessages(clonal_diversity(p_na_design(), min_depth = 10))),
                 "Not shown \\(no time\\)")
  # an NA group gets its own colour instead of disappearing from the scale
  d2 <- div; d2$group <- NA_character_
  expect_s3_class(plot_diversity(d2), "ggplot")
  expect_s3_class(plot_diversity(suppressMessages(clonal_diversity(p_one_group_one_subject(), min_depth = 10))),
                  "ggplot")
  expect_s3_class(plot_diversity(suppressMessages(clonal_diversity(p_lone_tissue(), min_depth = 10))),
                  "ggplot")
})

test_that("INS-033: the UMAPs and the UpSet plot return their plot visibly too", {
  se <- p_basic()
  for (f in list(function() run_sample_umap(se), function() run_barcode_umap(se),
                 function() upsetplot_barcode_overlap(se, min_intersection_size = 1))) {
    v <- suppressMessages(suppressWarnings(withVisible(f())))
    expect_true(v$visible)
    expect_s3_class(v$value, "ggplot")
    expect_true(!is.null(attr(v$value, "data")))
  }
  p <- suppressMessages(suppressWarnings(run_sample_umap(se)))
  expect_false(grepl("PCR_", p$labels$title))           # no argument values in titles
  expect_equal(p$labels$title, "UMAP of samples")
})
