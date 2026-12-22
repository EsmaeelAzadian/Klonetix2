# 0.7.16: second independent review (of the published 0.7.15).

.r716_m <- function() {
  set.seed(1); bc <- random_barcodes(50)
  matrix(stats::rpois(200, 50) + 1, 50, 4, dimnames = list(bc, paste0("S", 1:4)))
}

test_that("item 1: printing qc_summary() and klonetix_options() gives the short table, not the raw list", {
  se <- suppressMessages(add_sample_sheet(example_counts(), example_sample_sheet(tempdir())))
  out <- capture.output(print(suppressMessages(qc_summary(se))))
  expect_lt(length(out), 150)
  expect_false(any(grepl("^\\$", out)))
  expect_false(any(grepl("^\\$", capture.output(print(klonetix_options())))))
})

test_that("item 2: read_counts() never adds two count files together", {
  d <- tempfile(); dir.create(d); bc <- rownames(.r716_m())
  for (f in c("mouse_S1", "mouse_S2", "ctl_R1", "ctl_R2"))
    utils::write.table(data.frame(bc[1:3], 1:3), file.path(d, paste0(f, ".txt")), sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
  expect_message(x <- read_counts(d), "kept whole")
  expect_equal(ncol(x), 4)
  # names that stay unique are still shortened
  d2 <- tempfile(); dir.create(d2)
  for (f in c("a_S1_L001_R1_001", "b_S2_L001_R1_001"))
    utils::write.table(data.frame(bc[1:3], 1:3), file.path(d2, paste0(f, ".txt")), sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
  expect_setequal(colnames(suppressMessages(read_counts(d2))), c("a", "b"))
})

test_that("item 3: read_counts() refuses negative counts and says what it did", {
  m <- .r716_m()
  x <- m; x[1, 1] <- -5
  expect_error(suppressMessages(read_counts(x)), "cannot be negative")
  expect_message(x <- read_counts(rbind(m, m)), "repeated barcode")
  expect_equal(anyDuplicated(rownames(x)), 0L)
  expect_equal(unname(SummarizedExperiment::assay(x)[rownames(m)[1], "S1"]), 2 * m[1, "S1"])
  expect_message(read_counts(cbind(m, empty = 0)), "0 reads: empty")
  bc <- rownames(m)
  expect_message(x <- read_counts(data.frame(barcode = bc[1:3], length = 60, s1 = 1:3)), "Not samples.*length")
  expect_equal(colnames(x), "s1")
})

test_that("item 4: a sparse count matrix works", {
  m <- .r716_m(); sp <- suppressMessages(read_counts(m))
  SummarizedExperiment::assay(sp) <- Matrix::Matrix(m, sparse = TRUE)
  x <- normalize_counts(sp)
  expect_equal(unname(colSums(SummarizedExperiment::assay(x, "cpm"))), rep(1e6, 4))
  expect_s3_class(suppressMessages(plot_sample_correlation(sp)), "ggplot")
})

test_that("item 5: combine_PCR() on an object already combined returns it unchanged", {
  cs <- suppressMessages(combine_PCR(suppressMessages(read_counts(.r716_m()))))
  expect_message(x <- combine_PCR(cs), "already combined")
  expect_identical(x, cs)
})

test_that("item 6: the read summary of a single library does not mention a second sample", {
  qc <- data.frame(sample_name = "a", ref_exact = 90, de_novo = 10)
  expect_message(Klonetix:::.message_assignment(qc, one_library = TRUE), "one library only")
})

test_that("item 7: very many clones: the heat map and UpSet plot use the largest and say so", {
  set.seed(3); n <- 20500
  m <- matrix(stats::rpois(n * 3, 3), n, 3, dimnames = list(paste0("c", seq_len(n)), paste0("S", 1:3)))
  m[m == 0] <- 1L
  se <- suppressMessages(read_counts(m))
  expect_message(p <- plot_barcode_heatmap(se, scale = "none"), "5,000 largest")
  expect_message(upsetplot_barcode_overlap(se), "5,000 largest")
})

test_that("0.7.17 B1: every function the guide uses on a count object works on a sparse matrix", {
  m <- .r716_m(); colnames(m) <- c("A_PCR1", "A_PCR2", "B_PCR1", "B_PCR2")
  sp <- suppressMessages(read_counts(m))
  SummarizedExperiment::assay(sp) <- Matrix::Matrix(m, sparse = TRUE)
  calls <- list(
    function(x) upsetplot_barcode_overlap(x, min_intersection_size = 1),
    function(x) plot_barcode_heatmap(x, top_n = 20),
    function(x) plot_sample_correlation(x),
    function(x) plot_barcode_scatter(x, "A_PCR1", "A_PCR2"),
    function(x) plot_stacked_bar(x, top_n = 10),
    function(x) plot_barcode_bubbles(x, top_n = 10),
    function(x) plot_reads_per_sample(x),
    function(x) generate_barcode_legend(x),
    function(x) combine_PCR(x),
    function(x) filter_pcr_replicates(x, plot = FALSE),
    function(x) diversity_table(x, depth = "none"))
  for (f in calls) expect_no_error(suppressWarnings(suppressMessages(f(sp))))
})

test_that("0.7.17 B3: a.txt and a.csv in one folder stay two samples", {
  d <- tempfile(); dir.create(d); bc <- rownames(.r716_m())
  for (f in c("a.txt", "a.csv"))
    utils::write.table(data.frame(bc[1:3], 1:3), file.path(d, f), sep = if (grepl("csv", f)) "," else "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
  expect_equal(ncol(suppressMessages(read_counts(d))), 2)
})
