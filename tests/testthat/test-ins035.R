test_that("INS-035: a checked copy in the cache is used instead of a download", {
  src <- tempfile("src"); dir.create(src)
  a <- file.path(src, "ref.fasta.gz"); writeLines(">bc1\nACGT", a)
  sz <- file.size(a); url <- paste0("file://", a)
  cache <- tempfile("cache")
  expect_message(Klonetix:::.download_checked(url, tempfile("d1"), size = sz, cache = cache), "1 file\\(s\\)")
  expect_true(file.exists(file.path(cache, "ref.fasta.gz")))
  file.remove(a)                                  # the source is gone: only the cache can serve it
  d2 <- tempfile("d2")
  expect_message(p <- Klonetix:::.download_checked(url, d2, size = sz, cache = cache), "1 copied from the cache")
  expect_equal(file.size(p), sz)
  # a cached copy of the wrong size is not used
  writeLines("broken", file.path(cache, "ref.fasta.gz"))
  expect_error(suppressWarnings(Klonetix:::.download_checked(url, tempfile("d3"), size = sz, cache = cache)),
               "not the published one")
  # no cache: nothing is written anywhere else
  expect_message(Klonetix:::.download_checked(url, d2, size = sz, cache = NULL), "already there")
})

test_that("INS-035: the guide draws its plots with an anti-aliased device", {
  rmd <- testthat::test_path("..", "..", "tutorials", "getting_started_GSE161662.Rmd")
  skip_if_not(file.exists(rmd), "the guide is not in a built package (tutorials/ is in .Rbuildignore)")
  expect_true(any(grepl("ragg_png", readLines(rmd))))
})

test_that("0.7.6: a file that fails does not stop the others, and every failure is named", {
  src <- tempfile("src"); dir.create(src)
  good <- file.path(src, "good.fastq.gz"); writeLines("@r\nACGT\n+\nIIII", good)
  urls <- paste0("file://", c(file.path(src, "missing.fastq.gz"), good))
  d <- tempfile("d")
  expect_error(suppressWarnings(Klonetix:::.download_checked(urls, d, size = c(10, file.size(good)))),
               "1 of 2 file\\(s\\).*missing\\.fastq\\.gz")
  expect_true(file.exists(file.path(d, "good.fastq.gz")))    # the file after the failure was still fetched
  expect_false(file.exists(file.path(d, "missing.fastq.gz")))
})

test_that("0.7.7: a sheet row that matches no sample is named with the closest sample; a file name is understood", {
  smp <- c("SRR13075801", "SRR13075802", "SRR13075803")
  expect_equal(Klonetix:::.match_sheet_names(c("SRR13075801.fastq.gz", "SRR13075802"), smp), c("SRR13075801", "SRR13075802"))
  expect_warning(m <- Klonetix:::.match_sheet_names(c("SRR1307581", "SRR13075802"), smp),
                 "1 row\\(s\\).*'SRR1307581' \\(closest sample: 'SRR13075801'\\)")
  expect_equal(m[2], "SRR13075802")
})

test_that("0.7.7: the GSE161662 count object and sheet ship with Klonetix and fit together", {
  rds <- system.file("extdata", "GSE161662_counts.rds", package = "Klonetix")
  sheet <- system.file("extdata", "GSE161662_sample_sheet.csv", package = "Klonetix")
  expect_true(nzchar(rds)); expect_true(nzchar(sheet))
  se <- readRDS(rds)
  expect_equal(ncol(se), 26L)
  expect_silent(se2 <- suppressMessages(add_sample_sheet(se, sheet)))
  expect_true("NSG_mouse4_BM_PCR1" %in% colnames(se2))
  expect_true(all(c("strain", "tissue") %in% names(SummarizedExperiment::colData(se2))))
})

test_that("0.7.8: download failures are summarised by reason, and many files download through a few slots", {
  expect_equal(Klonetix:::.why_summary(c("Operation timed out after 10006 milliseconds", "Operation timed out after 10001 milliseconds",
                                         "Connection reset by peer")),
               "2 x Operation timed out after N ms; 1 x Connection reset by peer")
  src <- tempfile("src"); dir.create(src)
  f <- file.path(src, sprintf("f%02d.fastq.gz", 1:10))
  for (i in seq_along(f)) writeLines(sprintf("@r%d\nACGT\n+\nIIII", i), f[i])
  d <- tempfile("d"); dir.create(d)
  r <- Klonetix:::.fetch_rolling(paste0("file://", f), file.path(d, basename(f)), n = 3L)
  expect_true(all(r$success))
  expect_equal(unname(tools::md5sum(file.path(d, basename(f)))), unname(tools::md5sum(f)))
})

test_that("0.7.9: the UpSet plot does not use ComplexUpset's saved themes (stale on the CRAN Mac binary)", {
  skip_if_not_installed("ComplexUpset")
  ns <- asNamespace("ComplexUpset")
  old <- get("upset_themes", ns)
  unlockBinding("upset_themes", ns)
  # an old-ggplot2 (S3) theme with an S3 element_text, as the CRAN Mac binary holds; merging the
  # plot's own axis.text onto it gives "Can't merge the `axis.text` theme element"
  et <- structure(list(family = NULL, face = NULL, colour = NULL, size = NULL, hjust = NULL, vjust = NULL,
                       angle = NULL, lineheight = NULL, margin = NULL, debug = NULL, inherit.blank = FALSE),
                  class = c("element_text", "element"))
  stale <- structure(list(axis.text = et), class = c("theme", "gg"), complete = FALSE, validate = TRUE)
  assign("upset_themes", lapply(old, function(x) list(stale)), ns)
  on.exit({ assign("upset_themes", old, ns); lockBinding("upset_themes", ns) })
  set.seed(1)
  m <- matrix(rpois(60, 5), 20, 3, dimnames = list(paste0("bc", 1:20), c("A", "B", "C")))
  p <- suppressWarnings(upsetplot_barcode_overlap(m, min_intersection_size = 1))
  f <- tempfile(fileext = ".pdf"); grDevices::pdf(f); on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(suppressWarnings(print(p)))
})

test_that("0.7.9: reading a gzipped file leaves no connection open", {
  f <- tempfile(fileext = ".fastq.gz"); con <- gzfile(f, "w"); writeLines(c("@r", "ACGT", "+", "IIII"), con); close(con)
  n0 <- nrow(showConnections(all = TRUE))
  expect_true(is.na(Klonetix:::.fq_check(f)))
  expect_equal(Klonetix:::.read_lines_gz(f, 1), "@r")
  expect_equal(nrow(showConnections(all = TRUE)), n0)
})

test_that("0.7.10: downloads finish from a server that refuses (403, empty reply) and cuts transfers off", {
  py <- Sys.which("python3")
  skip_if(!nzchar(py), "python3 is needed for the test server")
  src <- tempfile("src"); dir.create(src)
  f <- sprintf("f%02d.fastq.gz", 0:7)
  set.seed(5); for (x in f) writeBin(as.raw(sample(0:255, 400000, TRUE)), file.path(src, x))
  port <- 18000L + sample.int(2000L, 1L)
  system2(py, c(test_path("flaky_server.py"), port, 7, src), wait = FALSE, stdout = FALSE, stderr = FALSE)
  on.exit(system2("pkill", c("-f", shQuote(sprintf("flaky_server.py %d", port))), stdout = FALSE, stderr = FALSE), add = TRUE)
  Sys.sleep(1.5)
  old <- options(klonetix.download_wait_scale = 0.02); on.exit(options(old), add = TRUE)
  md5 <- unname(tools::md5sum(file.path(src, f)))
  d <- tempfile("d")
  expect_message(p <- Klonetix:::.download_checked(sprintf("http://127.0.0.1:%d/%s", port, f), d, md5,
                                                   size = file.size(file.path(src, f))),
                 "8 file\\(s\\).*matching the published checksums")
  expect_equal(unname(tools::md5sum(p)), md5)
})

test_that("0.7.10: the UpSet plot draws without warnings", {
  skip_if_not_installed("ComplexUpset")
  set.seed(2)
  m <- matrix(rpois(90, 5), 30, 3, dimnames = list(paste0("bc", 1:30), c("A", "B", "C")))
  f <- tempfile(fileext = ".pdf"); grDevices::pdf(f); on.exit(grDevices::dev.off())
  expect_no_warning(print(upsetplot_barcode_overlap(m, min_intersection_size = 1)))
})

test_that("0.7.11: the example data load with two lines and fit together", {
  se <- example_counts()
  expect_equal(ncol(se), 26L)
  d <- tempfile("ex")
  expect_message(sheet <- example_sample_sheet(d), "GSE161662_sample_sheet.csv")
  expect_true(file.exists(file.path(d, "GSE161662_sample_sheet.csv")))
  se2 <- suppressMessages(add_sample_sheet(se, sheet))
  expect_true(all(c("strain", "tissue") %in% names(SummarizedExperiment::colData(se2))))
})

test_that("0.7.11: problem_report() writes versions, Starcode, build tools and the last error", {
  f <- tempfile(fileext = ".txt")
  try(stop("a test error for the report"), silent = TRUE)
  expect_message(problem_report(f), "Written")
  txt <- readLines(f)
  expect_true(any(grepl("^Klonetix problem report", txt)))
  expect_true(any(grepl("Klonetix +[0-9]", txt)))
  expect_true(any(grepl("^Starcode:", txt)))
  expect_true(any(grepl("^Build tools:", txt)))
  expect_true(any(grepl("a test error for the report", txt)))
})

test_that("0.7.11: the clone UMAP draws the largest clones, coloured by a sample column", {
  se <- suppressMessages(add_sample_sheet(example_counts(),
          system.file("extdata", "GSE161662_sample_sheet.csv", package = "Klonetix")))
  se_c <- suppressMessages(combine_PCR(filter_pcr_replicates(se)))
  p <- run_barcode_umap(se_c, top_n = 100, color_by = "tissue")
  expect_equal(nrow(p$data), 100L)
  expect_setequal(unique(p$data$group), c("baseline", "BM", "spleen"))
  expect_equal(sum(nzchar(p$data$name)), 10L)
  expect_error(run_barcode_umap(se_c, color_by = "nope"), "not a column of the sample information")
  expect_no_warning(print(p))
  # the UpSet bar panel has no intersection names under the bars (they overlapped)
  th <- Klonetix:::.upset_themes(ggplot2::theme())$Clones
  expect_true(any(vapply(th, function(t) { e <- t[["axis.text.x"]]; inherits(e, "element_blank") || inherits(e, "ggplot2::element_blank") }, TRUE)))
})

test_that("0.7.11: install_starcode says how to get the build tools", {
  expect_match(Klonetix:::.build_tools_advice("make"), "Missing: make")
  expect_type(Klonetix:::.build_tools_missing(), "character")
})

test_that("0.7.12: a reference table is read whatever its column names, and says which it used", {
  sq <- c("TCGACTGAGTTGGTCAAAGTTTGACTAAGT", "CCGAGGGAGATAGAGGGTGTGTGTCGGTGT")
  f1 <- tempfile(fileext = ".csv"); writeLines(c("ID,Barcode", paste0("bc", 1:2, ",", sq)), f1)
  expect_message(r <- prepare_reference(f1), "column 'Barcode'; names from column 'ID'")
  expect_equal(r$ref_seq, sq); expect_equal(r$ref_name, c("bc1", "bc2"))
  f2 <- tempfile(fileext = ".csv"); writeLines(c("my clone,my seqs", paste0("c", 1:2, ",", tolower(sq))), f2)
  expect_message(r <- prepare_reference(f2), "column 'my seqs'; names numbered")
  expect_equal(r$ref_seq, sq)
  f3 <- tempfile(fileext = ".txt"); writeLines(sq, f3)            # no header at all
  expect_message(r <- prepare_reference(f3), "2 sequences")
  expect_equal(r$ref_seq, sq)
  f4 <- tempfile(fileext = ".csv"); writeLines(c("Name,Sequence", "a,ACGTACGTACGTAC", "b,not a sequence", "c,TTTTGGGGCCCCAAAA"), f4)
  expect_warning(r <- suppressMessages(prepare_reference(f4)), "1 row\\(s\\).*no DNA sequence")
  expect_equal(nrow(r), 2L)
  f5 <- tempfile(fileext = ".fasta"); writeLines(c(">bc1", sq[1], ">anything at all", sq[2]), f5)
  r <- prepare_reference(f5); expect_equal(r$ref_name, c("bc1", "anything at all"))
})

test_that("0.7.12: a counting step writes what it prints, and its details, to a log file", {
  f <- tempfile(fileext = ".txt")
  fun <- function(x) { message("printed line"); Klonetix:::.detail("a detail"); warning("a warning"); x * 2 }
  expect_message(res <- suppressWarnings(Klonetix:::.with_log(f, fun, list(x = 2), quote(fun(2)))), "also in")
  expect_equal(res, 4)
  txt <- readLines(f)
  expect_true(any(grepl("printed line", txt))); expect_true(any(grepl("\\[detail\\] a detail", txt)))
  expect_true(any(grepl("Warning: a warning", txt))); expect_true(any(grepl("^Call: fun\\(2\\)", txt)))
  expect_null(getOption("klonetix.log_con"))
})

test_that("0.7.12: PCA of samples, diversity without subsampling, and the QC classes", {
  se <- suppressMessages(add_sample_sheet(example_counts(),
          system.file("extdata", "GSE161662_sample_sheet.csv", package = "Klonetix")))
  se_c <- suppressMessages(combine_PCR(filter_pcr_replicates(se)))
  p <- plot_sample_pca(se_c, color_by = "tissue")
  expect_equal(nrow(p$data), 13L)
  expect_match(p$labels$x, "^PC1 \\([0-9]+% of the differences\\)$")
  d0 <- suppressMessages(diversity_table(se_c, depth = "none"))
  expect_equal(d0$reads, unname(colSums(SummarizedExperiment::assay(se_c, "counts"))[d0$sample]))
  expect_equal(d0$clones, unname(colSums(SummarizedExperiment::assay(se_c, "counts") > 0)[d0$sample]))
  d1 <- suppressMessages(diversity_table(se_c))
  expect_true(all(d1$reads == min(d1$reads)))
  q <- suppressMessages(qc_summary(se))
  expect_setequal(unique(as.character(q$plot_data$what)),
                  c("no barcode found", "anchor found, but not a barcode", "barcode of another library (not counted)",
                    "barcode not on the reference list", "barcode on the reference list"))
})

test_that("0.7.13: a logged call keeps an invisible result invisible, and clones have a PCA", {
  f <- tempfile(fileext = ".txt")
  v <- withVisible(suppressMessages(Klonetix:::.with_log(f, function() invisible(1:3), list(), quote(g()))))
  expect_false(v$visible); expect_equal(v$value, 1:3)
  v <- withVisible(suppressMessages(Klonetix:::.with_log(f, function() 5, list(), quote(g()))))
  expect_true(v$visible)
  se <- suppressMessages(add_sample_sheet(example_counts(),
          system.file("extdata", "GSE161662_sample_sheet.csv", package = "Klonetix")))
  se_c <- suppressMessages(combine_PCR(filter_pcr_replicates(se)))
  p <- plot_barcode_pca(se_c, top_n = 200, color_by = "tissue")
  expect_equal(nrow(p$data), 200L)
  expect_match(p$labels$x, "^PC1 \\(")
  expect_no_warning(print(p))
})
