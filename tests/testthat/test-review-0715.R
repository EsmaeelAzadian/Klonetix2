# 0.7.15: fixes from an independent review of 0.7.14 (items on the path of the guide).
# Each test is the review's reproducer, turned round to state the right behaviour.

.r715_bc <- function(n) { set.seed(1); random_barcodes(n) }
.r715_counts <- function(n, k = 300) {
  bc <- .r715_bc(k); set.seed(2)
  m <- sapply(seq_len(n), function(i) stats::rmultinom(1, 20000, stats::rlnorm(k))[, 1])
  dimnames(m) <- list(bc, paste0("S", seq_len(n))); m
}
.r715_se <- function(m, ...) {
  cd <- S4Vectors::DataFrame(..., row.names = colnames(m), check.names = FALSE); cd$sample_name <- colnames(m)
  SummarizedExperiment::SummarizedExperiment(list(counts = m), colData = cd,
    rowData = S4Vectors::DataFrame(sequence = rownames(m), row.names = rownames(m)))
}

test_that("M1: a third PCR replicate is used by default, and one left out by id is named", {
  m <- .r715_counts(3); colnames(m) <- paste0("X_PCR", 1:3)
  x <- suppressMessages(filter_pcr_replicates(read_counts(m), plot = FALSE))
  expect_equal(ncol(x), 3)
  expect_message(filter_pcr_replicates(read_counts(m), id = c("PCR1", "PCR2"), plot = FALSE),
                 "Left out, not in id.*X_PCR3")
})

test_that("M2: replicates labelled 1/2 work, and an empty result is an error", {
  sh <- data.frame(sample_name = paste0("S", 1:4), sample = c("A", "A", "B", "B"), replicate = c("1", "2", "1", "2"))
  se <- suppressMessages(add_sample_sheet(read_counts(.r715_counts(4)), sh))
  x <- suppressMessages(filter_pcr_replicates(se, plot = FALSE))
  expect_equal(ncol(x), 4)
  expect_error(suppressMessages(filter_pcr_replicates(se, id = c("PCR1", "PCR2"), plot = FALSE)),
               "No sample has 2 or more PCR replicates")
})

test_that("M9: qc_summary() refuses the object after combine_PCR() instead of saying 'no problem found'", {
  sh <- suppressMessages(example_sample_sheet(tempdir()))
  cs <- suppressMessages(combine_PCR(filter_pcr_replicates(add_sample_sheet(example_counts(), sh), plot = FALSE)))
  expect_error(qc_summary(cs), "before the PCR replicates are combined")
})

test_that("M10: a folder called SPLINTR in the working folder does not hide the built-in spec", {
  d <- tempfile(); dir.create(file.path(d, "SPLINTR"), recursive = TRUE)
  old <- setwd(d); on.exit(setwd(old))
  expect_s3_class(read_barcode_spec("SPLINTR"), "klonetix_spec")
})

test_that("M11 and H10: column names with spaces are kept, and a time factor keeps its values", {
  se <- .r715_se(.r715_counts(3), `mouse id` = c("m1", "m1", "m1"), day = factor(c("0", "7", "21")))
  x <- suppressMessages(Klonetix:::set_design(se, subject = "mouse id", time = "day"))
  expect_equal(Klonetix:::.role_col(x, "subject"), "mouse id")
  expect_equal(Klonetix:::.role_values(x, "time"), c(0, 7, 21))
})

test_that("M15b/c: combine_PCR() keeps sums above the integer limit, and mean_logcpm works for one clone", {
  big <- .r715_se(matrix(1500000000L, 1, 2, dimnames = list("A", c("a", "b"))), sample = c("x", "x"), replicate = c("PCR1", "PCR2"))
  x <- suppressMessages(combine_PCR(big))
  expect_false(anyNA(SummarizedExperiment::assay(x)))
  expect_equal(unname(SummarizedExperiment::assay(x)[1, 1]), 3e9)
  one <- .r715_se(.r715_counts(4)[1, , drop = FALSE], sample = c("a", "a", "b", "b"), replicate = rep(c("PCR1", "PCR2"), 2))
  expect_silent(x <- suppressMessages(combine_PCR(one, method = "mean_logcpm")))
  expect_equal(dim(SummarizedExperiment::assay(x, "logcpm")), c(1L, 2L))
})

test_that("M5: merge_barcodes() recomputes cpm", {
  x <- suppressMessages(merge_barcodes(normalize_counts(.r715_se(.r715_counts(2))), .r715_bc(300)[1], .r715_bc(300)[2]))
  expect_equal(unname(colSums(SummarizedExperiment::assay(x, "cpm"))), c(1e6, 1e6))
})

test_that("L1: the user's random numbers are not reset by a package function", {
  se <- .r715_se(.r715_counts(2))
  set.seed(1); invisible(generate_barcode_legend(se)); a <- stats::runif(1)
  set.seed(2); invisible(generate_barcode_legend(se)); b <- stats::runif(1)
  expect_false(a == b)
  set.seed(1); a0 <- stats::runif(1); set.seed(1); invisible(generate_barcode_legend(se)); expect_equal(stats::runif(1), a0)
})

test_that("H14: the SPLINTR spec does not claim a read-quality filter that the code does not apply", {
  st <- vapply(read_barcode_spec("SPLINTR")$rules, function(r) if (identical(r$id, "SPL-01")) r$status else NA_character_, "")
  expect_equal(unname(st[!is.na(st)]), "not implemented")
})

test_that("M8, M16, H12, reverse list: counting says what it removed or could not match", {
  skip_if_no_starcode()
  warns <- function(expr) { w <- character()
    withCallingHandlers(suppressMessages(expr), warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
    w }
  d <- tempfile()
  s <- suppressMessages(simulate_splintr_experiment(d, n_reference = 2000, reads_per_library = 3000, seed = 4))
  f <- list.files(s$fastq_dir, full.names = TRUE)
  # M8: one library with a reference: barcodes not on the list are kept and flagged
  e <- tempfile(); dir.create(e); file.copy(grep("FL3", f, value = TRUE), e)
  suppressMessages(fastq_to_counts(e, file.path(e, "c")))
  expect_message(se1 <- suppressWarnings(generate_count_matrix(file.path(e, "c"), reference = s$reference)),
                 "Only one library")
  cl <- utils::read.csv(s$truth_clones)
  expect_true(any(cl$sequence[cl$type == "de_novo"] %in% rownames(se1)))
  # M16: every reference entry shorter than the window
  suppressMessages(fastq_to_counts(s$fastq_dir, file.path(d, "c")))
  r <- readLines(s$reference); k <- !startsWith(r, ">"); r50 <- r; r50[k] <- substr(r[k], 1, 50)
  writeLines(r50, file.path(d, "short.fasta"))
  expect_true(any(grepl("Every reference entry is shorter", warns(generate_count_matrix(file.path(d, "c"), reference = file.path(d, "short.fasta"))))))
  # a list written on the other strand
  rc <- r; rc[k] <- Klonetix:::.revcomp(r[k]); writeLines(rc, file.path(d, "rc.fasta"))
  expect_true(any(grepl("reverse complement", warns(generate_count_matrix(file.path(d, "c"), reference = file.path(d, "rc.fasta"))))))
  # H12: the same library read only from the start and only from the end, no reference
  cut <- function(i, o) { x <- readLines(i); j <- seq_along(x) %% 4; x[j %in% c(2, 0)] <- substr(x[j %in% c(2, 0)], 1, 75); writeLines(x, o) }
  g <- tempfile(); dir.create(g)
  cut(grep("FL1_Day10_PCR1.*_R1_", f, value = TRUE), file.path(g, "asR1_R1_001.fastq"))
  cut(grep("FL1_Day10_PCR1.*_R2_", f, value = TRUE), file.path(g, "asR2_R2_001.fastq"))
  suppressMessages(fastq_to_counts(g, file.path(g, "c")))
  expect_true(any(grepl("cannot share", warns(generate_count_matrix(file.path(g, "c"))))))
})
