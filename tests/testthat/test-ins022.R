pdf(NULL)

on.exit(try(dev.off(), silent = TRUE), add = TRUE)

.se_fastq <- function(path, bcs, lens, spec = read_barcode_spec("SPLINTR")) {
  s <- paste0(spec$reads$R1$anchor, substr(bcs, 1, lens))
  con <- gzfile(path, "w"); on.exit(close(con))
  writeLines(paste0("@r", seq_along(s), "\n", s, "\n+\n", strrep("I", nchar(s))), con)
}

.twin_ref <- function(seed = 3) {
  set.seed(seed)
  ref <- random_barcodes(60, library = "BFP")
  c(ref, paste0(substr(ref[1], 1, 56), substr(ref[2], 57, 60)))
}

.gate_se <- function(n_per, seed = 2) {
  set.seed(seed)
  mice <- c(paste0("C", seq_len(n_per)), paste0("T", seq_len(n_per)))
  m <- sapply(mice, function(mm) {
    p <- if (startsWith(mm, "T")) c(rep(300, 3), rep(1, 97)) else rep(5, 100)
    stats::rmultinom(1, 20000, p / sum(p))[, 1]
  })
  rownames(m) <- paste0("bc", seq_len(nrow(m)))
  se <- SummarizedExperiment::SummarizedExperiment(list(counts = m),
          colData = S4Vectors::DataFrame(sample_name = mice, mouse = mice,
                                         arm = ifelse(startsWith(mice, "T"), "treated", "control")))
  suppressMessages(set_design(se, subject = "mouse", group = "arm"))
}

test_that("the short-barcode rate is N / 4^L with a 1 in 1,000 threshold", {
  lr <- Klonetix:::.landing_rate
  expect_equal(lr(2000, 8), 2000 / 4^8)
  expect_gt(lr(1e6, 14), 1e-3)         # INS-011 scenario: 0.37%, flagged (the old bound was silent)
  expect_gt(lr(2000, 8), 1e-3)         # CellTag v1 at 8 bp: 3%, flagged
  expect_lt(lr(2000, 12), 1e-3)        # CellTag at 12 bp: 0.012%, not flagged
  expect_lt(lr(3e5, 44), 1e-3)         # a SPLINTR 44 bp window: not flagged
  expect_true(is.finite(lr(1e6, 60)))  # no overflow at long lengths
  # the old birthday rule missed the INS-011 case
  old <- function(N, L) N^2 / (2 * 4^L) > 0.01 * N
  expect_false(old(1e6, 14))
})
