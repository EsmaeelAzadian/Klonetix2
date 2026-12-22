rep_se <- function(seed = 1, n_bc = 120, pcr_noise = 0.15, n_pcr = 2) {
  set.seed(seed)
  mice <- paste0("M", 1:6)
  arm <- rep(c("treated", "control"), each = 3)
  p <- rexp(n_bc); p <- p / sum(p)
  cols <- list()
  for (i in seq_along(mice)) {
    truth <- as.vector(stats::rmultinom(1, 4e4, p))
    for (r in seq_len(n_pcr)) {
      # the same material amplified again: the truth plus amplification noise
      lam <- truth * exp(stats::rnorm(n_bc, 0, pcr_noise))
      cols[[length(cols) + 1]] <- list(
        counts = as.vector(stats::rmultinom(1, 3e4, pmax(lam, 0) + 1e-9)),
        sample = mice[i], mouse = mice[i], arm = arm[i], pcr = paste0("PCR", r))
    }
  }
  m <- do.call(cbind, lapply(cols, `[[`, "counts"))
  rownames(m) <- sprintf("BC%03d", seq_len(n_bc))
  cd <- data.frame(sample_name = vapply(cols, function(x) paste0(x$sample, "_", x$pcr), ""),
                   sample = vapply(cols, `[[`, "", "sample"),
                   mouse = vapply(cols, `[[`, "", "mouse"),
                   arm = vapply(cols, `[[`, "", "arm"),
                   replicate = vapply(cols, `[[`, "", "pcr"),
                   stringsAsFactors = FALSE)
  colnames(m) <- cd$sample_name
  SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = m),
    colData = S4Vectors::DataFrame(cd, row.names = cd$sample_name))
}

test_that("a column that is not there is still refused", {
  expect_error(set_design(rep_se(), pcr_replicate = "nope"), "Not in colData")
})
