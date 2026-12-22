toy_se6 <- function(m, cd) {
  SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = m),
    colData = S4Vectors::DataFrame(cd, row.names = colnames(m)))
}

test_that("the installed version is 0.4.0.9000 or later", {
  expect_gte(utils::packageVersion("Klonetix"), as.package_version("0.4.0.9000"))
})

conf_se <- function(seed = 1, confound = FALSE) {
  set.seed(seed)
  n <- 12
  p <- rexp(80); p <- p / sum(p)
  depth <- if (confound) rep(c(3e4, 3e3), each = n / 2) else rep(2e4, n)
  m <- vapply(seq_len(n), function(j) as.vector(rmultinom(1, depth[j], p)), numeric(80))
  rownames(m) <- paste0("bc", seq_len(80))
  colnames(m) <- paste0("S", seq_len(n))
  cd <- data.frame(sample_name = colnames(m), mouse = colnames(m),
                   arm = rep(c("treated", "control"), each = n / 2),
                   cells = if (confound) rep(c(5e4, 5e3), each = n / 2) else rep(2e4, n))
  suppressMessages(set_design(toy_se6(m, cd), subject = "mouse", group = "arm", cells = "cells"))
}
