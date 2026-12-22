toy_se <- function(m, cd) {
  SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = m),
    colData = S4Vectors::DataFrame(cd, row.names = colnames(m)))
}

toy_time <- function() {
  m <- cbind(d1 = c(A = 100, B = 50, C = 0, D = 0, E = 10),
             d2 = c(A = 100, B = 0,  C = 0, D = 40, E = 0),
             d3 = c(A = 100, B = 0,  C = 30, D = 0, E = 10))
  cd <- data.frame(sample_name = colnames(m), mouse = "M1", tissue = "blood", day = 1:3, cells = 1000)
  set_design(toy_se(m, cd), subject = "mouse", tissue = "tissue", time = "day", cells = "cells")
}

test_that("diversity: Hill numbers, rarefaction and depth correction", {
  expect_equal(Klonetix:::.hill(rep(10, 8), 0), 8)
  expect_equal(Klonetix:::.hill(rep(10, 8), 1), 8)
  expect_equal(Klonetix:::.hill(rep(10, 8), 2), 8)
  set.seed(1); r <- Klonetix:::rarefy_cpp(c(5L, 0L, 20L, 3L), 10L)
  expect_equal(sum(r), 10); expect_true(all(r <= c(5, 0, 20, 3)))
  # same composition, 10x different depth: raw richness differs, rarefied does not
  set.seed(2); p <- rlnorm(3000, 0, 2); p <- p / sum(p)
  m <- cbind(deep = as.vector(rmultinom(1, 100000, p)), shallow = as.vector(rmultinom(1, 10000, p)))
  rownames(m) <- paste0("c", 1:3000)
  se <- toy_se(m, data.frame(sample_name = colnames(m)))
  dv <- suppressMessages(clonal_diversity(se, min_depth = 1000, n_boot = 10))
  q0 <- dv[dv$q == 0, ]
  expect_gt(q0$observed[1] / q0$observed[2], 1.3)
  expect_lt(abs(q0$rarefied[1] / q0$rarefied[2] - 1), 0.03)
})
