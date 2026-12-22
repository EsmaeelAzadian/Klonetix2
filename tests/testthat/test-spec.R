toy_spec <- function(...) {
  s <- list(spec_version = 1, name = "TOY30", assay = "bulk_amplicon",
            barcode = list(length = 30, min_length = 24,
                           libraries = list(A = "NNNNNTGNNNNNCANNNNNGTNNNNNAGNN",
                                            B = "NNNNNACNNNNNGTNNNNNCANNNNNTCNN")),
            reads = list(R1 = list(anchor = "GATCCTAGGCATTCAGGTCA", orientation = "forward"),
                         R2 = list(anchor = "TTGACGGATCCAAGCTAGCA", orientation = "reverse")))
  m <- list(...)
  for (n in names(m)) s[[n]] <- m[[n]]
  read_barcode_spec(s)
}

run_toy <- function(spec, r1 = 80, r2 = 80, seed = 3) {
  d <- tempfile("toy")
  smp <- data.frame(sample = c("X1", "X2"), flask = c("F1", "F1"), day = c(1, 5), n_pcr = c(2, 2))
  sim <- suppressMessages(simulate_splintr_experiment(
    d, samples = smp, spec = spec, n_reference = 2000, n_clones = 60, n_denovo = 3,
    n_prefix_twins = 20, reads_per_library = 3000, r1_length = r1, r2_length = r2, seed = seed))
  cnt <- suppressMessages(fastq_to_counts(sim$fastq_dir, file.path(d, "out"), spec = spec))
  list(sim = sim, cnt = cnt, dir = d)
}

test_that("invalid specs give clear errors", {
  expect_error(toy_spec(barcode = list(length = 30, libraries = list(A = "NNN"))), "positions")
  expect_error(toy_spec(barcode = list(length = 30, libraries = list(A = strrep("X", 30)))), "non-IUPAC")
  expect_error(toy_spec(reads = list(R1 = list(anchor = "ACGT", orientation = "sideways"))), "orientation")
})

test_that("a new technology works from its spec alone (paired, 30 bp, fixed bases)", {
  skip_if_no_starcode()
  r <- run_toy(toy_spec())
  st <- attr(r$cnt, "stats")
  expect_gt(sum(st$kept) / sum(st$reads), 0.9)
  expect_true(file.exists(file.path(r$dir, "out", "barcode_spec_used.yaml")))
  se <- suppressMessages(generate_count_matrix(file.path(r$dir, "out", "barcode_counts.tsv"),
                                               reference = r$sim$reference,
                                               options = klonetix_options(min_reads_sample = 100)))
  expect_equal(S4Vectors::metadata(se)$params$spec, "TOY30")
  truth <- read.csv(r$sim$truth_clones)
  tc <- read.csv(r$sim$truth_counts)
  det <- names(which(tapply(tc$true_reads, tc$sequence, max) >= 30))
  expect_gt(mean(det %in% rownames(se)), 0.95)

  # Since 0.5.0 the read cutoff is off by default, so single-read sequencing artefacts
  # are no longer deleted during counting. They are ACCEPTED, and the support record
  # carries the evidence that marks them as weak (fewer than 10 reads or a single
  # column), so a downstream function can act on it. Until 0.7.0 this was also written
  # as a "low_support" flag, which nothing read (INS-030); the record itself is checked.
  extras <- setdiff(rownames(se), truth$sequence)
  rd <- as.data.frame(SummarizedExperiment::rowData(se))
  rownames(rd) <- rownames(se)
  expect_true(all(rd[extras, "support_reads"] < 10 | rd[extras, "support_pcr_replicates"] < 2))
  expect_lte(length(extras), 10)
  # and the old rule still removes them, so an earlier analysis can be reproduced
  se_old <- suppressMessages(generate_count_matrix(
    file.path(r$dir, "out", "barcode_counts.tsv"),
    reference = r$sim$reference, options = klonetix_options(min_reads_sample = 100, accept_rule = "read_count")))
  expect_equal(sum(!rownames(se_old) %in% truth$sequence), 0)
})

test_that("swapped orientation and fixed-position barcodes work", {
  # barcode read reverse in R1 and forward in R2
  s1 <- toy_spec(reads = list(R1 = list(anchor = "GATCCTAGGCATTCAGGTCA", orientation = "reverse"),
                              R2 = list(anchor = "TTGACGGATCCAAGCTAGCA", orientation = "forward")))
  r1 <- run_toy(s1)
  expect_gt(sum(attr(r1$cnt, "stats")$kept_full_length) / sum(attr(r1$cnt, "stats")$reads), 0.85)
  # no anchor: barcode at a fixed position (10 bp in), R1 only
  s2 <- toy_spec(reads = list(R1 = list(start = 10, orientation = "forward")))
  r2 <- run_toy(s2, r1 = 60, r2 = 0)
  expect_gt(sum(attr(r2$cnt, "stats")$kept) / sum(attr(r2$cnt, "stats")$reads), 0.9)
  expect_false(any(grepl("_R2_", list.files(r2$sim$fastq_dir))))
})

test_that("anchor mismatches recover reads with an error in the anchor", {
  s0 <- toy_spec()
  d <- tempfile("mm")
  smp <- data.frame(sample = "X1", flask = "F1", day = 1, n_pcr = 1)
  sim <- suppressMessages(simulate_splintr_experiment(d, samples = smp, spec = s0, n_reference = 500,
         n_clones = 20, n_denovo = 0, n_prefix_twins = 0, reads_per_library = 5000,
         seq_error = 0.02, r1_length = 80, r2_length = 0, seed = 1))
  a0 <- attr(suppressMessages(fastq_to_counts(sim$fastq_dir, file.path(d, "o0"), spec = s0)), "stats")
  s1 <- s0; s1$reads$R1$anchor_mismatches <- 2
  a1 <- attr(suppressMessages(fastq_to_counts(sim$fastq_dir, file.path(d, "o1"), spec = s1)), "stats")
  expect_gt(a1$anchor_R1, a0$anchor_R1)
})
