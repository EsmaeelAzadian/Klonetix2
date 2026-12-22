small_sim <- function(r1 = 100, r2 = 100, gzip = TRUE, seed = 7) {
  d <- file.path(tempfile("klonetix test "), "run with space")   # space in path on purpose
  smp <- data.frame(sample = c("T_A", "T_B", "T_C"), flask = c("F1", "F1", "F2"),
                    day = c(3, 20, 20), n_pcr = c(2, 2, 1))
  sim <- suppressMessages(simulate_splintr_experiment(
    d, samples = smp, n_reference = 3000, n_clones = 80, n_denovo = 3, n_prefix_twins = 40,
    reads_per_library = 4000, r1_length = r1, r2_length = r2, gzip = gzip, seed = seed))
  sim$dir <- d
  sim
}

test_that("pair_fastq_files pairs by name and parses sample names", {
  d <- tempfile("pair test"); dir.create(d)
  for (f in c("A_PCR1_S1_L001_R1_001.fastq.gz", "A_PCR1_S1_L001_R2_001.fastq.gz",
              "B_PCR2_S2_R1_001.fastq", "B_PCR2_S2_R2_001.fastq",
              "Undetermined_S0_L001_R1_001.fastq.gz")) file.create(file.path(d, f))
  p <- pair_fastq_files(d)
  expect_equal(sort(p$sample_name), c("A_PCR1", "B_PCR2"))
  expect_true(all(grepl("_R1_", basename(p$file_r1))))
  expect_true(all(grepl("_R2_", basename(p$file_r2))))
  expect_equal(sub("_R1_", "_R2_", p$file_r1), p$file_r2)
})

test_that("empty folder gives a clear error", {
  d <- tempfile(); dir.create(d)
  expect_error(pair_fastq_files(d), "No FASTQ files")
})

test_that("gzipped FASTQ with spaces in the path extracts barcodes", {
  sim <- small_sim()
  cnt <- suppressMessages(fastq_to_counts(sim$fastq_dir, file.path(sim$dir, "out"), spec = "SPLINTR"))
  expect_gt(nrow(cnt), 0)
  expect_true(all(c("full", "5p") %in% cnt$end))
  st <- attr(cnt, "stats")
  expect_gt(sum(st$kept) / sum(st$reads), 0.9)
  expect_true(file.exists(file.path(sim$dir, "out", "barcode_counts.tsv")))
})

test_that("28/90 layout works without choosing a mode", {
  sim <- small_sim(28, 90)
  cnt <- suppressMessages(fastq_to_counts(sim$fastq_dir, file.path(sim$dir, "out"), spec = "SPLINTR"))
  st <- attr(cnt, "stats")
  expect_gt(sum(st$kept_full_length) / sum(st$reads), 0.85)
})

test_that("parallel extraction gives the same result as serial", {
  skip_on_os("windows")
  sim <- small_sim()
  a <- suppressMessages(fastq_to_counts(sim$fastq_dir, file.path(sim$dir, "s1"), spec = "SPLINTR", options = klonetix_options(threads = 1)))
  b <- suppressMessages(fastq_to_counts(sim$fastq_dir, file.path(sim$dir, "s2"), spec = "SPLINTR", options = klonetix_options(threads = 2)))
  key <- function(x) { x <- as.data.frame(x)[, c("sample_name", "barcode_sequence", "end", "FP", "count")]
                       x[do.call(order, x), , drop = FALSE] }
  expect_equal(key(a), key(b), ignore_attr = TRUE)
  sa <- attr(a, "stats"); sb <- attr(b, "stats")
  expect_equal(sa$kept, sb$kept); expect_equal(sa$sample_name, sb$sample_name)
  expect_equal(Klonetix:::.n_threads(0, 5), 1L)
})

test_that("a reference from the wrong library is reported, provenance is recorded", {
  skip_if_no_starcode()
  sim <- small_sim()
  cnt <- suppressMessages(fastq_to_counts(sim$fastq_dir, file.path(sim$dir, "out"), spec = "SPLINTR"))
  wrong <- .rand_pattern(2000, read_barcode_spec("SPLINTR")$barcode$libraries$GFP)
  # every sample fails: a clear stop that names the reference, not a crash
  # 0.7.0: samples are never removed, so a run where every sample is low is a warning, still naming the reference
  w <- character()
  withCallingHandlers(suppressMessages(generate_count_matrix(cnt, reference = wrong, options = klonetix_options(min_reads_sample = 1e9))),
                      warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("match the reference", w)))
  expect_true(any(grepl("Every sample has fewer than", w)))
  expect_warning(se <- suppressMessages(generate_count_matrix(cnt, reference = wrong, options = klonetix_options(min_reads_sample = 100))),
                 "match the reference")
  se <- suppressMessages(generate_count_matrix(cnt, reference = sim$reference, options = klonetix_options(min_reads_sample = 100)))
  p <- S4Vectors::metadata(se)$params
  expect_equal(nchar(p$reference_sha256), 64)
  expect_match(p$starcode, "starcode")
  # the hash depends on the sequences only
  r <- prepare_reference(sim$reference)
  expect_equal(attr(prepare_reference(setNames(rev(r$ref_seq), NULL)), "sha256"), p$reference_sha256)
})

test_that("the libraries present are chosen automatically (fp = NULL)", {
  skip_if_no_starcode()
  d <- tempfile("bfp")
  smp <- data.frame(sample = c("B1", "B2"), flask = "F1", day = 1, n_pcr = 1)
  sim <- suppressMessages(simulate_splintr_experiment(d, samples = smp, n_reference = 2000, n_clones = 60,
                                                      reads_per_library = 3000, library = "BFP", seed = 3))
  cnt <- suppressMessages(fastq_to_counts(sim$fastq_dir, file.path(d, "out"), spec = "SPLINTR"))
  expect_message(se <- generate_count_matrix(cnt, options = klonetix_options(min_reads_sample = 100)), "counting BFP")
  expect_equal(unique(SummarizedExperiment::rowData(se)$FP), "BFP")
  expect_error(suppressWarnings(generate_count_matrix(cnt, options = klonetix_options(libraries = "GFP", min_reads_sample = 1))),
               "reads that were found belong to: BFP")
})

test_that("without Starcode, error copies survive (shows why Starcode is needed)", {
  skip_if_no_starcode()
  sim <- small_sim()
  truth <- read.csv(sim$truth_clones)
  cnt <- suppressMessages(fastq_to_counts(sim$fastq_dir, file.path(sim$dir, "out"), spec = "SPLINTR"))
  se_sc <- suppressMessages(generate_count_matrix(cnt, options = klonetix_options(min_reads_sample = 100, min_reads_barcode = 3)))
  se_no <- suppressMessages(generate_count_matrix(cnt, starcode = FALSE, options = klonetix_options(min_reads_sample = 100, min_reads_barcode = 3)))
  expect_lt(sum(!rownames(se_sc) %in% truth$sequence), sum(!rownames(se_no) %in% truth$sequence))
})

test_that("downstream steps work on the SummarizedExperiment", {
  skip_if_no_starcode()
  sim <- small_sim()
  cnt <- suppressMessages(fastq_to_counts(sim$fastq_dir, file.path(sim$dir, "out"), spec = "SPLINTR"))
  se <- suppressMessages(generate_count_matrix(cnt, reference = sim$reference, options = klonetix_options(min_reads_sample = 100)))
  f <- suppressMessages(filter_pcr_replicates(se, plot = FALSE))
  expect_false("T_C_PCR1" %in% colnames(f))           # single replicate removed
  n <- suppressMessages(normalize_counts(f))
  expect_true(all(c("cpm", "logcpm") %in% SummarizedExperiment::assayNames(n)))
  expect_equal(unname(colSums(SummarizedExperiment::assay(n, "cpm"))), rep(1e6, ncol(n)), tolerance = 1e-6)
  cmb <- suppressMessages(combine_PCR(n))
  expect_equal(sort(colnames(cmb)), c("T_A", "T_B"))
  expect_equal(sum(SummarizedExperiment::assay(cmb, "counts")), sum(SummarizedExperiment::assay(f, "counts")))
  cmb <- generate_barcode_legend(cmb)
  expect_equal(SummarizedExperiment::rowData(cmb)$bc_abr[which.max(rowSums(SummarizedExperiment::assay(cmb, "counts")))], "BC1")
  pdf(NULL)
  expect_s3_class(plot_barcode_bubbles(cmb, top_n = 10), "ggplot")
  expect_s3_class(plot_stacked_bar(cmb, top_n = 10), "ggplot")
  dev.off()
})

test_that("pairing ignores copy suffixes and handles SRA names", {
  d <- tempfile("copies"); dir.create(d)
  for (f in c("m1_tumour_PCR1_S32_L001_R1_001 1.fastq", "m1_tumour_PCR1_S32_L001_R2_001 1.fastq",
              "m2_PCR2_S3_R1_001 (2).fastq.gz", "m2_PCR2_S3_R2_001 (2).fastq.gz",
              "SRR13075802_1.fastq.gz", "SRR13075803.fastq.gz")) file.create(file.path(d, f))
  p <- suppressMessages(pair_fastq_files(d))
  # INS-026: a lone _1 with no _2 anywhere in the folder, names unique: the _1 is removed
  expect_setequal(p$sample_name, c("m1_tumour_PCR1", "m2_PCR2", "SRR13075802", "SRR13075803"))
  expect_true(all(!is.na(p$file_r2[p$sample_name %in% c("m1_tumour_PCR1", "m2_PCR2")])))
  expect_true(all(is.na(p$file_r2[grepl("^SRR", p$sample_name)])))
  expect_message(pair_fastq_files(d), "copy suffixes")
})
