# INS-030: step 1 finished. The reference check (report, never merge), the short
# signature with klonetix_options(), the deprecated aliases, min_reads_sample flags
# instead of removing, and plain messages where a window is longer than the reads.

k30_ref <- function() {
  set.seed(30)
  r <- random_barcodes(6, "SPLINTR", "GFP")
  twin <- r[1]; p <- 25; substr(twin, p, p) <- if (substr(twin, p, p) == "A") "C" else "A"
  near <- r[2]; substr(near, p, p) <- if (substr(near, p, p) == "A") "C" else "A"
  list(seq = c(r, twin, near), name = c(paste0("R", 1:6), "R1_copy", "R2_near"))
}

# R1_copy is a 1-base copy of R1 with 0.1% of its reads in every sample (an error copy
# in the reference list); R2_near is 1 base from R2 with 30% of its reads (a real pair).
k30_counts <- function() {
  r <- k30_ref()
  big <- c(20000, 15000, 9000, 8000, 7000, 6000)
  rows <- list()
  for (s in c("A_PCR1", "B_PCR1", "C_PCR1")) {
    rows[[s]] <- data.frame(sample_name = s, barcode_sequence = r$seq,
                            count = as.integer(c(big, 20, 1800)), end = "full", length = 60L, FP = "GFP")
  }
  rows$low <- data.frame(sample_name = "D_PCR1", barcode_sequence = r$seq[1:3], count = 100L,
                         end = "full", length = 60L, FP = "GFP")
  df <- do.call(rbind, rows); rownames(df) <- NULL
  attr(df, "spec") <- "SPLINTR"
  fa <- tempfile(fileext = ".fasta"); writeLines(paste0(">", r$name, "\n", r$seq), fa)
  list(df = df, fa = fa, ref = r)
}

test_that("INS-030 A: the reference check names error copies and merges nothing", {
  k <- k30_counts()
  msgs <- character()
  se <- withCallingHandlers(generate_count_matrix(k$df, reference = k$fa, starcode = FALSE),
          message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") },
          warning = function(w) invokeRestart("muffleWarning"))
  msgs <- paste(msgs, collapse = "\n")
  # both entries of both pairs are still rows: nothing merged
  expect_true(all(k$ref$seq %in% rownames(se)))
  rc <- S4Vectors::metadata(se)$reference_check
  expect_equal(nrow(rc), 2L)
  sus <- rc[rc$looks_like_error_copy, ]
  expect_equal(sus$entry_large, "R1"); expect_equal(sus$entry_small, "R1_copy")
  expect_true(rc$passes_satellite_test[rc$entry_small == "R1_copy"])
  expect_false(any(rc$looks_like_error_copy[rc$entry_small == "R2_near"]))
  expect_match(msgs, "Klonetix has NOT merged them")
  expect_true(file.exists(S4Vectors::metadata(se)$params$reference_check_file))
  # the one line printed for each pair does merge it, when the user decides to
  se0 <- se
  eval(parse(text = sus$merge_call))          # the printed line assigns se
  se2 <- se; se <- se0
  expect_equal(nrow(se2), nrow(se) - 1L)
  m <- SummarizedExperiment::assay(se); m2 <- SummarizedExperiment::assay(se2)
  expect_equal(unname(m2[k$ref$seq[1], ]), unname(m[k$ref$seq[1], ] + m[k$ref$seq[7], ]))
  expect_equal(S4Vectors::metadata(se2)$merged_barcodes$from, k$ref$seq[7])
})

test_that("INS-030 B: the signature is the short one", {
  expect_equal(names(formals(generate_count_matrix)),
               c("counts", "reference", "barcode_length", "starcode", "starcode_distance", "starcode_ratio", "options", "..."))
  expect_equal(names(formals(fastq_to_counts)), c("fastq_folder", "output_dir", "spec", "options", "..."))
  expect_equal(formals(generate_count_matrix)$barcode_length, "auto")
  expect_equal(formals(generate_count_matrix)$starcode_distance, "auto")
  expect_s3_class(klonetix_options(), "klonetix_options")
  expect_error(klonetix_options(accept_rule = "nope"))
})

test_that("INS-030 B: samples below min_reads_sample are kept and flagged, not removed", {
  k <- k30_counts()
  msgs <- character()
  se <- withCallingHandlers(generate_count_matrix(k$df, reference = k$fa, starcode = FALSE),
          message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") },
          warning = function(w) invokeRestart("muffleWarning"))
  expect_true("D_PCR1" %in% colnames(se))
  expect_equal(colnames(se)[se$low_reads], "D_PCR1")
  expect_match(paste(msgs, collapse = "\n"), "kept, and marked as few reads: D_PCR1")
})

test_that("INS-030 B: old names still work for one version, with a warning, and give the same object", {
  k <- k30_counts()
  q <- function(e) suppressMessages(e)
  new <- q(suppressWarnings(generate_count_matrix(k$df, reference = k$fa, starcode = FALSE,
                                                  options = klonetix_options(min_reads_sample = 10))))
  w <- character()
  old <- withCallingHandlers(q(generate_count_matrix(Counts_file = k$df, reference = k$fa, use_starcode = FALSE,
                                                     min_reads_sample = 10)),
                             warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_equal(sum(grepl("deprecated", w)), 3L)   # Counts_file, use_starcode, min_reads_sample
  expect_identical(SummarizedExperiment::assay(old), SummarizedExperiment::assay(new))
  # a removed argument given its old default is accepted with a warning; another value stops
  expect_warning(q(generate_count_matrix(k$df, reference = k$fa, starcode = FALSE,
                                         starcode_algorithm = "message_passing")), "removed")
  expect_error(q(generate_count_matrix(k$df, reference = k$fa, starcode_algorithm = "spheres")), "cannot be set|removed")
  expect_error(q(generate_count_matrix(k$df, sample_sheet = data.frame())), "add_sample_sheet")
  expect_error(q(generate_count_matrix(k$df, no_such_argument = 1)), "unused argument")
})

test_that("INS-030 B: the spec is read, never guessed", {
  k <- k30_counts()
  df <- k$df; attr(df, "spec") <- NULL
  expect_error(suppressMessages(generate_count_matrix(df, reference = k$fa)), "spec")
})

test_that("INS-030 B: a window longer than the reads gets a plain message", {
  k <- k30_counts()
  df <- k$df; df$length <- 44L; df$barcode_sequence <- substr(df$barcode_sequence, 1, 44)
  err <- tryCatch(suppressMessages(generate_count_matrix(df, barcode_length = 50)), error = conditionMessage)
  expect_match(err, "barcode_length = 50 is longer than most of the barcode reads")
  expect_match(err, "at most 44")
  expect_no_match(err, "fewer than 1000 assigned reads")
})

test_that("INS-030 B: threads are decided and printed", {
  withr::local_envvar(SLURM_CPUS_PER_TASK = "7")
  expect_equal(Klonetix:::.auto_threads(NULL)$n, 7L)
  expect_equal(Klonetix:::.auto_threads(3)$n, 3L)
})

test_that("INS-030 B: add_sample_sheet gives what sample_sheet = gave", {
  k <- k30_counts()
  se <- suppressWarnings(suppressMessages(generate_count_matrix(k$df, reference = k$fa, starcode = FALSE)))
  sh <- data.frame(sample_name = colnames(se), sample = c("a", "b", "c", "d"), day = c(1, 2, 3, 4))
  se2 <- add_sample_sheet(se, sh)
  expect_equal(se2$day, c(1, 2, 3, 4))
  expect_true("low_reads" %in% names(SummarizedExperiment::colData(se2)))
})
