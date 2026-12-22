k33_se <- function() {
  set.seed(33)
  g <- random_barcodes(30, "SPLINTR", "GFP"); r <- random_barcodes(4, "SPLINTR", "mCh")
  one <- function(s, n, fp = "GFP", bc = g) data.frame(sample_name = s, barcode_sequence = bc, count = as.integer(n),
                                                       end = "full", length = 60L, FP = fp)
  df <- rbind(one("SRR1", 2000), one("SRR2", 2100),
              one("SRR3", 2000), one("SRR4", 1900), one("SRR4", 3000, "mCh", r),
              one("SRR5", 5, bc = g[1:3]))
  attr(df, "spec") <- "SPLINTR"
  fa <- tempfile(fileext = ".fasta")
  writeLines(paste0(">GFP_Barcode_", seq_along(g), "\n", g), fa)
  suppressWarnings(suppressMessages(generate_count_matrix(df, reference = fa, starcode = FALSE)))
}

k33_sheet <- function() {
  f <- tempfile(fileext = ".csv")
  writeLines(c("sample_name,sample,replicate,unit,group,tissue,time",
               "SRR1,m1_BM,PCR1,m1,A,BM,",
               "SRR2, m1_BM ,PCR2,m1,A,BM,",
               "SRR3,m2_BM,PCR1,m2,B,BM,",
               "SRR4,m2_BM,PCR2,m2,B,BM,",
               "SRR5,ctrl,,,,,"), f)
  f
}

test_that("INS-033 A1: sample_sheet_template lists a FASTQ folder, sample and replicate left to fill", {
  d <- tempfile("fq"); dir.create(d)
  for (f in c("SRR11_1.fastq.gz", "SRR12_1.fastq.gz", "M1_BM_PCR1_S1_R1_001.fastq.gz",
              "M1_BM_PCR2_S2_R1_001.fastq.gz")) file.create(file.path(d, f))
  ss <- suppressMessages(sample_sheet_template(d))
  expect_equal(names(ss), c("sample_name", "sample", "replicate"))   # INS-034: no unit/group/time
  expect_equal(ss$sample[ss$sample_name == "SRR11"], "")          # nothing to go on: left to the user
  expect_equal(ss$replicate[ss$sample_name == "M1_BM_PCR2"], "PCR2")
})

test_that("INS-034 C: labels add empty columns; fastq_files only when a row has several files", {
  d <- tempfile("fq"); dir.create(d)
  for (f in c("A_PCR1_R1_001.fastq.gz", "A_PCR2_R1_001.fastq.gz")) file.create(file.path(d, f))
  ss <- suppressMessages(sample_sheet_template(d, labels = c("strain", "tissue")))
  expect_equal(names(ss), c("sample_name", "sample", "replicate", "strain", "tissue"))
  expect_true(all(ss$strain == ""))
  expect_message(sample_sheet_template(d, labels = "strain"), "then strain")
  d2 <- tempfile("fq"); dir.create(d2)
  for (f in c("B_S1_L001_R1_001.fastq.gz", "B_S1_L002_R1_001.fastq.gz")) file.create(file.path(d2, f))
  ss2 <- suppressMessages(sample_sheet_template(d2))
  if (nrow(ss2) == 1) expect_true("fastq_files" %in% names(ss2))
})

test_that("INS-033 A1: read_sample_sheet trims, empties become NA, and bad sheets stop plainly", {
  ss <- suppressMessages(read_sample_sheet(k33_sheet()))
  expect_equal(ss$sample[2], "m1_BM")                  # spaces removed
  expect_true(is.na(ss$replicate[5]))
  expect_false("time" %in% names(ss))                   # an empty column is dropped
  bad <- tempfile(fileext = ".csv"); writeLines(c("sample_name,sample", "a,x", "a,y"), bad)
  expect_error(read_sample_sheet(bad), "appear twice")
  bad2 <- tempfile(fileext = ".csv"); writeLines(c("name,sample", "a,x"), bad2)
  expect_error(read_sample_sheet(bad2), "needs a 'sample_name' column")
})

test_that("INS-033 A2: qc_summary is in the package, plain words, nothing removed", {
  se <- suppressMessages(add_sample_sheet(k33_se(), k33_sheet()))
  qs <- suppressMessages(qc_summary(se))
  expect_s3_class(qs, "klonetix_qc_summary")
  expect_equal(nrow(qs$table), ncol(se))                         # nothing removed
  expect_s3_class(qs$plot, "ggplot")
  expect_true(all(c("sample", "status", "verdict") %in% names(qs$table)))
  expect_equal(qs$table$status[qs$table$sample == "ctrl"], "few reads")
  v <- qs$table$verdict[qs$table$sample == "m2_BM_PCR2"]
  expect_match(v, "mCherry library")
  expect_match(v, "[0-9]+%")                                     # the number is in the verdict
  expect_true("replicate agreement" %in% names(qs$table))
  internal <- c("ref_exact", "ref_unique", "starcode_merged", "de_novo", "other_FP", "failed_pattern",
                "not_in_reference", "in_reference", "low_reads", "mCh ")
  txt <- c(names(qs$table), unlist(qs$table[vapply(qs$table, is.character, TRUE)]), qs$notes,
           as.character(qs$plot_data$what))
  for (w in internal) expect_false(any(grepl(w, txt, fixed = TRUE)), info = w)
  out <- utils::capture.output(print(qs))
  expect_true(any(grepl("Samples flagged", out)))
  # without replicates the columns go and one line says why
  se1 <- k33_se()
  se1$replicate <- NA
  qs1 <- suppressMessages(qc_summary(se1))
  expect_false("replicate agreement" %in% names(qs1$table))
  expect_true(any(grepl("No PCR replicates", qs1$notes)))
})

test_that("INS-033 A3/A5: normalize_counts is quiet; plot_diversity leaves out rows with no group in one line", {
  se <- k33_se()
  expect_silent(normalize_counts(se))
  se <- suppressMessages(add_sample_sheet(se, k33_sheet()))
  div <- suppressMessages(clonal_diversity(se[, se$sample != "ctrl"], min_depth = 10, n_boot = 2))
  div$group <- c(NA, NA, "A", "A", "B", "B")[seq_len(nrow(div))]
  msgs <- character()
  p <- withCallingHandlers(plot_diversity(div, x = "group"),
                           message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") },
                           warning = function(w) stop("plot_diversity warned: ", conditionMessage(w)))
  expect_length(msgs, 1)
  expect_match(msgs, "^Not shown \\(no group\\)")
  expect_false(anyNA(p$data$group))
})
