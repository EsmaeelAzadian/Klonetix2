# INS-025: step 1 (FASTQ folder -> raw count matrix) loses nothing silently.
# One test per item; each is the INS-024 part C case that showed the problem
# (design_review/INS-024/partC_cases.R). Governing rule: never drop, merge or rename a
# file on a guess; when the evidence is not conclusive keep the file, keep its full
# name, count it and say what was uncertain.

k25_clones <- function(n = 30, seed = 1) { set.seed(seed); random_barcodes(n, "SPLINTR", "GFP") }
k25_reads <- function(cl, seed) { force(cl); set.seed(seed); rep(cl, times = sample(40:80, length(cl), TRUE)) }

# one sample: writes R1 and R2 (Illumina names) and returns list(files, n)
k25_w <- function(dir, prefix, seed, r1 = 100, r2 = 100, gzip = TRUE, cl = k25_clones()) {
  rd <- k25_reads(cl, seed)
  f <- suppressMessages(write_barcode_fastq(rd, file.path(dir, prefix), r1_length = r1, r2_length = r2,
                                            seq_error = 0, short_frac = 0, gzip = gzip))
  list(files = f, n = length(rd))
}
k25_mv <- function(from, to) { dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE); file.rename(from, to) }

# run step 1 as the guide does (counts written, then read back from disk); collect messages
k25_run <- function(dir, ..., min_reads_sample = 1000, ref = TRUE) {
  out <- tempfile("k25out")
  msgs <- character(); warns <- character()
  grab <- function(expr) withCallingHandlers(expr,
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") },
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  grab(fastq_to_counts(dir, out, spec = "SPLINTR", ...))
  fa <- NULL
  if (ref) {
    cl <- k25_clones(); set.seed(99); dec <- setdiff(random_barcodes(100, "SPLINTR", "GFP"), cl)
    fa <- tempfile(fileext = ".fasta"); writeLines(paste0(">bc", seq_along(c(cl, dec)), "\n", c(cl, dec)), fa)
  }
  se <- grab(generate_count_matrix(out, reference = fa, options = klonetix_options(min_reads_sample = min_reads_sample)))
  list(se = se, m = SummarizedExperiment::assay(se, "counts"), msgs = paste(msgs, collapse = "\n"),
       warns = paste(warns, collapse = "\n"), out = out)
}

test_that("INS-025 item 6: sample names that look like numbers stay text (01, 02, 10)", {
  skip_if_no_starcode()
  d <- tempfile("num"); dir.create(d); n <- integer()
  for (k in c("01", "02", "10")) {
    a <- k25_w(d, paste0("t", k), 140 + as.integer(k)); file.remove(a$files[2])
    k25_mv(a$files[1], file.path(d, paste0(k, ".fastq.gz"))); n[k] <- a$n
  }
  r <- k25_run(d)
  expect_setequal(colnames(r$m), c("01", "02", "10"))
  expect_equal(unname(colSums(r$m)[c("01", "02", "10")]), unname(n[c("01", "02", "10")]))
  expect_setequal(sample_sheet_template(r$out)$sample_name, c("01", "02", "10"))
})

k25_rnd28 <- function(path, n, seed) {
  set.seed(seed)
  s <- vapply(seq_len(n), function(i) paste(sample(c("A", "C", "G", "T"), 28, TRUE), collapse = ""), "")
  con <- gzfile(path, "w"); writeLines(paste0("@SIM:", seq_len(n), "\n", s, "\n+\n", strrep("F", 28)), con); close(con)
}
k25_nreads <- function(f) Klonetix:::fastq_file_facts_cpp(normalizePath(f))$reads

test_that("INS-025 item 1: a 10x single-cell library stops, whichever anchor the long read carries", {
  # (a) cell barcode on R1 (28 bp), barcode read on R2 carrying the R2 anchor (the old check found this)
  # (b) cell barcode on R1, the long read carries the R1 anchor (a 10x lineage layout; the old check missed it)
  # (c) the same as (b) with the files the other way round
  for (v in c("a", "b", "c")) {
    d <- tempfile(paste0("sc", v)); dir.create(d)
    for (k in 1:2) {
      a <- k25_w(tempfile(), sprintf("cell%d_S%d", k, k), 20 + k, 100, 100)
      long <- if (v == "a") a$files[2] else a$files[1]
      n <- k25_nreads(long)
      cbf <- file.path(d, sprintf("cell%d_S%d_L001_%s_001.fastq.gz", k, k, if (v == "c") "R2" else "R1"))
      lgf <- file.path(d, sprintf("cell%d_S%d_L001_%s_001.fastq.gz", k, k, if (v == "c") "R1" else "R2"))
      k25_rnd28(cbf, n, k); file.copy(long, lgf)
    }
    expect_error(suppressMessages(fastq_to_counts(d, tempfile(), spec = "SPLINTR")), "10x single-cell barcode library")
  }
  # a bulk 28/90 run (barcode on the 90 bp R2) is not single-cell: 28 bp R1 there carries the R1 anchor
  d <- tempfile("bulk2890"); dir.create(d); a <- k25_w(d, "bulk_S1", 30, 28, 90)
  expect_no_error(suppressWarnings(suppressMessages(fastq_to_counts(d, tempfile(), spec = "SPLINTR"))))
})

test_that("INS-025 item 2: the window keeps >= 95% of every sample's reads, in both mixed-layout cases", {
  skip_if_no_starcode()
  # mixed_layouts: paired 150/150, R1-only 100, R2-only 100, R1-only 75 bp
  d <- tempfile("mixed"); dir.create(d); n <- c()
  a <- k25_w(d, "pe_S1", 51, 150, 150); n["pe"] <- a$n
  a <- k25_w(d, "se_S2", 52); file.remove(a$files[2]); n["se"] <- a$n
  a <- k25_w(d, "r2_S3", 53); file.remove(a$files[1]); n["r2"] <- a$n
  a <- k25_w(d, "partial_S4", 54, 75, 75); file.remove(a$files[2]); n["partial"] <- a$n
  r <- k25_run(d)
  expect_equal(unname(colSums(r$m)[names(n)]), unname(n))
  # mixed_layouts_minority: four 150/150 samples and one 75 bp R1-only sample
  d <- tempfile("minority"); dir.create(d); n <- c()
  for (k in 1:4) { a <- k25_w(d, sprintf("pe%d_S%d", k, k), 700 + k, 150, 150); n[sprintf("pe%d", k)] <- a$n }
  a <- k25_w(d, "se75_S5", 705, 75, 75); file.remove(a$files[2]); n["se75"] <- a$n
  r <- k25_run(d)
  expect_equal(unname(colSums(r$m)[names(n)]), unname(n))
  expect_match(r$msgs, "keeps >= 95% of the reads of every sample")
})

test_that("INS-025 item 3: a file with reads in both orientations counts all of them (3,755 reads)", {
  skip_if_no_starcode()
  d <- tempfile("orient"); dir.create(d)
  a <- k25_w(d, "f_S1", 74, gzip = FALSE); b <- k25_w(d, "r_S2", 75, gzip = FALSE)
  x <- c(readLines(a$files[1]), readLines(b$files[2]))
  file.remove(c(a$files, b$files)); writeLines(x, file.path(d, "s_S1_R1_001.fastq"))
  r <- k25_run(d)
  expect_equal(a$n + b$n, 3755L)
  expect_equal(unname(colSums(r$m)["s"]), 3755)
  expect_match(r$msgs, "single file, 100 bp, reads in both orientations .*all are counted")
  expect_false(grepl("other way round", r$msgs))
})

test_that("INS-025 item 4: FASTQ at the top and in a sub-folder are all counted, and the sub-folder is named", {
  skip_if_no_starcode()
  d <- tempfile("nest"); dir.create(d)
  a <- k25_w(d, "top_S1", 113); b <- k25_w(file.path(d, "more"), "sub_S2", 114)
  r <- k25_run(d)
  expect_equal(unname(colSums(r$m)[c("top", "sub")]), c(a$n, b$n))
  expect_match(r$msgs, "also in sub-folders and are counted too: more \\(2 files\\)")
  expect_equal(nrow(pair_fastq_files(d, recursive = FALSE)), 1L)
})

test_that("INS-025 item 5: _1/_2 and _S<n> are part of the name unless the files prove otherwise", {
  skip_if_no_starcode()
  # Mouse_1 + Mouse_2: two single-end mice; Mouse_2 also holds reads without a barcode
  d <- tempfile("mouse"); dir.create(d)
  a <- k25_w(d, "t1", 135); file.remove(a$files[2]); k25_mv(a$files[1], file.path(d, "Mouse_1.fastq.gz"))
  b <- k25_w(d, "t2", 136, gzip = FALSE); file.remove(b$files[2])
  x <- readLines(b$files[1]); file.remove(b$files[1]); set.seed(5)
  junk <- unlist(lapply(seq_len(3 * b$n), function(i) c(sprintf("@junk%d", i),
                 paste(sample(c("A", "C", "G", "T"), 100, TRUE), collapse = ""), "+", strrep("I", 100))))
  con <- gzfile(file.path(d, "Mouse_2.fastq.gz"), "w"); writeLines(c(x, junk), con); close(con)
  r <- k25_run(d)
  expect_setequal(colnames(r$m), c("Mouse_1", "Mouse_2"))
  expect_equal(unname(colSums(r$m)[c("Mouse_1", "Mouse_2")]), c(a$n, b$n))
  expect_match(r$msgs, sprintf("Mouse_2.fastq.gz: %s of .* reads .*no barcode anchor %s", format(3 * b$n, big.mark = ","), format(3 * b$n, big.mark = ",")))   # its junk reads are named, with the number
  # Ctrl_1 + Treat_2
  d <- tempfile("ct"); dir.create(d)
  a <- k25_w(d, "t1", 711); file.remove(a$files[2]); k25_mv(a$files[1], file.path(d, "Ctrl_1.fastq.gz"))
  b <- k25_w(d, "t2", 712); file.remove(b$files[2]); k25_mv(b$files[1], file.path(d, "Treat_2.fastq.gz"))
  r <- k25_run(d)
  expect_setequal(colnames(r$m), c("Ctrl_1", "Treat_2"))
  expect_equal(unname(colSums(r$m)[c("Ctrl_1", "Treat_2")]), c(a$n, b$n))
  expect_false(grepl("other way round", r$msgs))
  # Patient_S1 + Patient_S2
  d <- tempfile("pat"); dir.create(d); n <- c()
  for (k in 1:2) { a <- k25_w(d, paste0("t", k), 150 + k); file.remove(a$files[2])
    k25_mv(a$files[1], file.path(d, sprintf("Patient_S%d.fastq.gz", k))); n[sprintf("Patient_S%d", k)] <- a$n }
  r <- k25_run(d)
  expect_setequal(colnames(r$m), names(n))
  expect_equal(unname(colSums(r$m)[names(n)]), unname(n))
  expect_false(grepl("added together", r$warns))
  # a real SRA pair (_1/_2 with the same reads and IDs) is still one paired sample
  d <- tempfile("sra"); dir.create(d); a <- k25_w(d, "x", 160)
  k25_mv(a$files[1], file.path(d, "SRR1_1.fastq.gz")); k25_mv(a$files[2], file.path(d, "SRR1_2.fastq.gz"))
  r <- k25_run(d)
  expect_equal(colnames(r$m), "SRR1"); expect_equal(unname(colSums(r$m)), a$n)
})

test_that("INS-025 item 7: Undetermined count, anchor-less wording, missing-R2 hint, too few reads", {
  skip_if_no_starcode()
  # old table path: Undetermined reads are counted out loud
  st <- data.table::data.table(file_index = 0:1, file_name = c("S_A_R1_001.fastq.gz", "Undetermined_S0_R1_001.fastq.gz"))
  raw <- data.table::data.table(file_index = c(0L, 1L), count = c(10L, 7L), barcode_sequence = c("ACGT", "TTTT"))
  expect_message(Klonetix:::.standardise_counts(raw, st), "Undetermined dropped: 7 reads")
  # BOTH mode with one read carrying no anchor: the words say so instead of a coverage figure
  w <- Klonetix:::.layout_words("BOTH", c(len = 100), c(len = 30), 60, 0, 60, 40, FALSE, NA)
  expect_match(w, "R1 holds the whole barcode; R2 carries no barcode anchor")
  # 28 bp R1 files without their R2 files
  d <- tempfile("r1only28"); dir.create(d)
  for (k in 1:2) { a <- k25_w(d, sprintf("m%d_S%d", k, k), 500 + k, 28, 90); file.remove(a$files[2]) }
  msgs <- character()
  try(withCallingHandlers(fastq_to_counts(d, tempfile(), spec = "SPLINTR"),
      message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") },
      warning = function(w) invokeRestart("muffleWarning")), silent = TRUE)
  expect_match(paste(msgs, collapse = "\n"), "the barcode would be on R2: are the R2 files in the folder\\?")
  # 30 reads: too few to tell the layout
  d <- tempfile("few"); dir.create(d)
  rd <- k25_clones()[1:30]
  suppressMessages(write_barcode_fastq(rd, file.path(d, "tiny_S1"), seq_error = 0, short_frac = 0))
  msgs <- character()
  withCallingHandlers(fastq_to_counts(d, tempfile(), spec = "SPLINTR"),
      message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_match(paste(msgs, collapse = "\n"), "too few reads to tell the layout \\(30 reads\\)")
})

test_that("INS-025: every file that loses reads is named with the number, and listed in reads_not_counted.tsv", {
  d <- tempfile("loss"); dir.create(d)
  a <- k25_w(d, "good_S1", 1); file.remove(a$files[2])
  b <- k25_w(d, "junk_S2", 2, gzip = FALSE); file.remove(b$files[2])
  x <- readLines(b$files[1]); set.seed(3)
  junk <- unlist(lapply(1:500, function(i) c(sprintf("@j%d", i), paste(sample(c("A", "C", "G", "T"), 100, TRUE), collapse = ""), "+", strrep("I", 100))))
  writeLines(c(x, junk), b$files[1])
  out <- tempfile(); msgs <- character()
  withCallingHandlers(fastq_to_counts(d, out, spec = "SPLINTR"),
      message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_match(paste(msgs, collapse = "\n"), "junk_S2_R1_001.fastq: 500 of 2,.* reads \\(.*\\): no barcode anchor 500")
  nc <- data.table::fread(file.path(out, "reads_not_counted.tsv"))
  expect_equal(nc$not_counted[nc$sample_name == "junk"], 500)
  expect_equal(nc$not_counted[nc$sample_name == "good"], 0)
})

test_that("INS-026: a trailing _1 is removed only with no _2 in the folder and unique names", {
  mk <- function(fs) { d <- tempfile("one"); dir.create(d)
    for (i in seq_along(fs)) { con <- gzfile(file.path(d, fs[i]), "w")   # file i holds i reads: no two are a pair
      writeLines(rep(c("@SIM:1", "ACGT", "+", "IIII"), i), con); close(con) }
    d }
  # GSE161662: every file is SRR..._1, no _2 anywhere -> SRR...
  expect_message(p <- pair_fastq_files(mk(c("SRR13075801_1.fastq.gz", "SRR13075802_1.fastq.gz", "SRR13075803_1.fastq.gz"))),
                 "Removed the trailing _1 from 3")
  expect_setequal(p$sample_name, c("SRR13075801", "SRR13075802", "SRR13075803"))
  # Mouse_1 + Mouse_2 (different reads): a _2 exists -> full names
  p <- suppressMessages(pair_fastq_files(mk(c("Mouse_1.fastq.gz", "Mouse_2.fq.gz"))))
  expect_setequal(p$sample_name, c("Mouse_1", "Mouse_2"))
  # Ctrl_1 + Treat_2: a _2 exists -> full names
  p <- suppressMessages(pair_fastq_files(mk(c("Ctrl_1.fastq.gz", "Treat_2.fastq.gz"))))
  expect_setequal(p$sample_name, c("Ctrl_1", "Treat_2"))
  # A_1 next to A: removing _1 would make two samples called A -> kept
  expect_message(p <- pair_fastq_files(mk(c("A_1.fastq.gz", "A.fastq.gz"))), "Kept the trailing _1")
  expect_setequal(p$sample_name, c("A_1", "A"))
})
