test_that("a barcode that differs from one reference entry by a base is assigned to it", {
  skip_if_no_starcode()
  set.seed(3)
  ref_seq <- random_barcodes(2000)
  ref <- data.table::data.table(ref_name = paste0("R", seq_along(ref_seq)), ref_seq = ref_seq)
  v <- ref_seq[5]; substr(v, 30, 30) <- if (substr(v, 30, 30) == "A") "C" else "A"   # variant of R5, no parent read
  frag <- data.table::data.table(sample_name = rep(c("s1", "s2"), each = 3),
                                 seq = rep(c(ref_seq[1], ref_seq[2], v), 2), end = "full", FP = "GFP",
                                 count = rep(c(500L, 300L, 400L), 2))
  res <- Klonetix:::.assign_barcodes(frag, ref, L = 60, starcode_distance = 2)
  f <- res$fragments
  expect_equal(f[seq == v, type], "ref_mismatch")
  expect_equal(f[seq == v, ref_name], "R5")
  expect_equal(f[seq == ref_seq[1], type], "ref_exact")
})

test_that("a reference barcode seen only through mismatched reads is flagged, not dropped", {
  # Since 0.5.0 (INS-009 Part B) read count alone never removes a barcode. The weak
  # evidence this case is about -- a reference entry seen only through reads that do not
  # match it exactly, on 2 reads in 1 sample -- is now reported rather than deleted, so
  # the test pins BOTH rules: the barcode survives under "structure" carrying the
  # low_support flag, and still disappears under "read_count", which exists so that
  # analyses done before the change can be reproduced.
  skip_if_no_starcode()
  set.seed(4)
  ref_seq <- random_barcodes(2000)
  ref <- data.table::data.table(ref_name = paste0("R", seq_along(ref_seq)), ref_seq = ref_seq)
  v <- ref_seq[5]; substr(v, 30, 30) <- if (substr(v, 30, 30) == "A") "C" else "A"   # 1 base from R5, never seen exactly
  frag <- data.table::data.table(sample_name = c("s1", "s1", "s2", "s1"), seq = c(ref_seq[1], ref_seq[2], ref_seq[1], v),
                                 end = "full", FP = "GFP", count = c(500L, 300L, 450L, 2L))
  kept <- function(res) unique(res$long$barcode_id[res$long$type != "dropped"])

  structure_rule <- Klonetix:::.assign_barcodes(
    frag, ref, L = 60, starcode_distance = 2, accept_rule = "structure",
    min_reads_denovo = 10, min_samples_denovo = 2)
  expect_true(ref_seq[5] %in% kept(structure_rule))
  # kept, and the weak evidence is recorded rather than thrown away (the low_support flag
  # that also recorded it was removed in 0.7.0: nothing read it)
  expect_true(ref_seq[5] %in% structure_rule$only_mismatch)

  old_rule <- Klonetix:::.assign_barcodes(
    frag, ref, L = 60, starcode_distance = 2, accept_rule = "read_count",
    min_reads_denovo = 10, min_samples_denovo = 2)
  expect_false(ref_seq[5] %in% kept(old_rule))

  loose <- Klonetix:::.assign_barcodes(
    frag, ref, L = 60, starcode_distance = 2, accept_rule = "read_count",
    min_reads_denovo = 1, min_samples_denovo = 1)
  expect_true(ref_seq[5] %in% kept(loose))
  expect_true(ref_seq[1] %in% kept(old_rule))
})

test_that("near-reference search ignores ambiguous and distant matches", {
  refw <- c("AAAAACCCCCGGGGGTTTTT", "AAAAACCCCCGGGGGTTTTA", "CCCCCAAAAAGGGGGTTTTT", "CCCCCAAAAAGGGGGTTTTT")
  ref <- data.table::data.table(ref_name = paste0("R", 1:4), ref_seq = refw)
  q <- c("AAAAACCCCCGGGGGTTTTG",   # 1 mismatch from R1 and R2: ambiguous
         "CCCCCAAAAAGGGGGTTTTA",   # 1 mismatch from R3/R4, whose windows are identical: ambiguous
         "GGGGGGGGGGGGGGGGGGGG",   # far from everything
         "ACAAACCCCCGGGGGTTTTT")   # 1 mismatch from R1 only? (R2 is 2 away) -> R1
  out <- Klonetix:::.near_reference(q, refw, ref, d = 2)
  expect_equal(out$query, "ACAAACCCCCGGGGGTTTTT")
  expect_equal(out$ref_name, "R1")
})

test_that("reads breaking the library pattern at a position or two are kept", {
  skip_if_no_starcode()
  d <- tempfile("patmm"); dir.create(d)
  bc <- random_barcodes(50)
  v <- bc[1]; p <- 4    # GFP pattern position 4 is W: put an S there
  substr(v, p, p) <- "G"
  reads <- c(rep(bc, each = 20), rep(v, 300))
  write_barcode_fastq(reads, file.path(d, "A_PCR1_S1_L001"), seq_error = 0, short_frac = 0)
  cnt <- suppressMessages(fastq_to_counts(d, file.path(d, "out"), spec = "SPLINTR"))
  expect_true(v %in% cnt$barcode_sequence)
  st <- attr(cnt, "stats")
  expect_equal(st$kept_pattern_mismatch, 300)
  strict <- read_barcode_spec("SPLINTR"); strict$barcode$pattern_mismatches <- 0
  cnt0 <- suppressMessages(fastq_to_counts(d, file.path(d, "out0"), spec = strict))
  expect_false(v %in% cnt0$barcode_sequence)
})

test_that("generate_count_matrix accepts the extraction folder", {
  skip_if_no_starcode()
  d <- tempfile("fold"); dir.create(d)
  reads <- rep(random_barcodes(30), each = 50)
  for (s in c("A_PCR1_S1", "B_PCR1_S2")) write_barcode_fastq(reads, file.path(d, s), seq_error = 0, short_frac = 0)
  suppressMessages(fastq_to_counts(d, file.path(d, "out")))
  se <- suppressMessages(generate_count_matrix(file.path(d, "out"), options = klonetix_options(min_reads_sample = 10)))
  expect_equal(ncol(se), 2)
  expect_error(generate_count_matrix(file.path(d, "out", "SPLINTR_counts.tsv")), "Did you mean")
})

test_that("read_counts imports wide, long, per-sample-folder and old Klonetix tables", {
  w <- data.frame(V1 = 1:3, seq = c("AAAC", "GGTT", "CCAA"), A_PCR1 = c(10L, 3L, 0L), A_PCR2 = c(8L, 0L, 1L))
  se <- suppressMessages(read_counts(w))
  expect_equal(dim(se), c(3L, 2L)); expect_equal(se$sample, c("A", "A")); expect_equal(se$replicate, c("PCR1", "PCR2"))
  f <- tempfile(fileext = ".csv"); data.table::fwrite(w, f)
  expect_equal(SummarizedExperiment::assay(suppressMessages(read_counts(f))), SummarizedExperiment::assay(se))
  long <- data.frame(sample_name = c("x", "x", "y"), barcode = c("AAAC", "GGTT", "AAAC"), count = c(5, 2, 7))
  expect_equal(SummarizedExperiment::assay(suppressMessages(read_counts(long)))["AAAC", "y"], 7)
  d <- tempfile("geo"); dir.create(d)
  data.table::fwrite(data.table::data.table(c("BC_1", "BC_2"), c(100L, 5L)), file.path(d, "GSM1_M1-BM-PCR1_S3_R1_001_rawcounts.txt.gz"), sep = "\t", col.names = FALSE)
  data.table::fwrite(data.table::data.table(c("BC_1", "BC_3"), c(90L, 4L)), file.path(d, "GSM2_M1-BM-PCR2_S4_R1_001_rawcounts.txt.gz"), sep = "\t", col.names = FALSE)
  g <- suppressMessages(read_counts(d))
  expect_setequal(colnames(g), c("M1-BM-PCR1", "M1-BM-PCR2")); expect_equal(unique(g$sample), "M1-BM")
  old <- data.frame(c(0, 0, 1), c(0, 1, 0), c(50, 20, 30), c(.7, .3, 1), c("AAAC", "GGTT", "AAAC"), "GFP")
  o <- suppressMessages(read_counts(old, file_map = data.frame(file_index = 0:1, sample_name = c("s_PCR1", "s_PCR2"))))
  expect_equal(colnames(o), c("s_PCR1", "s_PCR2"))
  expect_warning(suppressMessages(read_counts(data.frame(barcode = c("A", "C"), s = c(1.5, 2)))), "whole numbers")
})

test_that("error copies of a large clone (satellites) are merged into it, distinct clones are not", {
  skip_if_no_starcode()
  set.seed(7)
  bc <- random_barcodes(3)
  big <- bc[1]
  mut <- function(s, pos) { for (p in pos) substr(s, p, p) <- if (substr(s, p, p) == "C") "G" else "C"; s }
  sat <- mut(big, c(51, 54, 56, 58, 60))           # 5 errors at the read end, 1/5000 of the parent
  near <- mut(big, c(3, 9, 15, 21, 27, 33))        # 6 differences but its own clone: 10% in sample s2
  frag <- data.table::data.table(sample_name = rep(c("s1", "s2"), each = 4),
                                 seq = rep(c(big, sat, near, bc[2]), 2), end = "full", FP = "GFP",
                                 count = c(1e6, 200, 50, 5000,  1e6, 200, 1e5, 5000))
  res <- Klonetix:::.assign_barcodes(frag, ref = NULL, L = 60, starcode_distance = 2)
  f <- res$fragments
  expect_equal(f[seq == sat, type], "satellite_merged")
  expect_equal(f[seq == sat, barcode_id], big)
  expect_equal(f[seq == near, type], "de_novo")
  expect_equal(res$n_satellites, 1L)
  off <- Klonetix:::.assign_barcodes(frag, ref = NULL, L = 60, starcode_distance = 2, satellite_ratio = 0)
  expect_equal(off$fragments[seq == sat, type], "de_novo")
  expect_equal(Klonetix:::nearest_parent_cpp(c("AACC", "GGGG"), c("AACC", "AACG", "TTTT"), c(3L, 3L), 1L)$parent,
               c(2L, NA_integer_))
})

test_that("bulk counting refuses a 10x single-cell barcode layout", {
  spec <- read_barcode_spec("SPLINTR")
  set.seed(1); rnd <- function(k) paste(sample(c("A", "C", "G", "T"), k, TRUE), collapse = "")
  wfq <- function(path, seqs) writeLines(paste0("@r", seq_along(seqs), "\n", seqs, "\n+\n",
                                                strrep("F", nchar(seqs))), gzfile(path))
  d <- tempfile(); dir.create(d)
  bc <- replicate(200, rnd(60))
  r2 <- paste0(spec$reads$R2$anchor, substr(vapply(bc, function(x) chartr("ACGT", "TGCA",
              paste(rev(strsplit(x, "")[[1]]), collapse = "")), ""), 1, 60))
  # bulk: R1 = stagger + anchor + barcode; 10x: R1 = 16 bp cell barcode + 12 bp UMI
  wfq(file.path(d, "bulk_S1_R1_001.fastq.gz"), paste0("AC", spec$reads$R1$anchor, bc))
  wfq(file.path(d, "bulk_S1_R2_001.fastq.gz"), r2)
  wfq(file.path(d, "sc_S2_R1_001.fastq.gz"), replicate(200, rnd(28)))
  wfq(file.path(d, "sc_S2_R2_001.fastq.gz"), r2)
  fm <- pair_fastq_files(d)
  sc <- Klonetix:::.single_cell_rows(fm, Klonetix:::.sniff_rows(fm, spec))   # INS-025: replaces .single_cell_layout
  expect_equal(sc[fm$sample_name == "bulk"], FALSE)
  expect_equal(sc[fm$sample_name == "sc"], TRUE)
  expect_error(fastq_to_counts(d, tempfile()), "single-cell barcode library")
})

test_that("unreadable inputs are refused by name, not by a cryptic error", {
  w <- file.path(tempdir(), paste0("inchk", as.integer(runif(1, 1e5, 1e6))))
  dir.create(file.path(w, "fq"), recursive = TRUE)
  fq <- list.files(system.file("", package = "Klonetix"), pattern = "fastq", full.names = TRUE)
  file.create(file.path(w, "fq", "S1_S1_L001_R1_001.fastq.gz"))          # 0 bytes
  writeLines("not a fastq", file.path(w, "fq", "S2_S2_L001_R1_001.fastq"))
  expect_error(fastq_to_counts(file.path(w, "fq"), file.path(w, "out"), spec = "SPLINTR", options = klonetix_options(threads = 1)),
               "cannot be read")
  file.create(file.path(w, "empty.fasta"))
  expect_error(prepare_reference(file.path(w, "empty.fasta")), "is empty")
  writeLines(c("ACGTACGTACGT", "ACGTACGTACGA"), file.path(w, "noheader.fasta"))
  expect_error(prepare_reference(file.path(w, "noheader.fasta")), "No FASTA header")
  expect_error(prepare_reference("/no/such/library.fasta.gz"), "not found")
  # a bare sequence is still accepted as a sequence, not mistaken for a path
  expect_s3_class(prepare_reference(c(bc1 = "ACGTACGTACGT")), "klonetix_reference")
  unlink(w, recursive = TRUE)
})

.td_se <- function(n_per, dominated = TRUE, seed = 1) {
  set.seed(seed)
  mice <- c(paste0("C", seq_len(n_per)), paste0("T", seq_len(n_per)))
  cols <- unlist(lapply(mice, function(m) paste0(m, "_", c("t1", "t2"))))   # 2 samples per subject
  m <- sapply(cols, function(cn) {
    treated <- grepl("^T", sub("_.*", "", cn))
    p <- if (treated && dominated) c(rep(300, 3), rep(1, 197)) else rep(5, 200)
    stats::rmultinom(1, 20000, p / sum(p))[, 1]
  })
  rownames(m) <- paste0("bc", seq_len(nrow(m)))
  se <- SummarizedExperiment::SummarizedExperiment(
    list(counts = m),
    colData = S4Vectors::DataFrame(sample_name = cols, mouse = sub("_.*", "", cols),
                                   grp = ifelse(grepl("^T", sub("_.*", "", cols)), "treated", "control")))
  set_design(se, subject = "mouse", group = "grp")
}
