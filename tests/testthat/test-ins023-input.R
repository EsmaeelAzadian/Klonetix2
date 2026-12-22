# INS-023 Part B: input that never breaks. One synthetic case per row of the input
# matrix; every file is small (a few hundred reads). The truth is the clone list the
# reads were written from, so every case checks that the right barcodes come out,
# not only that nothing crashed.

kx_clones <- function(n = 12, seed = 1) { set.seed(seed); random_barcodes(n, "SPLINTR", "GFP") }
kx_reads <- function(cl, seed = 2) { set.seed(seed); rep(cl, times = sample(15:40, length(cl), TRUE)) }

# write one sample: returns the R1 and R2 paths
kx_write <- function(dir, prefix, cl, r1 = 100, r2 = 100, gzip = TRUE, seed = 3) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  set.seed(seed)
  suppressMessages(write_barcode_fastq(kx_reads(cl, seed), file.path(dir, prefix), r1_length = r1,
                                       r2_length = r2, seq_error = 0, short_frac = 0, gzip = gzip))
}

kx_count <- function(dir, ...) {
  out <- tempfile("kxout")
  res <- fastq_to_counts(dir, out, spec = "SPLINTR", ...)
  res
}

# share of the true clones found, on the window each read could cover
kx_found <- function(cnt, cl, sample = NULL) {
  x <- as.data.frame(cnt)
  if (!is.null(sample)) x <- x[x$sample_name == sample, ]
  hit <- vapply(cl, function(b) any(startsWith(b, x$barcode_sequence[x$end %in% c("full", "5p")])) ||
                                  any(endsWith(b, x$barcode_sequence[x$end == "3p"])), logical(1))
  mean(hit)
}

test_that("INS-023 B1: every FASTQ extension and case is read", {
  cl <- kx_clones()
  d <- tempfile("ext"); dir.create(d)
  ext <- c(A = ".fastq", B = ".fq", C = ".fastq.gz", D = ".fq.gz", E = ".FASTQ.GZ", F = ".Fq")
  for (s in names(ext)) {
    f <- kx_write(tempfile(), s, cl, gzip = grepl("gz", ext[s], ignore.case = TRUE))
    file.rename(f[1], file.path(d, paste0(s, "_S1_R1_001", ext[s])))
    file.rename(f[2], file.path(d, paste0(s, "_S1_R2_001", ext[s])))
  }
  cnt <- suppressMessages(kx_count(d))
  expect_setequal(unique(cnt$sample_name), names(ext))
  for (s in names(ext)) expect_equal(kx_found(cnt, cl, s), 1)
})

test_that("INS-023 B2: spaces, brackets, dots, hyphens and non-ASCII in file and folder names", {
  cl <- kx_clones()
  d <- file.path(tempfile("names"), "Run 1 (Über) [x].v2-final")
  dir.create(d, recursive = TRUE)
  nm <- "Maus Ü 3 (BM) [rep.1]-x_PCR1"
  f <- kx_write(tempfile(), "a", cl)
  file.rename(f[1], file.path(d, paste0(nm, "_S4_L001_R1_001.fastq.gz")))
  file.rename(f[2], file.path(d, paste0(nm, "_S4_L001_R2_001.fastq.gz")))
  out <- file.path(dirname(d), "out (é)")
  cnt <- suppressMessages(fastq_to_counts(d, out))
  expect_equal(unique(cnt$sample_name), nm)
  expect_equal(kx_found(cnt, cl), 1)
  # the file map is read back with the names intact (a space-in-path bug found on a user's data)
  skip_if_no_starcode()
  se <- suppressWarnings(suppressMessages(generate_count_matrix(out, options = klonetix_options(min_reads_sample = 10))))
  expect_equal(colnames(se), nm)
  expect_gt(nrow(se), 0)
})

test_that("INS-023 B3: R1 only, R2 only and paired, each found from the reads and printed in words", {
  cl <- kx_clones()
  d <- tempfile("lay"); dir.create(d)
  f <- kx_write(d, "P_S1", cl, 75, 75)                       # paired
  g <- kx_write(d, "One_S2", cl, 75, 75); file.remove(g[2])  # R1 only
  h <- kx_write(d, "Two_S3", cl, 28, 90); file.remove(h[1])  # R2 only
  expect_message(cnt <- kx_count(d), "R1 only, 75 bp")
  st <- attr(cnt, "stats")
  m <- setNames(st$reads_mode, st$sample_name)
  expect_equal(unname(m[c("P", "One", "Two")]), c("BOTH", "R1_ONLY", "R2_ONLY"))
  expect_match(st$layout_words[st$sample_name == "Two"], "R2 only, 90 bp: holds the whole barcode")
  expect_match(st$layout_words[st$sample_name == "P"], "paired, R1 75 bp \\+ R2 75 bp")
  for (s in c("P", "One", "Two")) expect_equal(kx_found(cnt, cl, s), 1)
})

test_that("INS-023 B4: R1 and R2 of different lengths (75/75, 150/50, 28/90, 87/30, 300/300)", {
  cl <- kx_clones()
  d <- tempfile("len"); dir.create(d)
  L <- list(a = c(75, 75), b = c(150, 50), c = c(28, 90), d = c(87, 30), e = c(300, 300))
  for (s in names(L)) kx_write(d, paste0(s, "_S1"), cl, L[[s]][1], L[[s]][2])
  cnt <- suppressMessages(kx_count(d))
  st <- attr(cnt, "stats")
  for (s in names(L)) expect_equal(kx_found(cnt, cl, s), 1, info = s)
  # every layout that can hold the whole barcode gives full-length barcodes, identical across layouts
  full <- lapply(c("b", "c", "d", "e"), function(s) sort(unique(cnt$barcode_sequence[cnt$sample_name == s & cnt$end == "full"])))
  for (x in full) expect_equal(x, sort(cl))
  expect_match(st$layout_words[st$sample_name == "c"], "R2 holds the whole barcode, R1 [0-9]+ bp of it")
})

test_that("INS-023 B5: the two batches of the e-mail thread (87/30 and 28/90) give the same barcodes", {
  skip_if_no_starcode()
  cl <- kx_clones(30, seed = 5)
  d <- tempfile("batch"); dir.create(d)
  kx_write(d, "batch1_PCR1_S1", cl, 87, 30, seed = 11)
  kx_write(d, "batch2_PCR1_S2", cl, 28, 90, seed = 12)
  cnt <- suppressMessages(kx_count(d))
  se <- suppressWarnings(suppressMessages(generate_count_matrix(cnt, options = klonetix_options(min_reads_sample = 10))))
  expect_equal(S4Vectors::metadata(se)$params$barcode_length, 60L)   # not cut to 40 bp
  m <- SummarizedExperiment::assay(se)
  expect_setequal(rownames(m)[m[, "batch1_PCR1"] > 0], rownames(m)[m[, "batch2_PCR1"] > 0])
  expect_setequal(rownames(m), cl)
})

test_that("INS-023 B6: mixed layouts in one folder, and reads shorter than the barcode", {
  cl <- kx_clones()
  d <- tempfile("mix"); dir.create(d)
  kx_write(d, "pe_S1", cl, 150, 150)
  x <- kx_write(d, "se_S2", cl, 100, 100); file.remove(x[2])
  y <- kx_write(d, "r2_S3", cl, 100, 100); file.remove(y[1])
  z <- kx_write(d, "short_S4", cl, 50, 50); file.remove(z[2])   # 50 bp: under 40 bp of barcode after the anchor
  w <- kx_write(d, "partial_S5", cl, 75, 75); file.remove(w[2])   # 75 bp: a 44-54 bp window
  cnt <- suppressMessages(kx_count(d))
  st <- attr(cnt, "stats")
  for (s in c("pe", "se", "r2", "partial")) expect_equal(kx_found(cnt, cl, s), 1, info = s)
  expect_equal(sum(cnt$sample_name == "short"), 0)
  expect_match(st$layout_words[st$sample_name == "short"], "too short to use alone")
  expect_match(st$layout_words[st$sample_name == "partial"], "holds [0-9]+ of the 60 bp barcode")
})

test_that("INS-023 B7: barcode on R1, on R2, joined from both, and R1/R2 the other way round", {
  cl <- kx_clones()
  d <- tempfile("orient"); dir.create(d)
  a <- kx_write(d, "onR1_S1", cl, 120, 30)         # R2 too short to hold much
  b <- kx_write(d, "onR2_S2", cl, 30, 120)
  cc <- kx_write(d, "joined_S3", cl, 70, 55)        # 41-49 + 35 bp: only together the whole barcode
  e <- kx_write(tempfile(), "x", cl, 100, 100)      # swapped: R1 file holds R2 reads
  file.copy(e[1], file.path(d, "swap_S4_R2_001.fastq.gz")); file.copy(e[2], file.path(d, "swap_S4_R1_001.fastq.gz"))
  f <- kx_write(tempfile(), "y", cl, 100, 100)      # single file, reverse strand only, named R1
  file.copy(f[2], file.path(d, "revonly_S5_R1_001.fastq.gz"))
  expect_message(cnt <- kx_count(d), "other way round")
  st <- attr(cnt, "stats")
  for (s in c("onR1", "onR2", "joined", "swap", "revonly"))
    expect_equal(kx_found(cnt, cl, s), 1, info = s)
  full <- function(s) sort(unique(cnt$barcode_sequence[cnt$sample_name == s & cnt$end == "full"]))
  expect_equal(full("joined"), sort(cl))
  expect_equal(full("swap"), sort(cl))
  expect_match(st$layout_words[st$sample_name == "joined"], "joined from both reads")
  expect_true(st$swapped[st$sample_name == "swap"])
  expect_equal(st$reads_mode[st$sample_name == "revonly"], "R2_ONLY")
})

test_that("INS-023 B8: lanes merged per sample, Undetermined and index reads skipped, nested folders", {
  skip_if_no_starcode()
  cl <- kx_clones()
  top <- tempfile("nest"); d <- file.path(top, "run A", "fastq"); dir.create(d, recursive = TRUE)
  reads <- kx_reads(cl)
  part <- split(seq_along(reads), rep(1:4, length.out = length(reads)))
  for (k in 1:4) suppressMessages(write_barcode_fastq(reads[part[[k]]], file.path(d, sprintf("M1_PCR1_S1_L00%d", k)),
                                                     seq_error = 0, short_frac = 0))
  u <- kx_write(d, "Undetermined_S0_L001", kx_clones(5, 9))
  i1 <- file.path(d, "M1_PCR1_S1_L001_I1_001.fastq.gz"); file.copy(u[1], i1)
  expect_message(p <- pair_fastq_files(top), "sub-folders")
  expect_equal(unique(p$sample_name), "M1_PCR1")
  expect_equal(sort(p$lane), paste0("L00", 1:4))
  expect_message(cnt <- kx_count(top), "Lanes merged")
  expect_message(kx_count(top), "Undetermined")
  expect_message(kx_count(top), "Undetermined, not counted \\(no sample\\): Undetermined_S0_L001_R1_001.fastq.gz [0-9,]+ reads")   # INS-025
  expect_message(kx_count(top), "index-read")
  se <- suppressWarnings(suppressMessages(generate_count_matrix(cnt, options = klonetix_options(min_reads_sample = 10))))
  expect_equal(colnames(se), "M1_PCR1")
  expect_equal(sum(SummarizedExperiment::assay(se)), length(reads))
  expect_equal(se$fastq_reads, length(reads))                   # lanes summed in colData too
})

test_that("INS-023 B9: empty, corrupt and truncated files are reported, the rest is counted", {
  cl <- kx_clones()
  d <- tempfile("bad"); dir.create(d)
  kx_write(d, "good_S1", cl)
  file.create(file.path(d, "empty_S2_R1_001.fastq.gz"))
  writeLines(c("this is not", "a fastq file"), file.path(d, "text_S3_R1_001.fastq"))
  tr <- kx_write(d, "trunc_S4", cl, gzip = TRUE)
  for (f in tr) { b <- readBin(f, "raw", file.size(f)); writeBin(b[seq_len(floor(length(b) * 0.6))], f) }
  pl <- kx_write(d, "cut_S5", cl, gzip = FALSE)                 # plain file cut mid-record
  x <- readLines(pl[1]); writeLines(c(x[seq_len(4 * 100)], substr(x[4 * 100 + 2], 1, 20)), pl[1]); file.remove(pl[2])
  ws <- character()
  cnt <- withCallingHandlers(suppressMessages(kx_count(d)),
                             warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") })
  ws <- paste(ws, collapse = "\n")
  expect_match(ws, "empty_S2_R1_001.fastq.gz is empty")
  expect_match(ws, "text_S3_R1_001.fastq does not start with '@'")
  expect_match(ws, "trunc \\(")
  expect_match(ws, "cut \\(100 reads counted")
  expect_equal(kx_found(cnt, cl, "good"), 1)
  expect_setequal(unique(cnt$sample_name), c("good", "trunc", "cut"))
  # a whole folder of unreadable files is a clear stop, not a crash
  d2 <- tempfile("allbad"); dir.create(d2); file.create(file.path(d2, "x_R1_001.fastq"))
  expect_error(suppressWarnings(kx_count(d2)), "None of the FASTQ files can be read")
})

test_that("INS-023 B10: sample-name parsing, Illumina and plain names, and the user cases", {
  d <- tempfile("names2"); dir.create(d)
  fs <- c("A_PCR1_S1_L001_R1_001.fastq.gz", "A_PCR1_S1_L001_R2_001.fastq.gz",
          "B_1.fq.gz", "B_2.fq.gz", "C.fastq", "D.R1.fq", "D.R2.fq",
          # a user's run: R1/R2 at the end of the name are PCR replicates; no lane field
          "Mouse1_Liver_3_1_3_R1_S60_R1_001.fastq.gz", "Mouse1_Liver_3_1_3_R1_S60_R2_001.fastq.gz",
          "Mouse1_Liver_3_1_3_R2_S61_R2_001.fastq.gz",
          # a Finder copy and a gzip file without .gz
          "E_S9_R1_001 (2).fastq")
  for (f in fs) file.create(file.path(d, f))
  p <- pair_fastq_files(d)
  # INS-025 item 5: B_1 and B_2 are empty, so they cannot be proven one pair and keep their names
  expect_setequal(p$sample_name, c("A_PCR1", "B_1", "B_2", "C", "D", "Mouse1_Liver_3_1_3_R1", "Mouse1_Liver_3_1_3_R2", "E"))
  expect_true(is.na(p$file_r1[p$sample_name == "Mouse1_Liver_3_1_3_R2"]))
  expect_match(p$file_r2[p$sample_name == "D"], "D.R2.fq$")
  # a gzip stream in a file named .fastq is read (zlib reads both)
  cl <- kx_clones()
  d3 <- tempfile("gzname"); dir.create(d3)
  f <- kx_write(d3, "G_S1", cl, gzip = TRUE)
  file.rename(f[1], sub("\\.gz$", "", f[1])); file.rename(f[2], sub("\\.gz$", "", f[2]))
  cnt <- suppressMessages(kx_count(d3))
  expect_equal(kx_found(cnt, cl, "G"), 1)
})

test_that("INS-023 B11: two files of one name that hold the same read are two samples, not a pair", {
  cl1 <- kx_clones(8, 1); cl2 <- kx_clones(8, 2)
  d <- tempfile("split"); dir.create(d)
  a <- kx_write(tempfile(), "a", cl1); b <- kx_write(tempfile(), "b", cl2)
  file.copy(a[1], file.path(d, "rep_1.fastq.gz")); file.copy(b[1], file.path(d, "rep_2.fastq.gz"))
  expect_message(cnt <- kx_count(d), "counted as separate samples under their full names")   # INS-025 wording
  expect_setequal(unique(cnt$sample_name), c("rep_1", "rep_2"))
  expect_equal(kx_found(cnt, cl1, "rep_1"), 1); expect_equal(kx_found(cnt, cl2, "rep_2"), 1)
})

test_that("INS-023 B12: reference as FASTA, gzipped FASTA or CSV; Starcode settings are printed", {
  skip_if_no_starcode()
  cl <- kx_clones(20, 4)
  others <- random_barcodes(200, "SPLINTR", "GFP")
  d <- tempfile("ref"); dir.create(d)
  kx_write(d, "S_PCR1_S1", cl); kx_write(d, "S_PCR2_S2", cl, seed = 8)
  cnt <- suppressMessages(kx_count(d))
  fa <- tempfile(fileext = ".fasta"); writeLines(paste0(">bc", seq_along(c(cl, others)), "\n", c(cl, others)), fa)
  fz <- tempfile(fileext = ".fasta.gz"); con <- gzfile(fz, "w"); writeLines(readLines(fa), con); close(con)
  cs <- tempfile(fileext = ".csv"); write.csv(data.frame(Sequence = c(cl, others)), cs, row.names = FALSE)
  res <- lapply(list(fa, fz, cs), function(r) suppressWarnings(suppressMessages(
    generate_count_matrix(cnt, reference = r, options = klonetix_options(min_reads_sample = 10)))))
  for (se in res) expect_setequal(rownames(se), cl)
  # INS-033: the error-correction settings are developer detail, shown with klonetix.verbose
  old <- options(klonetix.verbose = TRUE); on.exit(options(old), add = TRUE)
  expect_message(suppressWarnings(generate_count_matrix(cnt, options = klonetix_options(min_reads_sample = 10))),
                 "Error correction: starcode.*distance 2.*message passing")
})
