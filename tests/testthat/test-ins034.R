# INS-034: a simpler sample sheet with label columns, the QC as a text file, diversity as one
# measure per plot and a per-sample table, and the public data in one call each.

k34_se <- function() {
  set.seed(34)
  g <- random_barcodes(40, "SPLINTR", "GFP")
  one <- function(s, n) data.frame(sample_name = s, barcode_sequence = g, count = as.integer(rpois(length(g), n)) + 1L,
                                   end = "full", length = 60L, FP = "GFP")
  df <- rbind(one("SRR1", 200), one("SRR2", 210), one("SRR3", 150), one("SRR4", 160),
              one("SRR5", 300), one("SRR6", 290))
  attr(df, "spec") <- "SPLINTR"
  fa <- tempfile(fileext = ".fasta")
  writeLines(paste0(">GFP_Barcode_", seq_along(g), "\n", g), fa)
  se <- suppressWarnings(suppressMessages(generate_count_matrix(df, reference = fa, starcode = FALSE)))
  sh <- data.frame(sample_name = paste0("SRR", 1:6),
                   sample = rep(c("A_m1_BM", "B_m2_BM", "base"), each = 2),
                   replicate = rep(c("PCR1", "PCR2"), 3),
                   strain = c("A", "A", "B", "B", "", ""), tissue = c("BM", "BM", "BM", "BM", "base", "base"))
  suppressMessages(add_sample_sheet(se, sh))
}

test_that("INS-034 C: the sheet's label columns are remembered; no design is set without a unit", {
  se <- k34_se()
  expect_equal(S4Vectors::metadata(se)$sheet_labels, c("strain", "tissue"))
  expect_true(all(c("strain", "tissue") %in% names(SummarizedExperiment::colData(se))))
  expect_null(S4Vectors::metadata(se)$design$subject)
})

test_that("INS-034 E: qc_summary(file = ) writes a plain text report, summary first, one block per sample", {
  se <- k34_se()
  f <- tempfile(fileext = ".txt")
  expect_message(qs <- qc_summary(se, file = f), "QC report written")
  expect_true(file.exists(f))
  txt <- readLines(f)
  expect_equal(txt[1], "Klonetix QC report")
  expect_true(any(grepl("^SUMMARY", txt)))
  expect_lt(which(grepl("^SUMMARY", txt))[1], which(txt == colnames(se)[1])[1])
  for (s in colnames(se)) expect_true(s %in% txt)
  expect_equal(sum(grepl("Verdict:", txt)), ncol(se))
  expect_true(any(grepl("Anchor found, but not a barcode", txt)))
  expect_false(any(grepl("[–—]", txt)))
  # no file unless asked
  d <- tempfile(); dir.create(d); old <- setwd(d); on.exit(setwd(old))
  suppressMessages(qc_summary(se))
  expect_length(list.files(d), 0)
})

test_that("INS-034 F: one diversity measure per plot, no ranges, no note about ranges; and a table", {
  sc <- suppressMessages(combine_PCR(k34_se()))
  msgs <- character()
  p <- withCallingHandlers(plot_diversity(sc, measure = "richness", x = "strain"),
                           message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_s3_class(p, "ggplot")
  expect_equal(p$labels$title, "Clone richness per sample")
  expect_equal(unique(p$data$q), 0)
  expect_false(any(vapply(p$layers, function(l) inherits(l$geom, "GeomErrorbar"), TRUE)))
  expect_false(any(grepl("resampling", msgs)))
  expect_true(any(grepl("Not shown \\(no strain\\): base", msgs)))
  p2 <- suppressMessages(plot_diversity(sc, measure = "shannon", x = "strain"))
  expect_equal(p2$labels$title, "Shannon diversity per sample")
  expect_match(p2$labels$y, "effective number of clones")
  expect_error(plot_diversity(sc, measure = "chao"), "richness")
  # the default, all measures with ranges, is unchanged
  p3 <- suppressMessages(plot_diversity(sc))
  expect_true(any(vapply(p3$layers, function(l) inherits(l$geom, "GeomErrorbar"), TRUE)))
  tab <- suppressMessages(diversity_table(sc))
  expect_equal(names(tab), c("sample", "strain", "tissue", "reads", "clones", "shannon"))
  expect_equal(nrow(tab), 3)
  expect_true(all(tab$clones >= tab$shannon))
  expect_false(any(grepl("p_value|lower|upper", names(tab))))
})

test_that("INS-034 A: downloads are checked against the published checksum and skipped when present", {
  src <- tempfile("src"); dir.create(src)
  a <- file.path(src, "a.fastq.gz"); b <- file.path(src, "b.fastq.gz")
  writeLines("@r1\nACGT\n+\nIIII", a); writeLines("@r2\nTTTT\n+\nIIII", b)
  md5 <- unname(tools::md5sum(c(a, b)))
  urls <- paste0("file://", c(a, b))
  dest <- tempfile("dest")
  expect_message(p <- Klonetix:::.download_checked(urls, dest, md5), "2 file\\(s\\).*matching the published checksums")
  expect_equal(unname(tools::md5sum(p)), md5)
  expect_message(Klonetix:::.download_checked(urls, dest, md5), "2 were already there")
  expect_error(Klonetix:::.download_checked(urls[1], tempfile("d2"), "0000"), "not the published one")
  expect_error(download_splintr_reference(tempfile(), "mCherry"), "GFP barcode pattern")
  expect_error(download_splintr_reference(tempfile(), "RFP"), "Unknown library")
})

test_that("INS-034: deleting a row from the sheet leaves that sample out; rename = FALSE keeps it", {
  set.seed(3)
  g <- random_barcodes(20, "SPLINTR", "GFP")
  df <- do.call(rbind, lapply(paste0("S", 1:3), function(s) data.frame(sample_name = s, barcode_sequence = g,
          count = 100L, end = "full", length = 60L, FP = "GFP")))
  attr(df, "spec") <- "SPLINTR"
  se <- suppressWarnings(suppressMessages(generate_count_matrix(df, starcode = FALSE)))
  sh <- data.frame(sample_name = c("S1", "S2"), sample = c("a", "b"), replicate = NA)
  expect_message(x <- add_sample_sheet(se, sh), "Left out \\(no row in the sample sheet\\): S3")
  expect_equal(ncol(x), 2)
  y <- suppressWarnings(suppressMessages(add_sample_sheet(se, sh, rename = FALSE)))
  expect_equal(ncol(y), 3)
})
