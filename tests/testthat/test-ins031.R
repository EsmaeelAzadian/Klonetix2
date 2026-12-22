# INS-031: generate_count_matrix() records barcode reads per sample in every library found,
# so a QC table can name the library a contaminated sample's reads came from.

test_that("INS-031: library_reads holds every library's reads per sample and which were counted", {
  set.seed(31)
  g <- random_barcodes(5, "SPLINTR", "GFP"); r <- random_barcodes(3, "SPLINTR", "mCh")
  df <- rbind(
    data.frame(sample_name = "A_PCR1", barcode_sequence = g, count = 2000L, end = "full", length = 60L, FP = "GFP"),
    data.frame(sample_name = "B_PCR1", barcode_sequence = g, count = 2000L, end = "full", length = 60L, FP = "GFP"),
    data.frame(sample_name = "B_PCR1", barcode_sequence = r, count = 300L, end = "full", length = 60L, FP = "mCh"))
  attr(df, "spec") <- "SPLINTR"
  se <- suppressWarnings(suppressMessages(generate_count_matrix(df, starcode = FALSE)))
  lr <- S4Vectors::metadata(se)$library_reads
  expect_s3_class(lr, "data.frame")
  expect_setequal(names(lr), c("sample_name", "library", "reads", "counted"))
  expect_equal(lr$reads[lr$sample_name == "B_PCR1" & lr$library == "mCh"], 900)
  expect_false(lr$counted[lr$library == "mCh"][1])
  expect_true(all(lr$counted[lr$library == "GFP"]))
  # the counted library's reads are what the matrix holds (no reads lost here)
  expect_equal(sum(lr$reads[lr$counted]), sum(SummarizedExperiment::assay(se)))
})
