kx_small_se <- function(seed = 1) {
  set.seed(seed)
  bc <- random_barcodes(40, "SPLINTR", "GFP")
  m <- matrix(rpois(40 * 4, rep(c(2000, 500, 100, rep(20, 37)), 4)), 40, 4,
              dimnames = list(bc, c("A_PCR1", "A_PCR2", "B_PCR1", "B_PCR2")))
  storage.mode(m) <- "integer"
  Klonetix:::.ensure_se(m)
}

test_that("INS-023 C2 (items 2, 3, 10, 11): bubbles show the share of reads on an area scale, every bubble drawn", {
  se <- generate_barcode_legend(kx_small_se())
  p <- plot_barcode_bubbles(se)
  d <- p$data
  expect_equal(as.numeric(tapply(d$pct, d$sample, sum)), rep(100, 4), tolerance = 1e-6)  # proportion, not log
  expect_equal(nrow(d[d$pct > 0, ]), sum(SummarizedExperiment::assay(se) > 0))       # none vanish without colours
  sc <- p$scales$get_scales("size")
  expect_equal(sc$limits[1], 0)                                                      # area scale anchored at 0
  expect_equal(formals(plot_barcode_bubbles)$y_order[[2]], "random")                 # not abundance-ordered
  cols <- SummarizedExperiment::rowData(se)$color[1:22]
  expect_equal(length(unique(cols)), 22)                                             # the named clones differ
})

test_that("INS-023 C3 (item 8): bubble outline and titles are arguments; NA outline keeps every point", {
  se <- generate_barcode_legend(kx_small_se())
  p0 <- plot_barcode_bubbles(se, title = "My title", subtitle = "sub")
  p1 <- plot_barcode_bubbles(se, point_colour = "black", point_stroke = 0.5)
  pn <- plot_barcode_bubbles(se, point_colour = NA)
  expect_equal(p0$labels$title, "My title"); expect_equal(p0$labels$subtitle, "sub")
  n_pts <- function(p) sum(vapply(p$layers, function(l) inherits(l$geom, "GeomPoint"), logical(1)))
  expect_equal(n_pts(p1), n_pts(p0) + 1)
  expect_equal(n_pts(pn), n_pts(p0))
  b <- ggplot2::ggplot_build(pn)
  expect_false(anyNA(b$data[[which(vapply(pn$layers, function(l) inherits(l$geom, "GeomPoint"), logical(1)))[1]]]$colour))
})

test_that("INS-023 C4 (item 9): plot functions do not write Rplots.pdf in a script", {
  se <- generate_barcode_legend(kx_small_se())
  wd <- tempfile("noplots"); dir.create(wd); old <- setwd(wd); on.exit(setwd(old))
  op <- options(knitr.in.progress = FALSE); on.exit(options(op), add = TRUE)
  skip_if(interactive())
  p <- plot_stacked_bar(se); q <- plot_sample_correlation(se); r <- plot_barcode_bubbles(se)
  s <- plot_barcode_scatter(se, "A_PCR1", "A_PCR2")
  expect_s3_class(p, "ggplot"); expect_s3_class(s, "ggplot")
  expect_false(file.exists(file.path(wd, "Rplots.pdf")))
})

test_that("INS-023 C5 (old guide): combine_PCR refuses normalised values and sums counts", {
  se <- kx_small_se()
  m <- SummarizedExperiment::assay(se)
  logm <- log1p(t(t(m) / colSums(m)) * 1e6)
  expect_error(combine_PCR(as.data.frame(logm)), "not whole numbers")
  cse <- suppressMessages(combine_PCR(se))
  expect_equal(colnames(cse), c("A", "B"))
  expect_equal(unname(SummarizedExperiment::assay(cse)[, "A"]), unname(m[, "A_PCR1"] + m[, "A_PCR2"]))
})

test_that("INS-023 C6 (item 4): the read floor is off by default and applied after clustering", {
  # 0.7.0: the floor lives in klonetix_options(); NULL means 0 (10 only under accept_rule = "read_count")
  expect_null(formals(klonetix_options)$min_reads_barcode)
  src <- paste(deparse(generate_count_matrix), collapse = "\n")
  expect_lt(regexpr(".assign_barcodes(", src, fixed = TRUE), regexpr("mat[mat < min_reads_barcode]", src, fixed = TRUE))
})

test_that("INS-023 C7 (guide step 3): sample_sheet_template fills names and PCR replicates", {
  d <- tempfile("ss"); dir.create(d)
  for (f in c("M1_BM_PCR1_S1_R1_001.fastq.gz", "M1_BM_PCR2_S2_R1_001.fastq.gz",
              "Mouse1_Liver_R1_S60_R2_001.fastq.gz", "Mouse1_Liver_R2_S61_R2_001.fastq.gz",
              "Baseline_S9_R1_001.fastq.gz")) file.create(file.path(d, f))
  ss <- suppressMessages(sample_sheet_template(d))
  expect_equal(ss$sample[ss$sample_name == "M1_BM_PCR2"], "M1_BM")
  expect_equal(ss$replicate[ss$sample_name == "M1_BM_PCR2"], "PCR2")
  expect_equal(ss$sample[ss$sample_name == "Mouse1_Liver_R2"], "Mouse1_Liver")
  expect_equal(ss$replicate[ss$sample_name == "Baseline"], "")
  expect_equal(names(ss)[1:3], c("sample_name", "sample", "replicate"))
  f <- tempfile(fileext = ".csv"); suppressMessages(sample_sheet_template(d, f))
  expect_equal(read.csv(f)$sample_name, ss$sample_name)
})

test_that("install_starcode does nothing when Starcode already works, and explains a folder with no source", {
  skip_if(is.na(find_starcode()))   # Starcode is installed on the test machine; never a skip here
  expect_message(p <- install_starcode(), "already installed")
  expect_equal(p, find_starcode())
  d <- tempfile("sc"); dir.create(file.path(d, "starcode"), recursive = TRUE)
  file.copy(find_starcode(), file.path(d, "starcode", "starcode"))
  expect_error(install_starcode(dest = d, force = TRUE), "holds no Starcode source")
})

test_that("INS-023 C10 (INS-022 note): rarefied diversity does not depend on row or column order", {
  se <- kx_small_se(7)
  m <- SummarizedExperiment::assay(se, "counts")
  d0 <- suppressMessages(clonal_diversity(se, depth = 500, n_boot = 10))
  set.seed(99)
  rows <- sample(nrow(m)); cols <- rev(seq_len(ncol(m)))
  d1 <- suppressMessages(clonal_diversity(Klonetix:::.ensure_se(m[rows, cols]), depth = 500, n_boot = 10))
  key <- function(d) d[order(d$sample_name, d$q), c("sample_name", "q", "observed", "rarefied", "lower", "upper")]
  k0 <- key(d0); k1 <- key(d1); rownames(k0) <- rownames(k1) <- NULL
  expect_identical(k1, k0)
  # the draws are still random: another seed gives other values
  d2 <- suppressMessages(clonal_diversity(se, depth = 500, n_boot = 10, seed = 2))
  expect_false(identical(key(d2)$rarefied, k0$rarefied))
  # one sample's result does not depend on which other samples are in the object
  d3 <- suppressMessages(clonal_diversity(Klonetix:::.ensure_se(m[, c("B_PCR2", "A_PCR1")]), depth = 500, n_boot = 10))
  expect_identical(d3$rarefied[d3$sample_name == "A_PCR1"], d0$rarefied[d0$sample_name == "A_PCR1"])
})

test_that("the GSE161662 guide's visible code is fit to paste into a user's R console", {
  rmd <- test_path("..", "..", "tutorials", "getting_started_GSE161662.Rmd")
  skip_if_not(file.exists(rmd), "the guide is not in a built package (tutorials/ is in .Rbuildignore)")
  txt <- readLines(rmd, encoding = "UTF-8")
  inside <- cumsum(grepl("^```\\{r", txt) | grepl("^```\\s*$", txt)) %% 2 == 1
  chunk <- cumsum(grepl("^```\\{r", txt))
  in_hidden <- chunk %in% chunk[grepl("^```\\{r.*(echo|include) *= *FALSE", txt)]
  code <- sub("#.*$", "", txt[inside & !in_hidden & !grepl("^```", txt)])
  expect_gt(length(code), 20)
  # plain expect() so a failure names the lines and is never reported as a skip (no diffobj)
  none <- function(pat, x, what) {
    hit <- grep(pat, x, value = TRUE, perl = TRUE)
    expect(length(hit) == 0, paste0(what, ": ", paste(hit, collapse = " | ")))
  }
  some <- function(pat, x, what) expect(any(grepl(pat, x)), paste(what, "is missing"))
  some("install_github\\(\"EsmaeelAzadian/Klonetix2\"", code, "install from GitHub")
  none("GITHUB_PAT|auth_token", txt, "GitHub token")
  none("::", code, "package::function in visible code")
  none("params\\$|knitr::|rmarkdown::", code, "code that works only when knitted")
  none("test_diversity|differential_abundance|p_value|p-value", txt, "statistical tests")
  none("/vast/|/stornext/|/home/|/tmp/", txt, "local paths")
  none("\u2013|\u2014", txt, "en or em dashes")
})
