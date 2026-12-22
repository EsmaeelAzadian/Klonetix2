#' The counted example data (GSE161662)
#'
#' The count object that sections "Download the data" and "Count the barcodes" of the
#' getting-started guide make from GSE161662, ready to use. It comes with Klonetix, so the
#' download (1.6 GB) and the counting can be skipped. The sample information is not yet
#' added: add it with [add_sample_sheet()] and [example_sample_sheet()].
#'
#' @return The count object (a SummarizedExperiment), clones by sequencing runs.
#' @examples
#' se <- example_counts()
#' se
#' @export
example_counts <- function() {
  f <- system.file("extdata", "GSE161662_counts.rds", package = "Klonetix")
  if (!nzchar(f)) stop("The example counts are missing from this Klonetix installation. ",
                       "Reinstall Klonetix.", call. = FALSE)
  readRDS(f)
}

#' The filled-in sample sheet of the example data (GSE161662)
#'
#' Copies the filled-in sample sheet of GSE161662 into a folder, so it can be opened in
#' Excel as an example of a sample sheet, and returns its path.
#'
#' @param folder The folder to copy it into (default: the working folder).
#' @return The path of the copy, `GSE161662_sample_sheet.csv`.
#' @examples
#' sheet <- example_sample_sheet(tempdir())
#' read.csv(sheet)
#' @export
example_sample_sheet <- function(folder = ".") {
  f <- system.file("extdata", "GSE161662_sample_sheet.csv", package = "Klonetix")
  if (!nzchar(f)) stop("The example sample sheet is missing from this Klonetix installation. ",
                       "Reinstall Klonetix.", call. = FALSE)
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  out <- file.path(folder, "GSE161662_sample_sheet.csv")
  file.copy(f, out, overwrite = TRUE)
  where <- if (normalizePath(folder) == normalizePath(".")) "your working folder" else folder
  message("Copied the example sample sheet into ", where, " as GSE161662_sample_sheet.csv. ",
          "Open it in Excel to see a filled-in sheet.")
  invisible(out)
}

#' Write a problem report to send with a question
#'
#' Collects what is needed to find a problem: the versions of R, Klonetix and the packages
#' it uses, the operating system, whether Starcode and the build tools are found, and the
#' last error and warnings of this R session. Run it right after the problem, in the same
#' session, and send the file it writes together with the code you ran.
#'
#' Nothing is sent anywhere; the file is only written. It holds no data, only versions,
#' folder paths and messages.
#'
#' @param file The file to write.
#' @return The path of the file (invisibly).
#' @export
problem_report <- function(file = "klonetix_problem_report.txt") {
  pv <- function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) "not installed")
  pk <- c("Klonetix", "SummarizedExperiment", "S4Vectors", "ggplot2", "data.table", "ComplexUpset",
          "uwot", "curl", "Rcpp", "rlang", "remotes", "BiocManager", "knitr", "rmarkdown")
  sc <- find_starcode()
  tm <- tryCatch(.build_tools_missing(), error = function(e) conditionMessage(e))
  err <- geterrmessage()
  w <- if (exists("last.warning", envir = baseenv())) get("last.warning", envir = baseenv()) else NULL
  wl <- if (length(w)) paste0("  ", names(w), "\n    in: ", vapply(w, function(x) paste(deparse(x), collapse = " "), "")) else "  none"
  si <- utils::capture.output(print(utils::sessionInfo()))
  txt <- c("Klonetix problem report",
           paste("Written:", format(Sys.time(), "%Y-%m-%d %H:%M")),
           "",
           paste("R:", R.version.string),
           paste("System:", paste(Sys.info()[c("sysname", "release", "machine")], collapse = " ")),
           paste("RStudio:", if (nzchar(Sys.getenv("RSTUDIO"))) "yes" else "no"),
           "",
           "Packages:", sprintf("  %-22s %s", pk, vapply(pk, pv, "")),
           "",
           paste("Starcode:", if (is.na(sc)) "not found (run install_starcode())" else paste(sc, .starcode_version(sc))),
           paste("Build tools:", if (length(tm)) paste("missing:", paste(tm, collapse = ", ")) else "found"),
           paste("Working folder:", getwd()),
           "",
           "Last error:", paste0("  ", trimws(err)),
           "",
           "Last warnings:", wl,
           "",
           "Session:", si)
  writeLines(txt, file)
  message("Written: ", normalizePath(file), "\nEmail this file, with the code you ran and what you ",
          "expected, as described in the guide's section \"Reporting a problem\".")
  invisible(file)
}
