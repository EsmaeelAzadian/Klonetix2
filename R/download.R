# INS-034 Part A: getting public data, in one call each.

#' Download the FASTQ files of a public experiment from ENA
#'
#' Asks the European Nucleotide Archive (ENA) which sequencing runs belong to an accession,
#' downloads their FASTQ files into one folder, several at a time, and checks every file against the MD5
#' checksum ENA publishes. Files already in the folder with the right checksum are not
#' downloaded again, and a file cut off half way is resumed. ENA mirrors every run in NCBI SRA, so an SRA, GEO-linked BioProject
#' (`PRJNA...`), study (`SRP...`) or run (`SRR...`) accession all work.
#'
#' @param accession A BioProject (`PRJNA679036`), SRA study (`SRP292949`) or run accession.
#' @param folder Folder to put the files in; made if it does not exist.
#' @return The paths of the FASTQ files, invisibly.
#' @export
download_fastq <- function(accession, folder) {
  runs <- .ena_runs(accession)
  if (!nrow(runs)) stop("ENA lists no sequencing runs for ", accession, ".", call. = FALSE)
  urls <- strsplit(runs$fastq_ftp, ";", fixed = TRUE)
  md5 <- strsplit(runs$fastq_md5, ";", fixed = TRUE)
  bytes <- sum(as.numeric(unlist(strsplit(runs$fastq_bytes, ";", fixed = TRUE))), na.rm = TRUE)
  message(sprintf("%s: %d runs, %d FASTQ files, %.1f GB. Downloading into %s ...", accession, nrow(runs),
                  length(unlist(urls)), bytes / 1e9, folder))
  sizes <- as.numeric(unlist(strsplit(runs$fastq_bytes, ";", fixed = TRUE)))
  paths <- .download_checked(paste0("https://", unlist(urls)), folder, unlist(md5),
                             size = if (length(sizes) == length(unlist(urls))) sizes)
  invisible(paths)
}

#' Download the SPLINTR barcode reference lists
#'
#' Downloads the reference lists of the SPLINTR barcode libraries that Fennell et al. (2022,
#' Nature 601:125) deposited in GEO with the series GSE161657, and checks each file's size.
#' Files already in the folder are not downloaded again. A copy of each file is also kept in
#' a cache folder for your user (see `cache`), so a later call with another folder copies it
#' from there instead of downloading it again.
#'
#' Only the GFP and BFP lists are offered. The file GEO labels as the mCherry list has the GFP
#' barcode pattern, not the mCherry one, so it cannot be the mCherry list. The GEO lists hold
#' 156,109 GFP and 409,750 BFP barcodes, fewer than the 170,885 and 672,982 the paper
#' reports; on GSE161662 the counts with these lists and with the full lists agree to within
#' 1% of the reads of every sample.
#'
#' @param folder Folder to put the files in; made if it does not exist.
#' @param libraries `"GFP"`, `"BFP"` or both (the default).
#' @param cache Folder that keeps a copy of the downloaded lists. Default:
#'   `getOption("klonetix.cache_dir")`, else `tools::R_user_dir("Klonetix", "cache")`.
#'   `NULL` or `FALSE`: no cache.
#' @return The paths of the reference files, invisibly: pass them as `reference` to
#'   [generate_count_matrix()].
#' @export
download_splintr_reference <- function(folder, libraries = c("GFP", "BFP"),
                                       cache = getOption("klonetix.cache_dir",
                                                         tools::R_user_dir("Klonetix", "cache"))) {
  libraries <- toupper(libraries)
  if (any(grepl("^MCH", libraries)))
    stop("The file GEO labels as the mCherry reference list (GSE161657) has the GFP barcode pattern, ",
         "not the mCherry one, so it is not offered. Use GFP and BFP.", call. = FALSE)
  known <- .splintr_reference_files()
  bad <- setdiff(libraries, names(known))
  if (length(bad)) stop("Unknown library: ", paste(bad, collapse = ", "), ". Use \"GFP\" and/or \"BFP\".", call. = FALSE)
  f <- known[libraries]
  base <- getOption("klonetix.splintr_reference_base",
                    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161657/suppl/")
  paths <- .download_checked(paste0(base, vapply(f, `[[`, "", "file")), folder,
                             size = vapply(f, `[[`, 0, "bytes"),
                             cache = if (isFALSE(cache) || is.null(cache)) NULL else file.path(cache, "splintr_reference"))
  n <- vapply(paths, function(p) sum(startsWith(.read_lines_gz(p), ">")), 0)
  message(sprintf("SPLINTR reference lists from GEO GSE161657: %s.",
                  paste(sprintf("%s %s barcodes", libraries, format(n, big.mark = ",")), collapse = ", ")))
  invisible(unname(paths))
}

.splintr_reference_files <- function() list(
  GFP = list(file = "GSE161657_GFP_barcode_reference_library.fasta.gz", bytes = 3202390),
  BFP = list(file = "GSE161657_BFP_barcode_reference_library.fasta.gz", bytes = 8412182))

# the runs of an accession, from the ENA portal API
.ena_runs <- function(accession) {
  u <- paste0("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=", utils::URLencode(accession),
              "&result=read_run&fields=run_accession,fastq_ftp,fastq_md5,fastq_bytes&format=tsv")
  tf <- tempfile(fileext = ".tsv"); on.exit(unlink(tf))
  ok <- tryCatch(utils::download.file(u, tf, quiet = TRUE, mode = "wb") == 0, error = function(e) FALSE)
  if (!ok) stop("Could not reach ENA (", u, "). Check the internet connection and the accession.", call. = FALSE)
  d <- utils::read.delim(tf, colClasses = "character")
  d[nzchar(d$fastq_ftp), , drop = FALSE]
}

# download each url into folder; skip a file already there and correct; check md5 or size after.
# cache: a folder holding checked copies; a correct copy there is copied instead of downloaded,
# and every file downloaded is copied there.
# 0.7.7: the files are fetched several at a time, and a file cut off half way is resumed rather than
# started again. 0.7.8: see .fetch_rolling().
.download_checked <- function(urls, folder, md5 = NULL, size = NULL, cache = NULL) {
  dir.create(folder, showWarnings = FALSE, recursive = TRUE)
  dest <- file.path(folder, basename(urls))
  ok_file <- function(f, i) file.exists(f) &&
    (if (!is.null(size) && !is.na(size[i])) file.size(f) == size[i] else TRUE) &&
    (if (!is.null(md5)) unname(tools::md5sum(f)) == md5[i] else TRUE)
  had <- 0L; cached <- 0L
  todo <- integer(0)
  for (i in seq_along(urls)) {
    if (ok_file(dest[i], i)) { had <- had + 1L; next }
    cf <- if (!is.null(cache)) file.path(cache, basename(urls[i]))
    if (!is.null(cf) && ok_file(cf, i) && file.copy(cf, dest[i], overwrite = TRUE) && ok_file(dest[i], i)) {
      cached <- cached + 1L; next
    }
    # a file as large as the published one but wrong cannot be resumed: start it again
    if (file.exists(dest[i]) && !is.null(size) && !is.na(size[i]) && file.size(dest[i]) >= size[i]) file.remove(dest[i])
    todo <- c(todo, i)
  }
  if (length(todo) > 1L) message(sprintf("Downloading %d files, %d at a time ...", length(todo), min(4L, length(todo))))
  # 0.7.10: ENA refuses connections (403, "could not connect", empty reply) and cuts transfers off
  # half way, more often from some networks than others. Keep going as long as a round makes
  # progress (a file finished, or more bytes on disk: a cut-off file is resumed); stop only after
  # 4 rounds in a row with nothing gained. When the server refuses, fewer files at a time.
  n_par <- 4L; stalls <- 0L; stall_waits <- c(10, 30, 60); round <- 0L
  why <- character(0)
  on_disk <- function(ii) vapply(dest[ii], function(f) if (file.exists(f)) file.size(f) else 0, 0)
  while (length(todo)) {
    round <- round + 1L
    before <- stats::setNames(on_disk(todo), todo)
    res <- .fetch_rolling(urls[todo], dest[todo], n = n_par)
    file_url <- grepl("^file://", urls[todo])
    good_status <- res$status_code %in% c(200, 206) | (file_url & res$status_code == 0)
    why <- character(0)
    for (k in seq_along(todo)) {
      i <- todo[k]
      if (isTRUE(res$success[k]) && good_status[k] && ok_file(dest[i], i)) next
      why[as.character(i)] <- if (!isTRUE(res$success[k])) .clean_why(res$error[k])
                              else if (!good_status[k]) sprintf("HTTP %d", res$status_code[k])
                              else "the file is not the published one"
      # a part file is kept when the transfer failed, so the next round resumes it; a file that
      # arrived whole but wrong is started again
      if (file.exists(dest[i]) && (isTRUE(res$success[k]) || file_url[k])) file.remove(dest[i])
    }
    done <- setdiff(todo, as.integer(names(why)))
    if (!is.null(cache)) for (i in done) {   # a cache that cannot be written is not an error
      dir.create(cache, showWarnings = FALSE, recursive = TRUE)
      suppressWarnings(file.copy(dest[i], file.path(cache, basename(urls[i])), overwrite = TRUE))
    }
    left <- as.integer(names(why))
    gained <- length(done) > 0L || any(on_disk(left) > before[as.character(left)])
    todo <- left
    if (!length(todo) || !any(grepl("^(https?|ftp)://", urls[todo]))) break
    stalls <- if (gained) 0L else stalls + 1L
    if (stalls > length(stall_waits) || round >= 100L) break
    refused <- grepl(.refused_re, why)
    n_par <- if (any(refused)) max(1L, n_par %/% 2L) else min(4L, n_par * 2L)
    wait <- (if (stalls) stall_waits[stalls] else if (any(refused)) 15 else 5) *
      getOption("klonetix.download_wait_scale", 1)
    cut <- grepl("partial file", why)
    message(sprintf("  %d file(s) not finished yet: %s. Going on in %d s, %d at a time.",
                    length(todo),
                    paste(c(if (any(cut)) sprintf("%d cut off by the server (kept, resumed next)", sum(cut)),
                            if (any(refused)) sprintf("%d refused by the server", sum(refused)),
                            if (any(!cut & !refused)) .why_summary(why[!cut & !refused])), collapse = ", "),
                    round(wait), n_par))
    Sys.sleep(wait)
  }
  if (length(todo)) {
    for (i in todo) if (file.exists(dest[i]) && grepl("^file://", urls[i])) file.remove(dest[i])
    stop(sprintf("%d of %d file(s) could not be downloaded, or are not the published one: %s. ",
                 length(todo), length(urls), paste0(paste(basename(urls[todo]), collapse = ", "), "; ", .why_summary(why))),
         "The server gave nothing more in 4 tries in a row. Run the same call again later; the files ",
         "already downloaded are kept, and a file cut off half way is resumed.",
         call. = FALSE)
  }
  notes <- c(if (had) sprintf("%d were already there", had), if (cached) sprintf("%d copied from the cache", cached))
  message(sprintf("%d file(s) in %s%s, all %s.", length(urls), folder,
                  if (length(notes)) paste0(" (", paste(notes, collapse = ", "), ")") else "",
                  if (!is.null(md5)) "matching the published checksums" else "the published size"))
  dest
}

# 0.7.8: download `urls` to `dest`, at most `n` at a time. A file is handed to curl only when a
# slot is free. curl::multi_download() handed over every file at once: on a Mac the files waiting
# for a connection hit the R curl package's 10 s connect timeout ("Operation timed out after
# 10000 milliseconds with 0 bytes received") and 25 of 26 failed. No HTTP/2 multiplexing (one
# connection per file), 60 s to connect, and a transfer is dropped only when it stalls (under
# 1 KB/s for 2 minutes). A file already partly there is resumed.
.fetch_rolling <- function(urls, dest, n = 4L) {
  k <- length(urls)
  success <- rep(NA, k); status <- rep(NA_real_, k); err <- rep(NA_character_, k)
  pool <- curl::new_pool(total_con = n, host_con = n, multiplex = FALSE)
  done_bytes <- 0; total_bytes <- 0; next_i <- 1L; n_done <- 0L
  show <- interactive() && k > 1L
  progress <- function() if (show)
    cat(sprintf("\r  %d of %d files done, %.0f MB downloaded   ", n_done, k, done_bytes / 1e6), file = stderr())
  start <- function() {
    if (next_i > k) return(invisible())
    i <- next_i; next_i <<- next_i + 1L
    # failonerror: an HTTP error (403) is a failure and writes nothing, so a part file is not
    # spoiled by the error page and is resumed in the next round
    h <- curl::new_handle(url = urls[i], connecttimeout = 60, low_speed_limit = 1000, low_speed_time = 120,
                          failonerror = TRUE, followlocation = TRUE)
    from <- if (file.exists(dest[i])) file.size(dest[i]) else 0
    if (from > 0) curl::handle_setopt(h, resume_from_large = from)
    con <- file(dest[i], open = if (from > 0) "ab" else "wb")
    curl::multi_add(h, pool = pool,
      data = function(buf, final) { writeBin(buf, con); done_bytes <<- done_bytes + length(buf); progress() },
      done = function(res) {
        close(con); success[i] <<- TRUE; status[i] <<- res$status_code
        n_done <<- n_done + 1L; progress(); start()
      },
      fail = function(e) {
        close(con); success[i] <<- FALSE; err[i] <<- as.character(e)
        n_done <<- n_done + 1L; progress(); start()
      })
  }
  for (j in seq_len(min(n, k))) start()
  curl::multi_run(pool = pool)
  if (show) cat("\n", file = stderr())
  data.frame(success = success, status_code = ifelse(is.na(status), 0, status), error = err, stringsAsFactors = FALSE)
}

# "24 x Operation timed out ..., 1 x Connection reset by peer": one line, however many files
.why_summary <- function(why) {
  w <- gsub("[0-9]+ (milliseconds|ms)", "N ms", why)
  tab <- sort(table(w), decreasing = TRUE)
  paste(sprintf("%d x %s", as.integer(tab), names(tab)), collapse = "; ")
}

# server refusals: worth fewer connections at a time
.refused_re <- "HTTP error|HTTP 40[38]|HTTP 429|HTTP 5[0-9][0-9]|error: (40[38]|429|5[0-9][0-9])|[Cc]ould(n.t| not) connect|[Ee]mpty reply|returned nothing|reset by peer|[Tt]imed? ?out|SSL"

# libcurl messages, shortened: "Transferred a partial file [host]:\nend of response with N bytes
# missing" -> "Transferred a partial file"; "The requested URL returned error: 403" -> "HTTP 403"
.clean_why <- function(x) {
  x <- sub("^.*: ", "", sub("\\s*\\[[^]]*\\]:?\\s*\n?.*$", "", x))
  x <- sub("^The requested URL returned error:? *([0-9]+).*$", "HTTP \\1", x)
  x <- sub("^([0-9]{3})$", "HTTP \\1", x)
  x <- sub("^HTTP response code said error$", "HTTP error", x)
  trimws(x)
}
