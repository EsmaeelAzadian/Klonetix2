#' Locate the Starcode executable
#'
#' Looks, in order, at `getOption("klonetix.starcode")`, the environment
#' variable `KLONETIX_STARCODE`, the copy installed by [install_starcode()],
#' and the system `PATH`.
#'
#' Starcode (Zorita, Cusco & Filion, Bioinformatics 2015) is GPL-3 software and
#' is called as an external program; it is not bundled with Klonetix.
#'
#' @return Path to the executable, or `NA` if not found.
#' @export
find_starcode <- function() {
  cand <- c(getOption("klonetix.starcode", ""), Sys.getenv("KLONETIX_STARCODE"),
            file.path(tools::R_user_dir("Klonetix", "data"), "starcode", "starcode"),
            Sys.which("starcode"))
  cand <- cand[nzchar(cand)]
  for (p in cand) if (file.exists(p) && file.access(p, 1) == 0) return(normalizePath(p))
  NA_character_
}

# version string of the Starcode binary in use (recorded in results)
.starcode_version <- function(path = find_starcode()) {
  if (is.na(path)) return(NA_character_)
  v <- tryCatch(suppressWarnings(system2(path, "--version", stdout = TRUE, stderr = TRUE)), error = function(e) "")
  v <- grep("starcode", v, value = TRUE, ignore.case = TRUE)[1]
  if (is.na(v)) NA_character_ else trimws(v)
}

#' Download and build Starcode once
#'
#' Downloads the Starcode source at a fixed release from GitHub and builds it with `make`
#' into a per-user folder. Needs `make` and a C compiler, which R packages with C++ code
#' (Klonetix among them) need anyway; it says what to install when one is missing. Run
#' once; afterwards [find_starcode()] picks it up automatically.
#'
#' @param dest Install folder.
#' @param ref Starcode release to build.
#' @param force Build even if a working Starcode is already found.
#' @return Path to the executable (invisibly). If [find_starcode()] already finds a
#'   working Starcode, that path is returned and nothing is downloaded.
#' @export
install_starcode <- function(dest = tools::R_user_dir("Klonetix", "data"), ref = "1.4", force = FALSE) {
  # a working Starcode is already there: nothing to do (a folder holding only the program,
  # with no source to build, used to make this stop with "no makefile found")
  have <- find_starcode()
  if (!force && !is.na(have) && !is.na(.starcode_version(have))) {
    message("Starcode is already installed: ", have, " (", .starcode_version(have), ")")
    return(invisible(have))
  }
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  target <- file.path(dest, "starcode")
  if (dir.exists(target) && !file.exists(file.path(target, "Makefile"))) {
    stop("The folder ", target, " exists but holds no Starcode source to build. ",
         "Delete it and run install_starcode() again, or point Klonetix at a Starcode program with ",
         "options(klonetix.starcode = '/path/to/starcode').", call. = FALSE)
  }
  message("Building Starcode; this takes about a minute.")
  tools_missing <- .build_tools_missing()
  if (length(tools_missing)) stop(.build_tools_advice(tools_missing), call. = FALSE)
  if (!dir.exists(target)) {
    # 0.7.11: the release archive over https, so git is not needed
    url <- sprintf("https://github.com/gui11aume/starcode/archive/refs/tags/%s.tar.gz", ref)
    tgz <- tempfile(fileext = ".tar.gz")
    ok <- tryCatch({ curl::curl_download(url, tgz, quiet = TRUE); TRUE }, error = function(e) {
      message("Download failed: ", conditionMessage(e)); FALSE })
    if (!ok) stop("Starcode could not be downloaded from ", url, ". Check the internet connection and ",
                  "run install_starcode() again.", call. = FALSE)
    # unpacked next to the target, so the rename stays on one file system
    ex <- file.path(dest, paste0("starcode_src_", Sys.getpid()))
    utils::untar(tgz, exdir = ex)
    src <- list.dirs(ex, recursive = FALSE)[1]
    if (is.na(src) || !file.exists(file.path(src, "Makefile")) || !file.rename(src, target))
      stop("The Starcode archive from ", url, " did not unpack as expected.", call. = FALSE)
    unlink(c(tgz, ex), recursive = TRUE)
  }
  # -fcommon: Starcode 1.4 defines one constant in two files, which gcc >= 10 and clang >= 11
  # refuse to link by default ("multiple definition of `TOWER_TOP'"); CC=cc is the system compiler
  out <- suppressWarnings(system2("make", c("-C", shQuote(target), "CC=cc",
                                            shQuote("REL_CFLAGS=-std=c99 -O3 -fcommon")),
                                  stdout = TRUE, stderr = TRUE))
  exe <- file.path(target, "starcode")
  if (!is.null(attr(out, "status")) && attr(out, "status") != 0 || !file.exists(exe)) {
    unlink(target, recursive = TRUE)
    stop("Building Starcode failed. The last lines make printed:\n  ",
         paste(utils::tail(out, 8), collapse = "\n  "), "\n", .build_tools_advice(character()),
         call. = FALSE)
  }
  message("Starcode installed at ", exe)
  invisible(exe)
}

# which of make and a C compiler are missing (on a Mac, /usr/bin/make exists before the
# command line tools are installed and only opens an install window, so ask xcode-select)
.build_tools_missing <- function() {
  miss <- character()
  if (!nzchar(Sys.which("make"))) miss <- c(miss, "make")
  cc <- Sys.which(c("cc", "gcc", "clang"))
  if (!any(nzchar(cc))) miss <- c(miss, "a C compiler")
  if (Sys.info()[["sysname"]] == "Darwin") {
    st <- suppressWarnings(system2("xcode-select", "-p", stdout = FALSE, stderr = FALSE))
    if (st != 0) miss <- unique(c(miss, "the Xcode command line tools"))
  }
  miss
}

.build_tools_advice <- function(missing) {
  what <- if (length(missing)) paste0("Missing: ", paste(missing, collapse = ", "), ". ") else ""
  how <- switch(Sys.info()[["sysname"]],
    Darwin = paste("On a Mac, open the Terminal app and run:  xcode-select --install",
                   "\nA window opens; click Install and wait until it finishes (about 10 minutes).",
                   "Then run install_starcode() again."),
    Windows = paste("On Windows, install Rtools for your R version from",
                    "https://cran.r-project.org/bin/windows/Rtools/ , restart R and run install_starcode() again."),
    paste("On Linux, install the build tools (Ubuntu or Debian: sudo apt install build-essential;",
          "Fedora or Red Hat: sudo dnf groupinstall 'Development Tools'), then run install_starcode() again."))
  paste0(what, how)
}

# Run Starcode on sequences with counts; returns data.table(seq, centroid)
.run_starcode <- function(seqs, counts, distance = 2,
                          algorithm = c("message_passing", "sphere", "connected"),
                          ratio = 5, threads = 1, starcode = find_starcode()) {
  algorithm <- match.arg(algorithm)
  if (is.na(starcode)) stop("Starcode not found. Run install_starcode(), or set ",
                            "options(klonetix.starcode = '/path/to/starcode'), or use use_starcode = FALSE.")
  if (length(seqs) == 0) return(data.table::data.table(seq = character(), centroid = character()))
  if (length(seqs) == 1) return(data.table::data.table(seq = seqs, centroid = seqs))
  tmp_in <- tempfile(fileext = ".tsv"); tmp_out <- tempfile(fileext = ".tsv")
  on.exit(unlink(c(tmp_in, tmp_out)), add = TRUE)
  data.table::fwrite(data.table::data.table(seqs, as.integer(counts)), tmp_in,
                     sep = "\t", col.names = FALSE, quote = FALSE)
  base <- c("-i", shQuote(tmp_in), "-d", distance, "-t", threads, "-q")
  if (algorithm == "sphere") base <- c(base, "-s")
  if (algorithm == "connected") base <- c(base, "-c")
  if (algorithm == "message_passing") base <- c(base, "-r", ratio)
  # --tidy (Starcode >= 1.4) writes one line per sequence; --print-clusters
  # writes one line per cluster, which for a large clone with many error copies
  # can exceed what R can read in one line
  long <- NULL
  if (algorithm != "connected") {
    # --tidy ignores -o and writes to standard output
    st <- system2(starcode, c(base, "--tidy"), stdout = tmp_out, stderr = FALSE)
    if (st == 0 && file.exists(tmp_out) && file.size(tmp_out) > 0)
      long <- data.table::fread(tmp_out, header = FALSE, sep = "\t", col.names = c("seq", "centroid"),
                                colClasses = c("character", "character"))
  }
  if (is.null(long)) {
    st <- system2(starcode, c(base, "-o", shQuote(tmp_out), "--print-clusters"), stdout = FALSE, stderr = FALSE)
    if (st != 0 || !file.exists(tmp_out)) stop("Starcode failed (exit status ", st, ").")
    cl <- data.table::fread(tmp_out, header = FALSE, sep = "\t", col.names = c("centroid", "n", "members"),
                            colClasses = c("character", "numeric", "character"))
    # Expand the comma-separated member lists in ONE vectorised step.
    #
    # This used to be `cl[, list(seq = strsplit(members, ",")[[1]]), by = centroid]`,
    # which runs strsplit once per cluster and builds a list of as many vectors as there
    # are clusters. On GSE246611 -- 8.0 million unique 44-bp sequences from 13.9 million
    # reads -- that failed outright with "negative length vectors are not allowed", and
    # took the whole Atlas recount of 6 of 9 studies down with it. The study had
    # originally been counted at starcode distance 1, where the clusters are small; at
    # distance 3 the membership lists are far longer and the grouped form overflowed.
    #
    # rep() + unlist() does the same work without the per-group machinery, and allocates
    # exactly one character vector of the total member count.
    parts <- strsplit(cl$members, ",", fixed = TRUE)
    long <- data.table::data.table(
      centroid = rep(cl$centroid, lengths(parts)),
      seq = unlist(parts, use.names = FALSE))
  }
  # sequences Starcode did not report (should not happen) map to themselves
  miss <- setdiff(seqs, long$seq)
  if (length(miss)) long <- rbind(long, data.table::data.table(centroid = miss, seq = miss))
  long[, c("seq", "centroid")]
}
