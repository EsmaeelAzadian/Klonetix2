# Input checks and read-layout detection for fastq_to_counts() (INS-023 Part B, INS-025).
#
# The layout of every sample is decided from its reads, not from the file names or a
# run-wide setting: which file carries which anchor, how long the reads are, and how
# much of the barcode each read holds. A folder can then mix R1-only, R2-only and
# paired samples, R1 and R2 swapped, or a library read from the other strand, and the
# user is told in plain words what was found ("R1 only, 75 bp").
#
# INS-025 governing rule: never drop, merge or rename a file on a guess. When the reads
# do not settle a question (too few reads, two files that are not provably one pair),
# the file is kept, under its full name, counted, and the uncertainty is said in words.

.FEW_READS <- 100L   # below this many reads the layout is not guessed

# 0.7.9: readLines(gzfile(f)) leaves the connection for the garbage collector, which then warns
# "closing unused connection" (one warning per FASTQ file on a Mac). Open, read and close.
.read_lines_gz <- function(f, n = -1L) {
  con <- gzfile(f, "rt"); on.exit(close(con))
  readLines(con, n = n, warn = FALSE)
}

# NA when the file looks like FASTQ, else the reason it cannot be read
.fq_check <- function(f) {
  if (is.na(f)) return(NA_character_)
  if (!file.exists(f)) return("does not exist")
  if (file.size(f) == 0) return("is empty (0 bytes)")
  first <- tryCatch(suppressWarnings(.read_lines_gz(f, n = 1)),
                    error = function(e) character())
  if (!length(first) || !nzchar(first[1])) return("has no readable content")
  if (!startsWith(first[1], "@")) return("does not start with '@', so it is not FASTQ")
  NA_character_
}

.rc_seq <- function(x) chartr("ACGT", "TGCA", paste(rev(strsplit(x, "")[[1]]), collapse = ""))

# first n reads of a file: number read, mean length, share of reads carrying each anchor
# (forward, as the spec reads it), the median number of bases after the anchor (the part of
# the barcode the read can hold), and the share carrying either anchor in either orientation
.sniff_fq <- function(f, spec, n = 4000L) {
  out <- c(n = 0, len = NA_real_, s1 = 0, s2 = 0, after1 = NA_real_, after2 = NA_real_,
           thr1 = 0.02, thr2 = 0.02, any = 0)
  if (is.na(f)) return(out)
  con <- gzfile(f, "r"); on.exit(close(con))
  x <- tryCatch(suppressWarnings(readLines(con, n = 4L * n, warn = FALSE)), error = function(e) character())
  s <- if (length(x) >= 2) x[seq(2L, length(x), by = 4L)] else character()
  s <- sub("\r$", "", s[!is.na(s)])
  if (!length(s)) return(out)
  out["n"] <- length(s)
  out["len"] <- mean(nchar(s))
  any_hit <- rep(FALSE, length(s))
  for (r in c("R1", "R2")) {
    rd <- spec$reads[[r]]
    if (is.null(rd) || !nzchar(rd$anchor %||% "")) next
    a <- substring(rd$anchor, max(1L, nchar(rd$anchor) - 11L))
    pos <- regexpr(a, s, fixed = TRUE)
    hit <- pos > 0
    any_hit <- any_hit | hit | grepl(.rc_seq(a), s, fixed = TRUE)
    k <- if (r == "R1") 1 else 2
    out[paste0("s", k)] <- mean(hit)
    # a short anchor (CellTag's is 5 bp) turns up in random sequence by chance; a read
    # counts as carrying it only well above that chance rate
    chance <- max(0, mean(nchar(s)) - nchar(a) + 1) / 4^nchar(a)
    out[paste0("thr", k)] <- max(0.02, 10 * chance)
    if (any(hit)) out[paste0("after", k)] <- stats::median(nchar(s[hit]) - (pos[hit] + nchar(a) - 1L) - (rd$start %||% 0L))
  }
  out["any"] <- mean(any_hit)
  out
}

# sniff both files of every row of `fm` (in parallel); a list of list(x1, x2)
.sniff_rows <- function(fm, spec, threads = 1L) {
  f <- function(i) list(x1 = .sniff_fq(fm$file_r1[i], spec), x2 = .sniff_fq(fm$file_r2[i], spec))
  idx <- seq_len(nrow(fm))
  if (threads > 1 && length(idx) > 1) parallel::mclapply(idx, f, mc.cores = threads) else lapply(idx, f)
}

# INS-025 item 1. A 10x single-cell barcode library has one short read (cell barcode + UMI,
# 26-28 bp) that carries no vector sequence, and a long read that carries the barcode with
# its anchor. Which anchor the long read carries depends on how the library was built, so
# both anchors are looked for, in both orientations. The old check looked only for the R2
# anchor in R2 and let a 10x library through as 423 bulk samples.
.single_cell_rows <- function(fm, sn) {
  vapply(seq_len(nrow(fm)), function(i) {
    x1 <- sn[[i]]$x1; x2 <- sn[[i]]$x2
    if (is.na(fm$file_r1[i]) || is.na(fm$file_r2[i])) return(FALSE)
    if (x1["n"] < .FEW_READS || x2["n"] < .FEW_READS) return(FALSE)
    cb <- function(x) !is.na(x["len"]) && x["len"] >= 24 && x["len"] <= 30
    (cb(x1) && x1["any"] < 0.05 && x2["any"] > 0.2) || (cb(x2) && x2["any"] < 0.05 && x1["any"] > 0.2)
  }, logical(1))
}

.file_stem <- function(f) {
  b <- sub("( \\(?[0-9]+\\)?| copy( [0-9]+)?)(\\.(fastq|fq)(\\.gz)?)$", "\\3", basename(f), ignore.case = TRUE)
  sub("\\.(fastq|fq)(\\.gz)?$", "", b, ignore.case = TRUE)
}

# One row per row of `fm`: the files to use in the R1 and R2 slots, the extraction mode,
# whether the files were swapped, whether both orientations are extracted, any file set
# aside as the barcode-less read of a proven pair, and the layout in words.
.detect_layout <- function(fm, spec, user_mode = "auto", L = spec$barcode$length,
                           min_length = spec$barcode$min_length, sn = NULL, threads = 1L) {
  spec_r <- names(spec$reads)
  if (is.null(sn)) sn <- .sniff_rows(fm, spec)
  has_anchor <- all(vapply(spec$reads, function(r) nzchar(r$anchor %||% ""), logical(1)))
  role_of <- function(x) {
    if (is.na(x["len"])) return("missing")
    if (x["s1"] >= x["thr1"] && x["s1"] >= x["s2"]) return("R1")
    if (x["s2"] >= x["thr2"] && x["s2"] > x["s1"]) return("R2")
    "none"
  }
  # barcode bases a read holds after its own anchor; 0 when it does not carry that anchor
  cover <- function(x, k) {
    if (is.na(x["len"]) || x[paste0("s", k)] < x[paste0("thr", k)]) return(0)
    a <- x[paste0("after", k)]
    max(0, min(L, round(if (is.na(a)) x["len"] else a)))
  }
  cov_raw <- function(x, k) {
    if (is.na(x["len"]) || x[paste0("s", k)] < x[paste0("thr", k)]) return(NA_real_)
    a <- x[paste0("after", k)]; if (is.na(a)) NA_real_ else max(0, round(a))
  }
  one_row <- function(i) {
    f1 <- fm$file_r1[i]; f2 <- fm$file_r2[i]
    x1 <- sn[[i]]$x1; x2 <- sn[[i]]$x2
    use1 <- f1; use2 <- f2; xs1 <- x1; xs2 <- x2; swapped <- FALSE; split <- FALSE
    unused <- NA_real_; unused_file <- NA_character_; unused_reads <- NA_real_
    key <- NA_character_; note <- NA_character_; few <- FALSE
    nread <- max(x1["n"], x2["n"])
    by_name <- function() if (!is.na(f1) && !is.na(f2) && all(c("R1", "R2") %in% spec_r)) "BOTH"
                          else if (!is.na(f1) && "R1" %in% spec_r) "R1_ONLY" else "R2_ONLY"
    if (user_mode != "auto") {
      mode <- user_mode
    } else if (nread < .FEW_READS) {
      # INS-025 item 7: a layout is not guessed from a handful of reads
      few <- TRUE; mode <- by_name()
    } else if (!has_anchor) {
      mode <- by_name()
    } else {
      r1 <- role_of(x1); r2 <- role_of(x2)
      # two files with the same role: the weaker is the other read of the pair with a few
      # chance hits, but only if the two files prove to be one pair (checked below)
      demoted <- FALSE
      if (r1 == r2 && r1 %in% c("R1", "R2")) {
        k <- if (r1 == "R1") "s1" else "s2"
        if (min(x1[k], x2[k]) < 0.5 * max(x1[k], x2[k])) {
          if (x1[k] < x2[k]) r1 <- "none" else r2 <- "none"
          demoted <- TRUE
        }
      }
      key <- paste(r1, r2)
      mode <- switch(key,
        "R1 R2" = "BOTH", "R1 none" = "R1_ONLY", "R1 missing" = "R1_ONLY",
        "none R2" = "R2_ONLY", "missing R2" = "R2_ONLY",
        "R2 R1" = { swapped <- TRUE; "BOTH" },
        "R2 none" = , "R2 missing" = { swapped <- TRUE; "R2_ONLY" },
        "none R1" = , "missing R1" = { swapped <- TRUE; "R1_ONLY" },
        "R1 R1" = { split <- TRUE; "R1_ONLY" },
        "R2 R2" = { split <- TRUE; swapped <- TRUE; "R2_ONLY" },
        # no anchor anywhere: count by name and let the empty result be reported
        by_name())
      if (swapped && !split) { use1 <- f2; use2 <- f1; xs1 <- x2; xs2 <- x1 }
      if (split && key == "R2 R2") { use1 <- NA; use2 <- f1 }
      if (split && key == "R1 R1") { use2 <- NA }
      # INS-025 item 5: a file is set aside as "the other read" only when the two files are
      # provably one pair (same first read ID, same number of reads); otherwise both are counted
      if (!split && mode %in% c("R1_ONLY", "R2_ONLY")) {
        other <- if (mode == "R1_ONLY") use2 else use1
        if (!is.na(other)) {
          pc <- .fq_pair_check(f1, f2)
          if (pc$ok) {
            unused <- if (mode == "R1_ONLY") xs2["len"] else xs1["len"]
            unused_file <- other; unused_reads <- if (identical(other, f1)) pc$reads1 else pc$reads2
          } else {
            split <- TRUE; note <- pc$why
            kept <- if (mode == "R1_ONLY") use1 else use2
            if (identical(kept, f1)) { key <- "keep1" } else { key <- "keep2" }
          }
          if (mode == "R1_ONLY") use2 <- NA else use1 <- NA
        }
      }
    }
    if (mode == "BOTH" && (!"R2" %in% spec_r || is.na(use2))) mode <- "R1_ONLY"
    if (mode == "BOTH" && (!"R1" %in% spec_r || is.na(use1))) mode <- "R2_ONLY"
    if (mode == "R2_ONLY" && is.na(use2)) stop("reads_mode = 'R2_ONLY' needs an R2 file for ", fm$sample_name[i], call. = FALSE)
    if (mode == "R1_ONLY" && is.na(use1)) stop("reads_mode = 'R1_ONLY' needs an R1 file for ", fm$sample_name[i], call. = FALSE)
    # INS-025 item 3: reads in both orientations in one file (or pair): extract both
    xu1 <- if (is.na(use1)) NULL else if (identical(use1, f1)) x1 else x2
    xu2 <- if (is.na(use2)) NULL else if (identical(use2, f2)) x2 else x1
    both_orient <- FALSE; other_share <- 0
    if (!few && has_anchor && user_mode == "auto") {
      if (mode == "R1_ONLY") { other_share <- xu1["s2"]; both_orient <- xu1["s2"] >= xu1["thr2"] }
      if (mode == "R2_ONLY") { other_share <- xu2["s1"]; both_orient <- xu2["s1"] >= xu2["thr1"] }
      if (mode == "BOTH") { other_share <- min(xu1["s2"], xu2["s1"]); both_orient <- xu1["s2"] >= xu1["thr2"] && xu2["s1"] >= xu2["thr1"] }
    }
    words <- .layout_words(mode, xs1, xs2, cover(xs1, 1), cover(xs2, 2), L, min_length, swapped && !split, unused,
                           other_missing = is.na(f1) || is.na(f2))
    if (few) words <- sprintf("too few reads to tell the layout (%d read%s); counted by file name as %s",
                              as.integer(nread), if (nread == 1) "" else "s",
                              switch(mode, BOTH = "a pair", R1_ONLY = "R1 only", R2_ONLY = "R2 only"))
    if (both_orient) {
      if (mode != "BOTH") {
        # one file whose reads come from both strands: neither orientation is "the" layout
        xf <- if (mode == "R1_ONLY") xu1 else xu2
        words <- sprintf("single file, %d bp, reads in both orientations (%.0f%% one way, %.0f%% the other): %s; all are counted",
                         round(xf["len"]), 100 * max(xf["s1"], xf["s2"]), 100 * min(xf["s1"], xf["s2"]),
                         sub("^R[12] only, [0-9]+ bp: ", "", .layout_words(mode, xs1, xs2, cover(xs1, 1), cover(xs2, 2),
                                                                         L, min_length, FALSE, NA)))
      } else words <- paste0(words, sprintf("; %.0f%% of reads are in the other orientation and are counted too",
                                            100 * other_share))
    }
    sf <- NA_character_; sm <- NA_character_; sw <- NA_character_; n1 <- NA_character_; n2 <- NA_character_
    if (split) {
      if (key == "R1 R1") { sf <- f2; sm <- "R1_ONLY"; sw <- .layout_words("R1_ONLY", x2, x2, cover(x2, 1), 0, L, min_length, FALSE, NA) ; n1 <- .file_stem(f1); n2 <- .file_stem(f2) }
      else if (key == "R2 R2") { sf <- f2; sm <- "R2_ONLY"; sw <- .layout_words("R2_ONLY", x1, x2, 0, cover(x2, 2), L, min_length, FALSE, NA); n1 <- .file_stem(f1); n2 <- .file_stem(f2) }
      else {
        # not a proven pair: the file not used above is counted as its own sample
        other <- if (key == "keep1") f2 else f1
        xo <- if (key == "keep1") x2 else x1
        ro <- role_of(xo)
        sm <- if (ro == "R2") "R2_ONLY" else "R1_ONLY"
        sf <- other
        sw <- if (sm == "R2_ONLY") .layout_words("R2_ONLY", xo, xo, 0, cover(xo, 2), L, min_length, FALSE, NA)
              else .layout_words("R1_ONLY", xo, xo, cover(xo, 1), 0, L, min_length, FALSE, NA)
        if (ro == "none") sw <- paste0(sw, "; it carries no barcode anchor")
        kept <- if (key == "keep1") f1 else f2
        n1 <- .file_stem(kept); n2 <- .file_stem(other)
      }
    }
    data.frame(use_r1 = use1, use_r2 = use2, mode = mode, swapped = swapped, split = split,
               both_orient = both_orient,
               cover_R1 = if (mode == "R2_ONLY") 0 else cov_raw(xs1, 1),
               cover_R2 = if (mode == "R1_ONLY") 0 else cov_raw(xs2, 2),
               words = words, split_file = sf, split_mode = sm, split_words = sw,
               split_name1 = n1, split_name2 = n2, split_why = note,
               unused_file = unused_file, unused_reads = unused_reads,
               stringsAsFactors = FALSE)
  }
  idx <- seq_len(nrow(fm))
  rows <- if (threads > 1 && length(idx) > 1) parallel::mclapply(idx, one_row, mc.cores = threads) else lapply(idx, one_row)
  bad <- vapply(rows, inherits, logical(1), "try-error")
  if (any(bad)) stop(as.character(rows[[which(bad)[1]]]), call. = FALSE)
  do.call(rbind, rows)
}

.layout_words <- function(mode, x1, x2, c1, c2, L, min_length, swapped, unused, other_missing = FALSE) {
  bp <- function(x) paste0(round(x["len"]), " bp")
  hold <- function(c) if (c >= L) "holds the whole barcode" else if (c < min_length)
    sprintf("holds only %d bp of the %d bp barcode, too short to use alone", c, L) else
    sprintf("holds %d of the %d bp barcode", c, L)
  w <- switch(mode,
    BOTH = paste0("paired, R1 ", bp(x1), " + R2 ", bp(x2), ": ",
                  if (c1 >= L && c2 >= L) "each read holds the whole barcode"
                  else if (c1 == 0 && c2 == 0) "neither read carries a barcode anchor"
                  else if (c1 == 0) paste0("R2 ", hold(c2), "; R1 carries no barcode anchor")
                  else if (c2 == 0) paste0("R1 ", hold(c1), "; R2 carries no barcode anchor")
                  else if (c1 >= L) sprintf("R1 holds the whole barcode, R2 %d bp of it", c2)
                  else if (c2 >= L) sprintf("R2 holds the whole barcode, R1 %d bp of it", c1)
                  else if (c1 + c2 >= L) sprintf("the barcode is joined from both reads (%d + %d bp)", c1, c2)
                  else sprintf("together the reads hold %d of the %d bp barcode", min(L, c1 + c2), L)),
    R1_ONLY = paste0("R1 only, ", bp(x1), ": ", hold(c1)),
    R2_ONLY = paste0("R2 only, ", bp(x2), ": ", hold(c2)))
  if (!is.na(unused)) w <- paste0(w, sprintf("; the other read (%d bp) carries no barcode anchor and is not used", round(unused)))
  # INS-025 item 7: a short single read with its mate missing (a 28/90 run copied without R2)
  if (isTRUE(other_missing) && is.na(unused)) {
    if (mode == "R1_ONLY" && c1 < min_length) w <- paste0(w, "; the barcode would be on R2: are the R2 files in the folder?")
    if (mode == "R2_ONLY" && c2 < min_length) w <- paste0(w, "; the barcode would be on R1: are the R1 files in the folder?")
  }
  if (isTRUE(swapped)) w <- paste0(w, "; the R1 and R2 files are the other way round and were used as such")
  w
}
