#' Klonetix: analysis toolkit for SPLINTR barcode data
#'
#' @keywords internal
#' @useDynLib Klonetix, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom data.table data.table as.data.table setDT setkey setnames := .N .SD fread fwrite rbindlist copy
#' @importFrom SummarizedExperiment SummarizedExperiment assay assay<- assays assays<- assayNames rowData rowData<- colData colData<-
#' @importFrom S4Vectors DataFrame metadata metadata<-
#' @importFrom ggplot2 ggplot aes geom_point geom_bar geom_col geom_abline scale_color_manual scale_fill_manual scale_y_continuous scale_size_area scale_size_continuous labs theme theme_minimal theme_bw element_text element_blank element_line ggsave facet_grid guides guide_legend coord_flip
#' @importFrom stats cor setNames median quantile na.omit reorder
#' @importFrom utils read.csv write.csv head
#' @importFrom grDevices pdf dev.off colorRampPalette
"_PACKAGE"

#' Find and pair FASTQ files by name
#'
#' Lists plain or gzipped FASTQ files, pairs R1 with R2 by file name (not by
#' directory order) and derives a sample name for each pair.
#'
#' **How a sample name is made.** The file name loses, from the end: the
#' extension (`.fastq`, `.fq`, either with `.gz`, any case), a copy suffix added
#' by Finder or a browser (` 1`, ` (2)`, ` copy`), the read tag (`_R1_001`,
#' `_R1`, `.R1`, `-R1`, and the R2 equivalents), the lane (`_L001`) and the
#' sample number the sequencer adds (`_S12`, only when a lane or read tag follows
#' it). A bare `_1`/`_2` is a read tag only when both files exist and hold the same
#' number of reads with the same first read ID; otherwise it is part of the name
#' (`Mouse_1`, `Day_2`), as is `_S1` in a plain name such as `Patient_S1`. So
#' `Mouse 3 [BM]_PCR1_S12_L002_R1_001.fastq.gz` becomes `Mouse 3 [BM]_PCR1`.
#' Anything else in the name, including spaces, brackets, dots, hyphens and
#' non-ASCII letters, is kept as it is.
#'
#' **Lanes.** Files of one sample split over lanes (`_L001` to `_L004`) are
#' listed one row per lane with the same `sample_name`; [fastq_to_counts()]
#' adds their reads together.
#'
#' **Skipped files.** `Undetermined` files (reads the sequencer could not give to
#' a sample) and index-read files (`_I1_001`, `_I2_001`) are skipped and the
#' skip is reported.
#'
#' @param fastq_folder_path Folder with FASTQ files. Any characters in the path are fine.
#' @param recursive Search sub-folders. `NA` (default): yes, and the sub-folders
#'   holding FASTQ files are named; `FALSE`: only the folder itself.
#' @return data.frame with `file_index`, `sample_name`, `file_r1`, `file_r2`,
#'   `lane` and `folder`.
#' @noRd
pair_fastq_files <- function(fastq_folder_path, recursive = NA) {
  if (!dir.exists(fastq_folder_path)) stop("Folder does not exist: ", fastq_folder_path, call. = FALSE)
  fq_re <- "\\.(fastq|fq)(\\.gz)?$"
  list_fq <- function(rec) list.files(fastq_folder_path, pattern = fq_re, full.names = TRUE,
                                      recursive = rec, ignore.case = TRUE)
  rel_dir <- function(f) { r <- substring(dirname(f), nchar(fastq_folder_path) + 2L); ifelse(nzchar(r), r, ".") }
  if (is.na(recursive)) {
    # INS-025 item 4: sub-folders are always searched. A file there used to be skipped without a
    # word whenever the top of the folder also held FASTQ files.
    top <- list_fq(FALSE); files <- list_fq(TRUE)
    sub <- setdiff(files, top)
    if (!length(top) && length(files)) {
      message("No FASTQ file at the top of the folder; using the ", length(files),
              " found in its sub-folders.")
    } else if (length(sub)) {
      tab <- table(rel_dir(sub))
      message("FASTQ files are also in sub-folders and are counted too: ",
              paste(sprintf("%s (%d file%s)", names(tab), as.integer(tab), ifelse(tab == 1, "", "s")), collapse = ", "),
              ". To count only the files at the top of the folder, use recursive = FALSE.")
    }
  } else files <- list_fq(isTRUE(recursive))
  files <- files[!dir.exists(files)]
  und <- grepl("^undetermined", basename(files), ignore.case = TRUE)
  if (any(und)) message("Skipped ", sum(und), " 'Undetermined' file(s): reads the sequencer could not give to a sample (",
                        paste(basename(files[und]), collapse = ", "), ").")
  und_files <- files[und]
  files <- files[!und]
  idx_re <- "[_.-]I[12]([_.-][0-9]{3})?\\.(fastq|fq)(\\.gz)?$"
  is_idx <- grepl(idx_re, basename(files), ignore.case = TRUE)
  if (any(is_idx)) message("Skipped ", sum(is_idx), " index-read file(s) (_I1/_I2): they hold sample indexes, not barcodes.")
  files <- files[!is_idx]
  if (length(files) == 0) {
    all <- list.files(fastq_folder_path, recursive = !isFALSE(recursive))
    stop("No FASTQ files (.fastq, .fq, optionally .gz) found in: ", fastq_folder_path,
         if (length(all)) paste0("\nFiles present include: ", paste(head(all, 5), collapse = ", ")) else "",
         call. = FALSE)
  }
  b <- basename(files)
  # copies made by Finder / browsers: "x_R1_001 1.fastq", "x_R1_001 (2).fastq.gz", "x_R1_001 copy.fastq"
  copy_re <- "( \\(?[0-9]+\\)?| copy( [0-9]+)?)(\\.(fastq|fq)(\\.gz)?)$"
  is_copy <- grepl(copy_re, b, ignore.case = TRUE)
  if (any(is_copy)) {
    message("Ignoring copy suffixes in ", sum(is_copy), " file name(s), e.g. '", b[is_copy][1], "'.")
    b <- sub(copy_re, "\\3", b, ignore.case = TRUE)
  }
  stem <- sub("\\.(fastq|fq)(\\.gz)?$", "", b, ignore.case = TRUE)
  # INS-025 item 5. A read tag is either written as one (_R1, .R2, -R1, _R1_001, any case) or a
  # bare _1/_2. A bare number is often part of the sample name (Mouse_1, Day_2), so it counts as
  # a read tag only when both files exist and are provably the two reads of one run: the same
  # first read ID and the same number of reads. Otherwise each file keeps its full name.
  strong_re <- "[_.-][Rr]([12])([_.-][0-9]{3})?$"
  weak_re <- "_([12])([_.-][0-9]{3})?$"
  strong <- grepl(strong_re, stem)
  read <- rep("1", length(stem)); key <- stem; tagged <- strong
  read[strong] <- sub(paste0(".*", strong_re), "\\1", stem[strong])
  key[strong] <- sub(strong_re, "", stem[strong])
  weak <- !strong & grepl(weak_re, stem)
  if (any(weak)) {
    base <- file.path(dirname(files), sub(weak_re, "", stem))
    wr <- sub(paste0(".*", weak_re), "\\1", stem)
    kept_apart <- character()
    for (bs in unique(base[weak])) {
      i <- which(weak & base == bs)
      i1 <- i[wr[i] == "1"]; i2 <- i[wr[i] == "2"]
      if (length(i1) != 1 || length(i2) != 1) next            # a lone _1 or _2: part of the name
      pc <- .fq_pair_check(files[i1], files[i2])
      if (pc$ok) {
        read[c(i1, i2)] <- c("1", "2"); key[c(i1, i2)] <- basename(bs); tagged[c(i1, i2)] <- TRUE
      } else kept_apart <- c(kept_apart, sprintf("%s and %s (%s)", stem[i1], stem[i2], pc$why))
    }
    if (length(kept_apart))
      message("Not read pairs, so counted as separate samples under their full names: ",
              paste(kept_apart, collapse = "; "), ".")
  }
  lane <- ifelse(grepl("_L[0-9]{3}$", key), sub(".*_(L[0-9]{3})$", "\\1", key), NA_character_)
  # the sequencer's sample number (_S12) is removed only when a lane or a read tag follows it, as in
  # Illumina names; in a plain name such as Patient_S1 it is part of the name
  sname <- ifelse(tagged | !is.na(lane), .clean_sample_name(key), key)
  # INS-026: a folder of single-end SRA downloads (SRR..._1 only) is the one case where a lone
  # _1 is a read tag. It is removed only when no _2 file exists anywhere in the folder AND every
  # sample name stays unique without it, so Mouse_1 + Mouse_2 and Ctrl_1 + Treat_2 keep theirs.
  lone1 <- weak & !tagged & grepl("_1([_.-][0-9]{3})?$", stem)
  any2 <- any(grepl("_2([_.-][0-9]{3})?$", stem) & !strong)
  if (any(lone1) && !any2) {
    new <- sname; new[lone1] <- sub("_1([_.-][0-9]{3})?$", "", stem[lone1])
    k <- !duplicated(file.path(dirname(files), key))           # one name per sample
    if (!anyDuplicated(new[k])) {
      message("Removed the trailing _1 from ", sum(lone1), " file name(s) (e.g. '", stem[lone1][1], "' -> '",
              new[lone1][1], "'): no _2 file is in the folder and every name stays unique.")
      sname <- new
    } else message("Kept the trailing _1 in ", sum(lone1), " file name(s): without it, two samples would have the same name.")
  }
  key <- file.path(dirname(files), key)
  df <- data.frame(file = files, read = read, key = key, sname = sname, stringsAsFactors = FALSE)
  if (any(duplicated(df[, c("key", "read")]))) {
    d <- df$file[duplicated(df[, c("key", "read")]) | duplicated(df[, c("key", "read")], fromLast = TRUE)]
    stop("Several files map to the same sample and read (e.g. a .fastq and a .fastq.gz copy of one file). ",
         "Keep one of each:\n", paste(basename(d), collapse = "\n"), call. = FALSE)
  }
  keys <- sort(unique(df$key))
  r1 <- df$file[df$read == "1"][match(keys, df$key[df$read == "1"])]
  r2 <- df$file[df$read == "2"][match(keys, df$key[df$read == "2"])]
  sample <- df$sname[match(keys, df$key)]
  out <- data.frame(file_index = seq_along(keys) - 1L, sample_name = sample,
                    file_r1 = r1, file_r2 = r2, lane = lane[match(keys, key)],
                    folder = dirname(keys), stringsAsFactors = FALSE)
  if (anyDuplicated(out$sample_name)) {
    dup <- unique(out$sample_name[duplicated(out$sample_name)])
    for (s in dup) {
      o <- out[out$sample_name == s, ]
      if (length(unique(o$folder)) == 1 && !anyNA(o$lane) && !anyDuplicated(o$lane)) next
      warning("Sample '", s, "' comes from ", nrow(o), " sets of files (",
              paste(basename(ifelse(is.na(o$file_r1), o$file_r2, o$file_r1)), collapse = ", "),
              "). Their reads are added together. If they are different samples, rename the files ",
              "or put them in separate folders.", call. = FALSE)
    }
    lanes <- dup[vapply(dup, function(s) { o <- out[out$sample_name == s, ]
      length(unique(o$folder)) == 1 && !anyNA(o$lane) }, logical(1))]
    if (length(lanes))
      message("Lanes merged: ", length(lanes), " sample(s) are split over lanes (",
              paste(sort(unique(out$lane[out$sample_name %in% lanes])), collapse = ", "),
              "); the reads of each sample's lanes are added together.")
  }
  attr(out, "undetermined") <- und_files
  out
}

# INS-025: one file of each Undetermined pair (R1 and R2 hold the same reads), to count its reads
.undetermined_to_count <- function(f) {
  if (!length(f)) return(character())
  key <- sub("_R[12](_[0-9]{3})?\\.(fastq|fq)(\\.gz)?$", "", f, ignore.case = TRUE)
  is1 <- grepl("_R1(_[0-9]{3})?\\.(fastq|fq)(\\.gz)?$", f, ignore.case = TRUE)
  f[order(!is1)][!duplicated(key[order(!is1)])]
}

# INS-025 item 5: the facts that decide whether two files are the two reads of one sample
.fq_facts <- function(f) {
  if (is.na(f) || !file.exists(f)) return(list(reads = NA_real_, first_id = NA_character_, complete = FALSE))
  fastq_file_facts_cpp(normalizePath(f))
}
.fq_pair_check <- function(f1, f2) {
  a <- .fq_facts(f1); b <- .fq_facts(f2)
  fmt <- function(x) format(x, big.mark = ",", scientific = FALSE)
  why <- character()
  if (is.na(a$first_id) || is.na(b$first_id)) why <- "a file has no readable first read"
  else if (a$first_id != b$first_id) why <- "their first reads have different IDs"
  if (!is.na(a$reads) && !is.na(b$reads) && a$reads != b$reads)
    why <- c(why, sprintf("%s and %s reads", fmt(a$reads), fmt(b$reads)))
  list(ok = !length(why), why = paste(why, collapse = "; "), reads1 = a$reads, reads2 = b$reads)
}

.clean_sample_name <- function(x) {
  x <- sub("_S[0-9]+(_L[0-9]{3})?$", "", x)
  x <- sub("_L[0-9]{3}$", "", x)
  x
}

#' Extract barcode counts from FASTQ files
#'
#' Extracts barcodes from plain or gzipped FASTQ files for any barcoding
#' technology described by a barcode spec (see [read_barcode_spec()]), and
#' writes the counts table, the per-file statistics and a copy of the spec
#' used to `output_dir`.
#'
#' **Read layouts.** The spec says where the barcode starts in R1 and/or R2
#' (after an anchor, or at a fixed position) and whether each read covers the
#' barcode forward (its start) or reverse-complemented (its end). With
#' `reads_mode = "auto"` (the default; see [klonetix_options()]) all reads described in the spec are used when the
#' files exist, and paired reads are combined into a quality-aware consensus.
#' This works for long paired reads (e.g. 150/150), short-R1 layouts (28/90),
#' short-R2 layouts (87/30) and single reads. A read that covers only part of
#' the barcode is kept as a fragment labelled by the end it covers: `"5p"`
#' (start of the barcode) or `"3p"` (end). Full-length barcodes are `"full"`.
#'
#' **Decided from the data and printed**: the read layout of every sample, the shortest
#' fragment kept (the spec's `min_length`, 40 bp for SPLINTR), whether sub-folders are
#' searched, and the number of processes (the SLURM allocation, else all cores but one).
#' Change one only through `options = klonetix_options(...)`.
#'
#' @param fastq_folder Folder containing FASTQ files (.fastq, .fq, .gz).
#' @param output_dir Folder for the outputs: `barcode_counts.tsv`, `file_index_map.txt`,
#'   `barcode_spec_used.yaml` (read by [generate_count_matrix()]),
#'   `reads_not_counted.tsv` and `fastq_to_counts_log.txt` (everything printed, with the
#'   settings decided from the data).
#' @param spec Barcode spec: a built-in name such as `"SPLINTR"`, a
#'   YAML path or a spec object. Default `"SPLINTR"`.
#' @param options Settings normally decided from the data; see [klonetix_options()]
#'   (`reads_mode`, `recursive`, `allow_single_cell`, `libraries`, `threads` act here).
#' @param ... Old argument names, accepted for one version with a warning:
#'   `fastq_folder_path`, `output_dir_path`, and `reads_mode`, `recursive`,
#'   `allow_single_cell`, `libraries`, `threads` (now in [klonetix_options()]).
#'   `barcode_length`, `min_length` and `counts_file` have been removed: the first two come
#'   from the spec, and the counts table is always `barcode_counts.tsv`.
#' @return A data.frame (also written to disk) with columns `file_index`,
#'   `sample_name`, `count`, `barcode_sequence`, `end`, `length`, `FP` (the
#'   library name). Per-file statistics are attached as attribute `"stats"`
#'   and the spec as attribute `"spec"`.
#' @export
fastq_to_counts <- function(fastq_folder, output_dir, spec = "SPLINTR", options = klonetix_options(), ...) {
  # 0.7.12: a log file in the output folder (fastq_to_counts_log.txt)
  if (is.null(getOption("klonetix.log_con")) && !missing(fastq_folder) && !missing(output_dir) &&
      is.character(output_dir) && length(output_dir) == 1) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    if (dir.exists(output_dir) && file.access(output_dir, 2) == 0)
      return(.with_log(file.path(output_dir, "fastq_to_counts_log.txt"), fastq_to_counts,
                       c(list(fastq_folder = fastq_folder, output_dir = output_dir, spec = spec, options = options),
                         list(...)), match.call()))
  }
  lg <- .legacy_args(list(...), "fastq_to_counts",
    renamed = c(fastq_folder_path = "fastq_folder", output_dir_path = "output_dir"),
    to_options = c(reads_mode = "reads_mode", recursive = "recursive", allow_single_cell = "allow_single_cell",
                   libraries = "libraries", threads = "threads"),
    fixed = list(counts_file = .why("barcode_counts.tsv", "the counts table is always barcode_counts.tsv")),
    stop_msgs = list(), pass = c("barcode_length", "min_length"))
  if (missing(fastq_folder) && !is.null(lg$renamed$fastq_folder)) fastq_folder <- lg$renamed$fastq_folder
  if (missing(output_dir) && !is.null(lg$renamed$output_dir)) output_dir <- lg$renamed$output_dir
  dots <- list(...)
  options <- .check_options(options)
  for (k in names(lg$options)) options[[k]] <- lg$options[[k]]
  spec <- read_barcode_spec(spec)
  # barcode_length and min_length are the spec's; an old call that gives the spec's own
  # values is accepted, anything else is refused with the reason
  for (k in c("barcode_length", "min_length")) if (!is.null(dots[[k]])) {
    v <- as.integer(spec$barcode[[if (k == "barcode_length") "length" else "min_length"]])
    if (!identical(as.integer(dots[[k]]), v))
      stop(sprintf("fastq_to_counts(%s = ) has been removed: it comes from the spec (%s: %d bp). %s", k, spec$name, v,
                   if (k == "barcode_length") "Every fragment of at least min_length is kept at its own length; choose the length used for counting with generate_count_matrix(barcode_length = )."
                   else "Fragments shorter than this cannot identify a barcode; choose the length used for counting with generate_count_matrix(barcode_length = )."),
           call. = FALSE)
    warning(sprintf("fastq_to_counts(%s = %d) has been removed; it is the spec's value anyway, so it was ignored.", k, v), call. = FALSE)
  }
  th <- .auto_threads(options$threads)
  .detail(sprintf("Step 1 settings: spec %s; fragments of at least %d bp kept (the spec's min_length); %s; %d process%s (%s).",
                  spec$name, as.integer(spec$barcode$min_length),
                  if (isFALSE(options$recursive)) "only the folder itself is searched" else "sub-folders are searched too",
                  th$n, if (th$n == 1) "" else "es", th$why),
          if (options$reads_mode != "auto") paste0(" Read layout forced to ", options$reads_mode, " for every sample.") else "")
  .fastq_to_counts_impl(fastq_folder, output_dir, spec = spec, libraries = options$libraries,
                        reads_mode = options$reads_mode, recursive = options$recursive,
                        counts_file = "barcode_counts.tsv", threads = th$n,
                        allow_single_cell = options$allow_single_cell)
}

.fastq_to_counts_impl <- function(fastq_folder_path,
                            output_dir_path,
                            spec = "SPLINTR",
                            libraries = NULL,
                            reads_mode = c("auto", "BOTH", "R1_ONLY", "R2_ONLY"),
                            min_length = NULL,
                            barcode_length = NULL,
                            recursive = NA,
                            counts_file = "barcode_counts.tsv",
                            threads = 1L,
                            allow_single_cell = FALSE) {
  spec <- read_barcode_spec(spec)
  .require_accepted(spec)
  reads_mode <- match.arg(reads_mode)
  all_libs <- names(spec$barcode$libraries)
  if (is.null(libraries)) libraries <- all_libs
  if (!all(libraries %in% all_libs))
    stop("Unknown libraries: ", paste(setdiff(libraries, all_libs), collapse = ", "),
         ". The '", spec$name, "' spec has: ", paste(all_libs, collapse = ", "))
  if (is.null(barcode_length)) barcode_length <- spec$barcode$length
  if (barcode_length != spec$barcode$length)
    stop("barcode_length must be the spec's (", spec$barcode$length, " bp).")
  if (is.null(min_length)) min_length <- spec$barcode$min_length
  if (min_length < spec$barcode$min_length)
    warning(sprintf("min_length < %d bp: %s barcodes may no longer be unique.", spec$barcode$min_length, spec$name), call. = FALSE)
  if (min_length > barcode_length) stop("min_length cannot exceed barcode_length.")
  dir.create(output_dir_path, recursive = TRUE, showWarnings = FALSE)

  fm <- pair_fastq_files(fastq_folder_path, recursive = recursive)
  und_count <- .undetermined_to_count(attr(fm, "undetermined")); n_und_files <- length(attr(fm, "undetermined"))
  # Unreadable files are reported by name and left out; the rest is counted. A whole run
  # used to stop on one empty file, and before that an empty FASTQ failed deep inside the
  # counting code with "wrong sign in 'by' argument".
  bad_r1 <- vapply(fm$file_r1, .fq_check, character(1), USE.NAMES = FALSE)
  bad_r2 <- vapply(fm$file_r2, .fq_check, character(1), USE.NAMES = FALSE)
  bad <- c(if (any(!is.na(bad_r1))) paste0(basename(fm$file_r1[!is.na(bad_r1)]), " ", bad_r1[!is.na(bad_r1)]),
           if (any(!is.na(bad_r2))) paste0(basename(fm$file_r2[!is.na(bad_r2)]), " ", bad_r2[!is.na(bad_r2)]))
  fm$file_r1[!is.na(bad_r1)] <- NA
  fm$file_r2[!is.na(bad_r2)] <- NA
  gone <- is.na(fm$file_r1) & is.na(fm$file_r2)
  if (all(gone))
    stop("None of the FASTQ files can be read, so nothing was counted. These FASTQ files cannot be read:\n  ",
         paste(utils::head(bad, 10), collapse = "\n  "), call. = FALSE)
  if (length(bad)) {
    warning("These FASTQ files cannot be read and were not counted:\n  ",
            paste(utils::head(bad, 10), collapse = "\n  "),
            if (length(bad) > 10) paste0("\n  ... and ", length(bad) - 10, " more") else "",
            if (any(gone)) paste0("\nSamples left out: ", paste(unique(fm$sample_name[gone]), collapse = ", ")) else "",
            "\nRe-copy or remove them to count them.", call. = FALSE)
  }
  fm <- fm[!gone, , drop = FALSE]
  fm$file_index <- seq_len(nrow(fm)) - 1L
  spec_r <- names(spec$reads)
  user_mode <- reads_mode
  threads <- .n_threads(threads, nrow(fm))
  # ---- read layout, per sample ---------------------------------------------------------
  # Decided from the reads, not from the file names: which file carries which anchor, how
  # long the reads are and how much of the barcode each read can hold. This is what lets
  # one folder mix R1-only, R2-only and paired samples, and survive R1/R2 swapped or
  # reverse-complemented libraries. The first reads of every file are read once, here.
  sn <- .sniff_rows(fm, spec, threads)
  # INS-025 item 1: a 10x single-cell library is stopped before anything else is done
  if (is.null(spec$cell_barcode) && all(c("R1", "R2") %in% spec_r)) {
    sc <- .single_cell_rows(fm, sn)
    if (any(sc)) {
      ex <- which(sc)
      desc <- vapply(ex, function(i) {
        x1 <- sn[[i]]$x1; x2 <- sn[[i]]$x2
        sprintf("%s (R1 %d bp, %.0f%% of reads carry vector sequence; R2 %d bp, %.0f%%)", fm$sample_name[i],
                round(x1["len"]), 100 * x1["any"], round(x2["len"]), 100 * x2["any"])
      }, character(1))
      judged <- sum(vapply(seq_len(nrow(fm)), function(i) !is.na(fm$file_r1[i]) && !is.na(fm$file_r2[i]) &&
                             sn[[i]]$x1["n"] >= .FEW_READS && sn[[i]]$x2["n"] >= .FEW_READS, logical(1)))
      msg <- paste0(sum(sc), " of the ", judged, " paired samples with enough reads to judge (", .FEW_READS,
                    " or more; ", nrow(fm), " samples in all) look like a 10x single-cell barcode library: one read is ",
                    "cell-barcode length (26-28 bp) and carries no vector sequence, the other carries the barcode. ",
                    "For example: ", paste(utils::head(desc, 3), collapse = "; "),
                    ". Counting them as bulk would pool all cells into one count per barcode. ",
                    "This version of Klonetix counts bulk barcode libraries only.")
      if (!isTRUE(allow_single_cell)) stop(msg, " Set allow_single_cell = TRUE to count them as bulk anyway.", call. = FALSE)
      warning(msg, call. = FALSE)
    }
  }
  lay <- .detect_layout(fm, spec, user_mode, barcode_length, min_length, sn, threads)
  fm$file_r1 <- lay$use_r1; fm$file_r2 <- lay$use_r2
  # files that are not one sample's pair of reads are counted as samples of their own, under
  # their full file names (INS-025: never merge or rename on a guess)
  if (any(lay$split)) {
    sp <- which(lay$split)
    extra <- fm[sp, , drop = FALSE]
    r2type <- lay$split_mode[sp] == "R2_ONLY"
    extra$file_r1 <- ifelse(r2type, NA, lay$split_file[sp]); extra$file_r2 <- ifelse(r2type, lay$split_file[sp], NA)
    extra$sample_name <- lay$split_name2[sp]
    old <- fm$sample_name[sp]
    fm$sample_name[sp] <- lay$split_name1[sp]
    lay2 <- lay[sp, , drop = FALSE]
    lay2$mode <- lay2$split_mode
    lay2$cover_R1 <- NA_real_; lay2$cover_R2 <- NA_real_
    lay2$words <- lay2$split_words; lay2$both_orient <- FALSE
    lay2$unused_file <- NA_character_; lay2$unused_reads <- NA_real_
    why <- ifelse(is.na(lay$split_why[sp]), "both files carry the same read", lay$split_why[sp])
    message("Not one sample's pair of reads, so counted as separate samples under their full names: ",
            paste(sprintf("%s + %s (named '%s' by its files; %s)", fm$sample_name[sp], extra$sample_name, old, why),
                  collapse = "; "), ".")
    fm <- rbind(fm, extra); lay <- rbind(lay, lay2)
    fm$file_index <- seq_len(nrow(fm)) - 1L
  }
  modes <- lay$mode
  need_missing <- vapply(seq_along(modes), function(i)
    !all(switch(modes[i], BOTH = c("R1", "R2"), R1_ONLY = "R1", R2_ONLY = "R2") %in% spec_r), logical(1))
  if (any(need_missing))
    stop("reads_mode needs a read the '", spec$name, "' spec does not describe (it describes ",
         paste(spec_r, collapse = "/"), ").", call. = FALSE)
  r1 <- ifelse(is.na(fm$file_r1), "", fm$file_r1)
  r2 <- ifelse(is.na(fm$file_r2), "", fm$file_r2)

  # extraction tasks: one per row, plus a second pass with the roles swapped for rows whose
  # reads come in both orientations (INS-025 item 3; a read carries one anchor, so no read
  # is counted twice)
  task_row <- seq_len(nrow(fm)); t1 <- r1; t2 <- r2; tm <- modes
  bo <- which(lay$both_orient)
  if (length(bo)) {
    task_row <- c(task_row, bo)
    t1 <- c(t1, ifelse(modes[bo] == "R1_ONLY", "", ifelse(modes[bo] == "R2_ONLY", r2[bo], r2[bo])))
    t2 <- c(t2, ifelse(modes[bo] == "R1_ONLY", r1[bo], ifelse(modes[bo] == "R2_ONLY", "", r1[bo])))
    tm <- c(tm, ifelse(modes[bo] == "R1_ONLY", "R2_ONLY", ifelse(modes[bo] == "R2_ONLY", "R1_ONLY", "BOTH")))
  }
  ea <- .spec_engine_args(spec, libraries)
  threads <- .n_threads(threads, length(task_row) + length(und_count))
  message("Finding the ", spec$name, " barcode in the reads of ", length(unique(fm$sample_name)), " sample(s)",
          if (nrow(fm) > length(unique(fm$sample_name))) paste0(" (", nrow(fm), " sets of files)") else "",
          if (threads > 1) paste0(", ", threads, " in parallel") else "", " ...")
  run_one <- function(j) extract_barcodes_cpp(t1[j], t2[j], tm[j], as.integer(barcode_length), as.integer(min_length),
                                              ea$r1$anchor, ea$r1$mm, ea$r1$start, ea$r1$reverse, ea$r1$after,
                                              ea$r2$anchor, ea$r2$mm, ea$r2$start, ea$r2$reverse, ea$r2$after,
                                              ea$lib_names, ea$lib_patterns, 0L, 0L, 0L, 0L, 0L, 0L, ea$pattern_mm)
  # the Undetermined reads are counted alongside the extraction, so they cost no extra time
  nj <- length(task_row)
  job <- function(j) if (j <= nj) try(run_one(j), silent = TRUE) else
    tryCatch(.fq_facts(und_count[j - nj])$reads, error = function(e) NA_real_)
  all_jobs <- c(seq_len(nj), nj + seq_along(und_count))
  res_all <- if (threads > 1) parallel::mclapply(all_jobs, job, mc.cores = threads, mc.preschedule = FALSE)
             else lapply(all_jobs, job)
  parts <- res_all[seq_len(nj)]
  if (length(und_count)) {
    nu <- vapply(res_all[nj + seq_along(und_count)], function(x) if (is.numeric(x)) x else NA_real_, numeric(1))
    message("Undetermined, not counted (no sample): ",
            paste(sprintf("%s %s reads", basename(und_count), format(nu, big.mark = ",", scientific = FALSE, trim = TRUE)),
                  collapse = "; "), if (length(und_count) < n_und_files)
              " (its R2 file holds the same reads)" else "", ".")
  }
  bad_task <- vapply(parts, function(x) inherits(x, "try-error") || is.null(x), logical(1))
  failed <- vapply(seq_len(nrow(fm)), function(i) any(bad_task[task_row == i]), logical(1))
  if (all(failed)) stop("Extraction failed for every sample: ", trimws(as.character(parts[[1]])), call. = FALSE)
  if (any(failed))
    warning("These samples could not be read and were not counted: ",
            paste(sprintf("%s (%s)", fm$sample_name[failed],
                          vapply(which(failed), function(i) trimws(as.character(parts[[which(task_row == i)[1]]]))[1], "")),
                  collapse = "; "), call. = FALSE)
  for (j in which(!bad_task)) {
    i <- task_row[j]
    parts[[j]]$counts$file_index <- rep(i - 1L, nrow(parts[[j]]$counts))
    parts[[j]]$stats$file_index <- i - 1L
  }
  ok_main <- which(!bad_task & seq_along(task_row) <= nrow(fm) & !failed[task_row])
  ok_extra <- which(!bad_task & seq_along(task_row) > nrow(fm) & !failed[task_row])
  counts <- data.table::rbindlist(lapply(parts[c(ok_main, ok_extra)], `[[`, "counts"))
  if (length(ok_extra) && nrow(counts))
    counts <- counts[, list(count = sum(count)), by = c("file_index", "barcode_sequence", "end", "length", "FP")]
  counts <- as.data.frame(counts)
  if (!nrow(counts)) counts <- data.frame(file_index = integer(), count = integer(), barcode_sequence = character(),
                                          end = character(), length = integer(), FP = character())
  stats <- as.data.frame(data.table::rbindlist(lapply(parts[ok_main], `[[`, "stats")))
  for (j in ok_extra) {                 # the second pass read the same reads: add what it kept
    k <- match(parts[[j]]$stats$file_index, stats$file_index)
    for (v in c("kept", "kept_full_length", "kept_pattern_mismatch")) stats[[v]][k] <- stats[[v]][k] + parts[[j]]$stats[[v]]
  }
  fm <- fm[!failed, , drop = FALSE]; lay <- lay[!failed, , drop = FALSE]
  reads_mode <- modes[!failed]
  counts$sample_name <- fm$sample_name[match(counts$file_index, fm$file_index)]
  counts <- counts[, c("file_index", "sample_name", "count", "barcode_sequence", "end", "length", "FP")]
  fm_out <- merge(fm, stats, by = "file_index", sort = TRUE)
  fm_out$layout <- .describe_layout(fm_out, barcode_length)
  fm_out$reads_mode <- reads_mode[match(fm_out$file_index, fm$file_index)]
  fm_out$layout_words <- lay$words[match(fm_out$file_index, fm$file_index)]
  fm_out$swapped <- lay$swapped[match(fm_out$file_index, fm$file_index)]
  fm_out$both_orientations <- lay$both_orient[match(fm_out$file_index, fm$file_index)]
  fm_out$unused_file <- lay$unused_file[match(fm_out$file_index, fm$file_index)]
  fm_out$unused_reads <- lay$unused_reads[match(fm_out$file_index, fm$file_index)]
  # median barcode bases each read holds after its anchor (uncapped); the report uses these
  # to judge whether a full-length barcode is possible for this layout
  fm_out$cover_R1 <- lay$cover_R1[match(fm_out$file_index, fm$file_index)]
  fm_out$cover_R2 <- lay$cover_R2[match(fm_out$file_index, fm$file_index)]
  fm_out$spec <- spec$name

  data.table::fwrite(counts, file.path(output_dir_path, counts_file), sep = "\t")
  data.table::fwrite(fm_out, file.path(output_dir_path, "file_index_map.txt"), sep = "\t")
  sp <- spec; sp$source <- NULL; class(sp) <- NULL
  sp$klonetix_version <- as.character(utils::packageVersion("Klonetix"))
  yaml::write_yaml(sp, file.path(output_dir_path, "barcode_spec_used.yaml"))

  nc <- .reads_not_counted(fm_out)
  data.table::fwrite(nc, file.path(output_dir_path, "reads_not_counted.tsv"), sep = "\t")
  .report_extraction(fm_out, nc)
  if (nrow(counts) == 0)
    warning("No barcodes were extracted. Check the read layout and the spec (see file_index_map.txt: anchor_R1 / anchor_R2 columns).", call. = FALSE)
  attr(counts, "stats") <- fm_out
  attr(counts, "spec") <- spec
  invisible(counts)
}

# number of worker processes: forked workers on macOS/Linux, one on Windows
.n_threads <- function(threads, n_tasks) {
  threads <- suppressWarnings(as.integer(threads))
  if (is.na(threads) || threads < 1L) threads <- 1L
  if (.Platform$OS.type == "windows") threads <- 1L
  max(1L, min(threads, n_tasks, parallel::detectCores(logical = FALSE), na.rm = TRUE))
}

.describe_layout <- function(st, L) {
  r1 <- round(st$mean_len_R1); r2 <- round(st$mean_len_R2)
  paste0(ifelse(is.na(r1) | r1 == 0, "-", r1), "/", ifelse(is.na(r2) | r2 == 0, "-", r2))
}

# INS-025: every read that is not counted is accounted for, by file. One row per sample's file
# set: reads, reads counted, reads not counted and why; plus every file set aside as the
# barcode-less read of a proven pair (its reads are not counted either).
.reads_not_counted <- function(st) {
  files <- ifelse(is.na(st$file_r1) | !nzchar(st$file_r1), basename(st$file_r2),
                  ifelse(is.na(st$file_r2) | !nzchar(st$file_r2), basename(st$file_r1),
                         paste(basename(st$file_r1), basename(st$file_r2), sep = " + ")))
  g <- function(v) if (is.null(st[[v]])) rep(0, nrow(st)) else as.numeric(st[[v]])
  not <- pmax(0, g("reads") - g("kept"))
  # the extractor counts a read with no anchor and a read with too little barcode after its
  # anchor together (too_short); for a single read the two are told apart by the anchor count
  md <- if (is.null(st$reads_mode)) rep("BOTH", nrow(st)) else st$reads_mode
  anch <- ifelse(md == "R1_ONLY", g("anchor_R1"), ifelse(md == "R2_ONLY", g("anchor_R2"), NA))
  # (a read that fails the check after the anchor is counted in failed_after and in too_short)
  no_anchor <- pmax(0, g("reads") - anch - g("failed_after"))
  short <- ifelse(is.na(no_anchor), pmax(0, not - g("contains_N") - g("failed_pattern")),
                  pmax(0, g("too_short") - g("failed_after") - no_anchor))
  after <- ifelse(is.na(no_anchor), NA, g("failed_after"))
  parts <- cbind(too_short = short, no_barcode_after_anchor = after,
                 contains_N = g("contains_N"), breaks_library_pattern = g("failed_pattern"))
  both <- if (is.null(st$both_orientations)) rep(FALSE, nrow(st)) else st$both_orientations %in% TRUE
  parts[both, ] <- NA; no_anchor[both] <- NA
  dam <- (if (!is.null(st$damaged_R1)) st$damaged_R1 else FALSE) | (if (!is.null(st$damaged_R2)) st$damaged_R2 else FALSE)
  out <- data.frame(sample_name = st$sample_name, file = files, reads = g("reads"), counted = g("kept"),
                    not_counted = not, no_anchor = no_anchor, parts, damaged_file = dam,
                    note = ifelse(dam, "file ends early: reads after the damage are not in the file", ""),
                    stringsAsFactors = FALSE)
  if (!is.null(st$unused_file) && any(!is.na(st$unused_file))) {
    u <- which(!is.na(st$unused_file))
    out <- rbind(out, data.frame(sample_name = st$sample_name[u], file = basename(st$unused_file[u]),
                                 reads = as.numeric(st$unused_reads[u]), counted = 0, not_counted = as.numeric(st$unused_reads[u]),
                                 no_anchor = as.numeric(st$unused_reads[u]), too_short = 0, no_barcode_after_anchor = 0,
                                 contains_N = 0, breaks_library_pattern = 0, damaged_file = FALSE,
                                 note = "the other read of the pair: carries no barcode anchor, not used",
                                 stringsAsFactors = FALSE))
  }
  out[order(-out$not_counted), , drop = FALSE]
}

.report_extraction <- function(st, nc = .reads_not_counted(st), max_lines = 20L) {
  tot <- sum(st$reads); kept <- sum(st$kept)
  ns <- length(unique(st$sample_name))
  message(sprintf("Reads in the files: %s; reads with a barcode: %s (%.1f%%).",
                  format(tot, big.mark = ","), format(kept, big.mark = ","), 100 * kept / max(tot, 1)))
  # INS-033: the full-length share is 0% whenever the reads are shorter than the barcode
  # (75 bp reads, INS-022), which reads as a fault; it is a developer's number
  .detail(sprintf("Full length: %.1f%% of reads with a barcode.", 100 * sum(st$kept_full_length) / max(kept, 1)))
  words <- if (!is.null(st$layout_words)) st$layout_words else st$layout
  tab <- sort(table(words[!duplicated(st$sample_name)]), decreasing = TRUE)
  message("Read layout, found from the reads of each sample:\n",
          paste(sprintf("  %d sample%s: %s", as.integer(tab), ifelse(tab == 1, "", "s"), names(tab)), collapse = "\n"))
  if (any(st$R1_R2_out_of_sync)) warning("R1 and R2 have different numbers of reads for: ",
                                         paste(st$sample_name[st$R1_R2_out_of_sync], collapse = ", "),
                                         ". Reads were paired in file order up to the shorter file.", call. = FALSE)
  dam <- (if (!is.null(st$damaged_R1)) st$damaged_R1 else FALSE) | (if (!is.null(st$damaged_R2)) st$damaged_R2 else FALSE)
  if (any(dam))
    warning("These files end in the middle of a read or are damaged (truncated or corrupt copy): ",
            paste(sprintf("%s (%s reads counted before the damage)", st$sample_name[dam],
                          format(st$reads[dam], big.mark = ",")), collapse = ", "),
            ". Re-copy them to count them in full.", call. = FALSE)
  # INS-025: no silent read loss. Every file with reads that gave no barcode is named, with the number.
  nz <- nc[nc$not_counted > 0, , drop = FALSE]
  if (nrow(nz)) {
    f <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
    why <- function(r) {
      if (nzchar(r$note)) return(r$note)
      if (is.na(r$too_short)) return("no barcode in either orientation")
      v <- c(`no barcode anchor` = r$no_anchor,
             `too short` = r$too_short, `nothing after the anchor` = r$no_barcode_after_anchor,
             `contains N` = r$contains_N, `anchor but not a barcode` = r$breaks_library_pattern)
      if (is.na(r$no_anchor)) names(v)[2] <- "no anchor in either read, or too short"
      v <- v[!is.na(v) & v > 0]; paste(sprintf("%s %s", names(v), f(v)), collapse = ", ")
    }
    # INS-033: every file is still in reads_not_counted.tsv (INS-025: no silent loss), and
    # every file losing 10% or more is named here; the rest are counted in one line
    big <- nz[nz$not_counted / pmax(nz$reads, 1) >= 0.10, , drop = FALSE]
    if (isTRUE(getOption("klonetix.verbose", FALSE))) big <- nz
    big <- big[seq_len(min(nrow(big), max_lines)), , drop = FALSE]
    lines <- vapply(seq_len(nrow(big)), function(i) { r <- big[i, ]
      sprintf("  %s: %s of %s reads (%.1f%%): %s", r$file, f(r$not_counted), f(r$reads),
              100 * r$not_counted / max(r$reads, 1), why(r)) }, character(1))
    rest <- nrow(nz) - nrow(big)
    message(sprintf("Reads with no usable barcode: %s of %s (%.1f%%), in %d file%s; every file is listed in reads_not_counted.tsv.",
                    f(sum(nz$not_counted)), f(sum(nc$reads)), 100 * sum(nz$not_counted) / max(sum(nc$reads), 1),
                    nrow(nz), if (nrow(nz) == 1) "" else "s"),
            if (length(lines)) paste0(" Files losing 10% or more:\n", paste(lines, collapse = "\n")) else "",
            if (rest > 0 && length(lines)) sprintf("\n  %d other file%s lose%s less than 10%% each.", rest,
                                                  if (rest == 1) "" else "s", if (rest == 1) "s" else "") else "")
  }
}

