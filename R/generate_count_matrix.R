#' Generate the barcode count object (SummarizedExperiment)
#'
#' Turns the output folder of [fastq_to_counts()] into a barcode-by-sample
#' [SummarizedExperiment::SummarizedExperiment]. Barcodes are assigned in steps:
#'
#' 1. **Reference first** (if `reference` is given): a read whose window matches exactly
#'    one library entry's window gets that entry (`ref_exact` for a full-length read
#'    identical to it, else `ref_unique_partial`). A window that several entries share is
#'    resolved when only one of them (or a known mix) is seen elsewhere in the data;
#'    otherwise it is kept as one `ref_ambiguous` row named by the shared window.
#' 2. **Starcode** (`starcode = TRUE`): all reads are clustered together, pooled over all
#'    samples, so every sample gets the same names. Error copies join their reference
#'    parent, or the shared window they cluster under (`starcode_merged`).
#' 3. **Reference-free**: a Starcode cluster with no reference parent is a `de_novo`
#'    barcode, named by its window. With a reference, a cluster within the Starcode
#'    distance of exactly one entry is assigned to it (`ref_mismatch`). Read count alone
#'    never removes a barcode (`accept_rule = "structure"`, the default); with a reference
#'    and `outside_reference = "reject"` (the default) a de novo barcode seen in only one
#'    library (one column) is removed as a misread.
#' 4. **Satellites**: a de novo barcode whose window is within `barcode_length / 6`
#'    mismatches of a clone holding at least 100 times its reads in every sample where it
#'    occurs is an error copy of that clone, and its reads are added to it
#'    (`satellite_merged`).
#'
#' Without a reference, steps 2-4 alone give a reference-free analysis.
#'
#' **Barcode length: one number for every step.** Every comparison is made on one
#' common window of `barcode_length` bp (minimum: the spec's `min_length`, 40 for
#' SPLINTR): the reference match, Starcode, the near-reference step, the name of a
#' de novo barcode and the satellite test. No step compares sequences of different
#' lengths. `"auto"` picks the longest length that keeps at least 95% of the reads
#' of every sample. Reads shorter than the window are discarded and counted per
#' sample.
#'
#' The length has a cost either way, and the run prints it before counting (and
#' stores it in `metadata(se)$params`): a longer length discards more reads, a
#' shorter one leaves more reference entries that share their first (or last)
#' `barcode_length` bases and so cannot be told apart by any read.
#'
#' **Decided from the data and printed**: the barcode spec (from the
#' `barcode_spec_used.yaml` that [fastq_to_counts()] writes next to the counts; it stops
#' if there is none, rather than guessing), the libraries counted (those with at least 5%
#' of the barcode reads), the Starcode settings (message passing, the spec's ratio), the
#' satellite distance, the number of processes, and which samples have few reads.
#' Samples with fewer than `min_reads_sample` (1000) assigned reads are **kept** and
#' flagged in `colData$low_reads`; removing them is a later step's decision. Sample
#' metadata is added afterwards with [add_sample_sheet()].
#'
#' **Reference check.** With a reference, pairs of reference entries 1-2 bases apart that
#' both appear in the data are listed with their reads per sample. A pair in which the
#' smaller holds at most 1% of the larger in total and passes the satellite test in every
#' sample where it has reads looks like an error copy **in the reference list**. Klonetix
#' does not merge it: the table is written to `reference_check.tsv` next to the counts
#' (and stored in `metadata(se)$reference_check`) with the [merge_barcodes()] call that
#' would.
#'
#' @param counts The output folder of [fastq_to_counts()], or the path to its counts table,
#'   or the data.frame it returns.
#' @param reference Optional reference library: path to FASTA/CSV, or the
#'   output of [prepare_reference()].
#' @param barcode_length The one length used everywhere: `"auto"` or an integer
#'   between the spec's `min_length` and `length` (40-60 for SPLINTR). Reads
#'   shorter than it are discarded and counted per sample. A length that keeps fewer
#'   than half of the reads stops with the length that would work.
#' @param starcode Use Starcode error-correction clustering (message passing: a read joins
#'   a parent only if the parent has at least the spec's `starcode_ratio`, 5 for SPLINTR,
#'   times its reads).
#' @param starcode_ratio How much larger a barcode must be for a smaller one within
#'   `starcode_distance` to be merged into it as its error copy: `"auto"` (the spec's value, 5
#'   for SPLINTR) or a number. A higher value merges less.
#' @param starcode_distance Maximum distance; `"auto"` = the spec's value if it gives a
#'   number, else 1 for windows shorter than 50 bp and 2 otherwise.
#' @param options Settings normally decided from the data; see [klonetix_options()]
#'   (`libraries`, `threads`, `outside_reference`, `accept_rule`, `min_reads_barcode`,
#'   `satellite_ratio`, `satellite_scope`, `min_reads_sample` act here).
#' @param ... Old argument names, accepted for one version with a warning: `Counts_file`
#'   (now `counts`), `use_starcode` (now `starcode`), `min_length` (now `barcode_length`),
#'   `FileNames` (now found next to the counts), `spec` (now read from the yaml next to
#'   the counts; used only when there is none), `fp` (now `klonetix_options(libraries)`),
#'   and `accept_rule`, `outside_reference`, `min_reads_barcode`, `min_reads_sample`,
#'   `satellite_ratio`, `satellite_scope`, `threads` (now in [klonetix_options()]).
#'   Removed: `sample_sheet` (use [add_sample_sheet()]), `replicate_pattern`,
#'   `starcode_algorithm`, `min_reads_denovo`, `min_samples_denovo`, `satellite_distance`.
#' @return A `SummarizedExperiment` with assay `counts`, barcode annotation in
#'   `rowData`, sample annotation in `colData` and QC tables in `metadata`:
#'   `assignment_summary` (reads per sample by what happened to them), `extraction_stats`
#'   (step 1 per file), `library_reads` (barcode reads per sample in every library found,
#'   `counted` TRUE for the libraries in the matrix) and `reference_check`.
#' @export
generate_count_matrix <- function(counts,
                                  reference = NULL,
                                  barcode_length = "auto",
                                  starcode = TRUE,
                                  starcode_distance = "auto",
                                  starcode_ratio = "auto",
                                  options = klonetix_options(),
                                  ...) {
  # 0.7.12: a log file next to the counts (generate_count_matrix_log.txt)
  if (is.null(getOption("klonetix.log_con")) && !missing(counts) && is.character(counts) && length(counts) == 1) {
    dir <- if (dir.exists(counts)) counts else dirname(counts)
    if (dir.exists(dir) && file.access(dir, 2) == 0)
      return(.with_log(file.path(dir, "generate_count_matrix_log.txt"), generate_count_matrix,
                       c(list(counts = counts, reference = reference, barcode_length = barcode_length,
                              starcode = starcode, starcode_distance = starcode_distance,
                              starcode_ratio = starcode_ratio, options = options), list(...)),
                       match.call()))
  }
  # 0.7.9: data.table prints "Processed N groups out of N ..." in an interactive session when a
  # grouped step takes a few seconds; it means nothing to a user
  old_dt <- options(datatable.showProgress = FALSE); on.exit(options(old_dt), add = TRUE)
  lg <- .legacy_args(list(...), "generate_count_matrix",
    renamed = c(Counts_file = "counts", use_starcode = "starcode", min_length = "barcode_length",
                FileNames = "FileNames", spec = "spec"),
    to_options = c(fp = "libraries", accept_rule = "accept_rule", outside_reference = "outside_reference",
                   min_reads_barcode = "min_reads_barcode", min_reads_sample = "min_reads_sample",
                   satellite_ratio = "satellite_ratio", satellite_scope = "satellite_scope", threads = "threads"),
    fixed = list(replicate_pattern = .why("[_.-]?(PCR|pcr|Pcr)[0-9]+$", "colData$replicate is read from a trailing PCR<n>"),
                 starcode_algorithm = .why("message_passing", "message passing"),
                 satellite_distance = .why("auto", "barcode_length / 6")),
    stop_msgs = list(sample_sheet = "Add sample metadata to the result with add_sample_sheet(se, sheet)."),
    pass = c("min_reads_denovo", "min_samples_denovo"))
  if (missing(counts)) {
    if (is.null(lg$renamed$counts)) stop("generate_count_matrix() needs `counts`: the output folder of fastq_to_counts().", call. = FALSE)
    counts <- lg$renamed$counts
  }
  if (!is.null(lg$renamed$starcode)) starcode <- lg$renamed$starcode
  if (!is.null(lg$renamed$barcode_length)) {
    if (!missing(barcode_length) && !identical(barcode_length, lg$renamed$barcode_length))
      stop("Give barcode_length only; min_length is its deprecated alias and the two differ.", call. = FALSE)
    barcode_length <- lg$renamed$barcode_length
  }
  options <- .check_options(options)
  for (k in names(lg$options)) if (!is.null(lg$options[[k]])) options[[k]] <- lg$options[[k]]
  Counts_file <- counts; FileNames <- lg$renamed$FileNames; use_starcode <- isTRUE(starcode)
  fp <- options$libraries
  accept_rule <- options$accept_rule; outside_reference <- options$outside_reference
  satellite_ratio <- options$satellite_ratio; satellite_scope <- options$satellite_scope
  min_reads_sample <- options$min_reads_sample
  min_reads_denovo <- 10L; min_samples_denovo <- 2L; satellite_distance <- "auto"
  # the de novo thresholds act only under accept_rule = "read_count", where they are the
  # pre-0.5.0 values 10 and 2; under "structure" they never did anything (INS-030)
  for (k in intersect(names(lg$pass), c("min_reads_denovo", "min_samples_denovo"))) {
    v <- lg$pass[[k]]; def <- if (k == "min_reads_denovo") 10 else 2
    if (identical(accept_rule, "read_count") && !isTRUE(all.equal(as.numeric(v), def)))
      stop(sprintf("generate_count_matrix(%s = ) has been removed: accept_rule = \"read_count\" reproduces the pre-0.5.0 rule, which used %d.", k, def), call. = FALSE)
    warning(sprintf("generate_count_matrix(%s = ) has been removed; %s, so it was ignored.", k,
                    if (identical(accept_rule, "read_count")) sprintf("%d is the value the read_count rule uses", def)
                    else "it has no effect under accept_rule = \"structure\""), call. = FALSE)
  }
  replicate_pattern <- "[_.-]?(PCR|pcr|Pcr)[0-9]+$"; starcode_algorithm <- "message_passing"
  th <- .auto_threads(options$threads); threads <- th$n
  length_given <- !identical(barcode_length, "auto")
  # accept_rule = "read_count" exists so that an analysis done before 0.5.0 can be
  # reproduced, and that promise is only kept if the ENTRY-level cutoff comes back too.
  # Restoring just the de novo thresholds left 8 artefacts in the CellTag end-to-end case
  # where the pre-0.5.0 code left 3, which is a different answer, not the old one. So
  # unless the caller gives min_reads_barcode, this mode uses the pre-0.5.0 default of 10.
  min_reads_barcode <- options$min_reads_barcode
  if (is.null(min_reads_barcode)) {
    min_reads_barcode <- if (identical(accept_rule, "read_count")) 10L else 0
    if (identical(accept_rule, "read_count"))
      message("accept_rule = \"read_count\": min_reads_barcode is 10, as before 0.5.0. ",
              "Give klonetix_options(min_reads_barcode = ) to change it.")
  }
  # a folder written by fastq_to_counts(): find the counts table and file map in it
  if (is.character(Counts_file) && length(Counts_file) == 1 && dir.exists(Counts_file)) {
    d <- Counts_file
    cand <- file.path(d, c("barcode_counts.tsv", "SPLINTR_counts.tsv"))
    if (!any(file.exists(cand))) stop("No counts table (barcode_counts.tsv or SPLINTR_counts.tsv) in ", d,
                                      ". Run fastq_to_counts() with this folder as output first.", call. = FALSE)
    Counts_file <- cand[file.exists(cand)][1]
  } else if (is.character(Counts_file) && !file.exists(Counts_file)) {
    d <- dirname(Counts_file)
    alt <- file.path(d, c("barcode_counts.tsv", "SPLINTR_counts.tsv"))
    alt <- alt[file.exists(alt)]
    stop("Counts file not found: ", Counts_file,
         if (length(alt)) paste0(". Did you mean ", alt[1], "? You can also pass the folder ", d, ".") else "", call. = FALSE)
  }
  # the file map always sits next to the counts table (FileNames used to be asked for)
  if (is.character(Counts_file) && is.null(FileNames) && file.exists(file.path(dirname(Counts_file), "file_index_map.txt")))
    FileNames <- file.path(dirname(Counts_file), "file_index_map.txt")
  # ---- the spec: from what step 1 wrote, never a silent guess (INS-030) ----------------
  spec_src <- NULL
  if (is.data.frame(Counts_file) && !is.null(attr(Counts_file, "spec"))) {
    spec <- attr(Counts_file, "spec"); spec_src <- "the counts object"
  } else if (is.character(Counts_file) && file.exists(file.path(dirname(Counts_file), "barcode_spec_used.yaml"))) {
    spec <- file.path(dirname(Counts_file), "barcode_spec_used.yaml"); spec_src <- "barcode_spec_used.yaml next to the counts"
  } else if (!is.null(lg$renamed$spec)) {
    spec <- lg$renamed$spec; spec_src <- "the deprecated spec argument"
  } else if (is.character(Counts_file) && basename(Counts_file) == "SPLINTR_counts.tsv") {
    spec <- "SPLINTR"; spec_src <- "the table's name, SPLINTR_counts.tsv, which only the SPLINTR counter writes"
  } else {
    stop("Cannot tell which barcode technology these counts are: there is no barcode_spec_used.yaml next to them. ",
         "Pass the output folder of fastq_to_counts(), which writes it, or rerun fastq_to_counts() on the FASTQ files.",
         call. = FALSE)
  }
  spec <- read_barcode_spec(spec)
  if (!is.null(lg$renamed$spec) && !identical(spec_src, "the deprecated spec argument") &&
      !identical(read_barcode_spec(lg$renamed$spec)$name, spec$name))
    stop(sprintf("spec = '%s' disagrees with the spec the counts were extracted with (%s, from %s).",
                 read_barcode_spec(lg$renamed$spec)$name, spec$name, spec_src), call. = FALSE)
  if (identical(starcode_ratio, "auto")) {
    starcode_ratio <- suppressWarnings(as.numeric(spec$error_correction$starcode_ratio))
    if (!length(starcode_ratio) || is.na(starcode_ratio)) starcode_ratio <- 5
  } else {
    starcode_ratio <- suppressWarnings(as.numeric(starcode_ratio))
    if (length(starcode_ratio) != 1 || is.na(starcode_ratio) || starcode_ratio < 1)
      stop("starcode_ratio must be \"auto\" or a number of at least 1.", call. = FALSE)
  }
  .detail(sprintf("Spec %s (from %s); %d process%s (%s).", spec$name, spec_src, threads,
                  if (threads == 1) "" else "es", th$why))
  Lmax <- as.integer(spec$barcode$length); Lmin <- as.integer(spec$barcode$min_length)
  libs <- names(spec$barcode$libraries)
  auto_fp <- is.null(fp)
  if (!auto_fp && !all(fp %in% libs)) stop("libraries must be among the spec's libraries: ", paste(libs, collapse = ", "))

  # ---- read inputs -----------------------------------------------------------
  stats <- NULL
  if (is.data.frame(Counts_file)) {
    raw <- data.table::as.data.table(Counts_file)
    stats <- attr(Counts_file, "stats")
  } else {
    raw <- .fread_text(Counts_file, fill = TRUE)
  }
  if (!is.null(FileNames)) {
    stats <- if (is.data.frame(FileNames)) data.table::as.data.table(FileNames) else .fread_text(FileNames, quote = "")
  }
  raw <- .standardise_counts(raw, stats, Lmax = Lmax, default_lib = libs[1])

  # ---- fluorescent-protein filter --------------------------------------------
  fp_tab <- raw[, list(reads = sum(count)), by = c("sample_name", "FP")]
  if (auto_fp) {
    # the libraries actually present: >= 5% of barcode reads, else the largest
    tot <- fp_tab[, list(reads = sum(reads)), by = FP][order(-reads)]
    tot[, share := reads / sum(reads)]
    fp <- tot[share >= 0.05, FP]
    if (!length(fp)) fp <- tot$FP[1]
    if (length(libs) > 1)
      message("Barcode libraries in the reads: ", paste(sprintf("%s %.1f%%", .lib_words(tot$FP), 100 * tot$share), collapse = ", "),
              "; counting ", paste(.lib_words(fp), collapse = " + "), ".")
  } else {
    sh <- fp_tab[, list(reads = sum(reads)), by = FP][, share := reads / sum(reads)]
    if (sum(sh[FP %in% fp, share]) < 0.5)
      warning(sprintf("Only %.1f%% of barcode reads are %s; most are %s. Set fp = NULL to choose automatically.",
                      100 * sum(sh[FP %in% fp, share]), paste(fp, collapse = "+"),
                      sh[!FP %in% fp][order(-reads), FP][1]), call. = FALSE)
  }
  # samples whose main library is not the run's main library (a different
  # population, a swap or contamination) are worth knowing about
  if (length(unique(fp_tab$FP)) > 1) {
    run_main <- fp_tab[, list(reads = sum(reads)), by = FP][order(-reads)]$FP[1]
    smain <- fp_tab[order(-reads)][, list(main = FP[1], share = reads[1] / sum(reads)), by = sample_name]
    odd <- smain[main != run_main & share > 0.5]
    if (nrow(odd))
      message(sprintf("%d sample(s) are mostly %s rather than %s: %s%s", nrow(odd),
                      paste(.lib_words(unique(odd$main)), collapse = "/"), .lib_words(run_main),
                      paste(sprintf("%s (%.0f%%)", head(odd$sample_name, 6), 100 * head(odd$share, 6)), collapse = ", "),
                      if (nrow(odd) > 6) ", ..." else ""),
              if (!all(odd$main %in% fp)) paste0(". They lose most reads with fp = ", paste(fp, collapse = "+"), ".") else ".")
  }
  raw <- raw[FP %in% fp]
  if (nrow(raw) == 0) {
    have <- fp_tab[, list(reads = sum(reads)), by = FP][order(-reads)]
    if (!nrow(have) || sum(have$reads) == 0) {
      # The usual cause is not a wrong library but reads that do not match the technology at all:
      # the wrong spec, R1 and R2 the wrong way round, the adapter at the other end, or an empty file.
      stop("No barcodes were found in any read, so there is nothing to count.\n",
           "This happens when the reads do not match the technology: the wrong `spec` for this library, ",
           "R1 and R2 given the wrong way round, or reads that are not barcode amplicons at all.\n",
           "Check that `spec` is the barcode library of these cells (spec = \"SPLINTR\" for SPLINTR) ",
           "and look at the per-sample extraction ",
           "statistics in the extraction folder, which record how many reads had the anchor.", call. = FALSE)
    }
    stop("No reads for fp = ", paste(fp, collapse = ","), ", the fluorescent-protein library you asked for. ",
         "The reads that were found belong to: ",
         paste(sprintf("%s (%s reads)", have$FP, format(have$reads, big.mark = ",")), collapse = ", "),
         ". Pass one of those as `fp`, or fp = NULL to choose the biggest automatically.", call. = FALSE)
  }

  # ---- barcode window length ---------------------------------------------------
  # INS-025 item 2. The window used to be chosen from all reads pooled, so a folder that mixed
  # a 150 bp paired run with a 75 bp single-read run got the window of the majority and the
  # short-read samples lost up to 22% of their reads without a word. Now each sample gets the
  # longest window that keeps 95% of its own reads, and the run uses the shortest of those,
  # so every sample keeps at least 95%. Samples with under 100 barcode reads do not choose
  # the window (a handful of reads would set it for everyone) but are named if they lose more.
  slens <- raw[, list(n = sum(count)), by = c("sample_name", "length")]
  stot <- slens[, list(tot = sum(n)), by = sample_name]
  keep_at <- function(l) { k <- slens[length >= l, list(k = sum(n)), by = sample_name]
    m <- merge(stot, k, by = "sample_name", all.x = TRUE); m[is.na(k), k := 0]; m[, share := k / tot]; m }
  if (identical(barcode_length, "auto")) {
    cand <- Lmax:Lmin
    chooser <- stot[tot >= 100L, sample_name]
    if (!length(chooser)) chooser <- stot$sample_name
    best <- vapply(chooser, function(sn) {
      x <- slens[sample_name == sn]; t <- sum(x$n)
      ok <- cand[vapply(cand, function(l) sum(x$n[x$length >= l]) / t >= 0.95, logical(1))]
      if (length(ok)) max(ok) else Lmin
    }, numeric(1))
    L <- as.integer(min(best))
    pooled <- sum(slens[length >= L, n]) / sum(slens$n)
    .detail(sprintf("barcode_length = 'auto' -> %d bp: the longest window that keeps >= 95%% of the reads of every sample (%.1f%% of all reads)%s.",
                    L, 100 * pooled,
                    if (L < Lmax) sprintf("; set by %s", paste(utils::head(names(best)[best == L], 3), collapse = ", ")) else ""))
  } else {
    L <- as.integer(barcode_length)
    if (L < Lmin || L > Lmax) stop(sprintf("barcode_length must be 'auto' or between %d and %d.", Lmin, Lmax))
    # INS-030: a window longer than the reads used to fail far downstream, with "All samples
    # have fewer than 1000 assigned reads" (GSE161662 at 50 bp) or a data.table error about a
    # missing column (at 60 bp). Say what is wrong where it is wrong.
    kept_share <- sum(slens[length >= L, n]) / sum(slens$n)
    if (kept_share < 0.5) {
      ok <- Lmax:Lmin; ok <- ok[vapply(ok, function(l) sum(slens[length >= l, n]) / sum(slens$n) >= 0.5, TRUE)]
      rl <- slens[, list(n = sum(n)), by = length][order(-n)]
      stop(sprintf(paste0("barcode_length = %d is longer than most of the barcode reads: only %.2f%% of them hold %d bp or more ",
                          "(the most common lengths are %s bp). Use barcode_length = \"auto\"%s."),
                   L, 100 * kept_share, L, paste(utils::head(rl$length, 3), collapse = ", "),
                   if (length(ok)) sprintf(" or a length of at most %d", max(ok)) else ""), call. = FALSE)
    }
  }
  short <- raw[length < L, list(reads = sum(count)), by = sample_name]
  lost <- keep_at(L)[, list(sample_name, reads = tot, shorter = tot - k, share = 1 - share)][order(-share)]
  raw <- raw[length >= L]

  # ---- reference ---------------------------------------------------------------
  ref <- if (!is.null(reference)) prepare_reference(reference) else NULL
  # ---- the cost of that length (INS-029 Part B), printed before counting ---------------
  win_end <- if (raw[end == "3p", sum(count)] > raw[end == "5p", sum(count)]) "3p" else "5p"
  # 0.7.15: without a reference list a read of the start of the barcode and a read of its end
  # cannot be linked, so the same clone became two rows and the samples shared nothing
  if (is.null(ref)) {
    se_end <- raw[, list(p5 = sum(count[end == "5p"]), p3 = sum(count[end == "3p"]), tot = sum(count)), by = sample_name]
    only5 <- se_end[p5 / tot > 0.5, sample_name]; only3 <- se_end[p3 / tot > 0.5, sample_name]
    if (length(only5) && length(only3))
      warning(sprintf(paste0("Without a reference list, a read of the start of a barcode cannot be linked to a read of its end. ",
                             "Samples read mostly at the start (%s) and samples read mostly at the end (%s) therefore cannot share ",
                             "any clone. Give a reference list, or count these samples separately."),
                      paste(utils::head(only5, 3), collapse = ", "), paste(utils::head(only3, 3), collapse = ", ")), call. = FALSE)
  }
  cost <- .length_cost(L, auto = !length_given, lost = lost, ref = ref, win_end = win_end, Lmax = Lmax)
  if (identical(starcode_distance, "auto") && is.numeric(spec$error_correction$starcode_distance))
    starcode_distance <- spec$error_correction$starcode_distance
  d <- if (identical(starcode_distance, "auto")) if (L < 50) 1L else 2L else as.integer(starcode_distance)
  if (use_starcode && is.na(find_starcode())) {
    stop("Starcode not found. Run install_starcode() or set options(klonetix.starcode = '/path/to/starcode'), ",
         "or use starcode = FALSE.")
  }

  if (use_starcode)
    .detail(sprintf("Error correction: %s, distance %d, message passing (a read joins a cluster only if the parent has >= %sx its reads; the spec's starcode_ratio); satellites: ratio %s, distance %d (barcode_length / 6), scope %s.",
                    .starcode_version(), d, format(starcode_ratio),
                    format(if (is.null(satellite_ratio)) 0 else satellite_ratio), floor(L / 6), satellite_scope))
  else message("Error correction: Starcode is OFF (starcode = FALSE); sequencing-error copies stay as separate barcodes.")
  frag <- raw[, list(sample_name, seq = barcode_sequence, end, FP, count)]
  res <- .assign_barcodes(frag, ref = ref, L = L, use_starcode = use_starcode,
                          starcode_distance = d, starcode_algorithm = starcode_algorithm,
                          starcode_ratio = starcode_ratio, accept_rule = accept_rule,
                          outside_reference = outside_reference,
                          min_reads_denovo = min_reads_denovo,
                          min_samples_denovo = min_samples_denovo,
                          satellite_ratio = satellite_ratio, satellite_distance = satellite_distance,
                          satellite_scope = satellite_scope,
                          threads = threads)
  long <- res$long
  # 0.7.15: name what the "not on the list" rule removed, with the largest ones and their reads
  nir <- long[type == "not_in_reference", list(reads = sum(count), library = sample_name[1]), by = barcode_id][order(-reads)]
  if (nrow(nir)) {
    top <- utils::head(nir, 3)
    message(sprintf(paste0("Left out %s barcode(s) not on the reference list and seen in only one library (FASTQ file), ",
                           "%s reads in all; the largest: %s. Use outside_reference = \"flag\" to keep them."),
                    format(nrow(nir), big.mark = ","), format(sum(nir$reads), big.mark = ","),
                    paste(sprintf("%s reads in %s", format(top$reads, big.mark = ","), top$library), collapse = ", ")))
  }

  # ---- QC summary per sample -----------------------------------------------------
  # "not_in_reference" must be a level here, not only a filter. Without it the reads
  # rejected by the INS-010 rule disappear from the QC breakdown, which makes the
  # reference match rate look healthy -- so the "is this the right library?" warning stops
  # firing exactly when it is most needed. The test suite caught this: a deliberately wrong
  # library stopped being reported as a wrong library and failed with an unrelated
  # min_reads_sample error instead.
  lv <- c("ref_exact", "ref_unique_partial", "ref_ambiguous_resolved", "ref_ambiguous",
          "starcode_merged", "ref_mismatch", "de_novo", "satellite_merged",
          "not_in_reference", "dropped")
  tmp <- long[, list(reads = sum(count)), by = c("sample_name", "type")]
  tmp[, type := factor(type, levels = lv)]
  qc <- data.table::dcast(tmp, sample_name ~ type, value.var = "reads", fill = 0, drop = FALSE)
  qc <- merge(qc, short[, list(sample_name, shorter_than_window = reads)], by = "sample_name", all.x = TRUE)
  other_fp <- fp_tab[!FP %in% fp, list(other_FP_reads = sum(reads)), by = sample_name]
  qc <- merge(qc, other_fp, by = "sample_name", all.x = TRUE)
  for (j in c("shorter_than_window", "other_FP_reads")) data.table::set(qc, which(is.na(qc[[j]])), j, 0)

  # ---- count matrix -------------------------------------------------------------
  # "not_in_reference" (INS-010 B1) is as excluded as "dropped": the sequence failed the
  # structure test because the reference library did not contain it.
  kept <- long[!type %in% c("dropped", "not_in_reference")]
  agg <- kept[, list(count = sum(count)), by = c("barcode_id", "sample_name")]
  wide <- data.table::dcast(agg, barcode_id ~ sample_name, value.var = "count", fill = 0)
  mat <- as.matrix(wide[, -1, with = FALSE]); rownames(mat) <- wide$barcode_id
  mat <- round(mat)
  storage.mode(mat) <- "integer"

  # entry-level and sample-level thresholds.
  # min_reads_barcode defaults to 0 since 0.5.0, so this normally does nothing; see
  # the parameter's help for what INS-008 measured when it was 10.
  n_entries_removed <- if (min_reads_barcode > 0) sum(mat > 0 & mat < min_reads_barcode) else 0L
  if (min_reads_barcode > 0) mat[mat < min_reads_barcode] <- 0L
  # INS-030: a sample with few reads is flagged (colData$low_reads) and named, never removed
  # here. Whether to drop it is a decision for the analysis, which can see what the sample is.
  low_s <- colnames(mat)[colSums(mat) < min_reads_sample]
  if (length(low_s) == ncol(mat))
    warning(sprintf("Every sample has fewer than %d assigned reads (min_reads_sample).%s", min_reads_sample,
                    .ref_mismatch_hint(qc, ref)), call. = FALSE)
  else if (length(low_s))
    message(sprintf("%d sample(s) with fewer than %d reads counted; kept, and marked as few reads: %s.",
                    length(low_s), min_reads_sample,
                    paste(sprintf("%s (%s)", low_s, format(colSums(mat)[low_s], big.mark = ",")), collapse = ", ")))
  mat <- mat[rowSums(mat) > 0, , drop = FALSE]
  mat <- mat[order(-rowSums(mat)), , drop = FALSE]
  if (min_reads_barcode > 0)
    message(sprintf("A clone needs at least %d reads in a sample to count there; %s smaller counts were set to 0.",
                    min_reads_barcode, format(n_entries_removed, big.mark = ",")))

  # ---- rowData ----------------------------------------------------------------------
  rd <- kept[, list(reads = sum(count)), by = c("barcode_id", "type", "ref_name", "FP")]
  rd_type <- data.table::dcast(rd, barcode_id ~ type, value.var = "reads", fun.aggregate = sum, fill = 0)
  types_present <- setdiff(names(rd_type), "barcode_id")
  rd_type[, assignment := types_present[max.col(as.matrix(.SD), ties.method = "first")], .SDcols = types_present]
  data.table::setnames(rd_type, types_present, paste0("reads_", types_present))
  info <- rd[order(-reads)][!duplicated(barcode_id), list(barcode_id, ref_name, FP)]
  nvar <- res$fragments[, list(n_variants = .N), by = barcode_id]
  rowd <- merge(merge(info, rd_type, by = "barcode_id"), nvar, by = "barcode_id", all.x = TRUE)
  rowd <- rowd[match(rownames(mat), barcode_id)]
  rowd[, `:=`(sequence = barcode_id, length = nchar(barcode_id),
              in_reference = assignment %in% .ref_types)]
  rowd[, total_reads := rowSums(mat)]

  # ---- support record (INS-009 B2) -------------------------------------------------
  #
  # Every accepted barcode carries the evidence behind it, so that a function which
  # produces a CLAIM can demand more support than a function which merely counts.
  # Without this the only way to express "I want stronger evidence" was to throw the
  # barcode away during counting, which is what INS-008 showed to be expensive.
  #
  #   support_reads        reads assigned to the barcode across kept samples
  #   support_umis         UMIs, where the technology provides them; NA otherwise.
  #                        NA means "not measured", never "zero" -- the bulk amplicon
  #                        path has no UMI, and recording 0 there would read as a
  #                        barcode with no molecular support, which is a different and
  #                        false claim.
  #   support_samples      biological samples the barcode appears in
  #   support_pcr_replicates  PCR replicates it appears in. This is the unit the
  #                        SPLINTR paper actually used ("not present in both technical
  #                        replicate PCRs", Fennell 2021 p8), as against
  #                        the old min_samples_denovo rule, which counted columns of any
  #                        kind and so dropped everything in a single-sample run.
  #   in_reference         already computed above
  #   support_flags        semicolon-separated; "" when there is nothing to say
  # colData is built first so the support record can use the SAME biological-sample
  # mapping the object will carry, including a sample sheet's own `sample` column.
  # Deriving it here from the name pattern instead would disagree with colData
  # whenever a sheet overrides the parsing -- and then support_samples would count a
  # different thing from what the object says a sample is.
  cd <- .build_coldata(colnames(mat), replicate_pattern, NULL, stats)
  cd$low_reads <- cd$sample_name %in% low_s
  bio_of <- stats::setNames(as.character(cd$sample), as.character(cd$sample_name))
  per_bc <- kept[, list(reads = sum(count)), by = c("barcode_id", "sample_name")]
  per_bc <- per_bc[sample_name %in% colnames(mat) & reads > 0]
  per_bc[, bio := bio_of[sample_name]]
  per_bc[is.na(bio), bio := sample_name]
  sup <- per_bc[, list(support_reads = sum(reads),
                       support_samples = data.table::uniqueN(bio),
                       support_pcr_replicates = data.table::uniqueN(sample_name)),
                by = barcode_id]
  rowd <- merge(rowd, sup, by = "barcode_id", all.x = TRUE, sort = FALSE)
  rowd <- rowd[match(rownames(mat), barcode_id)]
  for (j in c("support_reads", "support_samples", "support_pcr_replicates"))
    data.table::set(rowd, which(is.na(rowd[[j]])), j, 0L)
  # UMIs: NA, not 0, where the readout does not carry them (see above).
  rowd[, support_umis := NA_integer_]
  fl <- vector("list", nrow(rowd))
  add_flag <- function(idx, tag) for (i in idx) fl[[i]] <<- c(fl[[i]], tag)
  if (length(res$only_mismatch))
    add_flag(which(rowd$barcode_id %in% res$only_mismatch), "reference_mismatch_only")
  if (!is.null(ref)) add_flag(which(!rowd$in_reference), "outside_reference")
  # INS-010 B1: a barcode too short to be unique for the library it came from.
  #
  # With a library of N barcodes drawn from 4^len sequences, a sequencing error has a
  # chance of about N / 4^len of landing exactly on another library member, so the
  # barcode arrives looking like a perfect match to the wrong clone and no
  # error-correction step can see it. CellTag v1 is the worked case: 8 bp is 65,536
  # sequences, so a 2,000-entry library fills 3% of the space (flagged); at 12 bp the
  # same library fills 0.012% (not flagged).
  #
  # The flag states the reason rather than removing anything: the barcodes are real
  # observations, but their identity is not trustworthy at that length.
  if (!is.null(ref)) {
    N <- length(unique(ref$ref_seq))
    # INS-011 / INS-022: the quantity that matters for a read is N / 4^L, the chance
    # that an errored sequence lands on SOME library member (and so arrives as a
    # perfect match to the wrong clone). The birthday bound used before 0.5.3,
    # N^2 / (2 * 4^L) > 0.01 * N, is the library colliding with itself; it is smaller by
    # a factor of N / 2 and stayed silent on a 14 bp, 1,000,000-entry library where
    # every surviving false positive was such a landing (INS-011 Part D: N / 4^L =
    # 0.37%). Flag when more than 1 in 1,000 errored reads would land on a member.
    add_flag(which(.landing_rate(N, rowd$length) > 1e-3), "too_short_for_library")
  }
  add_flag(which(rowd$assignment == "ref_ambiguous"), "ambiguous_reference_match")
  rowd[, support_flags := vapply(fl, function(x) paste(unique(x), collapse = ";"), character(1))]

  data.table::setcolorder(rowd, c("sequence", "length", "assignment", "in_reference", "ref_name", "FP",
                                  "total_reads", "n_variants", "support_reads", "support_umis",
                                  "support_samples", "support_pcr_replicates", "support_flags"))
  rowd[, barcode_id := NULL]

  # ---- colData --------------------------------------------------------------------
  # built above, before the support record, so the two agree on what a sample is
  cd$lib_size <- colSums(mat)

  # ---- reference check: error copies inside the reference list (INS-030 Part A) ----------
  refcheck <- NULL
  if (!is.null(ref)) {
    out_dir <- if (is.character(Counts_file)) dirname(Counts_file) else tempdir()
    refcheck <- .reference_check(mat, rowd, L = L, win_end = res$window_end,
                                 ratio = if (satellite_ratio > 0) satellite_ratio else 0.01, out_dir = out_dir)
  }

  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = mat),
    rowData = S4Vectors::DataFrame(as.data.frame(rowd), row.names = rownames(mat)),
    colData = S4Vectors::DataFrame(cd, row.names = colnames(mat), check.names = FALSE))
  S4Vectors::metadata(se) <- list(
    klonetix_version = as.character(utils::packageVersion("Klonetix")),
    params = c(list(spec = spec$name, barcode_length = L, window_end = res$window_end), cost,
               list(fp = fp, reference = !is.null(ref),
                  n_reference = if (is.null(ref)) NA_integer_ else nrow(ref),
                  reference_file = if (is.null(ref) || is.null(attr(ref, "file"))) NA_character_ else attr(ref, "file"),
                  reference_sha256 = if (is.null(ref)) NA_character_ else attr(ref, "sha256"),
                  starcode = if (use_starcode) .starcode_version() else NA_character_,
                  use_starcode = use_starcode, starcode_distance = d, starcode_algorithm = starcode_algorithm,
                  accept_rule = accept_rule,
                  outside_reference = outside_reference,
                  n_not_in_reference = length(res$not_in_reference),
                  min_reads_barcode = min_reads_barcode, min_reads_sample = min_reads_sample,
                  min_reads_denovo = min_reads_denovo, min_samples_denovo = min_samples_denovo,
                  satellite_ratio = if (is.null(satellite_ratio)) 0 else satellite_ratio,
                  satellite_distance = satellite_distance, satellite_scope = satellite_scope,
                  n_satellites = res$n_satellites,
                  starcode_ratio = starcode_ratio, threads = threads, spec_source = spec_src,
                  low_read_samples = low_s,
                  reference_check_pairs = if (is.null(refcheck)) NA_integer_ else nrow(refcheck),
                  reference_check_suspect = if (is.null(refcheck)) NA_integer_ else sum(refcheck$looks_like_error_copy),
                  reference_check_file = if (is.null(refcheck)) NA_character_ else attr(refcheck, "file"))),
    assignment_summary = as.data.frame(qc),
    extraction_stats = if (!is.null(stats)) as.data.frame(stats) else NULL,
    barcode_map = as.data.frame(res$fragments[, list(seq, end, FP, count, type, barcode_id, ref_name)]),
    barcode_spec = { sp <- spec; class(sp) <- NULL; sp },
    reference_check = if (is.null(refcheck)) NULL else as.data.frame(refcheck),
    # INS-031: barcode reads per sample in every library found, and which were counted, so a
    # QC table can name the library a contaminated sample's reads came from
    library_reads = data.frame(sample_name = fp_tab$sample_name, library = fp_tab$FP, reads = fp_tab$reads,
                               counted = fp_tab$FP %in% fp, stringsAsFactors = FALSE))
  .message_assignment(qc, one_library = nrow(qc) < 2L)
  if (res$n_satellites > 0)
    message(sprintf("Merged %s barcode(s) that are not on the reference list into the larger clones they are error copies of.",
                    format(res$n_satellites, big.mark = ",")))
  .check_ref_match(qc, ref, obs = as.character(SummarizedExperiment::rowData(se)$sequence), L = L)
  message(sprintf("Count table: %s clones x %d samples.", format(nrow(se), big.mark = ","), ncol(se)))
  se
}

# make old- and new-format counts files look the same
# INS-025 item 6. Read a Klonetix table back with its name columns as text: fread() types
# columns itself, so samples named 01, 02 came back as the numbers 1, 2 and no longer
# matched the sample sheet.
.TEXT_COLS <- c("sample_name", "barcode_sequence", "file_name", "file_r1", "file_r2", "folder",
                "lane", "layout", "layout_words", "reads_mode", "spec", "FP", "end")
.fread_text <- function(path, ...) {
  hdr <- names(data.table::fread(path, sep = "\t", nrows = 0, ...))
  cc <- intersect(.TEXT_COLS, hdr)
  data.table::fread(path, sep = "\t", colClasses = if (length(cc)) list(character = cc) else NULL, ...)
}

.standardise_counts <- function(raw, stats, Lmax = 60L, default_lib = "GFP") {
  if (!"barcode_sequence" %in% names(raw) && "consensus_barcode" %in% names(raw))
    data.table::setnames(raw, "consensus_barcode", "barcode_sequence")
  if (!"FP" %in% names(raw)) raw[, FP := default_lib]
  if (!"length" %in% names(raw)) raw[, length := nchar(barcode_sequence)]
  if (!"end" %in% names(raw)) {
    # old format: R1-based extraction, partial barcodes are prefixes
    raw[, end := ifelse(length >= Lmax, "full", "5p")]
  }
  if (!"sample_name" %in% names(raw)) {
    if (is.null(stats)) stop("FileNames (file_index_map.txt) is needed to name the samples.")
    stats <- data.table::as.data.table(stats)
    if (!"sample_name" %in% names(stats)) {
      fn <- basename(stats$file_name)
      stats[, sample_name := .clean_sample_name(sub("_(R?)[12](_[0-9]{3})?\\.(fastq|fq)(\\.gz)?$", "", fn))]
    }
    und <- grepl("^Undetermined", stats$sample_name)
    if (any(und)) {
      nund <- raw[file_index %in% stats$file_index[und], sum(count)]
      message(sprintf("Undetermined dropped: %s reads (%d file%s: reads the sequencer could not give to a sample).",
                      format(nund, big.mark = ","), sum(und), if (sum(und) == 1) "" else "s"))
    }
    stats <- stats[!und]
    raw[, sample_name := stats$sample_name[match(file_index, stats$file_index)]]
    raw <- raw[!is.na(sample_name)]
  }
  raw[, barcode_sequence := toupper(barcode_sequence)]
  raw[, list(count = sum(count)), by = c("sample_name", "barcode_sequence", "end", "length", "FP")]
}

.build_coldata <- function(cols, replicate_pattern, sample_sheet, stats) {
  rep <- regmatches(cols, regexpr(replicate_pattern, cols))
  has <- grepl(replicate_pattern, cols)
  replicate <- rep(NA_character_, length(cols)); replicate[has] <- sub("^[_.-]", "", rep)
  cd <- data.frame(sample_name = cols, sample = sub(replicate_pattern, "", cols),
                   replicate = replicate, stringsAsFactors = FALSE)
  if (!is.null(stats)) {
    st <- as.data.frame(stats)
    keep <- intersect(c("sample_name", "file_r1", "file_r2", "layout", "layout_words", "reads_mode", "reads", "kept"), names(st))
    if ("sample_name" %in% keep) {
      # one row per sample: a sample split over lanes has one row per lane in the file map
      if (anyDuplicated(st$sample_name)) {
        tot <- function(v) tapply(v, st$sample_name, sum)[st$sample_name]
        if ("reads" %in% keep) st$reads <- as.numeric(tot(st$reads))
        if ("kept" %in% keep) st$kept <- as.numeric(tot(st$kept))
        nl <- as.integer(table(st$sample_name)[st$sample_name])
        if ("layout_words" %in% keep) st$layout_words <- ifelse(nl > 1, paste0(st$layout_words, " (", nl, " lanes)"), st$layout_words)
      }
      st <- st[!duplicated(st$sample_name), keep, drop = FALSE]
      names(st)[names(st) == "reads"] <- "fastq_reads"
      names(st)[names(st) == "kept"] <- "barcode_reads"
      cd <- merge(cd, st, by = "sample_name", all.x = TRUE, sort = FALSE)
    }
  }
  if (!is.null(sample_sheet)) {
    # A path is the natural thing to pass, and passing one used to fail with "sample_sheet needs a
    # 'sample_name' column" -- because as.data.frame() of a string makes a one-column frame named
    # after the file. Read it instead, and name the real problem if it is not readable.
    if (is.character(sample_sheet) && length(sample_sheet) == 1L) {
      if (!file.exists(sample_sheet))
        stop("sample_sheet: no such file: ", sample_sheet, call. = FALSE)
      sample_sheet <- utils::read.csv(sample_sheet, colClasses = "character",
                                      check.names = FALSE, fileEncoding = "UTF-8-BOM")
    }
    ss <- as.data.frame(sample_sheet)
    if (!"sample_name" %in% names(ss))
      stop("sample_sheet needs a 'sample_name' column; it has: ", paste(names(ss), collapse = ", "),
           call. = FALSE)
    miss <- setdiff(cols, ss$sample_name)
    if (length(miss)) warning("Not in sample_sheet: ", paste(miss, collapse = ", "), call. = FALSE)
    over <- intersect(c("sample", "replicate"), names(ss))
    cd <- cd[, setdiff(names(cd), over), drop = FALSE]
    cd <- merge(cd, ss, by = "sample_name", all.x = TRUE, sort = FALSE)
  }
  cd[match(cols, cd$sample_name), , drop = FALSE]
}

# INS-029 Part B: what the chosen length costs, printed at the start of the run and stored
# in metadata(se)$params. `lost`: sample_name, reads, shorter, share (reads shorter than L).
.length_cost <- function(L, auto, lost, ref, win_end = "5p", Lmax = 60L) {
  how <- if (auto) "chosen automatically: the longest length that keeps >= 95% of the reads of every sample"
         else "given by barcode_length"
  tot <- sum(lost$reads); sh <- sum(lost$shorter)
  big <- lost[share > 0.05]
  message(sprintf("Barcode length: %d bp (%s). Every step compares reads on this one %d bp window.", L, how, L))
  message(sprintf("  Reads shorter than %d bp, discarded: %s of %s (%.2f%%). ", L, format(sh, big.mark = ","),
                  format(tot, big.mark = ","), if (tot > 0) 100 * sh / tot else 0),
          if (nrow(big)) sprintf("Samples losing more than 5%%: %s.",
                                 paste(sprintf("%s %.1f%% (%s of %s)", big$sample_name, 100 * big$share,
                                               format(big$shorter, big.mark = ","), format(big$reads, big.mark = ",")),
                                       collapse = "; "))
          else "No sample loses more than 5%.")
  if (nrow(lost) && sh > 0)
    .detail("  Per sample: ", paste(sprintf("%s %.1f%%", lost$sample_name, 100 * lost$share), collapse = ", "), ".")
  n_ind <- NA_integer_; p_ind <- NA_real_; ex <- character()
  if (!is.null(ref)) {
    rs <- unique(ref$ref_seq); RL <- nchar(rs)
    # 0.7.15: entries shorter than the window can match no read. They were ignored without a
    # word, and when all were short the run said only "0 entries cannot be told apart".
    n_short <- sum(RL < L)
    if (n_short == length(rs))
      warning(sprintf(paste0("Every reference entry is shorter than the %d bp barcode window (the longest is %d bp), so no read ",
                             "can match the reference list. Check that the list holds the whole barcodes, or give barcode_length = %d."),
                      L, max(RL), max(RL)), call. = FALSE)
    else if (n_short)
      warning(sprintf("%s of %s reference entries are shorter than the %d bp barcode window and were ignored: no read can match them.",
                      format(n_short, big.mark = ","), format(length(rs), big.mark = ","), L), call. = FALSE)
    rs <- rs[RL >= L]; RL <- RL[RL >= L]
    w <- if (identical(win_end, "3p")) substr(rs, pmax(1L, RL - L + 1L), RL) else substr(rs, 1, L)
    dup <- duplicated(w) | duplicated(w, fromLast = TRUE)
    n_ind <- sum(dup); p_ind <- if (length(rs)) 100 * n_ind / length(rs) else 0
    if (n_ind) {
      nm <- ref$ref_name[match(rs, ref$ref_seq)]
      g <- split(nm[dup], w[dup])
      g <- g[order(-lengths(g))][seq_len(min(3L, length(g)))]
      ex <- vapply(g, function(x) paste(utils::head(x, 3), collapse = " = "), "", USE.NAMES = FALSE)
    }
    side <- if (identical(win_end, "3p")) "last" else "first"
    message(sprintf("  Reference entries that cannot be told apart at %d bp (they share their %s %d bases): %s of %s (%.3f%%)%s",
                    L, side, L, format(n_ind, big.mark = ","), format(length(rs), big.mark = ","), p_ind,
                    "."))
    if (length(ex)) .detail("  e.g. ", paste(ex, collapse = "; "))
    if (p_ind > 1)
      warning(sprintf("More than 1%% of reference barcodes are not unique at %d bp; a read on a shared window is given to one entry only when the data show which one it belongs to.", L), call. = FALSE)
  }
  trade <- sprintf(paste("The trade: a longer barcode length discards more reads (here %.2f%% at %d bp),",
                         "a shorter one leaves more reference entries that cannot be told apart (here %s)."),
                   if (tot > 0) 100 * sh / tot else 0, L,
                   if (is.null(ref)) "no reference given" else format(n_ind, big.mark = ","))
  message("  ", trade)
  list(barcode_length_source = if (auto) "auto" else "given",
       reads_shorter_total = sh, reads_shorter_share = if (tot > 0) sh / tot else 0,
       reads_shorter_by_sample = as.data.frame(lost),
       samples_losing_over_5pct = big$sample_name,
       reference_indistinguishable = n_ind, reference_indistinguishable_pct = p_ind,
       reference_indistinguishable_examples = ex,
       length_trade = trade)
}

# INS-030 Part A. A reference list can itself hold sequencing errors: an entry 1-2 bases from
# another that, wherever it has reads, holds a tiny and constant share of the other's reads is
# an error copy made when the list was built, not a second clone. This REPORTS such pairs and
# never merges them; the user decides, with the printed merge_barcodes() call.
# Compared on the barcode_length window (INS-029: one length for every comparison). The test
# for "looks like an error copy" is fixed in advance: the smaller holds at most `ratio` of the
# larger in total, and passes the satellite test (<= ratio x the larger + 5 reads) in every
# sample where it has reads.
.reference_check <- function(mat, rowd, L, win_end = "5p", ratio = 0.01, out_dir = tempdir()) {
  r <- rowd[in_reference == TRUE & assignment != "ref_ambiguous" & !grepl("|", ref_name, fixed = TRUE),
            list(id = sequence, ref_name)]
  empty <- data.table::data.table(entry_large = character(), entry_small = character(), mismatches = integer(),
                                  reads_large = numeric(), reads_small = numeric(), ratio_total = numeric(),
                                  samples_with_small = integer(), passes_satellite_test = logical(),
                                  looks_like_error_copy = logical(), reads_per_sample = character(),
                                  seq_large = character(), seq_small = character(), merge_call = character())
  if (nrow(r) > 1) {
    r[, w := if (identical(win_end, "3p")) substr(id, nchar(id) - L + 1L, nchar(id)) else substr(id, 1, L)]
    # pigeonhole: two windows within 2 mismatches share at least one of 3 blocks exactly
    cuts <- floor(seq(0, L, length.out = 4))
    cand <- unique(data.table::rbindlist(lapply(1:3, function(b) {
      k <- substr(r$w, cuts[b] + 1L, cuts[b + 1L])
      g <- split(seq_len(nrow(r)), k); g <- g[lengths(g) > 1]
      if (!length(g)) return(NULL)
      data.table::rbindlist(lapply(g, function(ix) { p <- utils::combn(ix, 2); data.table::data.table(i = p[1, ], j = p[2, ]) }))
    })))
  } else cand <- NULL
  if (!is.null(cand) && nrow(cand)) {
    ham <- function(a, b) vapply(seq_along(a), function(t) sum(utf8ToInt(a[t]) != utf8ToInt(b[t])), integer(1))
    cand[, d := ham(r$w[i], r$w[j])]
    cand <- cand[d >= 1 & d <= 2]
  }
  if (is.null(cand) || !nrow(cand)) {
    out <- empty
  } else {
    tot <- rowSums(mat)
    out <- data.table::rbindlist(lapply(seq_len(nrow(cand)), function(t) {
      a <- r$id[cand$i[t]]; b <- r$id[cand$j[t]]
      if (tot[b] > tot[a]) { x <- a; a <- b; b <- x }
      ya <- mat[a, ]; yb <- mat[b, ]; k <- yb > 0
      sat <- all(yb[k] <= ratio * ya[k] + 5)
      data.table::data.table(entry_large = r$ref_name[match(a, r$id)], entry_small = r$ref_name[match(b, r$id)],
        mismatches = cand$d[t], reads_large = tot[a], reads_small = tot[b], ratio_total = tot[b] / tot[a],
        samples_with_small = sum(k), passes_satellite_test = sat,
        looks_like_error_copy = sat && tot[b] <= ratio * tot[a],
        reads_per_sample = paste(sprintf("%s %d/%d", colnames(mat)[k], yb[k], ya[k]), collapse = "; "),
        seq_large = a, seq_small = b,
        merge_call = sprintf('se <- merge_barcodes(se, from = "%s", into = "%s")', b, a))
    }))
    out <- out[order(!looks_like_error_copy, ratio_total)]
  }
  f <- file.path(out_dir, "reference_check.tsv")
  ok <- tryCatch({ data.table::fwrite(out, f, sep = "\t"); TRUE }, error = function(e) FALSE, warning = function(w) FALSE)
  if (!ok) { f <- file.path(tempdir(), "reference_check.tsv"); data.table::fwrite(out, f, sep = "\t") }
  sus <- out[looks_like_error_copy == TRUE]
  # INS-034: nothing found is detail; a finding is always said
  (if (nrow(sus)) message else .detail)(sprintf("Reference check: %d pair(s) of reference entries 1-2 bases apart are both in the data; %d look%s like error copies in the reference list (the smaller holds <= %s%% of the larger in every sample where it has reads)%s",
                  nrow(out), nrow(sus), if (nrow(sus) == 1) "s" else "", format(100 * ratio),
                  if (nrow(sus)) ":" else "."))
  if (nrow(sus)) {
    message(paste(sprintf("  %s (%s reads) and %s (%s reads), %d mismatch%s", sus$entry_large, format(sus$reads_large, big.mark = ","),
                          sus$entry_small, format(sus$reads_small, big.mark = ","), sus$mismatches,
                          ifelse(sus$mismatches == 1, "", "es")), collapse = "\n"))
    message("  These look like error copies in the reference list. Klonetix has NOT merged them. ",
            "To merge one, run the line in the merge_call column, e.g.\n  ", sus$merge_call[1])
  }
  .detail("  Table: ", f)
  attr(out, "file") <- f
  out
}

# Chance that a randomly errored sequence of length L is a member of an N-entry library.
.landing_rate <- function(N, L) N / 4^pmin(L, 31L)

# INS-022: ref_ambiguous reads DO match the reference (exactly, to several entries over the
# part they cover). Leaving them out made a run with many prefix twins look like the wrong
# library, and marked their rows in_reference = FALSE / "outside_reference".
.ref_types <- c("ref_exact", "ref_unique_partial", "ref_ambiguous_resolved", "ref_ambiguous", "starcode_merged", "ref_mismatch")

# share of barcode reads (in the window) that matched the reference
.ref_match_rate <- function(qc) {
  q <- as.data.frame(qc)
  num <- setdiff(names(q), c("sample_name", "other_FP_reads", "shorter_than_window"))
  tot <- sum(q[, num, drop = FALSE])
  if (tot == 0) return(NA_real_)
  sum(q[, intersect(.ref_types, names(q)), drop = FALSE]) / tot
}

.ref_mismatch_hint <- function(qc, ref) {
  if (is.null(ref)) return("")
  r <- .ref_match_rate(qc)
  if (is.na(r) || r >= 0.5) return("")
  paste0(sprintf(" Only %.1f%% of barcode reads match the reference (%s barcodes): is it the library these cells carry",
                 100 * r, format(nrow(ref), big.mark = ",")),
         " (e.g. SPLINTR V1 vs V2, GFP vs BFP)?",
         " A barcode outside the reference is kept only if it is seen in at least 2 libraries (columns) (outside_reference = \"reject\").")
}

.check_ref_match <- function(qc, ref, obs = NULL, L = NULL) {
  h <- .ref_mismatch_hint(qc, ref)
  if (nzchar(h)) warning(trimws(h), call. = FALSE)
  # 0.7.15: a list written as the reverse complement matches nothing; say so when it does fit
  r <- .ref_match_rate(qc)
  if (!is.null(ref) && length(obs) && !is.null(L) && !is.na(r) && r < 0.05) {
    rc <- .revcomp(unique(ref$ref_seq)); rc <- rc[nchar(rc) >= L]
    o <- obs[nchar(obs) >= L]
    hit <- mean(substr(o, 1, L) %in% substr(rc, 1, L) | substr(o, nchar(o) - L + 1L, nchar(o)) %in% substr(rc, nchar(rc) - L + 1L, nchar(rc)))
    if (length(o) && hit > 0.2)
      warning(sprintf(paste0("%.0f%% of the barcodes found match the reference list when the list is read as the reverse complement. ",
                             "The list is probably written on the other strand: reverse complement it and count again."), 100 * hit), call. = FALSE)
  }
  invisible(h)
}

.message_assignment <- function(qc, one_library = FALSE) {
  num <- setdiff(names(qc), "sample_name")
  tot <- colSums(as.data.frame(qc)[, num, drop = FALSE])
  denom <- sum(tot[setdiff(names(tot), "other_FP_reads")])
  pct <- 100 * tot / denom
  keep <- tot > 0
  .detail("Read assignment (% of reads): ",
          paste(sprintf("%s %.2f%%", names(tot)[keep], pct[keep]), collapse = ", "))
  # INS-033: the same numbers in plain words, grouped
  grp <- list("matched the reference list" = c("ref_exact", "ref_unique_partial", "ref_ambiguous_resolved"),
              "matched more than one reference barcode" = "ref_ambiguous",
              "error copies, added to their clone" = c("starcode_merged", "ref_mismatch", "satellite_merged"),
              "not on the reference list, kept (seen in more than one sample or PCR)" = "de_novo",
              "left out (not on the list and seen in only one library, or too short)" = c("not_in_reference", "dropped", "shorter_than_window"))
  # 0.7.16: with one library there is no second sample or PCR to have seen them in
  if (one_library) names(grp)[names(grp) == "not on the reference list, kept (seen in more than one sample or PCR)"] <-
    "not on the reference list, kept and marked (one library only, so they could not be checked)"
  v <- vapply(grp, function(k) sum(pct[intersect(k, names(pct))]), 0)
  v <- v[v > 0]
  message("Where the barcode reads went: ", paste(sprintf("%s %.1f%%", names(v), v), collapse = "; "), ".")
}

# Library names as a reader says them (mCh is the column name in the reference).
.lib_words <- function(x) {
  w <- c(mCh = "mCherry", mCHERRY = "mCherry", mCherry = "mCherry")[x]
  ifelse(is.na(w), x, w)
}
