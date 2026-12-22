#' Read an existing barcode count table
#'
#' Brings counts made elsewhere (BARtab, an older pipeline, a GEO supplement)
#' into Klonetix, so every analysis function can be used without the FASTQ
#' files. Recognised inputs:
#'
#' * **wide**: one row per barcode, one column per sample, plus a barcode
#'   column (named `barcode`, `seq`, `sequence`, `bc` or the first text
#'   column); CSV, TSV or a data.frame / matrix with barcodes as row names;
#' * **long**: columns for sample, barcode and count (e.g. `sample_name`,
#'   `barcode`, `count`);
#' * **a folder of per-sample files**, two columns (barcode, count) each, as
#'   written by BARtab (`*_rawcounts.txt`) or deposited in GEO; the sample name
#'   is the file name without GEO accession and extensions;
#' * the **old Klonetix** `SPLINTR_counts.txt` (file index, rank, count,
#'   frequency, sequence, library), with its `file_index_map.txt` if given.
#'
#' @param x Path to a file or folder, or a data.frame / matrix.
#' @param file_map For the old Klonetix format: path to `file_index_map.txt`
#'   (or a data.frame with `file_index` and `sample_name`).
#' @param pattern For a folder: regular expression selecting the count files.
#' @param sample_sheet Optional data.frame with `sample_name` and annotation columns.
#' @param replicate_pattern Regular expression for the PCR-replicate suffix of
#'   sample names (as in [generate_count_matrix()]).
#' @return A SummarizedExperiment (`counts`; colData `sample_name`, `sample`,
#'   `replicate`, ...), ready for [filter_pcr_replicates()], [combine_PCR()]
#'   and the plots.
#' @examples
#' tab <- data.frame(barcode = c("AAAC", "GGTT"), A_PCR1 = c(10, 3), A_PCR2 = c(8, 0))
#' se <- read_counts(tab)
#' @export
read_counts <- function(x, file_map = NULL, pattern = "\\.(txt|tsv|csv)(\\.gz)?$", sample_sheet = NULL,
                        replicate_pattern = "[_.-]?(PCR|pcr|Pcr)[0-9]+$") {
  src <- if (is.character(x)) x else "data.frame"
  if (is.character(x) && length(x) == 1 && dir.exists(x)) {
    files <- list.files(x, pattern = pattern, full.names = TRUE)
    if (!length(files)) stop("No count files matching '", pattern, "' in ", x)
    # 0.7.16: the sample name is shortened (_S1, _L001, _R1, ...) only when every name stays
    # unique; mouse_S1.txt and mouse_S2.txt used to become one sample "mouse", reads added
    full <- sub("\\.(txt|tsv|csv)(\\.gz)?$", "", basename(files), ignore.case = TRUE)
    if (anyDuplicated(full)) full <- basename(files)   # 0.7.17: a.txt and a.csv stay two samples
    short <- sub("(_S[0-9]+)?(_L[0-9]{3})?(_R[12])?(_001)?(_rawcounts|_counts)?$", "", sub("^GSM[0-9]+_", "", full))
    if (anyDuplicated(short)) {
      message("File names kept whole, because shortening them would give two files the same sample name: ",
              paste(utils::head(full[short %in% short[duplicated(short)]], 6), collapse = ", "), ".")
      short <- full
    }
    long <- data.table::rbindlist(lapply(seq_along(files), function(i) {
      f <- files[i]; d <- data.table::fread(f, header = "auto")
      num <- which(vapply(d, is.numeric, logical(1))); chr <- which(vapply(d, is.character, logical(1)))
      if (!length(num) || !length(chr)) stop("Cannot find a barcode and a count column in ", basename(f))
      data.table::data.table(sample_name = short[i], barcode = d[[chr[1]]], count = d[[num[length(num)]]])
    }))
    m <- .long_to_matrix(long)
  } else {
    d <- if (is.character(x)) data.table::fread(x, header = "auto") else x
    if (is.matrix(d) || (is.data.frame(d) && all(vapply(d, is.numeric, logical(1))) && !is.null(rownames(d)) &&
                         !identical(rownames(d), as.character(seq_len(nrow(d)))))) {
      m <- as.matrix(d)
      if (anyDuplicated(rownames(m))) {      # 0.7.16: repeated barcodes are added together, as for a table
        message("Added together the counts of ", sum(duplicated(rownames(m))), " repeated barcode row(s).")
        m <- rowsum(m, rownames(m))
      }
    } else {
      d <- data.table::as.data.table(d)
      nms <- tolower(names(d))
      old_kx <- ncol(d) == 6 && all(vapply(d[, 1:4], is.numeric, logical(1))) && is.character(d[[5]])
      if (old_kx) {
        data.table::setnames(d, c("file_index", "rank", "count", "freq", "barcode", "FP"))
        map <- if (is.null(file_map)) NULL else if (is.data.frame(file_map)) file_map else data.table::fread(file_map)
        d[, sample_name := if (is.null(map)) paste0("file_", file_index) else map$sample_name[match(file_index, map$file_index)]]
        m <- .long_to_matrix(d[, list(sample_name, barcode, count)])
      } else if (all(c("count") %in% nms) && any(c("sample", "sample_name") %in% nms) &&
                 any(c("barcode", "seq", "sequence", "barcode_sequence") %in% nms)) {
        pick <- function(o) names(d)[match(o[o %in% nms][1], nms)]
        long <- data.table::data.table(sample_name = d[[pick(c("sample_name", "sample"))]],
                                       barcode = d[[pick(c("barcode", "barcode_sequence", "sequence", "seq"))]],
                                       count = d[[names(d)[match("count", nms)]]])
        m <- .long_to_matrix(long)
      } else {
        bc_col <- names(d)[match(c("barcode", "seq", "sequence", "bc", "barcode_sequence"), nms)]
        bc_col <- bc_col[!is.na(bc_col)][1]
        if (is.na(bc_col)) bc_col <- names(d)[which(vapply(d, is.character, logical(1)))[1]]
        if (is.na(bc_col)) stop("No barcode column found (named barcode/seq/sequence, or a text column).")
        num <- names(d)[vapply(d, is.numeric, logical(1))]
        num <- setdiff(num, c(names(d)[1][names(d)[1] %in% c("", "V1") && is.integer(d[[1]]) &&
                                          identical(d[[1]], seq_len(nrow(d)))]))   # a written row index
        # 0.7.16: columns that describe the barcode are not samples
        not_s <- num[tolower(num) %in% c("length", "len", "rank", "index", "position", "width", "gc", "id", "n")]
        num <- setdiff(num, not_s)
        if (!length(num)) stop("No numeric sample columns found.")
        message("Columns read as samples: ", paste(num, collapse = ", "),
                if (length(not_s)) paste0(". Not samples (they describe the barcode): ", paste(not_s, collapse = ", ")) else "", ".")
        m <- as.matrix(d[, num, with = FALSE]); rownames(m) <- d[[bc_col]]
        if (anyDuplicated(rownames(m))) m <- rowsum(m, rownames(m))
      }
    }
  }
  m[is.na(m)] <- 0
  if (methods::is(m, "Matrix")) m <- as.matrix(m)
  if (any(m < 0)) stop("Counts cannot be negative: ", sum(m < 0), " negative value(s), for example in sample ",
                       colnames(m)[which(colSums(m < 0) > 0)[1]], ".", call. = FALSE)
  empty <- colnames(m)[colSums(m) == 0]
  if (length(empty)) message("Left out ", length(empty), " sample(s) with 0 reads: ", paste(empty, collapse = ", "), ".")
  if (any(abs(m - round(m)) > 1e-8)) warning("Counts are not whole numbers (CPM or frequencies?). ",
                                             "Raw read counts are needed for the statistics; results based on these values are approximate.", call. = FALSE)
  m <- m[rowSums(m) > 0, colSums(m) > 0, drop = FALSE]
  cd <- .build_coldata(colnames(m), replicate_pattern, sample_sheet, NULL)
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = m),
    rowData = S4Vectors::DataFrame(sequence = rownames(m), row.names = rownames(m)),
    colData = S4Vectors::DataFrame(cd, row.names = colnames(m), check.names = FALSE))
  S4Vectors::metadata(se)$params <- list(spec = NA_character_, source = src, n_reference = NA_real_,
                                         reference_sha256 = NA_character_)
  message(sprintf("Read %s barcodes x %d samples (%s reads).", format(nrow(m), big.mark = ","), ncol(m),
                  format(sum(m), big.mark = ",")))
  se
}

.long_to_matrix <- function(long) {
  long <- long[!is.na(barcode) & !is.na(count)]
  long <- long[, list(count = sum(count)), by = c("barcode", "sample_name")]
  bc <- unique(long$barcode); sm <- unique(long$sample_name)
  m <- matrix(0, length(bc), length(sm), dimnames = list(bc, sm))
  m[cbind(match(long$barcode, bc), match(long$sample_name, sm))] <- long$count
  m
}
