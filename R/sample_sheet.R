#' A sample sheet to fill in
#'
#' Writes a sample sheet with one row per sample in a FASTQ folder, with the sample names
#' filled in and the other columns left for you. The sheet tells Klonetix which files are the
#' same sample (PCR replicates) and gives the samples readable names. Open it in Excel, fill
#' it in, save it as CSV, and attach it with [add_sample_sheet()].
#'
#' Columns:
#' * `sample_name`: the name Klonetix gave the sample, from the FASTQ file name. Do not change it.
#' * `fastq_files`: only when a sample was read from more than one file (a read pair, or
#'   several lanes): the files of that row.
#' * `sample`: the piece of material that was sequenced. The PCR replicates of one sample
#'   share it. Filled in only when the name ends in a PCR replicate label (`_PCR1`, `_rep1`,
#'   ...), by removing that label; otherwise empty.
#' * `replicate`: the replicate label (`PCR1`, `PCR2`, ...); empty when none was found.
#' * one empty column for each name in `labels`, if given.
#'
#' Add any other column you want in Excel (strain, tissue, treatment, day, ...): every column
#' is kept, and can be used to group or colour the plots. If you already keep your sample
#' information in a table of your own, add a `sample_name` column to it instead, with the
#' names this function finds. [add_sample_sheet()] names any row whose `sample_name` matches
#' no sample, with the closest sample name.
#'
#' @param fastq_folder A FASTQ folder, or the output folder of [fastq_to_counts()], or the
#'   data.frame it returns.
#' @param file Path of the CSV to write. `NULL`: only return the table.
#' @param labels Optional: names of extra columns to add, empty, for you to fill in. You can
#'   also add columns yourself in Excel.
#' @return The sample sheet as a data.frame (invisibly when written).
#' @export
sample_sheet_template <- function(fastq_folder, file = NULL, labels = NULL) {
  counts <- fastq_folder
  files <- NULL
  nm <- if (is.data.frame(counts)) unique(counts$sample_name)
        else if (is.character(counts) && file.exists(file.path(counts, "file_index_map.txt")))
          unique(.fread_text(file.path(counts, "file_index_map.txt"), quote = "")$sample_name)
        else {
          pf <- suppressMessages(pair_fastq_files(counts))
          fcols <- intersect(c("file_r1", "file_r2", "R1", "R2", "r1", "r2"), names(pf))
          if (length(fcols)) files <- tapply(apply(pf[, fcols, drop = FALSE], 1, function(z)
            paste(basename(z[!is.na(z) & nzchar(z)]), collapse = " + ")), pf$sample_name, paste, collapse = "; ")
          unique(pf$sample_name)
        }
  nm <- sort(nm)
  rep_re <- "[_.-]((PCR|pcr|Pcr|rep|Rep|REP|R|r)[0-9]+)$"
  has <- grepl(rep_re, nm)
  pcr <- ifelse(has, sub(paste0(".*", rep_re), "\\1", nm), "")
  smp <- ifelse(has, sub(rep_re, "", nm), nm)
  # a label is a replicate label only if the same sample has more than one, or the label
  # says PCR; "_R1" alone at the end of a name is too often something else
  single <- has & !grepl("^(PCR|pcr|Pcr)", pcr) & !duplicated(smp) & !duplicated(smp, fromLast = TRUE)
  pcr[single] <- ""; smp[single] <- nm[single]
  smp[!nzchar(pcr)] <- ""                     # no label found: the user fills it in
  ss <- data.frame(sample_name = nm, sample = smp, replicate = pcr, stringsAsFactors = FALSE)
  labels <- setdiff(as.character(labels), names(ss))
  for (l in labels) ss[[l]] <- ""
  # INS-034: list the files only when a row stands for more than one file
  if (!is.null(files) && any(grepl("( \\+ |; )", files)))
    ss <- cbind(ss[, 1, drop = FALSE], fastq_files = unname(files[nm]), ss[, -1, drop = FALSE])
  message(sprintf("%d samples found%s. Fill in sample and replicate (the PCRs of one sample share the sample)%s, and add any column you want, such as tissue, treatment or day.",
                  nrow(ss), if (any(nzchar(ss$replicate))) sprintf(" (%d with a PCR replicate label, filled in)", sum(nzchar(ss$replicate))) else "",
                  if (length(labels)) paste0(", then ", paste(labels, collapse = " and ")) else ""))
  if (!is.null(file)) {
    utils::write.csv(ss, file, row.names = FALSE)
    message("Written: ", file)
    return(invisible(ss))
  }
  ss
}
